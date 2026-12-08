# Field settings, data corrections, trapping effort and capture histories

#Here I set the calendars, areas, observer names and corrections used for the paper.
turtle_prep_settings <- function() list(
  # Set the CMR calendar, sampling dates and number of possible unseen turtles.
  cmr_start = as.Date('2025-07-10'), cmr_end = as.Date('2025-09-19'),
  cmr_sample_days = c(seq(as.Date('2025-07-10'), as.Date('2025-07-15'), by = 'day'),
                    seq(as.Date('2025-09-16'), as.Date('2025-09-19'), by = 'day')),
  cmr_area_m2 = 6810, n_aug = 2000L,  # extra unseen individuals; M = observed + n_aug
  visual_observers = c("Shaquille", "João", "Tatjana"),
  # Both history and visual readers use these exact filenames.
  cmr_files = c(July = 'CMR Invasive turtles Sintra Jul2025.xlsx',
              September = 'CMR Invasive turtles Sintra sept2025.xlsx'),
  visual_temperature_ref_c = 25,
  visual_temperature_scale_c = 5,
  visual_timezone = 'Europe/Lisbon',
  #The July workbook gives cloud cover as a percentage and September as a proportion.
  visual_cloud_units = c(July = 'percent', September = 'proportion'),
  #Here I take temperature directly from the labelled row in each workbook.
  visual_temperature_source = c(July = 'Workbook Temperature row',
                              September = 'Workbook Temperature row'),
  # Set the Spanish calendar, sites, water areas and previously excluded trap records.
  spain_years = 2011:2025,
  spain_sites = c('La Safor', "Ullal de l'Estany del Duc"),
  spain_area_m2 = c('La Safor' = 1468780 - 16987, "Ullal de l'Estany del Duc" = 16987),
  bad_spain_traps = c('Safor_5_24', 'Safor_6_24', 'Safor_7_24', 'DucVol_24'),
  original_area_column = 'Pond circonference with 50m buffer',  # habitat INSIDE pond, within 50 m of edge, m²
  #Here I correct four IDs before matching the visits. Rows are counted from the first data row.
  cmr_id_overrides = data.frame(
    source = c('September', 'September', 'July', 'July'),
    source_row = c(1L, 19L, 55L, 69L),
    id = c('40204', '70204', '3994_A', '3994_B')),
  #These IDs were confirmed as the same turtles despite a difference in species labels.
  cmr_verified_ids = c('3973', '3988', '4024', '4037', '9218'),
  #I assign these two Naplas-to captures to the first deployment and keep the recorded dates.
  original_date_overrides = data.frame(
    source_row = c(253L, 254L), Site = c('Naplas-to', 'Naplas-to'),
    original_date = as.Date(c('2015-04-23', '2015-04-24')),
    Date = as.Date(c('2015-04-28', '2015-04-28'))),
  #For unknown schedules the fitted rule places the check on the last day.
  check_rule = 'legacy',  # or 'capture_dates_and_final'
  reference_mean = 'arithmetic'  # or 'geometric'
)

# Standardise species, trap and check labels before joining the field records.
trap_levels <- c('Minnow', 'Fyke', 'Basking', 'Hand')
# This function takes the last four characters of a turtle ID, following the existing ID rule.
last4 <- function(x) {
  x <- as.character(x)
  substr(x, pmax(1, nchar(x) - 3), nchar(x))
}

# This function puts the original trap descriptions into the four model categories.
norm_trap <- function(x) {
  z <- str_to_lower(str_trim(x))
  case_when(str_detect(z, 'hand') ~ 'Hand', str_detect(z, 'bask') ~ 'Basking',
            str_detect(z, 'fyke') ~ 'Fyke', str_detect(z, 'minnow|minow') ~ 'Minnow',
            TRUE ~ NA_character_)
}

# Match the genus Emys, not the substring in Pseudemys. Only M. leprosa
# is excluded from Mauremys; M. reevesii and other non-native species remain.
# This function identifies the native species excluded from the removal counts.
is_native_removal <- function(species) {
  z <- str_to_lower(str_squish(coalesce(as.character(species), '')))
  str_detect(z, '^emys\\b|^mauremys\\s+leprosa\\b')
}

# This function turns the recorded checking descriptions into the existing schedule categories.
norm_checked <- function(x) {
  z <- str_to_lower(str_trim(x))
  case_when(str_detect(z, '^daily') ~ 'daily', str_detect(z, 'weekly') ~ 'weekly',
            str_detect(z, '2\\s*[-–—]?\\s*3') ~ '2-3', TRUE ~ 'unknown')
}

# This function removes differences in spacing and punctuation from Spanish trap IDs.
norm_trap_id <- function(x) {
  z <- stringr::str_to_lower(stringr::str_squish(as.character(x)))

  # Repair the observed encoding of ñ before removing punctuation.
  z <- stringr::str_replace_all(
    z,
    stringr::fixed("\u221a\u00b1"),
    "\u00f1"
  )

  stringr::str_replace_all(z, "[^[:alnum:]]", "")
}

# This function standardizes Spanish location names so spelling accents do not break matching.
norm_localidad <- function(x) {
  z <- iconv(str_to_lower(str_squish(as.character(x))), from = '', to = 'ASCII//TRANSLIT')
  str_replace_all(z, '[^[:alnum:]]', '')
}

# This function matches the Spanish gear descriptions to Minnow, Fyke, Basking or Hand.
norm_trap_spain <- function(x) {
  z <- str_to_lower(str_squish(x))
  #Floating baited traps are grouped with Basking in these records.
  case_when(str_detect(z, '^nasa$|trampa nasa') ~ 'Fyke',
            str_detect(z, 'suranell|minnow') ~ 'Minnow',
            str_detect(z, 'soleamiento|flotante cebo') ~ 'Basking',
            str_detect(z, 'salabre|^a mano$|ca√±a|caña|cana|^otros$') ~ 'Hand',
            TRUE ~ NA_character_)
}

# This function assigns each Spanish location to the two site groups used in this model.
assign_spain_site <- function(x) {
  z <- norm_localidad(x)
  case_when(is.na(z) | z == '' ~ NA_character_,
            str_detect(z, 'ullaldelestanydelduc') ~ "Ullal de l'Estany del Duc",
            TRUE ~ 'La Safor')
}

# This function creates the checking schedule from the recorded frequency and capture dates.
# When the schedule is unknown, the existing rule puts the total at the last check.
make_checked <- function(span_days, capture_days, mode, rule = 'legacy') {
  # Create the checking days from the recorded schedule, with the existing unknown-schedule rule.
  out <- integer(span_days)
  if (!span_days) return(out)
  if (mode == 'daily') out[] <- 1L
  else if (mode == 'unknown') out[span_days] <- 1L
  else {
    interval <- if (mode == 'weekly') 7L else 3L
    next_check <- 1L
    for (d in seq_len(span_days)) {
      if (d >= next_check || d %in% capture_days) {
        out[d] <- 1L
        next_check <- d + interval
      }
    }
  }
  if (rule == 'capture_dates_and_final') out[unique(c(capture_days, span_days))] <- 1L
  out
}

# This function marks whether a turtle was previously captured by a particular method.
# Only earlier days contribute, so the current capture cannot explain itself.
make_recp <- function(y, category) {
  # Carry earlier captures forward into the recapture indicator for this method.
  out <- matrix(0L, nrow(y), ncol(y), dimnames = dimnames(y))
  if (ncol(y) > 1L) for (d in 2:ncol(y))
    out[, d] <- as.integer(out[, d - 1L] > 0 | y[, d - 1L] == category)
  out
}

# This function gives each capture record its site, calendar slot, day and method index.
index_records <- function(records, meta, sites, years) {
  # Match site-year labels before calculating day offsets from season starts.
  keys <- paste(meta$Site, meta$Year, sep = ':')
  if (anyDuplicated(keys)) stop('Duplicate site-year metadata.')
  q <- match(paste(records$Site, records$Year, sep = ':'), keys)
  records$site <- match(records$Site, sites)
  records$year <- vapply(seq_len(nrow(records)), function(r)
    match(records$Year[r], years[records$site[r],]), integer(1))
  records$day <- as.integer(records$Date - meta$season_start[q]) + 1L
  if ('TrapType' %in% names(records)) records$method <- match(records$TrapType, trap_levels)
  records
}

#Here I'm aligning removals and effort by day, method, site and year.
#I check that catches can be assigned to effort since the previous check.
build_removal_arrays <- function(captures, effort, meta, sites, years, check_rule,
  check_evidence = NULL, hand_mode = 'original_proxy') {
  stopifnot(hand_mode %in% c('original_proxy', 'spain'))
  # Allocate matching day, method, site and year arrays.
  D <- max(meta$span_days, na.rm = TRUE)
  I <- length(sites)
  J <- ncol(years)
  dn <- list(day = seq_len(D), site = sites, yrslot = paste0('yr', seq_len(J)))
  y <- array(0L, c(D, 4L, I, J), dimnames = list(day = seq_len(D), trap = trap_levels,
                                        site = sites, yrslot = dn$yrslot))
  e <- y
  # Index the aggregated capture and effort rows, then fill their array cells.
  cap <- index_records(captures, meta, sites, years)
  eff <- index_records(effort, meta, sites, years)
  for (tab in list(cap, eff)) {
    if (anyNA(tab[, c('day', 'method', 'site', 'year')]) || any(tab$day < 1 | tab$day > D))
      stop('A record cannot be matched to its site/year/day.')
  }
  if (nrow(cap)) y[as.matrix(cap[, c('day', 'method', 'site', 'year')])] <- cap$n_caught
  if (nrow(eff)) e[as.matrix(eff[, c('day', 'method', 'site', 'year')])] <- eff$n_traps
  # Explicit array() keeps day/site/year dimensions even for one site or year.
  passive <- lapply(1:3, function(m) array(e[, m,,, drop = FALSE], c(D, I, J), dimnames = dn))
  names(passive) <- c('min', 'fyke', 'bask')
  # Build each season's check schedule from its metadata and evidence of captures.
  checked <- array(0L, c(D, I, J), dimnames = dn)
  for (r in seq_len(nrow(meta))) {
    i <- match(meta$Site[r], sites)
    if (is.na(i)) next
    j <- match(meta$Year[r], years[i,])
    if (is.na(j) || is.na(meta$span_days[r])) next
    span <- meta$span_days[r]
    capdays <- which(apply(y[,, i, j, drop = FALSE], 1, sum) > 0)
    if (!is.null(check_evidence)) {
      dates <- check_evidence$Date[check_evidence$Site == sites[i] & check_evidence$Year == years[i, j]]
      capdays <- sort(unique(c(capdays, as.integer(dates - meta$season_start[r]) + 1L)))
    }
    checked[seq_len(span), i, j] <- make_checked(span, capdays, meta$Checked[r], check_rule)
  }
  # Recorded Spanish hand campaigns define their own daily opportunity.
  hand <- array(as.integer(e[, 4,,, drop = FALSE] > 0), c(D, I, J), dimnames = dn)
  if (hand_mode == 'original_proxy') {
    #Here I count hand effort on passive-trap check days in seasons with a manual catch.
    hand[] <- 0L
    manual_year <- apply(y[, 4,,, drop = FALSE], c(3, 4), sum) > 0
    if (!is.null(check_evidence) && 'TrapType' %in% names(check_evidence)) {
      for (r in which(check_evidence$TrapType == 'Hand')) {
        i <- match(check_evidence$Site[r], sites)
        j <- match(check_evidence$Year[r], years[i,])
        manual_year[i, j] <- TRUE
      }
    }
    for (i in seq_len(I)) for (j in seq_len(J)) if (manual_year[i, j])
      hand[, i, j] <- checked[, i, j] * as.integer(passive$min[, i, j] + passive$fyke[, i,
        j] + passive$bask[, i, j] > 0)
  }
  # Sum methods into check totals and checks into annual totals; verify that nothing was lost.
  n_cap <- array(apply(y, c(1, 3, 4), sum), c(D, I, J), dimnames = dn)
  n_tot <- matrix(apply(n_cap, c(2, 3), sum), I, J, dimnames = dn[2:3])
  sampled <- 1L * (apply(passive$min + passive$fyke + passive$bask + hand, c(2, 3), sum) > 0)
  stopifnot(sum(y) == sum(captures$n_caught), all(n_tot == apply(y, c(3, 4), sum)))
  # Diagnostics are returned rather than silently repairing the likelihood inputs.
  # This local add function records an effort/check mismatch for review.
  problems <- list()
  add <- function(i, j, d, m, issue) {
    problems[[length(problems) + 1L]] <<- data.frame(site = sites[i], year_slot = j,
      calendar_year = years[i, j], day = d, method = m, issue = issue)
  }
  for (i in seq_len(I)) for (j in seq_len(J)) {
    for (d in which(n_cap[, i, j] > 0 & checked[, i, j] == 0)) add(i, j, d, NA, 'Capture on noncheck day')
    active <- passive$min[, i, j] + passive$fyke[, i, j] + passive$bask[, i, j] + hand[, i, j] > 0
    if (any(active) && !any(which(checked[, i, j] == 1) >= max(which(active))))
      add(i, j, max(which(active)), NA, 'No check after final deployment')
    m_eff <- cbind(passive$min[, i, j], passive$fyke[, i, j], passive$bask[, i, j], hand[, i, j])
    last <- 0L
    for (d in which(checked[, i, j] == 1)) {
      for (m in 1:4) if (y[d, m, i, j] > 0 && !any(m_eff[(last + 1L):d, m] > 0))
        add(i, j, d, trap_levels[m], 'Capture without effort in check interval')
      last <- d
    }
  }
  list(y = y, effort = passive, hand = hand, checked = checked, n_cap = n_cap, n_tot = n_tot,
       sampled = sampled, D = D, I = I, J = J, issues = bind_rows(problems))
}

# CMR capture histories and unseen individuals.
#Here I'm joining turtle IDs across the two Sintra visits and adding the unseen individuals.
prepare_cmr <- function(data_dir, cfg) {
  #Both visits have a trapping sheet for the turtles and a protocol sheet for the traps.
  files <- cfg$cmr_files
  if (!identical(names(files), c('July', 'September')) || anyNA(files))
    stop('Set cfg$cmr_files to the July and September workbook filenames.')
  raw <- lapply(files, function(f) read_excel(file.path(data_dir, f), sheet = 'Trapping'))
  prot <- lapply(files, function(f) read_excel(file.path(data_dir, f), sheet = 'Trapping protocol'))
  records <- bind_rows(lapply(names(raw), function(s) {
    raw[[s]] %>% transmute(source = s, source_row = row_number(), raw_id = as.character(PITTAG),
                           id = last4(PITTAG), Species = as.character(Species))
  }))
  # Apply the verified ID corrections before combining capture histories.
  ov <- cfg$cmr_id_overrides
  keys <- paste(records$source, records$source_row, sep = ':')
  ovkey <- paste(ov$source, ov$source_row, sep = ':')
  if (anyDuplicated(ovkey) || any(!ovkey %in% keys)) stop('CMR ID overrides are duplicated or unmatched.')
  hit <- match(keys, ovkey)
  records$id[!is.na(hit)] <- ov$id[hit[!is.na(hit)]]
  if (anyNA(records$id) || any(records$id == '')) stop('Missing CMR turtle ID; resolve raw record.')
  date_seq <- seq(cfg$cmr_start, cfg$cmr_end, by = 'day')
  # Keep the original capture columns, which are Excel serial dates in headers.
  events <- bind_rows(lapply(names(raw), function(s) {
    cols <- if (s == 'July') 2:7 else 2:5
    tab <- raw[[s]][, cols]
    dates <- as.Date(as.numeric(names(tab)), origin = '1899-12-30')
    stopifnot(!anyNA(dates))
    lookup <- records %>% filter(source == s)
    bind_rows(lapply(seq_along(cols), function(k) tibble(
      source = s, source_row = seq_len(nrow(tab)), id = lookup$id, Date = dates[k],
        raw_method = as.character(tab[[k]]))))
  })) %>% mutate(TrapType = norm_trap(raw_method), category = match(TrapType, trap_levels) + 1L)
  # Separate unrecognized methods and conflicting same-day records before constructing histories.
  unknown <- events %>% filter(!is.na(raw_method), str_trim(raw_method) != '', is.na(category))
  events <- events %>% filter(!is.na(category), Date %in% date_seq)
  event_conflicts <- events %>% group_by(id, Date) %>% summarise(n_methods = n_distinct(category),
    .groups = 'drop') %>% filter(n_methods > 1)
  ids <- unique(records$id)
  obs <- matrix(1L, length(ids), length(date_seq), dimnames = list(ids, as.character(date_seq)))
  #Here I fill one method per turtle and day. A conflicting pair is flagged in the ID audit.
  for (r in seq_len(nrow(events))) obs[events$id[r], match(events$Date[r], date_seq)] <- events$category[r]
  # Append uncaptured possible individuals while retaining the observed turtle order.
  n_obs <- nrow(obs)
  M <- n_obs + cfg$n_aug
  y <- rbind(obs, matrix(1L, cfg$n_aug, ncol(obs)))
  rownames(y) <- c(ids, paste0('aug_', seq_len(cfg$n_aug)))
  colnames(y) <- colnames(obs)
  sampled <- as.integer(date_seq %in% cfg$cmr_sample_days)
  # Match trap numbers to the complete daily calendar, including days without deployment.
  proto <- bind_rows(lapply(prot, function(x) select(x, Date, `Basking traps`, `Minnow traps`,
    `Fyke traps`))) %>%
    mutate(date = as.Date(Date)) %>% group_by(date) %>%
    summarise(bask = sum(`Basking traps`, na.rm = TRUE), min = sum(`Minnow traps`, na.rm = TRUE),
              fyke = sum(`Fyke traps`, na.rm = TRUE), .groups = 'drop')
  proto <- tibble(date = date_seq) %>% left_join(proto, by = 'date') %>%
    mutate(across(c(bask, min, fyke), ~ replace_na(.x, 0)))
  # Flag conflicting species records under an ID unless the match was verified.
  species_conflicts <- records %>% mutate(species_key = str_to_lower(str_squish(Species))) %>%
    group_by(id) %>% summarise(n_species = n_distinct(species_key[!is.na(species_key) & species_key != '']), .groups = 'drop') %>% filter(n_species > 1)
  issue <- bind_rows(
    event_conflicts %>% transmute(id, issue = 'Multiple methods on same day'),
    species_conflicts %>% transmute(id, issue = 'Multiple species share an ID'),
    tibble(id = ids[rowSums(obs > 1) == 0], issue = 'ID without recognised capture'))
  verified_ids <- cfg$cmr_verified_ids
  if (is.null(verified_ids)) verified_ids <- character()
  verified <- issue$id %in% verified_ids & issue$issue %in%
    'Multiple species share an ID'
  verified_issues <- issue[verified,, drop = FALSE]
  issue <- issue[!verified,, drop = FALSE]
  if (any(y[, sampled == 0, drop = FALSE] > 1)) stop('CMR capture outside declared sampling days.')
  # A record without a recognised capture is audited rather than silently treated as augmentation.
  list(y = y, obs = obs, w = c(rep(1L, n_obs), rep(NA_integer_, cfg$n_aug)), M = M, n_obs = n_obs,
       sampled = sampled, dates = date_seq,
         effort = list(min = proto$min, fyke = proto$fyke, bask = proto$bask),
       recp = lapply(2:5, function(k) make_recp(y, k)), records = records,
       audit = list(cmr_ids = issue, cmr_verified_matches = verified_issues,
         cmr_unknown_methods = unknown), raw = raw)
}

# Original removal counts, trapping effort and annual calendars.
# This function reads the original removal workbooks and keeps capture counts,
# trap deployments and checking information aligned for each site and season.
prepare_original <- function(data_dir, cfg) {
  # Read the original captures, deployments and checking-frequency records.
  f <- file.path(data_dir, 'Trapping Datasheet Trachemys.xlsx')
  raw <- read_excel(f, sheet = 'Captures')
  protocol <- read_excel(f, sheet = 'Trap details')
  visit_raw <- read_excel(f, sheet = 'SITE')
  visits <- visit_raw %>% transmute(SessionID = `Session ID`, Site = `Pond name`, Country,
    Checked = norm_checked(Checked))
  if (anyDuplicated(visits$SessionID)) stop('Duplicate Session IDs in SITE sheet; resolve before joining.')
  p <- protocol %>% transmute(SessionID = SITE, TrapType = norm_trap(Trap),
                              date_in = as.Date(`Date placement`), date_out = as.Date(`Date removal`)) %>%
    left_join(visits, by = 'SessionID')
  p_valid <- p %>% filter(!is.na(Site), !is.na(TrapType), !is.na(date_in), !is.na(date_out))
  if (any(p_valid$date_out < p_valid$date_in)) stop('Reversed deployment dates in original protocol.')
  effort <- p_valid %>% rowwise() %>% mutate(Date = list(seq(date_in, date_out, by = 'day'))) %>%
    unnest(Date) %>% ungroup() %>% mutate(Year = year(Date)) %>% count(Site, Year, Date, TrapType,
      name = 'n_traps')
  # Retain row identifiers and convert capture dates, gear and reported turtle totals.
  records <- raw %>% mutate(source = 'Captures', source_row = row_number(), SessionID = `Session ID`,
    Date = as.Date(`Date Capture`), TrapType = norm_trap(`Type of trap`),
    n_row = coalesce(`Number of Turtles`, as.double(`Caught turtle (Y/N)` %in% c('Y', 'y', 'Yes', 'YES')))) %>%
    left_join(visits %>% select(SessionID, Site), by = 'SessionID') %>% mutate(Year = year(Date))
  # Apply approved date adjustments before aggregating capture counts.
  # Guard by row, site and original date so a reordered workbook cannot silently
  # receive an override intended for a different turtle.
  records$Date_original <- records$Date
  records$date_adjusted <- FALSE
  date_ov <- cfg$original_date_overrides
  if (!is.null(date_ov) && nrow(date_ov) > 0L) {
    hit <- match(date_ov$source_row, records$source_row)
    if (anyDuplicated(date_ov$source_row) || anyNA(hit) ||
        anyNA(date_ov$Date) || anyNA(records$Site[hit]) || anyNA(records$Date[hit]) ||
        any(records$Site[hit] != date_ov$Site) ||
        any(records$Date[hit] != as.Date(date_ov$original_date)))
      stop('Original date override does not match its expected record; review the workbook.')
    records$Date[hit] <- as.Date(date_ov$Date)
    records$date_adjusted[hit] <- TRUE
    records$Year <- year(records$Date)
  }
  # Flag native turtles before aggregating target removals; lengths are not used.
  records$native <- is_native_removal(records$Species)
  usable <- records %>% filter(!is.na(Site), !is.na(Date), !is.na(TrapType))
  stopifnot(all(is.finite(usable$n_row)), all(usable$n_row >= 0), all(usable$n_row == floor(usable$n_row)))
  #Here I count zero removals for native turtles and keep their dates as evidence of a check.
  captures <- usable %>% group_by(Site, Year, Date, TrapType) %>%
    summarise(n_caught = sum(if_else(native, 0, n_row)), .groups = 'drop')
  #I use deployment dates for the season bounds, falling back on catches when the protocol is missing.
  meta_p <- p %>% filter(!is.na(Site), !is.na(date_in), !is.na(date_out)) %>%
    mutate(Year = year(date_in)) %>% group_by(Site, Year) %>%
    summarise(start_p = min(pmin(date_in, date_out)), end_p = max(pmax(date_in, date_out)), .groups = 'drop')
  meta_c <- captures %>% group_by(Site, Year) %>% summarise(start_c = min(Date), end_c = max(Date),
    .groups = 'drop')
  meta <- full_join(meta_p, meta_c, by = c('Site', 'Year')) %>%
    transmute(Site, Year, season_start = coalesce(start_p, start_c), season_end = coalesce(end_p, end_c))
  # As before, frequency is the modal session-level label for each site-year.
  session_years <- p %>% filter(!is.na(date_in), !is.na(date_out)) %>% group_by(SessionID) %>%
    summarise(start = min(date_in), end = max(date_out), .groups = 'drop') %>% rowwise() %>%
    mutate(Year = list(seq(year(start), year(end)))) %>% unnest(Year) %>% ungroup()
  mode <- visits %>% inner_join(session_years, by = 'SessionID') %>% count(Site, Year, Checked) %>%
    group_by(Site, Year) %>% slice_max(n, with_ties = FALSE) %>% ungroup() %>% select(Site, Year, Checked)
  meta <- meta %>% left_join(mode, by = c('Site', 'Year')) %>% mutate(Checked = coalesce(Checked, 'unknown'),
    span_days = as.integer(season_end - season_start) + 1L) %>% arrange(Site, Year)
  # Create a complete annual calendar for each site, including intervening years without trapping.
  yr <- bind_rows(effort %>% select(Site, Year), captures %>% select(Site, Year)) %>%
    group_by(Site) %>% summarise(first = min(Year), last = max(Year), .groups = 'drop') %>% arrange(Site)
  sites <- yr$Site
  J <- max(yr$last - yr$first + 1L)
  years <- matrix(NA_integer_, length(sites), J, dimnames = list(site = sites, slot = paste0('yr', seq_len(J))))
  for (i in seq_along(sites)) years[i, seq_len(yr$last[i] - yr$first[i] + 1L)] <- seq(yr$first[i], yr$last[i])
  # This local function marks records inside their declared trapping season.
  in_window <- function(tab) tab %>% left_join(meta %>% select(Site, Year, season_start, season_end),
    by = c('Site', 'Year')) %>%
    mutate(in_window = !is.na(season_start) & Date >= season_start & Date <= season_end)
  cr <- in_window(usable)
  ef <- in_window(effort)
  ca <- in_window(captures)
  arrays <- build_removal_arrays(filter(ca, in_window), filter(ef, in_window), meta, sites, years,
    cfg$check_rule,
    check_evidence = cr %>% filter(in_window, n_row > 0) %>% select(Site, Year, Date, TrapType))
  used <- cr %>% filter(in_window, n_row > 0, !native)
  used <- index_records(used, meta, sites, years)
  # Match one water-area value and country to each original site.
  areas <- visit_raw %>% transmute(Site = `Pond name`,
    area_m2 = .data[[cfg$original_area_column]]) %>% distinct()
  if (anyDuplicated(areas$Site)) stop('Conflicting original site areas; choose one value per site.')
  country <- visits %>% transmute(Site = str_squish(Site), Country = str_squish(Country)) %>% distinct()
  if (anyDuplicated(country$Site)) stop('Conflicting country values per original site.')
  countries <- country$Country[match(str_squish(sites), country$Site)]
  list(arrays = arrays, sites = sites, years = years, meta = meta, records = used,
       area = areas$area_m2[match(sites, areas$Site)] / 1000, country = countries,
       audit = list(original_date_adjustments = records %>% filter(date_adjusted) %>%
                    select(source_row, Site, Date_original, Date, TrapType, n_row),
                  original_excluded = records %>% filter(native | is.na(Site) | is.na(Date) | is.na(TrapType)),
                  original_native_captures = records %>% filter(native, n_row > 0),
                  original_outside_window = cr %>% filter(!in_window, n_row > 0, !native),
                  original_protocol_excluded = p %>% filter(is.na(Site) | is.na(TrapType) | is.na(date_in) | is.na(date_out)),
                  original_model_issues = arrays$issues),
       raw = list(captures = raw, protocol = protocol, visits = visit_raw))
}

#This reads Spanish deployments and assigns each retained capture to a site and trap.
prepare_spain <- function(data_dir, cfg) {
  # Read Spanish deployment dates and individual capture records.
  # Read all fields as text so trap IDs are not changed by numeric inference.
  filenames <- c(traps = 'Spanish Trap infromation data.csv', captures = 'Spanish capture data.csv')
  files <- lapply(filenames, function(f) read.csv(file.path(data_dir, f),
    check.names = FALSE, stringsAsFactors = FALSE, colClasses = 'character',
    na.strings = c('', 'NA'), fileEncoding = 'UTF-8-BOM'))
  parse_issues <- list()
  for (source in names(files)) {
    fields <- if (source == 'traps') c('Colocada', 'Retirada') else 'Fecha'
    needed <- if (source == 'traps') c('Estacion', 'Localidad', 'TipoTrampa', fields) else
      c('Estacion muestreo', 'Especie', fields)
    if (!all(needed %in% names(files[[source]])))
      stop('Missing columns in ', filenames[source], ': ',
        paste(setdiff(needed, names(files[[source]])), collapse = ', '))
    for (field in fields) {
      text <- trimws(files[[source]][[field]])
      parsed <- as.Date(text, format = '%d/%m/%Y')
      invalid <- which(!is.na(text) & nzchar(text) & is.na(parsed))
      if (length(invalid)) parse_issues[[length(parse_issues) + 1L]] <- data.frame(
        file = filenames[source], source_row = invalid, column = field, value = text[invalid],
        issue = 'Date is not day/month/year')
      files[[source]][[field]] <- parsed
    }
  }
  traps <- files$traps
  raw <- files$captures
  start <- as.Date(paste0(min(cfg$spain_years), '-01-01'))
  end <- as.Date(paste0(max(cfg$spain_years), '-12-31'))
  bad <- norm_trap_id(cfg$bad_spain_traps)
  p <- traps %>% transmute(TrapID_key = norm_trap_id(Estacion), Site = assign_spain_site(Localidad),
    TrapType = norm_trap_spain(TipoTrampa), date_in = as.Date(Colocada), date_out = as.Date(Retirada))
  valid <- p %>% filter(!TrapID_key %in% bad, !is.na(date_in), !is.na(date_out), date_out >= start,
    date_in <= end) %>%
    mutate(date_in = pmax(date_in, start), date_out = pmin(date_out, end))
  stopifnot(!anyNA(valid$Site), !anyNA(valid$TrapType), all(valid$date_in <= valid$date_out))
  # Check that each usable deployment ID has one site and one gear classification.
  lookup <- valid %>% distinct(TrapID_key, Site, TrapType) %>% group_by(TrapID_key) %>% summarise(
    n_sites = n_distinct(Site), n_methods = n_distinct(TrapType),
    Site = if (n_distinct(Site) == 1L) first(Site) else NA_character_,
    TrapType = if (n_distinct(TrapType) == 1L) first(TrapType) else NA_character_, .groups = 'drop')
  # Keep source row IDs and capture dates before applying exclusions.
  records <- raw %>% mutate(source = 'Spain', source_row = row_number(),
    TrapID_key = norm_trap_id(`Estacion muestreo`), Date = as.Date(Fecha), Year = year(Date))
  #For Spain I keep Trachemys. The other removal data include the retained non-native species.
  records <- records %>% mutate(excluded_reason = case_when(
    is.na(Date) | Date < start | Date > end ~ 'Outside study dates or missing date',
    is_native_removal(Especie) ~ 'Native species',
    !str_detect(str_to_lower(coalesce(Especie, '')), 'trachemys') ~ 'Not Trachemys',
    TrapID_key %in% bad ~ 'Known malformed trap record', TRUE ~ NA_character_))
  # Match retained captures to deployment IDs and count catches by day and method.
  eligible <- records %>% filter(is.na(excluded_reason)) %>%
    left_join(lookup %>% select(TrapID_key, Site, TrapType), by = 'TrapID_key')
  # Reclassify only the five approved IDs, in their recorded years and location.
  approved_other <- tibble::tibble(
    TrapID_key = norm_trap_id(c(
      "s/nB_12", "Palangre_Xer_12", "387b_15", "X4_16", "TF PEPE_15"
    )),
    Year = c(2012L, 2012L, 2015L, 2016L, 2015L)
  )

  other_rows <- which(
    (is.na(eligible$Site) | is.na(eligible$TrapType)) &
      paste(eligible$TrapID_key, eligible$Year) %in%
      paste(approved_other$TrapID_key, approved_other$Year) &
      norm_localidad(eligible$Localidad) == "marjaldelasafor"
  )

  # Preserve the original records and document their reassignment.
  other_reclassified <- eligible[other_rows,, drop = FALSE] %>%
    mutate(
      assigned_site = "La Safor",
      assigned_method = "Hand",
      reason = "User-approved pooling into Spanish manual/other removals"
    )

  eligible$Site[other_rows] <- "La Safor"
  eligible$TrapType[other_rows] <- "Hand"
  used <- eligible %>% filter(!is.na(Site), !is.na(TrapType))
  cap <- used %>% count(Site, Year, Date, TrapType, name = 'n_caught')
  # One deployment ID counts once on a date, even if its recorded intervals overlap.
  eff_recorded <- valid %>% rowwise() %>% mutate(Date = list(seq(date_in, date_out, by = 'day'))) %>%
    unnest(Date) %>% ungroup() %>% mutate(Year = year(Date)) %>%
    distinct(Site, Year, Date, TrapID_key, TrapType) %>% count(Site, Year, Date, TrapType, name = 'n_traps')
  # Spanish traps are checked daily while deployed. Recorded deployments
  # therefore define opportunity days, including days with zero captures.
  other_opportunities <- eff_recorded %>%
    distinct(Site, Year, Date) %>%
    mutate(
      TrapType = "Hand",
      n_traps = 1L,
      effort_source = "Recorded manual campaign or active-trap check day"
    )

  #A passive-gear catch with missing effort implies at least one trap on that date.
  #For hand catches the effort comes from the recorded campaign.
  key <- c("Site", "Year", "Date", "TrapType")

  passive_recorded <- eff_recorded %>%
    filter(TrapType != "Hand")

  repairs <- cap %>%
    filter(TrapType != "Hand") %>%
    left_join(passive_recorded, by = key) %>%
    filter(is.na(n_traps) | n_traps == 0) %>%
    mutate(
      n_traps = 1L,
      effort_source = "minimum inferred from capture"
    )

  # One manual/other opportunity per date, even if campaigns overlap.
  eff <- bind_rows(
    mutate(passive_recorded, effort_source = "recorded"),
    repairs %>% select(all_of(key), n_traps, effort_source),
    other_opportunities
  )

  # Keep unsupported capture dates visible for review.
  other_without_opportunity <- cap %>%
    filter(TrapType == "Hand") %>%
    anti_join(other_opportunities, by = c("Site", "Year", "Date"))
  # Build Spanish season bounds from retained effort and capture dates.
  dates <- bind_rows(select(eff, Site, Year, Date), select(cap, Site, Year, Date))
  meta <- dates %>% group_by(Site, Year) %>% summarise(season_start = min(Date),
    season_end = max(Date), .groups = 'drop') %>%
    right_join(expand_grid(Site = cfg$spain_sites, Year = cfg$spain_years), by = c('Site', 'Year')) %>%
    mutate(span_days = as.integer(season_end - season_start) + 1L, Checked = 'daily') %>% arrange(Site, Year)
  sites <- cfg$spain_sites
  years <- matrix(rep(cfg$spain_years, each = length(sites)), nrow = length(sites),
                  dimnames = list(site = sites, slot = paste0('yr', seq_along(cfg$spain_years))))
  arrays <- build_removal_arrays(cap, eff, meta, sites, years, cfg$check_rule, hand_mode = 'spain')
  used <- index_records(used, meta, sites, years)
  list(arrays = arrays, sites = sites, years = years, meta = meta,
       records = used,
       area = unname(cfg$spain_area_m2[sites]) / 1000, country = rep('Spain', length(sites)),
       audit = list(spain_excluded = records %>% filter(!is.na(excluded_reason)),
         spain_unmatched = eligible %>% filter(is.na(Site) | is.na(TrapType)),
         spain_lookup_conflicts = lookup %>% filter(n_sites != 1 | n_methods != 1),
         spain_effort_repairs = repairs,
         spain_other_reclassified = other_reclassified,
         spain_other_opportunities = other_opportunities,
         spain_other_without_opportunity = other_without_opportunity,
         spain_model_issues = arrays$issues, spain_csv_parse_problems = bind_rows(parse_issues)),
       effort = eff, raw = list(captures = raw, traps = traps))
}
