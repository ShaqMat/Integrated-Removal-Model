# Sintra observer counts, survey times and temperature

#Here I'm matching observer counts and weather to the Sintra trapping calendar.
add_cmr_visual <- function(prep, data_dir, n_aug = 2000L,
                           observers = c("Shaquille", "João", "Tatjana")) {
  # Check the requested augmentation and the selected observer names.
  stopifnot(length(n_aug) == 1L, is.finite(n_aug), n_aug >= 1, n_aug == floor(n_aug),
            length(observers) >= 2L, !anyDuplicated(observers))
  # Keep observed histories, then append the requested number of unseen turtles.
  y <- prep$Removal.data$y_cat_cjs
  observed <- rowSums(y > 1) > 0
  if (any(!observed & !is.na(prep$Removal.data$w) & prep$Removal.data$w == 1))
    stop('An uncaptured row has known membership: resolve before resizing augmentation.')
  y <- y[observed,, drop = FALSE]
  ids <- rownames(y)
  if (is.null(ids)) stop('CMR row IDs are required to preserve individual alignment.')
  n_obs <- nrow(y)
  y <- rbind(y, matrix(1L, n_aug, ncol(y)))
  rownames(y) <- c(ids, paste0('aug_', seq_len(n_aug)))
  colnames(y) <- as.character(prep$cmr_dates)
  prep$Removal.data$y_cat_cjs <- y
  prep$Removal.data$w <- c(rep(1L, n_obs), rep(NA_integer_, n_aug))
  prep$Removal.const$M <- nrow(y)
  for (m in seq_along(c('m', 'f', 'b', 'h'))) {
    nm <- paste0('recp.', c('m', 'f', 'b', 'h')[m])
    prep$Removal.const[[nm]] <- make_recp(y, m + 1L)
  }
  prep$settings$n_aug <- as.integer(n_aug)
  prep$settings$visual_observers <- observers

  # Read the temperature scaling, time zone and explicit cloud-cover units.
  cfg <- prep$settings
  files <- cfg$cmr_files
  if (!identical(names(files), c('July', 'September')) || anyNA(files))
    stop('Set prep$settings$cmr_files to the July and September workbook filenames.')
  tref <- cfg$visual_temperature_ref_c
  tscale <- cfg$visual_temperature_scale_c
  tz <- cfg$visual_timezone
  cloud_units <- cfg$visual_cloud_units
  temperature_source <- cfg$visual_temperature_source
  if (length(tref) != 1L || !is.finite(tref) || length(tscale) != 1L ||
     !is.finite(tscale) || tscale <= 0 || length(tz) != 1L || !tz %in% OlsonNames())
    stop('Set valid temperature reference/scale and timezone in prep$settings (see the defaults above).')
  if (!all(names(files) %in% names(cloud_units)) ||
     any(!cloud_units[names(files)] %in% c('percent', 'proportion')) ||
     !all(names(files) %in% names(temperature_source)))
    stop('Specify cloud units and temperature provenance for each workbook in prep$settings.')
  #Here I keep the Excel cell types so a blank observer count stays missing.
  tables <- lapply(names(files), function(src) {
    tab <- read_excel(file.path(data_dir, files[[src]]), sheet = 'Count surveys',
                      col_names = FALSE, col_types = 'list', .name_repair = 'minimal')
    # This local function retrieves an Excel cell without losing its stored type.
    value <- function(r, c) tab[[c]][[r]]
    dates <- rep(as.Date(NA), ncol(tab))
    for (cc in 2:ncol(tab)) {
      v <- value(1, cc)
      if (length(v) == 1L && !is.na(v)) {
        if (inherits(v, c('POSIXt', 'Date'))) dates[cc] <- as.Date(v)
        else if (is.numeric(v) && v > 40000 && v < 60000)
          dates[cc] <- as.Date(v, origin = '1899-12-30')
      }
    }
    cols <- which(!is.na(dates))
    if (!length(cols)) stop('No survey dates found in ', files[[src]])
    # Find weather and time rows by their labels rather than fixed row numbers.
    labels <- vapply(seq_len(nrow(tab)), function(rr) {
      v <- value(rr, 1)
      if (!length(v) || is.na(v)) '' else tolower(str_squish(as.character(v)))
    }, character(1))
    time_row <- which(labels == 'time')
    temperature_row <- which(labels == 'temperature')
    cloud_row <- which(labels == 'cloud cover')
    if (length(time_row) != 1L || length(temperature_row) != 1L || length(cloud_row) > 1L)
      stop('Expected one Time row and one Temperature row (Celsius) in ', files[[src]])
    # Cell conversion is local to this reader, not a later restructuring step.
    # This local function reads one weather value and reports invalid cells.
    read_number <- function(rr, cc) {
      if (!length(rr)) return(NA_real_)
      v <- value(rr, cc)
      if (!length(v) || is.na(v) || trimws(as.character(v)) %in% c('', 'NA')) return(NA_real_)
      ans <- suppressWarnings(as.numeric(v))
      if (length(ans) != 1L || !is.finite(ans))
        stop('Invalid numeric weather value: ', src, ' row ', rr, ' column ', cc)
      ans
    }
    # Convert Excel or written survey times into seconds since midnight.
    seconds <- vapply(cols, function(cc) {
      v <- value(time_row, cc)
      if (!length(v) || is.na(v)) return(NA_real_)
      if (inherits(v, 'POSIXt')) v <- format(v, '%H:%M:%S', tz = 'UTC')
      if (inherits(v, 'difftime')) {
        ans <- as.numeric(v, units = 'secs')
      } else if (is.numeric(v)) {
        ans <- as.numeric(v) * 86400
      } else {
        v <- trimws(as.character(v))
        if (!grepl('^[0-9]{1,2}:[0-9]{2}(:[0-9]{2})?$', v))
          stop('Use an Excel time or HH:MM for ', src, ' column ', cc)
        hms <- as.numeric(strsplit(v, ':', fixed = TRUE)[[1]])
        if (length(hms) == 2L) hms <- c(hms, 0)
        if (hms[1] >= 24 || hms[2] >= 60 || hms[3] >= 60)
          stop('Invalid survey clock time in ', src, ' column ', cc)
        ans <- sum(hms * c(3600, 60, 1))
      }
      ans <- round(ans)
      if (!is.finite(ans) || ans < 0 || ans >= 86400)
        stop('Invalid survey clock time in ', src, ' column ', cc)
      ans
    }, numeric(1))
    # Read temperature in Celsius and convert cloud cover to a common percentage scale.
    temperature <- vapply(cols, function(cc) read_number(temperature_row, cc), numeric(1))
    cloud_raw <- vapply(cols, function(cc) read_number(cloud_row, cc), numeric(1))
    cloud_percent <- cloud_raw * (if (cloud_units[[src]] == 'proportion') 100 else 1)
    if (any(!is.na(cloud_percent) & (cloud_percent < 0 | cloud_percent > 100)))
      stop('Cloud cover outside 0-100% after conversion in ', src, '; check cfg$visual_cloud_units.')
    clock <- ifelse(is.na(seconds), NA_character_, sprintf('%02d:%02d:%02d',
      as.integer(seconds %/% 3600), as.integer((seconds %% 3600) %/% 60), as.integer(seconds %% 60)))
    weather <- tibble(source = src, Date = dates[cols], time = clock,
      datetime = as.POSIXct(paste(dates[cols], clock), format = '%Y-%m-%d %H:%M:%S', tz = tz),
      timezone = tz, temperature_c = temperature, temperature_source = temperature_source[[src]],
      cloud_cover_raw = cloud_raw, cloud_cover_unit = cloud_units[[src]],
      cloud_cover_percent = cloud_percent)
    # Read each observer's counts separately for the two surveyed sections.
    section <- NA_integer_
    rows <- list()
    for (rr in 2:nrow(tab)) {
      label <- value(rr, 1)
      if (!length(label) || is.na(label)) next
      label <- str_squish(as.character(label))
      if (grepl('^Vantage point [12]$', label)) {
        section <- as.integer(sub('Vantage point ', '', label))
        next
      }
      if (is.na(section) || label == '') next
      for (cc in cols) {
        v <- value(rr, cc)
        raw <- if (!length(v) || is.na(v)) NA_character_ else as.character(v)
        count <- suppressWarnings(as.numeric(raw))
        if (!is.na(raw) && (!is.finite(count) || count < 0 || count != floor(count)))
          stop('Invalid survey count: ', src, ' row ', rr, ' column ', cc)
        rows[[length(rows) + 1L]] <- tibble(source = src, source_row = rr,
          Date = dates[cc], observer = label, section = section, count = count)
      }
    }
    list(records = bind_rows(rows), weather = weather)
  })
  # Combine months and keep only complete section pairs for selected observers.
  records <- bind_rows(lapply(tables, function(x) x$records))
  weather <- bind_rows(lapply(tables, function(x) x$weather))
  if (anyDuplicated(weather$Date)) stop('More than one weather record for the same survey date.')
  if (anyDuplicated(records[c('Date', 'observer', 'section')]))
    stop('Duplicate date/observer/section counts: do not sum repeated surveys.')
  paired <- records %>% group_by(source, Date, observer) %>% summarise(
    section1 = if (any(section == 1)) count[match(1, section)] else NA_real_,
    section2 = if (any(section == 2)) count[match(2, section)] else NA_real_,
    .groups = 'drop') %>% mutate(total = section1 + section2,
      reason = case_when(!observer %in% observers ~ 'Observer not selected',
        !Date %in% prep$cmr_dates ~ 'Outside CMR timeline',
        is.na(total) ~ 'Incomplete section pair', TRUE ~ NA_character_))
  used <- paired %>% filter(is.na(reason)) %>% arrange(Date, match(observer, observers))
  if (!nrow(used) || !all(observers %in% used$observer))
    stop('Each selected observer needs at least one complete survey.')
  dates <- sort(unique(used$Date))
  day <- match(dates, prep$cmr_dates)
  #I assume turtles caught in passive traps that day were held during the survey
  #and released after checking, before the next survey.
  held <- colSums(y >= 2L & y <= 4L)[day]
  surveys <- tibble(survey = seq_along(dates), Date = dates, cmr_day = day,
                    trapped = as.integer(held))
  # Attach weather by date and scale temperature using the fixed reference and unit.
  surveys <- left_join(surveys, weather, by = 'Date')
  missing_weather <- !is.finite(surveys$temperature_c) | is.na(surveys$datetime)
  if (any(missing_weather)) stop('Missing temperature/time for retained survey(s): ',
    paste(surveys$Date[missing_weather], collapse = ', '), '. Fix the workbook; no zero imputation is used.')
  surveys$temp_scaled <- (surveys$temperature_c - tref) / tscale
  used <- used %>% mutate(survey = match(Date, dates), observer_index = match(observer, observers))
  # Store survey indices, held turtles and weather for the model and its samplers.
  C <- prep$Removal.const
  C$n_visual <- nrow(surveys)
  C$n_visual_obs <- nrow(used)
  C$n_visual_observer <- length(observers)
  C$visual_day <- as.integer(day)
  C$visual_held <- as.integer(held)
  C$visual_survey <- as.integer(used$survey)
  C$visual_observer <- as.integer(used$observer_index)
  C$temp.visual <- as.numeric(surveys$temp_scaled)
  C$visual_max <- as.integer(vapply(seq_len(nrow(surveys)), function(v)
    max(used$total[used$survey == v]), numeric(1)))
  if (any(C$visual_max + C$visual_held > C$M))
    stop('Augmentation is below the minimum abundance implied by visual counts.')
  # Save the matched survey table and the reasons for excluded observations.
  prep$Removal.const <- C
  prep$Removal.data$visual_count <- as.integer(used$total)
  prep$visual <- list(surveys = surveys, counts = used, section_records = records,
    weather_records = weather, observers = observers,
    temperature_scaling = list(reference_c = tref, scale_c = tscale, timezone = tz))
  prep$audit$cmr_visual_excluded <- paired %>% filter(!is.na(reason))
  prep$audit$cmr_visual_observers <- paired %>% filter(!is.na(total),
    Date %in% prep$cmr_dates, observer != 'Combined observers') %>%
    count(observer, name = 'complete_surveys') %>% arrange(desc(complete_surveys))
  prep$audit_summary <- tibble(table = names(prep$audit),
    rows = vapply(prep$audit, nrow, integer(1)))
  message('CMR: ', n_obs, ' observed + ', n_aug, ' augmented = M ', C$M,
    '; visual: ', C$n_visual_obs, ' observer counts across ', C$n_visual, ' surveys.')
  prep
}
