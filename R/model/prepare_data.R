# Combine Sintra, original removal and Spanish data before constructing the model inputs

#Here I'm combining the three datasets and calculating the shared area and trap references.
prepare_turtle_data <- function(data_dir = 'data/raw', cfg = turtle_prep_settings()) {
  # Check calendars and preparation choices before reading any workbook.
  stopifnot(cfg$check_rule %in% c('legacy', 'capture_dates_and_final'),
    cfg$reference_mean %in% c('arithmetic', 'geometric'),
    length(cfg$n_aug) == 1L, is.finite(cfg$n_aug), cfg$n_aug >= 1,
    cfg$n_aug == floor(cfg$n_aug), cfg$cmr_start <= cfg$cmr_end,
    is.finite(cfg$cmr_area_m2), cfg$cmr_area_m2 > 0,
    length(cfg$spain_years) > 0L, all(diff(cfg$spain_years) == 1),
    all(is.finite(cfg$spain_area_m2[cfg$spain_sites])), all(cfg$spain_area_m2[cfg$spain_sites] > 0))
  cmr <- prepare_cmr(data_dir, cfg)
  rem <- prepare_original(data_dir, cfg)
  sp <- prepare_spain(data_dir, cfg)
  a <- rem$arrays
  b <- sp$arrays
  country_levels <- sort(unique(rem$country[!is.na(rem$country)]))
  country <- match(rem$country, country_levels)

  # Keep the observed histories, effort and rectangular annual bookkeeping.
  # The rectangular removal arrays are compacted before a NIMBLE model is built.
  C <- list(M = cmr$M, n_days_cjs = ncol(cmr$y),
    recp.m = cmr$recp[[1]], recp.f = cmr$recp[[2]],
    recp.b = cmr$recp[[3]], recp.h = cmr$recp[[4]],
    sampled.cjs = unname(cmr$sampled), pond_size.cjs = cfg$cmr_area_m2 / 1000,
    sampled.rem = a$sampled, nsite.rem = a$I, ndays.rem = a$D, nyears.rem = a$J,
    pond_size.rem = rem$area, n_country = length(country_levels), country = country,
    Portugal = match('Portugal', country_levels), traptypes = 4L,
    sampled.sp = b$sampled, nsite.sp = b$I, ndays.sp = b$D, nyears.sp = b$J, pond_size.sp = sp$area)
  d <- list(y_cat_cjs = cmr$y, w = cmr$w,
    nr.bask.cjs = as.numeric(cmr$effort$bask),
    nr.fykes.cjs = as.numeric(cmr$effort$fyke), nr.minnows.cjs = as.numeric(cmr$effort$min),
    y.rem = a$y, n_cap = a$n_cap, n_tot = a$n_tot,
    no_min_rem = a$effort$min, no_fyke_rem = a$effort$fyke, no_bask_rem = a$effort$bask,
    hand_trap_rem = a$hand, checked.rem = a$checked,
    y.sp = b$y, n_cap.sp = b$n_cap, n_tot.sp = b$n_tot,
    no_min.sp = b$effort$min, no_fyke.sp = b$effort$fyke, no_bask.sp = b$effort$bask,
    hand_trap.sp = b$hand, checked.sp = b$checked)

  # Recompute references from retained data. Area gives each removal site and
  # Sintra one value; trap number pools positive counts across method/site/day cells.
  # Arithmetic means average those values directly; geometric means average their logs.
  areas <- c(C$pond_size.cjs, C$pond_size.rem, C$pond_size.sp)
  counts <- unlist(
    c(cmr$effort, a$effort, b$effort),
    use.names = FALSE
  )
  stopifnot(all(is.finite(areas)), all(areas > 0), all(is.finite(counts)),
    all(counts >= 0), any(counts > 0))
  ref_mean <- if (cfg$reference_mean == 'arithmetic') mean else function(x) exp(mean(log(x)))
  C$ref_pond <- ref_mean(areas)
  C$ref_trap <- ref_mean(counts[counts > 0])
  for (tag in c('cjs', 'rem', 'sp')) {
    C[[paste0('log_area_', tag)]] <- log(C[[paste0('pond_size.', tag)]] / C$ref_pond)
    effort <- switch(tag, cjs = cmr$effort, rem = a$effort, sp = b$effort)
    for (m in names(effort)) {
      n <- effort[[m]]
      on <- n
      logs <- n
      on[] <- as.integer(n > 0)
      logs[] <- 0
      logs[n > 0] <- log(n[n > 0] / C$ref_trap)
      C[[paste0(m, '_on_', tag)]] <- on
      C[[paste0('log_', m, '_', tag)]] <- logs
    }
  }

  # Retain audits and source records, then attach the survey weather and counts.
  audit <- c(cmr$audit, rem$audit, sp$audit)
  out <- list(Removal.const = C, Removal.data = d,
    sites = rem$sites, sites_df = tibble(Pond = rem$sites, Country = rem$country),
    year_slots = rem$years, day_index = rem$meta %>% rename(Pond = Site),
    spain_sites = sp$sites, years_sp = sp$years, spain_years = cfg$spain_years,
    spanish_site_year_meta = sp$meta,
    cmr_dates = cmr$dates, capture_records = list(cmr = cmr$records, rem = rem$records, sp = sp$records),
    audit = audit, audit_summary = tibble(table = names(audit), rows = vapply(audit, nrow, integer(1))),
    reference_scaling = list(method = cfg$reference_mean, area_to_m2 = 1000,
      ref_pond = C$ref_pond, ref_pond_m2 = 1000 * C$ref_pond, ref_trap = C$ref_trap,
      area_values = 'One area per original removal site, Spanish site and CMR pond',
      trap_values = 'Positive passive-trap counts from original removal, Spain and CMR'),
    settings = cfg)
  out$overview <- tibble(dataset = c('CMR unique observed', 'Original removal', 'Spain removal'),
    turtles = c(sum(rowSums(cmr$obs > 1) > 0), sum(a$n_tot), sum(b$n_tot)))
  out <- add_cmr_visual(out, data_dir, n_aug = cfg$n_aug, observers = cfg$visual_observers)
  print(out$overview)
  message('Prepared capture totals and effort. Inspect prep$audit_summary; ',
          'prepare_count_inputs() checks readiness for the model.')
  out
}
