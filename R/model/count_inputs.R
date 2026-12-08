# Build the indexed model inputs from the prepared field records

#This keeps an abundance for every population year, including years without trapping.
#Only sampled seasons need daily effort and a trapping likelihood.
prepare_count_inputs <- function(prep, forecast = FALSE,
    density_capacity = 1, abundance_max = NULL, capacity_override = NULL,
    release_mean = 4, release_max = 100L,
    growth_meanlog = 0, growth_sdlog = 0.10,
    btr_prior_mean = 1, btr_prior_sd = 0.5, bA_prior_mean = -1, bA_prior_sd = 1) {
  # Preparation issues that affect identity, capture totals or effort must be resolved.
  blocking <- c('cmr_ids', 'cmr_unknown_methods', 'original_model_issues',
    'spain_unmatched', 'spain_lookup_conflicts', 'spain_model_issues', 'spain_csv_parse_problems')
  absent_audits <- setdiff(blocking, names(prep$audit))
  if (length(absent_audits)) stop('Missing preparation audits: ', paste(absent_audits, collapse = ', '),
    '. Run prepare_turtle_data() first.')
  bad <- blocking[vapply(prep$audit[blocking], nrow, integer(1)) > 0L]
  if (length(bad)) stop('Resolve these prep$audit tables before fitting: ', paste(bad, collapse = ', '))
  oldC <- prep$Removal.const
  oldD <- prep$Removal.data
  stopifnot(is.list(oldC), is.list(oldD), length(forecast) == 1L, !is.na(forecast),
    oldC$traptypes == 4L, oldC$M >= 1L, oldC$n_days_cjs >= 2L,
    all(is.finite(c(btr_prior_mean, btr_prior_sd, bA_prior_mean, bA_prior_sd))),
    btr_prior_sd > 0, bA_prior_sd > 0)

  # Recalculate references from retained data, including when reusing a saved prep.
  # This ensures that excluded areas and deployments cannot affect the new reference.
  passive <- list(
    cjs = list(min = oldD$nr.minnows.cjs, fyke = oldD$nr.fykes.cjs, bask = oldD$nr.bask.cjs),
    rem = list(min = oldD$no_min_rem, fyke = oldD$no_fyke_rem, bask = oldD$no_bask_rem),
    sp = list(min = oldD$no_min.sp, fyke = oldD$no_fyke.sp, bask = oldD$no_bask.sp))
  if (any(vapply(unlist(passive, recursive = FALSE), is.null, logical(1))))
    stop('Prepared trap-number arrays are missing; rerun prepare_turtle_data().')
  all_counts <- unlist(passive, use.names = FALSE)
  stopifnot(all(is.finite(all_counts)), all(all_counts >= 0),
    all(all_counts == floor(all_counts)))
  areas <- c(
    oldC$pond_size.cjs,
    oldC$pond_size.rem,
    oldC$pond_size.sp
  )

  effort_values <- unlist(passive, use.names = FALSE)

  stopifnot(
    length(areas) == oldC$nsite.rem + oldC$nsite.sp + 1L,
    all(is.finite(areas)),
    all(areas > 0),
    all(is.finite(effort_values)),
    all(effort_values >= 0),
    any(effort_values > 0)
  )
  reference_mean <- prep$settings$reference_mean
  if (is.null(reference_mean)) reference_mean <- 'arithmetic'
  stopifnot(reference_mean %in% c('arithmetic', 'geometric'))
  average <- if (reference_mean == 'arithmetic') mean else function(x) exp(mean(log(x)))
  oldC$ref_pond <- average(areas)
  oldC$ref_trap <- average(effort_values[effort_values > 0])
  message('Retained-data references (', reference_mean, ' mean): waterbody area = ',
    signif(1000 * oldC$ref_pond, 7), ' m2; deployed traps = ', signif(oldC$ref_trap, 7), '.')
  for (tag in c('cjs', 'rem', 'sp')) {
    oldC[[paste0('log_area_', tag)]] <- log(oldC[[paste0('pond_size.', tag)]] / oldC$ref_pond)
    for (m in names(passive[[tag]])) {
      n <- passive[[tag]][[m]]
      on <- n
      logs <- n
      on[] <- as.integer(n > 0)
      logs[] <- 0
      logs[n > 0] <- log(n[n > 0] / oldC$ref_trap)
      oldC[[paste0(m, '_on_', tag)]] <- on
      oldC[[paste0('log_', m, '_', tag)]] <- logs
    }
  }
  oldC$btr_prior_mean <- btr_prior_mean
  oldC$btr_prior_sd <- btr_prior_sd
  oldC$bA_prior_mean <- bA_prior_mean
  oldC$bA_prior_sd <- bA_prior_sd

  # Check the complete daily CMR history and its known inclusion indicators.
  stopifnot(identical(dim(oldD$y_cat_cjs), as.integer(c(oldC$M, oldC$n_days_cjs))),
    all(oldD$y_cat_cjs %in% 1:5), length(oldC$sampled.cjs) == oldC$n_days_cjs,
    all(oldC$sampled.cjs %in% 0:1))
  if (any(oldD$y_cat_cjs[, oldC$sampled.cjs == 0, drop = FALSE] != 1))
    stop('CMR captures occur on an unsampled day.')
  captured <- rowSums(oldD$y_cat_cjs > 1) > 0
  if (is.null(oldD$w)) oldD$w <- rep(NA_real_, oldC$M)
  stopifnot(length(oldD$w) == oldC$M, all(oldD$w[!is.na(oldD$w)] %in% 0:1))
  if (any(captured & !is.na(oldD$w) & oldD$w == 0)) stop('A captured CMR turtle has w=0.')
  oldD$w[captured] <- 1
  for (nm in c('min_on_cjs', 'fyke_on_cjs', 'bask_on_cjs'))
    stopifnot(length(oldC[[nm]]) == oldC$n_days_cjs, all(oldC[[nm]] %in% 0:1))
  for (nm in c('log_min_cjs', 'log_fyke_cjs', 'log_bask_cjs'))
    stopifnot(length(oldC[[nm]]) == oldC$n_days_cjs, all(is.finite(oldC[[nm]])))

  #The four previous-capture flags define up to 16 groups. Turtles in a group
  #can share a capture probability while keeping their own observed histories.
  group <- matrix(1L, oldC$M, oldC$n_days_cjs)
  for (m in 1:4) {
    nm <- c('recp.m', 'recp.f', 'recp.b', 'recp.h')[m]
    stopifnot(identical(dim(oldC[[nm]]), dim(oldD$y_cat_cjs)), all(oldC[[nm]] %in% 0:1))
    expected <- make_recp(oldD$y_cat_cjs, m + 1L)
    if (any(oldC[[nm]] != expected)) stop('Recapture flags must use only earlier captures: ', nm)
    group <- group + as.integer(2^ (m - 1L)) * oldC[[nm]]
    oldC[[paste0('group_', nm)]] <- as.integer(((0:15) %/% 2^ (m - 1L)) %% 2)
  }
  storage.mode(group) <- 'integer'
  oldC$cmr_group <- group
  oldC$n_cmr_groups <- 16L

  # Retain only survey observations with valid indices, weather and held counts.
  visualC <- c('n_visual', 'n_visual_obs', 'n_visual_observer', 'visual_day', 'visual_held',
    'visual_survey', 'visual_observer', 'visual_max', 'temp.visual')
  if (!all(visualC %in% names(oldC)) || is.null(oldD$visual_count))
    stop('Run add_cmr_visual() before preparing the model inputs.')
  stopifnot(oldC$n_visual >= 1L, oldC$n_visual_obs >= 1L, oldC$n_visual_observer >= 2L,
    length(oldC$visual_day) == oldC$n_visual, length(oldC$visual_held) == oldC$n_visual,
    length(oldC$visual_max) == oldC$n_visual, length(oldC$temp.visual) == oldC$n_visual,
    all(is.finite(oldC$temp.visual)), length(oldD$visual_count) == oldC$n_visual_obs,
    length(oldC$visual_survey) == oldC$n_visual_obs,
    length(oldC$visual_observer) == oldC$n_visual_obs,
    all(oldC$visual_day %in% seq_len(oldC$n_days_cjs)),
    all(oldC$visual_survey %in% seq_len(oldC$n_visual)),
    all(oldC$visual_observer %in% seq_len(oldC$n_visual_observer)),
    all(is.finite(oldD$visual_count)), all(oldD$visual_count >= 0),
    all(oldD$visual_count == floor(oldD$visual_count)),
    all(oldC$visual_held >= 0), all(oldC$visual_held == floor(oldC$visual_held)))
  held <- colSums(oldD$y_cat_cjs >= 2 & oldD$y_cat_cjs <= 4)[oldC$visual_day]
  if (!identical(as.integer(held), as.integer(oldC$visual_held)))
    stop('Visual held counts no longer match CMR captures: rerun add_cmr_visual().')
  vmax <- vapply(seq_len(oldC$n_visual), function(v)
    max(oldD$visual_count[oldC$visual_survey == v]), numeric(1))
  if (!identical(as.integer(vmax), as.integer(oldC$visual_max)))
    stop('Visual count maxima no longer match the observations.')
  if (any(vmax + held > oldC$M)) stop('Augmentation is below a visual-count lower bound.')
  scaling <- prep$visual$temperature_scaling
  surveys <- prep$visual$surveys
  if (is.null(scaling) || is.null(surveys$temperature_c))
    stop('Survey weather metadata are missing; rebuild visual preparation.')
  expected_temp <- (surveys$temperature_c - scaling$reference_c) / scaling$scale_c
  if (!isTRUE(all.equal(as.numeric(expected_temp), as.numeric(oldC$temp.visual))))
    stop('Survey temperatures and model constants are misaligned.')

  # Check removal counts against methods, checks, annual totals and recorded effort.
  for (tag in c('rem', 'sp')) {
    D <- oldC[[paste0('ndays.', tag)]]
    I <- oldC[[paste0('nsite.', tag)]]
    J <- oldC[[paste0('nyears.', tag)]]
    suf <- if (tag == 'rem') '' else '.sp'
    dims <- as.integer(c(D, I, J))
    yy <- oldD[[paste0('y.', tag)]]
    nt <- oldD[[paste0('n_tot', suf)]]
    nc <- oldD[[paste0('n_cap', suf)]]
    checks <- oldD[[paste0('checked.', tag)]]
    hand <- oldD[[if (tag == 'rem') 'hand_trap_rem' else 'hand_trap.sp']]
    stopifnot(D >= 1L, I >= 1L, J >= 1L,
      identical(dim(yy), as.integer(c(D, 4, I, J))),
      identical(dim(nt), as.integer(c(I, J))), identical(dim(nc), dims),
      identical(dim(checks), dims), identical(dim(hand), dims),
      all(is.finite(yy)), all(yy >= 0), all(yy == floor(yy)),
      all(is.finite(nt)), all(is.finite(nc)), all(checks %in% 0:1), all(hand %in% 0:1),
      all(apply(yy, c(1, 3, 4), sum) == nc), all(apply(nc, c(2, 3), sum) == nt),
      identical(dim(oldC[[paste0('sampled.', tag)]]), as.integer(c(I, J))),
        all(oldC[[paste0('sampled.', tag)]] %in% 0:1))
    on <- list()
    for (m in c('min', 'fyke', 'bask')) {
      on[[m]] <- oldC[[paste0(m, '_on_', tag)]]
      logs <- oldC[[paste0('log_', m, '_', tag)]]
      stopifnot(identical(dim(on[[m]]), dims), all(on[[m]] %in% 0:1),
        identical(dim(logs), dims), all(is.finite(logs)))
    }
    if (any(nc[checks == 0] > 0)) stop('Removal captures occur on a noncheck day.')
    for (i in seq_len(I)) for (j in seq_len(J)) {
      effort <- cbind(on$min[, i, j], on$fyke[, i, j], on$bask[, i, j], hand[, i, j])
      active <- rowSums(effort) > 0
      if (oldC[[paste0('sampled.', tag)]][i, j] == 0 && (any(active) || nt[i, j] > 0))
        stop('An unsampled removal year contains effort or removals.')
      if (any(active) && !any(which(checks[, i, j] == 1) >= max(which(active))))
        stop('Final removal effort is not followed by a check.')
      last <- 0L
      for (d in which(checks[, i, j] == 1)) {
        for (m in 1:4) if (yy[d, m, i, j] > 0 && !any(effort[(last + 1L):d, m] > 0))
          stop('A removal capture has no matching effort in its check interval.')
        last <- d
      }
    }

  }

  # Pass only the common quantities used by the count model to the sparse layout.
  shared <- c('M', 'n_days_cjs', 'sampled.cjs', 'cmr_group', 'n_cmr_groups',
    'group_recp.m', 'group_recp.f', 'group_recp.b', 'group_recp.h',
    'min_on_cjs', 'fyke_on_cjs', 'bask_on_cjs', 'log_min_cjs', 'log_fyke_cjs',
    'log_bask_cjs', 'log_area_cjs', 'btr_prior_mean', 'btr_prior_sd', 'bA_prior_mean', 'bA_prior_sd',
    'n_visual', 'n_visual_obs', 'n_visual_observer', 'visual_day', 'visual_held',
    'visual_survey', 'visual_observer', 'temp.visual')
  stopifnot(all(shared %in% names(oldC)))
  #Here I turn each pond area into a maximum count. Each integer from zero to that
  #maximum gets equal prior weight, so the prior mean is half the maximum.
  if (!is.null(abundance_max))
    stop('This version has no shared abundance_max. Use abundance_max=NULL; ',
      'density_capacity and reviewed site overrides set the limits.')
  stopifnot(length(density_capacity) == 1L, is.finite(density_capacity), density_capacity > 0,
    length(release_mean) == 1L, is.finite(release_mean), release_mean > 0,
    length(release_max) == 1L, is.finite(release_max), release_max >= 0,
    release_max == floor(release_max), length(growth_meanlog) == 1L,
    is.finite(growth_meanlog), length(growth_sdlog) == 1L,
    is.finite(growth_sdlog), growth_sdlog > 0)
  habitat <- lapply(c('cjs', 'rem', 'sp'), function(tag)
    1000 * as.numeric(prep$Removal.const[[paste0('pond_size.', tag)]]))
  names(habitat) <- c('cjs', 'rem', 'sp')
  stopifnot(length(habitat$cjs) == 1L, length(habitat$rem) == oldC$nsite.rem,
    length(habitat$sp) == oldC$nsite.sp, all(is.finite(unlist(habitat))),
    all(unlist(habitat) > 0))
  site_names <- list(cjs = 'Sintra', rem = prep$sites, sp = prep$spain_sites)
  capacity_numeric <- lapply(habitat, function(a) floor(a * density_capacity))
  # This is a storage validation, not a second biological upper bound.
  if (any(!is.finite(unlist(capacity_numeric))) ||
     any(unlist(capacity_numeric) > .Machine$integer.max))
    stop('A density limit exceeds integer storage. Review the area units and density.')
  capacity <- lapply(capacity_numeric, as.integer)
  base_capacity <- capacity
  # Explicit reviewed overrides can replace a site's capacity. Nothing is raised
  # automatically merely because observed removals conflict with a proposed cap.
  if (!is.null(capacity_override)) {
    stopifnot(is.data.frame(capacity_override),
      all(c('dataset', 'site', 'capacity') %in% names(capacity_override)),
      !anyNA(capacity_override[, c('dataset', 'site', 'capacity')]),
      all(is.finite(capacity_override$capacity)), all(capacity_override$capacity >= 0),
      all(capacity_override$capacity == floor(capacity_override$capacity)),
      all(capacity_override$capacity <= .Machine$integer.max),
      !anyDuplicated(paste(capacity_override$dataset, capacity_override$site, sep = ':')))
    for (r in seq_len(nrow(capacity_override))) {
      tag <- as.character(capacity_override$dataset[r])
      if (!tag %in% names(site_names)) stop('Unknown capacity-override dataset: ', tag)
      i <- match(capacity_override$site[r], site_names[[tag]])
      if (is.na(i)) stop('Unknown capacity-override site: ', capacity_override$site[r])
      capacity[[tag]][i] <- as.integer(capacity_override$capacity[r])
    }
  }
  # The uniform normalizer and quantiles are calculated directly. No array
  # with one entry per possible population count is needed for large sites.
  C <- oldC[shared]
  C$release_max <- as.integer(release_max)
  C$release_mean <- release_mean
  C$release_prob <- 1 / (1 + release_mean)
  C$growth_meanlog <- growth_meanlog
  C$growth_sdlog <- growth_sdlog
  prior_audit <- list()
  for (tag in c('cjs', 'rem', 'sp')) {
    K <- capacity[[tag]]
    C[[paste0('capacity.', tag)]] <- K
    prior_quantile <- function(k, p) pmin(k, pmax(0, ceiling(p * (as.numeric(k) + 1)) - 1))
    prior_audit[[tag]] <- data.frame(dataset = tag, site = site_names[[tag]],
      waterbody_area_m2 = habitat[[tag]], capacity_from_area = base_capacity[[tag]],
      capacity = K, overridden = K != base_capacity[[tag]],
      prior_mean = as.numeric(K) / 2,
      prior_median = vapply(K, prior_quantile, numeric(1), p = .5),
      prior_q95 = vapply(K, prior_quantile, numeric(1), p = .95))
  }
  #Here I add unseen turtles if the site limit exceeds the current augmentation.
  #Each added row has an unknown membership and a history of zero captures.
  original_M <- C$M
  added_M <- max(0L, C$capacity.cjs - C$M)
  if (added_M > 0L) {
    history_names <- rownames(oldD$y_cat_cjs)
    oldD$y_cat_cjs <- rbind(oldD$y_cat_cjs, matrix(1L, added_M, C$n_days_cjs))
    if (!is.null(history_names)) rownames(oldD$y_cat_cjs) <-
      make.unique(c(history_names, paste0('density_aug_', seq_len(added_M))))
    oldD$w <- c(oldD$w, rep(NA_integer_, added_M))
    C$cmr_group <- rbind(C$cmr_group, matrix(1L, added_M, C$n_days_cjs))
    C$M <- C$M + added_M
    message('CMR augmentation expanded from M=', original_M, ' to M=', C$M,
      ' to cover the density limit; added ', added_M, ' all-noncapture histories.')
  }
  # Keep this explicit guard so later edits cannot silently use M as the cap.
  if (C$M < C$capacity.cjs) stop('CMR augmentation does not cover the density limit.')
  stopifnot(nrow(oldD$y_cat_cjs) == C$M, length(oldD$w) == C$M,
    nrow(C$cmr_group) == C$M)
  cmr_required <- max(sum(captured), oldC$visual_held + oldC$visual_max)
  if (cmr_required > C$capacity.cjs)
    stop('CMR observations require at least ', cmr_required, ' turtles, above capacity ',
      C$capacity.cjs, '. Review the area/capacity assumption or supply an explicit override.')

  dat <- oldD[c('y_cat_cjs', 'w', 'visual_count')]
  dat$cmr_prior_ok <- 1L
  maps <- list()
  overview <- list()
  omitted_checks <- list()
  # Build the annual calendar and capture indices for the retained removal data.
  for (tag in c('rem', 'sp')) {
    suf <- if (tag == 'rem') '' else '.sp'
    I <- oldC[[paste0('nsite.', tag)]]
    J <- oldC[[paste0('nyears.', tag)]]
    D <- oldC[[paste0('ndays.', tag)]]
    yrs <- if (tag == 'rem') prep$year_slots else prep$years_sp
    stopifnot(is.matrix(yrs), identical(dim(yrs), as.integer(c(I, J))))
    sites <- if (tag == 'rem') prep$sites else prep$spain_sites
    stopifnot(length(sites) == I)
    # Read the prepared sampling, capture and effort arrays without changing their values.
    sampled <- oldC[[paste0('sampled.', tag)]]
    nt <- oldD[[paste0('n_tot', suf)]]
    nc <- oldD[[paste0('n_cap', suf)]]
    y <- oldD[[paste0('y.', tag)]]
    checks <- oldD[[paste0('checked.', tag)]]
    hand <- oldD[[if (tag == 'rem') 'hand_trap_rem' else 'hand_trap.sp']]
    # Every annual count must fit within the stated site capacity.
    invalid <- which(nt > matrix(capacity[[tag]], I, J), arr.ind = TRUE)
    if (nrow(invalid)) {
      problems <- data.frame(dataset = tag, site = sites[invalid[, 1]],
        year = yrs[invalid], removed = nt[invalid], capacity = capacity[[tag]][invalid[, 1]])
      print(problems, row.names = FALSE)
      stop('Observed removals exceed a capacity. Review units and the capacity assumption; ',
        'use capacity_override only when a different limit is justified.')
    }
    if (any(sampled[is.na(yrs)] != 0) || any(nt[is.na(yrs)] != 0))
      stop(tag, ': nonempty data in padded year slots.')
    effort_present <- apply(oldC[[paste0('min_on_', tag)]] +
      oldC[[paste0('fyke_on_', tag)]] + oldC[[paste0('bask_on_', tag)]] + hand,
      c(2, 3), sum) > 0
    if (any(sampled == 0 & (effort_present | nt > 0)))
      stop(tag, ': an unsampled year contains effort/removals; reconcile the inputs.')
    # Allocate lists and offsets for population years, sampled seasons and checks.
    population <- list()
    seasons <- list()
    checkpoints <- list()
    annual_removed <- numeric()
    first_pop <- integer(I)
    trans_prev <- trans_next <- trans_site <- integer()
    effort <- setNames(rep(list(numeric()), 8),
      c('min_on', 'fyke_on', 'bask_on', 'log_min', 'log_fyke', 'log_bask', 'hand', 'checked'))
    flat_y <- integer()
    flat_nc <- integer()
    flat_alloc <- integer()
    totals <- integer()
    allocation_offset <- 0L
    pop_index <- matrix(NA_integer_, I, J)
    nYears <- nSample <- integer(I)
    season_first_site <- season_last_site <- integer(I)
    day_offset <- check_offset <- cell_offset <- prob_offset <- 0L
    p <- s <- 0L
    for (i in seq_len(I)) {
      # Real preparation labels year columns yr1, yr2, ... . which() retains
      # those names; positional validation must compare only integer indices.
      slots <- unname(which(!is.na(yrs[i,])))
      if (!length(slots) || !identical(slots, seq_len(length(slots))) ||
          any(diff(yrs[i, slots]) != 1))
        stop(tag, ': calendar years must be consecutive, with padding only at the end.')
      nYears[i] <- length(slots)
      first_pop[i] <- p + 1L
      calendar <- as.integer(yrs[i, slots])
      if (forecast) calendar <- c(calendar, tail(calendar, 1) + 1L)
      for (a in seq_along(calendar)) {
        p <- p + 1L
        is_forecast <- a > length(slots)
        removed <- if (is_forecast) 0 else nt[i, slots[a]]
        annual_removed[p] <- removed
        if (!is_forecast) pop_index[i, slots[a]] <- p
        population[[p]] <- data.frame(pop = p, site = i, site_name = sites[i],
          year = calendar[a], old_year_slot = if (is_forecast) NA_integer_ else slots[a],
          sampled = if (is_forecast) FALSE else sampled[i, slots[a]] == 1,
          forecast = is_forecast, removed = removed)
        if (a > 1L) {
          trans_prev <- c(trans_prev, p - 1L)
          trans_next <- c(trans_next, p)
          trans_site <- c(trans_site, i)
        }
      }
      # Only sampled seasons need daily capture calculations; unsampled years still retain abundance states.
      used <- slots[sampled[i, slots] == 1]
      if (!length(used)) stop(tag, ': site has no sampled seasons; review site inclusion.')
      nSample[i] <- length(used)
      season_first_site[i] <- s + 1L
      for (j in used) {
        # Keep trapping days through the last relevant check and verify that effort is covered.
        active <- oldC[[paste0('min_on_', tag)]][, i, j] +
          oldC[[paste0('fyke_on_', tag)]][, i, j] +
          oldC[[paste0('bask_on_', tag)]][, i, j] + hand[, i, j] > 0
        relevant <- which(active | checks[, i, j] == 1 | nc[, i, j] > 0)
        if (!length(relevant)) stop(tag, ': sampled season has no defined days.')
        ds <- max(relevant)
        #Here I drop a check only if its whole interval has zero effort and zero catches.
        #Checks with active traps and zero catches still enter the likelihood.
        original_cd <- which(checks[seq_len(ds), i, j] == 1)
        keep <- logical(length(original_cd))
        previous <- 0L
        for (q in seq_along(original_cd)) {
          day <- original_cd[q]
          keep[q] <- any(active[seq.int(previous + 1L, day)]) || nc[day, i, j] > 0
          previous <- day
        }
        dropped <- original_cd[!keep]
        if (length(dropped)) {
          omitted_checks[[length(omitted_checks) + 1L]] <- data.frame(dataset = tag,
            site = sites[i], year = as.integer(yrs[i, j]), old_day = dropped,
            reason = 'No effort in check interval and zero captures')
          checks[dropped, i, j] <- 0L
        }
        cd <- original_cd[keep]
        if (!length(cd) || (any(active) && max(cd) < max(which(active))))
          stop(tag, ': final trapping effort lacks a check.')
        if (any(nc[checks[, i, j] == 0, i, j] > 0)) stop('Positive count on a noncheck day.')
        s <- s + 1L
        Q <- length(cd)
        # Only multiple-check seasons need a count-allocation vector.
        allocation_first <- if (Q > 1L) allocation_offset + 1L else NA_integer_
        allocation_last <- if (Q > 1L) allocation_offset + Q else NA_integer_
        seasons[[s]] <- data.frame(season = s, site = i, site_name = sites[i],
          year = as.integer(yrs[i, j]), old_year_slot = j, pop = pop_index[i, j],
          D = ds, Q = Q, allocation_first = allocation_first, allocation_last = allocation_last,
          day_first = day_offset + 1L, day_last = day_offset + ds,
          check_first = check_offset + 1L, check_last = check_offset + Q,
          cell_first = cell_offset + 1L, cell_last = cell_offset + 4L * Q,
          prob_first = prob_offset + 1L, prob_last = prob_offset + 5L * Q + 1L,
          dayprob_first = prob_offset + 4L * Q + 1L, dayprob_last = prob_offset + 5L * Q)
        for (nm in names(effort)) {
          vec <- if (nm == 'hand') hand[, i, j] else if (nm == 'checked') checks[, i, j] else
            oldC[[paste0(nm, '_', tag)]][, i, j]
          effort[[nm]] <- c(effort[[nm]], as.numeric(vec[seq_len(ds)]))
        }
        yy <- matrix(y[cd, 1:4, i, j, drop = FALSE], nrow = Q, ncol = 4)
        flat_y <- c(flat_y, as.integer(t(yy)))
        flat_nc <- c(flat_nc, as.integer(nc[cd, i, j]))
        if (Q > 1L) flat_alloc <- c(flat_alloc, as.integer(nc[cd, i, j]))
        totals[s] <- nt[i, j]
        stopifnot(sum(yy) == totals[s], all(rowSums(yy) == nc[cd, i, j]))
        for (q in seq_len(Q)) {
          cc <- cell_offset + (q - 1L) * 4L + seq_len(4)
          checkpoints[[check_offset + q]] <- data.frame(
            check = check_offset + q, season = s, site = i, year = as.integer(yrs[i, j]),
            old_day = cd[q], observed_count = as.integer(nc[cd[q], i, j]),
            allocation_index = if (Q > 1L) allocation_offset + q else NA_integer_,
            cell_first = cc[1], cell_last = cc[4],
            prob_first = prob_offset + (q - 1L) * 4L + 1L,
            prob_last = prob_offset + q * 4L)
        }
        if (Q > 1L) allocation_offset <- allocation_offset + Q
        day_offset <- day_offset + ds
        check_offset <- check_offset + Q
        cell_offset <- cell_offset + 4L * Q
        prob_offset <- prob_offset + 5L * Q + 1L
      }
      season_last_site[i] <- s
    }
    # Combine the per-site pieces and create the fixed index vectors used by NIMBLE.
    pop <- do.call(rbind, population)
    sea <- do.call(rbind, seasons)
    chk <- do.call(rbind, checkpoints)
    # NIMBLE evaluates model if statements before expanding loop indices.
    # Partition observation and diagnostic groups using scalar model guards.
    single_check_season <- which(sea$Q == 1L)
    multi_check_season <- which(sea$Q > 1L)
    single_season_site <- which(nSample == 1L)
    multi_season_site <- which(nSample > 1L)
    stopifnot(setequal(c(single_check_season, multi_check_season), seq_len(s)),
      setequal(c(single_season_site, multi_season_site), seq_len(I)))
    cc <- list(nsite = I, nseason = s, npop = p, ntrans = length(trans_prev),
      ncheck = check_offset, n_alloc = allocation_offset,
      ncell = cell_offset, nprob = prob_offset, nday = day_offset,
      first_pop = first_pop, trans_prev = trans_prev,
      trans_next = trans_next, trans_site = trans_site, removed = annual_removed,
      season_first_site = season_first_site, season_last_site = season_last_site,
      n_single_check = length(single_check_season), n_multi_check = length(multi_check_season),
      single_check_season = single_check_season, multi_check_season = multi_check_season,
      n_single_season_site = length(single_season_site),
      n_multi_season_site = length(multi_season_site),
      single_season_site = single_season_site, multi_season_site = multi_season_site,
      area = oldC[[paste0('log_area_', tag)]])
    for (nm in c('site', 'pop', 'D', 'Q', 'day_first', 'day_last', 'check_first',
                'check_last', 'cell_first', 'cell_last', 'prob_first', 'prob_last')) cc[[paste0('s_',
                  nm)]] <- as.integer(sea[[nm]])
    for (nm in c('cell_first', 'cell_last', 'prob_first', 'prob_last'))
      cc[[paste0('q_', nm)]] <- as.integer(chk[[nm]])
    # Short, directly indexed group constants keep the model code readable.
    if (length(single_check_season)) {
      one <- sea[single_check_season,, drop = FALSE]
      cc$one_check <- as.integer(one$check_first)
      cc$one_cell_first <- as.integer(one$cell_first)
      cc$one_cell_last <- as.integer(one$cell_last)
      cc$one_prob_first <- as.integer(one$prob_first)
      cc$one_prob_last <- as.integer(one$prob_first + 3L)
    }
    if (length(multi_check_season)) {
      multi <- sea[multi_check_season,, drop = FALSE]
      cc$multi_cap_first <- as.integer(multi$allocation_first)
      cc$multi_cap_last <- as.integer(multi$allocation_last)
      cc$multi_prob_first <- as.integer(multi$dayprob_first)
      cc$multi_prob_last <- as.integer(multi$dayprob_last)
      # Position k in n_cap corresponds to original check multi_check[k].
      # This permits a single check loop without a nested season loop.
      cc$multi_check <- as.integer(which(!is.na(chk$allocation_index)))
      stopifnot(identical(as.integer(chk$allocation_index[cc$multi_check]),
                          seq_len(allocation_offset)),
                !anyDuplicated(cc$multi_check),
                !any(cc$multi_check %in% sea$check_first[single_check_season]))
    }
    if (length(trans_site)) cc$release_upper <- as.integer(pmin(release_max, capacity[[tag]][trans_site]))
    cc <- c(cc, effort)
    # Avoid zero-length constants that aren't referenced by a compiled branch.
    cc <- cc[lengths(cc) > 0]
    names(cc) <- paste0(names(cc), '.', tag)
    C <- c(C, cc)
    dd <- list(n_tot = totals, y = flat_y)
    if (allocation_offset > 0L) dd$n_cap <- flat_alloc
    names(dd) <- paste0(names(dd), '.', tag)
    dat <- c(dat, dd)
    no_capture_data <- pop[!pop$sampled & !pop$forecast,
      c('pop', 'site', 'site_name', 'year', 'old_year_slot', 'removed'), drop = FALSE]
    if (nrow(no_capture_data) > 0L) {
      message(tag, ': retaining annual states without a capture likelihood for: ',
        paste(paste0(no_capture_data$site_name, ' (', no_capture_data$year, ')'), collapse = '; '),
        '. Prepared removal counts are zero; this does not prove actual removals were zero.')
    }
    # Label each release by both ends of its annual interval, including gaps.
    transitions <- data.frame(transition = seq_along(trans_next), site = trans_site,
      site_name = sites[trans_site], year_from = pop$year[trans_prev],
      year_to = pop$year[trans_next], pop_from = trans_prev, pop_to = trans_next)
    maps[[tag]] <- list(population = pop, transitions = transitions, seasons = sea, checks = chk,
      no_capture_data = no_capture_data,
      site_summary = data.frame(site = sites, n_population_years = nYears,
        n_sampling_years = nSample, n_gap_years = nYears - nSample))
    overview[[tag]] <- data.frame(dataset = tag,
      old_site_years = I * J, new_seasons = s, population_states = p,
      old_day_slots = D * I * J, new_day_slots = day_offset,
      old_capture_cells = 4 * D * I * J,
      retained_capture_cells = cell_offset,
      single_check_seasons = length(single_check_season),
      multi_check_seasons = length(multi_check_season),
      allocation_count_entries = allocation_offset)
    stopifnot(sum(totals) == sum(nt), sum(flat_y) == sum(y),
      sum(annual_removed) == sum(nt), sum(flat_nc) == sum(nt),
      length(flat_alloc) == allocation_offset,
      identical(as.integer(chk$observed_count[!is.na(chk$allocation_index)]), flat_alloc))
  }
  list(constants = C, data = dat, maps = maps, overview = do.call(rbind, overview),
    metadata = list(visual_surveys = prep$visual$surveys,
      visual_temperature_scaling = prep$visual$temperature_scaling,
      ref_pond = oldC$ref_pond, ref_trap = oldC$ref_trap,
      reference_scaling = list(method = reference_mean, area_to_m2 = 1000,
        ref_pond = oldC$ref_pond, ref_pond_m2 = 1000 * oldC$ref_pond, ref_trap = oldC$ref_trap,
        area_values = "One area per original removal site, Spanish site and CMR pond",
        trap_values = "Positive passive-trap counts from original removal, Spain and CMR"),
      forecast = forecast,
      input_format = "count_spain_density_uniform_v2",
      cmr_augmentation = list(original_M = original_M, M = C$M, added = added_M,
        observed = sum(captured), reason = 'Cover the density limit without changing observed histories'),
      #The archived label gives -10 and 1. Here I record the priors used in the fitted graph.
      capture_prior = list(intercept_mean = -5, intercept_sd = 2,
        note = 'Priors on the five reference capture logits in Count_model'),
      omitted_zero_information_checks = if (length(omitted_checks)) do.call(rbind,
        omitted_checks) else data.frame(),
      population_prior = list(density_capacity = density_capacity, abundance_max = Inf,
        capacity_override = capacity_override, waterbody_area_m2 = habitat, capacity = capacity,
        initial_prior = 'Discrete uniform integer count on 0:site_capacity',
        annual_prior = 'Poisson growth plus bounded releases, normalized below capacity',
        cmr_prior = 'Beta(1,1) inclusion gives uniform N on 0:M, conditioned on N <= site_capacity',
        habitat_definition = 'Original ponds: within-water band <=50 m from edge; supplied CMR/Spain footprints',
        release_max = release_max, release_mean = release_mean, release_prob = C$release_prob,
        release_prior = 'Geometric count conditioned on 0:min(release_max,site_capacity)',
        growth_meanlog = growth_meanlog, growth_sdlog = growth_sdlog,
        abundance_audit = do.call(rbind, prior_audit))),
    initial_support = list(visual_max = oldC$visual_max))
}
