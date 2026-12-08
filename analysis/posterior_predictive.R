# Replicate seasonal removals, their timing and method, and visual counts ----

# This function selects complete posterior rows evenly across the saved chains.
# Every probability and predictive replicate in a row uses the same parameter draw.
result_ppc_rows <- function(post, n_draws, seed) {
  stopifnot(is.data.frame(post), nrow(post) > 0L,
            all(c('.chain', '.saved_iteration') %in% names(post)),
            length(n_draws) == 1L, is.finite(n_draws), n_draws >= 1,
            n_draws == floor(n_draws))
  groups <- split(seq_len(nrow(post)), post$.chain)
  if (n_draws < length(groups)) stop('Use at least one PPC draw per chain.')
  per_chain <- min(min(lengths(groups)), floor(n_draws / length(groups)))
  set.seed(seed)
  take <- unlist(lapply(groups, function(i) i[sort(sample.int(length(i), per_chain))]),
                 use.names = FALSE)
  post[take, , drop = FALSE]
}

# This function retrieves a saved scalar or indexed parameter without assuming
# that NIMBLE writes brackets around a variable with only one element.
result_ppc_draw <- function(post, stem, index = NULL) {
  name <- if (is.null(index)) stem else paste0(stem, '[', index, ']')
  if (!name %in% names(post) && identical(as.integer(index), 1L) && stem %in% names(post)) name <- stem
  if (!name %in% names(post)) stop('Missing posterior column for offline PPC: ', name)
  value <- post[[name]]
  if (length(value) != nrow(post) || any(!is.finite(value))) {
    stop('Invalid posterior values: ', name)
  }
  value
}

# This function reconstructs one season's check and method probabilities from
# its recorded daily effort. It does not simulate new effort or fill missing days.
result_ppc_season <- function(post, inputs, tag, season) {
  C <- inputs$constants
  season_map <- inputs$maps[[tag]]$seasons
  row <- season_map[season_map$season == season, , drop = FALSE]
  needed <- c('season', 'site', 'pop', 'day_first', 'day_last', 'Q')
  if (!all(needed %in% names(season_map)) || nrow(row) != 1L) {
    stop('Invalid season map for ', tag)
  }
  days <- seq.int(row$day_first, row$day_last)
  bases <- c('min_on', 'fyke_on', 'bask_on', 'log_min', 'log_fyke', 'log_bask', 'hand', 'checked')
  keys <- paste0(bases, '.', tag)
  if (!all(keys %in% names(C))) {
    stop('Missing daily effort constants: ', paste(setdiff(keys, names(C)), collapse = ', '))
  }
  effort <- lapply(keys, function(key) C[[key]][days])
  names(effort) <- bases
  if (any(!is.finite(unlist(effort)))) {
    stop('Missing/nonfinite effort for ', tag, ' season ', season)
  }
  if (any(!unlist(effort[c('min_on', 'fyke_on', 'bask_on', 'checked')]) %in% 0:1) ||
      any(effort$hand < 0)) stop('Invalid effort indicators for ', tag, ' season ', season)
  log_area <- C[[paste0('area.', tag)]][row$site]
  if (length(log_area) != 1L || !is.finite(log_area)) stop('Missing fitted log-area for ', tag)
  Q <- as.integer(row$Q)
  n_used <- nrow(post)
  if (Q < 1L || sum(effort$checked) != Q) {
    stop('Check count disagrees with the saved season map.')
  }
  probs <- cbind(result_ppc_draw(post, 'pm'), result_ppc_draw(post, 'pf'),
                 result_ppc_draw(post, 'pb'), result_ppc_draw(post, if (tag == 'sp') 'ph.sp' else 'ph'))
  if (any(probs < 0 | probs > 1)) stop('Invalid baseline capture probabilities.')
  baseline_hazard <- -log(pmax(1 - probs, 1e-12))
  bait <- result_ppc_draw(post, 'bAbait')
  bask <- result_ppc_draw(post, 'bAbask')
  traps <- result_ppc_draw(post, 'btr')
  mass <- array(0, dim = c(n_used, Q, 4L))
  block <- matrix(0, n_used, 4L)
  still_uncaught <- rep(1, n_used)
  q <- 0L
  #This loops over all days and adds the probability of first capture until the next check.
  for (d in seq_along(days)) {
    method_hazard <- cbind(effort$min_on[d] * baseline_hazard[, 1] * exp(bait * log_area + traps * effort$log_min[d]),
               effort$fyke_on[d] * baseline_hazard[, 2] * exp(bait * log_area + traps * effort$log_fyke[d]),
               effort$bask_on[d] * baseline_hazard[, 3] * exp(bask * log_area + traps * effort$log_bask[d]),
               effort$hand[d] * baseline_hazard[, 4])
    total_hazard <- rowSums(method_hazard)
    if (any(!is.finite(total_hazard))) {
      stop('Nonfinite capture hazard in offline reconstruction.')
    }
    active <- total_hazard > 0
    event <- -expm1(-total_hazard)
    small <- active & total_hazard < 1e-5
    event[small] <- total_hazard[small] * (1 - total_hazard[small] / 2 + total_hazard[small]^2 / 6)
    first_capture_weight <- numeric(n_used)
    first_capture_weight[active] <- still_uncaught[active] * event[active] / total_hazard[active]
    block <- block + method_hazard * first_capture_weight
    still_uncaught <- still_uncaught * exp(-total_hazard)
    if (effort$checked[d] == 1) {
      q <- q + 1L
      mass[, q, ] <- block
      block[,] <- 0
    }
  }
  check_mass <- matrix(0, n_used, Q)
  for (m in 1:4) check_mass <- check_mass + matrix(mass[, , m], n_used, Q)
  total <- rowSums(check_mass)
  pcap <- pmin(1, pmax(0, total))
  saved <- result_ppc_draw(post, paste0('pcap_days.', tag), season)
  if (max(abs(pcap - saved)) > 1e-8) {
    stop('Reconstructed probabilities differ from the fitted model for ', tag,
         ' season ', season, '. Check the model version and effort definitions before using these PPCs.')
  }
  # Zero-mass checks have the same neutral fallback as the fitting helper;
  # an observed positive catch in such a check is rejected below.
  check_prob <- matrix(1 / Q, n_used, Q)
  nonzero <- total > 0
  check_prob[nonzero, ] <- check_mass[nonzero, , drop = FALSE] / total[nonzero]
  method_prob <- array(.25, dim = c(n_used, Q, 4L))
  for (q in seq_len(Q)) {
    active <- check_mass[, q] > 0
    if (any(active)) {
      for (m in 1:4) method_prob[active, q, m] <- mass[active, q, m] / check_mass[active, q]
    }
  }
  list(pcap = pcap, check_prob = check_prob, method_prob = method_prob, check_mass = check_mass)
}

# This function draws one multinomial vector per posterior row. Sequential
# binomial draws give the same distribution and avoid one R call per draw.
result_ppc_multinomial <- function(size, prob) {
  prob <- as.matrix(prob)
  nr <- nrow(prob)
  nk <- ncol(prob)
  if (length(size) == 1L) size <- rep(size, nr)
  if (length(size) != nr || any(!is.finite(size) | size < 0 | size != floor(size)) ||
      any(!is.finite(prob) | prob < 0) || any(abs(rowSums(prob) - 1) > 1e-8))
    stop('Invalid multinomial PPC inputs.')
  out <- matrix(0, nr, nk)
  remaining <- size
  remaining_prob <- rowSums(prob)
  for (j in seq_len(nk - 1L)) {
    conditional <- numeric(nr)
    active <- remaining_prob > 0
    conditional[active] <- pmin(1, pmax(0, prob[active, j] / remaining_prob[active]))
    out[, j] <- rbinom(nr, remaining, conditional)
    remaining <- remaining - out[, j]
    remaining_prob <- pmax(0, remaining_prob - prob[, j])
  }
  out[, nk] <- remaining
  out
}

# This function simulates shared visible abundance once per survey, then each
# observer's count. The shared draw preserves dependence between observers.
result_ppc_visual <- function(post, inputs) {
  C <- inputs$constants
  observed <- as.numeric(inputs$data$visual_count)
  survey <- as.integer(C$visual_survey)
  observer <- as.integer(C$visual_observer)
  nv <- C$n_visual
  nr <- length(observed)
  n_used <- nrow(post)
  if (length(nv) != 1L || nv < 1L || nr < 1L || length(survey) != nr ||
      length(observer) != nr || any(!survey %in% seq_len(nv)) ||
      any(!is.finite(observed) | observed < 0 | observed != floor(observed))) {
    stop('Invalid visual-observation mapping.')
  }
  free <- availability <- visible_rep <- matrix(0, n_used, nv)
  for (v in seq_len(nv)) {
    free[, v] <- result_ppc_draw(post, 'N.free.visual', v)
    availability[, v] <- result_ppc_draw(post, 'a.visual', v)
    if (any(free[, v] < 0 | free[, v] != floor(free[, v])) ||
        any(availability[, v] < 0 | availability[, v] > 1)) {
      stop('Invalid visual posterior state.')
    }
    visible_rep[, v] <- rbinom(n_used, free[, v], availability[, v])
  }
  yrep <- discrepancy_observed <- discrepancy_rep <- matrix(0, n_used, nr)
  for (r in seq_len(nr)) {
    p <- result_ppc_draw(post, 'p.visual', observer[r])
    if (any(p < 0 | p > 1)) stop('Invalid observer detection probability.')
    v <- survey[r]
    yrep[, r] <- rbinom(n_used, visible_rep[, v], p)
    marginal <- availability[, v] * p
    expected <- free[, v] * marginal
    variance <- expected * (1 - marginal) + 1e-6
    discrepancy_observed[, r] <- (observed[r] - expected)^2 / variance
    discrepancy_rep[, r] <- (yrep[, r] - expected)^2 / variance
  }
  list(observed = discrepancy_observed, replicated = discrepancy_rep)
}

# This function calculates removal and visual PPCs after fitting. Total catches
# are simulated from abundance; timing is conditional on observed total catches,
# and method allocation is conditional on each observed check total.
result_offline_ppc <- function(post, inputs, n_draws = 1000L, seed = 20261102L) {
  draws <- result_ppc_rows(post, n_draws, seed)
  n_used <- nrow(draws)
  counts <- list()
  #here I'm comparing the observed and replicated discrepancies within each draw.
  add_pair <- function(observed, replicated, key, dataset, component, level, label) {
    if (length(observed) != n_used || length(replicated) != n_used ||
        any(!is.finite(observed)) || any(!is.finite(replicated))) {
      stop('Invalid PPC discrepancies.')
    }
    entry <- data.frame(observed = key, replicated = paste0('rep_', key),
                        dataset = dataset, component = component, level = level, label = label)
    for (chain in unique(draws$.chain)) {
      take <- draws$.chain == chain
      counts[[length(counts) + 1L]] <<- cbind(entry, data.frame(chain = chain,
        n = sum(take), greater = sum(replicated[take] > observed[take]),
        equal = sum(replicated[take] == observed[take]),
        all_zero = all(observed[take] == 0 & replicated[take] == 0)))
    }
  }
  for (tag in c('rem', 'sp')) {
    season_map <- inputs$maps[[tag]]$seasons
    check_map <- inputs$maps[[tag]]$checks
    if (!is.data.frame(season_map) || !nrow(season_map) || !is.data.frame(check_map)) {
      stop('Missing season/check maps for ', tag)
    }
    if (!all(c('check', 'season', 'cell_first', 'cell_last') %in% names(check_map))) {
      stop('Incomplete check mapping for ', tag)
    }
    dataset <- if (tag == 'sp') 'Spain' else 'Removal'
    n_seasons <- nrow(season_map)
    obs_discrepancy <- rep_discrepancy <- array(0, dim = c(n_used, n_seasons, 3L))
    total_observed <- as.numeric(inputs$data[[paste0('n_tot.', tag)]])
    y <- as.numeric(inputs$data[[paste0('y.', tag)]])
    if (length(total_observed) != n_seasons || any(!is.finite(total_observed) | total_observed < 0 |
        total_observed != floor(total_observed)) || any(!is.finite(y) | y < 0 | y != floor(y)))
      stop('Missing/invalid removal observations for ', tag)
    for (season_row in seq_len(n_seasons)) {
      s <- season_map$season[season_row]
      if (!s %in% seq_along(total_observed)) stop('Invalid season index.')
      prediction <- result_ppc_season(draws, inputs, tag, s)
      N <- result_ppc_draw(draws, paste0('N.', tag), season_map$pop[season_row])
      season_total <- total_observed[s]
      if (any(N < season_total | N != floor(N))) {
        stop('Invalid posterior abundance for ', tag, ' season ', s)
      }
      checks <- check_map[check_map$season == s, , drop = FALSE]
      checks <- checks[order(checks$check), , drop = FALSE]
      Q <- nrow(checks)
      if (Q != season_map$Q[season_row] || any(checks$cell_last - checks$cell_first != 3L)) {
        stop('Invalid four-method check blocks.')
      }
      observed_method <- t(vapply(seq_len(Q), function(q) {
        y[seq.int(checks$cell_first[q], checks$cell_last[q])]
      }, numeric(4L)))
      if (anyNA(observed_method)) {
        stop('Check cell indices are outside the saved capture vector.')
      }
      observed_check <- rowSums(observed_method)
      if (sum(observed_check) != season_total) {
        stop('Check totals do not sum to season total for ', tag, ' season ', s)
      }
      if ('observed_count' %in% names(checks) && any(checks$observed_count != observed_check)) {
        stop('Check-map totals disagree with saved catches.')
      }

      # Seasonal totals can vary in a new trapping season.
      pcap <- prediction$pcap
      expected <- N * pcap
      variance <- expected * (1 - pcap) + 1e-12
      rep_total <- rbinom(n_used, N, pcap)
      obs_discrepancy[, season_row, 1] <- (season_total - expected)^2 / variance
      rep_discrepancy[, season_row, 1] <- (rep_total - expected)^2 / variance

      #here I'm holding the observed seasonal total fixed to check when turtles were caught.
      if (any(prediction$check_prob[, observed_check > 0, drop = FALSE] <= 0)) {
        stop('Positive catches have zero check probability.')
      }
      expected_check <- prediction$check_prob * season_total
      rep_check <- result_ppc_multinomial(season_total, prediction$check_prob)
      observed_root <- matrix(sqrt(observed_check), n_used, Q, byrow = TRUE)
      obs_discrepancy[, season_row, 2] <- rowSums((observed_root - sqrt(expected_check))^2)
      rep_discrepancy[, season_row, 2] <- rowSums((sqrt(rep_check) - sqrt(expected_check))^2)

      #here I'm holding each check total fixed to compare the four capture methods.
      for (q in seq_len(Q)) {
        method_probability <- matrix(prediction$method_prob[, q, ], n_used, 4L)
        if (observed_check[q] > 0 && any(prediction$check_mass[, q] <= 0)) {
          stop('Positive catch in a zero-mass check.')
        }
        if (any(method_probability[, observed_method[q, ] > 0, drop = FALSE] <= 0)) {
          stop('Positive catches have zero method probability.')
        }
        expected_method <- method_probability * observed_check[q]
        rep_method <- result_ppc_multinomial(observed_check[q], method_probability)
        observed_root <- matrix(sqrt(observed_method[q, ]), n_used, 4L, byrow = TRUE)
        obs_discrepancy[, season_row, 3] <- obs_discrepancy[, season_row, 3] + rowSums((observed_root - sqrt(expected_method))^2)
        rep_discrepancy[, season_row, 3] <- rep_discrepancy[, season_row, 3] + rowSums((sqrt(rep_method) - sqrt(expected_method))^2)
      }
    }

    #This sums the same draw's discrepancies across seasons, first overall and then by site.
    components <- c('Total removals', 'Temporal allocation', 'Trap allocation')
    for (j in 1:3) {
      add_pair(rowSums(matrix(obs_discrepancy[, , j], n_used, n_seasons)), rowSums(matrix(rep_discrepancy[, , j], n_used, n_seasons)),
               paste0(tag, '_overall_', j), dataset, components[j], 'Overall', paste(dataset, components[j], sep = ': '))
      for (site in unique(season_map$site)) {
        take <- which(season_map$site == site)
        nm <- unique(season_map$site_name[take])
        if (length(nm) != 1L) stop('Inconsistent site names in the season map.')
        add_pair(
          rowSums(matrix(obs_discrepancy[, take, j], n_used, length(take))),
          rowSums(matrix(rep_discrepancy[, take, j], n_used, length(take))),
          paste0(tag, '_site_', site, '_', j), dataset, components[j], 'Site',
          paste(dataset, nm, sep = ': ')
        )
      }
    }
  }
  visual <- result_ppc_visual(draws, inputs)
  add_pair(rowSums(visual$observed), rowSums(visual$replicated), 'visual_overall',
           'CMR visual', 'Visual counts', 'Overall', 'CMR visual: Visual counts')
  for (r in seq_len(ncol(visual$observed))) {
    add_pair(visual$observed[, r], visual$replicated[, r], paste0('visual_observation_', r),
             'CMR visual', 'Visual counts', 'Observation', paste('Visual observation', r))
  }
  list(
    counts = dplyr::bind_rows(counts),
    draw_provenance = draws[, c('.chain', '.saved_iteration'), drop = FALSE],
    n_draws = n_used, seed = seed
  )
}
