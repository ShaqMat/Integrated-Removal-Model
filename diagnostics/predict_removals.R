#Removal predictions for the model used in the publication.

stop_check <- function(...) stop(..., call. = FALSE)

#A scalar monitor can be stored under its bare name instead of an indexed name.
draw_value <- function(draw, stem, index = NULL) {
  name <- if (is.null(index)) stem else paste0(stem, "[", index, "]")
  if (!name %in% names(draw) && identical(as.integer(index), 1L) && stem %in% names(draw)) {
    name <- stem
  }
  if (!name %in% names(draw)) stop_check("Missing monitored quantity: ", name)
  value <- as.numeric(draw[[name]])
  if (length(value) != 1L || !is.finite(value)) stop_check("Nonfinite monitored quantity: ", name)
  value
}

#This loops over all days and accumulates the probability of first capture
#until the next trap check. The four columns are minnow, fyke, basking and hand.
check_probabilities <- function(draw, inputs, tag, ss) {
  C <- inputs$constants
  days <- seq.int(ss$day_first, ss$day_last)
  getc <- function(nm) C[[paste0(nm, '.', tag)]][days]
  p <- vapply(c('pm', 'pf', 'pb', if (tag == 'sp') 'ph.sp' else 'ph'), function(nm) draw_value(draw, nm),
    numeric(1))
  if (any(p < 0 | p > 1)) stop_check('Capture probability outside [0,1].')
  #here I'm turning each daily capture probability into a hazard before adding the methods together.
  h0 <- -log(pmax(1 - p, 1e-12))
  area <- C[[paste0('area.', tag)]][ss$site]
  bait <- draw_value(draw, 'bAbait')
  bask <- draw_value(draw, 'bAbask')
  effort <- draw_value(draw, 'btr')
  h <- cbind(getc('min_on') * h0[1] * exp(bait * area + effort * getc('log_min')),
    getc('fyke_on') * h0[2] * exp(bait * area + effort * getc('log_fyke')),
    getc('bask_on') * h0[3] * exp(bask * area + effort * getc('log_bask')), getc('hand') * h0[4])
  if (any(!is.finite(h)) || any(h < 0)) stop_check('Invalid daily hazards.')
  H <- rowSums(h)
  survive <- exp(-c(0, head(cumsum(H), -1)))
  event <- -expm1(-H)
  small <- H < 1e-5
  event[small] <- H[small] * (1 - H[small] / 2 + H[small] ^ 2 / 6)
  weight <- numeric(length(H))
  nz <- H > 0
  weight[nz] <- survive[nz] * event[nz] / H[nz]
  daily <- h * weight
  checked <- getc('checked')
  ends <- which(checked == 1)
  if (length(ends) != ss$Q || !length(ends) || tail(ends, 1) > ss$D)
    stop_check('Check/season mapping does not match modeled endpoints.')
  # Original prepared inputs can retain trailing zero-effort days after a final
  # zero-information check was omitted. They contribute no capture probability.
  if (tail(ends, 1) < ss$D && any(h[seq.int(tail(ends, 1) + 1L, ss$D),, drop = FALSE] > 0))
    stop_check('Positive effort occurs after the final retained check.')
  #Two consecutive check endpoints enclose all of the intervening trapping days.
  cumulative <- matrix(apply(daily, 2, cumsum), ncol = 4)
  at <- rbind(0, cumulative[ends,, drop = FALSE])
  mass <- pmax(at[-1,, drop = FALSE] - at[-nrow(at),, drop = FALSE], 0)
  total <- sum(mass)
  if (total > 1 + 1e-8) stop_check('Capture probability exceeds one.')
  timing <- if (total > 0) rowSums(mass) / total else rep(1 / ss$Q, ss$Q)
  method <- matrix(.25, ss$Q, 4)
  ok <- rowSums(mass) > 0
  method[ok,] <- mass[ok,, drop = FALSE] / rowSums(mass)[ok]
  list(mass = mass, total = min(1, total), timing = timing, method = method, ends = ends)
}

simulate_allocation <- function(n, p, kappa = NULL) {
  if (n == 0) return(numeric(length(p)))
  if (is.null(kappa)) return(as.vector(rmultinom(1, n, p)))
  if (!is.finite(kappa) || kappa <= 0) stop_check('Invalid DM concentration.')
  active <- which(p > 0)
  y <- numeric(length(p))
  remaining <- n
  if (length(active) > 1L) for (j in seq_len(length(active) - 1L)) {
    prob <- rbeta(1, kappa * p[active[j]], kappa * sum(p[active[seq.int(j + 1L, length(active))]]))
    y[active[j]] <- rbinom(1, remaining, prob)
    remaining <- remaining - y[active[j]]
  }
  y[tail(active, 1)] <- remaining
  y
}

summarise_prediction <- function(observed, means, replicates, structural_zero = FALSE,
  within_variance = NULL) {
  #This interval comes from replicated counts. The mean comes from the analytic expectation for each draw.
  q <- unname(quantile(replicates, c(.025, .5, .975), type = 1))
  expected <- mean(means)
  sd <- if (is.null(within_variance)) stats::sd(replicates) else sqrt(
    max(0, mean(within_variance) + mean((means - expected) ^ 2)))
  difference <- observed - expected
  standardized <- if (sd > 0) difference / sd else if (abs(difference) < 1e-10) NA_real_ else sign(
    difference) * Inf
  data.frame(observed = observed, expected_mean = expected, predictive_l95 = q[1],
    predictive_median = q[2], predictive_u95 = q[3],
    observed_minus_expected = difference, predictive_sd = sd, standardized_residual = standardized,
    outside_pointwise_95 = observed < q[1] || observed > q[3], structural_zero = structural_zero,
    informative = sd > 0, stringsAsFactors = FALSE)
}

calculate_predictions <- function(inputs, draws, seed) {
  set.seed(seed)
  B <- nrow(draws)
  result <- list()
  method_totals <- list()
  seasons_out <- list()
  dm <- isTRUE(inputs$constants$use_dm == 1L) ||
    identical(inputs$metadata$allocation_model, 'dirichlet_multinomial')
  if (dm && !all(c('kappa_timing', 'kappa_method') %in% colnames(draws))) stop_check(
    'DM samples lack concentration parameters.')
  for (tag in c('rem', 'sp')) {
    sea <- inputs$maps[[tag]]$seasons
    checks <- inputs$maps[[tag]]$checks
    if (is.null(sea)) stop_check('The input snapshot lacks compact removal maps.')
    for (j in seq_len(nrow(sea))) {
      ss <- sea[j,]
      Q <- ss$Q
      y <- matrix(inputs$data[[paste0('y.', tag)]][ss$cell_first:ss$cell_last], ncol = 4, byrow = TRUE)
      totals <- rowSums(y)
      nt <- sum(y)
      ci <- which(checks$season == ss$season)
      ci <- ci[order(checks$check[ci])]
      if (length(ci) != Q || any(checks$observed_count[ci] != totals)) stop_check(
        'Observed checks and capture cells disagree.')
      cell_mean <- cell_rep <- fixed_check_mean <- fixed_check_rep <- cell_variance <-
        fixed_check_variance <- array(0, c(B, Q, 4))
      fixed_season_mean <- fixed_season_rep <- check_variance <- fixed_season_variance <- matrix(0, B, Q)
      method_variance <- fixed_method_variance <- matrix(0, B, 4)
      season_variance <- numeric(B)
      possible <- matrix(FALSE, Q, 4)
      for (b in seq_len(B)) {
        draw <- draws[b,]
        p <- check_probabilities(draw, inputs, tag, ss)
        N <- draw_value(draw, paste0('N.', tag), ss$pop)
        if (N < nt || N != floor(N)) stop_check(
          'Saved abundance is incompatible with observed seasonal removals.')
        if (nt > 0 && p$total == 0) stop_check(
          'Positive observed catches have zero modeled seasonal probability.')
        possible <- possible | p$mass > 0
        cell_mean[b,,] <- N * p$mass
        muq <- N * rowSums(p$mass)
        season_variance[b] <- N * p$total * (1 - p$total)
        #Here the turtle can be caught in any check and method, or remain uncaught for the season.
        if (dm) {
          kt <- draw_value(draw, 'kappa_timing')
          km <- draw_value(draw, 'kappa_method')
          nrep <- rbinom(1, N, p$total)
          timing <- simulate_allocation(nrep, p$timing, kt)
          for (q in seq_len(Q)) cell_rep[b, q,] <- simulate_allocation(timing[q], p$method[q,], km)
          factq <- N * (N - 1) * p$total ^ 2 * p$timing * (kt * p$timing + 1) / (kt + 1)
          check_variance[b,] <- factq + muq - muq ^ 2
          covq <- (N * (N - 1) * p$total ^ 2 * kt / (kt + 1) - N ^ 2 * p$total ^ 2) *
            outer(p$timing, p$timing)
          diag(covq) <- 0
          for (m in 1:4) {
            pm <- p$method[, m]
            cell_variance[b,, m] <- muq * pm * (1 - pm) + factq * pm * (1 - pm) / (km + 1) +
              check_variance[b,] * pm ^ 2
            method_variance[b, m] <- sum(cell_variance[b,, m]) + sum(covq * outer(pm, pm))
          }
          fixed_season_variance[b,] <- nt * p$timing * (1 - p$timing) * (nt + kt) / (1 + kt)
        } else {
          prob <- c(as.vector(t(p$mass)), max(0, 1 - sum(p$mass)))
          capture <- as.vector(rmultinom(1, N, prob))
          cell_rep[b,,] <- matrix(capture[seq_len(Q * 4)], ncol = 4, byrow = TRUE)
          check_variance[b,] <- N * rowSums(p$mass) * (1 - rowSums(p$mass))
          cell_variance[b,,] <- N * p$mass * (1 - p$mass)
          method_variance[b,] <- N * colSums(p$mass) * (1 - colSums(p$mass))
          fixed_season_variance[b,] <- nt * p$timing * (1 - p$timing)
        }
        #Here I'm holding the observed season total fixed to check the allocation of captures across checks.
        fixed_season_mean[b,] <- nt * p$timing
        fixed_season_rep[b,] <- simulate_allocation(nt, p$timing,
          if (dm) draw_value(draw, 'kappa_timing') else NULL)
        for (q in seq_len(Q)) {
          if (totals[q] > 0 && sum(p$mass[q,]) == 0) stop_check(
            'Positive check catches have zero modeled probability.')
          #This time the check total stays fixed and only the capture method varies.
          fixed_check_mean[b, q,] <- totals[q] * p$method[q,]
          fixed_check_rep[b, q,] <-
            simulate_allocation(totals[q], p$method[q,],
            if (dm) draw_value(draw, 'kappa_method') else NULL)
          fixed_check_variance[b, q,] <- totals[q] * p$method[q,] * (1 - p$method[q,]) *
            if (dm)(totals[q] + km) / (1 + km) else 1
        }
        for (m in 1:4) fixed_method_variance[b, m] <- sum(fixed_check_variance[b,, m])
      }
      ends <- as.integer(checks$old_day[ci])
      starts <- c(1L, head(ends, -1) + 1L)
      if (any(ends - starts + 1 < 1)) stop_check('Non-increasing check day mapping.')
      base <- data.frame(dataset = tag, site_name = ss$site_name, year = ss$year, season = ss$season,
        stringsAsFactors = FALSE)
      add <- function(target, q, m, obs, mu, rep, zero, variance) {
        result[[length(result) + 1L]] <<-
          cbind(base, target = target, check = q, interval_start_day = starts[q],
          interval_end_day = ends[q], interval_days = ends[q] - starts[q] + 1L,
          observation_unit = if (
            ends[q] == starts[q]) 'one-day check interval' else 'multi-day check interval',
          method = m, summarise_prediction(obs, mu, rep, zero, variance))
      }
      for (q in seq_len(Q)) {
        uu <- matrix(cell_mean[, q,], nrow = B)
        rr <- matrix(cell_rep[, q,], nrow = B)
        add('unconditional_check', q, 'all', totals[q], rowSums(uu), rowSums(rr), !any(possible[q,]),
          check_variance[, q])
        add('conditional_timing', q, 'all', totals[q], fixed_season_mean[, q], fixed_season_rep[, q],
          !any(possible[q,]), fixed_season_variance[, q])
        for (m in 1:4) {
          name <- c('Minnow', 'Fyke', 'Basking', 'Hand')[m]
          add('unconditional_method_cell', q, name, y[q, m], cell_mean[, q, m], cell_rep[, q, m],
            !possible[q, m], cell_variance[, q, m])
          add('conditional_method_cell', q, name, y[q, m], fixed_check_mean[, q, m],
            fixed_check_rep[, q, m], !possible[q, m], fixed_check_variance[, q, m])
        }
      }
      for (m in 1:4) for (target in c('unconditional_method_total', 'conditional_method_total')) {
        mu <- if (target == 'unconditional_method_total') cell_mean[,, m] else fixed_check_mean[,, m]
        rep <- if (target == 'unconditional_method_total') cell_rep[,, m] else fixed_check_rep[,, m]
        method_totals[[length(method_totals) + 1L]] <-
          cbind(base, target = target, method = c('Minnow', 'Fyke', 'Basking', 'Hand')[m],
          summarise_prediction(sum(y[, m]), rowSums(matrix(mu, nrow = B)),
            rowSums(matrix(rep, nrow = B)), !any(possible[, m]),
            if (target == 'unconditional_method_total') method_variance[, m] else fixed_method_variance[,
              m]))
      }
      seasons_out[[length(seasons_out) + 1L]] <- cbind(base, target = 'unconditional_season_total',
        checks = Q, summarise_prediction(nt, apply(cell_mean, 1, sum), apply(cell_rep, 1, sum),
          !any(possible), season_variance))
    }
  }
  if (!length(result)) stop_check('There are no modeled removal seasons to inspect.')
  list(checks = do.call(rbind, result), methods = do.call(rbind, method_totals),
    seasons = do.call(rbind, seasons_out), dm = dm)
}
