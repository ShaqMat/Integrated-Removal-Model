# Optional checks of the likelihoods, samplers and complete model on small datasets

# This function checks that the compact season node equals the original likelihood.
# It checks one and several observations, zero catches, impossible captures and
# checks delayed after deployment, and can also compile the distribution and a toy model.
check_season_likelihood <- function(compile = TRUE) {
  make_case <- function(D, checked, no_effort = FALSE) {
    zero <- rep(0, D)
    on <- if (no_effort) zero else rep(c(1, 1, 0), length.out = D)
    capture_checks(D, sum(checked), on, 1 - on, zero, zero, zero, zero,
      .2, zero, checked, .03, .05, .01, .02, -1, -1.2, .7)
  }
  # This reference is the original total/check/method factorisation.
  original_density <- function(x, packed, N) {
    Q <- length(x) / 4L
    y <- matrix(x, nrow = 4L)
    totals <- colSums(y)
    answer <- dbinom(sum(x), N, tail(packed, 1), log = TRUE)
    if (Q > 1L) answer <- answer + dmultinom(totals, prob = packed[4L * Q + seq_len(Q)], log = TRUE)
    for (q in seq_len(Q))
      answer <- answer + dmultinom(y[, q], prob = packed[(q - 1L) * 4L + 1:4], log = TRUE)
    answer
  }
  set.seed(2347)
  cases <- list(make_case(1L, 1), make_case(3L, c(0, 0, 1)),
    make_case(6L, c(0, 1, 0, 0, 1, 1)), make_case(4L, rep(1, 4)))
  # Fully inactive effort must produce probability one for no captures.
  inactive <- capture_checks(3L, 2L, rep(0, 3), rep(0, 3), rep(0, 3),
    rep(0, 3), rep(0, 3), rep(0, 3), 0, rep(0, 3), c(0, 1, 1),
    .03, .05, .01, .02, -1, -1.2, .7)
  cases[[length(cases) + 1L]] <- inactive
  evaluate <- function(density, random, combine) {
    for (p in cases) {
      Q <- (length(p) - 1L) / 5L
      probability <- combine(p, as.integer(Q))
      stopifnot(max(abs(probability - p[seq_len(4L * Q)] * rep(p[4L * Q + seq_len(Q)], each = 4L))) < 1e-12)
      for (N in c(0, 1, 20)) {
        for (total in unique(c(0, min(N, 2)))) {
          x <- as.numeric(rmultinom(1, total, probability))
          got <- density(x, probability, tail(p, 1), N, log = TRUE)
          expected <- original_density(x, p, N)
          stopifnot(isTRUE(all.equal(got, expected, tolerance = 1e-10)))
        }
        generated <- random(1, probability, tail(p, 1), N)
        stopifnot(length(generated) == 4L * Q, all(generated >= 0),
          all(generated == floor(generated)), sum(generated) <= N,
          is.finite(density(generated, probability, tail(p, 1), N, log = TRUE)))
      }
      impossible <- numeric(4L * Q)
      impossible[1] <- 3
      stopifnot(identical(as.numeric(density(impossible, probability, tail(p, 1), 2, log = TRUE)), -Inf))
    }
    stopifnot(density(numeric(8), combine(inactive, 2L), tail(inactive, 1), 20, log = TRUE) == 0)
  }
  evaluate(dremoval_season, rremoval_season, season_cell_probabilities)
  if (compile) {
    compiled_density <- compileNimble(dremoval_season)
    compiled_random <- compileNimble(rremoval_season)
    compiled_combine <- compileNimble(season_cell_probabilities)
    evaluate(compiled_density, compiled_random, compiled_combine)
    # A one-check season remains a four-dimensional observation, not a scalar.
    code <- nimbleCode({
      N ~ dpois(20)
      cell_prob[1:4] <- season_cell_probabilities(packed[1:6], 1)
      y[1:4] ~ dremoval_season(cell_prob[1:4], packed[6], N)
    })
    model <- nimbleModel(code, constants = list(packed = cases[[1L]]),
      data = list(y = c(1, 0, 0, 0)), inits = list(N = 20), check = TRUE)
    stopifnot(is.finite(model$calculate()))
    conf <- configureMCMC(model, monitors = 'N', useConjugacy = FALSE)
    mcmc <- buildMCMC(conf)
    cm <- compileNimble(model)
    mc <- compileNimble(mcmc, project = model)
    runMCMC(mc, niter = 20, nburnin = 0, nchains = 1, setSeed = 2348,
      samples = TRUE, summary = FALSE)
    stopifnot(is.finite(cm$calculate()))
  }
  message('Compact seasonal likelihood matches the original binomial/multinomial layers.')
  invisible(TRUE)
}

#Here I compare the daily and check-level capture probabilities on small known cases.
check_count_helpers <- function(compile = TRUE) {
  set.seed(1947)
  removal_fun <- capture_checks
  cmr_fun <- cmr_capture_probabilities
  if (compile) {
    removal_fun <- compileNimble(capture_checks)
    cmr_fun <- compileNimble(cmr_capture_probabilities)
  }

  # Calculate daily competing hazards and then aggregate first captures by check.
  reference <- function(a) {
    h0 <- -log(pmax(1e-12, 1 - c(a$pm, a$pf, a$pb, a$ph)))
    h <- cbind(
      a$min_on * h0[1] * exp(a$bAbait * a$log_area + a$btr * a$log_min),
      a$fyke_on * h0[2] * exp(a$bAbait * a$log_area + a$btr * a$log_fyke),
      a$bask_on * h0[3] * exp(a$bAbask * a$log_area + a$btr * a$log_bask),
      a$hand * h0[4])
    H <- rowSums(h)
    survived <- exp(-c(0, head(cumsum(H), -1)))
    day <- matrix(0, a$D, 4)
    positive <- H > 0
    day[positive,] <- h[positive,, drop = FALSE] / H[positive] *
      (survived[positive] * (-expm1(-H[positive])))
    check_days <- which(a$checked == 1)
    starts <- c(1L, head(check_days, -1L) + 1L)
    mass <- t(vapply(seq_len(a$Q), function(q)
      colSums(day[starts[q]:check_days[q],, drop = FALSE]), numeric(4)))
    totals <- rowSums(mass)
    total <- sum(totals)
    methods <- matrix(.25, a$Q, 4)
    methods[totals > 0,] <- mass[totals > 0,, drop = FALSE] / totals[totals > 0]
    c(as.vector(t(methods)), if (total > 0) totals / total else rep(1 / a$Q, a$Q), total)
  }

  # Include delayed checks, one day, no trapping, hand-only days and tiny hazards.
  for (case in 1:7) {
    D <- if (case == 7L) 1L else 7L
    checks <- if (D == 1L) 1 else if (case == 2L) c(rep(0, 6), 1) else c(0, 1, 0, 1, 0, 0, 1)
    a <- list(D = D, Q = as.integer(sum(checks)),
      min_on = rep(c(1, 1, 0), length.out = D), fyke_on = rep(c(0, 1, 1), length.out = D),
      bask_on = rep(1, D), log_min = runif(D, -1, 1), log_fyke = runif(D, -1, 1),
      log_bask = runif(D, -1, 1), log_area = .3, hand = rep(c(0, 1), length.out = D),
      checked = checks, pm = .2, pf = .07, pb = .04, ph = .02, bAbait = -.8, bAbask = -1.1, btr = 1.2)
    if (case == 3L) {
      a$min_on[] <- 0
      a$fyke_on[] <- 0
      a$bask_on[] <- 0
      a$hand[] <- 0
    }
    if (case == 4L) {
      a$pm <- 1e-10
      a$pf <- 1e-10
      a$pb <- 1e-10
      a$ph <- 1e-10
    }
    if (case == 5L) {
      a$min_on[] <- 0
      a$fyke_on[] <- 0
      a$bask_on[] <- 0
      a$hand[] <- 1
    }
    if (case == 6L) {
      a$pm <- .999
      a$pf <- .8
      a$pb <- .7
      a$hand[] <- 0
    }
    actual <- do.call(removal_fun, a)
    expected <- reference(a)
    stopifnot(length(actual) == 5 * a$Q + 1L, all(is.finite(actual)),
      all(actual >= 0), all(actual <= 1 + 1e-12), max(abs(actual - expected)) < 1e-10)
    if (case == 5L) stopifnot(abs(tail(actual, 1) - (1 - (1 - a$ph)^D)) < 1e-10)
  }

  # Check each recapture combination. Hand capture remains possible on sampled CMR days.
  for (g in 0:15) {
    flags <- as.integer(intToBits(g))[1:4]
    q <- plogis(c(-4, -4.2, -4.4, -5) + flags * c(.4, -.2, .3, .5))
    a <- list(qm = q[1], qf = q[2], qb = q[3], qh = q[4],
      min_on = 1, fyke_on = 1, bask_on = 0, log_min = .2, log_fyke = -.1,
      log_bask = 0, log_area = .3, bAbait = -.8, bAbask = -1.1, btr = 1.2)
    h <- -log(pmax(1e-12, 1 - q)) * c(
      exp(a$bAbait * a$log_area + a$btr * a$log_min),
      exp(a$bAbait * a$log_area + a$btr * a$log_fyke), 0, 1)
    expected <- c(exp(-sum(h)), (-expm1(-sum(h))) * h / sum(h))
    actual <- do.call(cmr_fun, a)
    stopifnot(length(actual) == 5L, max(abs(actual - expected)) < 1e-10,
      abs(sum(actual) - 1) < 1e-12)
  }
  message('Count helpers pass direct daily first-capture and CMR probability checks.')
  invisible(TRUE)
}

# This function creates a small prepared dataset without reading any workbooks.
# It includes a single-year site, an annual gap, and a sampled season with zero captures.

# These small checks need no field data. They test both removal datasets.
make_count_toy <- function(layout = c('mixed', 'single_last', 'all_single', 'no_transitions', 'one_day')) {
  layout <- match.arg(layout)
  M <- 2L
  T <- 3L
  D <- 4L
  I <- 2L
  J <- 3L
  sampled <- matrix(c(1L, 1L, 0L, 0L, 0L, 1L), I, J)
  years <- matrix(c(2018L, 2018L, NA, 2019L, NA, 2020L), I, J)
  y <- array(0, c(D, 4L, I, J))
  on <- checked <- array(0, c(D, I, J))
  for (i in seq_len(I)) for (j in seq_len(J)) if (sampled[i, j] == 1L) {
    on[, i, j] <- 1
    checked[, i, j] <- c(0, 1, 0, 1)
    if (!(i == 2L && j == 3L)) y[2, 1, i, j] <- 1
    if (i == 1L) {
      checked[, i, j] <- c(0, 0, 0, 1)
      y[2, 1, i, j] <- 0
      y[4, 1, i, j] <- 1
    }
  }
  if (layout == 'single_last') checked[, 2, 3] <- c(0, 0, 0, 1)
  if (layout == 'all_single') {
    for (i in seq_len(I)) for (j in seq_len(J)) if (sampled[i, j] == 1L) {
      totals <- colSums(y[,, i, j])
      y[,, i, j] <- 0
      y[D,, i, j] <- totals
      checked[, i, j] <- c(0, 0, 0, 1)
    }
  }
  if (layout == 'no_transitions') {
    years[, 2:3] <- NA_integer_
    sampled[, 2:3] <- 0L
    on[,, 2:3] <- 0
    checked[,, 2:3] <- 0
    y[,,, 2:3] <- 0
  }
  if (layout == 'one_day') {
    # One daily capture cell and one recorded observer exercise singleton indexing.
    y <- array(apply(y, c(2, 3, 4), sum), c(1L, 4L, I, J))
    on <- array(apply(on, c(2, 3), max), c(1L, I, J))
    checked <- on
    D <- 1L
  }
  yc <- matrix(1, M, T)
  yc[1, 1] <- 2
  dates <- as.Date('2025-07-10') + 0:2
  C <- list(M = M, n_days_cjs = T, sampled.cjs = c(1, 0, 1),
    recp.m = matrix(c(0, 0, 1, 0, 1, 0), M, T), recp.f = matrix(0, M, T),
    recp.b = matrix(0, M, T), recp.h = matrix(0, M, T),
    nsite.rem = I, ndays.rem = D, nyears.rem = J, sampled.rem = sampled, traptypes = 4L,
    pond_size.cjs = .005, pond_size.rem = c(.05, .08),
    n_visual = 1L, n_visual_obs = 2L, n_visual_observer = 2L, visual_day = 3L,
    visual_held = 0L, visual_survey = c(1L, 1L), visual_observer = c(1L, 2L),
    visual_max = 1L, temp.visual = .4)
  dat <- list(y_cat_cjs = yc, w = c(1, NA), nr.minnows.cjs = c(1, 0, 1),
    nr.fykes.cjs = c(0, 0, 0), nr.bask.cjs = c(0, 0, 0),
    y.rem = y, n_cap = array(apply(y, c(1, 3, 4), sum), c(D, I, J)),
    n_tot = matrix(apply(y, c(3, 4), sum), I, J), no_min_rem = on,
    no_fyke_rem = on * 0, no_bask_rem = on * 0, hand_trap_rem = on * 0,
    checked.rem = checked, visual_count = c(1, 0))
  if (layout == 'one_day') {
    C$n_visual_obs <- 1L
    C$visual_survey <- 1L
    C$visual_observer <- 1L
    dat$visual_count <- 1L
  }
  sites <- c('one_year', 'gap_year')
  dimnames(years) <- list(site = sites, slot = paste0('yr', seq_len(J)))
  p <- list(Removal.const = C, Removal.data = dat, sites = sites, year_slots = years,
    settings = turtle_prep_settings(), cmr_dates = dates,
    audit = list(cmr_ids = data.frame(), cmr_unknown_methods = data.frame(),
      original_model_issues = data.frame()),
    visual = list(surveys = data.frame(survey = 1L, Date = dates[3], cmr_day = 3L,
      temperature_c = 27, temp_scaled = .4),
      temperature_scaling = list(reference_c = 25, scale_c = 5)))
  C <- p$Removal.const
  d <- p$Removal.data
  for (nm in c('nsite', 'ndays', 'nyears', 'sampled', 'pond_size')) C[[paste0(nm,
    '.sp')]] <- C[[paste0(nm, '.rem')]]
  for (nm in c('y', 'checked')) d[[paste0(nm, '.sp')]] <- d[[paste0(nm, '.rem')]]
  for (nm in c('n_cap', 'n_tot')) d[[paste0(nm, '.sp')]] <- d[[nm]]
  for (nm in c('no_min', 'no_fyke', 'no_bask', 'hand_trap')) d[[paste0(nm, '.sp')]] <- d[[paste0(nm, '_rem')]]
  p$Removal.const <- C
  p$Removal.data <- d
  p$spain_sites <- c('Spain_one', 'Spain_gap')
  p$years_sp <- p$year_slots
  for (nm in c('spain_unmatched', 'spain_lookup_conflicts', 'spain_model_issues',
    'spain_csv_parse_problems')) p$audit[[nm]] <- data.frame()
  p
}

check_count_preparation <- function() {
  for (layout in c('mixed', 'single_last', 'all_single', 'no_transitions', 'one_day')) {
    p <- make_count_toy(layout)
    z <- prepare_count_inputs(p)
    for (tag in c('rem', 'sp')) {
      stopifnot(sum(z$data[[paste0('n_tot.', tag)]]) == 2,
        all(z$constants[[paste0('capacity.', tag)]] == c(50, 80)),
        !any(grepl('initial_N_log_norm', names(z$constants))))
    }
    stopifnot(z$data$cmr_prior_ok == 1, z$constants$capacity.cjs == 5, z$constants$M == 5,
      z$metadata$cmr_augmentation$added == 3,
      all(z$data$y_cat_cjs[3:5,] == 1), all(is.na(z$data$w[3:5])),
      all(z$constants$cmr_group[3:5,] == 1),
      !any(grepl('size|psi_prior_b|initial_N_prob', names(z$constants))),
      !any(grepl('size', names(z$data))), identical(names(z$maps), c('rem', 'sp')))
  }

  # A large pond uses the density limit directly, without the previous 100,000
  # ceiling. Changing the limit never changes observed capture records.
  p <- make_count_toy()
  p$Removal.const$pond_size.sp[1] <- 1451.793
  z <- prepare_count_inputs(p)
  stopifnot(z$constants$capacity.sp[1] == 1451793,
    is.infinite(z$metadata$population_prior$abundance_max),
    identical(z$data$y_cat_cjs[seq_len(nrow(p$Removal.data$y_cat_cjs)),],
              p$Removal.data$y_cat_cjs),
    inherits(try(prepare_count_inputs(p, abundance_max = 100000), silent = TRUE), 'try-error'))

  # Removing a true zero-information check must not remove observed zero catches
  # at positive effort, nor delay an informative preceding check.
  p <- make_count_toy()
  p$Removal.data$no_min.sp[, 2, 3] <- c(1, 0, 0, 1)
  p$Removal.data$checked.sp[, 2, 3] <- 1
  z <- prepare_count_inputs(p)
  checks <- subset(z$maps$sp$checks, site == 2 & year == 2020)
  stopifnot(identical(checks$old_day, c(1L, 4L)),
    nrow(z$metadata$omitted_zero_information_checks) == 2L,
    all(checks$observed_count == 0L))

  # A contradictory cap errors; an explicit documented override works.
  p <- make_count_toy()
  p$Removal.const$pond_size.sp[1] <- .0001
  stopifnot(inherits(try(prepare_count_inputs(p), silent = TRUE), 'try-error'))
  z <- prepare_count_inputs(p, capacity_override = data.frame(dataset = 'sp', site = 'Spain_one',
    capacity = 5L))
  stopifnot(z$constants$capacity.sp[1] == 5L,
    subset(z$metadata$population_prior$abundance_audit, dataset == 'sp')$overridden[1])

  # Spanish files need no length column. A documented hand campaign stays on
  # every campaign day and is not invented in years with passive trapping only.
  folder <- tempfile('spanish_fixture_')
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  traps <- data.frame(Estacion = c('hand18', 'fyke20'), Localidad = c('La Safor', 'La Safor'),
    TipoTrampa = c('A mano', 'Nasa'), Colocada = c('01/07/2018', '01/07/2020'),
    Retirada = c('03/07/2018', '04/07/2020'))
  captures <- data.frame(Fecha = c('02/07/2018', '04/07/2020'),
    `Estacion muestreo` = c('hand18', 'fyke20'), Especie = 'Trachemys scripta', check.names = FALSE)
  write.csv(traps, file.path(folder, 'Spanish Trap infromation data.csv'), row.names = FALSE)
  write.csv(captures, file.path(folder, 'Spanish capture data.csv'), row.names = FALSE)
  cfg <- turtle_prep_settings()
  cfg$spain_sites <- 'La Safor'
  cfg$spain_years <- 2018:2020
  sp <- prepare_spain(folder, cfg)
  stopifnot(sum(sp$arrays$n_tot) == 2, all(sp$arrays$hand[1:3, 1, 1] == 1),
            all(sp$arrays$hand[1:4, 1, 3] == 1), identical(as.integer(sp$arrays$sampled), c(1L, 0L, 1L)),
    !any(grepl('size', names(sp))), !any(grepl('size', names(sp$audit))))
  unlink(folder, recursive = TRUE)
  message('Spanish count preparation, capacity checks, sparse calendars and no-effort compaction passed.')
  invisible(TRUE)
}

# This function checks the compact histories against the original daily-state
# likelihood and full small-model conditionals, including a binding capacity.
check_cmr_visual_samplers <- function(compile = TRUE) {
  old_interfaces <- nimbleOptions('buildInterfacesForCompiledNestedNimbleFunctions')
  on.exit(nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions = old_interfaces), add = TRUE)
  nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions = TRUE)
  code <- nimbleCode({
    psi ~ dbeta(1, 1)
    phi <- .9
    for (g in 1:G) for (d in 1:D) for (k in 1:5) pcapcat[g, (d - 1) * 5 + k] <- pp[g, (d - 1) * 5 + k]
    for (h in 1:n_cmr_profiles) cmr_prob[h, 1:D, 1:5] <- cmr_profile_probabilities(
      pcapcat[1:G, 1:(D * 5)], cmr_profile_groups[h, 1:D], D)
    for (i in 1:M) {
      last_day[i] ~ dcmr_lastday(psi, phi, D)
      y_cat_cjs[i, 1:D] ~ dcmr_observation(last_day[i], cmr_prob[cmr_profile[i], 1:D, 1:5],
        sampled.cjs[1:D], D)
    }
    cmr_abundance[1:(n_visual + 1)] <- cmr_abundance_counts(last_day[1:M], visual_day[1:n_visual], M,
      D, n_visual)
    N.cjs <- cmr_abundance[1]
    cmr_prior_ok ~ dbern(step(capacity.cjs - N.cjs))
    for (v in 1:n_visual) {
      N.visual[v] <- cmr_abundance[v + 1]
      N.free.visual[v] <- N.visual[v] - visual_held[v]
      a.visual[v] <- aa[v]
      V.visual[v] ~ dbin(a.visual[v], N.free.visual[v])
    }
    for (o in 1:2) p.visual[o] <- po[o]
    for (r in 1:4) visual_count[r] ~ dbin(p.visual[visual_observer[r]], V.visual[visual_survey[r]])
  })
  pptest <- array(rep(c(.6, .1, .1, .1, .1), each = 64), c(16, 4, 5))
  pptest[2,,] <- matrix(rep(c(.4, .25, .15, .1, .1), each = 4), 4, 5)
  pp <- t(vapply(1:16, function(g) as.vector(t(pptest[g,,])), numeric(20)))
  C <- list(G = 16L, D = 4L, M = 4L, n_days_cjs = 4L, n_visual = 2L, pp = pp,
    cmr_group = rbind(rep(1, 4), c(1, 1, 2, 2), rep(1, 4), rep(1, 4)),
    cmr_profile = c(1, 2, 1, 1), cmr_profile_groups = rbind(rep(1, 4), c(1, 1, 2, 2)), n_cmr_profiles = 2L,
    sampled.cjs = c(1, 0, 1, 1), visual_day = c(1, 3), visual_held = c(0, 1), capacity.cjs = 3,
    aa = c(.5, .7), po = c(.6, .8), visual_observer = c(1L, 2L, 1L, 2L), visual_survey = c(1L, 1L, 2L, 2L))
  y <- matrix(1, 4, 4)
  y[2, 3] <- 2
  model <- nimbleModel(code, constants = C,
    data = list(y_cat_cjs = y, cmr_prior_ok = 1, visual_count = c(1, 2, 1, 1)),
    inits = list(psi = .6, last_day = c(4, 4, 4, 0), V.visual = c(2, 2)), check = TRUE)
  stopifnot(is.finite(model$calculate()))
  conf <- configureMCMC(model, nodes = NULL, monitors = c('N.cjs', 'last_day', 'V.visual'))
  install_cmr_visual_samplers(conf, model, C)
  mcmc <- buildMCMC(conf)
  norm <- function(x) {
    z <- exp(x - max(x))
    z / sum(z)
  }
  verify <- function(mm, mod) {
    for (i in 1:4) {
      old <- mod$last_day[i]
      reference <- vapply(0:4, function(r) {
        mod$last_day[i] <- r
        mod$calculate()
      }, numeric(1))
      mod$last_day[i] <- old
      mod$calculate()
      analytic <- mm$samplerFunctions[[i]]$historyProbabilities()
      stopifnot(max(abs(analytic - norm(reference))) < 1e-10)
      if (i == 4 && mod$N.cjs == C$capacity.cjs) stopifnot(analytic[1] == 1)
    }
    for (v in 1:2) {
      old <- mod$V.visual[v]
      reference <- vapply(0:3, function(r) {
        mod$V.visual[v] <- r
        mod$calculate()
      }, numeric(1))
      mod$V.visual[v] <- old
      mod$calculate()
      analytic <- mm$samplerFunctions[[4 + v]]$visibleProbabilities()
      stopifnot(max(abs(analytic - norm(reference))) < 1e-10)
    }
  }
  verify(mcmc, model)
  # A second state checks freely changing abundance below capacity.
  model$last_day <- c(4, 4, 0, 0)
  model$V.visual <- c(2, 1)
  model$calculate()
  verify(mcmc, model)
  model$last_day <- c(4, 4, 4, 0)
  model$V.visual <- c(2, 2)
  model$calculate()
  # Integrating psi gives equal marginal count weights, then the cap keeps 0:3.
  nn <- 0:3
  base_count_mass <- choose(4, nn) * beta(nn + 1, 4 - nn + 1)
  stopifnot(max(abs(base_count_mass / sum(base_count_mass) - 1 / length(nn))) < 1e-14)
  # Compare the compact last-day mass with the complete original w/z joint mass.
  for (r in 0:4) {
    z <- as.integer(1:4 <= r)
    original <- dbinom(as.integer(r > 0), 1, .6, log = TRUE) +
      sum(dbinom(z[2:4], 1, .9 * z[1:3], log = TRUE))
    stopifnot(abs(dcmr_lastday(r, .6, .9, 4, log = TRUE) - original) < 1e-12)
    for (i in 1:4) {
      old_obs <- sum(vapply(1:4, function(d) {
        if (z[d] == 0 || C$sampled.cjs[d] == 0) return(if (y[i, d] == 1) 0 else -Inf)
        log(pptest[C$cmr_group[i, d], d, y[i, d]])
      }, numeric(1)))
      new_obs <- dcmr_observation(y[i,], r, cmr_profile_probabilities(pp, C$cmr_group[i,], 4),
        C$sampled.cjs, 4, log = TRUE)
      stopifnot(isTRUE(all.equal(old_obs, new_obs)))
    }
  }
  if (compile) {
    cm <- compileNimble(model)
    mc <- compileNimble(mcmc, project = model)
    verify(mc, cm)
    runMCMC(mc, niter = 40, nburnin = 0, thin = 1, nchains = 1, setSeed = 938, samples = TRUE, summary = FALSE)
    stopifnot(is.finite(cm$calculate()), cm$N.cjs <= 3, cm$last_day[2] >= 3)
  }
  message('Compact CMR histories, abundance prior and visual conditionals passed.')
  invisible(TRUE)
}

# Check the normalized count priors, bounded annual process and sampler calculations.
check_capacity_population <- function(compile = TRUE) {
  # These checks include zero abundance, a tight cap and an extreme Poisson lower tail.
  for (K in c(0, 1, 20, 100)) {
    probabilities <- vapply(0:K, function(n) dflat_count(n, K), numeric(1))
    stopifnot(abs(sum(probabilities) - 1) < 1e-10,
      max(abs(probabilities - 1 / (K + 1))) < 1e-12,
      dflat_count(K + 1, K) == 0, dflat_count(-1, K) == 0)
    for (mu in c(0, .2, 30, 1e5)) {
      R <- min(K, 2)
      probabilities <- vapply(R:K, function(n)
        dpois_plus_release(n, mu, R, K), numeric(1))
      stopifnot(abs(sum(probabilities) - 1) < 1e-8)
      draws <- replicate(100, rpois_plus_release(1, mu, R, K))
      stopifnot(all(draws >= R), all(draws <= K), all(draws == floor(draws)))
    }
  }
  # Check the uniform prior mean with reproducible draws and its large-site mass.
  set.seed(7351)
  K <- 20
  prior_draws <- replicate(5000, rflat_count(1, K))
  stopifnot(abs(mean(prior_draws) - K / 2) < .4,
    abs(dflat_count(1451793, 1451793) - 1 / 1451794) < 1e-14)

  # A two-year model allows the exact release conditional to be checked by enumeration.
  code <- nimbleCode({
    lambda ~ dlnorm(0, sdlog = .1)
    N[1] ~ dflat_count(capacity)
    releases ~ drelease_count(release_upper, release_prob)
    growth_mean <- lambda * (N[1] - removed[1])
    N[2] ~ dpois_plus_release(growth_mean, releases, capacity)
    for (j in 1:2) y[j] ~ dbin(.35, N[j])
  })
  C <- list(capacity = 20, release_upper = 5, release_prob = .2,
            removed = c(3, 2))
  model <- nimbleModel(code, constants = C, data = list(y = c(3, 2)),
    inits = list(lambda = .95, N = c(12, 9), releases = 1), check = TRUE)
  conf <- configureMCMC(model, monitors = c('lambda', 'N', 'releases'),
                        useConjugacy = FALSE, print = FALSE)
  conf$removeSamplers('releases')
  conf$addSampler('releases', type = sampler_release_count,
    control = list(nextNode = 'N[2]', meanNode = 'growth_mean', upper = 5,
                 priorProb = .2, upperPopulation = 20))
  releaseSamplerIndex <- length(conf$getSamplers())
  controls <- list(abundanceNodes = c('N[1]', 'N[2]'), releaseNodes = 'releases',
    lambdaNode = 'lambda', removed = c(3, 2), upperPopulation = 20,
    scale = .02, initialScale = 2, adaptUntil = 10L)
  conf$addSampler(c('lambda', 'N[1]', 'N[2]'), type = sampler_growth_path, control = controls)
  growthSamplerIndex <- length(conf$getSamplers())
  for (mode in 1:2) conf$addSampler(
    if (mode == 1) c('N[1]', 'N[2]') else c('N[1]', 'N[2]', 'releases'),
    type = sampler_population_path, control = list(abundanceNodes = c('N[1]', 'N[2]'),
      releaseNodes = 'releases', lambdaNode = 'lambda', removed = c(3, 2),
      upperPopulation = 20, mode = mode, upper = 5, scale = 2, adaptUntil = 10L))
  mm <- buildMCMC(conf)
  norm_weights <- function(x) {
    p <- exp(x - max(x))
    p / sum(p)
  }
  # The normalizer depends on releases and therefore must appear in the conditional.
  lh <- vapply(0:5, function(r) {
    model$releases <- r
    model$calculate()
  }, numeric(1))
  model$releases <- 1
  model$calculate()
  expected <- norm_weights(lh)
  oldN <- c(12, 9)
  newN <- c(11, 8)
  oldLambda <- .95
  newLambda <- 1.02
  expected_ratio <- log(newLambda / oldLambda) +
    dpois_plus_release(oldN[2], oldLambda * (oldN[1] - 3), 1, 20, log = TRUE) -
    dpois_plus_release(newN[2], newLambda * (newN[1] - 3), 1, 20, log = TRUE)
  verify <- function(mc) {
    stopifnot(max(abs(mc$samplerFunctions[[releaseSamplerIndex]]$releaseProbabilities() - expected)) < 1e-9,
      abs(mc$samplerFunctions[[growthSamplerIndex]]$logProposalRatio(
        oldN, newN, oldLambda, newLambda) - expected_ratio) < 1e-9)
  }
  verify(mm)
  if (compile) {
    cm <- compileNimble(model)
    mc <- compileNimble(mm, project = model)
    verify(mc)
    runMCMC(mc, niter = 50, nburnin = 0, nchains = 1, thin = 1, setSeed = 7352,
            samples = TRUE, summary = FALSE)
    stopifnot(is.finite(cm$calculate()), all(cm$N <= 20), all(cm$N >= c(3, 2)))
  }
  message('Capacity priors, normalized transitions and joint population samplers pass.')
  invisible(TRUE)
}

# This function checks the whole compact graph before a long field-data run.
# No Spanish field files are needed: the toy includes both removal datasets.
check_count_model <- function(compile = TRUE) {
  # Build difficult small layouts without compiling each one separately.
  for (layout in c('mixed', 'one_day', 'no_transitions', 'all_single')) {
    inputs <- prepare_count_inputs(make_count_toy(layout))
    spec <- count_build_constants(inputs)
    model <- nimbleModel(Count_model, constants = spec$constants,
      dimensions = spec$dimensions, data = spec$data, inits = count_model_inits(inputs), check = TRUE)
    stopifnot(is.finite(model$calculate()))
    nodes <- model$getNodeNames()
    stopifnot(!any(grepl('^(z\\[|w\\[|nrep|yrep|x[.]cjs)', nodes)))
  }
  if (compile) {
    inputs <- prepare_count_inputs(make_count_toy())
    fit <- build_count_fit(inputs, seed = 8731, path_adapt_until = 10L)
    draws <- runMCMC(fit$Cmcmc, niter = 80, nburnin = 20, nchains = 1, thin = 1,
      setSeed = 8732, samples = TRUE, summary = FALSE)
    stopifnot(all(is.finite(draws)), is.finite(fit$Cmodel$calculate()),
      all(draws[, 'N.cjs'] <= inputs$constants$capacity.cjs))
    for (tag in c('rem', 'sp')) {
      pop <- inputs$maps[[tag]]$population
      for (j in seq_len(nrow(pop))) stopifnot(
        all(draws[, paste0('N.', tag, '[', j, ']')] >= pop$removed[j]),
        all(draws[, paste0('N.', tag, '[', j, ']')] <= inputs$constants[[paste0('capacity.',
          tag)]][pop$site[j]]))
    }
  }
  message('Complete count-only CMR/removal/Spain model checks passed.')
  invisible(TRUE)
}

# This function runs the small numerical and compiled checks as a separate task.
check_count_workflow <- function(compile = TRUE) {
  old <- nimbleOptions('buildInterfacesForCompiledNestedNimbleFunctions')
  on.exit(nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions = old), add = TRUE)
  nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions = TRUE)
  check_count_preparation()
  check_count_helpers(compile = compile)
  check_season_likelihood(compile = compile)
  check_cmr_visual_samplers(compile = compile)
  check_capacity_population(compile = compile)
  check_count_model(compile = compile)
  invisible(TRUE)
}
