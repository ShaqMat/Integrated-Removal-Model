# Initial states, monitored parameters and compilation

#This gives each chain a starting abundance that can account for its observed catches.
count_model_inits <- function(inputs) {
  C <- inputs$constants
  observed <- rowSums(inputs$data$y_cat_cjs > 1) > 0
  lower <- max(sum(observed), C$visual_held + inputs$initial_support$visual_max)
  upper <- min(C$M, C$capacity.cjs)
  if (lower > upper) stop('The CMR observations exceed capacity or augmentation.')
  initialN <- min(upper, lower + sample.int(max(1L, upper - lower + 1L), 1L) - 1L)
  last <- numeric(C$M)
  last[observed] <- C$n_days_cjs
  extra <- initialN - sum(observed)
  if (extra > 0L) {
    candidates <- which(!observed)
    last[candidates[sample.int(length(candidates), extra)]] <- C$n_days_cjs
  }
  free <- initialN - C$visual_held
  visible <- pmin(free, pmax(inputs$initial_support$visual_max, round(free * .5)))
  out <- list(a.pm = -10, a.pf = -10, a.pb = -10, a.ph = -10, a.ph.sp = -10,
    beta.m = 0, beta.f = 0, beta.b = 0, beta.h = 0, btr = 1, bAbait = -1, bAbask = -1,
    psi = min(.99, max(.01, (initialN + .5) / (C$M + 1))), last_day = last,
    alpha.visual = 0, beta.temp.visual = 0, sigma.visual = .3,
    u.raw.visual = rep(0, C$n_visual), p.visual = rep(.5, C$n_visual_observer),
    V.visual = visible)
  # Initial paths are dispersed starting values, not an extra population prior.
  for (tag in c('rem', 'sp')) {
    pop <- inputs$maps[[tag]]$population
    N <- numeric(nrow(pop))
    R <- pmin(round(C$release_mean), C[[paste0('release_upper.', tag)]])
    for (site in seq_len(C[[paste0('nsite.', tag)]])) {
      rows <- which(pop$site == site)
      cap <- C[[paste0('capacity.', tag)]][site]
      observedN <- pop$removed[rows]
      first_min <- min(cap, max(observedN[1L] + 1L, sum(observedN)))
      N[rows[1L]] <- min(cap, first_min + floor(runif(1, 0, max(1, cap - first_min + 1))))
      if (length(rows) > 1L) for (j in 2:length(rows)) {
        t <- match(rows[j], C[[paste0('trans_next.', tag)]])
        remaining <- N[rows[j - 1L]] - observedN[j - 1L]
        if (remaining == 0) {
          # With no survivors, only releases can supply the next population.
          R[t] <- max(R[t], observedN[j])
          if (R[t] > C[[paste0('release_upper.', tag)]][t])
            stop('No valid starting path after complete removal at ', pop$site_name[rows[j]],
                 '; check capacity and annual removals.')
          N[rows[j]] <- R[t]
        } else {
          N[rows[j]] <- min(cap, max(observedN[j] + 1, remaining + R[t]))
        }
      }
    }
    out[[paste0('N.', tag)]] <- N
    out[[paste0('lambda.', tag)]] <- exp(rnorm(C[[paste0('nsite.', tag)]], 0, .03))
    if (length(R)) out[[paste0('releases.', tag)]] <- R
  }
  out
}

#These are the parameters saved in each chain for the predictions and diagnostics.
Count.parameters <- c('a.pm', 'a.pf', 'a.pb', 'a.ph', 'a.ph.sp', 'pm', 'pf', 'pb', 'ph', 'ph.sp',
  'beta.m', 'beta.f', 'beta.b', 'beta.h', 'pm.recp', 'pf.recp', 'pb.recp', 'ph.recp',
  'btr', 'bAbait', 'bAbask', 'trapday_hazard_ratio', 'area_double_hazard_bait',
  'area_double_hazard_bask', 'psi', 'N.cjs', 'alpha.visual', 'beta.temp.visual',
  'sigma.visual', 'u.visual', 'a.visual.ref', 'odds_ratio.temp.visual', 'a.visual',
  'p.visual', 'V.visual', 'N.visual', 'N.free.visual', 'N.rem', 'N.sp',
  'lambda.rem', 'lambda.sp', 'releases.rem', 'releases.sp', 'pcap_days.rem', 'pcap_days.sp')

# This function supplies only constants used by the compact graph. Singleton
# indexed constants receive unused padding for compatibility with NIMBLE 1.1.0.
count_build_constants <- function(inputs) {
  if (!identical(inputs$metadata$input_format, 'count_spain_density_uniform_v2'))
    stop('Prepare new inputs with this workflow; old model inputs are not interchangeable.')
  captured <- rowSums(inputs$data$y_cat_cjs > 1) > 0
  if (!is.null(inputs$data$w) && any(!captured & !is.na(inputs$data$w)))
    stop('The compact history model expects unobserved augmented membership to be unknown; ',
         'resolve fixed membership on an all-noncapture row before fitting.')
  scalar <- c('M', 'n_days_cjs', 'n_cmr_groups', 'log_area_cjs', 'n_visual',
    'n_visual_obs', 'n_visual_observer', 'capacity.cjs', 'growth_meanlog', 'growth_sdlog',
    'release_prob', 'btr_prior_mean', 'btr_prior_sd', 'bA_prior_mean', 'bA_prior_sd')
  vectors <- c('sampled.cjs', 'min_on_cjs', 'fyke_on_cjs', 'bask_on_cjs',
    'log_min_cjs', 'log_fyke_cjs', 'log_bask_cjs', 'group_recp.m', 'group_recp.f',
    'group_recp.b', 'group_recp.h', 'visual_day', 'visual_held', 'visual_survey',
    'visual_observer', 'temp.visual')
  local_scalar <- c('nsite', 'nseason', 'ntrans')
  local_vector <- c('first_pop', 'capacity', 'trans_site',
    'trans_prev', 'trans_next', 'removed', 'release_upper', 's_D', 's_Q', 's_site', 's_pop',
    's_day_first', 's_day_last', 's_cell_first', 's_cell_last', 's_prob_first', 's_prob_last',
    'min_on', 'fyke_on', 'bask_on', 'log_min', 'log_fyke', 'log_bask', 'area', 'hand', 'checked')
  for (tag in c('rem', 'sp')) {
    scalar <- c(scalar, paste0(local_scalar, '.', tag))
    vectors <- c(vectors, paste0(local_vector, '.', tag))
  }
  needed <- c(scalar, vectors)
  for (tag in c('rem', 'sp')) if (inputs$constants[[paste0('ntrans.', tag)]] == 0L)
    needed <- setdiff(needed, paste0(c('trans_site', 'trans_prev', 'trans_next', 'release_upper'), '.', tag))
  missing <- setdiff(needed, names(inputs$constants))
  if (length(missing)) stop('Missing constants: ', paste(missing, collapse = ', '))
  C <- inputs$constants[needed]
  # Only distinct observed recapture trajectories need probability matrices.
  groups <- inputs$constants$cmr_group
  keys <- apply(groups, 1L, paste, collapse = ',')
  unique_keys <- unique(keys)
  profile_groups <- groups[match(unique_keys, keys),, drop = FALSE]
  C$cmr_profile <- as.integer(match(keys, unique_keys))
  if (nrow(profile_groups) == 1L) profile_groups <- profile_groups[c(1L, 1L),, drop = FALSE]
  C$n_cmr_profiles <- nrow(profile_groups)
  C$cmr_profile_groups <- profile_groups
  C$n_visual_storage <- max(2L, C$n_visual)
  dimensions <- list(cmr_profile_groups = as.integer(dim(profile_groups)),
    cmr_profile = as.integer(length(C$cmr_profile)))
  #NIMBLE 1.1.0 can treat a one-day slice as a scalar. Here I add one unused
  #storage slot and keep the actual number of trapping days at one.
  for (tag in c('rem', 'sp')) {
    day_names <- paste0(c('min_on', 'fyke_on', 'bask_on', 'log_min', 'log_fyke', 'log_bask',
                         'hand', 'checked'), '.', tag)
    first <- C[[paste0('s_day_first.', tag)]]
    last <- C[[paste0('s_day_last.', tag)]]
    pieces <- setNames(lapply(day_names, function(x) numeric()), day_names)
    next_position <- 1L
    for (s in seq_along(first)) {
      idx <- seq.int(first[s], last[s])
      for (nm in day_names) {
        value <- C[[nm]][idx]
        if (length(value) == 1L) value <- c(value, 0)
        pieces[[nm]] <- c(pieces[[nm]], value)
      }
      C[[paste0('s_day_first.', tag)]][s] <- next_position
      next_position <- next_position + max(2L, length(idx))
      C[[paste0('s_day_last.', tag)]][s] <- next_position - 1L
    }
    C[day_names] <- pieces
  }
  for (nm in intersect(vectors, names(C))) {
    x <- as.vector(C[[nm]])
    if (length(x) < 2L) x <- if (length(x)) rep(x, 2L) else c(0, 0)
    C[[nm]] <- x
    dimensions[[nm]] <- as.integer(length(x))
  }
  # Arrays whose bounds can collapse to one still have their declared dimensions.
  dimensions$last_day <- C$M
  dimensions$y_cat_cjs <- c(C$M, C$n_days_cjs)
  dimensions$pcapcat <- c(C$n_cmr_groups, C$n_days_cjs * 5L)
  dimensions$cmr_prob <- c(C$n_cmr_profiles, C$n_days_cjs, 5L)
  data <- inputs$data[c('y_cat_cjs', 'visual_count', 'y.rem', 'y.sp')]
  data$cmr_prior_ok <- 1L
  list(constants = C, dimensions = dimensions, data = data)
}

#Here I'm building the graph, installing the history and population samplers,
#and compiling the model and MCMC for one worker.
build_count_fit <- function(inputs, seed = 20261102, block_capture = TRUE,
    block_population = TRUE, path_scale = 50, path_adapt_until = 10000L, growth_scale = .01) {
  set.seed(seed)
  spec <- count_build_constants(inputs)
  model <- nimbleModel(Count_model, constants = spec$constants,
    dimensions = spec$dimensions, data = spec$data, inits = count_model_inits(inputs), check = TRUE)
  lp <- model$calculate()
  if (!is.finite(lp)) {
    nodes <- model$getNodeNames(stochOnly = TRUE, includeData = TRUE)
    logs <- vapply(nodes, function(n) model$getLogProb(n), numeric(1))
    print(data.frame(node = nodes[!is.finite(logs)], log_probability = logs[!is.finite(logs)]))
    stop('Initial model density is not finite; do not sample.')
  }
  monitors <- Count.parameters
  for (tag in c('rem', 'sp')) if (inputs$constants[[paste0('ntrans.', tag)]] == 0L)
    monitors <- setdiff(monitors, paste0('releases.', tag))
  conf <- configureMCMC(model, monitors = monitors, enableWAIC = FALSE, useConjugacy = FALSE, print = FALSE)
  sampler_constants <- inputs$constants
  sampler_constants$cmr_profile <- spec$constants$cmr_profile
  install_cmr_visual_samplers(conf, model, sampler_constants)
  if (block_capture) {
    target <- c('a.pm', 'a.pf', 'a.pb', 'a.ph', 'a.ph.sp', 'btr', 'bAbait', 'bAbask')
    conf$removeSamplers(target)
    conf$addSampler(target = target, type = 'RW_block', control = list(adaptive = TRUE, scale = .02))
  }
  if (block_population) install_population_samplers(conf, model, inputs,
    path_scale = path_scale, path_adapt_until = path_adapt_until, growth_scale = growth_scale)
  message('Compact graph: ', length(model$getNodeNames()), ' nodes; ',
    length(conf$getSamplers()), ' samplers after custom updates are installed.')
  rmcmc <- buildMCMC(conf)
  cm <- compileNimble(model)
  mc <- compileNimble(rmcmc, project = model)
  list(model = model, conf = conf, mcmc = rmcmc, Cmodel = cm, Cmcmc = mc,
    path_adapt_until = if (block_population) path_adapt_until else 0L)
}
