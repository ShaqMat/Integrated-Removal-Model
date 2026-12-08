# Posterior rows and full-chain summaries ----

# This function reads a completed chain and checks its saved output format.
# Checkpoint parts are refused because several parts from one chain are not
# independent chains, and their rows may overlap or omit burn-in intervals.
result_read_chain <- function(file) {
  if (grepl("^part_[0-9]+[.]rds$", basename(file), ignore.case = TRUE)) {
    stop("Select completed chain files, not part_*.rds checkpoint files.")
  }
  obj <- readRDS(file)
  if (!is.list(obj) || is.null(obj$samples)) {
    stop("Expected a saved list containing samples: ", file)
  }
  if (!is.null(obj$end_iteration) && !is.null(obj$niter) &&
      obj$end_iteration < obj$niter) {
    stop("This file contains an unfinished chain: ", file)
  }
  if (!identical(obj$model_version, "count_spain_density_uniform_v2")) {
    stop("This analysis requires completed count_spain_density_uniform_v2 chains: ", file)
  }
  schedule <- c(obj$niter, obj$nburnin, obj$thin)
  if (length(schedule) != 3L || any(!is.finite(schedule)) ||
      any(schedule != floor(schedule)) || obj$niter <= obj$nburnin ||
      obj$nburnin < 0 || obj$thin < 1 ||
      (obj$niter - obj$nburnin) %% obj$thin != 0) {
    stop("Missing or invalid iteration, burn-in or thinning metadata: ", file)
  }
  if (length(obj$seed) != 1L || !is.finite(obj$seed)) {
    stop("A saved chain seed is required to check independent runs: ", file)
  }
  x <- obj$samples
  if (!is.matrix(x)) x <- as.matrix(x)
  if (!is.numeric(x) || nrow(x) < 4L || is.null(colnames(x))) {
    stop("Missing or invalid sample matrix in ", file)
  }
  colnames(x) <- gsub("[[:space:]]", "", colnames(x))
  if (anyDuplicated(colnames(x))) stop("Duplicate parameter names in ", file)
  if (!all(is.finite(x))) stop("Nonfinite saved draws in ", file)
  if (nrow(x) != (obj$niter - obj$nburnin) / obj$thin) {
    stop("The saved sample count does not match this completed chain's metadata: ", file)
  }
  forbidden <- grepl("(^|[.])size([.]|\\[|$)|^x[.]cjs", colnames(x))
  if (any(forbidden)) stop("Size-dependent parameters found in a count-only chain: ", file)
  # Burn-in was already discarded in the saved chains.
  extra <- settings$discard_saved
  if (length(extra) != 1L || !is.numeric(extra) || !is.finite(extra) ||
      extra < 0 || extra != floor(extra) || nrow(x) - extra < 4L) {
    stop("Too few draws remain or discard_saved is invalid.")
  }
  obj$nburnin <- obj$nburnin + extra * obj$thin
  obj$samples <- x[seq.int(extra + 1L, nrow(x)), , drop = FALSE]
  obj
}

# This function keeps all draws for numerical summaries without keeping all
# full chain matrices in RAM. Plotting rows are selected equally across chains.
result_collect <- function(files, inputs_file, n_plot_draws, block_size = 24L) {
  cache_dir <- tempfile("posterior_blocks_")
  if (!dir.create(cache_dir)) stop("Could not create the temporary directory for the chains.")
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)
  expected_hash <- unname(tools::md5sum(inputs_file))
  cache <- draws <- meta <- list()
  first_columns <- prior <- version <- n_saved <- schedule <- input_hash <- NULL
  if (anyDuplicated(normalizePath(files, winslash = "/", mustWork = TRUE)))
    stop("Select each completed chain file only once.")
  for (k in seq_along(files)) {
    message("Reading completed chain ", k, " of ", length(files), "...")
    obj <- result_read_chain(files[k])
    #here I'm checking the hash the sampler saved for the exact count inputs.
    if (!identical(obj$input_hash, expected_hash)) {
      stop("The completed chain and count inputs come from different fits: ", files[k])
    }
    x <- obj$samples
    if (k == 1L) {
      first_columns <- colnames(x)
      n_saved <- nrow(x)
      prior <- obj$population_prior
      version <- obj$model_version
      input_hash <- obj$input_hash
      schedule <- c(obj$niter, obj$nburnin, obj$thin)
      blocks <- split(first_columns, ceiling(seq_along(first_columns) / block_size))
    } else {
      if (!setequal(colnames(x), first_columns) || nrow(x) != n_saved) {
        stop("Chain columns or retained lengths differ; reconcile the chain files first.")
      }
      if (!identical(obj$model_version, version) ||
          !identical(obj$population_prior, prior) ||
          !identical(obj$input_hash, input_hash) ||
          !identical(c(obj$niter, obj$nburnin, obj$thin), schedule)) {
        stop("The selected files have different model versions, input hashes, population priors or sampling schedules.")
      }
    }
    #This splits the parameters into blocks so the diagnostics can use every saved draw.
    cache[[k]] <- character(length(blocks))
    for (b in seq_along(blocks)) {
      path <- file.path(cache_dir, sprintf("chain_%02d_block_%03d.rds", k, b))
      saveRDS(x[, blocks[[b]], drop = FALSE], path, compress = FALSE)
      cache[[k]][b] <- path
    }
    # Preserve complete joint rows for every derived prediction and simulation.
    draws_per_chain <- min(nrow(x), max(1L, floor(n_plot_draws / length(files))))
    take <- sort(sample.int(nrow(x), draws_per_chain))
    draws[[k]] <- as.data.frame(x[take, first_columns, drop = FALSE], check.names = FALSE)
    draws[[k]]$.chain <- k
    draws[[k]]$.saved_iteration <- take
    meta[[k]] <- data.frame(
      file = basename(files[k]), chain = k,
      saved_chain = if (is.null(obj$chain)) NA_integer_ else obj$chain,
      seed = if (is.null(obj$seed)) NA_real_ else obj$seed,
      niter = if (is.null(obj$niter)) NA_real_ else obj$niter,
      nburnin = if (is.null(obj$nburnin)) NA_real_ else obj$nburnin,
      thin = if (is.null(obj$thin)) NA_real_ else obj$thin,
      retained = nrow(x),
      model_version = if (is.null(version)) NA_character_ else as.character(version),
      input_hash = if (is.null(input_hash)) NA_character_ else input_hash
    )
    rm(x, obj)
    invisible(gc(FALSE))
  }
  metadata <- dplyr::bind_rows(meta)
  if (anyDuplicated(metadata$seed[!is.na(metadata$seed)])) {
    stop("Repeated chain seeds: check that independent runs were selected.")
  }
  #here each column of z is a chain. R-hat and effective sample sizes need those columns.
  summaries <- list()
  for (b in seq_along(blocks)) {
    message("Summarising parameter block ", b, " of ", length(blocks), "...")
    mats <- lapply(cache, function(f) readRDS(f[b]))
    for (p in blocks[[b]]) {
      z <- do.call(cbind, lapply(mats, function(m) m[, p]))
      q <- unname(stats::quantile(z, c(.025, .5, .975), type = 1))
      constant <- all(z == z[1])
      summaries[[length(summaries) + 1L]] <- data.frame(
        parameter = p, mean = mean(z), sd = stats::sd(as.numeric(z)),
        l95 = q[1], median = q[2], u95 = q[3],
        Rhat = if (ncol(z) < 2L || constant) NA_real_ else posterior::rhat(z),
        ESS_bulk = if (constant) NA_real_ else posterior::ess_bulk(z),
        ESS_tail = if (constant) NA_real_ else posterior::ess_tail(z),
        MCSE_mean = if (constant) NA_real_ else posterior::mcse_mean(z),
        fraction_zero = mean(z == 0),
        fraction_above_20 = if (startsWith(p, "releases.")) mean(z > 20) else NA_real_,
        constant = constant
      )
    }
    rm(mats)
    invisible(gc(FALSE))
  }
  list(
    post = dplyr::bind_rows(draws),
    summary = dplyr::bind_rows(summaries), metadata = metadata,
    population_prior = prior, input_hash = input_hash, columns = first_columns
  )
}

set.seed(settings$seed)
posterior_results <- result_collect(chain_files, inputs_file, settings$n_plot_draws)
post <- posterior_results$post
