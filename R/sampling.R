# Independent MCMC chains for the count model
#
# run_count_workflow() is called by scripts/02_fit.R. Each worker builds its
# own model. A chain continues in chunks so its samples can be saved as it runs.

# Saving a checkpoint

# This function writes a complete RDS file before giving it its final filename.
# It does not overwrite old checkpoints or chains.
count_save_new_rds <- function(object, file) {
  if (file.exists(file)) stop('Refusing to overwrite an existing file: ', file)
  temporary <- paste0(file, '.tmp')
  saveRDS(object, temporary, compress = FALSE)
  if (!file.rename(temporary, file)) stop('Could not finalize file: ', file)
  invisible(file)
}

# This function records the contents of a file, so a changed model or input file
# cannot accidentally be combined with chains from an earlier target.
count_file_hash <- function(file) unname(tools::md5sum(file))

# Sampling and joining one chain

# This function runs one independent chain and saves each completed chunk.
# Its endpoint contains model values and the random-number state, but not all
# sampler adaptation state. After a restart we therefore start a new attempt.
count_run_one_chain <- function(fit, inputs, output_dir, chain_id, chain_seed,
    niter, nburnin, thin, chunk_size, input_hash, run_identity,
    initial_function = count_model_inits) {
  # Aligned boundaries give thinning one meaning across every chunk.
  settings <- c(niter, nburnin, thin, chunk_size, chain_id, chain_seed)
  stopifnot(all(is.finite(settings)), all(settings == floor(settings)),
    niter > nburnin, nburnin >= 0, thin >= 1, chunk_size >= thin,
    niter %% thin == 0, nburnin %% thin == 0, chunk_size %% thin == 0,
    chain_id >= 1, chain_seed >= 0, chain_seed < .Machine$integer.max)
  adapt_until <- if (is.null(fit$path_adapt_until)) 0L else fit$path_adapt_until
  if (nburnin < adapt_until) stop('nburnin must cover path_adapt_until.')
  if (file.exists(output_dir)) stop('Choose a new attempt directory.')
  if (!dir.create(output_dir, recursive = TRUE)) stop('Could not create attempt directory.')
  part_dir <- file.path(output_dir, 'parts')
  dir.create(part_dir)

  #here I'm starting each chain with its own seed and fresh starting values.
  # NIMBLE resets the sampler tuning in the first chunk of each chain.
  set.seed(chain_seed)
  initial <- initial_function(inputs)
  state_nodes <- fit$model$getNodeNames(stochOnly = TRUE, includeData = FALSE)
  completed <- 0L
  part <- 0L
  part_files <- character()
  started <- proc.time()[['elapsed']]
  message('Starting independent chain ', chain_id, '; seed ', chain_seed)
  while (completed < niter) {
    steps <- min(chunk_size, niter - completed)
    part <- part + 1L
    if (completed == 0L) {
      draws <- nimble::runMCMC(fit$Cmcmc, niter = steps, nburnin = 0, thin = thin,
        nchains = 1, inits = initial, setSeed = chain_seed, samples = TRUE, summary = FALSE)
      draws <- as.matrix(draws)
    } else {
      #This carries the model state and sampler tuning into the next chunk.
      # resetMV clears the sample buffer once the previous draws are on disk.
      fit$Cmcmc$run(niter = steps, nburnin = 0, thin = thin,
                   reset = FALSE, resetMV = TRUE)
      draws <- as.matrix(fit$Cmcmc$mvSamples)
    }

    # This counts from the start of the chain so burn-in is removed just once.
    iteration <- seq.int(completed + thin, completed + steps, by = thin)
    if (nrow(draws) != length(iteration))
      stop('Unexpected sample count: chain ', chain_id, ', chunk ', part,
           ' expected ', length(iteration), ' rows but received ', nrow(draws),
           '. NIMBLE version: ', as.character(utils::packageVersion('nimble')))
    if (any(!is.finite(draws))) stop('Nonfinite monitored values in chain ', chain_id)
    retained <- iteration > nburnin
    endpoint <- list(nodes = state_nodes,
      values = as.numeric(nimble::values(fit$Cmodel, state_nodes)), rng = .Random.seed)
    checkpoint <- list(samples = draws[retained, , drop = FALSE],
      iteration = iteration[retained], chain = chain_id, seed = chain_seed,
      start_iteration = completed + 1L, end_iteration = completed + steps,
      niter = niter, nburnin = nburnin, thin = thin, endpoint = endpoint,
      sampler_tuning_saved = FALSE, model_version = inputs$metadata$input_format,
      population_prior = inputs$metadata$population_prior,
      input_hash = input_hash, run_identity = run_identity,
      elapsed_seconds = proc.time()[['elapsed']] - started)
    part_file <- file.path(part_dir, sprintf('part_%05d.rds', part))
    count_save_new_rds(checkpoint, part_file)
    part_files <- c(part_files, part_file)
    completed <- completed + steps
    message('Saved chain ', chain_id, ' through iteration ', completed, ' / ', niter)
    rm(draws, checkpoint)
    gc(verbose = FALSE)
  }

  #This loops over the saved chunks and puts the retained draws back in order.
  n_saved <- (niter - nburnin) / thin
  samples <- NULL
  filled <- 0L
  for (part_file in part_files) {
    checkpoint <- readRDS(part_file)
    block <- checkpoint$samples
    if (is.null(samples)) samples <- matrix(NA_real_, n_saved, ncol(block),
      dimnames = list(NULL, colnames(block)))
    if (!identical(colnames(block), colnames(samples)))
      stop('Checkpoint monitor names changed within a chain.')
    if (nrow(block)) {
      rows <- seq.int(filled + 1L, filled + nrow(block))
      samples[rows, ] <- block
      filled <- filled + nrow(block)
    }
    rm(checkpoint, block)
  }
  stopifnot(filled == n_saved, all(is.finite(samples)))
  final <- list(samples = samples, chain = chain_id, seed = chain_seed,
    niter = niter, nburnin = nburnin, thin = thin, endpoint = endpoint,
    sampler_tuning_saved = FALSE, model_version = inputs$metadata$input_format,
    population_prior = inputs$metadata$population_prior,
    input_hash = input_hash, run_identity = run_identity,
    checkpoint_files = file.path('parts', basename(part_files)),
    elapsed_seconds = proc.time()[['elapsed']] - started)
  file <- file.path(output_dir, paste0('count_chain_', chain_id, '.rds'))
  count_save_new_rds(final, file)
  message('Saved completed chain ', chain_id, ': ', file)
  file
}

# Worker setup and chain assignment

# This function runs inside a worker and compiles its private model once.
# A discarded timing run gives a rough duration before the independent chains.
count_density_worker_init <- function(model_file, runner_file, inputs_file,
    worker_dir, library_paths, build_args, build_seed, benchmark_iterations) {
  .libPaths(library_paths)
  dir.create(worker_dir, recursive = TRUE, showWarnings = FALSE)
  setwd(worker_dir)
  source(model_file, local = .GlobalEnv, encoding = 'UTF-8')
  source(runner_file, local = .GlobalEnv, encoding = 'UTF-8')
  inputs <- readRDS(inputs_file)
  if (!identical(inputs$metadata$input_format, 'count_spain_density_uniform_v2'))
    stop('Worker received inputs for a different model.')
  nimble::nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions = FALSE)
  fit <- do.call(build_count_fit, c(list(inputs = inputs, seed = build_seed), build_args))
  benchmark_seconds <- NA_real_
  if (benchmark_iterations > 0L) {
    elapsed <- system.time(fit$Cmcmc$run(niter = benchmark_iterations,
      nburnin = 0, thin = 1, reset = TRUE, resetMV = TRUE))
    benchmark_seconds <- unname(elapsed[['elapsed']]) / benchmark_iterations
    message('Worker PID ', Sys.getpid(), ': approximately ',
      signif(benchmark_seconds, 3), ' seconds per iteration in the short benchmark.')
  }
  assign('.count_density_inputs', inputs, envir = .GlobalEnv)
  assign('.count_density_fit', fit, envir = .GlobalEnv)
  list(pid = Sys.getpid(), nimble = as.character(utils::packageVersion('nimble')),
       seconds_per_iteration = benchmark_seconds)
}

# This function assigns a new output attempt to one independent chain. A completed
# chain has a small completion record; unfinished attempts remain available.
count_density_worker_run <- function(chain_id, settings) {
  chain_dir <- file.path(settings$output_dir, sprintf('chain_%02d', chain_id))
  dir.create(chain_dir, recursive = TRUE, showWarnings = FALSE)
  attempts <- list.dirs(chain_dir, full.names = FALSE, recursive = FALSE)
  attempts <- attempts[grepl('^attempt_[0-9]+$', attempts)]
  next_attempt <- 1L
  if (length(attempts)) {
    next_attempt <- max(as.integer(sub('attempt_', '', attempts))) + 1L
  }
  attempt_dir <- file.path(chain_dir, sprintf('attempt_%03d', next_attempt))
  chain_seed <- settings$seed + chain_id
  tryCatch({
    file <- count_run_one_chain(
      fit = get('.count_density_fit', envir = .GlobalEnv),
      inputs = get('.count_density_inputs', envir = .GlobalEnv),
      output_dir = attempt_dir, chain_id = chain_id, chain_seed = chain_seed,
      niter = settings$niter, nburnin = settings$nburnin, thin = settings$thin,
      chunk_size = settings$chunk_size, input_hash = settings$input_hash,
      run_identity = settings$run_identity)
    # The completion record travels with this chain, even if its folder moves.
    record <- list(chain = chain_id, seed = chain_seed,
      file = file.path(basename(attempt_dir), basename(file)),
      file_hash = count_file_hash(file), run_identity = settings$run_identity)
    count_save_new_rds(record, file.path(chain_dir, 'completed.rds'))
    data.frame(chain = chain_id, seed = chain_seed, worker_pid = Sys.getpid(), file = file,
               status = 'completed', error = '', stringsAsFactors = FALSE)
  }, error = function(e) {
    data.frame(chain = chain_id, seed = chain_seed, worker_pid = Sys.getpid(),
      file = NA_character_, status = 'failed', error = conditionMessage(e), stringsAsFactors = FALSE)
  })
}

# Running and reusing a fit

# This function runs three independent chains on one, two, or three R workers.
# Increasing workers changes concurrency, not the number of chains or their seeds.
# Existing completed chains are reused only when the entire run identity matches.
run_count_workflow <- function(model_file, runner_file, inputs_file, output_dir,
    niter = 250000L, nburnin = 100000L, thin = 4L, nchains = 3L, workers = 3L,
    seed = 20261103L, chunk_size = 25000L, benchmark_iterations = 20L,
    build_args = list(block_capture = TRUE, block_population = TRUE, path_scale = 50,
                    path_adapt_until = 10000L, growth_scale = .01), skip_completed = TRUE) {
  # Validate iteration settings before creating workers or a compilation project.
  vals <- c(niter, nburnin, thin, nchains, workers, seed, chunk_size, benchmark_iterations)
  stopifnot(all(is.finite(vals)), all(vals == floor(vals)),
    niter > nburnin, nburnin >= 0, thin >= 1, nchains >= 1,
    workers >= 1, workers <= nchains, seed >= 0,
    seed + nchains < .Machine$integer.max, chunk_size >= thin, benchmark_iterations >= 0,
    niter %% thin == 0, nburnin %% thin == 0, chunk_size %% thin == 0)
  build_names <- names(build_args)
  if (!is.list(build_args) || (length(build_args) &&
      (is.null(build_names) || any(!nzchar(build_names)) || anyDuplicated(build_names)))) {
    stop('build_args must be a named list with unique names.')
  }
  allowed <- c('block_capture', 'block_population', 'path_scale', 'path_adapt_until', 'growth_scale')
  if (length(setdiff(names(build_args), allowed))) stop('Unknown build_args option.')
  adapt <- if (is.null(build_args$path_adapt_until)) 10000L else build_args$path_adapt_until
  if (!identical(build_args$block_population, FALSE) && nburnin < adapt)
    stop('nburnin must cover path_adapt_until.')
  model_file <- normalizePath(model_file, winslash = '/', mustWork = TRUE)
  runner_file <- normalizePath(runner_file, winslash = '/', mustWork = TRUE)
  inputs_file <- normalizePath(inputs_file, winslash = '/', mustWork = TRUE)
  inputs <- readRDS(inputs_file)
  version <- inputs$metadata$input_format
  if (!identical(version, 'count_spain_density_uniform_v2'))
    stop('Expected inputs for count_spain_density_uniform_v2.')

  # Save a target identity independent of the worker count. Changing assumptions,
  # model code, sampler code, inputs, or chain lengths requires a new output folder.
  identity <- list(model_version = version, input_hash = count_file_hash(inputs_file),
    model_hash = count_file_hash(model_file), runner_hash = count_file_hash(runner_file),
    niter = as.integer(niter), nburnin = as.integer(nburnin), thin = as.integer(thin),
    nchains = as.integer(nchains), seed = as.integer(seed), chunk_size = as.integer(chunk_size),
    build_args = build_args, R_version = as.character(getRversion()),
    nimble_version = as.character(utils::packageVersion('nimble')))
  rm(inputs)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir, winslash = '/', mustWork = TRUE)
  identity_file <- file.path(output_dir, 'run_identity.rds')
  if (file.exists(identity_file)) {
    if (!identical(readRDS(identity_file), identity))
      stop('Run settings or files changed. Choose a new output_dir.')
  } else {
    if (length(list.files(output_dir, all.files = TRUE, no.. = TRUE)))
      stop('Output folder has files but no matching run identity. Choose a new output_dir.')
    count_save_new_rds(identity, identity_file)
  }
  sources <- c(model_file, runner_file, inputs_file)
  snapshots <- file.path(output_dir, c('model_snapshot.R', 'runner_snapshot.R', 'count_inputs.rds'))
  for (j in seq_along(sources)) {
    if (!file.exists(snapshots[j]) && !file.copy(sources[j], snapshots[j], overwrite = FALSE))
      stop('Could not save run snapshot: ', snapshots[j])
    if (!identical(count_file_hash(sources[j]), count_file_hash(snapshots[j])))
      stop('A saved run snapshot differs from its source. Choose a new output_dir.')
  }

  # Verify completed files before skipping them. Incomplete attempts are never
  # joined to a new chain because their sampler adaptation was not saved.
  records <- vector('list', nchains)
  pending <- integer()
  for (k in seq_len(nchains)) {
    record_file <- file.path(output_dir, sprintf('chain_%02d', k), 'completed.rds')
    if (file.exists(record_file)) {
      if (!skip_completed) stop('Completed chains already exist. Choose a new output_dir.')
      record <- readRDS(record_file)
      record$file <- file.path(dirname(record_file), record$file)
      if (!identical(record$run_identity, identity) || record$chain != k ||
          record$seed != seed + k || !file.exists(record$file) ||
          !identical(count_file_hash(record$file), record$file_hash))
        stop('A completed chain or its identity changed: ', record_file)
      obj <- readRDS(record$file)
      if (!is.matrix(obj$samples) || nrow(obj$samples) != (niter - nburnin) / thin ||
          any(!is.finite(obj$samples)) || !identical(obj$run_identity, identity))
        stop('Invalid completed chain: ', record$file)
      rm(obj)
      records[[k]] <- data.frame(chain = k, seed = seed + k, worker_pid = NA_integer_,
        file = record$file, status = 'completed', error = '', stringsAsFactors = FALSE)
      message('Reusing completed chain ', k, '.')
    } else pending <- c(pending, k)
  }

  if (length(pending)) {
    # Compilation is staggered to limit peak RAM. Once built, all available
    # workers sample in parallel; one worker reuses its fit for later chains.
    nworkers <- min(workers, length(pending))
    logfile <- file.path(output_dir, 'workers.log')
    cl <- parallel::makeCluster(nworkers, type = 'PSOCK', outfile = logfile)
    on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
    status <- vector('list', nworkers)
    session_dir <- tempfile('workers_', tmpdir = output_dir)
    dir.create(session_dir)
    for (j in seq_len(nworkers)) {
      message('Building worker ', j, ' of ', nworkers, '. Details: ', logfile)
      status[[j]] <- parallel::clusterCall(cl[j], count_density_worker_init,
        model_file = snapshots[1], runner_file = snapshots[2], inputs_file = snapshots[3],
        worker_dir = file.path(session_dir, sprintf('worker_%02d', j)),
        library_paths = .libPaths(), build_args = build_args, build_seed = seed + j,
        benchmark_iterations = benchmark_iterations)[[1]]
    }
    saveRDS(status, file.path(session_dir, 'worker_build_status.rds'))
    timing <- vapply(status, function(x) x$seconds_per_iteration, numeric(1))
    if (any(is.finite(timing))) {
      # Short benchmarks can change during adaptation. The estimate excludes
      # compilation, saving, and extra memory pressure from concurrent chains.
      per_iteration <- max(timing[is.finite(timing)])
      approx_hours <- ceiling(length(pending) / nworkers) * niter * per_iteration / 3600
      message('Short benchmark: up to ', signif(per_iteration, 3),
        ' seconds per iteration; roughly ', round(approx_hours, 1),
        ' sampling hours for the remaining chains with ', nworkers, ' worker(s).')
      message('This is a rough estimate; check workers.log for saved progress.')
    }
    settings <- list(output_dir = output_dir, niter = niter, nburnin = nburnin,
      thin = thin, seed = seed, chunk_size = chunk_size, input_hash = identity$input_hash,
      run_identity = identity)
    message('Running ', length(pending), ' remaining chain(s) on ', nworkers,
            ' worker(s). Progress: ', logfile)
    results <- parallel::clusterApplyLB(cl, pending, count_density_worker_run, settings = settings)
    for (j in seq_along(pending)) records[[pending[j]]] <- results[[j]]
  }

  # Every successful chain is already saved, even if another worker failed.
  manifest <- do.call(rbind, records)
  manifest <- manifest[order(manifest$chain), , drop = FALSE]
  # The CSV and the saved file list both use paths relative to the sampling folder.
  absolute_files <- setNames(manifest$file, paste0('chain_', manifest$chain))
  manifest$file <- substring(manifest$file, nchar(output_dir) + 2L)
  utils::write.csv(manifest, file.path(output_dir, 'chain_manifest.csv'), row.names = FALSE)
  if (any(manifest$status != 'completed')) {
    print(manifest[manifest$status != 'completed', c('chain', 'error'), drop = FALSE])
    stop('Some chains failed. Completed chains are safe; see chain_manifest.csv and workers.log.')
  }
  files <- setNames(manifest$file, paste0('chain_', manifest$chain))
  saveRDS(files, file.path(output_dir, 'full_files.rds'))
  message('All independent chains saved. File list: ', file.path(output_dir, 'full_files.rds'))
  absolute_files
}
