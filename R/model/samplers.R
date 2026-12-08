# MCMC updates for individual histories, visual counts and annual population paths

# This function draws one turtle's last present day from its exact conditional.
# It includes the observed history, visual counts and the abundance-cap prior factor.
sampler_cmr_history <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    id <- as.integer(control$id)
    nDays <- as.integer(control$nDays)
    nHist <- nDays + 1L
    nVisual <- as.integer(control$nVisual)
    visualDays <- as.integer(control$visualDays)
    capacity <- as.integer(control$capacity)
    historyProfile <- as.integer(control$historyProfile)
    sampled <- as.numeric(control$sampled)
    yObs <- as.numeric(model$y_cat_cjs[id,])
    stopifnot(nDays >= 2L, nVisual >= 1L, length(yObs) == nDays,
      historyProfile >= 1L, length(sampled) == nDays,
      all(yObs %in% 1:5), all(sampled %in% 0:1),
      !any(sampled == 0 & yObs != 1), capacity >= 0L)
    lastCapture <- max(c(0L, which(yObs > 1)))
    stopifnot(identical(model$expandNodeNames(target),
      model$expandNodeNames(paste0('last_day[', id, ']'))))
    if (nVisual == 1L) visualDays <- rep(visualDays, 2L)
    calcNodes <- model$getDependencies(target, includePredictive = FALSE)
  },
  run = function() {
    probabilities <- historyProbabilities()
    category <- rcat(1, probabilities[1:nHist])
    model$last_day[id] <<- category - 1
    model$calculate(calcNodes)
    copy(from = model, to = mvSaved, row = 1, nodes = calcNodes, logProb = TRUE)
  },
  methods = list(
    historyProbabilities = function() {
      returnType(double(1))
      logWeights <- numeric(nHist, init = TRUE)
      probabilities <- numeric(nHist, init = TRUE)
      for (k in 1:nHist) logWeights[k] <- -Inf
      psiNow <- model[['psi']]
      phiNow <- model[['phi']]
      oldLastDay <- model$last_day[id]
      others <- model[['N.cjs']] - 1.0 * (oldLastDay > 0)
      # The count prior is uniform before the observations, with zero mass above capacity.
      if (lastCapture == 0) {
        if (others <= capacity) logWeights[1] <- log(1 - psiNow)
      }
      logPrefix <- 0.0
      for (r in 1:nDays) {
        if (sampled[r] == 1) logPrefix <- logPrefix +
          log(model$cmr_prob[historyProfile, r, yObs[r]])
        if (r >= lastCapture) {
          if (others + 1 <= capacity) {
            logWeights[r + 1] <- log(psiNow) + (r - 1) * log(phiNow) + logPrefix
            if (r < nDays) logWeights[r + 1] <- logWeights[r + 1] + log(1 - phiNow)
          }
        }
      }
      # Remove this turtle's current presence before evaluating its alternatives.
      logAbsent <- numeric(nVisual, init = TRUE)
      logPresent <- numeric(nVisual, init = TRUE)
      for (v in 1:nVisual) {
        freeOthers <- model$N.free.visual[v] - 1.0 * (oldLastDay >= visualDays[v])
        logAbsent[v] <- -Inf
        logPresent[v] <- -Inf
        if (freeOthers >= 0) {
          if (freeOthers >= model$V.visual[v])
            logAbsent[v] <- dbinom(model$V.visual[v], size = freeOthers,
              prob = model$a.visual[v], log = TRUE)
        }
        if (freeOthers + 1 >= 0) {
          if (freeOthers + 1 >= model$V.visual[v])
            logPresent[v] <- dbinom(model$V.visual[v], size = freeOthers + 1,
              prob = model$a.visual[v], log = TRUE)
        }
      }
      for (r in 0:nDays) {
        for (v in 1:nVisual) {
          if (r >= visualDays[v]) logWeights[r + 1] <- logWeights[r + 1] + logPresent[v]
          else logWeights[r + 1] <- logWeights[r + 1] + logAbsent[v]
        }
      }
      maxLog <- max(logWeights[1:nHist])
      if (maxLog == -Inf) stop('No valid last-present-day history for this turtle.')
      for (k in 1:nHist) probabilities[k] <- exp(logWeights[k] - maxLog)
      total <- sum(probabilities[1:nHist])
      for (k in 1:nHist) probabilities[k] <- probabilities[k] / total
      return(probabilities)
    },
    reset = function() {}
  )
)

#This updates the number of visible turtles given the counts from all observers.
sampler_visual_count <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    # Match this visible count to its survey and its observer records.
    survey <- as.integer(control$survey)
    M <- as.integer(control$M)
    nStates <- M + 1L
    rows <- as.integer(control$rows)
    observers <- as.integer(control$observers)
    nObs <- length(rows)
    counts <- as.numeric(model$visual_count[rows])
    minVisible <- max(counts)
    stopifnot(nObs >= 1L, length(observers) == nObs,
              identical(model$expandNodeNames(target),
                        model$expandNodeNames(paste0('V.visual[', survey, ']'))))
    # Preserve vector types even for a survey with one observer.
    # nObs remains one, so the likelihood includes that count only once.
    if (nObs == 1L) {
      observers <- rep(observers, 2L)
      counts <- rep(counts, 2L)
    }
    calcNodes <- model$getDependencies(target, includePredictive = FALSE)
  },
  run = function() {
    # Draw the visible abundance and synchronize the saved MCMC state.
    probs <- visibleProbabilities()
    category <- rcat(1, probs[1:nStates])
    model$V.visual[survey] <<- category - 1
    model$calculate(calcNodes)
    copy(from = model, to = mvSaved, row = 1, nodes = calcNodes, logProb = TRUE)
  },
  methods = list(
    visibleProbabilities = function() {
      returnType(double(1))
      # Evaluate every visible count between zero and the augmentation ceiling.
      logWeights <- numeric(nStates, init = TRUE)
      probs <- numeric(nStates, init = TRUE)
      freeNow <- model$N.free.visual[survey]
      for (v in 0:M) {
        logWeights[v + 1] <- -Inf
        if (v >= minVisible) {
        if (v <= freeNow) {
          logWeights[v + 1] <- dbinom(v, size = freeNow, prob = model$a.visual[survey], log = TRUE)
          for (r in 1:nObs) {
            logWeights[v + 1] <- logWeights[v + 1] +
              dbinom(counts[r], size = v, prob = model$p.visual[observers[r]], log = TRUE)
          }
        }
        }
      }
      # Convert the log weights into probabilities without losing small values.
      maxLog <- max(logWeights[1:nStates])
      if (maxLog == -Inf) stop('No valid visible abundance: check counts and free abundance.')
      for (k in 1:nStates) {
        probs[k] <- exp(logWeights[k] - maxLog)
      }
      total <- sum(probs[1:nStates])
      for (k in 1:nStates) {
        probs[k] <- probs[k] / total
      }
      return(probs)
    },
    reset = function() {}
  )
)

# This function updates the inclusion probability from its exact Beta conditional.
# The capacity correction depends on N, so it does not change this conditional.
sampler_cmr_psi <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    M <- as.integer(control$M)
    stopifnot(identical(target, 'psi'))
    calcNodes <- model$getDependencies(target, includePredictive = FALSE)
  },
  run = function() {
    Nnow <- model$N.cjs[1]
    model$psi[1] <<- rbeta(1, Nnow + 1, M - Nnow + 1)
    model$calculate(calcNodes)
    copy(from = model, to = mvSaved, row = 1, nodes = calcNodes, logProb = TRUE)
  },
  methods = list(reset = function() {})
)

# This function replaces the last-day and visible-count defaults with exact updates.
install_cmr_visual_samplers <- function(conf, model, constants) {
  for (i in seq_len(constants$M)) {
    target <- paste0('last_day[', i, ']')
    conf$removeSamplers(target)
    conf$addSampler(target = target, type = sampler_cmr_history, name = 'cmr_history',
      control = list(id = i, nDays = constants$n_days_cjs, sampled = constants$sampled.cjs,
        nVisual = constants$n_visual, visualDays = constants$visual_day,
        historyProfile = constants$cmr_profile[i], capacity = constants$capacity.cjs))
  }
  for (v in seq_len(constants$n_visual)) {
    rows <- which(constants$visual_survey == v)
    target <- paste0('V.visual[', v, ']')
    conf$removeSamplers(target)
    conf$addSampler(target = target, type = sampler_visual_count, name = 'visual_count',
      control = list(survey = v, M = min(constants$M, constants$capacity.cjs), rows = rows,
        observers = constants$visual_observer[rows]))
  }
  conf$removeSamplers('psi')
  conf$addSampler(target = 'psi', type = sampler_cmr_psi, name = 'cmr_inclusion',
    control = list(M = constants$M))
  invisible(conf)
}

#Here I'm updating releases given the abundances at both ends of the year.
sampler_release_count <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    # Save the names of the two current transition values and the count limit.
    nextNode <- control$nextNode
    meanNode <- control$meanNode
    upper <- as.integer(control$upper)
    upperPopulation <- as.numeric(control$upperPopulation)
    nStates <- upper + 1L
    priorProb <- as.numeric(control$priorProb)
    stopifnot(upper >= 0L, upperPopulation >= upper, length(target) == 1L,
              length(priorProb) == 1L, priorProb > 0, priorProb < 1)
    calcNodes <- model$getDependencies(target, includePredictive = FALSE)
  },
  run = function() {
    # Sample one release count and update all affected log probabilities.
    probabilities <- releaseProbabilities()
    category <- rcat(1, probabilities[1:nStates])
    proposal <- numeric(1, init = TRUE)
    proposal[1] <- category - 1
    values(model, target) <<- proposal
    model$calculate(calcNodes)
    copy(from = model, to = mvSaved, row = 1, nodes = calcNodes, logProb = TRUE)
  },
  methods = list(
    releaseProbabilities = function() {
      returnType(double(1))
      # Read the current model values every time, rather than caching old ones.
      nextValue <- values(model, nextNode)
      meanValue <- values(model, meanNode)
      logWeights <- numeric(nStates, init = TRUE)
      probabilities <- numeric(nStates, init = TRUE)
      # Include the same geometric prior as the model, as well as the transition.
      # Keeping the normalizing constant here makes the comparison with the model explicit.
      for (k in 1:nStates) {
        logWeights[k] <- dpois_plus_release(nextValue[1], meanValue[1], k - 1, upperPopulation, log = TRUE) +
          drelease_count(k - 1, upper, priorProb, log = TRUE)
      }
      # Normalize on the log scale so small probabilities do not underflow.
      maxLog <- max(logWeights[1:nStates])
      if (maxLog == -Inf) stop('No valid annual release count for this transition.')
      total <- 0.0
      for (k in 1:nStates) {
        probabilities[k] <- exp(logWeights[k] - maxLog)
        total <- total + probabilities[k]
      }
      for (k in 1:nStates) probabilities[k] <- probabilities[k] / total
      return(probabilities)
    },
    # This exact sampler has no proposal tuning to reset.
    reset = function() {}
  )
)

# This function creates a custom sampler that moves a site's annual abundances
# together. It helps cross the correlations created by annual growth transitions.
# Mode 1 follows growth with releases fixed. Mode 2 also changes annual releases.
# Single-year updates are retained, so these joint moves supplement them.
sampler_population_path <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    # Store the ordered annual nodes, removals and proposal settings for one site.
    abundanceNodes <- control$abundanceNodes
    releaseNodes <- control$releaseNodes
    lambdaNode <- control$lambdaNode
    removed <- as.numeric(control$removed)
    upperPopulation <- as.numeric(control$upperPopulation)
    nYears <- length(abundanceNodes)
    nTransitions <- nYears - 1L
    mode <- as.integer(control$mode)
    upper <- as.numeric(control$upper)
    initialScale <- as.numeric(control$scale)
    scale <- initialScale
    adaptUntil <- as.integer(control$adaptUntil)
    attempts <- 0L
    batchAccepted <- 0.0
    batches <- 0L
    stopifnot(nYears >= 2L, length(releaseNodes) == nTransitions,
      length(removed) == nYears, mode %in% 1:2, scale > 0, adaptUntil >= 0L)
    expected <- if (mode == 1L) abundanceNodes else c(abundanceNodes, releaseNodes)
    stopifnot(setequal(model$expandNodeNames(target), model$expandNodeNames(expected)))
    calcNodes <- model$getDependencies(target, includePredictive = FALSE)
  },
  run = function() {
    # Draw a nonzero, symmetric integer displacement. Invalid moves are rejected,
    # never clipped or repeatedly redrawn; this keeps the proposal symmetric.
    current <- values(model, abundanceNodes)
    releases <- values(model, releaseNodes)
    lambdaValue <- values(model, lambdaNode)
    lambdaNow <- lambdaValue[1]
    displacement <- rnorm(1, 0.0, scale)
    shift <- floor(abs(displacement)) + 1.0
    if (displacement < 0) shift <- -shift
    proposed <- numeric(nYears, init = TRUE)
    proposedReleases <- numeric(nTransitions, init = TRUE)
    valid <- TRUE
    changed <- FALSE

    # In mode 1, successive changes approximately satisfy delta[t+1]=lambda*delta[t].
    # Round positive and negative changes symmetrically, making the reverse exact.
    weight <- 1.0
    for (j in 1:nYears) {
      change <- shift
      if (mode == 1) {
        rawChange <- shift * weight
        change <- floor(abs(rawChange) + 0.5)
        if (rawChange < 0) change <- -change
        weight <- weight * lambdaNow
      }
      proposed[j] <- current[j] + change
      if (change != 0) changed <- TRUE
      if (proposed[j] < removed[j]) valid <- FALSE
      if (proposed[j] > upperPopulation) valid <- FALSE
    }

    # In mode 2, offset a common abundance shift with a change in releases.
    # Lambda is held fixed in both moves; this is not a proposal for growth.
    releaseChange <- 0.0
    if (mode == 2) {
      rawReleaseChange <- (1.0 - lambdaNow) * shift
      releaseChange <- floor(abs(rawReleaseChange) + 0.5)
      if (rawReleaseChange < 0) releaseChange <- -releaseChange
    }
    for (j in 1:nTransitions) {
      proposedReleases[j] <- releases[j] + releaseChange
      if (proposedReleases[j] < 0) valid <- FALSE
      if (proposedReleases[j] > upper) valid <- FALSE
      if (proposed[j + 1] < proposedReleases[j]) valid <- FALSE
    }

    # Accept using the full affected joint density, including every capture total.
    # The additive proposal has equal forward/reverse probabilities and no Jacobian.
    accepted <- FALSE
    if (valid) {
      if (changed) {
        oldLogProb <- model$getLogProb(calcNodes)
        values(model, abundanceNodes) <<- proposed
        if (mode == 2) values(model, releaseNodes) <<- proposedReleases
        newLogProb <- model$calculate(calcNodes)
        if (newLogProb > -Inf) {
          if (newLogProb < Inf) {
            accepted <- decide(newLogProb - oldLogProb)
          }
        }
        # Save accepted values or restore both values and log probabilities.
        if (accepted) {
          copy(from = model, to = mvSaved, row = 1, nodes = calcNodes, logProb = TRUE)
        } else {
          copy(from = mvSaved, to = model, row = 1, nodes = calcNodes, logProb = TRUE)
        }
      }
    }

    # Tune the displacement during early iterations only, then keep it fixed.
    attempts <<- attempts + 1L
    if (accepted) batchAccepted <<- batchAccepted + 1.0
    if (attempts <= adaptUntil) {
      if (attempts %% 100 == 0) {
        batches <<- batches + 1L
        gain <- 1.0 / sqrt(1.0 * batches)
        scale <<- exp(log(scale) + gain * (batchAccepted / 100.0 - 0.30))
        scale <<- max(0.25, min(1.0E6, scale))
        batchAccepted <<- 0.0
      }
    }
  },
  methods = list(
    # Each new chain starts with its own tuning period.
    reset = function() {
      scale <<- initialScale
      attempts <<- 0L
      batchAccepted <<- 0.0
      batches <<- 0L
    }
  )
)

# This function updates a site's growth rate together with its annual abundances.
# Later abundances are proposed from the annual population process, so growth is
# not forced to fit a completely fixed path. Releases stay fixed in this move.
sampler_growth_path <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    # Save the ordered population path, corresponding releases and observed removals.
    abundanceNodes <- control$abundanceNodes
    releaseNodes <- control$releaseNodes
    lambdaNode <- control$lambdaNode
    removed <- as.numeric(control$removed)
    upperPopulation <- as.numeric(control$upperPopulation)
    nYears <- length(abundanceNodes)
    nTransitions <- nYears - 1L
    initialGrowthScale <- as.numeric(control$scale)
    initialCountScale <- as.numeric(control$initialScale)
    growthScale <- initialGrowthScale
    countScale <- initialCountScale
    adaptUntil <- as.integer(control$adaptUntil)
    attempts <- 0L
    acceptedTotal <- 0.0
    batchAccepted <- 0.0
    batches <- 0L
    stopifnot(nYears >= 2L, length(releaseNodes) == nTransitions,
      length(removed) == nYears, all(is.finite(removed)), all(removed >= 0),
      initialGrowthScale > 0, initialCountScale > 0, adaptUntil >= 0L,
      setequal(model$expandNodeNames(target),
               model$expandNodeNames(c(lambdaNode, abundanceNodes))))
    calcNodes <- model$getDependencies(target, includePredictive = FALSE)
  },
  run = function() {
    # Propose growth symmetrically on the log scale. The count displacement is
    # symmetric on the integers, including zero; negative counts are rejected.
    current <- values(model, abundanceNodes)
    releaseValues <- values(model, releaseNodes)
    lambdaValue <- values(model, lambdaNode)
    lambdaNow <- lambdaValue[1]
    lambdaNew <- exp(log(lambdaNow) + rnorm(1, 0.0, growthScale))
    displacement <- rnorm(1, 0.0, countScale)
    shift <- floor(abs(displacement) + 0.5)
    if (displacement < 0) shift <- -shift
    proposed <- numeric(nYears, init = TRUE)
    proposed[1] <- current[1] + shift
    valid <- TRUE
    if (lambdaNew <= 0) valid <- FALSE
    if (lambdaNew >= Inf) valid <- FALSE
    if (proposed[1] < removed[1]) valid <- FALSE
    if (proposed[1] > upperPopulation) valid <- FALSE

    # Generate the remaining path once from its capacity-bounded transitions.
    # A count below its observed removals rejects the whole proposal. We do not
    # redraw until valid, which would require additional proposal normalizers.
    for (j in 1:nTransitions) {
      if (valid) {
        proposedMean <- lambdaNew * (proposed[j] - removed[j])
        if (proposedMean >= Inf) valid <- FALSE
        if (valid) {
          proposed[j + 1] <- rpois_plus_release(1, proposedMean, releaseValues[j], upperPopulation)
          if (proposed[j + 1] < removed[j + 1]) valid <- FALSE
        }
      }
    }

    # Include the reverse/forward proposal ratio in the acceptance probability.
    # Transition densities cancel algebraically with their proposal densities;
    # the priors and capture likelihoods still contribute to the full joint ratio.
    accepted <- FALSE
    if (valid) {
      logHastings <- logProposalRatio(current, proposed, lambdaNow, lambdaNew)
      oldLogProb <- model$getLogProb(calcNodes)
      lambdaValue[1] <- lambdaNew
      values(model, lambdaNode) <<- lambdaValue
      values(model, abundanceNodes) <<- proposed
      newLogProb <- model$calculate(calcNodes)
      if (newLogProb > -Inf) {
        if (newLogProb < Inf) {
          accepted <- decide(newLogProb - oldLogProb + logHastings)
        }
      }
      # Keep the saved state and log probabilities synchronized after either outcome.
      if (accepted) {
        copy(from = model, to = mvSaved, row = 1, nodes = calcNodes, logProb = TRUE)
      } else {
        copy(from = mvSaved, to = model, row = 1, nodes = calcNodes, logProb = TRUE)
      }
    }

    # Adapt only during early warm-up. The retained chain uses fixed proposal scales.
    attempts <<- attempts + 1L
    if (accepted) {
      acceptedTotal <<- acceptedTotal + 1.0
      batchAccepted <<- batchAccepted + 1.0
    }
    if (attempts <= adaptUntil) {
      if (attempts %% 100 == 0) {
        batches <<- batches + 1L
        gain <- 1.0 / sqrt(1.0 * batches)
        change <- gain * (batchAccepted / 100.0 - 0.234)
        growthScale <<- max(1.0E-6, min(1.0, exp(log(growthScale) + change)))
        countScale <<- max(0.25, min(1.0E6, exp(log(countScale) + change)))
        batchAccepted <<- 0.0
      }
    }
  },
  methods = list(
    # This function evaluates log q(old|new) - log q(new|old).
    # Integer first-year shifts are symmetric. A log-normal random walk on
    # lambda contributes log(lambdaNew/lambdaNow); counts have no Jacobian.
    logProposalRatio = function(oldN = double(1), newN = double(1),
                                lambdaNow = double(0), lambdaNew = double(0)) {
      returnType(double(0))
      releaseValues <- values(model, releaseNodes)
      answer <- log(lambdaNew) - log(lambdaNow)
      for (j in 1:nTransitions) {
        oldMean <- lambdaNow * (oldN[j] - removed[j])
        newMean <- lambdaNew * (newN[j] - removed[j])
        answer <- answer +
          dpois_plus_release(oldN[j + 1], oldMean, releaseValues[j], upperPopulation, log = TRUE) -
          dpois_plus_release(newN[j + 1], newMean, releaseValues[j], upperPopulation, log = TRUE)
      }
      return(answer)
    },
    # This small diagnostic is exposed by the compiled-interface option in tests.
    getStats = function() {
      returnType(double(1))
      answer <- numeric(4, init = TRUE)
      answer[1] <- attempts
      answer[2] <- acceptedTotal
      answer[3] <- growthScale
      answer[4] <- countScale
      return(answer)
    },
    # Start each new independent chain with its own tuning counters and scales.
    reset = function() {
      growthScale <<- initialGrowthScale
      countScale <<- initialCountScale
      attempts <<- 0L
      acceptedTotal <<- 0.0
      batchAccepted <<- 0.0
      batches <<- 0L
    }
  )
)

# This function installs the annual release and joint abundance samplers.
# It leaves the capture block and the individual CMR-history samplers in place.
install_population_samplers <- function(conf, model, inputs, path_scale = 50,
                                        path_adapt_until = 10000L,
                                        growth_scale = 0.01) {
  # Use only the retained removal sites and their annual calendars.
  C <- inputs$constants
  for (tag in c('rem', 'sp')) {
    pop <- inputs$maps[[tag]]$population
    for (site in seq_len(C[[paste0('nsite.', tag)]])) {
      # Keep posterior predictive terminal years with their default samplers.
      # Interior years without trapping still belong to the fitted trajectory.
      siteRows <- which(pop$site == site)
      lastObserved <- max(pop$year[siteRows][pop$sampled[siteRows]])
      rows <- siteRows[pop$year[siteRows] <= lastObserved]
      if (length(rows) < 2L) next
      transitions <- match(rows[-1L], C[[paste0('trans_next.', tag)]])
      stopifnot(!anyNA(transitions), all(diff(pop$year[rows]) == 1L))
      abundanceNodes <- paste0('N.', tag, '[', rows, ']')
      releaseNodes <- paste0('releases.', tag, '[', transitions, ']')
      lambdaNode <- paste0('lambda.', tag, '[', site, ']')
      upperPopulation <- C[[paste0('capacity.', tag)]][site]
      releaseUpper <- C[[paste0('release_upper.', tag)]][transitions]
      stopifnot(length(unique(releaseUpper)) == 1L)

      # Replace the generic release updates with the exact discrete conditional.
      for (j in seq_along(transitions)) {
        target <- releaseNodes[j]
        conf$removeSamplers(target)
        conf$addSampler(target = target, type = sampler_release_count, name = 'annual_release',
          control = list(upper = releaseUpper[j], priorProb = C$release_prob,
            upperPopulation = upperPopulation,
            nextNode = abundanceNodes[j + 1L],
            meanNode = paste0('growth_mean.', tag, '[', transitions[j], ']')))
      }

      # Add a joint growth-and-path proposal. Releases are conditioned on in this move.
      # Local growth and abundance samplers stay installed as complementary moves.
      conf$addSampler(target = c(lambdaNode, abundanceNodes), type = sampler_growth_path,
        name = 'annual_growth_abundance_path',
        control = list(abundanceNodes = abundanceNodes, releaseNodes = releaseNodes,
          lambdaNode = lambdaNode, removed = pop$removed[rows],
          upperPopulation = upperPopulation, scale = growth_scale, initialScale = path_scale,
            adaptUntil = path_adapt_until))

      # Add two complementary joint moves without removing local abundance updates.
      for (mode in 1:2) {
        target <- if (mode == 1L) abundanceNodes else c(abundanceNodes, releaseNodes)
        conf$addSampler(target = target, type = sampler_population_path,
          name = if (mode == 1L) 'annual_abundance_path' else 'annual_abundance_release_path',
          control = list(abundanceNodes = abundanceNodes, releaseNodes = releaseNodes,
            lambdaNode = lambdaNode, removed = pop$removed[rows], mode = mode,
            upper = releaseUpper[1], upperPopulation = upperPopulation, scale = path_scale,
              adaptUntil = path_adapt_until))
      }
    }
  }
  invisible(conf)
}
