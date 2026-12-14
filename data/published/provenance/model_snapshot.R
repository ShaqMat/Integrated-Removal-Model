# COUNT-ONLY TURTLE MODEL WITH SPAIN AND UNIFORM INITIAL COUNTS
# Revision: count_spain_density_uniform_v2
# This file defines the preparation, compact model, samplers and small checks.
# Source Run_count_density_uniform.R for the complete three-chain workflow.
# Original files are not modified. No turtle-length variables are used or fitted.
# See README_density_uniform.txt for priors, data assumptions and validation.



# Install missing packages once, then restart R before loading the model.
required <- c("nimble", "readxl", "dplyr", "tidyr", "stringr", "lubridate")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop("Install these packages first: ", paste(missing, collapse=", "))
library(nimble)
library(readxl); library(dplyr); library(tidyr); library(stringr); library(lubridate)


# This function calculates the five daily CMR outcomes for turtles with the same
# previous trapping experience. The outcomes are no capture, Minnow, Fyke,
# Basking and Hand. Sharing this calculation does not combine their latent histories.
cmr_capture_probabilities <- nimbleFunction(
  run=function(qm=double(0),qf=double(0),qb=double(0),qh=double(0),
    min_on=double(0),fyke_on=double(0),bask_on=double(0),
    log_min=double(0),log_fyke=double(0),log_bask=double(0),
    log_area=double(0),bAbait=double(0),bAbask=double(0),btr=double(0)) {
    returnType(double(1))
    # Convert reference probabilities into competing daily capture hazards.
    h <- numeric(4,init=TRUE)
    out <- numeric(5,init=TRUE)
    h[1] <- min_on*(-log(max(1.0E-12,1-qm)))*exp(bAbait*log_area+btr*log_min)
    h[2] <- fyke_on*(-log(max(1.0E-12,1-qf)))*exp(bAbait*log_area+btr*log_fyke)
    h[3] <- bask_on*(-log(max(1.0E-12,1-qb)))*exp(bAbask*log_area+btr*log_bask)
    # Preserve the supplied CMR model: hand capture is possible on sampled days.
    # The separate removal helper below uses its recorded hand-effort indicator.
    h[4] <- -log(max(1.0E-12,1-qh))
    H <- sum(h[1:4])
    out[1] <- exp(-H)
    # Allocate a capture to its method without dividing by a zero total hazard.
    if (H > 0) {
      event <- 1-exp(-H)
      if (H < 1.0E-5) event <- H*(1-H/2+H*H/6)
      for(m in 1:4) out[m+1] <- event*h[m]/H
    }
    return(out)
  }
)

# This function calculates total-count capture probabilities for one removal
# season. It follows daily effort but stores results only at actual checks.
# Its output contains 4Q method probabilities, Q check probabilities and one
# seasonal capture probability. There are no turtle-size bins or size weights.
capture_checks <- nimbleFunction(
  run=function(D=integer(0),Q=integer(0),
    min_on=double(1),fyke_on=double(1),bask_on=double(1),
    log_min=double(1),log_fyke=double(1),log_bask=double(1),
    log_area=double(0),hand=double(1),checked=double(1),
    pm=double(0),pf=double(0),pb=double(0),ph=double(0),
    bAbait=double(0),bAbask=double(0),btr=double(0)) {
    returnType(double(1))
    # Reserve the check masses and convert reference probabilities to hazards.
    out <- numeric(5*Q+1,init=TRUE)
    mass <- numeric(4*Q,init=TRUE)
    checkmass <- numeric(Q,init=TRUE)
    block <- numeric(4,init=TRUE)
    h <- numeric(4,init=TRUE)
    h0 <- numeric(4,init=TRUE)
    h0[1] <- -log(max(1.0E-12,1-pm))
    h0[2] <- -log(max(1.0E-12,1-pf))
    h0[3] <- -log(max(1.0E-12,1-pb))
    h0[4] <- -log(max(1.0E-12,1-ph))
    S <- 1.0
    q <- 0
    total <- 0.0
    # Keep the probability of remaining uncaptured across the entire season.
    # Empty trapping days have zero passive hazards; hand effort follows the data.
    for(d in 1:D) {
      h[1] <- min_on[d]*h0[1]*exp(bAbait*log_area+btr*log_min[d])
      h[2] <- fyke_on[d]*h0[2]*exp(bAbait*log_area+btr*log_fyke[d])
      h[3] <- bask_on[d]*h0[3]*exp(bAbask*log_area+btr*log_bask[d])
      h[4] <- hand[d]*h0[4]
      H <- sum(h[1:4])
      if(H > 0) {
        event <- 1-exp(-H)
        if(H < 1.0E-5) event <- H*(1-H/2+H*H/6)
        for(m in 1:4) block[m] <- block[m]+S*event*h[m]/H
      }
      S <- S*exp(-H)
      # A check clears the accumulated catches, not the uncaptured population.
      if(checked[d] == 1) {
        q <- q+1
        if(q > Q) stop('More checks than specified in capture_checks.')
        for(m in 1:4) {
          mass[(q-1)*4+m] <- block[m]
          checkmass[q] <- checkmass[q]+block[m]
          block[m] <- 0.0
        }
        total <- total+checkmass[q]
      }
    }
    if(q != Q) stop('Check count disagrees with capture_checks input.')
    # Normalize methods within each check and checks within the season.
    # Fallback probabilities only apply to events whose capture mass is zero.
    for(q in 1:Q) {
      for(m in 1:4) {
        cell <- (q-1)*4+m
        out[cell] <- 0.25
        if(checkmass[q] > 0) out[cell] <- mass[cell]/checkmass[q]
      }
      out[4*Q+q] <- 1.0/Q
      if(total > 0) out[4*Q+q] <- checkmass[q]/total
    }
    # Guard only floating-point roundoff at the binomial probability boundary.
    out[5*Q+1] <- max(0.0,min(1.0,total))
    return(out)
  }
)

# This function compares observed and expected category counts on a square-root
# scale. The same discrepancy is used for observations and posterior replicates.
sqrt_discrepancy <- nimbleFunction(
  run=function(y=double(1),p=double(1),n=double(0),L=integer(0)) {
    returnType(double(0))
    ans <- 0.0
    for(k in 1:L) ans <- ans+pow(sqrt(y[k])-sqrt(n*p[k]),2)
    return(ans)
  }
)


# This function combines the check probabilities and trap probabilities for a season.
# It creates one vector of probabilities over all recorded check/method cells.
season_cell_probabilities <- nimbleFunction(
  run=function(packed=double(1),checks=integer(0)) {
    returnType(double(1))
    if(checks < 1) stop('A season must contain at least one retained check.')
    if(length(packed) != 5*checks+1) stop('Packed season probabilities have the wrong length.')
    cells <- 4*checks
    answer <- numeric(cells,init=TRUE)
    for(q in 1:checks) {
      for(m in 1:4) {
        k <- (q-1)*4+m
        answer[k] <- packed[k]*packed[4*checks+q]
      }
    }
    return(answer)
  }
)

# This function calculates the complete count likelihood for one trapping season.
# It combines the seasonal total, check-day allocation and trap-type allocation
# in one observed node. The probability is exactly the same as the three-layer
# binomial/multinomial model, including its counting constants.
dremoval_season <- nimbleFunction(
  run=function(x=double(1),prob=double(1),pcap=double(0),abundance=double(0),
               log=integer(0,default=0)) {
    returnType(double(0))
    # Every observed count has one matching joint check/method probability.
    cells <- length(x)
    lp <- -Inf
    if(cells < 1) {
      if(log == 1) return(lp)
      return(0.0)
    }
    if(length(prob) != cells) {
      if(log == 1) return(lp)
      return(0.0)
    }
    if(abundance < 0) {
      if(log == 1) return(lp)
      return(0.0)
    }
    if(abundance != floor(abundance)) {
      if(log == 1) return(lp)
      return(0.0)
    }
    if(pcap < 0) {
      if(log == 1) return(lp)
      return(0.0)
    }
    if(pcap > 1) {
      if(log == 1) return(lp)
      return(0.0)
    }
    # The observed total is fixed by the cell counts; it is not another latent value.
    captured <- 0.0
    totalProbability <- 0.0
    for(k in 1:cells) {
      if(x[k] < 0) {
        if(log == 1) return(lp)
        return(0.0)
      }
      if(x[k] != floor(x[k])) {
        if(log == 1) return(lp)
        return(0.0)
      }
      if(prob[k] < 0) {
        if(log == 1) return(lp)
        return(0.0)
      }
      captured <- captured+x[k]
      totalProbability <- totalProbability+prob[k]
    }
    if(abs(totalProbability-1.0) > 1.0E-7) {
      if(log == 1) return(lp)
      return(0.0)
    }
    if(captured > abundance) {
      if(log == 1) return(lp)
      return(0.0)
    }
    # This multinomial over all cells replaces the nested check/method multinomials.
    lp <- dbinom(captured,size=abundance,prob=pcap,log=TRUE)+lgamma(captured+1.0)
    for(k in 1:cells) {
      lp <- lp-lgamma(x[k]+1.0)
      # Zero counts contribute zero even when that check or method is impossible.
      if(x[k] > 0) lp <- lp+x[k]*log(prob[k])
    }
    if(log == 1) return(lp)
    return(exp(lp))
  }
)

# This function simulates the same season counts when NIMBLE requests a draw.
# Predictive checks are run after sampling, so no replicated season nodes are
# included in the fitted graph.
rremoval_season <- nimbleFunction(
  run=function(n=integer(0),prob=double(1),pcap=double(0),abundance=double(0)) {
    returnType(double(1))
    if(n != 1) stop('rremoval_season requires n = 1.')
    cells <- length(prob)
    if(cells < 1) stop('A season must contain at least one observed cell.')
    if(abundance < 0) stop('Abundance must be nonnegative.')
    if(abundance != floor(abundance)) stop('Abundance must be an integer.')
    if(pcap < 0) stop('Capture probability must lie between zero and one.')
    if(pcap > 1) stop('Capture probability must lie between zero and one.')
    # First draw the number captured, then allocate those turtles among cells.
    captured <- rbinom(1,size=abundance,prob=pcap)
    answer <- rmulti(1,size=captured,prob=prob[1:cells])
    return(answer)
  }
)

# The observation and probability vectors have matching dimensions.
registerDistributions(list(
  dremoval_season=list(BUGSdist='dremoval_season(prob, pcap, abundance)',
    types=c('value = double(1)','prob = double(1)','pcap = double(0)','abundance = double(0)'),
    discrete=TRUE,range=c(0,Inf))
))

# This function checks that the compact season node equals the original likelihood.
# It checks one and several observations, zero catches, impossible captures and
# checks delayed after deployment, and can also compile the distribution and a toy model.
check_season_likelihood <- function(compile=TRUE) {
  make_case <- function(D,checked,no_effort=FALSE) {
    zero <- rep(0,D)
    on <- if (no_effort) zero else rep(c(1,1,0),length.out=D)
    capture_checks(D,sum(checked),on,1-on,zero,zero,zero,zero,
      .2,zero,checked,.03,.05,.01,.02,-1,-1.2,.7)
  }
  # This reference is the original total/check/method factorisation.
  original_density <- function(x,packed,N) {
    Q <- length(x)/4L
    y <- matrix(x,nrow=4L)
    totals <- colSums(y)
    answer <- dbinom(sum(x),N,tail(packed,1),log=TRUE)
    if (Q > 1L) answer <- answer+dmultinom(totals,prob=packed[4L*Q+seq_len(Q)],log=TRUE)
    for(q in seq_len(Q))
      answer <- answer+dmultinom(y[,q],prob=packed[(q-1L)*4L+1:4],log=TRUE)
    answer
  }
  set.seed(2347)
  cases <- list(make_case(1L,1),make_case(3L,c(0,0,1)),
    make_case(6L,c(0,1,0,0,1,1)),make_case(4L,rep(1,4)))
  # Fully inactive effort must produce probability one for no captures.
  inactive <- capture_checks(3L,2L,rep(0,3),rep(0,3),rep(0,3),
    rep(0,3),rep(0,3),rep(0,3),0,rep(0,3),c(0,1,1),
    .03,.05,.01,.02,-1,-1.2,.7)
  cases[[length(cases)+1L]] <- inactive
  evaluate <- function(density,random,combine) {
    for(p in cases) {
      Q <- (length(p)-1L)/5L
      probability <- combine(p,as.integer(Q))
      stopifnot(max(abs(probability-p[seq_len(4L*Q)]*rep(p[4L*Q+seq_len(Q)],each=4L)))<1e-12)
      for(N in c(0,1,20)) {
        for(total in unique(c(0,min(N,2)))) {
          x <- as.numeric(rmultinom(1,total,probability))
          got <- density(x,probability,tail(p,1),N,log=TRUE)
          expected <- original_density(x,p,N)
          stopifnot(isTRUE(all.equal(got,expected,tolerance=1e-10)))
        }
        generated <- random(1,probability,tail(p,1),N)
        stopifnot(length(generated)==4L*Q,all(generated>=0),
          all(generated==floor(generated)),sum(generated)<=N,
          is.finite(density(generated,probability,tail(p,1),N,log=TRUE)))
      }
      impossible <- numeric(4L*Q); impossible[1] <- 3
      stopifnot(identical(as.numeric(density(impossible,probability,tail(p,1),2,log=TRUE)),-Inf))
    }
    stopifnot(density(numeric(8),combine(inactive,2L),tail(inactive,1),20,log=TRUE)==0)
  }
  evaluate(dremoval_season,rremoval_season,season_cell_probabilities)
  if(compile) {
    compiled_density <- compileNimble(dremoval_season)
    compiled_random <- compileNimble(rremoval_season)
    compiled_combine <- compileNimble(season_cell_probabilities)
    evaluate(compiled_density,compiled_random,compiled_combine)
    # A one-check season remains a four-dimensional observation, not a scalar.
    code <- nimbleCode({
      N ~ dpois(20)
      cell_prob[1:4] <- season_cell_probabilities(packed[1:6],1)
      y[1:4] ~ dremoval_season(cell_prob[1:4],packed[6],N)
    })
    model <- nimbleModel(code,constants=list(packed=cases[[1L]]),
      data=list(y=c(1,0,0,0)),inits=list(N=20),check=TRUE)
    stopifnot(is.finite(model$calculate()))
    conf <- configureMCMC(model,monitors='N',useConjugacy=FALSE)
    mcmc <- buildMCMC(conf)
    cm <- compileNimble(model)
    mc <- compileNimble(mcmc,project=model)
    runMCMC(mc,niter=20,nburnin=0,nchains=1,setSeed=2348,
      samples=TRUE,summary=FALSE)
    stopifnot(is.finite(cm$calculate()))
  }
  message('Compact seasonal likelihood matches the original binomial/multinomial layers.')
  invisible(TRUE)
}


# This function replaces the daily alive/not-alive state chain with its last present day.
# Zero means the individual is not in the population. Days 1:D give the same
# probabilities as w~Bernoulli(psi), z[1]=w and z[d]~Bernoulli(phi*z[d-1]).
dcmr_lastday <- nimbleFunction(
  run=function(x=double(0),psi=double(0),phi=double(0),nDays=integer(0),
               log=integer(0,default=0)) {
    returnType(double(0))
    lp <- -Inf
    if(x>=0) {
      if(x<=nDays) {
        if(x==floor(x)) {
          if(x==0) lp <- log(1-psi)
          else {
            lp <- log(psi)+(x-1)*log(phi)
            if(x<nDays) lp <- lp+log(1-phi)
          }
        }
      }
    }
    if(log==1) return(lp)
    return(exp(lp))
  }
)

# This function simulates a last-present day without creating daily state nodes.
rcmr_lastday <- nimbleFunction(
  run=function(n=integer(0),psi=double(0),phi=double(0),nDays=integer(0)) {
    returnType(double(0))
    if(n!=1) stop('rcmr_lastday requires n=1.')
    if(runif(1,0,1)>psi) return(0.0)
    answer <- 1.0
    for(d in 2:nDays) {
      if(runif(1,0,1)>phi) return(answer)
      answer <- d
    }
    return(answer)
  }
)

# This function calculates one turtle's complete observed capture-history likelihood.
# Dates after its last presence, and unsampled dates, can only contain no capture.
# Sharing the capture-probability array changes neither observations nor likelihood.
dcmr_observation <- nimbleFunction(
  run=function(x=double(1),lastDay=double(0),prob=double(2),
               sampled=double(1),nDays=integer(0),
               log=integer(0,default=0)) {
    returnType(double(0))
    lp <- 0.0
    for(d in 1:nDays) {
      if(x[d]<1) { if(log==1) return(-Inf); return(0.0) }
      if(x[d]>5) { if(log==1) return(-Inf); return(0.0) }
      if(x[d]!=floor(x[d])) { if(log==1) return(-Inf); return(0.0) }
      if(d<=lastDay) {
        if(sampled[d]==1) lp <- lp+log(prob[d,x[d]])
        else { if(x[d]!=1) lp <- -Inf }
      } else { if(x[d]!=1) lp <- -Inf }
    }
    if(log==1) return(lp)
    return(exp(lp))
  }
)

# This is the corresponding conditional simulation function; the fitted histories
# are observed data, so fitting never replaces them with simulated observations.
rcmr_observation <- nimbleFunction(
  run=function(n=integer(0),lastDay=double(0),prob=double(2),
               sampled=double(1),nDays=integer(0)) {
    returnType(double(1))
    if(n!=1) stop('rcmr_observation requires n=1.')
    answer <- numeric(nDays,init=TRUE)
    for(d in 1:nDays) {
      answer[d] <- 1
      if(d<=lastDay) {
        if(sampled[d]==1) answer[d] <- rcat(1,prob[d,1:5])
      }
    }
    return(answer)
  }
)
registerDistributions(list(
  dcmr_lastday=list(BUGSdist='dcmr_lastday(psi,phi,nDays)',
    types=c('value=double(0)','psi=double(0)','phi=double(0)','nDays=integer(0)'),
    discrete=TRUE,range=c(0,Inf)),
  dcmr_observation=list(BUGSdist='dcmr_observation(lastDay,prob,sampled,nDays)',
    types=c('value=double(1)','lastDay=double(0)','prob=double(2)',
      'sampled=double(1)','nDays=integer(0)'),
    mixedSizes=TRUE,discrete=TRUE,range=c(1,5))
))

# This function gathers the daily probabilities for one recurring capture profile.
# Individuals with the same previous-capture flags share this single matrix node.
# That prevents every individual likelihood from depending directly on all profiles.
cmr_profile_probabilities <- nimbleFunction(
  run=function(prob=double(2),groups=double(1),nDays=integer(0)) {
    returnType(double(2))
    answer <- matrix(0.0,nrow=nDays,ncol=5)
    for(d in 1:nDays) for(k in 1:5) answer[d,k] <- prob[groups[d],(d-1)*5+k]
    return(answer)
  }
)

# This function counts turtles present initially and on visual-survey dates.
# A histogram and reverse cumulative sum avoid summing all individuals for every date.
cmr_abundance_counts <- nimbleFunction(
  run=function(lastDay=double(1),surveyDays=double(1),M=integer(0),
               nDays=integer(0),nVisual=integer(0)) {
    returnType(double(1))
    exits <- numeric(nDays+1,init=TRUE)
    present <- numeric(nDays,init=TRUE)
    answer <- numeric(nVisual+1,init=TRUE)
    for(i in 1:M) exits[lastDay[i]+1] <- exits[lastDay[i]+1]+1
    running <- 0.0
    for(k in 1:nDays) {
      d <- nDays-k+1
      running <- running+exits[d+1]
      present[d] <- running
    }
    answer[1] <- present[1]
    for(v in 1:nVisual) answer[v+1] <- present[surveyDays[v]]
    return(answer)
  }
)

# This function draws one turtle's last present day from its exact conditional.
# It includes the observed history, visual counts and the abundance-cap prior factor.
sampler_cmr_history <- nimbleFunction(
  contains=sampler_BASE,
  setup=function(model,mvSaved,target,control) {
    id <- as.integer(control$id)
    nDays <- as.integer(control$nDays)
    nHist <- nDays+1L
    nVisual <- as.integer(control$nVisual)
    visualDays <- as.integer(control$visualDays)
    capacity <- as.integer(control$capacity)
    historyProfile <- as.integer(control$historyProfile)
    sampled <- as.numeric(control$sampled)
    yObs <- as.numeric(model$y_cat_cjs[id,])
    stopifnot(nDays>=2L,nVisual>=1L,length(yObs)==nDays,
      historyProfile>=1L,length(sampled)==nDays,
      all(yObs %in% 1:5),all(sampled %in% 0:1),
      !any(sampled==0 & yObs!=1),capacity>=0L)
    lastCapture <- max(c(0L,which(yObs>1)))
    stopifnot(identical(model$expandNodeNames(target),
      model$expandNodeNames(paste0('last_day[',id,']'))))
    if(nVisual==1L) visualDays <- rep(visualDays,2L)
    calcNodes <- model$getDependencies(target,includePredictive=FALSE)
  },
  run=function() {
    probabilities <- historyProbabilities()
    category <- rcat(1,probabilities[1:nHist])
    model$last_day[id] <<- category-1
    model$calculate(calcNodes)
    copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
  },
  methods=list(
    historyProbabilities=function() {
      returnType(double(1))
      logWeights <- numeric(nHist,init=TRUE)
      probabilities <- numeric(nHist,init=TRUE)
      for(k in 1:nHist) logWeights[k] <- -Inf
      psiNow <- model[['psi']]
      phiNow <- model[['phi']]
      oldLastDay <- model$last_day[id]
      others <- model[['N.cjs']]-1.0*(oldLastDay>0)
      # The count prior is uniform before the observations, with zero mass above capacity.
      if(lastCapture==0) {
        if(others<=capacity) logWeights[1] <- log(1-psiNow)
      }
      logPrefix <- 0.0
      for(r in 1:nDays) {
        if(sampled[r]==1) logPrefix <- logPrefix+
          log(model$cmr_prob[historyProfile,r,yObs[r]])
        if(r>=lastCapture) {
          if(others+1<=capacity) {
            logWeights[r+1] <- log(psiNow)+(r-1)*log(phiNow)+logPrefix
            if(r<nDays) logWeights[r+1] <- logWeights[r+1]+log(1-phiNow)
          }
        }
      }
      # Remove this turtle's current presence before evaluating its alternatives.
      logAbsent <- numeric(nVisual,init=TRUE)
      logPresent <- numeric(nVisual,init=TRUE)
      for(v in 1:nVisual) {
        freeOthers <- model$N.free.visual[v]-1.0*(oldLastDay>=visualDays[v])
        logAbsent[v] <- -Inf
        logPresent[v] <- -Inf
        if(freeOthers>=0) {
          if(freeOthers>=model$V.visual[v])
            logAbsent[v] <- dbinom(model$V.visual[v],size=freeOthers,
              prob=model$a.visual[v],log=TRUE)
        }
        if(freeOthers+1>=0) {
          if(freeOthers+1>=model$V.visual[v])
            logPresent[v] <- dbinom(model$V.visual[v],size=freeOthers+1,
              prob=model$a.visual[v],log=TRUE)
        }
      }
      for(r in 0:nDays) {
        for(v in 1:nVisual) {
          if(r>=visualDays[v]) logWeights[r+1] <- logWeights[r+1]+logPresent[v]
          else logWeights[r+1] <- logWeights[r+1]+logAbsent[v]
        }
      }
      maxLog <- max(logWeights[1:nHist])
      if(maxLog == -Inf) stop('No valid last-present-day history for this turtle.')
      for(k in 1:nHist) probabilities[k] <- exp(logWeights[k]-maxLog)
      total <- sum(probabilities[1:nHist])
      for(k in 1:nHist) probabilities[k] <- probabilities[k]/total
      return(probabilities)
    },
    reset=function() {}
  )
)

sampler_visual_count <- nimbleFunction(
  contains=sampler_BASE,
  setup=function(model,mvSaved,target,control) {
    # Match this visible count to its survey and its observer records.
    survey <- as.integer(control$survey)
    M <- as.integer(control$M)
    nStates <- M+1L
    rows <- as.integer(control$rows)
    observers <- as.integer(control$observers)
    nObs <- length(rows)
    counts <- as.numeric(model$visual_count[rows])
    minVisible <- max(counts)
    stopifnot(nObs>=1L,length(observers)==nObs,
              identical(model$expandNodeNames(target),
                        model$expandNodeNames(paste0('V.visual[',survey,']'))))
    # Preserve vector types even for a survey with one observer.
    # nObs remains one, so the likelihood includes that count only once.
    if (nObs == 1L) {
      observers <- rep(observers, 2L)
      counts <- rep(counts, 2L)
    }
    calcNodes <- model$getDependencies(target, includePredictive=FALSE)
  },
  run=function() {
    # Draw the visible abundance and synchronize the saved MCMC state.
    probs <- visibleProbabilities()
    category <- rcat(1,probs[1:nStates])
    model$V.visual[survey] <<- category-1
    model$calculate(calcNodes)
    copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
  },
  methods=list(
    visibleProbabilities=function() {
      returnType(double(1))
      # Evaluate every visible count between zero and the augmentation ceiling.
      logWeights <- numeric(nStates,init=TRUE)
      probs <- numeric(nStates,init=TRUE)
      freeNow <- model$N.free.visual[survey]
      for (v in 0:M) {
        logWeights[v+1] <- -Inf
        if (v >= minVisible) {
        if (v <= freeNow) {
          logWeights[v+1] <- dbinom(v,size=freeNow,prob=model$a.visual[survey],log=TRUE)
          for (r in 1:nObs) {
            logWeights[v+1] <- logWeights[v+1] +
              dbinom(counts[r],size=v,prob=model$p.visual[observers[r]],log=TRUE)
          }
        }
        }
      }
      # Convert the log weights into probabilities without losing small values.
      maxLog <- max(logWeights[1:nStates])
      if (maxLog == -Inf) stop('No valid visible abundance: check counts and free abundance.')
      for (k in 1:nStates) {
        probs[k] <- exp(logWeights[k]-maxLog)
      }
      total <- sum(probs[1:nStates])
      for (k in 1:nStates) {
        probs[k] <- probs[k]/total
      }
      return(probs)
    },
    reset=function() {}
  )
)

# This function updates the inclusion probability from its exact Beta conditional.
# The capacity correction depends on N, so it does not change this conditional.
sampler_cmr_psi <- nimbleFunction(
  contains=sampler_BASE,
  setup=function(model,mvSaved,target,control) {
    M <- as.integer(control$M)
    stopifnot(identical(target,'psi'))
    calcNodes <- model$getDependencies(target,includePredictive=FALSE)
  },
  run=function() {
    Nnow <- model$N.cjs[1]
    model$psi[1] <<- rbeta(1,Nnow+1,M-Nnow+1)
    model$calculate(calcNodes)
    copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
  },
  methods=list(reset=function() {})
)

# This function replaces the last-day and visible-count defaults with exact updates.
install_cmr_visual_samplers <- function(conf,model,constants) {
  for(i in seq_len(constants$M)) {
    target <- paste0('last_day[',i,']')
    conf$removeSamplers(target)
    conf$addSampler(target=target,type=sampler_cmr_history,name='cmr_history',
      control=list(id=i,nDays=constants$n_days_cjs,sampled=constants$sampled.cjs,
        nVisual=constants$n_visual,visualDays=constants$visual_day,
        historyProfile=constants$cmr_profile[i],capacity=constants$capacity.cjs))
  }
  for(v in seq_len(constants$n_visual)) {
    rows <- which(constants$visual_survey==v)
    target <- paste0('V.visual[',v,']')
    conf$removeSamplers(target)
    conf$addSampler(target=target,type=sampler_visual_count,name='visual_count',
      control=list(survey=v,M=min(constants$M,constants$capacity.cjs),rows=rows,
        observers=constants$visual_observer[rows]))
  }
  conf$removeSamplers('psi')
  conf$addSampler(target='psi',type=sampler_cmr_psi,name='cmr_inclusion',
    control=list(M=constants$M))
  invisible(conf)
}


# This function gives small release counts more prior weight than large counts.
# It is a geometric distribution conditioned to stay between zero and the cap.
drelease_count <- nimbleFunction(
  run = function(x = double(0), upper = double(0), prob = double(0),
                 log = integer(0, default=0)) {
    returnType(double(0))
    # Reject negative, fractional or out-of-range counts and invalid parameters.
    lp <- -Inf
    if (upper >= 0) {
      if (upper == floor(upper)) {
        if (prob > 0) {
          if (prob < 1) {
            if (x >= 0) {
              if (x <= upper) {
                if (x == floor(x)) {
                  # A zero cap is a point mass; otherwise normalize over 0:upper.
                  if (upper == 0) {
                    lp <- 0.0
                  } else {
                    logq <- log(1.0 - prob)
                    lp <- log(prob) + x * logq -
                      log(1.0 - exp((upper + 1.0) * logq))
                  }
                }
              }
            }
          }
        }
      }
    }
    # Return a probability or log probability as requested by NIMBLE.
    if (log == 1) return(lp)
    return(exp(lp))
  }
)

# This function simulates the same bounded geometric release count as the density.
rrelease_count <- nimbleFunction(
  run = function(n = integer(0), upper = double(0), prob = double(0)) {
    returnType(double(0))
    # A model node asks for one count; input checks are also done during preparation.
    if (n != 1) stop('rrelease_count needs n = 1.')
    if (upper < 0) stop('The release cap must be nonnegative.')
    if (upper != floor(upper)) stop('The release cap must be an integer.')
    if (prob <= 0) stop('The geometric probability must be between zero and one.')
    if (prob >= 1) stop('The geometric probability must be between zero and one.')
    # Invert the truncated cumulative probability; no extra latent indicator is needed.
    logq <- log(1.0 - prob)
    mass <- 1.0 - exp((upper + 1.0) * logq)
    u <- runif(1, 0.0, 1.0)
    return(min(upper, floor(log(1.0 - u * mass) / logq)))
  }
)

# This function gives every initial integer abundance from zero to the site's
# limit the same prior probability. This is a discrete uniform distribution;
# it does not say that all subsequent annual abundances are independent.
dflat_count <- nimbleFunction(
  run=function(x=double(0),upper=double(0),log=integer(0,default=0)) {
    returnType(double(0))
    # Counts outside the integer support have zero probability.
    lp <- -Inf
    if (upper >= 0) {
      if (upper == floor(upper)) {
        if (x >= 0) {
          if (x <= upper) {
            if (x == floor(x)) lp <- -log(upper+1.0)
          }
        }
      }
    }
    if (log == 1) return(lp)
    return(exp(lp))
  }
)

# This function draws an initial count without creating a vector as long as
# the site limit. It therefore uses the same memory for small and large ponds.
rflat_count <- nimbleFunction(
  run=function(n=integer(0),upper=double(0)) {
    returnType(double(0))
    # Validate the support before converting a continuous uniform draw to a count.
    if (n != 1) stop('rflat_count needs n = 1.')
    if (upper < 0) stop('The abundance limit must be nonnegative.')
    if (upper != floor(upper)) stop('The abundance limit must be an integer.')
    return(min(upper,floor(runif(1,0.0,upper+1.0))))
  }
)

# This function calculates a capacity-bounded annual transition.
# Growth acts on remaining turtles and releases are added afterwards. Conditioning
# on N_next <= capacity requires the Poisson CDF normalizer shown below; omitting
# it would change the growth and release distributions near the capacity.
dpois_plus_release <- nimbleFunction(
  run=function(x=double(0),growth_mean=double(0),released=double(0),
               upper=double(0),log=integer(0,default=0)) {
    returnType(double(0))
    lp <- -Inf
    if (growth_mean >= 0) {
      if (growth_mean < Inf) {
        if (released >= 0) {
          if (released == floor(released)) {
            if (upper >= released) {
              if (x >= released) {
                if (x <= upper) {
                  if (x == floor(x)) {
                    lp <- dpois(x-released,lambda=growth_mean,log=TRUE) -
                      ppois(upper-released,lambda=growth_mean,lower.tail=TRUE,log.p=TRUE)
                  }
                }
              }
            }
          }
        }
      }
    }
    if (log == 1) return(lp)
    return(exp(lp))
  }
)

# This function draws the same bounded transition, including very small lower-tail
# probabilities. Binary inversion uses log CDFs, so it never relies on repeatedly
# drawing an unbounded Poisson until a capacity-compatible value is obtained.
rpois_plus_release <- nimbleFunction(
  run=function(n=integer(0),growth_mean=double(0),released=double(0),upper=double(0)) {
    returnType(double(0))
    if (n != 1) stop('rpois_plus_release needs n = 1.')
    if (growth_mean < 0) stop('The growth mean must be nonnegative.')
    if (growth_mean >= Inf) stop('The growth mean must be finite.')
    if (released < 0) stop('The release count must be nonnegative.')
    if (released != floor(released)) stop('The release count must be an integer.')
    if (upper < released) stop('Releases exceed population capacity.')
    if (upper != floor(upper)) stop('The population capacity must be an integer.')
    if (growth_mean == 0) return(released)
    limit <- upper-released
    if (limit == 0) return(released)
    logTarget <- log(runif(1,0.0,1.0)) +
      ppois(limit,lambda=growth_mean,lower.tail=TRUE,log.p=TRUE)
    low <- 0.0
    high <- limit
    while (low < high) {
      middle <- floor((low+high)/2.0)
      if (ppois(middle,lambda=growth_mean,lower.tail=TRUE,log.p=TRUE) >= logTarget) {
        high <- middle
      } else {
        low <- middle+1.0
      }
    }
    return(low+released)
  }
)

# Tell NIMBLE that these are discrete distributions with scalar arguments.
# Explicit types also keep this code compatible with NIMBLE 1.1.0.
registerDistributions(list(
  dflat_count = list(BUGSdist='dflat_count(upper)',
    types=c('value = double(0)', 'upper = double(0)'),
    discrete=TRUE, range=c(0, Inf)),
  drelease_count = list(BUGSdist='drelease_count(upper, prob)',
    types=c('value = double(0)', 'upper = double(0)', 'prob = double(0)'),
    discrete=TRUE, range=c(0, Inf)),
  dpois_plus_release = list(BUGSdist='dpois_plus_release(growth_mean, released, upper)',
    types=c('value = double(0)', 'growth_mean = double(0)', 'released = double(0)', 'upper = double(0)'),
    discrete=TRUE, range=c(0, Inf))
))

# This function creates a custom sampler that draws an annual release count
# from its exact conditional distribution, given abundance and growth.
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
    calcNodes <- model$getDependencies(target, includePredictive=FALSE)
  },
  run = function() {
    # Sample one release count and update all affected log probabilities.
    probabilities <- releaseProbabilities()
    category <- rcat(1, probabilities[1:nStates])
    proposal <- numeric(1, init=TRUE)
    proposal[1] <- category - 1
    values(model, target) <<- proposal
    model$calculate(calcNodes)
    copy(from=model, to=mvSaved, row=1, nodes=calcNodes, logProb=TRUE)
  },
  methods = list(
    releaseProbabilities = function() {
      returnType(double(1))
      # Read the current model values every time, rather than caching old ones.
      nextValue <- values(model, nextNode)
      meanValue <- values(model, meanNode)
      logWeights <- numeric(nStates, init=TRUE)
      probabilities <- numeric(nStates, init=TRUE)
      # Include the same geometric prior as the model, as well as the transition.
      # Keeping the normalizing constant here makes the comparison with the model explicit.
      for (k in 1:nStates) {
        logWeights[k] <- dpois_plus_release(nextValue[1], meanValue[1], k-1, upperPopulation, log=TRUE) +
          drelease_count(k-1, upper, priorProb, log=TRUE)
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
    expected <- if(mode == 1L) abundanceNodes else c(abundanceNodes, releaseNodes)
    stopifnot(setequal(model$expandNodeNames(target), model$expandNodeNames(expected)))
    calcNodes <- model$getDependencies(target, includePredictive=FALSE)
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
    proposed <- numeric(nYears, init=TRUE)
    proposedReleases <- numeric(nTransitions, init=TRUE)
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
      if (proposed[j+1] < proposedReleases[j]) valid <- FALSE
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
          copy(from=model, to=mvSaved, row=1, nodes=calcNodes, logProb=TRUE)
        } else {
          copy(from=mvSaved, to=model, row=1, nodes=calcNodes, logProb=TRUE)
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
    calcNodes <- model$getDependencies(target, includePredictive=FALSE)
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
    proposed <- numeric(nYears, init=TRUE)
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
          proposed[j+1] <- rpois_plus_release(1, proposedMean, releaseValues[j], upperPopulation)
          if (proposed[j+1] < removed[j+1]) valid <- FALSE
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
        copy(from=model, to=mvSaved, row=1, nodes=calcNodes, logProb=TRUE)
      } else {
        copy(from=mvSaved, to=model, row=1, nodes=calcNodes, logProb=TRUE)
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
    logProposalRatio = function(oldN=double(1), newN=double(1),
                                lambdaNow=double(0), lambdaNew=double(0)) {
      returnType(double(0))
      releaseValues <- values(model, releaseNodes)
      answer <- log(lambdaNew) - log(lambdaNow)
      for (j in 1:nTransitions) {
        oldMean <- lambdaNow * (oldN[j] - removed[j])
        newMean <- lambdaNew * (newN[j] - removed[j])
        answer <- answer +
          dpois_plus_release(oldN[j+1], oldMean, releaseValues[j], upperPopulation, log=TRUE) -
          dpois_plus_release(newN[j+1], newMean, releaseValues[j], upperPopulation, log=TRUE)
      }
      return(answer)
    },
    # This small diagnostic is exposed by the compiled-interface option in tests.
    getStats = function() {
      returnType(double(1))
      answer <- numeric(4, init=TRUE)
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
install_population_samplers <- function(conf, model, inputs, path_scale=50,
                                        path_adapt_until=10000L,
                                        growth_scale=0.01) {
  # Use only the retained removal sites and their annual calendars.
  C <- inputs$constants
  for (tag in c('rem','sp')) {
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
      upperPopulation <- C[[paste0('capacity.',tag)]][site]
      releaseUpper <- C[[paste0('release_upper.',tag)]][transitions]
      stopifnot(length(unique(releaseUpper)) == 1L)

      # Replace the generic release updates with the exact discrete conditional.
      for (j in seq_along(transitions)) {
        target <- releaseNodes[j]
        conf$removeSamplers(target)
        conf$addSampler(target=target, type=sampler_release_count, name='annual_release',
          control=list(upper=releaseUpper[j], priorProb=C$release_prob,
            upperPopulation=upperPopulation,
            nextNode=abundanceNodes[j+1L],
            meanNode=paste0('growth_mean.', tag, '[', transitions[j], ']')))
      }

      # Add a joint growth-and-path proposal. Releases are conditioned on in this move.
      # Local growth and abundance samplers stay installed as complementary moves.
      conf$addSampler(target=c(lambdaNode, abundanceNodes), type=sampler_growth_path,
        name='annual_growth_abundance_path',
        control=list(abundanceNodes=abundanceNodes, releaseNodes=releaseNodes,
          lambdaNode=lambdaNode, removed=pop$removed[rows],
          upperPopulation=upperPopulation, scale=growth_scale, initialScale=path_scale, adaptUntil=path_adapt_until))

      # Add two complementary joint moves without removing local abundance updates.
      for (mode in 1:2) {
        target <- if(mode == 1L) abundanceNodes else c(abundanceNodes, releaseNodes)
        conf$addSampler(target=target, type=sampler_population_path,
          name=if(mode==1L) 'annual_abundance_path' else 'annual_abundance_release_path',
          control=list(abundanceNodes=abundanceNodes, releaseNodes=releaseNodes,
            lambdaNode=lambdaNode, removed=pop$removed[rows], mode=mode,
            upper=releaseUpper[1], upperPopulation=upperPopulation, scale=path_scale, adaptUntil=path_adapt_until))
      }
    }
  }
  invisible(conf)
}


# This model fits daily capture hazards, CMR histories, visual counts and annual
# removal populations. The same count-prior weights apply below every capacity.
Count_model <- nimbleCode({
    a.pm ~ dnorm(-5,sd=2)
    a.pf ~ dnorm(-5,sd=2)
    a.pb ~ dnorm(-5,sd=2)
    a.ph ~ dnorm(-5,sd=2)
    a.ph.sp ~ dnorm(-5,sd=2)
    beta.m ~ dnorm(0,sd=1)
    beta.f ~ dnorm(0,sd=1)
    beta.b ~ dnorm(0,sd=1)
    beta.h ~ dnorm(0,sd=1)
    btr ~ T(dnorm(btr_prior_mean,sd=btr_prior_sd),0,)
    bAbait ~ dnorm(bA_prior_mean,sd=bA_prior_sd)
    bAbask ~ dnorm(bA_prior_mean,sd=bA_prior_sd)
    logit(pm) <- a.pm
    logit(pf) <- a.pf
    logit(pb) <- a.pb
    logit(ph) <- a.ph
    logit(ph.sp) <- a.ph.sp
    logit(pm.recp) <- a.pm+beta.m
    logit(pf.recp) <- a.pf+beta.f
    logit(pb.recp) <- a.pb+beta.b
    logit(ph.recp) <- a.ph+beta.h
    trapday_hazard_ratio <- pow(2,btr-1)
    area_double_hazard_bait <- pow(2,bAbait)
    area_double_hazard_bask <- pow(2,bAbask)
    # A last-present day stores the same absorbing presence process in one state.
    phi <- 0.999
    psi ~ dbeta(1,1)
    for(g in 1:n_cmr_groups) {
      q.m[g] <- (1-group_recp.m[g])*pm+group_recp.m[g]*pm.recp
      q.f[g] <- (1-group_recp.f[g])*pf+group_recp.f[g]*pf.recp
      q.b[g] <- (1-group_recp.b[g])*pb+group_recp.b[g]*pb.recp
      q.h[g] <- (1-group_recp.h[g])*ph+group_recp.h[g]*ph.recp
      for(d in 1:n_days_cjs) {
        pcapcat[g,((d-1)*5+1):(d*5)] <- cmr_capture_probabilities(
          q.m[g],q.f[g],q.b[g],q.h[g],
          min_on_cjs[d],fyke_on_cjs[d],bask_on_cjs[d],
          log_min_cjs[d],log_fyke_cjs[d],log_bask_cjs[d],
          log_area_cjs,bAbait,bAbask,btr)
      }
    }
    for(h in 1:n_cmr_profiles) {
      cmr_prob[h,1:n_days_cjs,1:5] <- cmr_profile_probabilities(
        pcapcat[1:n_cmr_groups,1:(n_days_cjs*5)],
        cmr_profile_groups[h,1:n_days_cjs],n_days_cjs)
    }
    for(i in 1:M) {
      last_day[i] ~ dcmr_lastday(psi,phi,n_days_cjs)
      y_cat_cjs[i,1:n_days_cjs] ~ dcmr_observation(last_day[i],
        cmr_prob[cmr_profile[i],1:n_days_cjs,1:5],
        sampled.cjs[1:n_days_cjs],n_days_cjs)
    }
    cmr_abundance[1:(n_visual+1)] <- cmr_abundance_counts(
      last_day[1:M],visual_day[1:n_visual_storage],M,n_days_cjs,n_visual)
    N.cjs <- cmr_abundance[1]
    # Marginally, Beta(1,1) inclusion gives uniform N. This one observed factor
    # keeps the equal count weights and removes only counts above the site limit.
    cmr_prior_ok ~ dbern(step(capacity.cjs-N.cjs))

    # Temperature predicts visual availability; observer probabilities remain separate.
    alpha.visual ~ dnorm(0,sd=1.5)
    beta.temp.visual ~ dnorm(0,sd=1)
    sigma.visual ~ T(dnorm(0,sd=.5),0,)
    logit(a.visual.ref) <- alpha.visual
    odds_ratio.temp.visual <- exp(beta.temp.visual)
    for(o in 1:n_visual_observer) p.visual[o] ~ dbeta(1,1)
    for(v in 1:n_visual) {
      u.raw.visual[v] ~ dnorm(0,sd=1)
      u.visual[v] <- sigma.visual*u.raw.visual[v]
      logit(a.visual[v]) <- alpha.visual+beta.temp.visual*temp.visual[v]+u.visual[v]
      N.visual[v] <- cmr_abundance[v+1]
      N.free.visual[v] <- N.visual[v]-visual_held[v]
      V.visual[v] ~ dbin(a.visual[v],N.free.visual[v])
    }
    for(r in 1:n_visual_obs) visual_count[r] ~ dbin(
      p.visual[visual_observer[r]],V.visual[visual_survey[r]])

    # rem: area sets the upper support only. Growth acts on survivors of removal.
    for(i in 1:nsite.rem) {
      N.rem[first_pop.rem[i]] ~ dflat_count(capacity.rem[i])
      lambda.rem[i] ~ dlnorm(growth_meanlog,sdlog=growth_sdlog)
    }
    if(ntrans.rem>0) {
      for(t in 1:ntrans.rem) {
        releases.rem[t] ~ drelease_count(release_upper.rem[t],release_prob)
        growth_mean.rem[t] <- lambda.rem[trans_site.rem[t]]*
          (N.rem[trans_prev.rem[t]]-removed.rem[trans_prev.rem[t]])
        N.rem[trans_next.rem[t]] ~ dpois_plus_release(
          growth_mean.rem[t],releases.rem[t],capacity.rem[trans_site.rem[t]])
      }
    }
    # One vector likelihood per season retains all check dates and trap methods.
    for(s in 1:nseason.rem) {
      packed.rem[s_prob_first.rem[s]:s_prob_last.rem[s]] <- capture_checks(
        s_D.rem[s],s_Q.rem[s],
        min_on.rem[s_day_first.rem[s]:s_day_last.rem[s]],
        fyke_on.rem[s_day_first.rem[s]:s_day_last.rem[s]],
        bask_on.rem[s_day_first.rem[s]:s_day_last.rem[s]],
        log_min.rem[s_day_first.rem[s]:s_day_last.rem[s]],
        log_fyke.rem[s_day_first.rem[s]:s_day_last.rem[s]],
        log_bask.rem[s_day_first.rem[s]:s_day_last.rem[s]],
        area.rem[s_site.rem[s]],
        hand.rem[s_day_first.rem[s]:s_day_last.rem[s]],
        checked.rem[s_day_first.rem[s]:s_day_last.rem[s]],
        pm,pf,pb,ph,bAbait,bAbask,btr)
      pcap_days.rem[s] <- packed.rem[s_prob_last.rem[s]]
      cell_prob.rem[s_cell_first.rem[s]:s_cell_last.rem[s]] <- season_cell_probabilities(
        packed.rem[s_prob_first.rem[s]:s_prob_last.rem[s]],s_Q.rem[s])
      y.rem[s_cell_first.rem[s]:s_cell_last.rem[s]] ~ dremoval_season(
        cell_prob.rem[s_cell_first.rem[s]:s_cell_last.rem[s]],
        pcap_days.rem[s],N.rem[s_pop.rem[s]])
    }

    # sp: area sets the upper support only. Growth acts on survivors of removal.
    for(i in 1:nsite.sp) {
      N.sp[first_pop.sp[i]] ~ dflat_count(capacity.sp[i])
      lambda.sp[i] ~ dlnorm(growth_meanlog,sdlog=growth_sdlog)
    }
    if(ntrans.sp>0) {
      for(t in 1:ntrans.sp) {
        releases.sp[t] ~ drelease_count(release_upper.sp[t],release_prob)
        growth_mean.sp[t] <- lambda.sp[trans_site.sp[t]]*
          (N.sp[trans_prev.sp[t]]-removed.sp[trans_prev.sp[t]])
        N.sp[trans_next.sp[t]] ~ dpois_plus_release(
          growth_mean.sp[t],releases.sp[t],capacity.sp[trans_site.sp[t]])
      }
    }
    # One vector likelihood per season retains all check dates and trap methods.
    for(s in 1:nseason.sp) {
      packed.sp[s_prob_first.sp[s]:s_prob_last.sp[s]] <- capture_checks(
        s_D.sp[s],s_Q.sp[s],
        min_on.sp[s_day_first.sp[s]:s_day_last.sp[s]],
        fyke_on.sp[s_day_first.sp[s]:s_day_last.sp[s]],
        bask_on.sp[s_day_first.sp[s]:s_day_last.sp[s]],
        log_min.sp[s_day_first.sp[s]:s_day_last.sp[s]],
        log_fyke.sp[s_day_first.sp[s]:s_day_last.sp[s]],
        log_bask.sp[s_day_first.sp[s]:s_day_last.sp[s]],
        area.sp[s_site.sp[s]],
        hand.sp[s_day_first.sp[s]:s_day_last.sp[s]],
        checked.sp[s_day_first.sp[s]:s_day_last.sp[s]],
        pm,pf,pb,ph.sp,bAbait,bAbask,btr)
      pcap_days.sp[s] <- packed.sp[s_prob_last.sp[s]]
      cell_prob.sp[s_cell_first.sp[s]:s_cell_last.sp[s]] <- season_cell_probabilities(
        packed.sp[s_prob_first.sp[s]:s_prob_last.sp[s]],s_Q.sp[s])
      y.sp[s_cell_first.sp[s]:s_cell_last.sp[s]] ~ dremoval_season(
        cell_prob.sp[s_cell_first.sp[s]:s_cell_last.sp[s]],
        pcap_days.sp[s],N.sp[s_pop.sp[s]])
    }
})


# This function collects the filenames, dates and approved data corrections.
# Change these settings here so that all preparation functions use the same choices.
turtle_prep_settings <- function() list(
  # Set the CMR calendar, sampling dates and number of possible unseen turtles.
  cmr_start=as.Date('2025-07-10'), cmr_end=as.Date('2025-09-19'),
  cmr_sample_days=c(seq(as.Date('2025-07-10'),as.Date('2025-07-15'),by='day'),
                    seq(as.Date('2025-09-16'),as.Date('2025-09-19'),by='day')),
  cmr_area_m2=6810, n_aug=2000L, # extra unseen individuals; M = observed + n_aug
  visual_observers=c("Shaquille","João","Tatjana"),
  # Both history and visual readers use these exact filenames.
  cmr_files=c(July='CMR Invasive turtles Sintra Jul2025.xlsx',
              September='CMR Invasive turtles Sintra sept2025.xlsx'),
  visual_temperature_ref_c=25,
  visual_temperature_scale_c=5,
  visual_timezone='Europe/Lisbon',
  # Explicit units match the updated workbooks. Do not infer units from maxima.
  visual_cloud_units=c(July='percent',September='proportion'),
  # Record provenance here if known; do not silently replace workbook values.
  visual_temperature_source=c(July='Workbook Temperature row',
                              September='Workbook Temperature row'),
  # Set the Spanish calendar, sites, water areas and previously excluded trap records.
  spain_years=2011:2025,
  spain_sites=c('La Safor',"Ullal de l'Estany del Duc"),
  spain_area_m2=c('La Safor'=1468780-16987,"Ullal de l'Estany del Duc"=16987),
  bad_spain_traps=c('Safor_5_24','Safor_6_24','Safor_7_24','DucVol_24'),
  original_area_column='Pond circonference with 50m buffer', # habitat INSIDE pond, within 50 m of edge, m²
  # Correct a mistaken CMR ID BEFORE merging capture histories. source is
  # 'July'/'September'; source_row is the data-row number (excluding header).
  cmr_id_overrides=data.frame(
    source=c('September','September','July','July'),
    source_row=c(1L,19L,55L,69L),
    id=c('40204','70204','3994_A','3994_B')),
  # User-verified same-individual matches despite differences in species wording.
  # These resolve species disagreement flags only, NEVER capture conflicts.
  cmr_verified_ids=c('3973','3988','4024','4037','9218'),
  # User-approved date reassignment to first deployment; raw dates are retained.
  original_date_overrides=data.frame(
    source_row=c(253L,254L),Site=c('Naplas-to','Naplas-to'),
    original_date=as.Date(c('2015-04-23','2015-04-24')),
    Date=as.Date(c('2015-04-28','2015-04-28'))),
  # Defaults reproduce your check rule. Alternative uses observed capture dates
  # and the final day as checks for unknown schedules, and closes all seasons.
  check_rule='legacy', # or 'capture_dates_and_final'
  reference_mean='arithmetic' # or 'geometric'
)

# 2. SHARED HELPERS: simple transformations used by more than one dataset.
trap_levels <- c('Minnow','Fyke','Basking','Hand')
# This function takes the last four characters of a turtle ID, following the existing ID rule.
last4 <- function(x) { x <- as.character(x); substr(x,pmax(1,nchar(x)-3),nchar(x)) }
# This function puts the original trap descriptions into the four model categories.
norm_trap <- function(x) {
  z <- str_to_lower(str_trim(x))
  case_when(str_detect(z,'hand') ~ 'Hand', str_detect(z,'bask') ~ 'Basking',
            str_detect(z,'fyke') ~ 'Fyke',str_detect(z,'minnow|minow') ~ 'Minnow',
            TRUE ~ NA_character_)
}
# Match the genus Emys, not the substring in Pseudemys. Only M. leprosa
# is excluded from Mauremys; M. reevesii and other non-native species remain.
# This function identifies the native species excluded from the removal counts.
is_native_removal <- function(species) {
  z <- str_to_lower(str_squish(coalesce(as.character(species),'')))
  str_detect(z,'^emys\\b|^mauremys\\s+leprosa\\b')
}
# This function turns the recorded checking descriptions into the existing schedule categories.
norm_checked <- function(x) {
  z <- str_to_lower(str_trim(x))
  case_when(str_detect(z,'^daily') ~ 'daily',str_detect(z,'weekly') ~ 'weekly',
            str_detect(z,'2\\s*[-–—]?\\s*3') ~ '2-3',TRUE ~ 'unknown')
}
# This function removes differences in spacing and punctuation from Spanish trap IDs.
norm_trap_id <- function(x) {
  z <- stringr::str_to_lower(stringr::str_squish(as.character(x)))
  
  # Repair the observed encoding of ñ before removing punctuation.
  z <- stringr::str_replace_all(
    z,
    stringr::fixed("\u221a\u00b1"),
    "\u00f1"
  )
  
  stringr::str_replace_all(z, "[^[:alnum:]]", "")
}
# This function standardizes Spanish location names so spelling accents do not break matching.
norm_localidad <- function(x) {
  z <- iconv(str_to_lower(str_squish(as.character(x))),from='',to='ASCII//TRANSLIT')
  str_replace_all(z,'[^[:alnum:]]','')
}
# This function matches the Spanish gear descriptions to Minnow, Fyke, Basking or Hand.
norm_trap_spain <- function(x) {
  z <- str_to_lower(str_squish(x))
  # Preserve the old classification, including baited floating traps as Basking.
  # Review that grouping scientifically; do not change it unnoticed in a refactor.
  case_when(str_detect(z,'^nasa$|trampa nasa') ~ 'Fyke',
            str_detect(z,'suranell|minnow') ~ 'Minnow',
            str_detect(z,'soleamiento|flotante cebo') ~ 'Basking',
            str_detect(z,'salabre|^a mano$|ca√±a|caña|cana|^otros$') ~ 'Hand',
            TRUE ~ NA_character_)
}
# This function assigns each Spanish location to the two site groups used in this model.
assign_spain_site <- function(x) {
  z <- norm_localidad(x)
  case_when(is.na(z) | z=='' ~ NA_character_,
            str_detect(z,'ullaldelestanydelduc') ~ "Ullal de l'Estany del Duc",
            TRUE ~ 'La Safor')
}

# This function creates the checking schedule from the recorded frequency and capture dates.
# When the schedule is unknown, the existing rule puts the total at the last check.
make_checked <- function(span_days,capture_days,mode,rule='legacy') {
  # Create the checking days from the recorded schedule, with the existing unknown-schedule rule.
  out <- integer(span_days)
  if (!span_days) return(out)
  if (mode=='daily') out[] <- 1L
  else if (mode=='unknown') out[span_days] <- 1L
  else {
    interval <- if (mode=='weekly') 7L else 3L
    next_check <- 1L
    for (d in seq_len(span_days)) {
      if (d >= next_check || d %in% capture_days) {
        out[d] <- 1L; next_check <- d+interval
      }
    }
  }
  if (rule=='capture_dates_and_final') out[unique(c(capture_days,span_days))] <- 1L
  out
}
# This function marks whether a turtle was previously captured by a particular method.
# Only earlier days contribute, so the current capture cannot explain itself.
make_recp <- function(y,category) {
  # Carry earlier captures forward into the recapture indicator for this method.
  out <- matrix(0L,nrow(y),ncol(y),dimnames=dimnames(y))
  if (ncol(y)>1L) for (d in 2:ncol(y))
    out[,d] <- as.integer(out[,d-1L]>0 | y[,d-1L]==category)
  out
}

# This function gives each capture record its site, calendar slot, day and method index.
index_records <- function(records,meta,sites,years) {
  # Match site-year labels before calculating day offsets from season starts.
  keys <- paste(meta$Site,meta$Year,sep=':')
  if (anyDuplicated(keys)) stop('Duplicate site-year metadata.')
  q <- match(paste(records$Site,records$Year,sep=':'),keys)
  records$site <- match(records$Site,sites)
  records$year <- vapply(seq_len(nrow(records)),function(r)
    match(records$Year[r],years[records$site[r],]),integer(1))
  records$day <- as.integer(records$Date-meta$season_start[q])+1L
  if ('TrapType' %in% names(records)) records$method <- match(records$TrapType,trap_levels)
  records
}

# Build final removal arrays ONCE. Tables must already be aggregated by date/method.
# Metadata contains only usable seasons; gaps and padding stay zero in the arrays.
# This function puts cleaned captures, deployments and checks into matching arrays.
# It also checks that recorded captures have trapping effort in their check interval.
build_removal_arrays <- function(captures,effort,meta,sites,years,check_rule,check_evidence=NULL,hand_mode='original_proxy') {
  stopifnot(hand_mode %in% c('original_proxy','spain'))
  # Allocate matching day, method, site and year arrays.
  D <- max(meta$span_days,na.rm=TRUE); I <- length(sites); J <- ncol(years)
  dn <- list(day=seq_len(D),site=sites,yrslot=paste0('yr',seq_len(J)))
  y <- array(0L,c(D,4L,I,J),dimnames=list(day=seq_len(D),trap=trap_levels,
                                        site=sites,yrslot=dn$yrslot))
  e <- y
  # Index the aggregated capture and effort rows, then fill their array cells.
  cap <- index_records(captures,meta,sites,years)
  eff <- index_records(effort,meta,sites,years)
  for (tab in list(cap,eff)) {
    if (anyNA(tab[,c('day','method','site','year')]) || any(tab$day<1 | tab$day>D))
      stop('A record cannot be matched to its site/year/day.')
  }
  if (nrow(cap)) y[as.matrix(cap[,c('day','method','site','year')])] <- cap$n_caught
  if (nrow(eff)) e[as.matrix(eff[,c('day','method','site','year')])] <- eff$n_traps
  # Explicit array() keeps day/site/year dimensions even for one site or year.
  passive <- lapply(1:3,function(m) array(e[,m,,,drop=FALSE],c(D,I,J),dimnames=dn))
  names(passive) <- c('min','fyke','bask')
  # Build each season's check schedule from its metadata and evidence of captures.
  checked <- array(0L,c(D,I,J),dimnames=dn)
  for (r in seq_len(nrow(meta))) {
    i <- match(meta$Site[r],sites)
    if (is.na(i)) next
    j <- match(meta$Year[r],years[i,])
    if (is.na(j) || is.na(meta$span_days[r])) next
    span <- meta$span_days[r]
    capdays <- which(apply(y[,,i,j,drop=FALSE],1,sum)>0)
    if (!is.null(check_evidence)) {
      dates <- check_evidence$Date[check_evidence$Site==sites[i] & check_evidence$Year==years[i,j]]
      capdays <- sort(unique(c(capdays,as.integer(dates-meta$season_start[r])+1L)))
    }
    checked[seq_len(span),i,j] <- make_checked(span,capdays,meta$Checked[r],check_rule)
  }
  # Recorded Spanish hand campaigns define their own daily opportunity.
  hand <- array(as.integer(e[,4,,,drop=FALSE]>0),c(D,I,J),dimnames=dn)
  if(hand_mode=='original_proxy') {
  # Retain the old rule: in years with manual captures, manual opportunity
  # occurs on check days with passive traps operating. No effort invented otherwise.
  hand[] <- 0L
  manual_year <- apply(y[,4,,,drop=FALSE],c(3,4),sum)>0
  if (!is.null(check_evidence) && 'TrapType' %in% names(check_evidence)) {
    for (r in which(check_evidence$TrapType=='Hand')) {
      i <- match(check_evidence$Site[r],sites)
      j <- match(check_evidence$Year[r],years[i,])
      manual_year[i,j] <- TRUE
    }
  }
  for (i in seq_len(I)) for (j in seq_len(J)) if (manual_year[i,j])
    hand[,i,j] <- checked[,i,j]*as.integer(passive$min[,i,j]+passive$fyke[,i,j]+passive$bask[,i,j]>0)
  }
  # Sum methods into check totals and checks into annual totals; verify that nothing was lost.
  n_cap <- array(apply(y,c(1,3,4),sum),c(D,I,J),dimnames=dn)
  n_tot <- matrix(apply(n_cap,c(2,3),sum),I,J,dimnames=dn[2:3])
  sampled <- 1L*(apply(passive$min+passive$fyke+passive$bask+hand,c(2,3),sum)>0)
  stopifnot(sum(y)==sum(captures$n_caught), all(n_tot==apply(y,c(3,4),sum)))
  # Diagnostics are returned rather than silently repairing the likelihood inputs.
  # This local add function records an effort/check mismatch for review.
  problems <- list(); add <- function(i,j,d,m,issue) {
    problems[[length(problems)+1L]] <<- data.frame(site=sites[i],year_slot=j,
      calendar_year=years[i,j],day=d,method=m,issue=issue)
  }
  for (i in seq_len(I)) for (j in seq_len(J)) {
    for (d in which(n_cap[,i,j]>0 & checked[,i,j]==0)) add(i,j,d,NA,'Capture on noncheck day')
    active <- passive$min[,i,j]+passive$fyke[,i,j]+passive$bask[,i,j]+hand[,i,j]>0
    if (any(active) && !any(which(checked[,i,j]==1)>=max(which(active))))
      add(i,j,max(which(active)),NA,'No check after final deployment')
    m_eff <- cbind(passive$min[,i,j],passive$fyke[,i,j],passive$bask[,i,j],hand[,i,j])
    last <- 0L
    for (d in which(checked[,i,j]==1)) {
      for (m in 1:4) if (y[d,m,i,j]>0 && !any(m_eff[(last+1L):d,m]>0))
        add(i,j,d,trap_levels[m],'Capture without effort in check interval')
      last <- d
    }
  }
  list(y=y,effort=passive,hand=hand,checked=checked,n_cap=n_cap,n_tot=n_tot,
       sampled=sampled,D=D,I=I,J=J,issues=bind_rows(problems))
}

# CMR capture histories and unseen individuals.
# This function reads the Sintra capture histories, joins the turtle IDs across visits,
# and adds the possible unseen individuals.
prepare_cmr <- function(data_dir,cfg) {
  # Read the capture and protocol sheets using your local workbook filenames.
  files <- cfg$cmr_files
  if(!identical(names(files),c('July','September')) || anyNA(files))
    stop('Set cfg$cmr_files to the July and September workbook filenames.')
  raw <- lapply(files,function(f) read_excel(file.path(data_dir,f),sheet='Trapping'))
  prot <- lapply(files,function(f) read_excel(file.path(data_dir,f),sheet='Trapping protocol'))
  records <- bind_rows(lapply(names(raw),function(s) {
    raw[[s]] %>% transmute(source=s,source_row=row_number(),raw_id=as.character(PITTAG),
                           id=last4(PITTAG),Species=as.character(Species))
  }))
  # Apply the verified ID corrections before combining capture histories.
  ov <- cfg$cmr_id_overrides
  keys <- paste(records$source,records$source_row,sep=':'); ovkey <- paste(ov$source,ov$source_row,sep=':')
  if (anyDuplicated(ovkey) || any(!ovkey %in% keys)) stop('CMR ID overrides are duplicated or unmatched.')
  hit <- match(keys,ovkey); records$id[!is.na(hit)] <- ov$id[hit[!is.na(hit)]]
  if (anyNA(records$id) || any(records$id=='')) stop('Missing CMR turtle ID; resolve raw record.')
  date_seq <- seq(cfg$cmr_start,cfg$cmr_end,by='day')
  # Keep the original capture columns, which are Excel serial dates in headers.
  events <- bind_rows(lapply(names(raw),function(s) {
    cols <- if (s=='July') 2:7 else 2:5
    tab <- raw[[s]][,cols]
    dates <- as.Date(as.numeric(names(tab)),origin='1899-12-30')
    stopifnot(!anyNA(dates))
    lookup <- records %>% filter(source==s)
    bind_rows(lapply(seq_along(cols),function(k) tibble(
      source=s,source_row=seq_len(nrow(tab)),id=lookup$id,Date=dates[k],raw_method=as.character(tab[[k]]))))
  })) %>% mutate(TrapType=norm_trap(raw_method),category=match(TrapType,trap_levels)+1L)
  # Separate unrecognized methods and conflicting same-day records before constructing histories.
  unknown <- events %>% filter(!is.na(raw_method),str_trim(raw_method)!='',is.na(category))
  events <- events %>% filter(!is.na(category),Date %in% date_seq)
  event_conflicts <- events %>% group_by(id,Date) %>% summarise(n_methods=n_distinct(category),.groups='drop') %>% filter(n_methods>1)
  ids <- unique(records$id)
  obs <- matrix(1L,length(ids),length(date_seq),dimnames=list(ids,as.character(date_seq)))
  # Sequential assignment retains the old last-record-wins behaviour, but any
  # conflicting day/method is recorded and blocks prepare_count_inputs().
  for (r in seq_len(nrow(events))) obs[events$id[r],match(events$Date[r],date_seq)] <- events$category[r]
  # Append uncaptured possible individuals while retaining the observed turtle order.
  n_obs <- nrow(obs); M <- n_obs+cfg$n_aug
  y <- rbind(obs,matrix(1L,cfg$n_aug,ncol(obs)))
  rownames(y) <- c(ids,paste0('aug_',seq_len(cfg$n_aug)))
  colnames(y) <- colnames(obs)
  sampled <- as.integer(date_seq %in% cfg$cmr_sample_days)
  # Match trap numbers to the complete daily calendar, including days without deployment.
  proto <- bind_rows(lapply(prot,function(x) select(x,Date,`Basking traps`,`Minnow traps`,`Fyke traps`))) %>%
    mutate(date=as.Date(Date)) %>% group_by(date) %>%
    summarise(bask=sum(`Basking traps`,na.rm=TRUE),min=sum(`Minnow traps`,na.rm=TRUE),
              fyke=sum(`Fyke traps`,na.rm=TRUE),.groups='drop')
  proto <- tibble(date=date_seq) %>% left_join(proto,by='date') %>%
    mutate(across(c(bask,min,fyke),~replace_na(.x,0)))
  # Flag conflicting species records under an ID unless the match was verified.
  species_conflicts <- records %>% mutate(species_key=str_to_lower(str_squish(Species))) %>%
    group_by(id) %>% summarise(n_species=n_distinct(species_key[!is.na(species_key) & species_key!='']),.groups='drop') %>% filter(n_species>1)
  issue <- bind_rows(
    event_conflicts %>% transmute(id,issue='Multiple methods on same day'),
    species_conflicts %>% transmute(id,issue='Multiple species share an ID'),
    tibble(id=ids[rowSums(obs>1)==0],issue='ID without recognised capture'))
  verified_ids <- cfg$cmr_verified_ids
  if (is.null(verified_ids)) verified_ids <- character()
  verified <- issue$id %in% verified_ids & issue$issue %in%
    'Multiple species share an ID'
  verified_issues <- issue[verified,,drop=FALSE]
  issue <- issue[!verified,,drop=FALSE]
  if (any(y[,sampled==0,drop=FALSE]>1)) stop('CMR capture outside declared sampling days.')
  # A record without a recognised capture is audited rather than silently treated as augmentation.
  list(y=y,obs=obs,w=c(rep(1L,n_obs),rep(NA_integer_,cfg$n_aug)),M=M,n_obs=n_obs,
       sampled=sampled,dates=date_seq,effort=list(min=proto$min,fyke=proto$fyke,bask=proto$bask),
       recp=lapply(2:5,function(k) make_recp(y,k)),records=records,
       audit=list(cmr_ids=issue,cmr_verified_matches=verified_issues,cmr_unknown_methods=unknown),raw=raw)
}

# Original removal counts, trapping effort and annual calendars.
# This function reads the original removal workbooks and keeps capture counts,
# trap deployments and checking information aligned for each site and season.
prepare_original <- function(data_dir,cfg) {
  # Read the original captures, deployments and checking-frequency records.
  f <- file.path(data_dir,'Trapping Datasheet Trachemys.xlsx')
  raw <- read_excel(f,sheet='Captures'); protocol <- read_excel(f,sheet='Trap details')
  visit_raw <- read_excel(f,sheet='SITE')
  visits <- visit_raw %>% transmute(SessionID=`Session ID`,Site=`Pond name`,Country,Checked=norm_checked(Checked))
  if (anyDuplicated(visits$SessionID)) stop('Duplicate Session IDs in SITE sheet; resolve before joining.')
  p <- protocol %>% transmute(SessionID=SITE,TrapType=norm_trap(Trap),
                              date_in=as.Date(`Date placement`),date_out=as.Date(`Date removal`)) %>%
    left_join(visits,by='SessionID')
  p_valid <- p %>% filter(!is.na(Site),!is.na(TrapType),!is.na(date_in),!is.na(date_out))
  if (any(p_valid$date_out<p_valid$date_in)) stop('Reversed deployment dates in original protocol.')
  effort <- p_valid %>% rowwise() %>% mutate(Date=list(seq(date_in,date_out,by='day'))) %>%
    unnest(Date) %>% ungroup() %>% mutate(Year=year(Date)) %>% count(Site,Year,Date,TrapType,name='n_traps')
  # Retain row identifiers and convert capture dates, gear and reported turtle totals.
  records <- raw %>% mutate(source='Captures',source_row=row_number(),SessionID=`Session ID`,
    Date=as.Date(`Date Capture`),TrapType=norm_trap(`Type of trap`),
    n_row=coalesce(`Number of Turtles`,as.double(`Caught turtle (Y/N)` %in% c('Y','y','Yes','YES')))) %>%
    left_join(visits %>% select(SessionID,Site),by='SessionID') %>% mutate(Year=year(Date))
  # Apply approved date adjustments before aggregating capture counts.
  # Guard by row, site and original date so a reordered workbook cannot silently
  # receive an override intended for a different turtle.
  records$Date_original <- records$Date
  records$date_adjusted <- FALSE
  date_ov <- cfg$original_date_overrides
  if (!is.null(date_ov) && nrow(date_ov)>0L) {
    hit <- match(date_ov$source_row,records$source_row)
    if (anyDuplicated(date_ov$source_row) || anyNA(hit) ||
        anyNA(date_ov$Date) || anyNA(records$Site[hit]) || anyNA(records$Date[hit]) ||
        any(records$Site[hit] != date_ov$Site) ||
        any(records$Date[hit] != as.Date(date_ov$original_date)))
      stop('Original date override does not match its expected record; review the workbook.')
    records$Date[hit] <- as.Date(date_ov$Date)
    records$date_adjusted[hit] <- TRUE
    records$Year <- year(records$Date)
  }
  # Flag native turtles before aggregating target removals; lengths are not used.
  records$native <- is_native_removal(records$Species)
  usable <- records %>% filter(!is.na(Site),!is.na(Date),!is.na(TrapType))
  stopifnot(all(is.finite(usable$n_row)),all(usable$n_row>=0),all(usable$n_row==floor(usable$n_row)))
  # Native records contribute ZERO target removals. Retain their dates as
  # evidence of observation/checking; do not erase trapping effort on those dates.
  captures <- usable %>% group_by(Site,Year,Date,TrapType) %>%
    summarise(n_caught=sum(if_else(native,0,n_row)),.groups='drop')
  # Preserve legacy season bounds: protocol is preferred, captures supply a
  # season only where protocol has none. Outside-window records are audited.
  meta_p <- p %>% filter(!is.na(Site),!is.na(date_in),!is.na(date_out)) %>%
    mutate(Year=year(date_in)) %>% group_by(Site,Year) %>%
    summarise(start_p=min(pmin(date_in,date_out)),end_p=max(pmax(date_in,date_out)),.groups='drop')
  meta_c <- captures %>% group_by(Site,Year) %>% summarise(start_c=min(Date),end_c=max(Date),.groups='drop')
  meta <- full_join(meta_p,meta_c,by=c('Site','Year')) %>%
    transmute(Site,Year,season_start=coalesce(start_p,start_c),season_end=coalesce(end_p,end_c))
  # As before, frequency is the modal session-level label for each site-year.
  session_years <- p %>% filter(!is.na(date_in),!is.na(date_out)) %>% group_by(SessionID) %>%
    summarise(start=min(date_in),end=max(date_out),.groups='drop') %>% rowwise() %>%
    mutate(Year=list(seq(year(start),year(end)))) %>% unnest(Year) %>% ungroup()
  mode <- visits %>% inner_join(session_years,by='SessionID') %>% count(Site,Year,Checked) %>%
    group_by(Site,Year) %>% slice_max(n,with_ties=FALSE) %>% ungroup() %>% select(Site,Year,Checked)
  meta <- meta %>% left_join(mode,by=c('Site','Year')) %>% mutate(Checked=coalesce(Checked,'unknown'),
    span_days=as.integer(season_end-season_start)+1L) %>% arrange(Site,Year)
  # Create a complete annual calendar for each site, including intervening years without trapping.
  yr <- bind_rows(effort %>% select(Site,Year),captures %>% select(Site,Year)) %>%
    group_by(Site) %>% summarise(first=min(Year),last=max(Year),.groups='drop') %>% arrange(Site)
  sites <- yr$Site; J <- max(yr$last-yr$first+1L)
  years <- matrix(NA_integer_,length(sites),J,dimnames=list(site=sites,slot=paste0('yr',seq_len(J))))
  for (i in seq_along(sites)) years[i,seq_len(yr$last[i]-yr$first[i]+1L)] <- seq(yr$first[i],yr$last[i])
  # This local function marks records inside their declared trapping season.
  in_window <- function(tab) tab %>% left_join(meta %>% select(Site,Year,season_start,season_end),by=c('Site','Year')) %>%
    mutate(in_window=!is.na(season_start) & Date>=season_start & Date<=season_end)
  cr <- in_window(usable); ef <- in_window(effort); ca <- in_window(captures)
  arrays <- build_removal_arrays(filter(ca,in_window),filter(ef,in_window),meta,sites,years,cfg$check_rule,
    check_evidence=cr %>% filter(in_window,n_row>0) %>% select(Site,Year,Date,TrapType))
  used <- cr %>% filter(in_window,n_row>0,!native)
  used <- index_records(used,meta,sites,years)
  # Match one water-area value and country to each original site.
  areas <- visit_raw %>% transmute(Site=`Pond name`,area_m2=.data[[cfg$original_area_column]]) %>% distinct()
  if (anyDuplicated(areas$Site)) stop('Conflicting original site areas; choose one value per site.')
  country <- visits %>% transmute(Site=str_squish(Site),Country=str_squish(Country)) %>% distinct()
  if (anyDuplicated(country$Site)) stop('Conflicting country values per original site.')
  countries <- country$Country[match(str_squish(sites),country$Site)]
  list(arrays=arrays,sites=sites,years=years,meta=meta,records=used,
       area=areas$area_m2[match(sites,areas$Site)]/1000,country=countries,
       audit=list(original_date_adjustments=records %>% filter(date_adjusted) %>%
                    select(source_row,Site,Date_original,Date,TrapType,n_row),
                  original_excluded=records %>% filter(native|is.na(Site)|is.na(Date)|is.na(TrapType)),
                  original_native_captures=records %>% filter(native,n_row>0),
                  original_outside_window=cr %>% filter(!in_window,n_row>0,!native),
                  original_protocol_excluded=p %>% filter(is.na(Site)|is.na(TrapType)|is.na(date_in)|is.na(date_out)),
                  original_model_issues=arrays$issues),
       raw=list(captures=raw,protocol=protocol,visits=visit_raw))
}

prepare_spain <- function(data_dir,cfg) {
  # Read Spanish deployment dates and individual capture records.
  # Read all fields as text so trap IDs are not changed by numeric inference.
  filenames <- c(traps='Spanish Trap infromation data.csv',captures='Spanish capture data.csv')
  files <- lapply(filenames,function(f) read.csv(file.path(data_dir,f),
    check.names=FALSE,stringsAsFactors=FALSE,colClasses='character',
    na.strings=c('','NA'),fileEncoding='UTF-8-BOM'))
  parse_issues <- list()
  for(source in names(files)) {
    fields <- if(source=='traps') c('Colocada','Retirada') else 'Fecha'
    needed <- if(source=='traps') c('Estacion','Localidad','TipoTrampa',fields) else
      c('Estacion muestreo','Especie',fields)
    if(!all(needed %in% names(files[[source]])))
      stop('Missing columns in ',filenames[source],': ',paste(setdiff(needed,names(files[[source]])),collapse=', '))
    for(field in fields) {
      text <- trimws(files[[source]][[field]])
      parsed <- as.Date(text,format='%d/%m/%Y')
      invalid <- which(!is.na(text) & nzchar(text) & is.na(parsed))
      if(length(invalid)) parse_issues[[length(parse_issues)+1L]] <- data.frame(
        file=filenames[source],source_row=invalid,column=field,value=text[invalid],
        issue='Date is not day/month/year')
      files[[source]][[field]] <- parsed
    }
  }
  traps <- files$traps; raw <- files$captures
  start <- as.Date(paste0(min(cfg$spain_years),'-01-01')); end <- as.Date(paste0(max(cfg$spain_years),'-12-31'))
  bad <- norm_trap_id(cfg$bad_spain_traps)
  p <- traps %>% transmute(TrapID_key=norm_trap_id(Estacion),Site=assign_spain_site(Localidad),
    TrapType=norm_trap_spain(TipoTrampa),date_in=as.Date(Colocada),date_out=as.Date(Retirada))
  valid <- p %>% filter(!TrapID_key %in% bad,!is.na(date_in),!is.na(date_out),date_out>=start,date_in<=end) %>%
    mutate(date_in=pmax(date_in,start),date_out=pmin(date_out,end))
  stopifnot(!anyNA(valid$Site),!anyNA(valid$TrapType),all(valid$date_in<=valid$date_out))
  # Check that each usable deployment ID has one site and one gear classification.
  lookup <- valid %>% distinct(TrapID_key,Site,TrapType) %>% group_by(TrapID_key) %>% summarise(
    n_sites=n_distinct(Site),n_methods=n_distinct(TrapType),
    Site=if (n_distinct(Site)==1L) first(Site) else NA_character_,
    TrapType=if (n_distinct(TrapType)==1L) first(TrapType) else NA_character_,.groups='drop')
  # Keep source row IDs and capture dates before applying exclusions.
  records <- raw %>% mutate(source='Spain',source_row=row_number(),
    TrapID_key=norm_trap_id(`Estacion muestreo`),Date=as.Date(Fecha),Year=year(Date))
  # Spain keeps Trachemys only, as in the uploaded script. Other datasets retain
  # their existing non-native species coverage. This difference is exposed in review tables.
  records <- records %>% mutate(excluded_reason=case_when(
    is.na(Date)|Date<start|Date>end ~ 'Outside study dates or missing date',
    is_native_removal(Especie) ~ 'Native species',
    !str_detect(str_to_lower(coalesce(Especie,'')),'trachemys') ~ 'Not Trachemys',
    TrapID_key %in% bad ~ 'Known malformed trap record',TRUE ~ NA_character_))
  # Match retained captures to deployment IDs and count catches by day and method.
  eligible <- records %>% filter(is.na(excluded_reason)) %>%
    left_join(lookup %>% select(TrapID_key,Site,TrapType),by='TrapID_key')
  # Reclassify only the five approved IDs, in their recorded years and location.
  approved_other <- tibble::tibble(
    TrapID_key = norm_trap_id(c(
      "s/nB_12", "Palangre_Xer_12", "387b_15", "X4_16", "TF PEPE_15"
    )),
    Year = c(2012L, 2012L, 2015L, 2016L, 2015L)
  )
  
  other_rows <- which(
    (is.na(eligible$Site) | is.na(eligible$TrapType)) &
      paste(eligible$TrapID_key, eligible$Year) %in%
      paste(approved_other$TrapID_key, approved_other$Year) &
      norm_localidad(eligible$Localidad) == "marjaldelasafor"
  )
  
  # Preserve the original records and document their reassignment.
  other_reclassified <- eligible[other_rows, , drop = FALSE] %>%
    mutate(
      assigned_site = "La Safor",
      assigned_method = "Hand",
      reason = "User-approved pooling into Spanish manual/other removals"
    )
  
  eligible$Site[other_rows] <- "La Safor"
  eligible$TrapType[other_rows] <- "Hand"
  used <- eligible %>% filter(!is.na(Site),!is.na(TrapType))
  cap <- used %>% count(Site,Year,Date,TrapType,name='n_caught')
  # One deployment ID counts once on a date, even if its recorded intervals overlap.
  eff_recorded <- valid %>% rowwise() %>% mutate(Date=list(seq(date_in,date_out,by='day'))) %>%
    unnest(Date) %>% ungroup() %>% mutate(Year=year(Date)) %>%
    distinct(Site,Year,Date,TrapID_key,TrapType) %>% count(Site,Year,Date,TrapType,name='n_traps')
  # Spanish traps are checked daily while deployed. Recorded deployments
  # therefore define opportunity days, including days with zero captures.
  other_opportunities <- eff_recorded %>%
    distinct(Site, Year, Date) %>%
    mutate(
      TrapType = "Hand",
      n_traps = 1L,
      effort_source = "Recorded manual campaign or active-trap check day"
    )
  
  # Preserve the existing passive-effort repairs.
  # Manual/other effort is never inferred from a successful capture alone.
  key <- c("Site", "Year", "Date", "TrapType")
  
  passive_recorded <- eff_recorded %>%
    filter(TrapType != "Hand")
  
  repairs <- cap %>%
    filter(TrapType != "Hand") %>%
    left_join(passive_recorded, by = key) %>%
    filter(is.na(n_traps) | n_traps == 0) %>%
    mutate(
      n_traps = 1L,
      effort_source = "minimum inferred from capture"
    )
  
  # One manual/other opportunity per date, even if campaigns overlap.
  eff <- bind_rows(
    mutate(passive_recorded, effort_source = "recorded"),
    repairs %>% select(all_of(key), n_traps, effort_source),
    other_opportunities
  )
  
  # Keep unsupported capture dates visible for review.
  other_without_opportunity <- cap %>%
    filter(TrapType == "Hand") %>%
    anti_join(other_opportunities, by = c("Site", "Year", "Date"))
  # Build Spanish season bounds from retained effort and capture dates.
  dates <- bind_rows(select(eff,Site,Year,Date),select(cap,Site,Year,Date))
  meta <- dates %>% group_by(Site,Year) %>% summarise(season_start=min(Date),season_end=max(Date),.groups='drop') %>%
    right_join(expand_grid(Site=cfg$spain_sites,Year=cfg$spain_years),by=c('Site','Year')) %>%
    mutate(span_days=as.integer(season_end-season_start)+1L,Checked='daily') %>% arrange(Site,Year)
  sites <- cfg$spain_sites
  years <- matrix(rep(cfg$spain_years,each=length(sites)),nrow=length(sites),
                  dimnames=list(site=sites,slot=paste0('yr',seq_along(cfg$spain_years))))
  arrays <- build_removal_arrays(cap,eff,meta,sites,years,cfg$check_rule,hand_mode='spain')
  used <- index_records(used,meta,sites,years)
  list(arrays=arrays,sites=sites,years=years,meta=meta,
       records=used,
       area=unname(cfg$spain_area_m2[sites])/1000,country=rep('Spain',length(sites)),
       audit=list(spain_excluded=records %>% filter(!is.na(excluded_reason)),
         spain_unmatched=eligible %>% filter(is.na(Site)|is.na(TrapType)),
         spain_lookup_conflicts=lookup %>% filter(n_sites!=1|n_methods!=1),
         spain_effort_repairs = repairs,
         spain_other_reclassified = other_reclassified,
         spain_other_opportunities = other_opportunities,
         spain_other_without_opportunity = other_without_opportunity,
         spain_model_issues=arrays$issues,spain_csv_parse_problems=bind_rows(parse_issues)),
       effort=eff,raw=list(captures=raw,traps=traps))
}

# This function reads Sintra, original removal and Spanish count records.
# It recalculates the reference area and trap count from these retained datasets.
prepare_turtle_data <- function(data_dir='Data',cfg=turtle_prep_settings()) {
  # Check calendars and preparation choices before reading any workbook.
  stopifnot(cfg$check_rule %in% c('legacy','capture_dates_and_final'),
    cfg$reference_mean %in% c('arithmetic','geometric'),
    length(cfg$n_aug)==1L,is.finite(cfg$n_aug),cfg$n_aug>=1,
    cfg$n_aug==floor(cfg$n_aug),cfg$cmr_start<=cfg$cmr_end,
    is.finite(cfg$cmr_area_m2),cfg$cmr_area_m2>0,
    length(cfg$spain_years)>0L,all(diff(cfg$spain_years)==1),
    all(is.finite(cfg$spain_area_m2[cfg$spain_sites])),all(cfg$spain_area_m2[cfg$spain_sites]>0))
  cmr <- prepare_cmr(data_dir,cfg)
  rem <- prepare_original(data_dir,cfg)
  sp <- prepare_spain(data_dir,cfg)
  a <- rem$arrays; b <- sp$arrays
  country_levels <- sort(unique(rem$country[!is.na(rem$country)]))
  country <- match(rem$country,country_levels)

  # Keep the observed histories, effort and rectangular annual bookkeeping.
  # The rectangular removal arrays are compacted before a NIMBLE model is built.
  C <- list(M=cmr$M,n_days_cjs=ncol(cmr$y),
    recp.m=cmr$recp[[1]],recp.f=cmr$recp[[2]],
    recp.b=cmr$recp[[3]],recp.h=cmr$recp[[4]],
    sampled.cjs=unname(cmr$sampled),pond_size.cjs=cfg$cmr_area_m2/1000,
    sampled.rem=a$sampled,nsite.rem=a$I,ndays.rem=a$D,nyears.rem=a$J,
    pond_size.rem=rem$area,n_country=length(country_levels),country=country,
    Portugal=match('Portugal',country_levels),traptypes=4L,
    sampled.sp=b$sampled,nsite.sp=b$I,ndays.sp=b$D,nyears.sp=b$J,pond_size.sp=sp$area)
  d <- list(y_cat_cjs=cmr$y,w=cmr$w,
    nr.bask.cjs=as.numeric(cmr$effort$bask),
    nr.fykes.cjs=as.numeric(cmr$effort$fyke),nr.minnows.cjs=as.numeric(cmr$effort$min),
    y.rem=a$y,n_cap=a$n_cap,n_tot=a$n_tot,
    no_min_rem=a$effort$min,no_fyke_rem=a$effort$fyke,no_bask_rem=a$effort$bask,
    hand_trap_rem=a$hand,checked.rem=a$checked,
    y.sp=b$y,n_cap.sp=b$n_cap,n_tot.sp=b$n_tot,
    no_min.sp=b$effort$min,no_fyke.sp=b$effort$fyke,no_bask.sp=b$effort$bask,
    hand_trap.sp=b$hand,checked.sp=b$checked)

  # Recompute references from retained data. Area gives each removal site and
  # Sintra one value; trap number pools positive counts across method/site/day cells.
  # Arithmetic means average those values directly; geometric means average their logs.
  areas <- c(C$pond_size.cjs, C$pond_size.rem, C$pond_size.sp)
  counts <- unlist(
    c(cmr$effort, a$effort, b$effort),
    use.names = FALSE
  )
  stopifnot(all(is.finite(areas)),all(areas>0),all(is.finite(counts)),
    all(counts>=0),any(counts>0))
  ref_mean <- if(cfg$reference_mean=='arithmetic') mean else function(x) exp(mean(log(x)))
  C$ref_pond <- ref_mean(areas)
  C$ref_trap <- ref_mean(counts[counts>0])
  for(tag in c('cjs','rem','sp')) {
    C[[paste0('log_area_',tag)]] <- log(C[[paste0('pond_size.',tag)]]/C$ref_pond)
    effort <- switch(tag,cjs=cmr$effort,rem=a$effort,sp=b$effort)
    for(m in names(effort)) {
      n <- effort[[m]]; on <- n; logs <- n
      on[] <- as.integer(n>0); logs[] <- 0
      logs[n>0] <- log(n[n>0]/C$ref_trap)
      C[[paste0(m,'_on_',tag)]] <- on
      C[[paste0('log_',m,'_',tag)]] <- logs
    }
  }

  # Retain audits and source records, then attach the survey weather and counts.
  audit <- c(cmr$audit,rem$audit,sp$audit)
  out <- list(Removal.const=C,Removal.data=d,
    sites=rem$sites,sites_df=tibble(Pond=rem$sites,Country=rem$country),
    year_slots=rem$years,day_index=rem$meta %>% rename(Pond=Site),
    spain_sites=sp$sites,years_sp=sp$years,spain_years=cfg$spain_years,
    spanish_site_year_meta=sp$meta,
    cmr_dates=cmr$dates,capture_records=list(cmr=cmr$records,rem=rem$records,sp=sp$records),
    audit=audit,audit_summary=tibble(table=names(audit),rows=vapply(audit,nrow,integer(1))),
    reference_scaling=list(method=cfg$reference_mean,area_to_m2=1000,
      ref_pond=C$ref_pond,ref_pond_m2=1000*C$ref_pond,ref_trap=C$ref_trap,
      area_values='One original-removal footprint per site, plus Sintra; Spain uses these fixed references',
      trap_values='Positive original-removal and CMR passive counts; Spain uses these fixed references'),
    settings=cfg)
  out$overview <- tibble(dataset=c('CMR unique observed','Original removal','Spain removal'),
    turtles=c(sum(rowSums(cmr$obs>1)>0),sum(a$n_tot),sum(b$n_tot)))
  out <- add_cmr_visual(out,data_dir,n_aug=cfg$n_aug,observers=cfg$visual_observers)
  print(out$overview)
  message('Prepared capture totals and effort. Inspect prep$audit_summary; ',
          'prepare_count_inputs() checks readiness for the model.')
  out
}

# Optional: compare the new arrays against objects from a run of the old script.
# Differences in dimnames or numeric storage mode alone are ignored.
# This function compares prepared arrays with an earlier version to reveal any change in data.
compare_preparation <- function(prep,old_const,old_data) {
  # This local function compares matching array names without treating storage labels as data changes.
  compare <- function(new,old,group) bind_rows(lapply(intersect(names(new),names(old)),function(nm) {
    x <- new[[nm]]; y <- old[[nm]]
    tibble(group=group,object=nm,same_dimensions=identical(dim(x),dim(y)),
      same_values=isTRUE(all.equal(as.vector(x),as.vector(y),check.attributes=FALSE)))
  }))
  bind_rows(compare(prep$Removal.const,old_const,'constants'),compare(prep$Removal.data,old_data,'data'))
}

# 8. VISUAL SURVEYS, WEATHER AND AUGMENTATION.
# Safe for an already-cleaned prep: does not reread/reclassify capture records,
# alter removal arrays or change reference effort.
# All surveyed turtles and the CMR population include native species.
# This function matches visual counts, temperature and survey time to the Sintra calendar.
# It also resizes the augmented CMR histories without changing observed turtle records.
add_cmr_visual <- function(prep, data_dir, n_aug=2000L,
                           observers=c("Shaquille","João","Tatjana")) {
  # Check the requested augmentation and the selected observer names.
  stopifnot(length(n_aug)==1L,is.finite(n_aug),n_aug>=1,n_aug==floor(n_aug),
            length(observers)>=2L,!anyDuplicated(observers))
  # Keep observed histories, then append the requested number of unseen turtles.
  y <- prep$Removal.data$y_cat_cjs
  observed <- rowSums(y>1)>0
  if (any(!observed & !is.na(prep$Removal.data$w) & prep$Removal.data$w==1))
    stop('An uncaptured row has known membership: resolve before resizing augmentation.')
  y <- y[observed,,drop=FALSE]
  ids <- rownames(y)
  if (is.null(ids)) stop('CMR row IDs are required to preserve individual alignment.')
  n_obs <- nrow(y)
  y <- rbind(y,matrix(1L,n_aug,ncol(y)))
  rownames(y) <- c(ids,paste0('aug_',seq_len(n_aug)))
  colnames(y) <- as.character(prep$cmr_dates)
  prep$Removal.data$y_cat_cjs <- y
  prep$Removal.data$w <- c(rep(1L,n_obs),rep(NA_integer_,n_aug))
  prep$Removal.const$M <- nrow(y)
  for (m in seq_along(c('m','f','b','h'))) {
    nm <- paste0('recp.',c('m','f','b','h')[m])
    prep$Removal.const[[nm]] <- make_recp(y,m+1L)
  }
  prep$settings$n_aug <- as.integer(n_aug)
  prep$settings$visual_observers <- observers

  # Read the temperature scaling, time zone and explicit cloud-cover units.
  cfg <- prep$settings
  files <- cfg$cmr_files
  if(!identical(names(files),c('July','September')) || anyNA(files))
    stop('Set prep$settings$cmr_files to the July and September workbook filenames.')
  tref <- cfg$visual_temperature_ref_c
  tscale <- cfg$visual_temperature_scale_c
  tz <- cfg$visual_timezone
  cloud_units <- cfg$visual_cloud_units
  temperature_source <- cfg$visual_temperature_source
  if(length(tref)!=1L || !is.finite(tref) || length(tscale)!=1L ||
     !is.finite(tscale) || tscale<=0 || length(tz)!=1L || !tz %in% OlsonNames())
    stop('Set valid temperature reference/scale and timezone in prep$settings (see the defaults above).')
  if(!all(names(files) %in% names(cloud_units)) ||
     any(!cloud_units[names(files)] %in% c('percent','proportion')) ||
     !all(names(files) %in% names(temperature_source)))
    stop('Specify cloud units and temperature provenance for each workbook in prep$settings.')
  # List columns preserve Excel Date cells, text labels and numeric counts.
  # Never treat an absent observer/section as a zero count.
  tables <- lapply(names(files),function(src) {
    tab <- read_excel(file.path(data_dir,files[[src]]),sheet='Count surveys',
                      col_names=FALSE,col_types='list',.name_repair='minimal')
    # This local function retrieves an Excel cell without losing its stored type.
    value <- function(r,c) tab[[c]][[r]]
    dates <- rep(as.Date(NA),ncol(tab))
    for (cc in 2:ncol(tab)) {
      v <- value(1,cc)
      if (length(v)==1L && !is.na(v)) {
        if (inherits(v,c('POSIXt','Date'))) dates[cc] <- as.Date(v)
        else if (is.numeric(v) && v>40000 && v<60000)
          dates[cc] <- as.Date(v,origin='1899-12-30')
      }
    }
    cols <- which(!is.na(dates))
    if (!length(cols)) stop('No survey dates found in ',files[[src]])
    # Find weather and time rows by their labels rather than fixed row numbers.
    labels <- vapply(seq_len(nrow(tab)),function(rr) {
      v <- value(rr,1)
      if(!length(v) || is.na(v)) '' else tolower(str_squish(as.character(v)))
    },character(1))
    time_row <- which(labels=='time')
    temperature_row <- which(labels=='temperature')
    cloud_row <- which(labels=='cloud cover')
    if(length(time_row)!=1L || length(temperature_row)!=1L || length(cloud_row)>1L)
      stop('Expected one Time row and one Temperature row (Celsius) in ',files[[src]])
    # Cell conversion is local to this reader, not a later restructuring step.
    # This local function reads one weather value and reports invalid cells.
    read_number <- function(rr,cc) {
      if(!length(rr)) return(NA_real_)
      v <- value(rr,cc)
      if(!length(v) || is.na(v) || trimws(as.character(v)) %in% c('','NA')) return(NA_real_)
      ans <- suppressWarnings(as.numeric(v))
      if(length(ans)!=1L || !is.finite(ans))
        stop('Invalid numeric weather value: ',src,' row ',rr,' column ',cc)
      ans
    }
    # Convert Excel or written survey times into seconds since midnight.
    seconds <- vapply(cols,function(cc) {
      v <- value(time_row,cc)
      if(!length(v) || is.na(v)) return(NA_real_)
      if(inherits(v,'POSIXt')) v <- format(v,'%H:%M:%S',tz='UTC')
      if(inherits(v,'difftime')) {
        ans <- as.numeric(v,units='secs')
      } else if(is.numeric(v)) {
        ans <- as.numeric(v)*86400
      } else {
        v <- trimws(as.character(v))
        if(!grepl('^[0-9]{1,2}:[0-9]{2}(:[0-9]{2})?$',v))
          stop('Use an Excel time or HH:MM for ',src,' column ',cc)
        hms <- as.numeric(strsplit(v,':',fixed=TRUE)[[1]])
        if(length(hms)==2L) hms <- c(hms,0)
        if(hms[1]>=24 || hms[2]>=60 || hms[3]>=60)
          stop('Invalid survey clock time in ',src,' column ',cc)
        ans <- sum(hms*c(3600,60,1))
      }
      ans <- round(ans)
      if(!is.finite(ans) || ans<0 || ans>=86400)
        stop('Invalid survey clock time in ',src,' column ',cc)
      ans
    },numeric(1))
    # Read temperature in Celsius and convert cloud cover to a common percentage scale.
    temperature <- vapply(cols,function(cc) read_number(temperature_row,cc),numeric(1))
    cloud_raw <- vapply(cols,function(cc) read_number(cloud_row,cc),numeric(1))
    cloud_percent <- cloud_raw * (if(cloud_units[[src]]=='proportion') 100 else 1)
    if(any(!is.na(cloud_percent) & (cloud_percent<0 | cloud_percent>100)))
      stop('Cloud cover outside 0-100% after conversion in ',src,'; check cfg$visual_cloud_units.')
    clock <- ifelse(is.na(seconds),NA_character_,sprintf('%02d:%02d:%02d',
      as.integer(seconds%/%3600),as.integer((seconds%%3600)%/%60),as.integer(seconds%%60)))
    weather <- tibble(source=src,Date=dates[cols],time=clock,
      datetime=as.POSIXct(paste(dates[cols],clock),format='%Y-%m-%d %H:%M:%S',tz=tz),
      timezone=tz,temperature_c=temperature,temperature_source=temperature_source[[src]],
      cloud_cover_raw=cloud_raw,cloud_cover_unit=cloud_units[[src]],
      cloud_cover_percent=cloud_percent)
    # Read each observer's counts separately for the two surveyed sections.
    section <- NA_integer_; rows <- list()
    for (rr in 2:nrow(tab)) {
      label <- value(rr,1)
      if (!length(label) || is.na(label)) next
      label <- str_squish(as.character(label))
      if (grepl('^Vantage point [12]$',label)) {
        section <- as.integer(sub('Vantage point ','',label)); next
      }
      if (is.na(section) || label=='') next
      for (cc in cols) {
        v <- value(rr,cc)
        raw <- if (!length(v) || is.na(v)) NA_character_ else as.character(v)
        count <- suppressWarnings(as.numeric(raw))
        if (!is.na(raw) && (!is.finite(count) || count<0 || count!=floor(count)))
          stop('Invalid survey count: ',src,' row ',rr,' column ',cc)
        rows[[length(rows)+1L]] <- tibble(source=src,source_row=rr,
          Date=dates[cc],observer=label,section=section,count=count)
      }
    }
    list(records=bind_rows(rows),weather=weather)
  })
  # Combine months and keep only complete section pairs for selected observers.
  records <- bind_rows(lapply(tables,function(x) x$records))
  weather <- bind_rows(lapply(tables,function(x) x$weather))
  if(anyDuplicated(weather$Date)) stop('More than one weather record for the same survey date.')
  if (anyDuplicated(records[c('Date','observer','section')]))
    stop('Duplicate date/observer/section counts: do not sum repeated surveys.')
  paired <- records %>% group_by(source,Date,observer) %>% summarise(
    section1=if (any(section==1)) count[match(1,section)] else NA_real_,
    section2=if (any(section==2)) count[match(2,section)] else NA_real_,
    .groups='drop') %>% mutate(total=section1+section2,
      reason=case_when(!observer %in% observers ~ 'Observer not selected',
        !Date %in% prep$cmr_dates ~ 'Outside CMR timeline',
        is.na(total) ~ 'Incomplete section pair',TRUE ~ NA_character_))
  used <- paired %>% filter(is.na(reason)) %>% arrange(Date,match(observer,observers))
  if (!nrow(used) || !all(observers %in% used$observer))
    stop('Each selected observer needs at least one complete survey.')
  dates <- sort(unique(used$Date))
  day <- match(dates,prep$cmr_dates)
  # Assumes same-day passive captures remained in traps until this survey,
  # with release after checking; no carry-over holding between survey dates.
  held <- colSums(y>=2L & y<=4L)[day]
  surveys <- tibble(survey=seq_along(dates),Date=dates,cmr_day=day,
                    trapped=as.integer(held))
  # Attach weather by date and scale temperature using the fixed reference and unit.
  surveys <- left_join(surveys,weather,by='Date')
  missing_weather <- !is.finite(surveys$temperature_c) | is.na(surveys$datetime)
  if(any(missing_weather)) stop('Missing temperature/time for retained survey(s): ',
    paste(surveys$Date[missing_weather],collapse=', '),'. Fix the workbook; no zero imputation is used.')
  surveys$temp_scaled <- (surveys$temperature_c-tref)/tscale
  used <- used %>% mutate(survey=match(Date,dates),observer_index=match(observer,observers))
  # Store survey indices, held turtles and weather for the model and its samplers.
  C <- prep$Removal.const
  C$n_visual <- nrow(surveys); C$n_visual_obs <- nrow(used)
  C$n_visual_observer <- length(observers)
  C$visual_day <- as.integer(day); C$visual_held <- as.integer(held)
  C$visual_survey <- as.integer(used$survey)
  C$visual_observer <- as.integer(used$observer_index)
  C$temp.visual <- as.numeric(surveys$temp_scaled)
  C$visual_max <- as.integer(vapply(seq_len(nrow(surveys)),function(v)
    max(used$total[used$survey==v]),numeric(1)))
  if (any(C$visual_max+C$visual_held>C$M))
    stop('Augmentation is below the minimum abundance implied by visual counts.')
  # Save the matched survey table and the reasons for excluded observations.
  prep$Removal.const <- C
  prep$Removal.data$visual_count <- as.integer(used$total)
  prep$visual <- list(surveys=surveys,counts=used,section_records=records,
    weather_records=weather,observers=observers,
    temperature_scaling=list(reference_c=tref,scale_c=tscale,timezone=tz))
  prep$audit$cmr_visual_excluded <- paired %>% filter(!is.na(reason))
  prep$audit$cmr_visual_observers <- paired %>% filter(!is.na(total),
    Date %in% prep$cmr_dates,observer!='Combined observers') %>%
    count(observer,name='complete_surveys') %>% arrange(desc(complete_surveys))
  prep$audit_summary <- tibble(table=names(prep$audit),
    rows=vapply(prep$audit,nrow,integer(1)))
  message('CMR: ',n_obs,' observed + ',n_aug,' augmented = M ',C$M,
    '; visual: ',C$n_visual_obs,' observer counts across ',C$n_visual,' surveys.')
  prep
}


# This function prepares the count-only model without a size grid, with Spain included.
# It preserves every real population year, including years between trapping seasons.
prepare_count_inputs <- function(prep,forecast=FALSE,
    density_capacity=1,abundance_max=NULL,capacity_override=NULL,
    release_mean=4,release_max=100L,
    growth_meanlog=0,growth_sdlog=0.10,
    btr_prior_mean=1,btr_prior_sd=0.5,bA_prior_mean=-1,bA_prior_sd=1) {
  # Preparation issues that affect identity, capture totals or effort must be resolved.
  blocking <- c('cmr_ids','cmr_unknown_methods','original_model_issues',
    'spain_unmatched','spain_lookup_conflicts','spain_model_issues','spain_csv_parse_problems')
  absent_audits <- setdiff(blocking,names(prep$audit))
  if(length(absent_audits)) stop('Missing preparation audits: ',paste(absent_audits,collapse=', '),
    '. Run prepare_turtle_data() from this file first.')
  bad <- blocking[vapply(prep$audit[blocking],nrow,integer(1))>0L]
  if(length(bad)) stop('Resolve these prep$audit tables before fitting: ',paste(bad,collapse=', '))
  oldC <- prep$Removal.const
  oldD <- prep$Removal.data
  stopifnot(is.list(oldC),is.list(oldD),length(forecast)==1L,!is.na(forecast),
    oldC$traptypes==4L,oldC$M>=1L,oldC$n_days_cjs>=2L,
    all(is.finite(c(btr_prior_mean,btr_prior_sd,bA_prior_mean,bA_prior_sd))),
    btr_prior_sd>0,bA_prior_sd>0)

  # Recalculate references from retained data, including when reusing a saved prep.
  # This ensures that excluded areas and deployments cannot affect the new reference.
  passive <- list(
    cjs=list(min=oldD$nr.minnows.cjs,fyke=oldD$nr.fykes.cjs,bask=oldD$nr.bask.cjs),
    rem=list(min=oldD$no_min_rem,fyke=oldD$no_fyke_rem,bask=oldD$no_bask_rem),
    sp=list(min=oldD$no_min.sp,fyke=oldD$no_fyke.sp,bask=oldD$no_bask.sp))
  if(any(vapply(unlist(passive,recursive=FALSE),is.null,logical(1))))
    stop('Prepared trap-number arrays are missing; rerun prepare_turtle_data().')
  all_counts <- unlist(passive,use.names=FALSE)
  stopifnot(all(is.finite(all_counts)),all(all_counts>=0),
    all(all_counts==floor(all_counts)))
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
  if(is.null(reference_mean)) reference_mean <- 'arithmetic'
  stopifnot(reference_mean %in% c('arithmetic','geometric'))
  average <- if(reference_mean=='arithmetic') mean else function(x) exp(mean(log(x)))
  oldC$ref_pond <- average(areas)
  oldC$ref_trap <- average(effort_values[effort_values>0])
  message('Retained-data references (',reference_mean,' mean): waterbody area = ',
    signif(1000*oldC$ref_pond,7),' m2; deployed traps = ',signif(oldC$ref_trap,7),'.')
  for(tag in c('cjs','rem','sp')) {
    oldC[[paste0('log_area_',tag)]] <- log(oldC[[paste0('pond_size.',tag)]]/oldC$ref_pond)
    for(m in names(passive[[tag]])) {
      n <- passive[[tag]][[m]]; on <- n; logs <- n
      on[] <- as.integer(n>0); logs[] <- 0
      logs[n>0] <- log(n[n>0]/oldC$ref_trap)
      oldC[[paste0(m,'_on_',tag)]] <- on
      oldC[[paste0('log_',m,'_',tag)]] <- logs
    }
  }
  oldC$btr_prior_mean <- btr_prior_mean; oldC$btr_prior_sd <- btr_prior_sd
  oldC$bA_prior_mean <- bA_prior_mean; oldC$bA_prior_sd <- bA_prior_sd

  # Check the complete daily CMR history and its known inclusion indicators.
  stopifnot(identical(dim(oldD$y_cat_cjs),as.integer(c(oldC$M,oldC$n_days_cjs))),
    all(oldD$y_cat_cjs %in% 1:5),length(oldC$sampled.cjs)==oldC$n_days_cjs,
    all(oldC$sampled.cjs %in% 0:1))
  if(any(oldD$y_cat_cjs[,oldC$sampled.cjs==0,drop=FALSE]!=1))
    stop('CMR captures occur on an unsampled day.')
  captured <- rowSums(oldD$y_cat_cjs>1)>0
  if(is.null(oldD$w)) oldD$w <- rep(NA_real_,oldC$M)
  stopifnot(length(oldD$w)==oldC$M,all(oldD$w[!is.na(oldD$w)] %in% 0:1))
  if(any(captured & !is.na(oldD$w) & oldD$w==0)) stop('A captured CMR turtle has w=0.')
  oldD$w[captured] <- 1
  for(nm in c('min_on_cjs','fyke_on_cjs','bask_on_cjs'))
    stopifnot(length(oldC[[nm]])==oldC$n_days_cjs,all(oldC[[nm]] %in% 0:1))
  for(nm in c('log_min_cjs','log_fyke_cjs','log_bask_cjs'))
    stopifnot(length(oldC[[nm]])==oldC$n_days_cjs,all(is.finite(oldC[[nm]])))

  # Encode the four observed recapture indicators into 16 possible combinations.
  # Turtles in the same group share capture probabilities exactly in this model.
  group <- matrix(1L,oldC$M,oldC$n_days_cjs)
  for(m in 1:4) {
    nm <- c('recp.m','recp.f','recp.b','recp.h')[m]
    stopifnot(identical(dim(oldC[[nm]]),dim(oldD$y_cat_cjs)),all(oldC[[nm]] %in% 0:1))
    expected <- make_recp(oldD$y_cat_cjs,m+1L)
    if(any(oldC[[nm]]!=expected)) stop('Recapture flags must use only earlier captures: ',nm)
    group <- group + as.integer(2^(m-1L)) * oldC[[nm]]
    oldC[[paste0('group_',nm)]] <- as.integer(((0:15) %/% 2^(m-1L)) %% 2)
  }
  storage.mode(group) <- 'integer'
  oldC$cmr_group <- group
  oldC$n_cmr_groups <- 16L

  # Retain only survey observations with valid indices, weather and held counts.
  visualC <- c('n_visual','n_visual_obs','n_visual_observer','visual_day','visual_held',
    'visual_survey','visual_observer','visual_max','temp.visual')
  if(!all(visualC %in% names(oldC)) || is.null(oldD$visual_count))
    stop('Run add_cmr_visual() before preparing the model inputs.')
  stopifnot(oldC$n_visual>=1L,oldC$n_visual_obs>=1L,oldC$n_visual_observer>=2L,
    length(oldC$visual_day)==oldC$n_visual,length(oldC$visual_held)==oldC$n_visual,
    length(oldC$visual_max)==oldC$n_visual,length(oldC$temp.visual)==oldC$n_visual,
    all(is.finite(oldC$temp.visual)),length(oldD$visual_count)==oldC$n_visual_obs,
    length(oldC$visual_survey)==oldC$n_visual_obs,
    length(oldC$visual_observer)==oldC$n_visual_obs,
    all(oldC$visual_day %in% seq_len(oldC$n_days_cjs)),
    all(oldC$visual_survey %in% seq_len(oldC$n_visual)),
    all(oldC$visual_observer %in% seq_len(oldC$n_visual_observer)),
    all(is.finite(oldD$visual_count)),all(oldD$visual_count>=0),
    all(oldD$visual_count==floor(oldD$visual_count)),
    all(oldC$visual_held>=0),all(oldC$visual_held==floor(oldC$visual_held)))
  held <- colSums(oldD$y_cat_cjs>=2 & oldD$y_cat_cjs<=4)[oldC$visual_day]
  if(!identical(as.integer(held),as.integer(oldC$visual_held)))
    stop('Visual held counts no longer match CMR captures: rerun add_cmr_visual().')
  vmax <- vapply(seq_len(oldC$n_visual),function(v)
    max(oldD$visual_count[oldC$visual_survey==v]),numeric(1))
  if(!identical(as.integer(vmax),as.integer(oldC$visual_max)))
    stop('Visual count maxima no longer match the observations.')
  if(any(vmax+held>oldC$M)) stop('Augmentation is below a visual-count lower bound.')
  scaling <- prep$visual$temperature_scaling
  surveys <- prep$visual$surveys
  if(is.null(scaling) || is.null(surveys$temperature_c))
    stop('Survey weather metadata are missing; rebuild visual preparation.')
  expected_temp <- (surveys$temperature_c-scaling$reference_c)/scaling$scale_c
  if(!isTRUE(all.equal(as.numeric(expected_temp),as.numeric(oldC$temp.visual))))
    stop('Survey temperatures and model constants are misaligned.')

  # Check removal counts against methods, checks, annual totals and recorded effort.
  for(tag in c('rem','sp')) {
  D <- oldC[[paste0('ndays.',tag)]]; I <- oldC[[paste0('nsite.',tag)]]; J <- oldC[[paste0('nyears.',tag)]]
  suf <- if(tag=='rem') '' else '.sp'
  dims <- as.integer(c(D,I,J))
  yy <- oldD[[paste0('y.',tag)]]; nt <- oldD[[paste0('n_tot',suf)]]; nc <- oldD[[paste0('n_cap',suf)]]
  checks <- oldD[[paste0('checked.',tag)]]
  hand <- oldD[[if(tag=='rem') 'hand_trap_rem' else 'hand_trap.sp']]
  stopifnot(D>=1L,I>=1L,J>=1L,
    identical(dim(yy),as.integer(c(D,4,I,J))),
    identical(dim(nt),as.integer(c(I,J))),identical(dim(nc),dims),
    identical(dim(checks),dims),identical(dim(hand),dims),
    all(is.finite(yy)),all(yy>=0),all(yy==floor(yy)),
    all(is.finite(nt)),all(is.finite(nc)),all(checks %in% 0:1),all(hand %in% 0:1),
    all(apply(yy,c(1,3,4),sum)==nc),all(apply(nc,c(2,3),sum)==nt),
    identical(dim(oldC[[paste0('sampled.',tag)]]),as.integer(c(I,J))),all(oldC[[paste0('sampled.',tag)]] %in% 0:1))
  on <- list()
  for(m in c('min','fyke','bask')) {
    on[[m]] <- oldC[[paste0(m,'_on_',tag)]]
    logs <- oldC[[paste0('log_',m,'_',tag)]]
    stopifnot(identical(dim(on[[m]]),dims),all(on[[m]] %in% 0:1),
      identical(dim(logs),dims),all(is.finite(logs)))
  }
  if(any(nc[checks==0]>0)) stop('Removal captures occur on a noncheck day.')
  for(i in seq_len(I)) for(j in seq_len(J)) {
    effort <- cbind(on$min[,i,j],on$fyke[,i,j],on$bask[,i,j],hand[,i,j])
    active <- rowSums(effort)>0
    if(oldC[[paste0('sampled.',tag)]][i,j]==0 && (any(active) || nt[i,j]>0))
      stop('An unsampled removal year contains effort or removals.')
    if(any(active) && !any(which(checks[,i,j]==1)>=max(which(active))))
      stop('Final removal effort is not followed by a check.')
    last <- 0L
    for(d in which(checks[,i,j]==1)) {
      for(m in 1:4) if(yy[d,m,i,j]>0 && !any(effort[(last+1L):d,m]>0))
        stop('A removal capture has no matching effort in its check interval.')
      last <- d
    }
  }

  }

  # Pass only the common quantities used by the count model to the sparse layout.
  shared <- c('M','n_days_cjs','sampled.cjs','cmr_group','n_cmr_groups',
    'group_recp.m','group_recp.f','group_recp.b','group_recp.h',
    'min_on_cjs','fyke_on_cjs','bask_on_cjs','log_min_cjs','log_fyke_cjs',
    'log_bask_cjs','log_area_cjs','btr_prior_mean','btr_prior_sd','bA_prior_mean','bA_prior_sd',
    'n_visual','n_visual_obs','n_visual_observer','visual_day','visual_held',
    'visual_survey','visual_observer','temp.visual')
  stopifnot(all(shared %in% names(oldC)))
  # The density sets each site's upper limit; there is no common count ceiling.
  # Initial counts are equally likely from zero to that limit. Their prior mean
  # is half the limit, so this choice is still affected by waterbody area.
  if(!is.null(abundance_max))
    stop('This version has no shared abundance_max. Use abundance_max=NULL; ',
      'density_capacity and reviewed site overrides set the limits.')
  stopifnot(length(density_capacity)==1L,is.finite(density_capacity),density_capacity>0,
    length(release_mean)==1L,is.finite(release_mean),release_mean>0,
    length(release_max)==1L,is.finite(release_max),release_max>=0,
    release_max==floor(release_max),length(growth_meanlog)==1L,
    is.finite(growth_meanlog),length(growth_sdlog)==1L,
    is.finite(growth_sdlog),growth_sdlog>0)
  habitat <- lapply(c('cjs','rem','sp'),function(tag)
    1000*as.numeric(prep$Removal.const[[paste0('pond_size.',tag)]]))
  names(habitat) <- c('cjs','rem','sp')
  stopifnot(length(habitat$cjs)==1L,length(habitat$rem)==oldC$nsite.rem,
    length(habitat$sp)==oldC$nsite.sp,all(is.finite(unlist(habitat))),
    all(unlist(habitat)>0))
  site_names <- list(cjs='Sintra',rem=prep$sites,sp=prep$spain_sites)
  capacity_numeric <- lapply(habitat,function(a) floor(a*density_capacity))
  # This is a storage validation, not a second biological upper bound.
  if(any(!is.finite(unlist(capacity_numeric))) ||
     any(unlist(capacity_numeric)>.Machine$integer.max))
    stop('A density limit exceeds integer storage. Review the area units and density.')
  capacity <- lapply(capacity_numeric,as.integer)
  base_capacity <- capacity
  # Explicit reviewed overrides can replace a site's capacity. Nothing is raised
  # automatically merely because observed removals conflict with a proposed cap.
  if(!is.null(capacity_override)) {
    stopifnot(is.data.frame(capacity_override),
      all(c('dataset','site','capacity') %in% names(capacity_override)),
      !anyNA(capacity_override[,c('dataset','site','capacity')]),
      all(is.finite(capacity_override$capacity)),all(capacity_override$capacity>=0),
      all(capacity_override$capacity==floor(capacity_override$capacity)),
      all(capacity_override$capacity<=.Machine$integer.max),
      !anyDuplicated(paste(capacity_override$dataset,capacity_override$site,sep=':')))
    for(r in seq_len(nrow(capacity_override))) {
      tag <- as.character(capacity_override$dataset[r])
      if(!tag %in% names(site_names)) stop('Unknown capacity-override dataset: ',tag)
      i <- match(capacity_override$site[r],site_names[[tag]])
      if(is.na(i)) stop('Unknown capacity-override site: ',capacity_override$site[r])
      capacity[[tag]][i] <- as.integer(capacity_override$capacity[r])
    }
  }
  # The uniform normalizer and quantiles are calculated directly. No array
  # with one entry per possible population count is needed for large sites.
  C <- oldC[shared]
  C$release_max <- as.integer(release_max)
  C$release_mean <- release_mean
  C$release_prob <- 1/(1+release_mean)
  C$growth_meanlog <- growth_meanlog
  C$growth_sdlog <- growth_sdlog
  prior_audit <- list()
  for(tag in c('cjs','rem','sp')) {
    K <- capacity[[tag]]
    C[[paste0('capacity.',tag)]] <- K
    prior_quantile <- function(k,p) pmin(k,pmax(0,ceiling(p*(as.numeric(k)+1))-1))
    prior_audit[[tag]] <- data.frame(dataset=tag,site=site_names[[tag]],
      waterbody_area_m2=habitat[[tag]],capacity_from_area=base_capacity[[tag]],
      capacity=K,overridden=K!=base_capacity[[tag]],
      prior_mean=as.numeric(K)/2,
      prior_median=vapply(K,prior_quantile,numeric(1),p=.5),
      prior_q95=vapply(K,prior_quantile,numeric(1),p=.95))
  }
  # Add only all-noncapture, unknown-membership histories when the requested
  # limit exceeds existing augmentation. Observed turtles and survey records
  # do not change, and the added histories have no previous capture experience.
  original_M <- C$M
  added_M <- max(0L,C$capacity.cjs-C$M)
  if(added_M>0L) {
    history_names <- rownames(oldD$y_cat_cjs)
    oldD$y_cat_cjs <- rbind(oldD$y_cat_cjs,matrix(1L,added_M,C$n_days_cjs))
    if(!is.null(history_names)) rownames(oldD$y_cat_cjs) <-
      make.unique(c(history_names,paste0('density_aug_',seq_len(added_M))))
    oldD$w <- c(oldD$w,rep(NA_integer_,added_M))
    C$cmr_group <- rbind(C$cmr_group,matrix(1L,added_M,C$n_days_cjs))
    C$M <- C$M+added_M
    message('CMR augmentation expanded from M=',original_M,' to M=',C$M,
      ' to cover the density limit; added ',added_M,' all-noncapture histories.')
  }
  # Keep this explicit guard so later edits cannot silently use M as the cap.
  if(C$M<C$capacity.cjs) stop('CMR augmentation does not cover the density limit.')
  stopifnot(nrow(oldD$y_cat_cjs)==C$M,length(oldD$w)==C$M,
    nrow(C$cmr_group)==C$M)
  cmr_required <- max(sum(captured),oldC$visual_held+oldC$visual_max)
  if(cmr_required>C$capacity.cjs)
    stop('CMR observations require at least ',cmr_required,' turtles, above capacity ',
      C$capacity.cjs,'. Review the area/capacity assumption or supply an explicit override.')

  dat <- oldD[c('y_cat_cjs','w','visual_count')]
  dat$cmr_prior_ok <- 1L
  maps <- list(); overview <- list()
  omitted_checks <- list()
  # Build the annual calendar and capture indices for the retained removal data.
  for (tag in c('rem','sp')) {
    suf <- if(tag=='rem') '' else '.sp'
    I <- oldC[[paste0('nsite.',tag)]]
    J <- oldC[[paste0('nyears.',tag)]]
    D <- oldC[[paste0('ndays.',tag)]]
    yrs <- if(tag=='rem') prep$year_slots else prep$years_sp
    stopifnot(is.matrix(yrs),identical(dim(yrs),as.integer(c(I,J))))
    sites <- if(tag=='rem') prep$sites else prep$spain_sites
    stopifnot(length(sites)==I)
    # Read the prepared sampling, capture and effort arrays without changing their values.
    sampled <- oldC[[paste0('sampled.',tag)]]
    nt <- oldD[[paste0('n_tot',suf)]]
    nc <- oldD[[paste0('n_cap',suf)]]
    y <- oldD[[paste0('y.',tag)]]
    checks <- oldD[[paste0('checked.',tag)]]
    hand <- oldD[[if(tag=='rem') 'hand_trap_rem' else 'hand_trap.sp']]
    # Every annual count must fit within the stated site capacity.
    invalid <- which(nt>matrix(capacity[[tag]],I,J),arr.ind=TRUE)
    if(nrow(invalid)) {
      problems <- data.frame(dataset=tag,site=sites[invalid[,1]],
        year=yrs[invalid],removed=nt[invalid],capacity=capacity[[tag]][invalid[,1]])
      print(problems,row.names=FALSE)
      stop('Observed removals exceed a capacity. Review units and the capacity assumption; ',
        'use capacity_override only when a different limit is justified.')
    }
    if (any(sampled[is.na(yrs)]!=0) || any(nt[is.na(yrs)]!=0))
      stop(tag,': nonempty data in padded year slots.')
    effort_present <- apply(oldC[[paste0('min_on_',tag)]] +
      oldC[[paste0('fyke_on_',tag)]] + oldC[[paste0('bask_on_',tag)]] + hand,
      c(2,3),sum)>0
    if(any(sampled==0 & (effort_present | nt>0)))
      stop(tag,': an unsampled year contains effort/removals; reconcile the inputs.')
    # Allocate lists and offsets for population years, sampled seasons and checks.
    population <- list(); seasons <- list(); checkpoints <- list()
    annual_removed <- numeric(); first_pop <- integer(I)
    trans_prev <- trans_next <- trans_site <- integer()
    effort <- setNames(rep(list(numeric()),8),
      c('min_on','fyke_on','bask_on','log_min','log_fyke','log_bask','hand','checked'))
    flat_y <- integer(); flat_nc <- integer(); flat_alloc <- integer(); totals <- integer()
    allocation_offset <- 0L
    pop_index <- matrix(NA_integer_,I,J)
    nYears <- nSample <- integer(I)
    season_first_site <- season_last_site <- integer(I)
    day_offset <- check_offset <- cell_offset <- prob_offset <- 0L
    p <- s <- 0L
    for (i in seq_len(I)) {
      # Real preparation labels year columns yr1, yr2, ... . which() retains
      # those names; positional validation must compare only integer indices.
      slots <- unname(which(!is.na(yrs[i,])))
      if (!length(slots) || !identical(slots,seq_len(length(slots))) ||
          any(diff(yrs[i,slots])!=1))
        stop(tag,': calendar years must be consecutive, with padding only at the end.')
      nYears[i] <- length(slots)
      first_pop[i] <- p+1L
      calendar <- as.integer(yrs[i,slots])
      if (forecast) calendar <- c(calendar,tail(calendar,1)+1L)
      for (a in seq_along(calendar)) {
        p <- p+1L
        is_forecast <- a>length(slots)
        removed <- if(is_forecast) 0 else nt[i,slots[a]]
        annual_removed[p] <- removed
        if (!is_forecast) pop_index[i,slots[a]] <- p
        population[[p]] <- data.frame(pop=p,site=i,site_name=sites[i],
          year=calendar[a],old_year_slot=if(is_forecast) NA_integer_ else slots[a],
          sampled=if(is_forecast) FALSE else sampled[i,slots[a]]==1,
          forecast=is_forecast,removed=removed)
        if (a>1L) {
          trans_prev <- c(trans_prev,p-1L); trans_next <- c(trans_next,p)
          trans_site <- c(trans_site,i)
        }
      }
      # Only sampled seasons need daily capture calculations; unsampled years still retain abundance states.
      used <- slots[sampled[i,slots]==1]
      if (!length(used)) stop(tag,': site has no sampled seasons; review site inclusion.')
      nSample[i] <- length(used)
      season_first_site[i] <- s+1L
      for (j in used) {
        # Keep trapping days through the last relevant check and verify that effort is covered.
        active <- oldC[[paste0('min_on_',tag)]][,i,j] +
          oldC[[paste0('fyke_on_',tag)]][,i,j] +
          oldC[[paste0('bask_on_',tag)]][,i,j] + hand[,i,j] > 0
        relevant <- which(active | checks[,i,j]==1 | nc[,i,j]>0)
        if (!length(relevant)) stop(tag,': sampled season has no defined days.')
        ds <- max(relevant)
        # Omit only checks with zero effort throughout their entire interval and
        # zero catches. Positive-effort zero-catch checks remain informative.
        original_cd <- which(checks[seq_len(ds),i,j]==1)
        keep <- logical(length(original_cd)); previous <- 0L
        for(q in seq_along(original_cd)) {
          day <- original_cd[q]
          keep[q] <- any(active[seq.int(previous+1L,day)]) || nc[day,i,j]>0
          previous <- day
        }
        dropped <- original_cd[!keep]
        if(length(dropped)) {
          omitted_checks[[length(omitted_checks)+1L]] <- data.frame(dataset=tag,
            site=sites[i],year=as.integer(yrs[i,j]),old_day=dropped,
            reason='No effort in check interval and zero captures')
          checks[dropped,i,j] <- 0L
        }
        cd <- original_cd[keep]
        if (!length(cd) || (any(active) && max(cd)<max(which(active))))
          stop(tag,': final trapping effort lacks a check.')
        if (any(nc[checks[,i,j]==0,i,j]>0)) stop('Positive count on a noncheck day.')
        s <- s+1L; Q <- length(cd)
        # Only multiple-check seasons need a count-allocation vector.
        allocation_first <- if(Q>1L) allocation_offset+1L else NA_integer_
        allocation_last <- if(Q>1L) allocation_offset+Q else NA_integer_
        seasons[[s]] <- data.frame(season=s,site=i,site_name=sites[i],
          year=as.integer(yrs[i,j]),old_year_slot=j,pop=pop_index[i,j],
          D=ds,Q=Q,allocation_first=allocation_first,allocation_last=allocation_last,
          day_first=day_offset+1L,day_last=day_offset+ds,
          check_first=check_offset+1L,check_last=check_offset+Q,
          cell_first=cell_offset+1L,cell_last=cell_offset+4L*Q,
          prob_first=prob_offset+1L,prob_last=prob_offset+5L*Q+1L,
          dayprob_first=prob_offset+4L*Q+1L,dayprob_last=prob_offset+5L*Q)
        for (nm in names(effort)) {
          vec <- if(nm=='hand') hand[,i,j] else if(nm=='checked') checks[,i,j] else
            oldC[[paste0(nm,'_',tag)]][,i,j]
          effort[[nm]] <- c(effort[[nm]],as.numeric(vec[seq_len(ds)]))
        }
        yy <- matrix(y[cd,1:4,i,j,drop=FALSE],nrow=Q,ncol=4)
        flat_y <- c(flat_y,as.integer(t(yy)))
        flat_nc <- c(flat_nc,as.integer(nc[cd,i,j]))
        if(Q>1L) flat_alloc <- c(flat_alloc,as.integer(nc[cd,i,j]))
        totals[s] <- nt[i,j]
        stopifnot(sum(yy)==totals[s],all(rowSums(yy)==nc[cd,i,j]))
        for (q in seq_len(Q)) {
          cc <- cell_offset+(q-1L)*4L+seq_len(4)
          checkpoints[[check_offset+q]] <- data.frame(
            check=check_offset+q,season=s,site=i,year=as.integer(yrs[i,j]),
            old_day=cd[q],observed_count=as.integer(nc[cd[q],i,j]),
            allocation_index=if(Q>1L) allocation_offset+q else NA_integer_,
            cell_first=cc[1],cell_last=cc[4],
            prob_first=prob_offset+(q-1L)*4L+1L,
            prob_last=prob_offset+q*4L)
        }
        if(Q>1L) allocation_offset <- allocation_offset+Q
        day_offset <- day_offset+ds; check_offset <- check_offset+Q
        cell_offset <- cell_offset+4L*Q; prob_offset <- prob_offset+5L*Q+1L
      }
      season_last_site[i] <- s
    }
    # Combine the per-site pieces and create the fixed index vectors used by NIMBLE.
    pop <- do.call(rbind,population); sea <- do.call(rbind,seasons)
    chk <- do.call(rbind,checkpoints)
    # NIMBLE evaluates model if statements before expanding loop indices.
    # Partition observation and diagnostic groups using scalar model guards.
    single_check_season <- which(sea$Q==1L)
    multi_check_season <- which(sea$Q>1L)
    single_season_site <- which(nSample==1L)
    multi_season_site <- which(nSample>1L)
    stopifnot(setequal(c(single_check_season,multi_check_season),seq_len(s)),
      setequal(c(single_season_site,multi_season_site),seq_len(I)))
    cc <- list(nsite=I,nseason=s,npop=p,ntrans=length(trans_prev),
      ncheck=check_offset,n_alloc=allocation_offset,
      ncell=cell_offset,nprob=prob_offset,nday=day_offset,
      first_pop=first_pop,trans_prev=trans_prev,
      trans_next=trans_next,trans_site=trans_site,removed=annual_removed,
      season_first_site=season_first_site,season_last_site=season_last_site,
      n_single_check=length(single_check_season),n_multi_check=length(multi_check_season),
      single_check_season=single_check_season,multi_check_season=multi_check_season,
      n_single_season_site=length(single_season_site),
      n_multi_season_site=length(multi_season_site),
      single_season_site=single_season_site,multi_season_site=multi_season_site,
      area=oldC[[paste0('log_area_',tag)]])
    for(nm in c('site','pop','D','Q','day_first','day_last','check_first',
                'check_last','cell_first','cell_last','prob_first','prob_last')) cc[[paste0('s_',nm)]] <- as.integer(sea[[nm]])
    for(nm in c('cell_first','cell_last','prob_first','prob_last'))
      cc[[paste0('q_',nm)]] <- as.integer(chk[[nm]])
    # Short, directly indexed group constants keep the model code readable.
    if(length(single_check_season)) {
      one <- sea[single_check_season,,drop=FALSE]
      cc$one_check <- as.integer(one$check_first)
      cc$one_cell_first <- as.integer(one$cell_first)
      cc$one_cell_last <- as.integer(one$cell_last)
      cc$one_prob_first <- as.integer(one$prob_first)
      cc$one_prob_last <- as.integer(one$prob_first+3L)
    }
    if(length(multi_check_season)) {
      multi <- sea[multi_check_season,,drop=FALSE]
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
    if(length(trans_site)) cc$release_upper <- as.integer(pmin(release_max,capacity[[tag]][trans_site]))
    cc <- c(cc,effort)
    # Avoid zero-length constants that aren't referenced by a compiled branch.
    cc <- cc[lengths(cc)>0]
    names(cc) <- paste0(names(cc),'.',tag)
    C <- c(C,cc)
    dd <- list(n_tot=totals,y=flat_y)
    if(allocation_offset>0L) dd$n_cap <- flat_alloc
    names(dd) <- paste0(names(dd),'.',tag)
    dat <- c(dat,dd)
    no_capture_data <- pop[!pop$sampled & !pop$forecast,
      c('pop','site','site_name','year','old_year_slot','removed'),drop=FALSE]
    if (nrow(no_capture_data)>0L) {
      message(tag,': retaining annual states without a capture likelihood for: ',
        paste(paste0(no_capture_data$site_name,' (',no_capture_data$year,')'),collapse='; '),
        '. Prepared removal counts are zero; this does not prove actual removals were zero.')
    }
    # Label each release by both ends of its annual interval, including gaps.
    transitions <- data.frame(transition=seq_along(trans_next), site=trans_site,
      site_name=sites[trans_site], year_from=pop$year[trans_prev],
      year_to=pop$year[trans_next], pop_from=trans_prev, pop_to=trans_next)
    maps[[tag]] <- list(population=pop,transitions=transitions,seasons=sea,checks=chk,
      no_capture_data=no_capture_data,
      site_summary=data.frame(site=sites,n_population_years=nYears,
        n_sampling_years=nSample,n_gap_years=nYears-nSample))
    overview[[tag]] <- data.frame(dataset=tag,
      old_site_years=I*J,new_seasons=s,population_states=p,
      old_day_slots=D*I*J,new_day_slots=day_offset,
      old_capture_cells=4*D*I*J,
      retained_capture_cells=cell_offset,
      single_check_seasons=length(single_check_season),
      multi_check_seasons=length(multi_check_season),
      allocation_count_entries=allocation_offset)
    stopifnot(sum(totals)==sum(nt),sum(flat_y)==sum(y),
      sum(annual_removed)==sum(nt),sum(flat_nc)==sum(nt),
      length(flat_alloc)==allocation_offset,
      identical(as.integer(chk$observed_count[!is.na(chk$allocation_index)]),flat_alloc))
  }
  list(constants=C,data=dat,maps=maps,overview=do.call(rbind,overview),
    metadata=list(visual_surveys=prep$visual$surveys,
      visual_temperature_scaling=prep$visual$temperature_scaling,
      ref_pond=oldC$ref_pond,ref_trap=oldC$ref_trap,
      reference_scaling=list(method=reference_mean,area_to_m2=1000,
        ref_pond=oldC$ref_pond,ref_pond_m2=1000*oldC$ref_pond,ref_trap=oldC$ref_trap,
        area_values = "One area per original removal site, Spanish site and CMR pond",
        trap_values = "Positive passive-trap counts from original removal, Spain and CMR"),
      forecast=forecast,
      input_format="count_spain_density_uniform_v2",
      cmr_augmentation=list(original_M=original_M,M=C$M,added=added_M,
        observed=sum(captured),reason='Cover the density limit without changing observed histories'),
      capture_prior=list(intercept_mean=-10,intercept_sd=1,
        note='Unchanged from the supplied model; these are informative priors on reference logits'),
      omitted_zero_information_checks=if(length(omitted_checks)) do.call(rbind,omitted_checks) else data.frame(),
      population_prior=list(density_capacity=density_capacity,abundance_max=Inf,
        capacity_override=capacity_override,waterbody_area_m2=habitat,capacity=capacity,
        initial_prior='Discrete uniform integer count on 0:site_capacity',
        annual_prior='Poisson growth plus bounded releases, normalized below capacity',
        cmr_prior='Beta(1,1) inclusion gives uniform N on 0:M, conditioned on N <= site_capacity',
        habitat_definition='Original ponds: within-water band <=50 m from edge; supplied CMR/Spain footprints',
        release_max=release_max,release_mean=release_mean,release_prob=C$release_prob,
        release_prior='Geometric count conditioned on 0:min(release_max,site_capacity)',
        growth_meanlog=growth_meanlog,growth_sdlog=growth_sdlog,
        abundance_audit=do.call(rbind,prior_audit))),
    initial_support=list(visual_max=oldC$visual_max))
}

# This function creates different valid starting states for each chain. It keeps
# every abundance within its capacity and includes all observed CMR turtles.
count_model_inits <- function(inputs) {
  C <- inputs$constants
  observed <- rowSums(inputs$data$y_cat_cjs > 1) > 0
  lower <- max(sum(observed), C$visual_held + inputs$initial_support$visual_max)
  upper <- min(C$M, C$capacity.cjs)
  if (lower > upper) stop('The CMR observations exceed capacity or augmentation.')
  initialN <- min(upper, lower + sample.int(max(1L, upper-lower+1L), 1L)-1L)
  last <- numeric(C$M)
  last[observed] <- C$n_days_cjs
  extra <- initialN-sum(observed)
  if (extra > 0L) {
    candidates <- which(!observed)
    last[candidates[sample.int(length(candidates),extra)]] <- C$n_days_cjs
  }
  free <- initialN-C$visual_held
  visible <- pmin(free, pmax(inputs$initial_support$visual_max, round(free*.5)))
  out <- list(a.pm=-10,a.pf=-10,a.pb=-10,a.ph=-10,a.ph.sp=-10,
    beta.m=0,beta.f=0,beta.b=0,beta.h=0,btr=1,bAbait=-1,bAbask=-1,
    psi=min(.99,max(.01,(initialN+.5)/(C$M+1))),last_day=last,
    alpha.visual=0,beta.temp.visual=0,sigma.visual=.3,
    u.raw.visual=rep(0,C$n_visual),p.visual=rep(.5,C$n_visual_observer),
    V.visual=visible)
  # Initial paths are dispersed starting values, not an extra population prior.
  for (tag in c('rem','sp')) {
    pop <- inputs$maps[[tag]]$population
    N <- numeric(nrow(pop))
    R <- pmin(round(C$release_mean),C[[paste0('release_upper.',tag)]])
    for (site in seq_len(C[[paste0('nsite.',tag)]])) {
      rows <- which(pop$site==site)
      cap <- C[[paste0('capacity.',tag)]][site]
      observedN <- pop$removed[rows]
      first_min <- min(cap, max(observedN[1L]+1L, sum(observedN)))
      N[rows[1L]] <- min(cap, first_min + floor(runif(1,0,max(1,cap-first_min+1))))
      if (length(rows)>1L) for (j in 2:length(rows)) {
        t <- match(rows[j],C[[paste0('trans_next.',tag)]])
        remaining <- N[rows[j-1L]]-observedN[j-1L]
        if (remaining == 0) {
          # With no survivors, only releases can supply the next population.
          R[t] <- max(R[t],observedN[j])
          if (R[t]>C[[paste0('release_upper.',tag)]][t])
            stop('No valid starting path after complete removal at ',pop$site_name[rows[j]],
                 '; check capacity and annual removals.')
          N[rows[j]] <- R[t]
        } else {
          N[rows[j]] <- min(cap,max(observedN[j]+1,remaining+R[t]))
        }
      }
    }
    out[[paste0('N.',tag)]] <- N
    out[[paste0('lambda.',tag)]] <- exp(rnorm(C[[paste0('nsite.',tag)]],0,.03))
    if(length(R)) out[[paste0('releases.',tag)]] <- R
  }
  out
}

# Save the parameters used for predictions and diagnostics, not every individual
# latent history or daily probability. PPCs are computed later from these draws.
Count.parameters <- c('a.pm','a.pf','a.pb','a.ph','a.ph.sp','pm','pf','pb','ph','ph.sp',
  'beta.m','beta.f','beta.b','beta.h','pm.recp','pf.recp','pb.recp','ph.recp',
  'btr','bAbait','bAbask','trapday_hazard_ratio','area_double_hazard_bait',
  'area_double_hazard_bask','psi','N.cjs','alpha.visual','beta.temp.visual',
  'sigma.visual','u.visual','a.visual.ref','odds_ratio.temp.visual','a.visual',
  'p.visual','V.visual','N.visual','N.free.visual','N.rem','N.sp',
  'lambda.rem','lambda.sp','releases.rem','releases.sp','pcap_days.rem','pcap_days.sp')

# This function supplies only constants used by the compact graph. Singleton
# indexed constants receive unused padding for compatibility with NIMBLE 1.1.0.
count_build_constants <- function(inputs) {
  if(!identical(inputs$metadata$input_format,'count_spain_density_uniform_v2'))
    stop('Prepare new inputs with this workflow; old model inputs are not interchangeable.')
  captured <- rowSums(inputs$data$y_cat_cjs>1)>0
  if(!is.null(inputs$data$w) && any(!captured & !is.na(inputs$data$w)))
    stop('The compact history model expects unobserved augmented membership to be unknown; ',
         'resolve fixed membership on an all-noncapture row before fitting.')
  scalar <- c('M','n_days_cjs','n_cmr_groups','log_area_cjs','n_visual',
    'n_visual_obs','n_visual_observer','capacity.cjs','growth_meanlog','growth_sdlog',
    'release_prob','btr_prior_mean','btr_prior_sd','bA_prior_mean','bA_prior_sd')
  vectors <- c('sampled.cjs','min_on_cjs','fyke_on_cjs','bask_on_cjs',
    'log_min_cjs','log_fyke_cjs','log_bask_cjs','group_recp.m','group_recp.f',
    'group_recp.b','group_recp.h','visual_day','visual_held','visual_survey',
    'visual_observer','temp.visual')
  local_scalar <- c('nsite','nseason','ntrans')
  local_vector <- c('first_pop','capacity','trans_site',
    'trans_prev','trans_next','removed','release_upper','s_D','s_Q','s_site','s_pop',
    's_day_first','s_day_last','s_cell_first','s_cell_last','s_prob_first','s_prob_last',
    'min_on','fyke_on','bask_on','log_min','log_fyke','log_bask','area','hand','checked')
  for(tag in c('rem','sp')) {
    scalar <- c(scalar,paste0(local_scalar,'.',tag))
    vectors <- c(vectors,paste0(local_vector,'.',tag))
  }
  needed <- c(scalar,vectors)
  for(tag in c('rem','sp')) if(inputs$constants[[paste0('ntrans.',tag)]]==0L)
    needed <- setdiff(needed,paste0(c('trans_site','trans_prev','trans_next','release_upper'),'.',tag))
  missing <- setdiff(needed,names(inputs$constants))
  if(length(missing)) stop('Missing constants: ',paste(missing,collapse=', '))
  C <- inputs$constants[needed]
  # Only distinct observed recapture trajectories need probability matrices.
  groups <- inputs$constants$cmr_group
  keys <- apply(groups,1L,paste,collapse=',')
  unique_keys <- unique(keys)
  profile_groups <- groups[match(unique_keys,keys),,drop=FALSE]
  C$cmr_profile <- as.integer(match(keys,unique_keys))
  if(nrow(profile_groups)==1L) profile_groups <- profile_groups[c(1L,1L),,drop=FALSE]
  C$n_cmr_profiles <- nrow(profile_groups)
  C$cmr_profile_groups <- profile_groups
  C$n_visual_storage <- max(2L,C$n_visual)
  dimensions <- list(cmr_profile_groups=as.integer(dim(profile_groups)),
    cmr_profile=as.integer(length(C$cmr_profile)))
  # A constant slice of length one can become a scalar in NIMBLE 1.1.0. Give
  # one-day helper inputs a second unused storage slot; D stays one, so neither
  # fitting nor the saved calendar acquires a fictitious trapping day.
  for(tag in c('rem','sp')) {
    day_names <- paste0(c('min_on','fyke_on','bask_on','log_min','log_fyke','log_bask',
                         'hand','checked'),'.',tag)
    first <- C[[paste0('s_day_first.',tag)]]
    last <- C[[paste0('s_day_last.',tag)]]
    pieces <- setNames(lapply(day_names,function(x) numeric()),day_names)
    next_position <- 1L
    for(s in seq_along(first)) {
      idx <- seq.int(first[s],last[s])
      for(nm in day_names) {
        value <- C[[nm]][idx]
        if(length(value)==1L) value <- c(value,0)
        pieces[[nm]] <- c(pieces[[nm]],value)
      }
      C[[paste0('s_day_first.',tag)]][s] <- next_position
      next_position <- next_position+max(2L,length(idx))
      C[[paste0('s_day_last.',tag)]][s] <- next_position-1L
    }
    C[day_names] <- pieces
  }
  for(nm in intersect(vectors,names(C))) {
    x <- as.vector(C[[nm]])
    if(length(x)<2L) x <- if(length(x)) rep(x,2L) else c(0,0)
    C[[nm]] <- x
    dimensions[[nm]] <- as.integer(length(x))
  }
  # Arrays whose bounds can collapse to one still have their declared dimensions.
  dimensions$last_day <- C$M
  dimensions$y_cat_cjs <- c(C$M,C$n_days_cjs)
  dimensions$pcapcat <- c(C$n_cmr_groups,C$n_days_cjs*5L)
  dimensions$cmr_prob <- c(C$n_cmr_profiles,C$n_days_cjs,5L)
  data <- inputs$data[c('y_cat_cjs','visual_count','y.rem','y.sp')]
  data$cmr_prior_ok <- 1L
  list(constants=C,dimensions=dimensions,data=data)
}

# This function compiles one model with exact CMR history updates and joint annual
# population updates. The fitting graph contains no replicated observations.
build_count_fit <- function(inputs,seed=20261102,block_capture=TRUE,
    block_population=TRUE,path_scale=50,path_adapt_until=10000L,growth_scale=.01) {
  set.seed(seed)
  spec <- count_build_constants(inputs)
  model <- nimbleModel(Count_model,constants=spec$constants,
    dimensions=spec$dimensions,data=spec$data,inits=count_model_inits(inputs),check=TRUE)
  lp <- model$calculate()
  if(!is.finite(lp)) {
    nodes <- model$getNodeNames(stochOnly=TRUE,includeData=TRUE)
    logs <- vapply(nodes,function(n) model$getLogProb(n),numeric(1))
    print(data.frame(node=nodes[!is.finite(logs)],log_probability=logs[!is.finite(logs)]))
    stop('Initial model density is not finite; do not sample.')
  }
  monitors <- Count.parameters
  for(tag in c('rem','sp')) if(inputs$constants[[paste0('ntrans.',tag)]]==0L)
    monitors <- setdiff(monitors,paste0('releases.',tag))
  conf <- configureMCMC(model,monitors=monitors,enableWAIC=FALSE,useConjugacy=FALSE,print=FALSE)
  sampler_constants <- inputs$constants
  sampler_constants$cmr_profile <- spec$constants$cmr_profile
  install_cmr_visual_samplers(conf,model,sampler_constants)
  if(block_capture) {
    target <- c('a.pm','a.pf','a.pb','a.ph','a.ph.sp','btr','bAbait','bAbask')
    conf$removeSamplers(target)
    conf$addSampler(target=target,type='RW_block',control=list(adaptive=TRUE,scale=.02))
  }
  if(block_population) install_population_samplers(conf,model,inputs,
    path_scale=path_scale,path_adapt_until=path_adapt_until,growth_scale=growth_scale)
  message('Compact graph: ',length(model$getNodeNames()),' nodes; ',
    length(conf$getSamplers()),' samplers after custom updates are installed.')
  rmcmc <- buildMCMC(conf)
  cm <- compileNimble(model)
  mc <- compileNimble(rmcmc,project=model)
  list(model=model,conf=conf,mcmc=rmcmc,Cmodel=cm,Cmcmc=mc,
    path_adapt_until=if(block_population) path_adapt_until else 0L)
}


# This function checks the probability helpers against direct daily calculations.
# The reference uses first-capture probabilities, so checks never restart a turtle.
check_count_helpers <- function(compile=TRUE) {
  set.seed(1947)
  removal_fun <- capture_checks
  cmr_fun <- cmr_capture_probabilities
  if (compile) {
    removal_fun <- compileNimble(capture_checks)
    cmr_fun <- compileNimble(cmr_capture_probabilities)
  }

  # Calculate daily competing hazards and then aggregate first captures by check.
  reference <- function(a) {
    h0 <- -log(pmax(1e-12,1-c(a$pm,a$pf,a$pb,a$ph)))
    h <- cbind(
      a$min_on*h0[1]*exp(a$bAbait*a$log_area+a$btr*a$log_min),
      a$fyke_on*h0[2]*exp(a$bAbait*a$log_area+a$btr*a$log_fyke),
      a$bask_on*h0[3]*exp(a$bAbask*a$log_area+a$btr*a$log_bask),
      a$hand*h0[4])
    H <- rowSums(h)
    survived <- exp(-c(0,head(cumsum(H),-1)))
    day <- matrix(0,a$D,4)
    positive <- H>0
    day[positive,] <- h[positive,,drop=FALSE]/H[positive] *
      (survived[positive]*(-expm1(-H[positive])))
    check_days <- which(a$checked==1)
    starts <- c(1L,head(check_days,-1L)+1L)
    mass <- t(vapply(seq_len(a$Q),function(q)
      colSums(day[starts[q]:check_days[q],,drop=FALSE]),numeric(4)))
    totals <- rowSums(mass)
    total <- sum(totals)
    methods <- matrix(.25,a$Q,4)
    methods[totals>0,] <- mass[totals>0,,drop=FALSE]/totals[totals>0]
    c(as.vector(t(methods)),if(total>0) totals/total else rep(1/a$Q,a$Q),total)
  }

  # Include delayed checks, one day, no trapping, hand-only days and tiny hazards.
  for (case in 1:7) {
    D <- if(case==7L) 1L else 7L
    checks <- if(D==1L) 1 else if(case==2L) c(rep(0,6),1) else c(0,1,0,1,0,0,1)
    a <- list(D=D,Q=as.integer(sum(checks)),
      min_on=rep(c(1,1,0),length.out=D),fyke_on=rep(c(0,1,1),length.out=D),
      bask_on=rep(1,D),log_min=runif(D,-1,1),log_fyke=runif(D,-1,1),
      log_bask=runif(D,-1,1),log_area=.3,hand=rep(c(0,1),length.out=D),
      checked=checks,pm=.2,pf=.07,pb=.04,ph=.02,bAbait=-.8,bAbask=-1.1,btr=1.2)
    if(case==3L) {a$min_on[]<-0;a$fyke_on[]<-0;a$bask_on[]<-0;a$hand[]<-0}
    if(case==4L) {a$pm<-1e-10;a$pf<-1e-10;a$pb<-1e-10;a$ph<-1e-10}
    if(case==5L) {a$min_on[]<-0;a$fyke_on[]<-0;a$bask_on[]<-0;a$hand[]<-1}
    if(case==6L) {a$pm<-.999;a$pf<-.8;a$pb<-.7;a$hand[]<-0}
    actual <- do.call(removal_fun,a)
    expected <- reference(a)
    stopifnot(length(actual)==5*a$Q+1L,all(is.finite(actual)),
      all(actual>=0),all(actual<=1+1e-12),max(abs(actual-expected))<1e-10)
    if(case==5L) stopifnot(abs(tail(actual,1)-(1-(1-a$ph)^D))<1e-10)
  }

  # Check each recapture combination. Hand capture remains possible on sampled CMR days.
  for(g in 0:15) {
    flags <- as.integer(intToBits(g))[1:4]
    q <- plogis(c(-4,-4.2,-4.4,-5)+flags*c(.4,-.2,.3,.5))
    a <- list(qm=q[1],qf=q[2],qb=q[3],qh=q[4],
      min_on=1,fyke_on=1,bask_on=0,log_min=.2,log_fyke=-.1,
      log_bask=0,log_area=.3,bAbait=-.8,bAbask=-1.1,btr=1.2)
    h <- -log(pmax(1e-12,1-q))*c(
      exp(a$bAbait*a$log_area+a$btr*a$log_min),
      exp(a$bAbait*a$log_area+a$btr*a$log_fyke),0,1)
    expected <- c(exp(-sum(h)),(-expm1(-sum(h)))*h/sum(h))
    actual <- do.call(cmr_fun,a)
    stopifnot(length(actual)==5L,max(abs(actual-expected))<1e-10,
      abs(sum(actual)-1)<1e-12)
  }
  message('Count helpers pass direct daily first-capture and CMR probability checks.')
  invisible(TRUE)
}

# This function creates a small prepared dataset without reading any workbooks.
# It includes a single-year site, an annual gap, and a sampled season with zero captures.


# These small checks need no field data. They test both removal datasets.
make_count_toy <- function(layout=c('mixed','single_last','all_single','no_transitions','one_day')) {
  layout <- match.arg(layout)
  M <- 2L; T <- 3L; D <- 4L; I <- 2L; J <- 3L
  sampled <- matrix(c(1L,1L,0L,0L,0L,1L),I,J)
  years <- matrix(c(2018L,2018L,NA,2019L,NA,2020L),I,J)
  y <- array(0,c(D,4L,I,J)); on <- checked <- array(0,c(D,I,J))
  for(i in seq_len(I)) for(j in seq_len(J)) if(sampled[i,j]==1L) {
    on[,i,j] <- 1
    checked[,i,j] <- c(0,1,0,1)
    if(!(i==2L && j==3L)) y[2,1,i,j] <- 1
    if(i==1L) {
      checked[,i,j] <- c(0,0,0,1)
      y[2,1,i,j] <- 0; y[4,1,i,j] <- 1
    }
  }
  if(layout=='single_last') checked[,2,3] <- c(0,0,0,1)
  if(layout=='all_single') {
    for(i in seq_len(I)) for(j in seq_len(J)) if(sampled[i,j]==1L) {
      totals <- colSums(y[,,i,j])
      y[,,i,j] <- 0; y[D,,i,j] <- totals
      checked[,i,j] <- c(0,0,0,1)
    }
  }
  if(layout=='no_transitions') {
    years[,2:3] <- NA_integer_; sampled[,2:3] <- 0L
    on[,,2:3] <- 0; checked[,,2:3] <- 0; y[,,,2:3] <- 0
  }
  if(layout=='one_day') {
    # One daily capture cell and one recorded observer exercise singleton indexing.
    y <- array(apply(y,c(2,3,4),sum),c(1L,4L,I,J))
    on <- array(apply(on,c(2,3),max),c(1L,I,J))
    checked <- on
    D <- 1L
  }
  yc <- matrix(1,M,T); yc[1,1] <- 2
  dates <- as.Date('2025-07-10')+0:2
  C <- list(M=M,n_days_cjs=T,sampled.cjs=c(1,0,1),
    recp.m=matrix(c(0,0,1,0,1,0),M,T),recp.f=matrix(0,M,T),
    recp.b=matrix(0,M,T),recp.h=matrix(0,M,T),
    nsite.rem=I,ndays.rem=D,nyears.rem=J,sampled.rem=sampled,traptypes=4L,
    pond_size.cjs=.005,pond_size.rem=c(.05,.08),
    n_visual=1L,n_visual_obs=2L,n_visual_observer=2L,visual_day=3L,
    visual_held=0L,visual_survey=c(1L,1L),visual_observer=c(1L,2L),
    visual_max=1L,temp.visual=.4)
  dat <- list(y_cat_cjs=yc,w=c(1,NA),nr.minnows.cjs=c(1,0,1),
    nr.fykes.cjs=c(0,0,0),nr.bask.cjs=c(0,0,0),
    y.rem=y,n_cap=array(apply(y,c(1,3,4),sum),c(D,I,J)),
    n_tot=matrix(apply(y,c(3,4),sum),I,J),no_min_rem=on,
    no_fyke_rem=on*0,no_bask_rem=on*0,hand_trap_rem=on*0,
    checked.rem=checked,visual_count=c(1,0))
  if(layout=='one_day') {
    C$n_visual_obs <- 1L
    C$visual_survey <- 1L; C$visual_observer <- 1L
    dat$visual_count <- 1L
  }
  sites <- c('one_year','gap_year')
  dimnames(years) <- list(site=sites,slot=paste0('yr',seq_len(J)))
  p <- list(Removal.const=C,Removal.data=dat,sites=sites,year_slots=years,
    settings=turtle_prep_settings(),cmr_dates=dates,
    audit=list(cmr_ids=data.frame(),cmr_unknown_methods=data.frame(),
      original_model_issues=data.frame()),
    visual=list(surveys=data.frame(survey=1L,Date=dates[3],cmr_day=3L,
      temperature_c=27,temp_scaled=.4),
      temperature_scaling=list(reference_c=25,scale_c=5)))
  C <- p$Removal.const; d <- p$Removal.data
  for(nm in c('nsite','ndays','nyears','sampled','pond_size')) C[[paste0(nm,'.sp')]] <- C[[paste0(nm,'.rem')]]
  for(nm in c('y','checked')) d[[paste0(nm,'.sp')]] <- d[[paste0(nm,'.rem')]]
  for(nm in c('n_cap','n_tot')) d[[paste0(nm,'.sp')]] <- d[[nm]]
  for(nm in c('no_min','no_fyke','no_bask','hand_trap')) d[[paste0(nm,'.sp')]] <- d[[paste0(nm,'_rem')]]
  p$Removal.const <- C; p$Removal.data <- d
  p$spain_sites <- c('Spain_one','Spain_gap'); p$years_sp <- p$year_slots
  for(nm in c('spain_unmatched','spain_lookup_conflicts','spain_model_issues','spain_csv_parse_problems')) p$audit[[nm]] <- data.frame()
  p
}

check_count_preparation <- function() {
  for(layout in c('mixed','single_last','all_single','no_transitions','one_day')) {
    p <- make_count_toy(layout)
    z <- prepare_count_inputs(p)
    for(tag in c('rem','sp')) {
      stopifnot(sum(z$data[[paste0('n_tot.',tag)]])==2,
        all(z$constants[[paste0('capacity.',tag)]]==c(50,80)),
        !any(grepl('initial_N_log_norm',names(z$constants))))
    }
    stopifnot(z$data$cmr_prior_ok==1,z$constants$capacity.cjs==5,z$constants$M==5,
      z$metadata$cmr_augmentation$added==3,
      all(z$data$y_cat_cjs[3:5,]==1),all(is.na(z$data$w[3:5])),
      all(z$constants$cmr_group[3:5,]==1),
      !any(grepl('size|psi_prior_b|initial_N_prob',names(z$constants))),
      !any(grepl('size',names(z$data))),identical(names(z$maps),c('rem','sp')))
  }
  
  # A large pond uses the density limit directly, without the previous 100,000
  # ceiling. Changing the limit never changes observed capture records.
  p <- make_count_toy()
  p$Removal.const$pond_size.sp[1] <- 1451.793
  z <- prepare_count_inputs(p)
  stopifnot(z$constants$capacity.sp[1]==1451793,
    is.infinite(z$metadata$population_prior$abundance_max),
    identical(z$data$y_cat_cjs[seq_len(nrow(p$Removal.data$y_cat_cjs)),],
              p$Removal.data$y_cat_cjs),
    inherits(try(prepare_count_inputs(p,abundance_max=100000),silent=TRUE),'try-error'))

  # Removing a true zero-information check must not remove observed zero catches
  # at positive effort, nor delay an informative preceding check.
  p <- make_count_toy()
  p$Removal.data$no_min.sp[,2,3] <- c(1,0,0,1)
  p$Removal.data$checked.sp[,2,3] <- 1
  z <- prepare_count_inputs(p)
  checks <- subset(z$maps$sp$checks,site==2 & year==2020)
  stopifnot(identical(checks$old_day,c(1L,4L)),
    nrow(z$metadata$omitted_zero_information_checks)==2L,
    all(checks$observed_count==0L))
  
  # A contradictory cap errors; an explicit documented override works.
  p <- make_count_toy(); p$Removal.const$pond_size.sp[1] <- .0001
  stopifnot(inherits(try(prepare_count_inputs(p),silent=TRUE),'try-error'))
  z <- prepare_count_inputs(p,capacity_override=data.frame(dataset='sp',site='Spain_one',capacity=5L))
  stopifnot(z$constants$capacity.sp[1]==5L,
    subset(z$metadata$population_prior$abundance_audit,dataset=='sp')$overridden[1])
  
  # Spanish files need no length column. A documented hand campaign stays on
  # every campaign day and is not invented in years with passive trapping only.
  folder <- tempfile('spanish_fixture_'); dir.create(folder)
    on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  traps <- data.frame(Estacion=c('hand18','fyke20'),Localidad=c('La Safor','La Safor'),
    TipoTrampa=c('A mano','Nasa'),Colocada=c('01/07/2018','01/07/2020'),
    Retirada=c('03/07/2018','04/07/2020'))
  captures <- data.frame(Fecha=c('02/07/2018','04/07/2020'),
    `Estacion muestreo`=c('hand18','fyke20'),Especie='Trachemys scripta',check.names=FALSE)
  write.csv(traps,file.path(folder,'Spanish Trap infromation data.csv'),row.names=FALSE)
  write.csv(captures,file.path(folder,'Spanish capture data.csv'),row.names=FALSE)
  cfg <- turtle_prep_settings(); cfg$spain_sites <- 'La Safor'; cfg$spain_years <- 2018:2020
  sp <- prepare_spain(folder,cfg)
  stopifnot(sum(sp$arrays$n_tot)==2,all(sp$arrays$hand[1:3,1,1]==1),
            all(sp$arrays$hand[1:4,1,3]==1),identical(as.integer(sp$arrays$sampled),c(1L,0L,1L)),
    !any(grepl('size',names(sp))),!any(grepl('size',names(sp$audit))))
  unlink(folder,recursive=TRUE)
  message('Spanish count preparation, capacity checks, sparse calendars and no-effort compaction passed.')
  invisible(TRUE)
}


# This function checks the compact histories against the original daily-state
# likelihood and full small-model conditionals, including a binding capacity.
check_cmr_visual_samplers <- function(compile=TRUE) {
  old_interfaces <- nimbleOptions('buildInterfacesForCompiledNestedNimbleFunctions')
  on.exit(nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions=old_interfaces),add=TRUE)
  nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions=TRUE)
code <- nimbleCode({
  psi ~ dbeta(1,1)
  phi <- .9
  for(g in 1:G) for(d in 1:D) for(k in 1:5) pcapcat[g,(d-1)*5+k] <- pp[g,(d-1)*5+k]
  for(h in 1:n_cmr_profiles) cmr_prob[h,1:D,1:5] <- cmr_profile_probabilities(
    pcapcat[1:G,1:(D*5)],cmr_profile_groups[h,1:D],D)
  for(i in 1:M) {
    last_day[i] ~ dcmr_lastday(psi,phi,D)
    y_cat_cjs[i,1:D] ~ dcmr_observation(last_day[i],cmr_prob[cmr_profile[i],1:D,1:5],
      sampled.cjs[1:D],D)
  }
  cmr_abundance[1:(n_visual+1)] <- cmr_abundance_counts(last_day[1:M],visual_day[1:n_visual],M,D,n_visual)
  N.cjs <- cmr_abundance[1]
  cmr_prior_ok ~ dbern(step(capacity.cjs-N.cjs))
  for(v in 1:n_visual) {
    N.visual[v] <- cmr_abundance[v+1]
    N.free.visual[v] <- N.visual[v]-visual_held[v]
    a.visual[v] <- aa[v]
    V.visual[v] ~ dbin(a.visual[v],N.free.visual[v])
  }
  for(o in 1:2) p.visual[o] <- po[o]
  for(r in 1:4) visual_count[r] ~ dbin(p.visual[visual_observer[r]],V.visual[visual_survey[r]])
})
pptest <- array(rep(c(.6,.1,.1,.1,.1),each=64),c(16,4,5))
pptest[2,,] <- matrix(rep(c(.4,.25,.15,.1,.1),each=4),4,5)
pp <- t(vapply(1:16,function(g) as.vector(t(pptest[g,,])),numeric(20)))
C <- list(G=16L,D=4L,M=4L,n_days_cjs=4L,n_visual=2L,pp=pp,cmr_group=rbind(rep(1,4),c(1,1,2,2),rep(1,4),rep(1,4)),
  cmr_profile=c(1,2,1,1),cmr_profile_groups=rbind(rep(1,4),c(1,1,2,2)),n_cmr_profiles=2L,
  sampled.cjs=c(1,0,1,1),visual_day=c(1,3),visual_held=c(0,1),capacity.cjs=3,
  aa=c(.5,.7),po=c(.6,.8),visual_observer=c(1L,2L,1L,2L),visual_survey=c(1L,1L,2L,2L))
y <- matrix(1,4,4);y[2,3]<-2
model <- nimbleModel(code,constants=C,data=list(y_cat_cjs=y,cmr_prior_ok=1,visual_count=c(1,2,1,1)),
  inits=list(psi=.6,last_day=c(4,4,4,0),V.visual=c(2,2)),check=TRUE)
stopifnot(is.finite(model$calculate()))
conf <- configureMCMC(model,nodes=NULL,monitors=c('N.cjs','last_day','V.visual'))
install_cmr_visual_samplers(conf,model,C)
mcmc <- buildMCMC(conf)
norm <- function(x) {z<-exp(x-max(x));z/sum(z)}
verify <- function(mm,mod) {
  for(i in 1:4) {
    old <- mod$last_day[i]
    reference <- vapply(0:4,function(r) {mod$last_day[i]<-r;mod$calculate()},numeric(1))
    mod$last_day[i]<-old;mod$calculate()
    analytic <- mm$samplerFunctions[[i]]$historyProbabilities()
    stopifnot(max(abs(analytic-norm(reference)))<1e-10)
    if(i==4 && mod$N.cjs==C$capacity.cjs) stopifnot(analytic[1]==1)
  }
  for(v in 1:2) {
    old <- mod$V.visual[v]
    reference <- vapply(0:3,function(r) {mod$V.visual[v]<-r;mod$calculate()},numeric(1))
    mod$V.visual[v]<-old;mod$calculate()
    analytic <- mm$samplerFunctions[[4+v]]$visibleProbabilities()
    stopifnot(max(abs(analytic-norm(reference)))<1e-10)
  }
}
verify(mcmc,model)
# A second state checks freely changing abundance below capacity.
model$last_day <- c(4,4,0,0); model$V.visual <- c(2,1); model$calculate()
verify(mcmc,model)
model$last_day <- c(4,4,4,0); model$V.visual <- c(2,2); model$calculate()
# Integrating psi gives equal marginal count weights, then the cap keeps 0:3.
nn <- 0:3
base_count_mass <- choose(4,nn)*beta(nn+1,4-nn+1)
stopifnot(max(abs(base_count_mass/sum(base_count_mass)-1/length(nn)))<1e-14)
# Compare the compact last-day mass with the complete original w/z joint mass.
for(r in 0:4) {
  z <- as.integer(1:4<=r)
  original <- dbinom(as.integer(r>0),1,.6,log=TRUE)+
    sum(dbinom(z[2:4],1,.9*z[1:3],log=TRUE))
  stopifnot(abs(dcmr_lastday(r,.6,.9,4,log=TRUE)-original)<1e-12)
  for(i in 1:4) {
    old_obs <- sum(vapply(1:4,function(d) {
      if(z[d]==0 || C$sampled.cjs[d]==0) return(if(y[i,d]==1) 0 else -Inf)
      log(pptest[C$cmr_group[i,d],d,y[i,d]])
    },numeric(1)))
    new_obs <- dcmr_observation(y[i,],r,cmr_profile_probabilities(pp,C$cmr_group[i,],4),C$sampled.cjs,4,log=TRUE)
    stopifnot(isTRUE(all.equal(old_obs,new_obs)))
  }
}
if(compile) {
cm <- compileNimble(model)
mc <- compileNimble(mcmc,project=model)
verify(mc,cm)
runMCMC(mc,niter=40,nburnin=0,thin=1,nchains=1,setSeed=938,samples=TRUE,summary=FALSE)
stopifnot(is.finite(cm$calculate()),cm$N.cjs<=3,cm$last_day[2]>=3)
}
  message('Compact CMR histories, abundance prior and visual conditionals passed.')
  invisible(TRUE)
}


# Check the normalized count priors, bounded annual process and sampler calculations.
check_capacity_population <- function(compile=TRUE) {
  # These checks include zero abundance, a tight cap and an extreme Poisson lower tail.
  for (K in c(0,1,20,100)) {
    probabilities <- vapply(0:K,function(n) dflat_count(n,K),numeric(1))
    stopifnot(abs(sum(probabilities)-1)<1e-10,
      max(abs(probabilities-1/(K+1)))<1e-12,
      dflat_count(K+1,K)==0,dflat_count(-1,K)==0)
    for (mu in c(0,.2,30,1e5)) {
      R <- min(K,2)
      probabilities <- vapply(R:K,function(n)
        dpois_plus_release(n,mu,R,K),numeric(1))
      stopifnot(abs(sum(probabilities)-1)<1e-8)
      draws <- replicate(100,rpois_plus_release(1,mu,R,K))
      stopifnot(all(draws>=R),all(draws<=K),all(draws==floor(draws)))
    }
  }
  # Check the uniform prior mean with reproducible draws and its large-site mass.
  set.seed(7351)
  K <- 20
  prior_draws <- replicate(5000,rflat_count(1,K))
  stopifnot(abs(mean(prior_draws)-K/2)<.4,
    abs(dflat_count(1451793,1451793)-1/1451794)<1e-14)

  # A two-year model allows the exact release conditional to be checked by enumeration.
  code <- nimbleCode({
    lambda ~ dlnorm(0,sdlog=.1)
    N[1] ~ dflat_count(capacity)
    releases ~ drelease_count(release_upper,release_prob)
    growth_mean <- lambda*(N[1]-removed[1])
    N[2] ~ dpois_plus_release(growth_mean,releases,capacity)
    for (j in 1:2) y[j] ~ dbin(.35,N[j])
  })
  C <- list(capacity=20,release_upper=5,release_prob=.2,
            removed=c(3,2))
  model <- nimbleModel(code,constants=C,data=list(y=c(3,2)),
    inits=list(lambda=.95,N=c(12,9),releases=1),check=TRUE)
  conf <- configureMCMC(model,monitors=c('lambda','N','releases'),
                        useConjugacy=FALSE,print=FALSE)
  conf$removeSamplers('releases')
  conf$addSampler('releases',type=sampler_release_count,
    control=list(nextNode='N[2]',meanNode='growth_mean',upper=5,
                 priorProb=.2,upperPopulation=20))
  releaseSamplerIndex <- length(conf$getSamplers())
  controls <- list(abundanceNodes=c('N[1]','N[2]'),releaseNodes='releases',
    lambdaNode='lambda',removed=c(3,2),upperPopulation=20,
    scale=.02,initialScale=2,adaptUntil=10L)
  conf$addSampler(c('lambda','N[1]','N[2]'),type=sampler_growth_path,control=controls)
  growthSamplerIndex <- length(conf$getSamplers())
  for (mode in 1:2) conf$addSampler(
    if(mode==1) c('N[1]','N[2]') else c('N[1]','N[2]','releases'),
    type=sampler_population_path,control=list(abundanceNodes=c('N[1]','N[2]'),
      releaseNodes='releases',lambdaNode='lambda',removed=c(3,2),
      upperPopulation=20,mode=mode,upper=5,scale=2,adaptUntil=10L))
  mm <- buildMCMC(conf)
  norm_weights <- function(x) {p<-exp(x-max(x));p/sum(p)}
  # The normalizer depends on releases and therefore must appear in the conditional.
  lh <- vapply(0:5,function(r) {model$releases <- r;model$calculate()},numeric(1))
  model$releases <- 1; model$calculate()
  expected <- norm_weights(lh)
  oldN <- c(12,9); newN <- c(11,8); oldLambda <- .95; newLambda <- 1.02
  expected_ratio <- log(newLambda/oldLambda) +
    dpois_plus_release(oldN[2],oldLambda*(oldN[1]-3),1,20,log=TRUE)-
    dpois_plus_release(newN[2],newLambda*(newN[1]-3),1,20,log=TRUE)
  verify <- function(mc) {
    stopifnot(max(abs(mc$samplerFunctions[[releaseSamplerIndex]]$releaseProbabilities()-expected))<1e-9,
      abs(mc$samplerFunctions[[growthSamplerIndex]]$logProposalRatio(
        oldN,newN,oldLambda,newLambda)-expected_ratio)<1e-9)
  }
  verify(mm)
  if (compile) {
    cm <- compileNimble(model)
    mc <- compileNimble(mm,project=model)
    verify(mc)
    runMCMC(mc,niter=50,nburnin=0,nchains=1,thin=1,setSeed=7352,
            samples=TRUE,summary=FALSE)
    stopifnot(is.finite(cm$calculate()),all(cm$N<=20),all(cm$N>=c(3,2)))
  }
  message('Capacity priors, normalized transitions and joint population samplers pass.')
  invisible(TRUE)
}


# This function checks the whole compact graph before a long field-data run.
# No Spanish field files are needed: the toy includes both removal datasets.
check_count_model <- function(compile=TRUE) {
  # Build difficult small layouts without compiling each one separately.
  for(layout in c('mixed','one_day','no_transitions','all_single')) {
    inputs <- prepare_count_inputs(make_count_toy(layout))
    spec <- count_build_constants(inputs)
    model <- nimbleModel(Count_model,constants=spec$constants,
      dimensions=spec$dimensions,data=spec$data,inits=count_model_inits(inputs),check=TRUE)
    stopifnot(is.finite(model$calculate()))
    nodes <- model$getNodeNames()
    stopifnot(!any(grepl('^(z\\[|w\\[|nrep|yrep|x[.]cjs)',nodes)))
  }
  if(compile) {
    inputs <- prepare_count_inputs(make_count_toy())
    fit <- build_count_fit(inputs,seed=8731,path_adapt_until=10L)
    draws <- runMCMC(fit$Cmcmc,niter=80,nburnin=20,nchains=1,thin=1,
      setSeed=8732,samples=TRUE,summary=FALSE)
    stopifnot(all(is.finite(draws)),is.finite(fit$Cmodel$calculate()),
      all(draws[,'N.cjs']<=inputs$constants$capacity.cjs))
    for(tag in c('rem','sp')) {
      pop <- inputs$maps[[tag]]$population
      for(j in seq_len(nrow(pop))) stopifnot(
        all(draws[,paste0('N.',tag,'[',j,']')]>=pop$removed[j]),
        all(draws[,paste0('N.',tag,'[',j,']')]<=inputs$constants[[paste0('capacity.',tag)]][pop$site[j]]))
    }
  }
  message('Complete count-only CMR/removal/Spain model checks passed.')
  invisible(TRUE)
}

# This function runs the small numerical and compiled checks as a separate task.
check_count_workflow <- function(compile=TRUE) {
  old <- nimbleOptions('buildInterfacesForCompiledNestedNimbleFunctions')
  on.exit(nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions=old),add=TRUE)
  nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions=TRUE)
  check_count_preparation()
  check_count_helpers(compile=compile)
  check_season_likelihood(compile=compile)
  check_cmr_visual_samplers(compile=compile)
  check_capacity_population(compile=compile)
  check_count_model(compile=compile)
  invisible(TRUE)
}
