# Daily capture probabilities, trapping seasons and Sintra capture histories

#Here I'm working out the daily outcomes for turtles with the same capture experience.
#The five entries are no capture, Minnow, Fyke, Basking and Hand, in that order.
cmr_capture_probabilities <- nimbleFunction(
  run = function(qm = double(0), qf = double(0), qb = double(0), qh = double(0),
    min_on = double(0), fyke_on = double(0), bask_on = double(0),
    log_min = double(0), log_fyke = double(0), log_bask = double(0),
    log_area = double(0), bAbait = double(0), bAbask = double(0), btr = double(0)) {
    returnType(double(1))
    # Convert reference probabilities into competing daily capture hazards.
    h <- numeric(4, init = TRUE)
    out <- numeric(5, init = TRUE)
    h[1] <- min_on * (-log(max(1.0E-12, 1 - qm))) * exp(bAbait * log_area + btr * log_min)
    h[2] <- fyke_on * (-log(max(1.0E-12, 1 - qf))) * exp(bAbait * log_area + btr * log_fyke)
    h[3] <- bask_on * (-log(max(1.0E-12, 1 - qb))) * exp(bAbask * log_area + btr * log_bask)
    #On a sampled Sintra day a turtle can also be caught by hand.
    h[4] <- -log(max(1.0E-12, 1 - qh))
    H <- sum(h[1:4])
    out[1] <- exp(-H)
    # Allocate a capture to its method without dividing by a zero total hazard.
    if (H > 0) {
      event <- 1 - exp(-H)
      if (H < 1.0E-5) event <- H * (1 - H / 2 + H * H / 6)
      for (m in 1:4) out[m + 1] <- event * h[m] / H
    }
    return(out)
  }
)

#For one removal season this returns four method probabilities for each check,
#one probability per check and the probability of capture over the whole season.
capture_checks <- nimbleFunction(
  run = function(D = integer(0), Q = integer(0),
    min_on = double(1), fyke_on = double(1), bask_on = double(1),
    log_min = double(1), log_fyke = double(1), log_bask = double(1),
    log_area = double(0), hand = double(1), checked = double(1),
    pm = double(0), pf = double(0), pb = double(0), ph = double(0),
    bAbait = double(0), bAbask = double(0), btr = double(0)) {
    returnType(double(1))
    # Reserve the check masses and convert reference probabilities to hazards.
    out <- numeric(5 * Q + 1, init = TRUE)
    mass <- numeric(4 * Q, init = TRUE)
    checkmass <- numeric(Q, init = TRUE)
    block <- numeric(4, init = TRUE)
    h <- numeric(4, init = TRUE)
    h0 <- numeric(4, init = TRUE)
    h0[1] <- -log(max(1.0E-12, 1 - pm))
    h0[2] <- -log(max(1.0E-12, 1 - pf))
    h0[3] <- -log(max(1.0E-12, 1 - pb))
    h0[4] <- -log(max(1.0E-12, 1 - ph))
    S <- 1.0
    q <- 0
    total <- 0.0
    #This loops over all days and accumulates trapping probabilities for unchecked days.
    for (d in 1:D) {
      h[1] <- min_on[d] * h0[1] * exp(bAbait * log_area + btr * log_min[d])
      h[2] <- fyke_on[d] * h0[2] * exp(bAbait * log_area + btr * log_fyke[d])
      h[3] <- bask_on[d] * h0[3] * exp(bAbask * log_area + btr * log_bask[d])
      h[4] <- hand[d] * h0[4]
      H <- sum(h[1:4])
      if (H > 0) {
        event <- 1 - exp(-H)
        if (H < 1.0E-5) event <- H * (1 - H / 2 + H * H / 6)
        for (m in 1:4) block[m] <- block[m] + S * event * h[m] / H
      }
      S <- S * exp(-H)
      #At a check I empty the four method totals and carry the uncaught turtles forward.
      if (checked[d] == 1) {
        q <- q + 1
        if (q > Q) stop('More checks than specified in capture_checks.')
        for (m in 1:4) {
          mass[(q - 1) * 4 + m] <- block[m]
          checkmass[q] <- checkmass[q] + block[m]
          block[m] <- 0.0
        }
        total <- total + checkmass[q]
      }
    }
    if (q != Q) stop('Check count disagrees with capture_checks input.')
    # Normalize methods within each check and checks within the season.
    # Fallback probabilities only apply to events whose capture mass is zero.
    for (q in 1:Q) {
      for (m in 1:4) {
        cell <- (q - 1) * 4 + m
        out[cell] <- 0.25
        if (checkmass[q] > 0) out[cell] <- mass[cell] / checkmass[q]
      }
      out[4 * Q + q] <- 1.0 / Q
      if (total > 0) out[4 * Q + q] <- checkmass[q] / total
    }
    # Guard only floating-point roundoff at the binomial probability boundary.
    out[5 * Q + 1] <- max(0.0, min(1.0, total))
    return(out)
  }
)

# This function combines the check probabilities and trap probabilities for a season.
# It creates one vector of probabilities over all recorded check/method cells.
season_cell_probabilities <- nimbleFunction(
  run = function(packed = double(1), checks = integer(0)) {
    returnType(double(1))
    if (checks < 1) stop('A season must contain at least one retained check.')
    if (length(packed) != 5 * checks + 1) stop('Packed season probabilities have the wrong length.')
    cells <- 4 * checks
    answer <- numeric(cells, init = TRUE)
    for (q in 1:checks) {
      for (m in 1:4) {
        k <- (q - 1) * 4 + m
        answer[k] <- packed[k] * packed[4 * checks + q]
      }
    }
    return(answer)
  }
)

#Here I'm calculating the likelihood for all catches in one season.
#The binomial gives the total number caught. The multinomial puts those turtles
#into the recorded check dates and trap methods.
dremoval_season <- nimbleFunction(
  run = function(x = double(1), prob = double(1), pcap = double(0), abundance = double(0),
               log = integer(0, default = 0)) {
    returnType(double(0))
    # Every observed count has one matching joint check/method probability.
    cells <- length(x)
    lp <- -Inf
    if (cells < 1) {
      if (log == 1) return(lp)
      return(0.0)
    }
    if (length(prob) != cells) {
      if (log == 1) return(lp)
      return(0.0)
    }
    if (abundance < 0) {
      if (log == 1) return(lp)
      return(0.0)
    }
    if (abundance != floor(abundance)) {
      if (log == 1) return(lp)
      return(0.0)
    }
    if (pcap < 0) {
      if (log == 1) return(lp)
      return(0.0)
    }
    if (pcap > 1) {
      if (log == 1) return(lp)
      return(0.0)
    }
    # The observed total is fixed by the cell counts; it is not another latent value.
    captured <- 0.0
    totalProbability <- 0.0
    for (k in 1:cells) {
      if (x[k] < 0) {
        if (log == 1) return(lp)
        return(0.0)
      }
      if (x[k] != floor(x[k])) {
        if (log == 1) return(lp)
        return(0.0)
      }
      if (prob[k] < 0) {
        if (log == 1) return(lp)
        return(0.0)
      }
      captured <- captured + x[k]
      totalProbability <- totalProbability + prob[k]
    }
    if (abs(totalProbability - 1.0) > 1.0E-7) {
      if (log == 1) return(lp)
      return(0.0)
    }
    if (captured > abundance) {
      if (log == 1) return(lp)
      return(0.0)
    }
    # This multinomial over all cells replaces the nested check/method multinomials.
    lp <- dbinom(captured, size = abundance, prob = pcap, log = TRUE) + lgamma(captured + 1.0)
    for (k in 1:cells) {
      lp <- lp - lgamma(x[k] + 1.0)
      # Zero counts contribute zero even when that check or method is impossible.
      if (x[k] > 0) lp <- lp + x[k] * log(prob[k])
    }
    if (log == 1) return(lp)
    return(exp(lp))
  }
)

# This function simulates the same season counts when NIMBLE requests a draw.
# Predictive checks are run after sampling, so no replicated season nodes are
# included in the fitted graph.
rremoval_season <- nimbleFunction(
  run = function(n = integer(0), prob = double(1), pcap = double(0), abundance = double(0)) {
    returnType(double(1))
    if (n != 1) stop('rremoval_season requires n = 1.')
    cells <- length(prob)
    if (cells < 1) stop('A season must contain at least one observed cell.')
    if (abundance < 0) stop('Abundance must be nonnegative.')
    if (abundance != floor(abundance)) stop('Abundance must be an integer.')
    if (pcap < 0) stop('Capture probability must lie between zero and one.')
    if (pcap > 1) stop('Capture probability must lie between zero and one.')
    # First draw the number captured, then allocate those turtles among cells.
    captured <- rbinom(1, size = abundance, prob = pcap)
    answer <- rmulti(1, size = captured, prob = prob[1:cells])
    return(answer)
  }
)

# The observation and probability vectors have matching dimensions.
registerDistributions(list(
  dremoval_season = list(BUGSdist = 'dremoval_season(prob, pcap, abundance)',
    types = c('value = double(1)', 'prob = double(1)', 'pcap = double(0)', 'abundance = double(0)'),
    discrete = TRUE, range = c(0, Inf))
))

# This function replaces the daily alive/not-alive state chain with its last present day.
# Zero means the individual is not in the population. Days 1:D give the same
# probabilities as w~Bernoulli(psi), z[1]=w and z[d]~Bernoulli(phi*z[d-1]).
dcmr_lastday <- nimbleFunction(
  run = function(x = double(0), psi = double(0), phi = double(0), nDays = integer(0),
               log = integer(0, default = 0)) {
    returnType(double(0))
    lp <- -Inf
    if (x >= 0) {
      if (x <= nDays) {
        if (x == floor(x)) {
          if (x == 0) lp <- log(1 - psi)
          else {
            lp <- log(psi) + (x - 1) * log(phi)
            if (x < nDays) lp <- lp + log(1 - phi)
          }
        }
      }
    }
    if (log == 1) return(lp)
    return(exp(lp))
  }
)

# This function simulates a last-present day without creating daily state nodes.
rcmr_lastday <- nimbleFunction(
  run = function(n = integer(0), psi = double(0), phi = double(0), nDays = integer(0)) {
    returnType(double(0))
    if (n != 1) stop('rcmr_lastday requires n=1.')
    if (runif(1, 0, 1) > psi) return(0.0)
    answer <- 1.0
    for (d in 2:nDays) {
      if (runif(1, 0, 1) > phi) return(answer)
      answer <- d
    }
    return(answer)
  }
)

#Here I'm matching one turtle's observed history to its last day in the pond.
#Only a zero catch is possible after that date or on an unsampled day.
dcmr_observation <- nimbleFunction(
  run = function(x = double(1), lastDay = double(0), prob = double(2),
               sampled = double(1), nDays = integer(0),
               log = integer(0, default = 0)) {
    returnType(double(0))
    lp <- 0.0
    for (d in 1:nDays) {
      if (x[d] < 1) {
        if (log == 1) return(-Inf)
        return(0.0)
      }
      if (x[d] > 5) {
        if (log == 1) return(-Inf)
        return(0.0)
      }
      if (x[d] != floor(x[d])) {
        if (log == 1) return(-Inf)
        return(0.0)
      }
      if (d <= lastDay) {
        if (sampled[d] == 1) lp <- lp + log(prob[d, x[d]])
        else {
          if (x[d] != 1) lp <- -Inf
        }
      } else {
        if (x[d] != 1) lp <- -Inf
      }
    }
    if (log == 1) return(lp)
    return(exp(lp))
  }
)

# This is the corresponding conditional simulation function; the fitted histories
# are observed data, so fitting never replaces them with simulated observations.
rcmr_observation <- nimbleFunction(
  run = function(n = integer(0), lastDay = double(0), prob = double(2),
               sampled = double(1), nDays = integer(0)) {
    returnType(double(1))
    if (n != 1) stop('rcmr_observation requires n=1.')
    answer <- numeric(nDays, init = TRUE)
    for (d in 1:nDays) {
      answer[d] <- 1
      if (d <= lastDay) {
        if (sampled[d] == 1) answer[d] <- rcat(1, prob[d, 1:5])
      }
    }
    return(answer)
  }
)
registerDistributions(list(
  dcmr_lastday = list(BUGSdist = 'dcmr_lastday(psi,phi,nDays)',
    types = c('value=double(0)', 'psi=double(0)', 'phi=double(0)', 'nDays=integer(0)'),
    discrete = TRUE, range = c(0, Inf)),
  dcmr_observation = list(BUGSdist = 'dcmr_observation(lastDay,prob,sampled,nDays)',
    types = c('value=double(1)', 'lastDay=double(0)', 'prob=double(2)',
      'sampled=double(1)', 'nDays=integer(0)'),
    mixedSizes = TRUE, discrete = TRUE, range = c(1, 5))
))

# This function gathers the daily probabilities for one recurring capture profile.
# Individuals with the same previous-capture flags share this single matrix node.
# That prevents every individual likelihood from depending directly on all profiles.
cmr_profile_probabilities <- nimbleFunction(
  run = function(prob = double(2), groups = double(1), nDays = integer(0)) {
    returnType(double(2))
    answer <- matrix(0.0, nrow = nDays, ncol = 5)
    for (d in 1:nDays) for (k in 1:5) answer[d, k] <- prob[groups[d], (d - 1) * 5 + k]
    return(answer)
  }
)

# This function counts turtles present initially and on visual-survey dates.
# A histogram and reverse cumulative sum avoid summing all individuals for every date.
cmr_abundance_counts <- nimbleFunction(
  run = function(lastDay = double(1), surveyDays = double(1), M = integer(0),
               nDays = integer(0), nVisual = integer(0)) {
    returnType(double(1))
    exits <- numeric(nDays + 1, init = TRUE)
    present <- numeric(nDays, init = TRUE)
    answer <- numeric(nVisual + 1, init = TRUE)
    for (i in 1:M) exits[lastDay[i] + 1] <- exits[lastDay[i] + 1] + 1
    running <- 0.0
    for (k in 1:nDays) {
      d <- nDays - k + 1
      running <- running + exits[d + 1]
      present[d] <- running
    }
    answer[1] <- present[1]
    for (v in 1:nVisual) answer[v + 1] <- present[surveyDays[v]]
    return(answer)
  }
)
