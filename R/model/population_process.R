# Priors for initial abundance and releases, and the annual population transition

#Here I give smaller release counts more prior weight, up to the allowed maximum.
drelease_count <- nimbleFunction(
  run = function(x = double(0), upper = double(0), prob = double(0),
                 log = integer(0, default = 0)) {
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
  run = function(x = double(0), upper = double(0), log = integer(0, default = 0)) {
    returnType(double(0))
    # Counts outside the integer support have zero probability.
    lp <- -Inf
    if (upper >= 0) {
      if (upper == floor(upper)) {
        if (x >= 0) {
          if (x <= upper) {
            if (x == floor(x)) lp <- -log(upper + 1.0)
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
  run = function(n = integer(0), upper = double(0)) {
    returnType(double(0))
    # Validate the support before converting a continuous uniform draw to a count.
    if (n != 1) stop('rflat_count needs n = 1.')
    if (upper < 0) stop('The abundance limit must be nonnegative.')
    if (upper != floor(upper)) stop('The abundance limit must be an integer.')
    return(min(upper, floor(runif(1, 0.0, upper + 1.0))))
  }
)

# This function calculates a capacity-bounded annual transition.
# Growth acts on remaining turtles and releases are added afterwards. Conditioning
# on N_next <= capacity requires the Poisson CDF normalizer shown below; omitting
# it would change the growth and release distributions near the capacity.
dpois_plus_release <- nimbleFunction(
  run = function(x = double(0), growth_mean = double(0), released = double(0),
               upper = double(0), log = integer(0, default = 0)) {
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
                    lp <- dpois(x - released, lambda = growth_mean, log = TRUE) -
                      ppois(upper - released, lambda = growth_mean, lower.tail = TRUE, log.p = TRUE)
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
  run = function(n = integer(0), growth_mean = double(0), released = double(0), upper = double(0)) {
    returnType(double(0))
    if (n != 1) stop('rpois_plus_release needs n = 1.')
    if (growth_mean < 0) stop('The growth mean must be nonnegative.')
    if (growth_mean >= Inf) stop('The growth mean must be finite.')
    if (released < 0) stop('The release count must be nonnegative.')
    if (released != floor(released)) stop('The release count must be an integer.')
    if (upper < released) stop('Releases exceed population capacity.')
    if (upper != floor(upper)) stop('The population capacity must be an integer.')
    if (growth_mean == 0) return(released)
    limit <- upper - released
    if (limit == 0) return(released)
    logTarget <- log(runif(1, 0.0, 1.0)) +
      ppois(limit, lambda = growth_mean, lower.tail = TRUE, log.p = TRUE)
    low <- 0.0
    high <- limit
    while (low < high) {
      middle <- floor((low + high) / 2.0)
      if (ppois(middle, lambda = growth_mean, lower.tail = TRUE, log.p = TRUE) >= logTarget) {
        high <- middle
      } else {
        low <- middle + 1.0
      }
    }
    return(low + released)
  }
)

# Tell NIMBLE that these are discrete distributions with scalar arguments.
# Explicit types also keep this code compatible with NIMBLE 1.1.0.
registerDistributions(list(
  dflat_count = list(BUGSdist = 'dflat_count(upper)',
    types = c('value = double(0)', 'upper = double(0)'),
    discrete = TRUE, range = c(0, Inf)),
  drelease_count = list(BUGSdist = 'drelease_count(upper, prob)',
    types = c('value = double(0)', 'upper = double(0)', 'prob = double(0)'),
    discrete = TRUE, range = c(0, Inf)),
  dpois_plus_release = list(BUGSdist = 'dpois_plus_release(growth_mean, released, upper)',
    types = c('value = double(0)', 'growth_mean = double(0)', 'released = double(0)', 'upper = double(0)'),
    discrete = TRUE, range = c(0, Inf))
))
