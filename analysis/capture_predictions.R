# Predict capture for a chosen trap deployment ----

# This function reports the median and central 95% interval without removing
# infinite threshold times, which represent draws where capture is impossible.
result_interval <- function(x) {
  if (anyNA(x)) stop("Missing values in a result calculation.")
  q <- unname(stats::quantile(x, c(.025, .5, .975), type = 1))
  data.frame(p_med = q[2], p_lwr = q[1], p_upr = q[3])
}

# This function calculates the passive-trap hazard used by the count model.
# Each scenario activates one passive method; no hand-capture hazard is added.
# Baseline p is defined at the fitted reference area and reference trap count.
capture_hazard <- function(draws, gear, n, A, experienced = FALSE) {
  keys <- c(Minnow = "pm", Fyke = "pf", Basking = "pb")
  if (length(gear) != 1L || !gear %in% names(keys)) stop("Unknown passive trap type.")
  if (length(n) != 1L || !is.finite(n) || n < 0 ||
      length(A) != 1L || !is.finite(A) || A <= 0 ||
      length(Aref) != 1L || !is.finite(Aref) || Aref <= 0 ||
      length(nref) != 1L || !is.finite(nref) || nref <= 0) stop("Invalid capture scenario or reference scaling.")
  key <- unname(keys[gear])
  if (experienced) key <- paste0(key, ".recp")
  needed <- c(key, "btr", if (gear == "Basking") "bAbask" else "bAbait")
  if (!all(needed %in% names(draws))) stop("Missing capture parameters: ", paste(setdiff(needed, names(draws)), collapse = ", "))
  p <- draws[[key]]
  if (any(!is.finite(p) | p < 0 | p > 1)) stop("Invalid baseline capture probability.")
  if (n == 0) return(rep(0, nrow(draws)))
  bA <- if (gear == "Basking") draws$bAbask else draws$bAbait
  if (any(!is.finite(bA)) || any(!is.finite(draws$btr))) stop("Nonfinite capture coefficients.")
  h <- -log(pmax(1e-12, 1 - p)) *
    exp(draws$btr * log(n / nref) + bA * log(A / Aref))
  if (anyNA(h) || any(h < 0)) stop("Invalid predicted hazard.")
  h
}

required <- c("pm", "pf", "pb", "btr", "bAbait", "bAbask")
missing <- setdiff(required, names(post))
if (length(missing)) stop("Missing prediction columns: ", paste(missing, collapse = ", "))
stopifnot(length(Aref) == 1L, is.finite(Aref), Aref > 0,
          length(nref) == 1L, is.finite(nref), nref > 0)

#here I'm adding the daily hazards across trapping days, with effort held constant.
capture_probability <- function(draws, gear, n, A, days = 1, experienced = FALSE) {
  if (length(days) != 1L || !is.finite(days) || days < 0)
    stop("days must be one non-negative finite number.")
  if (days == 0) return(rep(0, nrow(draws)))
  -expm1(-days * capture_hazard(draws, gear, n, A, experienced = experienced))
}

# This function calculates each scenario using complete posterior rows, so
# correlations between capture, area and trap-number parameters are retained.
predict_grid <- function(grid, draws = post) {
  bind_rows(lapply(seq_len(nrow(grid)), function(i) {
    r <- grid[i, , drop = FALSE]
    bind_cols(r, result_interval(capture_probability(draws, r$gear, r$n, r$A, r$days)))
  }))
}

pond_scenarios <- tibble(A = unname(quantile(areas, c(.1, .5, .9))),
                        pond_class = c("Small", "Median", "Large")) %>%
  mutate(pond_label = paste0(pond_class, ": ", scales::comma(round(A * settings$area_to_m2)), " m²"))
pond_scenarios$pond_label <- factor(pond_scenarios$pond_label,
                                  levels = unique(pond_scenarios$pond_label))
