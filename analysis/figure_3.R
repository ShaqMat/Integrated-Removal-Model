# Figure 3. Depletion across five trapping seasons ----

set.seed(settings$seed + 300L)

# Check that the requested campaign has integer turtle counts and trapping days.
stopifnot(
  is.data.frame(post), nrow(post) > 0L,
  length(settings$N0) == 1L, is.finite(settings$N0), settings$N0 >= 0,
  settings$N0 == floor(settings$N0), settings$N0 <= .Machine$integer.max,
  length(settings$n_seasons) == 1L, is.finite(settings$n_seasons),
  settings$n_seasons >= 1L, settings$n_seasons == floor(settings$n_seasons),
  length(settings$season_days) == 1L, is.finite(settings$season_days),
  settings$season_days >= 1L, settings$season_days == floor(settings$season_days),
  length(settings$gap) == 1L, is.finite(settings$gap), settings$gap >= 0,
  length(settings$n_sim_draws) == 1L, is.finite(settings$n_sim_draws),
  settings$n_sim_draws >= 1L, settings$n_sim_draws == floor(settings$n_sim_draws),
  length(settings$sim_traps) >= 1L, all(is.finite(settings$sim_traps)),
  all(settings$sim_traps >= 0), all(settings$sim_traps == floor(settings$sim_traps))
)

# Choose the growth and release histories ----

# Match annual transitions to each dataset's retained population calendar.
# Sampling at both endpoints avoids using an unobserved gap as a source campaign.
eligible_transitions <- bind_rows(lapply(c("rem", "sp"), function(ds) {
  m <- inputs$maps[[ds]]
  pp <- m$population
  tr <- m$transitions
  if (!is.data.frame(pp) || !is.data.frame(tr))
    stop("Population/transition maps are missing for ", ds)
  stopifnot(
    all(c("pop", "sampled", "forecast") %in% names(pp)),
    all(c("transition", "site", "site_name", "year_from", "year_to",
          "pop_from", "pop_to") %in% names(tr)),
    !anyDuplicated(pp$pop), !anyDuplicated(tr$transition)
  )
  from <- match(tr$pop_from, pp$pop)
  to <- match(tr$pop_to, pp$pop)
  stopifnot(!anyNA(from), !anyNA(to))
  keep <- tr$year_to == tr$year_from + 1L &
    pp$sampled[from] %in% TRUE & pp$sampled[to] %in% TRUE &
    pp$forecast[from] %in% FALSE & pp$forecast[to] %in% FALSE
  tr <- tr[keep, , drop = FALSE]

  # The index maps must agree with the fitted annual transitions.
  if (nrow(tr)) {
    stopifnot(
      all(tr$pop_from == C[[paste0("trans_prev.", ds)]][tr$transition]),
      all(tr$pop_to == C[[paste0("trans_next.", ds)]][tr$transition]),
      all(tr$site == C[[paste0("trans_site.", ds)]][tr$transition])
    )
  }
  growth_nodes <- result_indexed(names(post), paste0("lambda.", ds))
  release_nodes <- result_indexed(names(post), paste0("releases.", ds))
  data.frame(
    key = paste(ds, tr$site, sep = ":")[seq_len(nrow(tr))],
    dataset = rep(ds, nrow(tr)), site = tr$site,
    site_name = tr$site_name, transition = tr$transition,
    year_from = tr$year_from, year_to = tr$year_to,
    release = release_nodes$parameter[match(tr$transition, release_nodes$index)],
    growth = growth_nodes$parameter[match(tr$site, growth_nodes$index)]
  )
}))
eligible_transitions <- eligible_transitions[order(
  eligible_transitions$dataset, eligible_transitions$site, eligible_transitions$year_from
), , drop = FALSE]
if (anyNA(eligible_transitions$growth) ||
    (isTRUE(settings$include_future_releases) && anyNA(eligible_transitions$release))) {
  stop("The posterior columns do not cover the eligible growth/release transitions.")
}

# Give each eligible site equal weight, irrespective of its number of years.
sources <- eligible_transitions[!duplicated(eligible_transitions$key), , drop = FALSE]
if (!identical(settings$growth_column, "pooled_multiyear")) {
  sources <- sources[sources$growth %in% settings$growth_column, , drop = FALSE]
}
eligible_transitions <- eligible_transitions[
  eligible_transitions$key %in% sources$key, , drop = FALSE
]
if (settings$n_seasons > 1L && !nrow(sources)) {
  stop("No eligible consecutive sampled years for the selected growth source. ",
       "Use one season, or select a retained multiyear site's lambda.rem or lambda.sp column.")
}

#here I'm keeping capture, growth and releases from the same posterior row.
sim_rows <- sample.int(nrow(post), min(settings$n_sim_draws, nrow(post)))
simpost <- post[sim_rows, , drop = FALSE]
nd <- nrow(simpost)
release_draws <- matrix(0, nrow = nd, ncol = settings$n_seasons - 1L)
growth <- rep(1, nd)  # Unused when only one season is requested.
chosen <- rep(NA_integer_, nd)

if (settings$n_seasons > 1L) {
  required <- sources$growth
  if (isTRUE(settings$include_future_releases)) {
    required <- c(required, eligible_transitions$release)
  }
  missing <- setdiff(unique(required), names(simpost))
  if (length(missing)) {
    stop("Missing posterior columns: ", paste(missing, collapse = ", "))
  }

  # Keep the selected source site and its growth draw throughout each trajectory.
  chosen <- sample.int(nrow(sources), nd, replace = TRUE)
  growth <- vapply(seq_len(nd), function(i) {
    simpost[[sources$growth[chosen[i]]]][i]
  }, numeric(1))

  # Resample historical annual release counts at that same site and posterior row.
  # The resulting release paths are reused across all trap/effort/area scenarios.
  if (isTRUE(settings$include_future_releases)) {
    for (i in seq_len(nd)) {
      columns <- eligible_transitions$release[
        eligible_transitions$key == sources$key[chosen[i]]
      ]
      selected <- columns[
        sample.int(length(columns), ncol(release_draws), replace = TRUE)
      ]
      release_draws[i, ] <- vapply(selected, function(p) simpost[[p]][i], numeric(1))
    }
  }
}
stopifnot(
  all(is.finite(growth)), all(growth > 0),
  all(is.finite(release_draws)), all(release_draws >= 0),
  all(release_draws == floor(release_draws))
)

# Retain the source assignments so the scenario assumptions can be inspected.
source_assignments <- tibble(
  trajectory = seq_len(nd), posterior_row = sim_rows,
  source_dataset = if (settings$n_seasons > 1L) sources$dataset[chosen] else NA_character_,
  source_site = if (settings$n_seasons > 1L) sources$site_name[chosen] else NA_character_,
  growth = growth
)

release_modes <- "No new releases"
if (isTRUE(settings$include_future_releases)) {
  release_modes <- c(release_modes, "New releases: historical posterior")
}

# Simulate a trapping campaign ----

# This function applies the scenario density limit to each hypothetical waterbody.
# It does not borrow a source site's override or add a common count ceiling.
scenario_capacity <- function(A) {
  density <- settings$scenario_density_capacity
  stopifnot(length(density) == 1L, is.finite(density), density > 0,
            length(A) == 1L, is.finite(A), A > 0)
  capacity <- floor(A * settings$area_to_m2 * density)
  if (!is.finite(capacity) || capacity < 0 || capacity > .Machine$integer.max)
    stop("The scenario density limit exceeds the supported integer range.")
  capacity
}

# This function draws Poisson growth plus a fixed release count, conditional on
# the total remaining below capacity. Log probabilities avoid CDF underflow.
draw_bounded_population <- function(annual_mean, releases, capacity) {
  stopifnot(length(annual_mean) == length(releases),
            all(is.finite(annual_mean)), all(annual_mean >= 0),
            all(is.finite(releases)), all(releases >= 0),
            all(releases == floor(releases)),
            length(capacity) == 1L, is.finite(capacity), capacity >= 0,
            capacity == floor(capacity))
  if (any(releases > capacity))
    stop("A sampled historical release count exceeds the hypothetical waterbody capacity. ",
         "Choose a larger scenario or a different source site; releases are not clipped.")
  upper <- capacity - releases
  log_mass <- ppois(upper, lambda = annual_mean, log.p = TRUE)
  if (any(!is.finite(log_mass)))
    stop("The capacity-truncated population distribution could not be evaluated.")
  growth_count <- qpois(log(runif(length(annual_mean))) + log_mass,
                       lambda = annual_mean, log.p = TRUE)
  out <- growth_count + releases
  if (any(!is.finite(out)) || any(out > capacity))
    stop("The bounded population sampler returned an invalid count.")
  out
}

#This loops over seasons and trapping days to count how many turtles remain.
simulate_scenario <- function(gear, n, A, release_mode) {
  capacity <- scenario_capacity(A)
  if (settings$N0 > capacity) stop("settings$N0 exceeds the hypothetical capacity for area ",
    signif(A * settings$area_to_m2, 6), " m²; lower settings$N0 or revise the scenario settings.")
  # Removal catches a turtle once, so use the initial-capture probability.
  p <- capture_probability(simpost, gear, n, A, days = 1, experienced = FALSE)
  stopifnot(length(p) == nd, all(is.finite(p)), all(p >= 0 & p <= 1))
  N <- rep(as.integer(settings$N0), nd)
  rows <- vector("list", settings$n_seasons * (settings$season_days + 1L))
  counter <- 0L

  for (s in seq_len(settings$n_seasons)) {
    if (s > 1L) {
      # Apply growth to the previous season's remaining turtles, then add releases.
      # A release count is not scaled by population size or included in the Poisson mean.
      annual_mean <- growth * N
      if (any(!is.finite(annual_mean)) || any(annual_mean > .Machine$integer.max)) {
        stop("Population simulation exceeded the supported integer range.")
      }
      Rnew <- if (release_mode == "No new releases") rep(0, nd) else release_draws[, s - 1L]
      # Condition on the hard capacity, as in the fitted annual transition.
      # This is a truncated draw, not a draw subsequently clipped to the upper bound.
      N <- draw_bounded_population(annual_mean, Rnew, capacity)
    }
    if (any(!is.finite(N)) || any(N > capacity)) {
      stop("Population simulation exceeded its scenario capacity.")
    }

    # At day zero no trapping has occurred. Each later day removes a binomial count.
    for (d in 0:settings$season_days) {
      if (d > 0L) N <- N - rbinom(nd, size = N, prob = p)
      counter <- counter + 1L
      rows[[counter]] <- bind_cols(
        tibble(season = s, day = d,
               time = (s - 1L) * (settings$season_days + settings$gap) + d),
        result_interval(N),
        tibble(probability_zero = mean(N == 0))
      )
    }
  }
  bind_rows(rows)
}

# Run the scenarios using the same posterior draws ----

# Keep the three waterbody labels even if two area quantiles happen to be identical.
pond_grid <- pond_scenarios %>%
  distinct(A, pond_class, pond_label) %>%
  arrange(A) %>%
  mutate(pond_scenario = row_number(), capacity = vapply(A, scenario_capacity, numeric(1)))
stopifnot(nrow(pond_grid) > 0L, !anyDuplicated(pond_grid$pond_label),
          all(is.finite(pond_grid$A)), all(pond_grid$A > 0))
grid <- expand_grid(
  gear = gears, n = sort(unique(settings$sim_traps)),
  pond_scenario = pond_grid$pond_scenario, release_mode = release_modes
) %>% left_join(pond_grid, by = "pond_scenario")

#here I'm running the scenarios in the original order, including the no-release runs.
# Each scenario takes its own random draws for catches and annual growth.
scenario_results <- lapply(seq_len(nrow(grid)), function(i) {
  message("Simulating depletion scenario ", i, " of ", nrow(grid), "...")
  r <- grid[i, ]
  trajectory <- simulate_scenario(r$gear, r$n, r$A, r$release_mode)
  bind_cols(r[rep(1L, nrow(trajectory)), ], trajectory)
})
depletion <- bind_rows(scenario_results) %>%
  mutate(
    pond_label = factor(pond_label, levels = pond_grid$pond_label),
    effort = factor(paste(n, "traps per day"),
                    levels = paste(sort(unique(settings$sim_traps)), "traps per day"))
  )

# Summarise the seasonal endpoints ----

# Store season endpoints and the connections needed by both figures.
campaign_edges <- depletion %>%
  group_by(release_mode, gear, A, n, pond_label, effort, season) %>%
  summarise(
    start_time = min(time), end_time = max(time),
    start_N = p_med[which.min(day)], end_N = p_med[which.max(day)],
    start_lwr = p_lwr[which.min(day)], start_upr = p_upr[which.min(day)],
    end_lwr = p_lwr[which.max(day)], end_upr = p_upr[which.max(day)],
    trapping_days = max(day), .groups = "drop"
  )
campaign_links <- campaign_edges %>%
  group_by(release_mode, gear, A, n, pond_label, effort) %>%
  arrange(season, .by_group = TRUE) %>%
  mutate(
    next_time = lead(start_time), next_N = lead(start_N),
    next_lwr = lead(start_lwr), next_upr = lead(start_upr),
    next_season = lead(season)
  ) %>%
  filter(next_season == season + 1L) %>% ungroup()
campaign_gap_ribbons <- bind_rows(
  campaign_links %>% transmute(
    release_mode, gear, A, n, pond_label, effort, season,
    time = end_time, lower = end_lwr, upper = end_upr
  ),
  campaign_links %>% transmute(
    release_mode, gear, A, n, pond_label, effort, season,
    time = next_time, lower = next_lwr, upper = next_upr
  )
) %>% arrange(release_mode, gear, A, n, season, time)
campaign_gap_bands <- campaign_links %>%
  distinct(release_mode, pond_label, effort, end_time, next_time)
campaign_axis <- campaign_edges %>%
  distinct(season, start_time, end_time, trapping_days) %>% arrange(season)

#This finds the first trapping day when the median trajectory reaches 10 or 1 turtle.
threshold_summary <- depletion %>%
  group_by(gear, n, pond_label, release_mode) %>%
  group_modify(~{
    z <- arrange(.x, season, day)
    first <- function(limit) {
      ii <- which(z$p_med <= limit)
      if (length(ii)) c(z$season[ii[1]], z$day[ii[1]]) else c(NA_real_, NA_real_)
    }
    ten_turtles <- first(10)
    one_turtle <- first(1)
    last <- z[nrow(z), ]
    tibble(season_to_10 = ten_turtles[1], day_to_10 = ten_turtles[2],
           season_to_1 = one_turtle[1], day_to_1 = one_turtle[2],
           final_N_med = last$p_med, final_N_lwr = last$p_lwr,
           final_N_upr = last$p_upr, final_probability_zero = last$probability_zero)
  }) %>% ungroup()

# Draw the historical-release scenario shown in the manuscript ----

mode <- "New releases: historical posterior"
dd <- filter(depletion, release_mode == mode)
links <- filter(campaign_links, release_mode == mode)
gap_ribbons <- filter(campaign_gap_ribbons, release_mode == mode)
gap_bands <- filter(campaign_gap_bands, release_mode == mode)
if (!nrow(dd)) stop("This release scenario was not simulated; check settings$include_future_releases.")

fig3_with_releases <- ggplot(dd, aes(
  time, p_med, colour = gear, fill = gear,
  group = interaction(gear, season)
)) +
  geom_rect(
    data = gap_bands,
    aes(xmin = end_time, xmax = next_time, ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE, fill = "grey93", colour = NA
  ) +
  geom_ribbon(
    data = gap_ribbons,
    aes(x = time, ymin = lower, ymax = upper,
        fill = gear, group = interaction(gear, A, n, season)),
    inherit.aes = FALSE, alpha = .12, colour = NA, show.legend = FALSE
  ) +
  geom_ribbon(aes(ymin = p_lwr, ymax = p_upr), alpha = .12, colour = NA) +
  geom_line(linewidth = .8) +
  geom_segment(
    data = links,
    aes(x = end_time, y = end_N, xend = next_time, yend = next_N, colour = gear),
    inherit.aes = FALSE, linetype = "dotted", linewidth = .8, show.legend = FALSE
  ) +
  geom_hline(yintercept = 10, linetype = "dashed", colour = "grey55") +
  facet_grid(pond_label ~ effort, scales = "free_y") +
  scale_colour_manual(values = gear_cols, name = NULL) +
  scale_fill_manual(values = gear_cols, name = NULL) +
  expand_limits(y = 0) +
  scale_x_continuous(
    breaks = (campaign_axis$start_time + campaign_axis$end_time) / 2,
    labels = paste0("Season ", campaign_axis$season, "\n",
                    campaign_axis$trapping_days, " trapping days")
  ) +
  labs(x = NULL, y = "Turtles remaining") +
  base_theme +
  theme(axis.text.x = element_text(size = 8), legend.position = "bottom")

save_fig(fig3_with_releases, "Fig3_multiseason_depletion_with_releases", 13, 9)

export(depletion, "Fig3_depletion_and_probability_zero")
export(threshold_summary, "text_values_depletion_thresholds")
export(sources, "depletion_source_sites")
export(eligible_transitions, "depletion_historical_transitions")
export(source_assignments, "depletion_source_assignments")
