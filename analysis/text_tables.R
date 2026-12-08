# Numerical values in the manuscript ----

#here I'm keeping the full-chain summaries for abundance, annual growth and the visual model.

export(diagnostics_table, "diagnostics_sorted")
export(posterior_results$summary, "all_parameter_summaries_and_diagnostics")
export(trap_parameter_values, "text_values_trap_parameters")
export(growth_table, "text_values_growth_parameters")
export(release_table, "text_values_annual_releases")
export(abundance, "text_values_abundance")
export(seasons, "text_values_site_year_summary")
export(visual_parameter_values, "text_values_visual_parameters")

# Reference trapping scenarios ----

standardized <- predict_grid(expand_grid(
  gear = gears, n = unique(c(1, settings$n_traps_std)), A = Aref,
  days = unique(c(1, settings$n_days_std))))

export(standardized, "text_values_standardized_predictions")

# Equal trap-days split between different deployments ----

#here I'm keeping effort at 200 trap-days and changing how many traps go out each day.
allocation <- tibble(scenario = 1:3, n = c(5, 10, 20), days = c(40, 20, 10))
equal_effort <- expand_grid(gear = gears, scenario = 1:3, A = Aref) %>%
  left_join(allocation, by = "scenario") %>%
  predict_grid() %>%
  mutate(allocation = paste(n, "traps ×", days, "days"))
export(equal_effort, "equal_trap_day_predictions")

# Days needed to reach the capture probability thresholds ----

thresholds <- expand_grid(gear = gears, n = c(1, 5, 10, 20, 40, 80),
                          threshold = c(.5, .9, .95))
threshold_values <- bind_rows(lapply(seq_len(nrow(thresholds)), function(i) {
  r <- thresholds[i, ]
  days <- ceiling(-log1p(-r$threshold) / capture_hazard(post, r$gear, r$n, Aref))
  bind_cols(r, result_interval(days), tibble(prop_not_reached_by_365 = mean(days > 365)))
}))

export(threshold_values, "text_values_capture_thresholds")

# Capture after a previous capture by the same method ----

recapture <- bind_rows(lapply(gears, function(g) {
  key <- paste0(c(Fyke = "pf", Minnow = "pm", Basking = "pb")[g], ".recp")
  if (!key %in% names(post)) return(NULL)
  a <- capture_probability(post, g, 1, Aref)
  b <- capture_probability(post, g, 1, Aref, experienced = TRUE)
  bind_rows(
    bind_cols(tibble(gear = g, quantity = "Initial probability"), result_interval(a)),
    bind_cols(tibble(gear = g, quantity = "Experienced probability"), result_interval(b)),
    bind_cols(tibble(gear = g, quantity = "Experienced minus initial"), result_interval(b - a)),
    bind_cols(tibble(gear = g, quantity = "Experienced / initial hazard"),
              result_interval(capture_hazard(post, g, 1, Aref, experienced = TRUE) / capture_hazard(post, g, 1, Aref)))
  )
}))

export(recapture, "text_values_recapture_effects")

# Predictions at the three waterbody areas ----

pond_values <- predict_grid(expand_grid(gear = gears, A = pond_scenarios$A,
                n = settings$n_traps_std, days = settings$n_days_std)) %>%
  left_join(pond_scenarios, by = "A")

export(pond_values, "text_values_pond_effects")

# Relative change from small to large waterbodies ----

decline <- bind_rows(lapply(gears, function(g) {
  a <- capture_probability(post, g, settings$n_traps_std, min(pond_scenarios$A), settings$n_days_std)
  b <- capture_probability(post, g, settings$n_traps_std, max(pond_scenarios$A), settings$n_days_std)
  rel <- ifelse(a > 0, 100 * (a - b) / a, NA_real_)
  if (anyNA(rel)) return(tibble(gear = g, p_med = NA_real_, p_lwr = NA_real_, p_upr = NA_real_))
  bind_cols(tibble(gear = g), result_interval(rel))
}))

export(decline, "text_values_pond_declines")

# Effort hazard ratios ----

effects <- list("Double waterbody area: baited" = 2^post$bAbait,
                "Double waterbody area: basking" = 2^post$bAbask,
                "Double traps: same duration" = 2^post$btr,
                "Double traps: half duration" = 2^(post$btr - 1))
effort_effects <- bind_rows(lapply(names(effects), function(nm)
  bind_cols(tibble(effect = nm), result_interval(effects[[nm]]))))

export(effort_effects, "text_values_effort_effects")

# Posterior probability of each effect direction ----

effect_directions <- tibble(
  quantity = c("P(btr < 1)", "P(bAbait < 0)", "P(bAbask < 0)"),
  probability = c(mean(post$btr < 1), mean(post$bAbait < 0), mean(post$bAbask < 0)))

export(effect_directions, "text_values_effect_direction_probabilities")

# Record the fitted references, chain IDs and settings used in this run ----

saveRDS(list(settings = settings, ref_pond = Aref, ref_trap = nref,
             population_prior = prior, chain_manifest = posterior_results$metadata,
             reference_scaling = inputs$metadata$reference_scaling,
             temperature_scaling = inputs$metadata$visual_temperature_scaling),
        file.path(output_dir, "result_settings.rds"))
setting_rows <- lapply(names(settings), function(nm) data.frame(
  setting = nm, value = if (is.null(settings[[nm]])) "NULL" else paste(settings[[nm]], collapse = ", ")))
export(bind_rows(setting_rows), "figure_settings")
capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
export(posterior_results$metadata, "chain_manifest")
if (is.data.frame(prior$abundance_audit)) export(prior$abundance_audit, "abundance_prior_audit")
for (nm in names(map)) export(map[[nm]], paste0("index_map_", nm))
export(pond_scenarios, "pond_scenarios")
