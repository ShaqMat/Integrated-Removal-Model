# Match every parameter to its site and year ----

# This function identifies indexed parameters by their exact stem and orders
# them by their numeric index, so index 10 does not come before index 2.
result_indexed <- function(columns, stem) {
  prefix <- paste0(stem, "[")
  keep <- startsWith(columns, prefix) & endsWith(columns, "]")
  if (stem %in% columns) {
    if (any(keep)) stop("Both scalar and indexed forms were saved for ", stem)
    return(data.frame(parameter = stem, index = 1L))
  }
  z <- columns[keep]
  index <- suppressWarnings(as.integer(substr(z, nchar(prefix) + 1L, nchar(z) - 1L)))
  z <- z[!is.na(index)]
  index <- index[!is.na(index)]
  data.frame(parameter = z[order(index)], index = index[order(index)])
}

# This function joins saved population and season indices to both removal datasets.
# It uses the fitted waterbody areas and daily effort, so Spain is not omitted.
result_maps <- function(inputs, columns, population_prior) {
  C <- inputs$constants
  out <- list()
  for (dataset in c("rem", "sp")) {
    pop <- inputs$maps[[dataset]]$population
    season <- inputs$maps[[dataset]]$seasons
    population_nodes <- result_indexed(columns, paste0("N.", dataset))
    season_nodes <- result_indexed(columns, paste0("pcap_days.", dataset))
    np <- nrow(population_nodes)
    ns <- nrow(season_nodes)
    if (!is.data.frame(pop) || !is.data.frame(season) ||
        !all(c("pop", "site", "site_name", "year", "sampled", "forecast") %in% names(pop)) ||
        !all(c("season", "pop", "site", "site_name", "year", "day_first", "day_last") %in% names(season))) {
      stop("Missing population or season map columns for ", dataset, ".")
    }
    if (!np || !ns || nrow(pop) != np || nrow(season) != ns ||
        anyDuplicated(pop$pop) || anyDuplicated(season$season) ||
        !setequal(pop$pop, seq_len(np)) || !setequal(population_nodes$index, pop$pop) ||
        !setequal(season$season, seq_len(ns)) || !setequal(season_nodes$index, season$season)) {
      stop("Saved abundance/capture columns do not match the ", dataset, " input maps.")
    }
    pop <- pop[match(seq_len(np), pop$pop), , drop = FALSE]
    season <- season[match(seq_len(ns), season$season), , drop = FALSE]
    if (!all(season$pop %in% pop$pop) ||
        !identical(as.integer(season$pop), as.integer(C[[paste0("s_pop.", dataset)]])) ||
        anyNA(season$site) || anyNA(season$year) ||
        !all(season$site == pop$site[season$pop]) ||
        !all(season$year == pop$year[season$pop])) {
      stop("The saved population and season indices disagree for ", dataset, ".")
    }

    # Label annual states, including unsampled years, and the observed season totals.
    pop$dataset <- dataset
    pop$parameter <- population_nodes$parameter[match(pop$pop, population_nodes$index)]
    pop$label <- paste0(pop$site_name, " — ", pop$year)
    season$dataset <- dataset
    season$parameter <- season_nodes$parameter[match(season$season, season_nodes$index)]
    season$label <- paste0(season$site_name, " — ", season$year)
    removed <- inputs$data[[paste0("n_tot.", dataset)]]
    if (length(removed) != ns || any(!is.finite(removed) | removed < 0 | removed != floor(removed))) {
      stop("Missing or invalid observed season totals for ", dataset, ".")
    }
    season$removed <- as.numeric(removed)

    # The capacity model records actual waterbody areas in square metres.
    # The constants area.rem/area.sp are transformed covariates, not raw areas.
    area <- population_prior$waterbody_area_m2[[dataset]]
    if (!length(area) || any(!is.finite(area) | area <= 0) ||
        anyNA(pop$site) || any(!pop$site %in% seq_along(area))) {
      stop("Missing fitted waterbody_area_m2 metadata for ", dataset, ".")
    }
    pop$waterbody_area_m2 <- area[pop$site]
    season$waterbody_area_m2 <- area[season$site]

    # Count days with a passive trap or a recorded manual/other opportunity.
    # An end-of-season aggregate check is not interpreted as one trapping day.
    effort_names <- paste0(c("min_on.", "fyke_on.", "bask_on.", "hand."), dataset)
    if (!all(effort_names %in% names(C))) stop("Daily effort is missing for ", dataset, ".")
    season$trapping_days <- vapply(seq_len(ns), function(s) {
      first <- season$day_first[s]
      last <- season$day_last[s]
      if (!is.finite(first) || !is.finite(last) || first < 1 || last < first ||
          first != floor(first) || last != floor(last) ||
          any(vapply(effort_names, function(nm) length(C[[nm]]) < last, logical(1)))) {
        stop("Invalid daily-effort indices for ", dataset, " season ", s, ".")
      }
      days <- seq.int(first, last)
      active <- Reduce(`|`, lapply(effort_names, function(nm) C[[nm]][days] > 0))
      if (anyNA(active)) stop("Missing trapping effort for ", dataset, " season ", s, ".")
      sum(active)
    }, numeric(1))
    out[[paste0("population.", dataset)]] <- pop
    out[[paste0("season.", dataset)]] <- season
  }
  out
}

C <- inputs$constants
prior <- inputs$metadata$population_prior
if (!is.list(C) || !is.list(prior)) stop("The fitted count-model constants or priors are missing.")
if (!identical(posterior_results$population_prior, prior)) {
  stop("The chain files and count_inputs.rds have different population-prior metadata.")
}
Aref <- reference$ref_pond
nref <- reference$ref_trap
reference_method <- reference$method
stopifnot(settings$temp_scale_C > 0, settings$n_plot_draws > 0)
message("Fitted reference waterbody area: ",
        format(round(Aref * settings$area_to_m2, 2), big.mark = ","),
        " m² (", reference_method, " mean; ", reference$area_values, ").")
message("Fitted reference positive trap count: ", signif(nref, 6), ".")
message("Temperature coefficient and odds ratio are per ", settings$temp_scale_C,
        " °C increase; reference temperature is ", settings$temp_ref_C, " °C.")
map <- result_maps(inputs, posterior_results$columns, prior)
areas_m2 <- as.numeric(unlist(prior$waterbody_area_m2[c("rem", "sp", "cjs")], use.names = FALSE))
if (!length(areas_m2) || any(!is.finite(areas_m2) | areas_m2 <= 0)) {
  stop("The fitted waterbody areas are missing from the saved prior metadata.")
}
areas <- areas_m2 / settings$area_to_m2

# Retain diagnostics alongside every parameter estimate, including Spanish nodes.
posterior_results$summary$diagnostic_flag <- with(posterior_results$summary,
  dplyr::case_when(
    constant ~ "constant; inspect if stochastic",
    !is.finite(Rhat) | !is.finite(ESS_bulk) | !is.finite(ESS_tail) ~ "not assessed",
    Rhat >= 1.01 | ESS_bulk < 400 | ESS_tail < 400 ~ "review",
    TRUE ~ "screen passed"
  ))
posterior_results$summary$analysis_status <- if (settings$exploratory) "exploratory" else "requires scientific validation"
bad <- posterior_results$summary$parameter[posterior_results$summary$diagnostic_flag == "review"]
message(length(bad), " monitored quantities are flagged for review.")

#here I'm matching each population index to the right dataset before joining site names.
abundance <- left_join(bind_rows(map$population.rem, map$population.sp), posterior_results$summary, by = "parameter")
seasons <- left_join(bind_rows(map$season.rem, map$season.sp), posterior_results$summary, by = "parameter")
if (anyNA(abundance$median) || anyNA(seasons$median)) stop("Missing mapped abundance or seasonal summaries.")
# Keep country prefixes out of labels unless names would otherwise be ambiguous.
duplicate_labels <- seasons %>% distinct(dataset, label) %>% count(label) %>% filter(n > 1L)
if (nrow(duplicate_labels)) {
  seasons$label <- ifelse(seasons$label %in% duplicate_labels$label,
                          paste0(seasons$label, " [", seasons$dataset, "]"), seasons$label)
}

# Label growth rates and annual releases separately for both datasets.
growth_label_parts <- release_label_parts <- list()
for (tag in c("rem", "sp")) {
  pop <- map[[paste0("population.", tag)]]
  transitions <- inputs$maps[[tag]]$transitions
  if (!is.data.frame(transitions) ||
      !all(c("transition", "site", "site_name", "year_from", "year_to", "pop_from", "pop_to") %in% names(transitions))) {
    stop("Missing annual transition map for ", tag)
  }
  growth_map <- result_indexed(posterior_results$columns, paste0("lambda.", tag))
  growth_map$dataset <- rep(tag, nrow(growth_map))
  growth_map$site <- growth_map$index
  growth_map$site_name <- vapply(growth_map$site, function(i) {
    nm <- unique(pop$site_name[pop$site == i])
    if (length(nm) != 1L) stop("A site has inconsistent names in the population map: ", tag, " ", i)
    nm
  }, character(1))
  growth_map$annual_transitions <- vapply(growth_map$site, function(i) sum(transitions$site == i), integer(1))
  growth_map$sampled_years <- vapply(growth_map$site,
    function(i) sum(pop$site == i & pop$sampled & !pop$forecast), integer(1))
  growth_map$lacks_repeated_sampling <- growth_map$sampled_years < 2L
  growth_label_parts[[tag]] <- growth_map

  release_map <- transitions
  release_map$dataset <- rep(tag, nrow(release_map))
  release_nodes <- result_indexed(posterior_results$columns, paste0("releases.", tag))
  stopifnot(nrow(release_map) == nrow(release_nodes), setequal(release_map$transition, release_nodes$index))
  release_map$parameter <- release_nodes$parameter[match(release_map$transition, release_nodes$index)]
  release_label_parts[[tag]] <- release_map
}
growth_labels <- bind_rows(growth_label_parts)
release_labels <- bind_rows(release_label_parts)
growth_table <- left_join(growth_labels, posterior_results$summary, by = "parameter")
release_table <- left_join(release_labels, posterior_results$summary, by = "parameter")
if (anyNA(growth_table$median) || anyNA(release_table$median)) stop("Missing growth or release summaries.")

diagnostics_table <- posterior_results$summary[order(posterior_results$summary$Rhat, decreasing = TRUE, na.last = TRUE), ]
trap_parameter_values <- posterior_results$summary[grepl(
  "^(a[.]p|p[mfbh]($|[.])|beta[.][mfbh]$|btr$|bAbait$|bAbask$|psi$|N[.]cjs$)", posterior_results$summary$parameter), ]
# Spain's fourth method pools manual and other removals; it is not a passive trap.
trap_parameter_values$method_note <- ifelse(
  trap_parameter_values$parameter %in% c("a.ph.sp", "ph.sp"),
  "Spain: manual and other removals", "")
visual_parameter_values <- posterior_results$summary[grepl("visual", posterior_results$summary$parameter), ]
