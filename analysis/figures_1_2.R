# Figures 1 and 2. Capture effects and standardized trapping scenarios ----

# Draw the parameter distributions and capture curves ----

# This function clips a violin polygon at a diagonal boundary. It lets us draw
# alternating trap colours without installing gridpattern or ggpattern.
clip_violin_band <- function(poly, bound, keep_above = TRUE) {
  if (!nrow(poly)) return(poly)
  value <- poly[, 2] - poly[, 1] - bound
  inside <- if (keep_above) value >= 0 else value <= 0
  out <- list()
  previous <- nrow(poly)
  for (current in seq_len(nrow(poly))) {
    if (inside[current] != inside[previous]) {
      t <- value[previous] / (value[previous] - value[current])
      out[[length(out) + 1L]] <- poly[previous, ] + t * (poly[current, ] - poly[previous, ])
    }
    if (inside[current]) out[[length(out) + 1L]] <- poly[current, ]
    previous <- current
  }
  if (!length(out)) return(matrix(numeric(), ncol = 2L))
  do.call(rbind, out)
}

# This function draws parameter distributions with the colours of the relevant
# trap types, and adds the posterior median and central 95% interval.
coefplot <- function(dat, ylabel, null = NULL, palettes, band_spacing = 0.08) {
  stopifnot(is.finite(band_spacing), band_spacing > 0)
  dat$effect <- factor(dat$effect, levels = names(palettes))
  if (anyNA(dat$effect) || any(!is.finite(dat$value))) stop("Invalid violin data.")
  sm <- dat %>% group_by(effect) %>%
    group_modify(~ result_interval(.x$value)) %>% ungroup()

  # Keep ggplot's violin density and fill its boundary with solid or striped colour.
  striped_geom <- ggproto(NULL, GeomViolin,
    draw_group = function(data, panel_params, coord, ...) {
      colours <- unname(palettes[[as.integer(data$group[1])]])
      left <- data[order(data$y), ]
      right <- data[order(data$y, decreasing = TRUE), ]
      left$x <- left$x - left$violinwidth * (left$x - left$xmin)
      right$x <- right$x + right$violinwidth * (right$xmax - right$x)
      boundary <- coord$transform(rbind(left, right), panel_params)
      poly <- cbind(boundary$x, boundary$y)
      grobs <- list(grid::polygonGrob(poly[, 1], poly[, 2], default.units = "npc",
        gp = grid::gpar(fill = scales::alpha(colours[1], .65), col = NA)))
      if (length(colours) > 1L) {
        bounds <- range(poly[, 2] - poly[, 1])
        bands <- seq.int(floor(bounds[1] / band_spacing), ceiling(bounds[2] / band_spacing))
        for (k in bands) {
          piece <- clip_violin_band(poly, k * band_spacing, TRUE)
          piece <- clip_violin_band(piece, (k + 1) * band_spacing, FALSE)
          if (nrow(piece) >= 3L) {
            fill <- colours[(k %% length(colours)) + 1L]
            grobs[[length(grobs) + 1L]] <- grid::polygonGrob(
              piece[, 1], piece[, 2], default.units = "npc",
              gp = grid::gpar(fill = scales::alpha(fill, .65), col = NA))
          }
        }
      }
      grid::gTree(children = do.call(grid::gList, grobs))
    })
  violin_layer <- geom_violin(scale = "width", trim = TRUE, width = .9)
  violin_layer$geom <- striped_geom
  p <- ggplot(dat, aes(effect, value, group = effect))
  if (!is.null(null)) p <- p + geom_hline(yintercept = null, linetype = 2, colour = "grey45")
  p + violin_layer +
    geom_errorbar(data = sm, aes(y = p_med, ymin = p_lwr, ymax = p_upr),
                  width = .08, colour = "black") +
    geom_point(data = sm, aes(y = p_med), size = 2.4, colour = "black") +
    labs(x = NULL, y = ylabel) + base_theme + theme(legend.position = "none")
}

# This function draws a median probability curve and its central 95% interval.
curve_plot <- function(dat, x, xlabel, ylabel) {
  ggplot(dat, aes(x = .data[[x]], y = p_med, colour = gear, fill = gear)) +
    geom_ribbon(aes(ymin = p_lwr, ymax = p_upr), alpha = .16, colour = NA) +
    geom_line(linewidth = .9) + scale_colour_manual(values = gear_cols, name = NULL) +
    scale_fill_manual(values = gear_cols, name = NULL) +
    labs(x = xlabel, y = ylabel) + base_theme
}

# Figure 1. One trap at the fitted mean waterbody area ----

f1_draws <- bind_rows(lapply(gears, function(g)
  tibble(effect = g, value = capture_probability(post, g, n = 1, A = Aref, days = 1))))
f1_sum <- predict_grid(expand_grid(gear = gears, n = 1, A = Aref, days = 1))
area_label <- scales::label_number(accuracy = 1, big.mark = ",")(Aref * settings$area_to_m2)

f1a <- coefplot(f1_draws,
  ylabel = paste0("Initial daily capture probability\n(one trap; waterbody area = ", area_label, " m²)"),
  palettes = as.list(gear_cols[gears])) +
  scale_y_continuous(labels = scales::label_number(), expand = expansion(mult = c(.03, .08))) +
  expand_limits(y = 0)
f1b <- coefplot(bind_rows(tibble(effect = "Baited", value = post$bAbait),
                         tibble(effect = "Basking", value = post$bAbask)),
  ylabel = "Effect of waterbody area", null = 0,
  palettes = list(Baited = gear_cols[c("Fyke", "Minnow")], Basking = gear_cols["Basking"]))
f1c <- coefplot(tibble(effect = "Passive traps", value = post$btr),
  ylabel = "Effect of number of traps", null = 1,
  palettes = list("Passive traps" = gear_cols[c("Fyke", "Minnow", "Basking")]))
fig1 <- letter(f1a, "A") + letter(f1b, "B") + letter(f1c, "C") +
  plot_layout(widths = c(1.5, 1, 1))

save_fig(fig1, "Fig1_capture_and_effort_effects", 13, 5.2)
export(f1_sum, "Fig1_daily_capture_by_trap")

# Figure 2. Vary trap number, duration or area ----

trap_sum <- predict_grid(expand_grid(gear = gears, n = 0:settings$max_traps, A = Aref, days = 1))
day_sum <- predict_grid(expand_grid(gear = gears, n = 1, A = Aref, days = 0:settings$max_days))
area_sum <- predict_grid(expand_grid(gear = gears, n = settings$n_traps_std,
  A = exp(seq(log(min(areas)), log(max(areas)), length.out = 100)), days = settings$n_days_std)) %>%
  mutate(area_m2 = A * settings$area_to_m2)
surface_areas <- unique(unname(quantile(areas, c(.1, .35, .65, .9))))
surface <- predict_grid(expand_grid(gear = "Fyke",
  n = seq(0, settings$max_traps, by = settings$surface_step),
  days = seq(0, settings$max_days, by = settings$surface_step), A = surface_areas)) %>%
  mutate(pond_label = paste0(scales::comma(round(A * settings$area_to_m2)), " m²"))
surface$pond_label <- factor(surface$pond_label,
  levels = unique(surface$pond_label[order(surface$A)]))

f2a <- curve_plot(trap_sum, "n", "Traps per day", "Daily capture probability")
f2b <- curve_plot(day_sum, "days", "Trapping days", "Capture probability\n(one trap)")
f2c <- curve_plot(area_sum, "area_m2", "Waterbody area (m²)",
  paste0("Capture probability\n(", settings$n_days_std, " days; ", settings$n_traps_std, " traps)")) +
  scale_x_log10(labels = scales::label_number(big.mark = ",")) +
  geom_rug(data = tibble(area_m2 = areas_m2), aes(x = area_m2),
           inherit.aes = FALSE, alpha = .4)
shared_y_max <- max(trap_sum$p_upr, day_sum$p_upr)
if (shared_y_max == 0) shared_y_max <- 1
shared_y_breaks <- pretty(c(0, shared_y_max), n = 5)
f2a <- f2a + scale_y_continuous(limits = c(0, shared_y_max), breaks = shared_y_breaks,
                               expand = expansion(mult = c(0, .05)))
f2b <- f2b + scale_y_continuous(limits = c(0, shared_y_max), breaks = shared_y_breaks,
                               expand = expansion(mult = c(0, .05)))
# Draw contours only in panels where at least one requested level is reached.
contour_breaks <- c(.05, .5, .8, .95, .995)
contour_surface <- surface %>% group_by(pond_label) %>%
  filter(any(contour_breaks > min(p_med) & contour_breaks < max(p_med))) %>% ungroup()
contour_layer <- if (nrow(contour_surface)) geom_contour(
  data = contour_surface, breaks = contour_breaks,
  colour = "grey25", linewidth = .35) else NULL
f2d <- ggplot(surface, aes(days, n, z = p_med)) +
  geom_tile(aes(fill = p_med)) +
  contour_layer +
  facet_wrap(~pond_label, nrow = 1) +
  scale_fill_gradient(low = "white", high = "grey55", limits = c(0, 1), name = "Capture\nprobability") +
  labs(x = "Trapping days", y = "Fyke nets per day") + base_theme +
  theme(legend.position = "right", panel.grid = element_blank())
top_row <- (letter(f2a, "A") | letter(f2b, "B") | letter(f2c, "C")) +
  plot_layout(guides = "collect")
top_row <- top_row & guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) &
  theme(legend.position = "right", legend.direction = "vertical")
fig2 <- top_row / letter(f2d, "D")

save_fig(fig2, "Fig2_capture_probability_dynamics", 17, 9)
export(trap_sum, "Fig2_trap_predictions")
export(day_sum, "Fig2_day_predictions")
export(area_sum, "Fig2_area_predictions")
export(surface, "Fig2_fyke_surface")
