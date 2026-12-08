# Figure 4. Capture probability for the observed site-seasons ----

#here I'm using the effort actually recorded at each site and season.
# A day counts once if any passive trap or recorded hand effort was active.
splot <- seasons
stopifnot(all(is.finite(splot$waterbody_area_m2)), all(splot$waterbody_area_m2 > 0),
          all(is.finite(splot$trapping_days)), all(splot$trapping_days >= 0))
splot$display <- factor(splot$label, levels = unique(splot$label[order(splot$median)]))

fig4 <- ggplot(splot, aes(median, display)) +
  geom_errorbar(
    aes(xmin = l95, xmax = u95),
    orientation = "y",
    width = .18,
    linewidth = .35,
    colour = "grey55",
    alpha = .75
  ) +
  geom_point(
    aes(
      size = waterbody_area_m2,
      colour = trapping_days
    ),
    alpha = .9
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    labels = scales::label_number()
  ) +
  scale_size_continuous(
    name = "Waterbody area (m²)",
    breaks = unique(as.numeric(quantile(
      splot$waterbody_area_m2,
      probs = c(0, 0.5, 0.75, 1),
      na.rm = TRUE
    ))),
    labels = scales::label_comma(accuracy = 1),
    range = c(1.5, 8)
  ) +
  scale_colour_viridis_c(
    name = "Trapping days"
  ) +
  labs(
    x = "Seasonal capture probability",
    y = NULL
  ) +
  base_theme +
  theme(
    legend.position = "right",
    axis.text.y = element_text(size = 8)
  )

save_fig(fig4, "Fig4_site_season_probabilities", 10, max(6, .23 * nrow(splot) + 1.5))
# The final Figure 4 export used this status label. The earlier text table used "exploratory".
figure_4_values <- mutate(seasons, analysis_status = "requires scientific validation")
export(figure_4_values, "Fig4_site_season_probabilities")
