# Figure S2. Paired posterior predictive probabilities ----

# Replicates are generated from complete posterior rows after fitting because
# this compact model does not store thousands of replicated nodes in each chain.
ppc_result <- result_offline_ppc(post, inputs, n_draws = settings$n_ppc_draws,
                                  seed = settings$seed + 310L)
message('Offline PPCs use ', ppc_result$n_draws,
        ' complete posterior rows balanced across chains; no burn-in is removed again.')
ppc <- ppc_result$counts
ppc$p_B <- (ppc$greater + .5 * ppc$equal) / ppc$n
ppc_summary <- ppc %>%
  group_by(observed, replicated, dataset, component, level, label) %>%
  summarise(n = sum(n), p_B = (sum(greater) + .5 * sum(equal)) / sum(n),
            all_zero = all(all_zero), .groups = 'drop')

#here I'm keeping the checks with no information in the tables and omitting them from the plot.
site <- filter(ppc_summary, level == "Site")

site_informative <- filter(site, !all_zero)
message(sum(site$all_zero), " all-zero site discrepancy pairs omitted from this plot.")
ppc_sites <- if (!nrow(site_informative)) {
  ggplot() + annotate("text", x = 0, y = 0, label = "No informative site-level discrepancy pairs") + theme_void()
} else {
  ggplot(site_informative, aes(p_B, label)) +
    geom_vline(xintercept = .5, linetype = 2, colour = "grey50") +
    geom_point(size = 2) + facet_wrap(~component, nrow = 1) +
    scale_x_continuous(limits = c(0, 1)) +
    labs(x = "Paired posterior predictive probability", y = NULL) +
    base_theme + theme(axis.text.y = element_text(size = 8))
}

save_fig(ppc_sites, "FigS_PPC_sites", 12, max(5, .23 * length(unique(site$label)) + 1.5))

ppc_overall <- filter(ppc_summary, level == "Overall")

export(ppc, "PPC_by_chain")
export(ppc_result$draw_provenance, "PPC_draw_provenance")
export(ppc_summary, "PPC_probability_summary")
export(ppc_overall, "PPC_overall")
export(site, "PPC_sites")
