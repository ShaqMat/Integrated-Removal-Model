#Figure S1. Run from the repository root with Rscript scripts/04_convergence.R.
#Here I'm keeping the three chains separate so that differences between chains
#show up in both the traces and the convergence statistics.
source("R/published_run.R")
chain_files <- published_run()$chain_files

needed <- c("coda", "MCMCvis", "posterior")
missing_packages <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install these packages first: ", paste(missing_packages, collapse = ", "))
}

# Edit this vector to change which parameters appear in the figure.
trace_parameters <- c(
  "a.pm", "a.pf", "a.pb", "a.ph", "a.ph.sp",
  "beta.m", "beta.f", "beta.b", "beta.h",
  "btr", "bAbait", "bAbask", "N.cjs",
  "alpha.visual", "beta.temp.visual", "sigma.visual", "a.visual.ref",
  "p.visual[1]", "p.visual[2]", "p.visual[3]",
  "lambda.rem[1]", "lambda.sp[1]", "lambda.sp[2]",
  "N.rem[1]", "N.sp[1]", "N.sp[16]"
)
expected_retained <- 37500L  # (250000 - 100000) / 4, per chain
convergence_dir <- file.path("outputs", "convergence")
dir.create(convergence_dir, recursive = TRUE, showWarnings = FALSE)

#This uses all 37,500 retained rows and keeps the monitored names with their samples.
read_complete_chain <- function(path) {
  samples <- as.matrix(readRDS(path)$samples)
  stopifnot(
    is.numeric(samples), nrow(samples) == expected_retained,
    !is.null(colnames(samples)), !anyDuplicated(colnames(samples))
  )
  samples
}

complete_chains <- lapply(chain_files, read_complete_chain)
available <- colnames(complete_chains[[1]])
if (!all(vapply(complete_chains, function(x) setequal(colnames(x), available), logical(1)))) {
  stop("Parameter names differ between chains.")
}
missing_parameters <- setdiff(trace_parameters, available)
if (length(missing_parameters)) {
  warning("Not monitored; omitted: ", paste(missing_parameters, collapse = ", "))
}
trace_parameters <- intersect(trace_parameters, available)
if (!length(trace_parameters)) stop("None of the requested parameters was monitored.")
trace_chains <- lapply(complete_chains, function(x) x[, trace_parameters, drop = FALSE])
if (!all(vapply(trace_chains, function(x) all(is.finite(x)), logical(1)))) {
  stop("Non-finite values found in the selected samples.")
}
mcmc_chains <- coda::mcmc.list(lapply(trace_chains, coda::mcmc))

# Let MCMCvis establish its parameter order, then use the same order for labels.
plot_chains <- MCMCvis::MCMCchains(
  mcmc_chains, params = trace_parameters,
  ISB = FALSE, exact = TRUE, mcmc.list = TRUE
)
plot_order <- colnames(plot_chains[[1]])

# Use the same modern diagnostics as the manuscript: rank-normalized split Rhat,
# bulk effective sample size, and tail effective sample size, using every draw.
trace_diagnostics <- as.data.frame(posterior::summarise_draws(
  posterior::as_draws_array(plot_chains), "rhat", "ess_bulk", "ess_tail"
))
trace_diagnostics <- trace_diagnostics[match(plot_order, trace_diagnostics$variable), ]
titles <- sprintf(
  "%s\nRhat %.3f | n.eff (bulk/tail) %.0f / %.0f",
  trace_diagnostics$variable, trace_diagnostics$rhat,
  trace_diagnostics$ess_bulk, trace_diagnostics$ess_tail
)
print(trace_diagnostics, row.names = FALSE, digits = 4)
write.csv(trace_diagnostics, file.path(convergence_dir, "convergence_diagnostics.csv"),
          row.names = FALSE)

# This function draws all retained samples, with separate trace and density
# curves for each chain, into a multipage PDF. Custom titles show the posterior
# diagnostics; MCMCvis's legacy coda diagnostics are therefore switched off.
write_convergence_pdf <- function() {
  output <- file.path(convergence_dir, "convergence_traces_and_densities.pdf")
  grDevices::pdf(output, width = 11, height = 10, onefile = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  MCMCvis::MCMCtrace(
    plot_chains, params = "all", ISB = FALSE, exact = TRUE,
    iter = expected_retained, type = "both", ind = TRUE,
    Rhat = FALSE, n.eff = FALSE,
    main_tr = titles, main_den = paste("Density:", plot_order),
    xlab_tr = "Retained draw after burn-in (thinning = 4)",
    sz_main_txt = 0.8, sz_ax_txt = 0.85, sz_tick_txt = 0.8,
    pdf = FALSE
  )
  invisible(output)
}
convergence_pdf <- write_convergence_pdf()
message("Saved ", normalizePath(convergence_pdf, winslash = "/"))

#Here I'm choosing one representative abundance, growth and entry parameter for
#the three groups in Figure S1. Each group also shows six capture or visual parameters.
capture <- c(
  "a.pm", "a.pf", "a.pb", "a.ph", "a.ph.sp", "btr"
)

area_recapture <- c(
  "bAbait", "bAbask",
  "beta.m", "beta.f", "beta.b", "beta.h"
)

visual <- c(
  "alpha.visual", "beta.temp.visual", "sigma.visual",
  "p.visual[1]", "p.visual[2]", "p.visual[3]"
)

missing_parameters <- setdiff(
  c(capture, area_recapture, visual), available
)
if (length(missing_parameters)) {
  stop("Missing parameters: ",
       paste(missing_parameters, collapse = ", "))
}

# Consider all abundances, growth rates and entries when choosing the worst.
N_candidates <- grep(
  "^N[.](cjs$|rem\\[|sp\\[)", available, value = TRUE
)
lambda_candidates <- grep(
  "^lambda[.](rem|sp)\\[", available, value = TRUE
)
entry_candidates <- grep(
  "^releases[.](rem|sp)\\[", available, value = TRUE
)

to_check <- unique(c(
  capture, area_recapture, visual,
  N_candidates, lambda_candidates, entry_candidates
))

# This function returns one parameter with iterations in rows and chains in columns.
draw_matrix <- function(parameter) {
  vapply(
    complete_chains,
    function(x) x[, parameter],
    numeric(expected_retained)
  )
}

# Calculate diagnostics using every retained draw.
diagnostics <- data.frame(
  parameter = to_check,
  t(vapply(to_check, function(p) {
    x <- draw_matrix(p)
    if (any(!is.finite(x))) stop("Non-finite draws for ", p)

    c(
      Rhat = posterior::rhat(x),
      n.eff = posterior::ess_bulk(x),
      ESS_tail = posterior::ess_tail(x)
    )
  }, numeric(3))),
  row.names = NULL
)

# Flag undefined diagnostics separately.
flagged <- with(
  diagnostics,
  !is.finite(Rhat) | !is.finite(n.eff) | !is.finite(ESS_tail)
)
if (any(flagged)) {
  print(diagnostics[flagged, ], row.names = FALSE)
  warning("Some diagnostics are undefined; inspect the rows printed above.")
}

# This function selects the highest finite Rhat within a parameter group.
# Lower bulk ESS breaks an exact tie.
worst_parameter <- function(candidates) {
  d <- diagnostics[match(candidates, diagnostics$parameter), ]
  d <- d[is.finite(d$Rhat), ]

  if (!nrow(d)) {
    stop("No finite Rhat available for one requested parameter group.")
  }

  d$parameter[order(-d$Rhat, d$n.eff, na.last = TRUE)[1]]
}

worst_N <- worst_parameter(N_candidates)
worst_lambda <- worst_parameter(lambda_candidates)
worst_entry <- worst_parameter(entry_candidates)

# Each PNG contains seven parameters.
plot_groups <- list(
  Capture_and_abundance = c(capture, worst_N),
  Area_recapture_and_growth = c(area_recapture, worst_lambda),
  Visual_and_entry = c(visual, worst_entry)
)

# Show which abundance, growth and entry parameters were selected.
print(
  diagnostics[
    match(c(worst_N, worst_lambda, worst_entry),
          diagnostics$parameter),
  ],
  row.names = FALSE
)

png_dir <- file.path(convergence_dir, "PNG")
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(
  diagnostics,
  file.path(png_dir, "diagnostics_checked.csv"),
  row.names = FALSE
)

# This function saves one PNG with traces, densities and red diagnostic labels.
save_trace_png <- function(parameters, filename) {
  png(
    filename,
    width = 11,
    height = 2.1 * length(parameters),
    units = "in",
    res = 300,
    pointsize = 11,
    bg = "white"
  )
  on.exit(dev.off(), add = TRUE)

  par(
    mfrow = c(length(parameters), 2),
    mar = c(2.8, 3.8, 1.8, 0.8),
    oma = c(0.4, 0, 0.4, 0),
    mgp = c(1.7, 0.5, 0),
    tcl = -0.2,
    cex = 1,
    cex.axis = 0.8,
    cex.lab = 0.85,
    cex.main = 1
  )

  cols <- c("#F8766D", "#00BA38", "#619CFF")

  for (j in seq_along(parameters)) {
    p <- parameters[j]
    x <- draw_matrix(p)
    d <- diagnostics[match(p, diagnostics$parameter), ]

    # Trace: show all retained draws separately for each chain.
    matplot(
      seq_len(nrow(x)), x,
      type = "l", lty = 1, lwd = 0.4,
      col = adjustcolor(cols, alpha.f = 0.65),
      main = paste("Trace -", p),
      xlab = "Retained draw",
      ylab = "Value"
    )

    if (j == 1L) {
      legend(
        "topright",
        legend = paste("Chain", 1:3),
        col = cols, lty = 1, lwd = 1,
        horiz = TRUE, bty = "n", cex = 0.75
      )
    }

    # Density: draw each chain separately.
    # A constant chain is represented by a vertical line.
    changing <- apply(x, 2, function(z) diff(range(z)) > 0)
    den <- lapply(which(changing), function(k) density(x[, k]))

    if (length(den)) {
      xr <- range(c(x, unlist(lapply(den, function(z) z$x))))
      ymax <- max(vapply(den, function(z) max(z$y), numeric(1)))

      plot(
        NA_real_, NA_real_,
        xlim = xr, ylim = c(0, ymax * 1.05),
        main = paste("Density -", p),
        xlab = "Parameter value", ylab = "Density"
      )

      for (k in seq_along(den)) {
        lines(
          den[[k]],
          col = cols[which(changing)[k]],
          lwd = 1
        )
      }
    } else {
      plot(
        NA_real_, NA_real_,
        xlim = range(x) + c(-0.5, 0.5),
        ylim = c(0, 1),
        main = paste("Density -", p),
        xlab = "Parameter value", ylab = "Density"
      )
    }

    for (k in which(!changing)) {
      abline(v = x[1, k], col = cols[k], lty = 2)
    }

    # Place Rhat and bulk effective sample size inside the density panel.
    legend(
      "topleft",
      legend = c(
        sprintf("Rhat: %.3f", d$Rhat),
        sprintf("n.eff (bulk): %.0f", d$n.eff)
      ),
      text.col = "red",
      bty = "n",
      cex = 0.85,
      inset = 0.01
    )
  }

  invisible(filename)
}

# Save exactly three PNG files.
for (j in seq_along(plot_groups)) {
  filename <- file.path(
    png_dir,
    sprintf("Convergence_%02d_%s.png", j, names(plot_groups)[j])
  )

  save_trace_png(plot_groups[[j]], filename)
  message("Saved ", normalizePath(filename, winslash = "/"))
}
