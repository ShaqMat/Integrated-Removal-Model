#This ranks sites using the largest of their count, timing and method discrepancies.
rank_sites <- function(checks, top_sites, typical_sites) {
  keep <- checks[checks$target %in% c('unconditional_check', 'conditional_timing',
    'conditional_method_cell'),]
  group <- interaction(keep$dataset, keep$site_name, keep$target, drop = TRUE)
  bytarget <- do.call(rbind, lapply(split(keep, group), function(d) {
    valid <- !is.na(d$standardized_residual)
    r <- d$standardized_residual[valid]
    data.frame(dataset = d$dataset[1], site_name = d$site_name[1], target = d$target[1], cells = nrow(d),
      informative_cells = sum(d$informative), raw_RMSE = sqrt(mean(d$observed_minus_expected ^ 2)),
      standardized_RMS = if (length(r)) sqrt(mean(r ^ 2)) else NA_real_,
      max_absolute_standardized_residual = if (length(r)) max(abs(r)) else NA_real_,
      fraction_outside_pointwise_95 = if (any(d$informative)) mean(
        d$outside_pointwise_95[d$informative]) else NA_real_)
  }))
  overall <- do.call(rbind,
    lapply(split(bytarget, interaction(bytarget$dataset, bytarget$site_name, drop = TRUE)), function(d) {
    v <- d$standardized_RMS
    data.frame(dataset = d$dataset[1], site_name = d$site_name[1],
      descriptive_score = if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE))
  }))
  overall <- overall[order(-overall$descriptive_score, overall$dataset, overall$site_name,
    na.last = TRUE),]
  rownames(overall) <- NULL
  overall$descriptive_rank <- seq_len(nrow(overall))
  overall$plot_selection <- 'not selected'
  valid <- which(!is.na(overall$descriptive_score))
  n <- length(valid)
  if (n) {
    extreme <- head(valid, min(top_sites, n))
    overall$plot_selection[extreme] <- 'largest descriptive discrepancy'
    remain <- setdiff(valid, extreme)
    typical <- head(remain[order(abs(match(remain, valid) - (n + 1) / 2), remain)], typical_sites)
    overall$plot_selection[typical] <- 'middle-ranked comparison site'
  }
  list(overall = overall, by_target = bytarget)
}

axis_limits <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(0, 1))
  range <- range(c(0, x))
  if (diff(range) == 0) range <- range + c(-.5, .5)
  range
}
plot_check_panel <- function(d, title) {
  d <- d[order(d$check),]
  x <- d$interval_end_day
  xr <- range(x)
  if (diff(xr) == 0) xr <- xr + c(-.5, .5)
  yr <- axis_limits(c(d$observed, d$expected_mean, d$predictive_u95))
  plot(x, d$expected_mean, type = 'n', ylim = yr, xlim = xr, xlab = 'Model day at end of check interval',
    ylab = 'Captures in check interval', main = title)
  if (length(x) > 1) polygon(c(x, rev(x)), c(d$predictive_l95, rev(d$predictive_u95)), col = '#D7E9F3',
    border = NA)
  segments(x, d$predictive_l95, x, d$predictive_u95, col = '#5A9ABC', lwd = 2)
  lines(x, d$expected_mean, col = '#17668A', lwd = 2)
  points(x, d$expected_mean, pch = 1, col = '#17668A')
  points(x, d$observed, pch = 16)
  legend('topright', c('Observed', 'Expected mean', '95% pointwise predictive interval'),
    pch = c(16, 1, NA),
    lty = c(NA, 1, 1), col = c('black', '#17668A', '#5A9ABC'), bty = 'n', cex = .65)
}
plot_method_panel <- function(d, title) {
  methods <- c('Minnow', 'Fyke', 'Basking', 'Hand')
  d <- d[match(methods, d$method),]
  at <- barplot(rbind(d$observed, d$expected_mean), beside = TRUE, names.arg = methods,
    col = c('#444444', '#58A1C4'),
    ylim = axis_limits(c(d$observed, d$expected_mean, d$predictive_u95)), ylab = 'Season captures',
      main = title)
  good <- d$predictive_u95 > d$predictive_l95
  if (any(good)) arrows(at[2, good], d$predictive_l95[good], at[2, good], d$predictive_u95[good],
    angle = 90, code = 3, length = .035, col = '#17668A')
  legend('topright', c('Observed', 'Expected mean + predictive interval'),
    fill = c('#444444', '#58A1C4'), bty = 'n', cex = .68)
}
#Each page shows the same site and season so that I can compare the two ways of conditioning the checks.
plot_fit_checks <- function(result, ranking, outdir, partial, file_prefix = 'selected_sites') {
  selected <- ranking$overall[ranking$overall$plot_selection != 'not selected',]
  if (!nrow(selected)) return(invisible(NULL))
  label <- if (partial) 'PARTIAL/INCOMPLETE CHAIN SET: descriptive diagnostic only' else 'In-sample diagnostic; convergence is not assessed here'
  pdf(file.path(outdir, paste0(file_prefix, '_expected_vs_observed.pdf')), width = 11, height = 8.5,
    onefile = TRUE)
  tryCatch({
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(2.8, 0, 3, 0))
    for (i in seq_len(nrow(selected))) {
      site <- selected[i,]
      rows <- result$checks$dataset == site$dataset & result$checks$site_name == site$site_name
      for (season in unique(result$checks$season[rows])) {
        d <- result$checks[rows & result$checks$season == season,]
        m <- result$methods[result$methods$dataset == site$dataset &
          result$methods$site_name == site$site_name & result$methods$season == season,]
        plot_check_panel(d[d$target == 'unconditional_check',],
          'A. Counts: sampled N and capture probabilities')
        plot_check_panel(d[d$target == 'conditional_timing',],
          'B. Timing: observed season total held fixed')
        plot_method_panel(m[m$target == 'unconditional_method_total',],
          'C. Methods: total catch allowed to vary')
        plot_method_panel(m[m$target == 'conditional_method_total',],
          'D. Methods: observed check totals held fixed')
        mtext(paste(site$site_name, d$year[1], '-', site$plot_selection), outer = TRUE, line = 1,
          font = 2)
        mtext(paste(label, '\nBands/whiskers are pointwise, not simultaneous. Multi-day totals remain check-interval totals.'), outer = TRUE, side = 1, line = .5, cex = .7)
      }
    }
  }, finally = dev.off())
  pdf(file.path(outdir, paste0(file_prefix, '_residuals.pdf')), width = 11, height = 8.5, onefile = TRUE)
  tryCatch({
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(2.8, 0, 3, 0))
    colors <- c('#17668A', '#D47A1F', '#379148', '#9A5DA5')
    for (i in seq_len(nrow(selected))) {
      site <- selected[i,]
      rows <- result$checks$dataset == site$dataset & result$checks$site_name == site$site_name
      for (season in unique(result$checks$season[rows])) {
        d <- result$checks[rows & result$checks$season == season,]
        for (target in c('unconditional_check', 'conditional_timing')) {
          z <- d[d$target == target,]
          plot(z$interval_end_day, z$observed_minus_expected, type = 'b', pch = 16,
            ylim = axis_limits(z$observed_minus_expected), xlab = 'Model day at check interval end',
              ylab = 'Observed minus expected',
            main = if (target == 'unconditional_check') 'A. Count residuals' else 'B. Timing residuals')
            abline(h = 0, col = 'gray60')
        }
        z <- d[d$target == 'conditional_method_cell',]
        for (metric in c('observed_minus_expected', 'standardized_residual')) {
          plot(range(z$interval_end_day), axis_limits(z[[metric]]), type = 'n',
            xlab = 'Model day at check interval end',
            ylab = if (metric == 'standardized_residual') '(Observed - expected) / predictive SD' else 'Observed minus expected',
            main = if (metric == 'standardized_residual') 'D. Scaled method-allocation residuals' else 'C. Method-allocation residuals')
          abline(h = 0, col = 'gray60')
          for (m in seq_along(colors)) {
            a <- z[z$method == c('Minnow', 'Fyke', 'Basking', 'Hand')[m],]
            a <- a[order(a$check),]
            points(a$interval_end_day, replace(a[[metric]], !is.finite(a[[metric]]), NA_real_),
              type = 'b', pch = m, col = colors[m])
          }
          legend('topright', c('Minnow', 'Fyke', 'Basking', 'Hand'), col = colors, pch = 1:4, lty = 1,
            bty = 'n', cex = .7)
        }
        mtext(paste(site$site_name, d$year[1], '-', site$plot_selection), outer = TRUE, line = 1,
          font = 2)
        mtext(paste(label, '\nScaled residuals are descriptive, not z tests; zero-variance/infinite cases are recorded in CSV.'), outer = TRUE, side = 1, line = .5, cex = .7)
      }
    }
  }, finally = dev.off())
}
