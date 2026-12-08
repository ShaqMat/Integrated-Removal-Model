#Figure S3 compares capture timing. Table S3 compares total and method-specific captures.

s3_prepare_figure <- function(check_csv, total_csv) {
  fail <- function(...) stop(..., call. = FALSE)
  read <- function(path) read.csv(path, stringsAsFactors = FALSE,
                                  check.names = FALSE, fileEncoding = 'UTF-8-BOM')
  key <- function(z) paste(z$dataset, z$site_name, z$year, z$season, sep = '\r')
  x <- read(check_csv)
  needed <- c('dataset', 'site_name', 'year', 'season', 'target', 'check', 'interval_end_day',
              'observed', 'expected_mean', 'predictive_l95', 'predictive_u95',
              'predictive_sd', 'standardized_residual', 'structural_zero', 'informative')
  if (length(setdiff(needed, names(x))))
    fail('Check CSV is missing: ', paste(setdiff(needed, names(x)), collapse = ', '))
  x <- x[!is.na(x$target) & x$target == 'conditional_timing',, drop = FALSE]
  if (!nrow(x)) fail('No conditional_timing rows in the check CSV.')
  for (nm in c('dataset', 'site_name'))
    if (anyNA(x[[nm]]) || any(!nzchar(trimws(x[[nm]])))) fail('Missing ', nm, ' in check CSV.')
  for (nm in c('structural_zero', 'informative')) {
    x[[nm]] <- as.logical(x[[nm]])
    if (anyNA(x[[nm]])) fail('Invalid TRUE/FALSE values in ', nm, '.')
  }
  for (nm in c('year', 'season', 'check', 'interval_end_day', 'observed', 'expected_mean',
              'predictive_l95', 'predictive_u95', 'predictive_sd'))
    if (!is.numeric(x[[nm]]) || any(!is.finite(x[[nm]]))) fail('Invalid numeric column: ', nm)
  if (any(x$observed < 0 | x$observed != floor(x$observed)) || any(x$expected_mean < 0) ||
     any(x$predictive_l95 < 0 | x$predictive_u95 < x$predictive_l95 | x$predictive_sd < 0))
    fail('Invalid counts, predictive limits, or predictive standard deviations.')
  if (!is.numeric(x$standardized_residual) && !all(is.na(x$standardized_residual)))
    fail('Invalid standardized_residual column.')
  x$key <- key(x)
  if (anyDuplicated(paste(x$key, x$check, sep = '\r'))) fail('Duplicate timing check rows.')

  totals <- read(total_csv)
  required <- c('dataset', 'site_name', 'year', 'season', 'target', 'checks', 'observed')
  if (length(setdiff(required, names(totals)))) fail('Seasonal-total CSV lacks required columns.')
  totals <- totals[!is.na(totals$target) & totals$target == 'unconditional_season_total',, drop = FALSE]
  totals$key <- key(totals)
  if (anyDuplicated(totals$key)) fail('Duplicate seasonal-total rows.')
  if (!setequal(unique(x$key), totals$key)) fail(
    'The check CSV and total CSV do not contain the same site-seasons. ',
    'Use the complete all-site CSVs from the same diagnostic run.')
  if (!is.numeric(totals$checks) || any(!is.finite(totals$checks)) ||
     any(totals$checks < 1 | totals$checks != floor(totals$checks))) fail(
       'Invalid seasonal check counts.')
  groups <- split(seq_len(nrow(x)), x$key)
  rank_rows <- lapply(groups, function(ii) {
    d <- x[ii,, drop = FALSE]
    d <- d[order(d$check),, drop = FALSE]
    total <- totals[match(d$key[1], totals$key),, drop = FALSE]
    label <- paste(d$site_name[1], d$year[1])
    if (nrow(d) != total$checks || !identical(as.numeric(d$check), as.numeric(seq_len(total$checks))))
      fail('Missing or inconsistent checks for ', label, '. Use the complete check CSV.')
    if (sum(d$observed) != total$observed) fail('Check and seasonal observations disagree for ', label,
      '.')
    if (any(diff(d$interval_end_day) <= 0)) fail('Check endpoints are not increasing for ', label, '.')
    if (abs(sum(d$expected_mean) - sum(d$observed)) > 1e-6 * max(1, sum(d$observed)))
      fail('Conditional timing means do not sum to the observed total for ', label, '.')
    if (nrow(d) < 2L || sum(d$observed) <= 0) return(NULL)
    # Deterministic exact matches carry no timing information. Impossible
    # observations at zero predictive variance are retained with infinite score.
    impossible <- d$predictive_sd == 0 & abs(d$observed - d$expected_mean) > 1e-10
    active <- d$informative & !d$structural_zero
    if (any(active & is.na(d$standardized_residual))) fail('Missing timing residual for ', label, '.')
    infinite <- any(impossible) || any(is.infinite(d$standardized_residual[active]))
    finite <- active & is.finite(d$standardized_residual)
    if (!infinite && !any(finite)) return(NULL)
    score <- if (infinite) Inf else sqrt(mean(d$standardized_residual[finite] ^ 2))
    data.frame(key = d$key[1], dataset = d$dataset[1], site = d$site_name[1], year = d$year[1],
      season = d$season[1], checks = nrow(d), informative_checks = sum(finite | impossible),
      observed_total = sum(d$observed), timing_RMS_standardized_residual = score,
      zero_variance_mismatch = any(impossible), stringsAsFactors = FALSE)
  })
  rank_rows <- Filter(Negate(is.null), rank_rows)
  if (!length(rank_rows)) fail('No informative timing comparisons.')
  ranks <- do.call(rbind, rank_rows)
  ranks <- ranks[order(-ranks$timing_RMS_standardized_residual,
                       ranks$site, ranks$year, ranks$dataset, ranks$season),, drop = FALSE]
  #Here I'm keeping the worst season at each site, then taking the four largest scores.
  site_id <- tolower(trimws(ranks$site))
  worst_by_site <- ranks[!duplicated(site_id),, drop = FALSE]
  if (nrow(worst_by_site) < 4L) fail(
    'Fewer than four distinct sites have informative timing comparisons. ',
    'Use the complete check CSV; sites are never duplicated to fill panels.')
  chosen <- head(worst_by_site, 4L)
  chosen$panel <- LETTERS[1:4]
  chosen$selection_rule <- paste('Worst season at each site by RMS standardized conditional-timing',
                                  'residual, then the four largest site-specific scores')
  list(checks = x, chosen = chosen, season_ranking = ranks, site_ranking = worst_by_site)
}

s3_write_figure <- function(prepared, output_dir) {
  x <- prepared$checks
  chosen <- prepared$chosen
  figure <- file.path(output_dir, 'Figure_S3.jpg')
  args <- list(filename = figure, width = 3600, height = 2500, units = 'px', res = 300,
               quality = 100, pointsize = 14, bg = 'white')
  if (capabilities('cairo')) args$type <- 'cairo'
  do.call(grDevices::jpeg, args)
  dev_id <- grDevices::dev.cur()
  on.exit(if (dev_id %in% grDevices::dev.list()) grDevices::dev.off(dev_id), add = TRUE)
  graphics::par(mfrow = c(2, 2), oma = c(0, 0, 0, 0))
  for (i in seq_len(4L)) {
    d <- x[x$key == chosen$key[i],, drop = FALSE]
    d <- d[order(d$check),, drop = FALSE]
    day <- d$interval_end_day
    ymax <- max(c(d$observed, d$expected_mean, d$predictive_u95), 1)
    par(mar = c(4, 4.2, 2.3, 1), mgp = c(2.55, .8, 0), tcl = -.25, las = 1, bty = 'o', family = 'sans',
      cex = 1)
    plot(day, d$expected_mean, type = 'n', ylim = c(0, ymax * 1.06),
         xlab = 'Model day at end of check interval', ylab = 'Captures in check interval', xaxt = 'n',
         main = paste0(LETTERS[i], '  ', chosen$site[i], ' ', chosen$year[i]), font.main = 2,
           cex.main = 1)
    ticks <- unique(round(pretty(range(day), n = 5)))
    ticks <- ticks[ticks >= min(day) & ticks <= max(day)]
    axis(1, at = ticks, labels = ticks)
    polygon(c(day, rev(day)), c(d$predictive_l95, rev(d$predictive_u95)), col = '#D6E8F3', border = NA)
    segments(day, d$predictive_l95, day, d$predictive_u95, col = '#5A9ABC', lwd = 1.5)
    lines(day, d$expected_mean, col = '#17668A', lwd = 1.8)
    points(day, d$expected_mean, pch = 1, cex = .55, col = '#17668A')
    points(day, d$observed, pch = 16, cex = .52, col = '#222222')
    legend('topright', legend = c('Observed', 'Expected mean', '95% pointwise predictive interval'),
           pch = c(16, 1, NA), lty = c(NA, 1, 1), col = c('#222222', '#17668A', '#5A9ABC'),
           bty = 'n', cex = .58, inset = .01)
  }
  grDevices::dev.off(dev_id)
  selection <- chosen
  selection$key <- NULL
  write.csv(selection, file.path(output_dir, 'Figure_S3_selection.csv'), row.names = FALSE, na = 'NA')
  invisible(figure)
}


s3_prepare_table <- function(total_csv, method_csv) {
  fail <- function(...) stop(..., call. = FALSE)
  read_input <- function(path, label) {
    if (!file.exists(path)) fail('Missing ', label, ': ', path)
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = 'UTF-8-BOM')
  }
  totals <- read_input(total_csv, 'seasonal-total CSV')
  methods <- read_input(method_csv, 'seasonal-method CSV')
  common <- c('dataset', 'site_name', 'year', 'season', 'target', 'observed', 'expected_mean',
              'predictive_median', 'predictive_l95', 'predictive_u95')
  required <- list(total = c(common, 'standardized_residual'), method = c(common, 'method'))
  for (kind in names(required)) {
    d <- if (kind == 'total') totals else methods
    missing <- setdiff(required[[kind]], names(d))
    if (length(missing)) fail('The ', kind, ' CSV is missing: ', paste(missing, collapse = ', '))
  }
  totals <- totals[!is.na(totals$target) & totals$target == 'unconditional_season_total',, drop = FALSE]
  methods <- methods[!is.na(methods$target) & methods$target == 'unconditional_method_total',,
    drop = FALSE]
  if (!nrow(totals) || !nrow(methods)) fail(
    'Required unconditional total/method summaries were not found.')
  key <- function(d) paste(d$dataset, d$site_name, d$year, d$season, sep = '\r')
  validate <- function(d, label) {
    for (nm in c('dataset', 'site_name')) if (anyNA(d[[nm]]) || any(!nzchar(trimws(d[[nm]]))))
      fail('Missing ', nm, ' in ', label, '.')
    for (nm in c('year', 'season', 'observed', 'expected_mean', 'predictive_median', 'predictive_l95',
      'predictive_u95'))
      if (!is.numeric(d[[nm]]) || any(!is.finite(d[[nm]]))) fail('Invalid numeric ', nm, ' in ', label,
        '.')
    if (any(d$observed < 0 | d$observed != floor(d$observed)) || any(d$expected_mean < 0) ||
       any(d$predictive_l95 < 0 | d$predictive_l95 > d$predictive_median |
         d$predictive_median > d$predictive_u95))
      fail('Invalid counts or predictive quantiles in ', label, '.')
  }
  validate(totals, 'season totals')
  validate(methods, 'method totals')
  totals$key <- key(totals)
  methods$key <- key(methods)
  if (anyDuplicated(totals$key)) fail('Duplicate unconditional seasonal totals.')
  method_names <- c('Minnow', 'Fyke', 'Basking', 'Hand')
  if (anyNA(methods$method) ||
    any(!methods$method %in% method_names)) fail('Unrecognized capture-method label.')
  if (anyDuplicated(paste(methods$key, methods$method, sep = '\r'))) fail(
    'Duplicate unconditional method totals.')
  if (!setequal(totals$key, methods$key)) fail(
    'The total and method CSVs cover different site-seasons; use outputs from the same run.')
  method_index <- lapply(method_names,
    function(m) match(paste(totals$key, m, sep = '\r'), paste(methods$key, methods$method, sep = '\r')))
  names(method_index) <- method_names
  if (any(vapply(method_index, anyNA, logical(1)))) fail(
    'A site-season lacks one of the four capture methods.')
  observed_sum <- Reduce('+', lapply(method_index, function(i) methods$observed[i]))
  mean_sum <- Reduce('+', lapply(method_index, function(i) methods$expected_mean[i]))
  if (any(observed_sum != totals$observed)) fail('Observed method counts do not sum to seasonal totals.')
  mean_error <- abs(mean_sum - totals$expected_mean)
  if (any(mean_error > 1e-7 * pmax(1, totals$expected_mean))) fail(
    'Expected method means do not sum to total means; use CSVs from the same run.')
  z <- suppressWarnings(as.numeric(totals$standardized_residual))
  if (any(!is.na(totals$standardized_residual) & is.na(z))) fail('Invalid standardized total residuals.')
  eligible <- which(!is.na(z))
  ranked <- eligible[order(-abs(z[eligible]), totals$dataset[eligible], totals$site_name[eligible],
    totals$year[eligible], totals$season[eligible])]
  #This table includes every season, including those where the predictive variance was zero.
  selected <- totals
  selected$total_discrepancy_rank <- NA_integer_
  selected$total_discrepancy_rank[ranked] <- seq_along(ranked)
  selected$absolute_standardized_residual <- abs(z)
  selected <- selected[order(selected$site_name, selected$year, selected$dataset, selected$season),,
    drop = FALSE]
  rownames(selected) <- NULL
  n <- nrow(selected)
  number <- function(v) vapply(v, function(a) {
    digits <- if (abs(a - round(a)) < 1e-8) 0L else 2L
    s <- formatC(a, format = 'f', digits = digits, big.mark = ',', decimal.mark = '.')
    if (digits) s <- sub('\\.?0+$', '', s)
    s
  }, character(1))
  prediction <- function(d) paste0(number(d$predictive_median), ' (', number(d$predictive_l95), '\u2013',
    number(d$predictive_u95), ')')
  outside <- function(d) d$observed < d$predictive_l95 | d$observed > d$predictive_u95
  display <- data.frame(Site = selected$site_name, Year = selected$year, check.names = FALSE,
    stringsAsFactors = FALSE)
  display[['Predicted total median (95% PI)']] <- prediction(selected)
  display[['Observed total']] <- selected$observed
  bold <- matrix(FALSE, nrow = n, ncol = 12)
  bold[, 4] <- outside(selected)
  raw_methods <- list()
  for (j in seq_along(method_names)) {
    m <- method_names[j]
    at <- match(paste(selected$key, m, sep = '\r'), paste(methods$key, methods$method, sep = '\r'))
    d <- methods[at,, drop = FALSE]
    display[[paste0('Predicted ', tolower(m), ' median (95% PI)')]] <- prediction(d)
    display[[paste0('Observed ', tolower(m))]] <- d$observed
    bold[, 4 + 2 * j] <- outside(d)
    raw_methods[[m]] <- d
  }
  caption <- paste0('Table S3. Predicted and observed captures for all ', n,
    ' site-seasons, ordered by site and year. Predicted counts are median (95% predictive interval).')
  notes <- paste('Predictions allow seasonal totals to vary.',
    'Method-specific marginal medians need not sum to the median total. Hand capture follows the fitted manual/other-removal category.')
  audit <- selected[, c('dataset', 'site_name', 'year', 'season', 'total_discrepancy_rank', 'observed',
    'expected_mean',
                      'predictive_median', 'predictive_l95', 'predictive_u95', 'standardized_residual',
                        'absolute_standardized_residual')]
  list(display = display, bold = bold, selected = selected, methods = raw_methods, selection = audit,
       caption = caption, notes = notes, total_site_seasons = nrow(totals),
       observed_totals_outside = sum(outside(totals)), selected_totals_outside = sum(outside(selected)),
       max_mean_reconciliation_error = max(mean_error), format_number = number)
}

s3_write_table <- function(prepared, output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir)) stop('Cannot create output folder: ', output_dir, call. = FALSE)
  csv_path <- file.path(output_dir, 'Table_S3.csv')
  audit_path <- file.path(output_dir, 'Table_S3_selection.csv')
  write_utf8_csv <- function(d, path) {
    con <- file(path, open = 'wt', encoding = 'UTF-8')
    on.exit(close(con), add = TRUE)
    cat('\ufeff', file = con)
    write.csv(d, con, row.names = FALSE, na = 'NA')
  }
  write_utf8_csv(prepared$display, csv_path)
  write_utf8_csv(prepared$selection, audit_path)
  invisible(list(csv = csv_path, selection = audit_path))
}
