# Summarize saved replication-level RDS files, with no simulation reruns.
# Rscript summary_results.R --input=results --output=simulation_summary
# Smoke outputs are marked as validation output in every caption and figure.

summary_settings <- c("1trial_binary_main", "5trial_binary_main",
                      "1trial_continuous_add", "5trial_binary_small_add")
summary_titles <- c("Single trial, binary outcome", "Five trials, binary outcome",
                    "Single trial, continuous outcome", "Five small trials, binary outcome")
summary_methods <- c("CIMAgD", "IPD-POR", "IPD-GF", "Meta", "Meta-reg")

summary_read <- function(path, setting) {
  files <- list.files(path, pattern = "^scenario_[0-9]+[.]rds$", full.names = TRUE)
  if (!length(files)) return(NULL)
  saved <- lapply(files, readRDS)
  for (k in seq_along(saved)) {
    s <- saved[[k]]
    if (!isTRUE(s$schema_version %in% 1:3) || !identical(s$setting, setting))
      stop("Unexpected schema or setting in ", path)
    # Schema 1 (CIMAgD 0.1.0 runs) labelled the pseudo-outcome regression IPD-PO.
    if (identical(s$schema_version, 1L))
      saved[[k]]$results$method[s$results$method == "IPD-PO"] <- "IPD-POR"
    required <- c("setting", "scenario", "replication", "method", "truth", "estimate",
                  "se", "lower", "upper", "success", "error", "warning")
    if (!all(required %in% names(s$results))) stop("Incomplete replication data in ", path)
    if (!identical(s$scenario_table, saved[[1]]$scenario_table)) stop("Scenario specifications differ")
    if (!identical(s$package_versions, saved[[1]]$package_versions)) stop("Package versions differ")
    if (!identical(s$implementation_md5, saved[[1]]$implementation_md5)) stop("Simulation implementations differ")
  }
  d <- do.call(rbind, lapply(saved, `[[`, "results"))
  if (anyDuplicated(d[c("setting", "scenario", "replication", "method")])) stop("Duplicate replication records")
  expected <- summary_methods[if (startsWith(setting, "5trial")) 1:5 else 1:3]
  groups <- split(d, interaction(d$scenario, d$replication, drop = TRUE))
  if (any(!vapply(groups, function(x) setequal(x$method, expected), logical(1))))
    stop("Missing or unexpected method records")
  for (s in unique(d$scenario)) {
    truth <- unique(d$truth[d$scenario == s])
    if (length(truth) != 1L || !is.finite(truth)) stop("Inconsistent or nonfinite population truth")
  }
  list(data = d, scenarios = saved[[1]]$scenario_table, metadata = saved)
}

summary_metrics <- function(d) {
  groups <- split(d, interaction(d$scenario, d$method, drop = TRUE))
  result <- lapply(groups, function(g) {
    ok <- g$success & is.finite(g$estimate) & is.finite(g$se) & g$se >= 0 &
      is.finite(g$lower) & is.finite(g$upper)
    x <- g$estimate[ok]; err <- x - g$truth[ok]; n <- length(x)
    mean_or_na <- function(x) if (length(x)) mean(x) else NA_real_
    mcse <- function(x) if (length(x) > 1L) sd(x) / sqrt(length(x)) else NA_real_
    covered <- g$lower[ok] <= g$truth[ok] & g$upper[ok] >= g$truth[ok]
    coverage <- mean_or_na(covered)
    data.frame(setting = g$setting[1], scenario = g$scenario[1], method = g$method[1],
      truth = g$truth[1], attempted = nrow(g), successful = n, failed = nrow(g) - n,
      failure_rate = 1 - n / nrow(g), bias = mean_or_na(err),
      variance = if (n > 1L) var(x) else NA_real_,
      empirical_sd = if (n > 1L) sd(x) else NA_real_, mean_se = mean_or_na(g$se[ok]),
      coverage = coverage, coverage_all = sum(covered) / nrow(g),
      mse = mean_or_na(err^2), mae = mean_or_na(abs(err)),
      mcse_bias = mcse(err),
      mcse_variance = if (n > 2L) mcse((x - mean_or_na(x))^2) else NA_real_,
      mcse_coverage = if (n > 1L) sqrt(coverage * (1 - coverage) / n) else NA_real_,
      mcse_mse = mcse(err^2), mcse_mae = mcse(abs(err)))
  })
  ans <- do.call(rbind, result)
  ans <- ans[order(ans$scenario, match(ans$method, summary_methods)), ]
  rownames(ans) <- NULL
  ans
}

# Working control mean in the A.6.3 covariance reconstruction (schema >= 2):
# among successful CIMAgD fits, those with at least one trial on the common mean,
# the trial reconstructions that used it and (schema 3) the trial reconstructions
# whose working risks were projected onto infeasible bounds. NULL for schema 1.
summary_working_control <- function(d, trials) {
  if (!"n_common_control" %in% names(d)) return(NULL)
  x <- d[d$method == "CIMAgD" & d$success, ]
  if (!"n_infeasible_control" %in% names(x)) x$n_infeasible_control <- rep(NA_integer_, nrow(x))
  do.call(rbind, lapply(sort(unique(d$scenario)), function(s) {
    k <- x$n_common_control[x$scenario == s]
    data.frame(scenario = s, fits = length(k), fits_with_common = sum(k > 0L),
               trials_common = sum(k), trials = trials * length(k),
               trials_infeasible = sum(x$n_infeasible_control[x$scenario == s]))
  }))
}

# Fitted binary CATE outside [-1, 1] on the target sample (schema 3). CIMAgD 0.1.3
# returns these fits with a caution; earlier versions stopped them. Coverage is
# given separately for these fits and the other successful fits. NULL when not
# recorded (schema 1 or 2) or not applicable (continuous outcome).
summary_cate_range <- function(d) {
  if (!"cate_outside" %in% names(d)) return(NULL)
  x <- d[d$method == "CIMAgD" & d$success, ]
  if (all(is.na(x$cate_outside))) return(NULL)
  covered <- x$lower <= x$truth & x$upper >= x$truth
  rate <- function(v) if (length(v)) mean(v) else NA_real_
  do.call(rbind, lapply(sort(unique(d$scenario)), function(s) {
    i <- x$scenario == s
    out <- i & !is.na(x$cate_outside) & x$cate_outside > 0
    data.frame(scenario = s, fits = sum(i), fits_outside = sum(out),
               median_share_outside = if (any(out)) median(x$cate_outside[out]) else NA_real_,
               coverage_outside = rate(covered[out]), coverage_other = rate(covered[i & !out]))
  }))
}

summary_fmt <- function(x, percent = FALSE) {
  if (!is.finite(x)) return("--")
  if (percent) return(sprintf("%.1f", 100 * x))
  if (x != 0 && abs(x) < .0001) {
    bits <- strsplit(sprintf("%.2e", x), "e", fixed = TRUE)[[1]]
    return(paste0("$", bits[1], "\\times10^{", as.integer(bits[2]), "}$"))
  }
  sprintf("%.4f", x)
}

summary_table <- function(s, metrics, labels, caption, label, note = "") {
  methods <- summary_methods[summary_methods %in% s$method]
  k <- length(metrics)
  lines <- c("% Generated by summary_results.R; requires booktabs and graphicx.",
    "\\begin{table}[htbp]", "\\centering", "\\small",
    paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
    "\\resizebox{\\textwidth}{!}{%", paste0("\\begin{tabular}{r", paste(rep("r", k * length(methods)), collapse = ""), "}"),
    "\\toprule", paste0("Scenario & ", paste(paste0("\\multicolumn{", k, "}{c}{", methods, "}"), collapse = " & "), " \\\\"))
  lines <- c(lines, paste0(" & ", paste(rep(labels, length(methods)), collapse = " & "), " \\\\") , "\\midrule")
  for (i in sort(unique(s$scenario))) {
    vals <- unlist(lapply(methods, function(m) {
      row <- s[s$scenario == i & s$method == m, ]
      vapply(metrics, function(metric) {
        if (!nrow(row)) return("--")
        if (metric %in% c("successful", "failed", "attempted")) return(as.character(row[[metric]]))
        summary_fmt(row[[metric]], grepl("coverage|failure_rate", metric))
      }, "")
    }))
    lines <- c(lines, paste0(i, " & ", paste(vals, collapse = " & "), " \\\\"))
  }
  c(lines, "\\bottomrule", "\\end{tabular}%", "}",
    if (nzchar(note)) c("\\par\\smallskip", paste0("\\begin{minipage}{\\textwidth}\\footnotesize ", note, "\\end{minipage}")),
    "\\end{table}", "")
}

# ---------------------------------------------------------------------------
# Figure: bias, variance, MSE, and coverage stacked on one scenario axis (the
# layout of the CINMA figures, with a single comparison and 16 scenarios). The
# factor levels of every scenario are tabulated under the common axis.
# ---------------------------------------------------------------------------

# Display scales: bias x 10^3, variance and MSE x 10^4, coverage in percent.
summary_scale <- c(bias = 1e3, variance = 1e4, mse = 1e4, coverage = 100)
# Named Okabe-Ito colours keep each method identical in every panel and setting.
summary_palette <- c(CIMAgD = "#0072B2", `IPD-POR` = "#E69F00", `IPD-GF` = "#009E73",
                     Meta = "#CC79A7", `Meta-reg` = "#D55E00")
# Scenario factors, fastest-varying first, with plotmath row labels.
summary_factors <- c(N = "italic(N)", eta = "eta", beta = "beta", gamma = "gamma", theta = "theta")

# Methods whose smallest value exceeds ten times the largest value of every other
# method (Meta-reg variance and MSE in the five-trial settings).
summary_offscale <- function(value, method) {
  v <- lapply(split(value, method, drop = TRUE), function(x) x[is.finite(x)])
  v <- v[lengths(v) > 0L]
  if (length(v) < 2L) return(character())
  lo <- vapply(v, min, 0); hi <- vapply(v, max, 0)
  names(v)[vapply(seq_along(v), function(k) lo[k] > 10 * max(hi[-k]), logical(1))]
}

# Broken y-axis for bars: [0, lower] keeps 68% of the panel height, the empty range
# up to upper[1] shrinks to a 6% gap, and the off-scale values share the top 26%.
# The transform is monotone with 0 -> 0, so every bar still starts at zero.
summary_broken_axis <- function(value, off, heights = c(.68, .06, .26)) {
  lower <- 1.06 * max(value[!off], na.rm = TRUE)
  if (!is.finite(lower) || lower <= 0) return(NULL)
  hi <- range(value[off], na.rm = TRUE)
  span <- max(diff(hi), .1 * hi[2])
  top <- pretty(hi, n = 2)
  top <- min(top[top >= hi[2]])   # extend to a nearby round value so it can be labelled
  upper <- c(max(hi[1] - .15 * span, 2 * lower),
             if (top <= hi[2] + .25 * span) top else hi[2] + .04 * span)
  k <- heights / c(lower, upper[1] - lower, diff(upper))
  cut <- cumsum(heights)[1:2]
  fwd <- function(y) ifelse(y <= lower, y * k[1], ifelse(y < upper[1],
    cut[1] + (y - lower) * k[2], cut[2] + (y - upper[1]) * k[3]))
  inv <- function(z) ifelse(z <= cut[1], z / k[1], ifelse(z < cut[2],
    lower + (z - cut[1]) / k[2], upper[1] + (z - cut[2]) / k[3]))
  within <- function(b, r) b[b >= r[1] & b <= r[2]]
  b_up <- within(pretty(upper, n = 2), upper)
  if (length(b_up) < 2L) b_up <- within(pretty(upper, n = 4), upper)   # two labels give the scale
  breaks <- c(within(pretty(c(0, lower), n = 4), c(0, lower)), b_up)
  list(ggplot2::scale_y_continuous(transform = scales::new_transform("broken", fwd, inv),
         breaks = breaks, labels = function(x) ifelse(is.na(x), "", prettyNum(x, big.mark = ",")),
         limits = c(0, upper[2]), expand = ggplot2::expansion(mult = c(.03, .02))),
       # The white band cuts the bars that cross the break.
       ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = lower, ymax = upper[1],
                         fill = "white", colour = NA))
}

summary_plot <- function(s, scenarios, out, title, validation) {
  methods <- summary_methods[summary_methods %in% s$method]
  ids <- sort(unique(s$scenario))
  s$method <- factor(s$method, levels = methods)
  s$scenario <- factor(s$scenario, levels = ids)
  fill <- ggplot2::scale_fill_manual(values = summary_palette[methods], breaks = methods,
                                     name = NULL, drop = FALSE)
  x_axis <- ggplot2::scale_x_discrete(drop = FALSE, expand = ggplot2::expansion(add = .6))
  theme <- ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_blank(),
                   axis.title.y = ggplot2::element_text(size = 9),
                   legend.position = "bottom")
  # Hairlines between scenarios carry the common x-axis up through every panel.
  separators <- ggplot2::geom_vline(xintercept = seq_len(length(ids) - 1L) + .5,
                                    colour = "grey88", linewidth = .3)
  dodge <- .85   # bars and coverage points share these method offsets
  broken <- character()
  bars <- function(metric, label) {
    d <- data.frame(scenario = s$scenario, method = s$method,
                    value = s[[metric]] * summary_scale[[metric]])
    p <- ggplot2::ggplot(d, ggplot2::aes(x = scenario, y = value, fill = method)) + x_axis +
      separators + ggplot2::geom_hline(yintercept = 0, colour = "grey55", linewidth = .3) +
      ggplot2::geom_col(position = ggplot2::position_dodge2(preserve = "single", padding = .12),
                        width = dodge, na.rm = TRUE) +
      fill + ggplot2::labs(x = NULL, y = label) + theme
    off <- if (metric %in% c("variance", "mse")) summary_offscale(d$value, d$method) else character()
    if (length(off)) {
      broken <<- union(broken, off)
      p <- p + summary_broken_axis(d$value, d$method %in% off)
    }
    p
  }
  p_bias <- bars("bias", expression("Bias" %*% 10^3))
  p_var <- bars("variance", expression("Variance" %*% 10^4))
  p_mse <- bars("mse", expression("MSE" %*% 10^4))

  # Coverage: points with a white ring; the grey band is the 95% Monte Carlo range
  # of the coverage of an exact interval, 95 +/- 1.96 sqrt(0.95 x 0.05 / R), with R
  # the smallest number of successful fits behind any plotted coverage.
  R <- suppressWarnings(min(s$successful[is.finite(s$coverage)]))
  band <- if (is.finite(R) && R >= 50) 100 * 1.96 * sqrt(.95 * .05 / R) else NA_real_
  p_cov <- ggplot2::ggplot(s, ggplot2::aes(x = scenario, y = coverage * 100, fill = method)) + x_axis
  if (is.finite(band)) p_cov <- p_cov +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = 95 - band, ymax = 95 + band,
                      fill = "grey92", colour = NA)
  p_cov <- p_cov + separators +
    ggplot2::geom_hline(yintercept = 95, linetype = "dashed", colour = "grey35", linewidth = .4) +
    ggplot2::geom_point(position = ggplot2::position_dodge(width = dodge), shape = 21, size = 2.2,
                        colour = "white", stroke = .4, na.rm = TRUE, show.legend = FALSE) +
    fill + ggplot2::labs(x = NULL, y = "Coverage (%)") + theme

  # Common x-axis: scenario numbers, then the level of each factor that varies;
  # shaded cells mark the second level.
  big <- function(x) prettyNum(x, big.mark = ",")
  sc <- scenarios[match(ids, scenarios$scenario), ]
  varying <- names(summary_factors)[vapply(names(summary_factors), function(f)
    length(unique(stats::na.omit(sc[[f]]))) > 1L, logical(1))]
  rows <- c("scenario", varying)
  key <- do.call(rbind, lapply(rows, function(r) data.frame(
    scenario = factor(sc$scenario, levels = ids), row = r, label = big(sc[[r]]),
    face = if (r == "scenario") "bold" else "plain",
    shade = r != "scenario" & sc[[r]] == max(sc[[r]]), stringsAsFactors = FALSE)))
  p_key <- ggplot2::ggplot(key, ggplot2::aes(x = scenario, y = row)) + x_axis + separators +
    ggplot2::geom_tile(data = key[key$shade, ], fill = "grey90", width = .92, height = .82) +
    ggplot2::geom_text(ggplot2::aes(label = label, fontface = face), size = 8 / ggplot2::.pt,
                       colour = "grey15") +
    ggplot2::scale_y_discrete(limits = rev(rows),
      labels = parse(text = rev(c(scenario = "bold(Scenario)", summary_factors[varying])))) +
    ggplot2::labs(x = NULL, y = NULL) + ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8, hjust = 1,
                                                       margin = ggplot2::margin(r = 4)))

  # ASCII only: the pdf and postscript devices cannot draw every character in
  # every locale.
  reps <- paste(big(unique(range(s$attempted))), collapse = "-")
  caption <- paste(c(
    "Bias is multiplied by 1,000, and variance and MSE by 10,000.",
    if (all(s$successful == s$attempted)) paste0("All fits succeeded (", reps,
      " replications per method and scenario).") else paste0("Metrics use the successful fits (at least ",
      big(min(s$successful)), " of ", reps, " replications per method and scenario)."),
    if (length(broken)) paste0("The variance and MSE axes are broken; above the break, ",
      paste(broken, collapse = " and "), " values are drawn on a compressed scale."),
    if (is.finite(band)) paste0("The dashed line marks nominal 95% coverage; the grey band is 95% +/- ",
      sprintf("%.1f", band), " percentage points (Monte Carlo error with ", big(R), " successful fits)."),
    paste0("Shaded cells mark the second level of each factor",
      if (length(unique(sc$N)) == 1L) paste0("; N = ", big(sc$N[1]), " in every scenario"), ".")),
    collapse = " ")
  caption <- paste(strwrap(caption, width = 165), collapse = "\n")
  p <- patchwork::wrap_plots(p_bias, p_var, p_mse, p_cov, p_key, ncol = 1,
                             heights = c(1, 1, 1, 1, .11 * length(rows)), guides = "collect") +
    patchwork::plot_annotation(title = paste0(if (validation) "Validation run only: ", title),
      caption = caption,
      theme = ggplot2::theme(plot.title = ggplot2::element_text(size = 13),
                             plot.caption = ggplot2::element_text(size = 8, colour = "grey30",
                                                                  hjust = 0, lineheight = 1.15))) &
    ggplot2::theme(legend.position = "bottom")
  ggplot2::ggsave(file.path(out, "figure.pdf"), p, width = 10, height = 10, bg = "white")
  ggplot2::ggsave(file.path(out, "figure.png"), p, width = 10, height = 10, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(out, "figure.eps"), p, width = 10, height = 10, bg = "white")
  invisible(p)
}

summary_run <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (any(args %in% c("--help", "-h"))) {
    cat("Rscript summary_results.R --input=results --output=simulation_summary [--settings=all]\n")
    return(invisible(NULL))
  }
  options <- list(input = "results", output = "simulation_summary", settings = "all")
  for (a in args) {
    if (!grepl("^--(input|output|settings)=.+$", a)) stop("Unknown argument: ", a)
    key <- sub("^--([^=]+)=.*$", "\\1", a)
    options[[key]] <- sub("^--[^=]+=", "", a)
  }
  settings <- if (options$settings == "all") summary_settings else
    strsplit(options$settings, ",", fixed = TRUE)[[1]]
  if (any(!settings %in% summary_settings)) stop("Unknown setting")
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 for the figures")
  if (!requireNamespace("patchwork", quietly = TRUE)) stop("Install patchwork for the figure layout")
  processed <- 0L
  for (setting in settings) {
    loaded <- summary_read(file.path(options$input, setting), setting)
    if (is.null(loaded)) { message("No saved results for ", setting); next }
    s <- summary_metrics(loaded$data)
    out <- file.path(options$output, setting)
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    validation <- any(s$attempted < 1000L) || !setequal(unique(s$scenario), 1:16)
    title <- summary_titles[match(setting, summary_settings)]
    prefix <- if (validation) "Validation run only. " else ""
    note <- paste("Metrics use successful fits; failures are not replaced or resimulated.",
      "IPD-POR: pseudo-outcome regression; IPD-GF: g-formula.",
      "Dashes indicate undefined quantities (including variance with fewer than two successful fits).")
    groups <- list(bias_variance = list(c("bias", "variance"), c("Bias", "Variance")),
                   coverage = list("coverage", "Coverage (\\%)"),
                   fit_counts = list(c("successful", "attempted"), c("Success", "Attempted")),
                   mse_mae = list(c("mse", "mae"), c("MSE", "MAE")))
    captions <- c(bias_variance = "bias and variance", coverage = "coverage",
                  fit_counts = "successful and attempted fits", mse_mae = "MSE and MAE")
    for (name in names(groups)) {
      g <- groups[[name]]
      table_note <- note
      if (name == "coverage") {
        methods <- summary_methods[summary_methods %in% s$method]
        ranges <- vapply(methods, function(m) {
          values <- s$coverage[s$method == m & is.finite(s$coverage)]
          if (!length(values)) return(paste0(m, ": --"))
          paste0(m, ": ", summary_fmt(min(values), percent = TRUE), "--",
                 summary_fmt(max(values), percent = TRUE), "\\%")
        }, character(1))
        table_note <- paste("Coverage is computed among successful fits.",
          "IPD-POR: pseudo-outcome regression; IPD-GF: g-formula.",
          "Coverage ranges across scenarios (minimum--maximum):",
          paste0(paste(ranges, collapse = "; "), "."),
          "Dashes indicate undefined coverage; ranges use only scenarios with defined coverage.")
      }
      writeLines(summary_table(s, g[[1]], g[[2]], paste0(prefix, title, ": ",
        captions[[name]], "."), paste0("tab:", gsub("_", "-", setting), "-", name),
        table_note), file.path(out, paste0(name, ".tex")))
    }
    mcse_lines <- character()
    for (m in summary_methods[summary_methods %in% s$method]) mcse_lines <- c(mcse_lines,
      summary_table(s[s$method == m, ], c("mcse_bias", "mcse_variance", "mcse_coverage", "mcse_mse", "mcse_mae"),
        c("Bias", "Variance", "Coverage (pp)", "MSE", "MAE"),
        paste0(prefix, title, ": Monte Carlo standard errors for ", m, "."),
        paste0("tab:", gsub("_", "-", setting), "-mcse-", m),
        "Coverage MCSE is in percentage points; variance MCSE uses an empirical influence-function approximation and requires at least three successful fits."))
    writeLines(mcse_lines, file.path(out, "mcse.tex"))
    trials <- loaded$metadata[[1]]$parameters$M
    wc <- summary_working_control(loaded$data, trials)
    cr <- summary_cate_range(loaded$data)
    saveRDS(list(summary = s, scenarios = loaded$scenarios,
                parameters = lapply(loaded$metadata, `[[`, "parameters"),
                implementation_md5 = loaded$metadata[[1]]$implementation_md5,
                package_versions = loaded$metadata[[1]]$package_versions,
                working_control = wc, cate_range = cr),
            file.path(out, "summary.rds"))
    failures <- loaded$data[!loaded$data$success | nzchar(loaded$data$warning), ]
    saveRDS(failures, file.path(out, "fit_messages.rds"))
    pct <- function(x, digits = 1) ifelse(is.finite(x), sprintf(paste0("%.", digits, "f%%"), 100 * x), "--")
    infeasible <- !is.null(wc) && !anyNA(wc$trials_infeasible)
    wc_lines <- if (is.null(wc)) "Working control mean: not recorded (schema 1 results)." else c(
      paste0("Working control mean in the CIMAgD covariance reconstruction (successful fits",
             if (trials == 1L) "; a single trial always uses its trial-specific mean" else "", "):"),
      paste0("scenario | fits | fits with >= 1 trial on the common mean | trial reconstructions on the common mean",
             if (infeasible) " | trial reconstructions with infeasible risk bounds (projected)"),
      paste0(sprintf("%d | %d | %d | %d of %d (%.1f%%)", wc$scenario, wc$fits, wc$fits_with_common,
                     wc$trials_common, wc$trials, 100 * wc$trials_common / pmax(wc$trials, 1L)),
             if (infeasible) sprintf(" | %d", wc$trials_infeasible)), "")
    cr_lines <- if (is.null(cr)) c(paste("Fitted CIMAgD CATE outside [-1, 1]:",
      if (identical(loaded$metadata[[1]]$parameters$outcome, "continuous")) "not applicable (continuous outcome)." else
        "not recorded (results before schema 3)."), "") else c(
      paste("Fitted CIMAgD CATE outside [-1, 1] on the target sample (successful fits; CIMAgD 0.1.3",
            "returns these fits with a caution, earlier versions stopped them):"),
      paste("scenario | fits | fits with the CATE outside [-1, 1] | median share of target points outside",
            "| coverage of these fits | coverage of the other fits"),
      sprintf("%d | %d | %d | %s | %s | %s", cr$scenario, cr$fits, cr$fits_outside,
              pct(cr$median_share_outside, 2), pct(cr$coverage_outside), pct(cr$coverage_other)), "")
    writeLines(c(paste("Setting:", setting), paste("Validation only:", validation),
      paste("CIMAgD version:", loaded$metadata[[1]]$package_versions[["CIMAgD"]]),
      paste("Replications per method/scenario:", paste(range(s$attempted), collapse = "--")),
      paste("Failed fits:", sum(s$failed)),
      paste("Successful fits with warnings:", sum(loaded$data$success & nzchar(loaded$data$warning))),
      "", wc_lines, cr_lines,
      if (!nrow(failures)) "No fitting errors or warnings." else
        apply(failures[, c("scenario", "replication", "method", "error", "warning")], 1, paste, collapse = " | ")),
      file.path(out, "fit_messages.txt"))
    summary_plot(s, loaded$scenarios, out, title, validation)
    message("Saved LaTeX tables, figures, summaries, and fitting messages: ", out)
    processed <- processed + 1L
  }
  if (!processed) stop("No scenario RDS files found; specify the simulation output root with --input.")
  invisible(processed)
}

if (sys.nframe() == 0L) summary_run()
