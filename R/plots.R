# Replicate-Experiment plots -------------------------------------------------
#
# Ported from the mdplot, mrplot and r1r2plot functions in
# Replicate-Experiment/R/fun_msx.R.

check_plot_inputs <- function(data, stats, data_cols, stats_cols) {
  missing_data <- setdiff(data_cols, names(data))
  missing_stats <- setdiff(stats_cols, names(stats))
  if (length(missing_data) > 0 || length(missing_stats) > 0) {
    stop(
      "Missing column(s): ",
      paste(c(missing_data, missing_stats), collapse = ", "),
      ". Use the `Data` and `Stats` elements returned by repexp_efficacy() ",
      "or repexp_potency().",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Mean-difference plot for efficacy data
#'
#' Draws a Bland-Altman style plot of the difference between runs against
#' their mean, with the mean difference, the difference limits and the
#' limits of agreement. Points outside the limits of agreement are drawn as
#' open circles and labelled with their sample ID; other points are open
#' squares.
#'
#' @param data The `Data` element returned by [repexp_efficacy()].
#' @param stats The `Stats` element returned by [repexp_efficacy()].
#' @return A ggplot object.
#' @export
#' @examples
#' set.seed(1)
#' res <- repexp_efficacy(sim_msd(32, msd = 20))
#' plot_mean_difference(res$Data, res$Stats)
plot_mean_difference <- function(data, stats) {
  check_plot_inputs(
    data, stats,
    c("Mean", "Difference", "Outlier", "Label"),
    c("MSD", "MeanDiff", "UDL", "LDL", "ULA", "LLA")
  )
  msd_label <- paste("MSD =", signif(stats[["MSD"]], digits = 3))

  ggplot2::ggplot(
    data,
    ggplot2::aes(x = .data$Mean, y = .data$Difference)
  ) +
    ggplot2::geom_point(shape = as.numeric(data[["Outlier"]]), size = 3) +
    ggrepel::geom_text_repel(
      ggplot2::aes(label = .data$Label),
      na.rm = TRUE, hjust = -.5
    ) +
    ggplot2::geom_hline(
      yintercept = stats[["MeanDiff"]], color = "mediumblue"
    ) +
    ggplot2::geom_hline(yintercept = 0, color = "black") +
    limit_line(stats[["UDL"]], "Upper Difference Limit", "mediumblue",
               "dashed", x = 1, vjust = -0.3) +
    limit_line(stats[["LDL"]], "Lower Difference Limit", "mediumblue",
               "dashed", x = 1, vjust = 1) +
    limit_line(stats[["ULA"]], "Upper Limit of Agreement", "#D55E00",
               "dotdash", x = 1, vjust = -0.3) +
    limit_line(stats[["LLA"]], "Lower Limit of Agreement", "#D55E00",
               "dotdash", x = 1, vjust = 1) +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "Efficacy Difference vs Mean",
      subtitle = msd_label,
      x = "Mean Efficacy", y = "Difference"
    )
}

#' Ratio versus geometric mean plot for potency data
#'
#' Draws the ratio between runs against their geometric mean on log10 axes,
#' with the mean ratio, the ratio limits and the limits of agreement. Points
#' outside the limits of agreement are drawn as open circles and labelled
#' with their sample ID; other points are open squares.
#'
#' @param data The `Data` element returned by [repexp_potency()].
#' @param stats The `Stats` element returned by [repexp_potency()].
#' @return A ggplot object.
#' @export
#' @examples
#' set.seed(1)
#' res <- repexp_potency(sim_msr(32, msr = 3))
#' plot_mean_ratio(res$Data, res$Stats)
plot_mean_ratio <- function(data, stats) {
  check_plot_inputs(
    data, stats,
    c("GeometricMean", "Ratio", "Outlier", "Label"),
    c("MSR", "MeanRatio", "URL", "LRL", "ULA", "LLA")
  )
  msr_label <- paste("MSR =", signif(stats[["MSR"]], 3))
  # Text labels sit half a log unit left of the largest geometric mean. As in
  # the source code, the label positions are given on the log10 scale.
  x_lab <- log10(max(data[["GeometricMean"]])) - 0.5

  ggplot2::ggplot(
    data,
    ggplot2::aes(x = .data$GeometricMean, y = .data$Ratio)
  ) +
    ggplot2::geom_point(shape = as.numeric(data[["Outlier"]]), size = 3) +
    ggrepel::geom_text_repel(ggplot2::aes(label = .data$Label), na.rm = TRUE) +
    ggplot2::geom_hline(
      yintercept = stats[["MeanRatio"]], color = "mediumblue"
    ) +
    ggplot2::geom_text(
      x = x_lab, y = log10(stats[["MeanRatio"]]), label = "Mean Ratio",
      color = "mediumblue", vjust = 1
    ) +
    ggplot2::geom_hline(yintercept = 1, color = "black") +
    limit_line(stats[["URL"]], "Upper Ratio Limit", "mediumblue", "dashed",
               x = x_lab, vjust = -0.3, y_text = log10(stats[["URL"]])) +
    limit_line(stats[["LRL"]], "Lower Ratio Limit", "mediumblue", "dashed",
               x = x_lab, vjust = 1, y_text = log10(stats[["LRL"]])) +
    limit_line(stats[["ULA"]], "Upper Limit of Agreement", "#D55E00",
               "dotdash", x = x_lab, vjust = -0.3,
               y_text = log10(stats[["ULA"]])) +
    limit_line(stats[["LLA"]], "Lower Limit of Agreement", "#D55E00",
               "dotdash", x = x_lab, vjust = 1,
               y_text = log10(stats[["LLA"]])) +
    ggplot2::theme_minimal() +
    ggplot2::scale_x_continuous(trans = "log10") +
    ggplot2::scale_y_continuous(trans = "log10") +
    ggplot2::labs(
      title = "Potency Ratio vs Geometric Mean",
      subtitle = msr_label,
      x = "Geometric Mean Potency", y = "Ratio"
    )
}

#' Run-versus-run correlation plot
#'
#' Plots `Exp1` against `Exp2` with a linear fit (dashed, with its confidence
#' band) and the line of identity, and shows the Spearman correlation in the
#' subtitle. Outliers are labelled with their sample ID.
#'
#' [repexp_potency()] adds log10 axes to this plot for potency data.
#'
#' @param data The `Data` element returned by [repexp_efficacy()] or
#'   [repexp_potency()].
#' @param stats The `Stats` element returned by the same function.
#' @return A ggplot object.
#' @export
#' @examples
#' set.seed(1)
#' res <- repexp_efficacy(sim_msd(32, msd = 20))
#' plot_correlation(res$Data, res$Stats)
plot_correlation <- function(data, stats) {
  check_plot_inputs(data, stats, c("Exp1", "Exp2", "Label"), "r")

  ggplot2::ggplot(data, ggplot2::aes(x = .data$Exp2, y = .data$Exp1)) +
    ggplot2::geom_point() +
    ggrepel::geom_text_repel(
      ggplot2::aes(label = .data$Label),
      na.rm = TRUE, hjust = -.5
    ) +
    ggplot2::geom_smooth(
      method = "lm", formula = y ~ x, se = TRUE,
      linetype = "dashed", linewidth = 2
    ) +
    ggplot2::geom_abline(slope = 1) +
    ggplot2::labs(
      title = "Correlation Exp1 vs Exp2",
      subtitle = paste("r =", signif(stats[["r"]], 3)),
      x = "Exp2",
      y = "Exp1"
    ) +
    ggplot2::theme_minimal()
}

# A horizontal reference line with a text label.
limit_line <- function(y, label, color, linetype, x, vjust, y_text = y) {
  list(
    ggplot2::geom_hline(yintercept = y, color = color, linetype = linetype),
    ggplot2::geom_text(
      x = x, y = y_text, label = label, color = color, vjust = vjust
    )
  )
}
