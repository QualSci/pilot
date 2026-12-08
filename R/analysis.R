# Replicate-Experiment analysis ----------------------------------------------
#
# Ported from the repexp.stats, repexp.efficacy and repexp.potency functions
# in Replicate-Experiment/R/fun_msx.R.

check_repexp_data <- function(df, positive = FALSE) {
  if (!is.data.frame(df)) {
    stop("`df` must be a data frame.", call. = FALSE)
  }
  missing <- setdiff(c("Sample", "Exp1", "Exp2"), names(df))
  if (length(missing) > 0) {
    stop(
      "`df` is missing required column(s): ",
      paste(missing, collapse = ", "), ".",
      call. = FALSE
    )
  }
  if (!is.numeric(df[["Exp1"]]) || !is.numeric(df[["Exp2"]])) {
    stop("`Exp1` and `Exp2` must be numeric.", call. = FALSE)
  }
  if (nrow(df) < 3) {
    stop("`df` needs at least 3 samples.", call. = FALSE)
  }
  if (anyNA(df[["Exp1"]]) || anyNA(df[["Exp2"]])) {
    stop("`Exp1` and `Exp2` must not contain missing values.", call. = FALSE)
  }
  if (positive && (any(df[["Exp1"]] <= 0) || any(df[["Exp2"]] <= 0))) {
    stop(
      "Potency values in `Exp1` and `Exp2` must all be greater than 0.",
      call. = FALSE
    )
  }
  invisible(df)
}

# The source functions add the optional toExclude and asControl columns, with
# a message, when the input does not have them.
add_optional_columns <- function(df) {
  for (col in c("toExclude", "asControl")) {
    if (!(col %in% names(df))) {
      message("Note: ", col, " column not found. Adding to DataFrame.")
      df[[col]] <- NA
    }
  }
  df
}

#' Replicate-Experiment summary statistics
#'
#' Computes the summary statistics of a Replicate-Experiment from the
#' differences between two runs. For potency data, pass log10 values: the
#' results are then on the log10 scale. Most users want [repexp_efficacy()]
#' or [repexp_potency()], which call this function and return the results on
#' the reporting scale.
#'
#' With \eqn{d} the differences `Exp1 - Exp2`, \eqn{n} samples and
#' \eqn{t = t_{0.975, n-1}}:
#'
#' * `MeanDiff` is \eqn{\bar{d}}.
#' * `MSD`, the minimum significant difference, is \eqn{2\,sd(d)}.
#' * `LDL` and `UDL`, the lower and upper difference limits, form the 95%
#'   confidence interval for the mean difference,
#'   \eqn{\bar{d} \pm t\,sd(d)/\sqrt{n}}.
#' * `LLA` and `ULA`, the lower and upper limits of agreement, are
#'   \eqn{\bar{d} \pm 2\,sd(d)}.
#' * `r` is the Spearman rank correlation between `Exp1` and `Exp2`.
#'
#' @param df A data frame with numeric columns `Exp1`, `Exp2` and
#'   `Difference` (`Exp1 - Exp2`).
#' @return A one-row tibble with columns `n`, `MeanDiff`, `MSD`, `LDL`, `UDL`,
#'   `LLA`, `ULA` and `r`, unrounded.
#' @references Iversen PW, Beck B, Chen YF, et al. (2012). HTS Assay
#'   Validation. In: Markossian S, et al., editors. *Assay Guidance Manual*.
#'   Bethesda (MD): Eli Lilly & Company and the National Center for Advancing
#'   Translational Sciences. <https://www.ncbi.nlm.nih.gov/books/NBK83783/>
#' @export
#' @examples
#' set.seed(1)
#' eff <- sim_msd(32, msd = 20)
#' eff$Difference <- eff$Exp1 - eff$Exp2
#' repexp_stats(eff)
repexp_stats <- function(df) {
  if (!all(c("Exp1", "Exp2", "Difference") %in% names(df))) {
    stop(
      "`df` must have columns `Exp1`, `Exp2` and `Difference`.",
      call. = FALSE
    )
  }
  d <- df[["Difference"]]
  n <- length(d)
  t <- stats::qt(0.975, n - 1)
  mean_diff <- mean(d)
  std_dev <- stats::sd(d)

  tibble::tibble(
    n = n,
    MeanDiff = mean_diff,
    MSD = 2 * std_dev,
    LDL = mean_diff - (t * std_dev / sqrt(n)),
    UDL = mean_diff + (t * std_dev / sqrt(n)),
    LLA = mean_diff - (2 * std_dev),
    ULA = mean_diff + (2 * std_dev),
    r = stats::cor(df[["Exp1"]], df[["Exp2"]], method = "spearman")
  )
}

#' Analyse an efficacy Replicate-Experiment
#'
#' Analyses efficacy results (for example percent activity) from a sample set
#' tested in two independent runs. Computes the differences between runs, the
#' summary statistics from [repexp_stats()], the MSD expected when each
#' sample is tested 1 to 6 times, and flags sample pairs whose difference lies
#' outside the limits of agreement.
#'
#' @param df A data frame with one row per sample and columns `Sample` (the
#'   sample ID), `Exp1` and `Exp2` (the results from the two runs). Optional
#'   logical columns `toExclude` and `asControl` mark samples to show as
#'   excluded or as controls; if they are missing they are added as `NA`,
#'   with a message.
#' @return A list with elements:
#'   * `Data`: the input with columns `Mean`, `Difference`, `Outlier`
#'     (outside the limits of agreement), `Label` (the sample ID for outliers,
#'     otherwise `NA`) and `Class` (`"Excluded"`, `"Control"`, `"Outlier"` or
#'     `NA`) added, values rounded to 3 significant digits.
#'   * `Stats`: the one-row summary from [repexp_stats()], rounded to 3
#'     significant digits.
#'   * `MSx_Tbl`: a one-row tibble of the MSD for the mean of N = 1 to 6
#'     replicate tests, \eqn{MSD / \sqrt{N}}.
#'   * `MDPlot`: the mean-difference plot, see [plot_mean_difference()].
#'   * `CorrPlot`: the run-versus-run plot, see [plot_correlation()].
#' @seealso [repexp_potency()] for potency data, [repexp_save()] to write the
#'   results to files.
#' @export
#' @examples
#' set.seed(1)
#' eff <- sim_msd(32, msd = 20)
#' res <- repexp_efficacy(eff)
#' res$Stats
#' res$MSx_Tbl
repexp_efficacy <- function(df) {
  check_repexp_data(df)

  data <- dplyr::mutate(
    df,
    Mean = (.data$Exp1 + .data$Exp2) / 2,
    Difference = .data$Exp1 - .data$Exp2
  )

  stats <- repexp_stats(data)
  stats <- dplyr::mutate(
    stats,
    dplyr::across(
      c("MeanDiff", "MSD", "LDL", "UDL", "LLA", "ULA", "r"),
      function(x) signif(x, digits = 3)
    )
  )

  msx_tbl <- msx_table(stats[["MSD"]], potency = FALSE)

  data <- add_optional_columns(data)
  data <- flag_outliers(data, stats, outlier_class = "Outlier")
  data <- dplyr::mutate(
    data,
    dplyr::across(
      c("Exp1", "Exp2", "Mean", "Difference"),
      function(x) signif(x, digits = 3)
    )
  )

  list(
    Data = data,
    Stats = stats,
    MSx_Tbl = msx_tbl,
    MDPlot = plot_mean_difference(data, stats),
    CorrPlot = plot_correlation(data, stats)
  )
}

#' Analyse a potency Replicate-Experiment
#'
#' Analyses potency results (for example IC50 or EC50 values on the linear
#' scale) from a sample set tested in two independent runs. Potencies are
#' log-normal, so the analysis is done on log10 values and the results are
#' converted back: differences become ratios, the MSD becomes the minimum
#' significant ratio (MSR), and the arithmetic mean becomes the geometric
#' mean.
#'
#' If potencies are already on a log scale (for example pIC50), use
#' [repexp_efficacy()] instead.
#'
#' @inheritParams repexp_efficacy
#' @return A list with elements:
#'   * `Data`: the input with columns `GeometricMean`, `Ratio`
#'     (`Exp1 / Exp2`), `Outlier`, `Label` and `Class` (`"Excluded"`,
#'     `"Control"`, `"Outside LsA"` or `NA`) added, values rounded to 3
#'     significant digits.
#'   * `Stats`: a one-row tibble with `n`, `MeanRatio`, `MSR`, `LRL` and `URL`
#'     (lower and upper ratio limits), `LLA` and `ULA` (limits of agreement)
#'     and `r`, rounded to 3 significant digits.
#'   * `MSx_Tbl`: a one-row tibble of the MSR for the geometric mean of
#'     N = 1 to 6 replicate tests, \eqn{10^{\log_{10}(MSR)/\sqrt{N}}}.
#'   * `MDPlot`: the ratio-versus-geometric-mean plot, see
#'     [plot_mean_ratio()].
#'   * `CorrPlot`: the run-versus-run plot on log10 axes, see
#'     [plot_correlation()].
#' @seealso [repexp_efficacy()] for efficacy data, [repexp_save()] to write
#'   the results to files.
#' @export
#' @examples
#' set.seed(1)
#' pot <- sim_msr(32, msr = 3)
#' res <- repexp_potency(pot)
#' res$Stats
#' res$MSx_Tbl
repexp_potency <- function(df) {
  check_repexp_data(df, positive = TRUE)

  data <- dplyr::mutate(
    df,
    Exp1 = log10(.data$Exp1),
    Exp2 = log10(.data$Exp2),
    Mean = (.data$Exp1 + .data$Exp2) / 2,
    Difference = .data$Exp1 - .data$Exp2
  )

  stats <- repexp_stats(data)

  data <- add_optional_columns(data)
  data <- flag_outliers(data, stats, outlier_class = "Outside LsA")
  data <- dplyr::mutate(
    data,
    dplyr::across(
      c("Exp1", "Exp2", "Mean", "Difference"),
      function(x) signif(10^x, digits = 3)
    )
  )
  data <- dplyr::rename(data, GeometricMean = "Mean", Ratio = "Difference")

  stats <- dplyr::rename(
    stats,
    MSR = "MSD",
    MeanRatio = "MeanDiff",
    URL = "UDL",
    LRL = "LDL"
  )
  stats <- dplyr::mutate(
    stats,
    dplyr::across(
      c("MeanRatio", "MSR", "LRL", "URL", "LLA", "ULA"),
      function(x) 10^x
    ),
    dplyr::across(
      c("MeanRatio", "MSR", "LRL", "URL", "LLA", "ULA", "r"),
      function(x) signif(x, digits = 3)
    )
  )
  stats <- dplyr::select(
    stats,
    "n", "MeanRatio", "MSR", "LRL", "URL", "LLA", "ULA", "r"
  )

  msx_tbl <- msx_table(stats[["MSR"]], potency = TRUE)

  corr_plot <- plot_correlation(data, stats) +
    ggplot2::scale_x_continuous(trans = "log10") +
    ggplot2::scale_y_continuous(trans = "log10")

  list(
    Data = data,
    Stats = stats,
    MSx_Tbl = msx_tbl,
    MDPlot = plot_mean_ratio(data, stats),
    CorrPlot = corr_plot
  )
}

# Flags pairs whose Difference is outside the limits of agreement. `stats`
# must be on the same scale as data$Difference.
flag_outliers <- function(data, stats, outlier_class) {
  dplyr::mutate(
    data,
    Outlier = .data$Difference > stats[["ULA"]] |
      .data$Difference < stats[["LLA"]],
    Label = dplyr::if_else(.data$Outlier, .data$Sample, NA),
    Class = dplyr::case_when(
      .data$toExclude ~ "Excluded",
      .data$asControl ~ "Control",
      .data$Outlier ~ outlier_class
    )
  )
}

# MSD (or MSR) for the mean of N = 1 to 6 replicate tests.
msx_table <- function(msx, potency) {
  n_reps <- 1:6
  if (potency) {
    s <- log10(msx) / 2
    values <- signif(10^((2 * s) / sqrt(n_reps)), digits = 3)
  } else {
    s <- msx / 2
    values <- signif((2 * s) / sqrt(n_reps), digits = 3)
  }
  names(values) <- paste("N =", n_reps)
  tibble::as_tibble(as.list(values))
}
