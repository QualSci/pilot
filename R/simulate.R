# Simulated Replicate-Experiment data ----------------------------------------
#
# Ported from the msr_data(), msd_data(), msd_cv_data(), msd_inact() and
# msd_act() functions in Replicate-Experiment/R/fun_msx.R.

# Random numbers are drawn in the same order as the source code: sample IDs,
# then true values, then both replicates of sample 1, both of sample 2, and
# so on. So for the same seed and the same error SD, these functions return
# the same values as the source functions did.
sim_ids <- function(n) {
  sample(1000000:9999999, n)
}

sim_pairs <- function(ids, true_value, sd) {
  n <- length(ids)
  draws <- stats::rnorm(
    2 * n,
    mean = rep(true_value, each = 2),
    sd = rep(rep(sd, length.out = n), each = 2)
  )
  draws <- matrix(draws, ncol = 2, byrow = TRUE)
  tibble::tibble(Sample = ids, Exp1 = draws[, 1], Exp2 = draws[, 2])
}

check_count <- function(n) {
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 1 || n != round(n)) {
    stop("`n` must be a single positive whole number.", call. = FALSE)
  }
  invisible(n)
}

check_positive <- function(x, arg) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x <= 0) {
    stop("`", arg, "` must be a single positive number.", call. = FALSE)
  }
  invisible(x)
}

#' Simulate potency data for teaching
#'
#' Generates paired potency results (for example IC50 or EC50 values) for a
#' Replicate-Experiment study. True log10 potencies are uniform between -3
#' and 3, and each run adds normal error on the log10 scale.
#'
#' `msr` is the population MSR. The within-run standard deviation on the
#' log10 scale is \eqn{s = \log_{10}(MSR) / 2}, not the
#' \eqn{\log_{10}(MSR) / (2\sqrt{2})} implied by
#' \eqn{MSR = 10^{2\sqrt{2}s}}. The extra \eqn{\sqrt{2}} is the additional
#' variability expected in one specific Replicate-Experiment (n samples
#' tested in 2 independent runs), so the data sets look like real studies.
#' As a result, [repexp_potency()] on a large simulated set gives an MSR of
#' about \eqn{MSR^{\sqrt{2}}}. This matches `msr_data()` in the source code,
#' written for teaching data sets.
#'
#' @param n Number of samples.
#' @param msr Population minimum significant ratio, greater than 1.
#' @param shift Fold shift applied to every `Exp2` value, to simulate a
#'   systematic difference between runs. `1` means no shift.
#' @return A tibble with columns `Sample` (random 7-digit integer ID), `Exp1`
#'   and `Exp2` (potencies on the linear scale).
#' @seealso [repexp_potency()] to analyse the result.
#' @export
#' @examples
#' set.seed(1)
#' pot <- sim_msr(32, msr = 3)
#' head(pot)
sim_msr <- function(n, msr, shift = 1) {
  check_count(n)
  check_positive(msr, "msr")
  check_positive(shift, "shift")
  if (msr <= 1) {
    stop("`msr` must be greater than 1.", call. = FALSE)
  }
  sd <- log10(msr) / 2
  ids <- sim_ids(n)
  true_value <- stats::runif(n, -3, 3)
  out <- sim_pairs(ids, true_value, sd)
  out$Exp2 <- out$Exp2 + log10(shift)
  out$Exp1 <- 10^out$Exp1
  out$Exp2 <- 10^out$Exp2
  out
}

#' Simulate efficacy data
#'
#' Generates paired efficacy results (for example percent activity) for a
#' Replicate-Experiment study, with normal within-run error.
#'
#' * `sim_msd()` draws true values across the whole range, -20 to 120. Its
#'   within-run standard deviation is \eqn{s = MSD / 2}, which adds the
#'   extra \eqn{\sqrt{2}} variability expected in one specific
#'   Replicate-Experiment (n samples tested in 2 independent runs), for
#'   teaching data sets. [repexp_efficacy()] on a large simulated set gives
#'   an MSD of about \eqn{\sqrt{2} \times MSD}.
#' * `sim_msd_inactive()` draws inactive samples, -20 to 20, and
#'   `sim_msd_active()` draws active samples, 50 to 120. Their within-run
#'   standard deviation is \eqn{s = MSD / (2\sqrt{2})}, from
#'   \eqn{MSD = 2\sqrt{2}s}, so the simulated MSD matches `msd`.
#'
#' These match `msd_data()`, `msd_inact()` and `msd_act()` in the source
#' code.
#'
#' @param n Number of samples.
#' @param msd Population minimum significant difference, in the units of
#'   the efficacy result.
#' @param shift Amount added to every `Exp2` value, to simulate a systematic
#'   difference between runs.
#' @return A tibble with columns `Sample` (random 7-digit integer ID), `Exp1`
#'   and `Exp2`.
#' @seealso [sim_msd_cv()] for error proportional to the response,
#'   [repexp_efficacy()] to analyse the result.
#' @export
#' @examples
#' set.seed(1)
#' eff <- sim_msd(32, msd = 20)
#' head(eff)
sim_msd <- function(n, msd, shift = 0) {
  sim_msd_range(n, msd, shift, lower = -20, upper = 120, sd_divisor = 2)
}

#' @rdname sim_msd
#' @export
sim_msd_inactive <- function(n, msd, shift = 0) {
  sim_msd_range(n, msd, shift, lower = -20, upper = 20,
                sd_divisor = 2 * sqrt(2))
}

#' @rdname sim_msd
#' @export
sim_msd_active <- function(n, msd, shift = 0) {
  sim_msd_range(n, msd, shift, lower = 50, upper = 120,
                sd_divisor = 2 * sqrt(2))
}

sim_msd_range <- function(n, msd, shift, lower, upper, sd_divisor) {
  check_count(n)
  check_positive(msd, "msd")
  if (!is.numeric(shift) || length(shift) != 1 || is.na(shift)) {
    stop("`shift` must be a single number.", call. = FALSE)
  }
  sd <- msd / sd_divisor
  ids <- sim_ids(n)
  true_value <- stats::runif(n, lower, upper)
  out <- sim_pairs(ids, true_value, sd)
  out$Exp2 <- out$Exp2 + shift
  out
}

#' Simulate efficacy data with a constant coefficient of variation
#'
#' Generates paired efficacy results whose error is proportional to the true
#' value: each measurement has standard deviation `abs(cv * m)`, where `m` is
#' the sample's true value (uniform between -10 and 110). This mimics assays
#' whose variability grows with the response, which a single MSD describes
#' poorly.
#'
#' @inheritParams sim_msd
#' @param cv Coefficient of variation of a single measurement, as a fraction
#'   (for example `0.1` for 10%).
#' @return A tibble with columns `Sample`, `Exp1` and `Exp2`.
#' @export
#' @examples
#' set.seed(1)
#' head(sim_msd_cv(32, cv = 0.1))
sim_msd_cv <- function(n, cv, shift = 0) {
  check_count(n)
  check_positive(cv, "cv")
  ids <- sim_ids(n)
  true_value <- stats::runif(n, -10, 110)
  out <- sim_pairs(ids, true_value, abs(cv * true_value))
  out$Exp2 <- out$Exp2 + shift
  out
}
