test_that("simulators return n rows with Sample, Exp1, Exp2", {
  withr::local_seed(1)
  for (f in list(sim_msr, sim_msd, sim_msd_inactive, sim_msd_active)) {
    out <- f(10, 3)
    expect_s3_class(out, "tbl_df")
    expect_named(out, c("Sample", "Exp1", "Exp2"))
    expect_equal(nrow(out), 10)
    expect_true(all(out$Sample >= 1000000 & out$Sample <= 9999999))
  }
  expect_named(sim_msd_cv(10, 0.1), c("Sample", "Exp1", "Exp2"))
})

test_that("simulators are reproducible with a seed", {
  a <- withr::with_seed(42, sim_msd(20, 15))
  b <- withr::with_seed(42, sim_msd(20, 15))
  expect_identical(a, b)
})

test_that("sim_msr and sim_msd match the source code for a seed", {
  # Source msr_data() and msd_data(): sample IDs, runif true values, then
  # purrr::map(TrueMeas, \(m) rnorm(2, m, sd)), with sd = log10(MSR) / 2
  # and MSD / 2.
  src <- function(n, sd, lower, upper) {
    ids <- sample(c(1000000:9999999), n)
    true <- runif(n, lower, upper)
    pairs <- lapply(true, function(m) rnorm(2, m, sd))
    list(
      ids = ids,
      exp1 = vapply(pairs, `[`, numeric(1), 1),
      exp2 = vapply(pairs, `[`, numeric(1), 2)
    )
  }
  ref <- withr::with_seed(8, src(6, 20 / 2, -20, 120))
  out <- withr::with_seed(8, sim_msd(6, 20))
  expect_equal(out$Sample, ref$ids)
  expect_equal(out$Exp1, ref$exp1)
  expect_equal(out$Exp2, ref$exp2)

  ref <- withr::with_seed(9, src(6, log10(3) / 2, -3, 3))
  out <- withr::with_seed(9, sim_msr(6, 3))
  expect_equal(out$Exp1, 10^ref$exp1)
  expect_equal(out$Exp2, 10^ref$exp2)
})

test_that("draw order matches the source code for the same error SD", {
  # Source msd_inact(): sample IDs, then runif true values, then
  # purrr::map(TrueMeas, \(m) rnorm(2, m, sd)).
  ref <- withr::with_seed(7, {
    ids <- sample(c(1000000:9999999), 5)
    true <- runif(5, -20, 20)
    sd <- 12 / (2 * sqrt(2))
    pairs <- lapply(true, function(m) rnorm(2, m, sd))
    list(
      ids = ids,
      exp1 = vapply(pairs, `[`, numeric(1), 1),
      exp2 = vapply(pairs, `[`, numeric(1), 2)
    )
  })
  out <- withr::with_seed(7, sim_msd_inactive(5, 12))
  expect_equal(out$Sample, ref$ids)
  expect_equal(out$Exp1, ref$exp1)
  expect_equal(out$Exp2, ref$exp2)
})

test_that("simulated data have the documented spread", {
  withr::local_seed(123)
  # sim_msd() and sim_msr() add the sqrt(2) variability of a single
  # Replicate-Experiment, as the source msd_data() and msr_data() do.
  eff <- sim_msd(20000, 20)
  expect_equal(2 * sd(eff$Exp1 - eff$Exp2), 20 * sqrt(2), tolerance = 0.03)

  inact <- sim_msd_inactive(20000, 20)
  expect_equal(2 * sd(inact$Exp1 - inact$Exp2), 20, tolerance = 0.03)

  act <- sim_msd_active(20000, 20)
  expect_equal(2 * sd(act$Exp1 - act$Exp2), 20, tolerance = 0.03)

  pot <- sim_msr(20000, 3)
  msr <- 10^(2 * sd(log10(pot$Exp1) - log10(pot$Exp2)))
  expect_equal(msr, 3^sqrt(2), tolerance = 0.03)
})

test_that("shift moves Exp2", {
  withr::local_seed(5)
  eff <- sim_msd(5000, 10, shift = 25)
  expect_equal(mean(eff$Exp2 - eff$Exp1), 25, tolerance = 0.02)

  pot <- sim_msr(5000, 2, shift = 4)
  expect_equal(10^mean(log10(pot$Exp2 / pot$Exp1)), 4, tolerance = 0.02)
})

test_that("sim_msd_cv error grows with the response", {
  withr::local_seed(9)
  out <- sim_msd_cv(20000, cv = 0.1)
  mean_val <- (out$Exp1 + out$Exp2) / 2
  diffs <- abs(out$Exp1 - out$Exp2)
  expect_gt(mean(diffs[mean_val > 80]), 3 * mean(diffs[abs(mean_val) < 20]))
})

test_that("simulators reject bad arguments", {
  expect_error(sim_msd(0, 10), "`n`")
  expect_error(sim_msd(2.5, 10), "`n`")
  expect_error(sim_msd(10, -1), "`msd`")
  expect_error(sim_msr(10, 1), "greater than 1")
  expect_error(sim_msr(10, 3, shift = 0), "`shift`")
  expect_error(sim_msd_cv(10, 0), "`cv`")
})
