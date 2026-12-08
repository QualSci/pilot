# The statistics should match the source functions in
# Replicate-Experiment/R/fun_msx.R (commit eaff588). These expected values
# were produced by running the source repexp.efficacy() and repexp.potency()
# on the same inputs.

test_that("efficacy statistics match the source code", {
  df <- tibble::tibble(
    Sample = 1:8,
    Exp1 = c(5.2, 18.1, 33.0, 47.5, 61.2, 74.9, 90.3, 101.4),
    Exp2 = c(1.0, 22.7, 30.2, 52.1, 58.0, 80.6, 86.1, 99.9)
  )
  res <- suppressMessages(repexp_efficacy(df))
  expect_equal(
    as.list(res$Stats),
    list(n = 8L, MeanDiff = 0.125, MSD = 8.63, LDL = -3.48, UDL = 3.73,
         LLA = -8.5, ULA = 8.75, r = 1)
  )
  expect_equal(
    unlist(res$MSx_Tbl, use.names = FALSE),
    c(8.63, 6.1, 4.98, 4.32, 3.86, 3.52)
  )
})

test_that("potency statistics match the source code", {
  df <- tibble::tibble(
    Sample = 1:8,
    Exp1 = c(0.012, 0.35, 1.8, 4.4, 15, 60, 220, 900),
    Exp2 = c(0.020, 0.21, 2.5, 3.1, 22, 41, 400, 750)
  )
  res <- suppressMessages(repexp_potency(df))
  expect_equal(
    as.list(res$Stats),
    list(n = 8L, MeanRatio = 0.952, MSR = 2.46, LRL = 0.654, URL = 1.39,
         LLA = 0.387, ULA = 2.34, r = 1)
  )
  expect_equal(
    unlist(res$MSx_Tbl, use.names = FALSE),
    c(2.46, 1.89, 1.68, 1.57, 1.5, 1.44)
  )
})
