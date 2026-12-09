test_that("plots build without error", {
  withr::local_seed(2)
  eff <- suppressMessages(repexp_efficacy(sim_msd(30, 15)))
  pot <- suppressMessages(repexp_potency(sim_msr(30, 3)))
  for (p in list(eff$MDPlot, eff$CorrPlot, pot$MDPlot, pot$CorrPlot)) {
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }
  expect_equal(eff$MDPlot$labels$subtitle, paste("MSD =", eff$Stats$MSD))
  expect_equal(pot$MDPlot$labels$subtitle, paste("MSR =", pot$Stats$MSR))
})

test_that("plot functions explain wrong inputs", {
  expect_error(
    plot_mean_difference(data.frame(x = 1), data.frame(MSD = 1)),
    "repexp_efficacy"
  )
  expect_error(plot_mean_ratio(data.frame(x = 1), data.frame(x = 1)), "Missing")
})

test_that("repexp_save writes the five files", {
  withr::local_seed(3)
  res <- suppressMessages(repexp_efficacy(sim_msd(20, 15)))
  dir <- file.path(withr::local_tempdir(), "nested", "out")
  paths <- repexp_save(res, dir)
  expect_setequal(
    basename(paths),
    c("CalcData.csv", "Stats.csv", "MSxTbl.csv", "MDPlot.png", "CorrPlot.png")
  )
  expect_true(all(file.exists(paths)))
  stats <- utils::read.csv(file.path(dir, "Stats.csv"))
  expect_equal(stats$MSD, res$Stats$MSD)
})

test_that("repexp_save checks its inputs", {
  expect_error(repexp_save(list(a = 1), tempdir()), "report")
  withr::local_seed(4)
  res <- suppressMessages(repexp_efficacy(sim_msd(10, 15)))
  expect_error(repexp_save(res, ""), "dir")
})
