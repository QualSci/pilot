# A small hand-checkable efficacy set: differences are 2, -2, 4, -4, 0.
eff_df <- function() {
  tibble::tibble(
    Sample = 1:5,
    Exp1 = c(12, 18, 54, 46, 80),
    Exp2 = c(10, 20, 50, 50, 80)
  )
}

test_that("repexp_stats matches hand calculations", {
  df <- eff_df()
  df$Difference <- df$Exp1 - df$Exp2
  st <- repexp_stats(df)
  s <- sd(c(2, -2, 4, -4, 0))
  t <- qt(0.975, 4)
  expect_named(st, c("n", "MeanDiff", "MSD", "LDL", "UDL", "LLA", "ULA", "r"))
  expect_equal(st$n, 5)
  expect_equal(st$MeanDiff, 0)
  expect_equal(st$MSD, 2 * s)
  expect_equal(st$UDL, t * s / sqrt(5))
  expect_equal(st$LDL, -t * s / sqrt(5))
  expect_equal(st$ULA, 2 * s)
  expect_equal(st$LLA, -2 * s)
  expect_equal(st$r, cor(df$Exp1, df$Exp2, method = "spearman"))
})

test_that("repexp_stats needs a Difference column", {
  expect_error(repexp_stats(eff_df()), "Difference")
})

test_that("repexp_efficacy returns the documented pieces", {
  res <- suppressMessages(repexp_efficacy(eff_df()))
  expect_named(res, c("Data", "Stats", "MSx_Tbl", "MDPlot", "CorrPlot"))
  expect_true(all(
    c("Mean", "Difference", "Outlier", "Label", "Class",
      "toExclude", "asControl") %in% names(res$Data)
  ))
  expect_equal(res$Data$Difference, c(2, -2, 4, -4, 0))
  expect_equal(res$Stats$MSD, signif(2 * sd(c(2, -2, 4, -4, 0)), 3))
  expect_named(res$MSx_Tbl, paste("N =", 1:6))
  expect_equal(
    unlist(res$MSx_Tbl, use.names = FALSE),
    signif(res$Stats$MSD / sqrt(1:6), 3)
  )
  expect_s3_class(res$MDPlot, "ggplot")
  expect_s3_class(res$CorrPlot, "ggplot")
})

test_that("missing optional columns are added with a message", {
  msgs <- capture_messages(repexp_efficacy(eff_df()))
  expect_length(msgs, 2)
  expect_match(msgs[1], "toExclude column not found")
  expect_match(msgs[2], "asControl column not found")
  df <- eff_df()
  df$toExclude <- c(TRUE, FALSE, FALSE, FALSE, FALSE)
  df$asControl <- c(FALSE, TRUE, FALSE, FALSE, FALSE)
  expect_no_message(res <- repexp_efficacy(df))
  expect_equal(res$Data$Class[1:2], c("Excluded", "Control"))
})

test_that("pairs outside the limits of agreement are flagged and labelled", {
  withr::local_seed(11)
  df <- sim_msd(40, 10)
  df$Exp2[3] <- df$Exp2[3] + 200
  res <- suppressMessages(repexp_efficacy(df))
  expect_true(res$Data$Outlier[3])
  expect_equal(res$Data$Label[3], df$Sample[3])
  expect_equal(res$Data$Class[3], "Outlier")
  expect_true(all(is.na(res$Data$Label[!res$Data$Outlier])))
})

test_that("repexp_potency works on log10 values and reports ratios", {
  df <- tibble::tibble(
    Sample = 1:5,
    Exp1 = c(2, 5, 100, 0.1, 30),
    Exp2 = c(1, 10, 100, 0.2, 10)
  )
  res <- suppressMessages(repexp_potency(df))
  log_diff <- log10(df$Exp1) - log10(df$Exp2)
  expect_named(
    res$Stats,
    c("n", "MeanRatio", "MSR", "LRL", "URL", "LLA", "ULA", "r")
  )
  expect_equal(res$Stats$MSR, signif(10^(2 * sd(log_diff)), 3))
  expect_equal(res$Stats$MeanRatio, signif(10^mean(log_diff), 3))
  expect_equal(res$Data$Ratio, signif(df$Exp1 / df$Exp2, 3))
  expect_equal(res$Data$GeometricMean, signif(sqrt(df$Exp1 * df$Exp2), 3))
  expect_equal(res$Data$Exp1, df$Exp1)
  expect_equal(
    unlist(res$MSx_Tbl, use.names = FALSE),
    signif(10^(log10(res$Stats$MSR) / sqrt(1:6)), 3)
  )
})

test_that("potency outliers are classed as outside the limits of agreement", {
  withr::local_seed(12)
  df <- sim_msr(40, 2)
  df$Exp1[5] <- df$Exp1[5] * 1000
  res <- suppressMessages(repexp_potency(df))
  expect_true(res$Data$Outlier[5])
  expect_equal(res$Data$Class[5], "Outside LsA")
})

test_that("input checks give clear errors", {
  expect_error(repexp_efficacy(list(a = 1)), "data frame")
  expect_error(repexp_efficacy(eff_df()[, -3]), "Exp2")
  expect_error(repexp_efficacy(eff_df()[1:2, ]), "at least 3")
  bad <- eff_df()
  bad$Exp1[1] <- NA
  expect_error(repexp_efficacy(bad), "missing values")
  neg <- eff_df()
  neg$Exp1[2] <- -1
  expect_error(repexp_potency(neg), "greater than 0")
})
