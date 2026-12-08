# repexp 0.1.0.9000

* First version, packaged from `R/fun_msx.R` in QualSci/Replicate-Experiment
  (commit `eaff588`). The efficacy and potency statistics, tables and plots
  are unchanged; tests check them against the source code's output. The
  differences are listed below.
* Functions are renamed to snake_case (`repexp.efficacy()` is now
  `repexp_efficacy()`, and so on); see the table in README.md.
* `sim_msr()` and `sim_msd()` now produce data whose MSR or MSD matches the
  value requested. The source `msr_data()` and `msd_data()` used a
  within-run SD of `log10(MSR) / 2` and `MSD / 2`, which gives data with an
  MSR of about `MSR^sqrt(2)` and an MSD of about `sqrt(2) * MSD` (for example
  MSR 4.7 when asked for 3). They now use `/ (2 * sqrt(2))`, as
  `msd_inact()`, `msd_act()` and `R/TestData.R` already did.
* `repexp_save()` writes to the folder you give it, instead of always under
  `Reports/` in the working directory, and uses `utils::write.csv()`.
* Inputs are checked, with clear errors for missing columns, missing values,
  fewer than 3 samples, or non-positive potencies.
* The package needs only dplyr, ggplot2, ggrepel, rlang and tibble, not the
  whole tidyverse or patchwork.
