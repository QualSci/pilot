# repexp 0.1.0.9000

* First version, packaged from `R/fun_msx.R` in QualSci/Replicate-Experiment
  (commit `eaff588`). The efficacy and potency statistics, tables and plots
  are unchanged; tests check them against the source code's output. The
  differences are listed below.
* Functions are renamed to snake_case (`repexp.efficacy()` is now
  `repexp_efficacy()`, and so on); see the table in README.md.
* The simulators keep the source code's error SD. `sim_msr()` and
  `sim_msd()` use `log10(MSR) / 2` and `MSD / 2`, which adds the extra
  sqrt(2) variability expected in one specific Replicate-Experiment, for
  teaching data sets. `sim_msd_inactive()` and `sim_msd_active()` use
  `MSD / (2 * sqrt(2))`. The help pages now explain the difference.
* `repexp_save()` writes to the folder you give it, instead of always under
  `Reports/` in the working directory, and uses `utils::write.csv()`.
* Inputs are checked, with clear errors for missing columns, missing values,
  fewer than 3 samples, or non-positive potencies.
* The package needs only dplyr, ggplot2, ggrepel, rlang and tibble, not the
  whole tidyverse or patchwork.
