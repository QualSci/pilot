# pilot

Test repository for testing coding infrastructure updates.

It currently holds **repexp**, an R package for analysing Replicate-Experiment
studies of in vitro assays, following the NIH Assay Guidance Manual.

## repexp

A Replicate-Experiment tests the same set of samples in two independent runs.
repexp computes:

* for efficacy results (for example percent activity): the minimum
  significant difference (MSD), the mean difference with its 95% confidence
  limits, and the limits of agreement;
* for potency results (for example IC50): the same on the log10 scale,
  reported as the minimum significant ratio (MSR), mean ratio and ratio
  limits;
* the Spearman correlation between runs, the MSD or MSR expected when each
  sample is tested 1 to 6 times, and flags for sample pairs outside the
  limits of agreement;
* a Bland-Altman style plot and a run-versus-run plot.

It can also simulate paired data for a given MSD or MSR, for teaching and testing.

### Installation

```r
# install.packages("pak")
pak::pak("QualSci/pilot")
```

### Example

```r
library(repexp)

set.seed(1)
eff <- sim_msd(32, msd = 20)   # columns Sample, Exp1, Exp2
res <- repexp_efficacy(eff)
res$Stats     # n, MeanDiff, MSD, LDL, UDL, LLA, ULA, r
res$MSx_Tbl   # MSD for N = 1 to 6 replicate tests
res$MDPlot    # mean-difference plot

pot <- repexp_potency(sim_msr(32, msr = 3))
pot$Stats     # n, MeanRatio, MSR, LRL, URL, LLA, ULA, r

repexp_save(res, "reports/my-assay")   # CSV tables and PNG plots
```

### Where the code comes from

repexp packages the analysis functions from
[QualSci/Replicate-Experiment](https://github.com/QualSci/Replicate-Experiment)
(`R/fun_msx.R`, commit `eaff588`), written by Jeffrey Weidner and Dante Smith.
That repository is unchanged. Its documentation, web-tool output and data
analyses are not part of this package.

| Source (`fun_msx.R`) | repexp |
|---|---|
| `repexp.efficacy()` | `repexp_efficacy()` |
| `repexp.potency()` | `repexp_potency()` |
| `repexp.stats()` | `repexp_stats()` |
| `repexp.save(report, path)` | `repexp_save(report, dir)` |
| `mdplot()`, `mrplot()`, `r1r2plot()` | `plot_mean_difference()`, `plot_mean_ratio()`, `plot_correlation()` |
| `msr_data()`, `msd_data()`, `msd_cv_data()`, `msd_inact()`, `msd_act()` | `sim_msr()`, `sim_msd()`, `sim_msd_cv()`, `sim_msd_inactive()`, `sim_msd_active()` |

See [NEWS.md](NEWS.md) for the differences in behaviour.

## Licence

MIT, as in the source repository. See [LICENSE.md](LICENSE.md).
