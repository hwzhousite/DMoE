# DMOEtools — baselines, real-data estimators and helpers for DMOE

The AFEM method itself is in the core package `../DMOE/`; this package
imports `adaptive_fusion_em()` from it (for `est_afem()`).

Packaged version of `src_R/` (which is itself an exact conversion of `src/*.Rmd`).
No algorithm has been changed: `tools/check_vs_src_R.R` runs all 19 methods on the
same data with the same seeds, through both the package and a direct `source()` of
`src_R/`, and the outputs are identical.

## Install (once, and again after editing anything in `R/`)

```r
# from the EM/ folder
install.packages("DMOE",      repos = NULL, type = "source")   # core, install first
install.packages("DMOEtools", repos = NULL, type = "source")
```

Then, in any script under `experiment/` or `realData/`:

```r
library(DMOE); library(DMOEtools)
```

While editing the package code, `devtools::load_all("DMOEtools")` loads the
current `R/` files without reinstalling.

Dependencies: `flexmix`, `clue` (required); `PAGFL` (for `fit_pagfl()`),
`depmixS4` (for `fit_hmm_reg()`), `mclust` (optional).

## What is exported

| Group | Functions |
|---|---|
| Simulation baselines, `fit_*(Y, X, Z, K, ...)` | `fit_flexmix`, `fit_flex_timewise` (+ `align_timewise_gamma`), `fit_indiv_spline`, `fit_regional_spline`, `fit_indiv_spline_fv`, `fit_regional_spline_fv`, `fit_het_reg_l1`, `fit_kernel_pilot`, `fit_rolling_window`, `fit_pagfl`, `fit_hmm_reg`, `fit_gfe_tv`, `fit_gfe_break` |
| Real-data estimators, `est_*(Y_hist, X_hist, t_end, ...)` | `est_homogeneous`, `est_seg_spline`, `est_seg_spline_merge`, `est_indiv_spline`, `est_indiv_spline_fv`, `est_flex_timewise`, `est_afem` |
| Helpers | `source_rmd()`, `rmd_code()` (load the `.Rmd` helper files in `experiment/` and `realData/`) |

Internal helpers (names starting with `.`) are not exported; use `DMOEtools:::.name()`.

## File map

`R/<Method>.R` comes from `src_R/<Method>.R`; `R/realdata_<X>.R` from
`src_R/realdata/<X>.R`. Changes relative to `src_R/` (packaging only):

- removed top-level `library(splines)` / `.load_pkg("flexmix")` / `.load_pkg("mclust")`
  (dependencies now in `DESCRIPTION`/`NAMESPACE`);
- `.load_pkg()` now stops with a message if an optional package is missing,
  instead of calling `install.packages()` at run time;
- em-dashes inside three `warning()` strings written as `—` (CRAN ASCII rule);
- roxygen `@export` / `@noRd` tags added; undocumented arguments get a placeholder
  "See source" description.

## Fixed bugs (2026-11-28, also fixed in src/ and src_R/)

- `.align_to_ref()` (utils_baseline.R): for K >= 3 it applied the LSAP
  permutation in the wrong direction (`perm[cur]`); now `match(cur, perm)`.
  Affects RIC+Clust., RIV+Clust., FR ST (HetRegL1), KernelPilot, RollWin when K >= 3.
- `align_timewise_gamma()` (FlexTimewise.R): read `K` and `M` from the global
  environment; now takes them from `dim(fit$Gamma_hat)`.
  Note: this function aligns to the *true* trajectories (`dat$G`) and writes
  `fit$Gamma`, which the evaluation code does not read, so it does not change
  any reported metric.

## Check

```
R CMD build DMOEtools && R CMD check DMOEtools_0.1.0.tar.gz
```
Result: 0 errors, 0 warnings, 1 note (`PAGFL`/`depmixS4` not installed on the
check machine).
