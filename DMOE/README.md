# DMOE — core package: adaptive fusion EM (AFEM)

`R/` holds only the proposed method (`R/AFEM.R`):
`adaptive_fusion_em()`, `afem_standardize_output()` and the building blocks
(`E_step()`, `M_step_fusion()`, `admm_l1_fusion()`, `compute_fusion_weights()`,
`detect_merge_regions()`, `hard_fuse_trajectories()`, `adapt_knots()`,
`init_params()`, `compute_loglik()`, ...).

Everything else (baselines, real-data estimators, `source_rmd()`) is in the
companion package `../DMOEtools/`.

## Install (from the folder that contains DMOE/ and DMOEtools/)

```r
install.packages("DMOE",      repos = NULL, type = "source")   # first: DMOEtools needs it
install.packages("DMOEtools", repos = NULL, type = "source")
```

Scripts then start with `library(DMOE); library(DMOEtools)`.
While editing, `devtools::load_all("DMOE")` loads `R/` without reinstalling.

`R CMD check`: Status OK. Code is unchanged from `src_R/AFEM.R`
(`../DMOEtools/tools/check_vs_src_R.R` confirms identical output).
