# DMoE

- `DMOE/` — core R package: only the AFEM method (`DMOE/R/AFEM.R`).
- `DMOEtools/` — companion R package: baselines, real-data estimators,
  `source_rmd()` and other helpers. Install both, from this folder, in this order:
  `install.packages("DMOE", repos = NULL, type = "source")`
  `install.packages("DMOEtools", repos = NULL, type = "source")`
- `experiment/` — simulation scripts. They start with `library(DMOE); library(DMOEtools)`.
- `realData/` — CRSP backtest scripts (`library(DMOE); library(DMOEtools)`). The data file is not
  copied here; set `params$wide_rds` in `04_run_strategies.Rmd` to its path.
- `latex/` — the current JMLR manuscript (`main.tex`, `main.pdf`, figures, bib).

Copied from the project's EM/ and DMOE_EM_JMLR/ folders on 2026-11-28.

`_to_delete/` holds the old single-package version and a transfer zip; it can be deleted.
