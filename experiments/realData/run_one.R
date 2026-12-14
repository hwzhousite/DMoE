# Runs exactly one strategy chunk of 04_run_strategies.Rmd (plus its config chunk).
s <- commandArgs(TRUE)[1]
strats <- c("homogeneous","seg_spline","seg_spline_merge","flex_timewise","indiv_spline","indiv_spline_fv","afem","afem2")
params <- c(list(wide_rds = "/mnt/user-data/uploads/Dec28 Empirical/crsp_wide.rds",
                 mv_rds   = "/home/user/work/rd2/crsp_origin_MV_only.rds"),
            setNames(as.list(strats == s), paste0("run_", strats)))
suppressPackageStartupMessages({library(DMOE); library(DMOEtools)})
source_rmd("03_backtest_framework.Rmd")
# Memory only: run gc() before each window's estimator call so that two
# strategies fit in RAM side by side. gc() does not touch the RNG or any value.
for (.nm in c("est_homogeneous","est_seg_spline","est_seg_spline_merge","est_flex_timewise",
              "est_indiv_spline","est_indiv_spline_fv","est_afem","est_afem2"))
  assign(.nm, local({ f <- getExportedValue("DMOEtools", .nm); function(...) { invisible(gc(FALSE)); f(...) } }))
L <- readLines("04_run_strategies.Rmd"); chunks <- list(); inside <- FALSE
for (l in L) {
  if (!inside && grepl("^```\\{r", l)) { inside <- TRUE; cur <- character(0); hdr <- l }
  else if (inside && grepl("^```\\s*$", l)) { inside <- FALSE; chunks[[length(chunks)+1]] <- list(hdr=hdr, code=cur) }
  else if (inside) cur <- c(cur, l)
}
cfg <- Filter(function(ch) any(grepl("STRATEGY_LABELS <- c\\(", ch$code)), chunks)[[1]]
run <- Filter(function(ch) grepl(paste0("eval=params\\$run_", s, "\\}"), ch$hdr), chunks)[[1]]
eval(parse(text = cfg$code), envir = globalenv())
eval(parse(text = run$code), envir = globalenv())
