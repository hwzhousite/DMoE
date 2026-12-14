# realData/ — CRSP 实证 pipeline

按编号顺序运行。估计器（每个方法一个文件）在 `../src/realdata/`。

| 文件 | 作用 | 参数 | 来源 |
| --- | --- | --- | --- |
| `01_data_load.Rmd` | 读入原始 CRSP（`HG1964_2022.RData`），对 15 个特征逐月缩尾、秩标准化，转成 `Y`（n × T）和 `X`（n × T × 15），写出 `crsp_clean.rds`、`crsp_wide.rds` | `raw_rdata`, `output_dir` | `NIPS2026/Empirical/data load.R` |
| `02_data_summary.Rmd` | 面板描述：公司覆盖、进入/退出、缺失热图、汇总表 | `wide_rds` | `NIPS2026/Empirical/empirical_summary/summarize_crsp.R` |
| `03_backtest_framework.Rmd` | `backtest()`：120 个月滚动窗口，十分位多空组合，等权/市值加权夏普 | — | `NIPS2026/Empirical/backtest.R` |
| `04_run_strategies.Rmd` | 逐个策略跑回测，每个策略存一个 `results/strategies/<策略>.rds` | `wide_rds`, `run_<策略>` | `factor15_script/config.R` 与 `run_*.R` |
| `05_combine_results.Rmd` | 合并各策略，输出 `summary_table.csv/.tex` 和 `cum_log_returns.png` | `wide_rds` | `factor15_script/combine_backtests.R` |

## 运行

```r
# 在 realData/ 目录下
rmarkdown::render("01_data_load.Rmd", params = list(raw_rdata = "/path/to/HG1964_2022.RData"))
rmarkdown::render("04_run_strategies.Rmd", params = list(wide_rds = "data/crsp_wide.rds"))
rmarkdown::render("05_combine_results.Rmd")
```

已有的 `NIPS2026/Empirical/crsp_origin.rds` 与 `crsp_wide.rds` 结构相同，可以直接作为 `wide_rds`，跳过 01。

## 与原脚本的区别

- 写死的 `/Users/haowen/Dropbox/...` 路径改为 Rmd 参数。
- `backtest.R` 里 `source("estimators.R")` 改为从 `src/realdata/` 加载估计器。
- `config.R` 的 `STRATEGY_LABELS` 补了 `indiv_spline` 和 `indiv_spline_fv` 两项；原来 `run_indiv_spline*.R` 会在 `STRATEGY_LABELS[[STRATEGY]]` 处报错。
- `04` 默认只运行原 `run_all.R` 里的四个策略（homogeneous、seg_spline、seg_spline_merge、flex_timewise），两个个体样条策略默认关闭。
- 新增 AFEM 策略：`04` 里的 `run_afem`（默认关闭，因为最慢），估计器是 `src/realdata/AFEM.Rmd` 的 `est_afem()`；`05` 的标签表也加了 `afem`。
- 其余代码逐字复制。

## 2026-12-10/12 全量运行

- 当前结果（`results/`、`06_results_report.html`）：输入 `Dec28 Empirical/crsp_wide.rds`（01 的输出，04 的默认输入），VW 权重用 `crsp_origin.rds` 的原始 log 市值（`mv_rds` 参数）。另有一张表用原始（未缩尾）收益评估同样的预测：`results/summary_table_raw_returns.csv`。
- `results_crsp_origin/`：12-10 第一次运行，输入误用了 `crsp_origin.rds`（特征是原始尺度，没有秩标准化），只留作记录。
- 每个策略：`Rscript run_one.R <策略>`（只执行 04 的配置块和该策略块；每个进程约 7 GB 内存）。`slim2.R` 生成 `results/slim/` 和原始收益评估。
- 修正后的 AFEM：`est_afem2()`（DMOEtools `R/realdata_AFEM.R`），策略名 `afem2`。49 次年度重拟合每次约 20 分钟，先用 `afem2_prefit.R` 并行算好存到 `results/afem2_fits/`，回测时直接读取（结果与串行相同）。
- 04 的改动：Seg-Spline-Merge 的 `w$dates` 改为 `dates`；新增 `mv_rds` 参数和 `afem2` 策略。
- 2026-12-12：`DMOE/R/AFEM_fast.R` 新增 `adaptive_fusion_em_fast()`（同一算法，按单位的循环向量化；`fast_equivalence_check.R` 在真实窗口上与原实现差 1e-13、分组相同，快约 9 倍）。新策略 `afem2_full`（全部 ≥60 个月的公司，约 4000 家）和敏感性分析 `afem2_full_w120`（组系数取 120 个月平均）。重拟合先用 `afem2_full_prefit.R` 并行算到 `results/afem2_full_fits/`。
