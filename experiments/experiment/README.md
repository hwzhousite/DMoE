# experiment/ — 模拟实验

2026-12-09 整理，12-10 更新。论文 Simulation 一节只用 `scenarios/` 的 6 个 case；**每个 case 的 Rmd 是自包含的**，单独 knit 就能生成该 case 的全部结果（HTML）。旧实验移到 `legacy/`，没有删除。
所有代码都以 `library(DMOE); library(DMOEtools)` 加载算法（安装方法见上一级 `README.md`）。
整理时**没有改任何数值逻辑**：只移动了文件，并相应改了 `legacy/grid_july21/grid_rep5.Rmd` 的两行 `source_rmd()` 路径。
整理前的完整副本：`../_to_delete/experiment_backup_2026-12-09.zip`。

## 目录

```
experiment/
├── grid/                      ← 公共代码（论文里引用了这个路径，所以没改名）
│   ├── data_simulation.Rmd      数据生成：轨迹函数 gamma_*()、TRAJ_FNS、simulate_data()
│   └── evaluation.Rmd           评价指标 measure_*()
├── scenarios/                 ← 论文主模拟（6 个场景 × exchange rate）
│   ├── 01_crossing.Rmd … 06_merge_branch.Rmd   每个 case 一个，自包含（见下）
│   ├── 0*_*.html                knit 出的结果
│   └── results/*.rds            结果缓存（每行带方法参数，参数一改就自动重跑）
├── figures/                   ← 论文用图
│   ├── plot_true_trajectories.R 画 6 个场景的真轨迹 β_k(t)
│   ├── true_trajectories.{pdf,png}        主图：第 1 个坐标（j = 1）
│   └── true_trajectories_all_p.{pdf,png}  全部 p = 3 个坐标
├── tools/                     ← make_case_rmds.R + case_template.Rmd：生成 6 个 case Rmd
├── tuning/                    ← AFEM 调参：tune_afem.R、tuning_log.csv、TUNING.md（结论）
├── scenarios_finance/         ← 金融风格 F1–F4（附录/稳健性候选；只有 smoke 结果）
└── legacy/                    ← 不再用于论文，保留备查
    ├── NIPS2026_S1_S3/          S1 交叉 / S2 依次合并 / S3 分叉（旧 DGP，没有结果；S2 跑不通，见下）
    ├── case_grid/               Case 1/2 的 n × m × 缺失网格（旧 DGP，没有结果）
    ├── grid_july21/             July21 网格 grid_rep5.Rmd（exchange 维度无效，见下）
    ├── checks/                  AFEM 论文版 vs 旧版在 S1 上的对比（2026-11-24）
    └── scenarios_runner_v1/     12-10 之前的 case Rmd（共用 scenario_runner）、PDF 和结果缓存
```

## 论文主模拟：scenarios/

| 文件 | traj_type | K | 结构 |
| --- | --- | --- | --- |
| `01_crossing.Rmd` | `crossing` | 2 | 在 t = 0.5 交叉（taper 窗口 [0.30, 0.70]） |
| `02_crossing3.Rmd` | `crossing3` | 3 | 交叉的一对 + 一条始终在下方的轨迹 |
| `03_merging.Rmd` | `merging` | 2 → 1 | [0.35, 0.65] 合并，之后完全相等 |
| `04_sequential_merge.Rmd` | `sequential_merging4` | 4 → 1 | 1+2 在 [0.20, 0.42]，3+4 在 [0.42, 0.65]，全部在 [0.65, 0.85] 合并 |
| `05_branching.Rmd` | `branching` | 1 → 2 | t ≤ 0.35 完全相等，[0.35, 0.65] 分开 |
| `06_merge_branch.Rmd` | `merge_branch` | 2 → 1 → 2 | [0.20, 0.40] 合并，[0.40, 0.60] 完全相等（K = 1），[0.60, 0.80] 以新的偏差重新分开，k1 始终在上（2026-12-09 新增） |

DGP（`grid/data_simulation.Rmd` 的 `simulate_data()`）：
`y_it = x_it' β_it + ε_it`，`β_it = γ_{g_it}(τ_t)`，`τ_t = (t−1)/(m−1)`，`x_it ~ N(1, 0.1²)` 独立，ε ~ N(0, σ² = 1)，无 Z（r = 0）。
p 个坐标是同一条标量曲线的缩放：`γ_kj = sqrt(j) · γ_k1`。标量曲线 = 正弦基线 + 组偏差 × 余弦 taper，所以合并后轨迹严格相等。
默认 n = 100，m = 40，p = 3，每个 exchange ∈ {0, 0.02, 0.05, 0.10, 0.20} 重复 5 次；exchange > 0 时从 m/2 期起每期按概率换组。

每个 case Rmd 里依次是：设置表 → 这个 case 的真轨迹函数 + `simulate_data()`（从 `grid/data_simulation.Rmd` 逐字复制）→
12 个方法的调用和全部调参（`METHODS`，并打印成表）→ 指标代码（从 `grid/evaluation.Rmd` 逐字复制）→ 循环 → 结果。
HTML 里 “Paper table: static membership” 一节就是论文主表中这个 case 的那一列（exchange = 0）；后面是按 exchange 的表、图和逐次重复的原始结果。

```r
# 在 experiment/scenarios/ 目录下（需要 DMOE、DMOEtools、flexmix、mclust、clue、PAGFL、depmixS4）
rmarkdown::render("02_crossing3.Rmd")                                     # 读缓存，缺的才跑
rmarkdown::render("02_crossing3.Rmd", params = list(rerun = TRUE, n_cores = 4))  # 全部重跑
```

- 缓存的每一行都记着方法参数和数据设置；Rmd 里的参数一改，对应的行就会自动重跑，所以 HTML 永远和文件里写的参数一致。
- 每个方法拟合前都 `set.seed(数据种子 + 7919 × 方法序号)`，结果不依赖跑了哪些方法，也不依赖 `n_cores`。
- 要改 6 个文件共有的部分，改 `tools/case_template.Rmd`（或 `grid/` 下的源文件），再在 `tools/` 下运行 `Rscript make_case_rmds.R` 重新生成。
- 12 个方法：AFEM + July21 网格的 9 个对照（同样调参）+ PAGFL + HMM-Reg。
- 指标（2026-12-13 扩充，定义见 `grid/evaluation.Rmd` 的 “Extended metrics” 一节和论文 Sec. 6.3）：
  β RMSE、β RMSE / oracle（已知成员的样条最小二乘）、γ RMSE、γ 上确界误差、ARI(t)、
  MCR（相对有效分组的错分率；换组时再分成“换组前后 2 期内”和“其余”）、PC、K(t) 的 MAE、合并结构 F1、运行时间。
- 2026-12-13 重跑：AFEM 改用 `adaptive_fusion_em_fast()`（同一算法，结果差异 < 1e-11，约快 4 倍）；
  其余方法、数据、种子都没变，旧的 5 个指标逐位复现。旧缓存在 `scenarios/results/v1_2026-12-11/`，
  改动前的代码和表格在 `_backup_2026-12-13_before_metrics/`。
  **PAGFL 在 exchange > 0 的 20 行/每个 case 没有重跑**（每次约 150 秒），是从 12-11 缓存复制的：
  只有原来的指标，新指标为 NA（静态 exchange = 0 的 PAGFL 已重跑，和旧结果逐位一致）。
- AFEM 调参（在独立调参种子上选定，见 `tuning/TUNING.md`）：E-step 窗口 exchange = 0 用 `delta = 3`、exchange > 0 用 `delta = 1`；样条系数岭惩罚 `lambda = 3e-2`（原 1e-4）。
- 汇总：在 `tools/` 下运行 `Rscript summarize_results.R`，生成 `scenarios/results/summary_static.csv`、`summary_all.csv`、`afem_rank.csv`。
- 论文表格：在 `tools/` 下运行 `Rscript make_paper_tables.R`，从同样的缓存生成 `latex/tables/sim_main.tex`（主表，静态）、`sim_extra.tex`（静态补充指标）、`sim_switch.tex`（换组）、`sim_cpu.tex`（运行时间）和 `latex/figure/sim_switching.pdf`；`main.tex` 用 `\input` 读入，所以论文表和 HTML 一一对应。

## 理论对照：theory_check/

- `estep_vs_theory.R [n_cores]`：在论文的同一批数据（base_seed = 2026，exchange ∈ {0, 0.2}，5 次重复）上，
  (1) 用真参数的局部 E-step 分类器（δ = 1…6）算实际错分率、精确高斯错分概率和 Prop. 2(ii) 的界；
  (2) 用 δ ∈ {1, 2, 3, 5} 重拟合 AFEM，算错分率（在 S_δ 内/外）和拟合曲线上 Prop. 2(i) 的条件与界。
  每个 (case, exchange, rep) 的结果缓存在 `results/jobs/`。
- `delta_rule.R`：Sec. 5.3 的 δ 经验法则在 6 个 case 真轨迹上的取值（`results/delta_rule.csv`）。
- `make_theory_outputs.R`：生成 `latex/tables/sim_theory.tex`、`latex/figure/theory_calibration.pdf`、`theory_delta.pdf`。

## 真轨迹图：figures/

```bash
cd experiment/figures && Rscript plot_true_trajectories.R
```

曲线直接取自 `simulate_data(...)$G`（不是另写的公式），所以和实验代码永远一致；点是 m = 40 的设计时点，阴影是 taper 窗口。
脚本最后会检查合并/分叉/交叉处的轨迹是否严格相等。不需要安装 DMOE/DMOEtools，只要 ggplot2 和 patchwork。

## legacy/ 里的已知问题（没有修，因为不再使用）

- `NIPS2026_S1_S3/S2_sequential_merge.Rmd` 用到未定义的 `TRUE_MG_FUN()`，跑不通。
- S1–S3、`case_grid/` 的 DGP 和 scenarios/ 不同（X ~ N(1,1) 或 N(0,1)、有 Z、σ 和时间网格不同），调参也不同；`results_*` 目录都不存在。
- `grid_july21/grid_rep5.Rmd` 把 `change_prob` 传给了 `simulate_data()`，但没有设 `class_change = TRUE`，所以不同 exchange 水平的数据完全一样。scenarios/ 已经打开。
- 这些文件里提到的 `../src/`、`src_R/` 路径是迁移前的说明，现在都从 DMOE / DMOEtools 包加载。
