# scenarios_finance/ — 金融市场风格的模拟 setting（F1–F4）

全部是纯 R 脚本，算法从 `../../src_R/` 加载（`src/` 的 .Rmd 转成的 .R，外加新写的 `GFE.R`）。

| 文件 | 内容 |
| --- | --- |
| `fin_dgp.R` | 数据生成：F1–F4 真轨迹、协变量、噪声层、成员漂移、5 种缺失机制，入口 `simulate_fin_data()` |
| `fin_metrics.R` | 指标（按设计给出的精确 K_eff 计算）+ 论文定义的 Oracle 估计 `fit_fin_oracle()` |
| `run_fin_scenarios.R` | 实验主程序：设计网格 × 方法 × 重复，逐条件缓存，输出汇总表 |
| `plot_fin_truth.R` | 画真轨迹图 `fin_truth.png/.pdf` |
| `results/smoke/` | 冒烟测试结果（n=40, m=30, 1 次重复，只用来确认代码能跑，不能当结论） |

## 模型的金融含义

`Y_it = z_it'α_t + x_it'β_it + ε_it`，月度面板：

- `Y_it`：股票（或特征组合）超额收益
- `x_it = (1, SIZE_it, MOM_it)`：截距 + 两个标准化、持续性强的公司特征（SIZE 的 AR(1) 系数 0.98，MOM 0.75，二者相关 −0.2，每期横截面重新标准化）
- `γ_k(t) = (组 alpha, 规模溢价, 动量溢价)`
- `z_it = (VALUE, LIQ)`：所有组共享溢价 `α_t` 的控制变量
- 公共骨架 `μ(t)`：约 6–7 年的商业周期 + 危机回撤 + 危机后反弹期的动量崩盘（类似 2009 年）。所有组共享骨架，所以它不会制造或消除组结构，只增加轨迹估计的难度。

## 四个 setting

| 编号 | 金融场景 | K | 结构 | K_eff(t) |
| --- | --- | --- | --- | --- |
| F1 | 风格轮动（价值 vs 成长） | 2 | **cross**：t=0.45 横截交叉（`traj_args = list(n_cross = 2)` 改成 0.35 和 0.75 两次交叉） | 2 |
| F2 | 市场一体化再分裂（如欧元区核心/外围） | 3 | **merge → branch**：k1、k2 在 [0.15,0.30] 收敛，[0.30,0.60] 完全重合，[0.60,0.72] 分裂到**新的**方向；k3 一直独立 | 3 → 2 → 3 |
| F3 | 技术冲击下的行业分化 | 3 | **依次 branch**：[0,0.30] 只有一条轨迹，0.30–0.42 赢家分出，0.62–0.74 剩下的再分成"重组"和"困境" | 1 → 2 → 3 |
| F4 | 危机传染的完整周期 | 4 | **cross + merge + branch**：k1（防御）在 0.20 和 k2 交叉；k2–k4（周期行业）在危机中合并（"相关性趋于 1"），之后以**不同的排序**重新分开 | 4 → 2 → 4 |

合并都由余弦 taper 实现，所以合并区间内轨迹**完全相等**；交叉只在单个时点相等。真值 `dat$K_eff`、`dat$eff_class`、`dat$events` 直接由设计算出，不用 5% 容差。

## 噪声层（`noise =`）

| 预设 | 危机波动放大 | GARCH(1,1) | 误差分布 | 遗漏公共因子 | 组别 σ_k |
| --- | --- | --- | --- | --- | --- |
| `clean` | 无 | 无 | 正态 | 无 | 相等 |
| `realistic` | ×2 | a=0.08, b=0.90 | t(5) | 0.3σ | 0.8–1.2 |
| `heavy` | ×3 | 同上 | t(3.5) | 0.6σ | 0.8–1.2 |

另有：`switch_prob`（风格漂移，每期按概率换组）、`sigma`（信噪比）、`r`（Z 的个数）、`intercept`。

## 缺失机制（`miss_mech =`，`miss_prop` 是目标缺失比例）

`mcar`；`mar`（小市值更容易缺失）；`mnar`（当期收益差更容易缺失）；`staggered`（IPO 进入 + 退市，每个个体都有）；`delist`（滚动 6 期收益差 → 永久退市，幸存者偏差，MNAR）。论文 4.4 节写的 MCAR/MAR/MNAR/staggered 在原代码里只有 MCAR 和 staggered，这里补齐。每个个体至少保留 8 个观测。

## 运行

```bash
cd EM/experiment/scenarios_finance
Rscript plot_fin_truth.R                       # 真轨迹图
Rscript run_fin_scenarios.R smoke 1            # 冒烟测试，约 1 分钟
Rscript run_fin_scenarios.R main 20 8          # 主网格，20 次重复，8 核
Rscript run_fin_scenarios.R snr 20 8           # sigma = 0.5 / 1 / 2
Rscript run_fin_scenarios.R missing 20 8       # 5 种缺失 × 10/20/30%
Rscript run_fin_scenarios.R drift 20 8         # 风格漂移 0 / 0.005 / 0.02
Rscript run_fin_scenarios.R main 20 8 "AFEM,GFE-TV,Oracle"   # 只跑部分方法
```

结果在 `results/<design>/`：每个（条件，重复）一个 RDS（中断后重跑会跳过已完成的），`ALL.csv` 是逐次结果，`summary_mean_sd.csv` 是均值（标准差）。

## 指标（`fin_metrics.R`）

beta_RMSE、gamma_RMSE（K! 置换取最小）、gamma_sup、alpha_RMSE、ARI_raw / ARI_eff（后者先把估计轨迹距离小于阈值的组合并）、K_acc / K_MAE、ev_detect / ev_err（合并、分叉事件在 ±0.1 内被同方向检测到的比例和时间误差）、switch_rate（真值没换组时估计标签的假切换率，交叉的诊断指标）、cpu。阈值 = 0.15 × 各时点真轨迹最大两两距离的中位数，对所有方法相同。

## 方法

AFEM 和 `experiment/scenarios/` 的对照方法（同样的调参），另加：

- `GFE-TV`：Bonhomme & Manresa (2015) 型 grouped fixed effects，组系数用 B 样条随时间变化，静态成员
- `GFE-break`：Lumsdaine, Okui & Wang (2023) 型，成员和系数在一个未知断点处变化
- `Pooled`：K = 1 的样条回归（下界参照）
- `Oracle`：论文 (eq. oracle) 定义的 oracle（已知有效分组和 α）
- `PAGFL`、`HMM-Reg`：装了 `PAGFL` / `depmixS4` 包才会跑
