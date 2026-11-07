# SICS：当前方案 A（联合 CV / joint1SE）

## 两个运行文件

- **R/scheme_A.R**：全部可复用函数，包括冻结的方案 A 算法、原 DGP 生成函数、输入校验、criteria 和汇总函数。
- **main.R**：主程序。读取完整 DGP 配置或模拟数据，生成/读入数据，调用方案 A，输出每次重复的 criteria 及汇总表。

此前首次提交只有算法函数核心，现已补齐执行入口。R 的外部依赖为 CRAN `jsonlite`、`digest`，不会自动安装或改变算法网格。验证环境为 R 4.4.1、jsonlite 2.0.0、digest 0.6.37。

## 运行 Table1 DGP

在仓库根目录运行：

```sh
Rscript --vanilla main.R --config examples/table1_cell1.json --out outputs/table1_example --save-fits
```

示例是 Table1 的 T=400、jp=2、DGP1、固定 seed 731010002。配置中完整列出 DGP 参数、断点、seed 及原 Table1 的 +0.5 系数修正。修改 seeds 数组可以运行更多重复，不会按结果筛选或补抽。

也可以直接选择原 Table1 的任务编号：

```sh
Rscript --vanilla main.R --table1-ids 2,202,402 --out outputs/table1_three_dgps --save-fits
```

任务网格与原 5400 条 JOBS 完全一致：T=400/500/600，jp=2/3/4，DGP=1/2/3，每格200次；cell 按 T、jp、DGP 的循环顺序编号，seed=731000000+cell×10000+rep。此例只是三个固定重复，不是全表5400次。

输出目录必须尚不存在，以免覆盖结果。

## 输入完整 DGP

JSON 的顶层为 experiments 数组，每项包含：

- `label`：配置名称，同名实验汇总为一组，不要把不同 DGP 混在一起。
- `dgp`：传给原 `codex_config` 的完整生成参数，示例列出所有值。主要包括 T、pz、pw、rF、breaks、scenario、rho、endogeneity、error_scale、signal_scale、jump_scale、surrogate_rho、y_scale。
- `seeds`：固定的整数随机种子数组。
- `table1_positive_half`：原 Table1 的修正开关。TRUE 严格使用原 export_inputs.R 的变换，把指定活跃坐标的奇数段系数从 -0.5 改为 +0.5；不改变其他系数。

断点使用1-based索引，表示新段的第一个观测。原 Table1 有 K=DGP+2 个真分段。保留原正态创新、AR系数、共同趋势和cointegration构造。`codex_config` 中 d/h/M/Ch/omega 等历史字段是生成器元数据，不会覆盖当前 `fit_A` 自己的筛选与CV参数。

已有任意完整模拟数据时，可以绕过内置生成器：

```sh
Rscript --vanilla main.R --input my_dgp_draw.rds --out outputs/my_draw --save-fits
```

RDS必须是 list，包含 y（长度T的数值向量）、X（T×p数值矩阵）、truth（T×p真系数路径）、breaks（有序唯一真断点）、support（所有曾非零的真系数列号）。truth须在每个声明的真分段内保持常数，数值须有限。零断点用 integer(0)。只有 y/X 可以拟合，但没有完整真值不能计算这些 criteria，主程序不会编造真值。

多个已生成样本可在 experiments 中用 `input_rds` 代替 dgp/seeds，并可提供 `expected_input_sha` 验证原始 list(y,X,truth) 的digest。相对路径相对于配置文件目录。

也可在R中直接调用：

```r
source("R/scheme_A.R")
record <- scheme_A_run(dat)
record$criteria
summary <- scheme_A_summarize(list(record))
```

## 输出文件

- `criteria.csv`、`summary.json`：每个DGP配置的criteria、MCSE、有效样本数及分母。
- `per_replication.json`、`records/run_XXXXX.json`：保留每次尝试、输入SHA、成功/失败原因、原始criteria和断点。
- `RUN_CONFIG.json`：本次配置和R环境。
- `fits/run_XXXXX.rds`：仅使用 --save-fits 时保存数据、完整拟合对象和criteria，便于复核。

所有生成数据和运行输出都留在本地；不会上传。输出目录不要提交到GitHub。

## Criteria与论文公式的区别

以下指标使用IC1后的最终断点。系数误差均不含截距。

- CR：筛选集与真实support交集的比例，是screening recall，不是SSP。CR_percent为百分比。
- PCE：断点**数量**正确的比例，不要求日期完全相同。失败计0，分母为所有尝试；PCE_percent为百分比。
- HD：两个断点集合的对称Hausdorff距离；HD100=100HD/T，后者对应Table1的展示尺度。
- **RMSE_current**：忠实保留当前Table1 worker/report的口径。仅在正确断点数的重复上，每次按各段最终选中坐标算误差平方和，除以真段数K后开根，最后对重复取均值。遗漏坐标不计入。不能称为4.1显示公式的同一指标。
- **RMSE_paper_formula_Rc**：另行实现4.1显示公式的明确解释。补零形成完整p维系数向量，包含遗漏坐标；各段误差平方相加，不除K；在Rc个正确断点数的重复上先平均再开根。4.1未明确条件样本分母，本列显式采用Rc，不暗称原文已写明这一点。每次的paper_regime_SSE也保留，便于更换明确约定的汇总分母。
- URMSE：sqrt(mean(path_mse))，path_mse为全p维系数路径逐时刻平方误差和的时间均值，包括遗漏变量和错断点数。它不等于先开根再平均的full_path_mean_RMSE，二者分别输出。

正式稿4.1的CR/HD/PCE定义与上述计算一致，但其RMSE式与当前worker实现有实质差异。来源为 SICS_revise_2nd.tex 的 eq:criteria:cr/hd/pce/rmse；原 worker.R 第13–19行、report.py第47–48行用于核查当前实现。

## 失败、无穷值与分母

CR_MCSE和PCE_MCSE使用比例单位；换成表格的百分比单位时乘100。

不丢弃失败，不换seed补抽。CR、HD、URMSE以返回拟合为分母，两个条件RMSE以Rc为分母；PCE以所有尝试为分母，各分母均单独输出。

非空真断点却返回空估计时HD=Inf。严格均值保留Inf，同时另报有限HD均值、HD_finite_n和HD_inf，不能拿有限子样本代替原指标。扩展到无真断点DGP时规定两集合都空为0、仅一集合空为Inf，此扩展不影响原Table1。JSON用字符串"Inf"保存无穷值，undefined/NA写null；CSV分别为Inf和NA。Rc=0时条件RMSE为空，不写0。

## 版本与验证

冻结算法的来源及SHA在 SOURCE_MANIFEST.json。原 vendor_r06.R → A_core.R → joint_core.R 的44个表达式、39个最终算法函数按原次序保留，最后一个fit_A覆盖旧定义，原算法未改。

- EQUIVALENCE_REPORT.json：算法函数合并的表达式/函数/完整拟合对照。
- DRIVER_STATIC_REPORT.json：原DGP函数一致、27配置生成结果同机逐对象一致、5400任务顺序一致及指标边界测试。
- TABLE1_REGRESSION_REPORT.json / TABLE1_REGRESSION.csv：固定Table1样本的端到端回归与历史逐次结果对照。

跨R/BLAS环境，即使seed相同，原数据也可能有约1e-14的浮点差异，SHA不应假定相同。要复核同一份历史输入，应使用原RDS加expected_input_sha。验证报告分别区分同机严格identical、跨环境数值误差以及是否完整重跑。小样本逐次一致不能代称27×200的整张Table1已复现。

测试脚本需要本地原冻结源码，数值回归还需要本地原输入和测试输出；仓库不包含这些数据。这里不混入第5章的专用变体，不改变原始目录或已运行任务。
