# SICS：当前方案 A（联合 CV / joint1SE）

## 使用入口

全部算法函数在 **R/scheme_A.R** 中。它按原始顺序内联 `vendor_r06.R → A_core.R → joint_core.R`，不需要再寻找或加载其他项目 R 源文件。

需要 R，以及已安装的 CRAN 包 `jsonlite` 和 `digest`。这两个外部包没有被重新实现或嵌入。

```r
source("R/scheme_A.R")
result <- fit_A(list(y = y, X = X))
result$fit$breaks        # 最终断点（1-based，每个新分段的首个观测）
result$fit$regimes       # 各段筛选变量、OLS 系数、IC2 删除路径
result$hcv              # 联合 CV 网格、损失、选择结果
result$a2cv             # 段内 a2 交叉验证
```

`y` 是有限数值响应向量，`X` 是行数等于 `length(y)` 的有限数值矩阵；观测按时间排序。只需要 `y` 和 `X`，不需要真实断点或模拟真值。保留原实现对样本量、变量数、秩、筛选维度和合法带宽的检查，不自动缩小网格或放宽约束。过小、退化或秩不足的输入可能被原样拒绝。

## 当前版本范围

本次打包的是冻结的当前联合 CV 方案 A，权威源为 `Major15_TABLE1_JOINT_handoff_20261103/package`，并与 2026-11-07 的 `Major18_09_CURRENT_JOINT_20261107/frozen_core` 三份核心逐文件 SHA256 核对一致。

- `screen30` 选维度，各外层训练样本使用自身训练数据筛选。
- `ah = seq(5, 12, .5)`、`Ch = seq(1.5, 2, .1)`、`a1 = seq(2.5, 13, 1.5)` 联合选择。
- 两组分块五折共十折，保留合法性筛选、原始损失、1-SE 启发式容差、复杂度与平局规则。
- 保留比值判据、IC1 贪心删除及独立 QR 检查、分段 a2 CV 和 IC2。
- 原文件中的旧辅助函数和旧 `fit_A` 定义也保留，加载顺序不变。**最后一个 `fit_A` 定义覆盖前一个，实际入口是联合 CV 版**；不要仅截取前半部分。

这里不混入第 5 章的 noIC1、固定维度、缩放网格、方差缩放等专用变体，也不包含模拟数据、经验数据、结果归档、服务器控制脚本或凭据。本次合并不是方法更新，也不代表所有论文章节已使用本版代码。

## 等价性验证

`SOURCE_MANIFEST.json` 记录三个原文件和单文件的 SHA256。`verification/EQUIVALENCE_REPORT.json` 记录本次实际验证结果。

验证包括：

1. 去掉明确的路径/命令行/source 引导语句后，44 个解析表达式与原加载序列严格相同。
2. 所有最终函数的参数与函数体、常量和初始缓存严格相同。
3. OLS、截距模型、秩/样本失败、筛选、分折、扫描、平局、比值、删除及非法带宽等辅助测试严格相同。
4. 两个固定种子的合成数据案例完整运行原版与单文件版，比较**完整结果对象**，使用 R `identical()`，无数值容差、不省略字段；同时检查重复调用与缓存。

可以在仓库根目录用本地原始冻结代码复核：

```sh
Rscript --vanilla tests/verify_equivalence.R /path/to/original/package
```

Windows 可以将原始目录作为带引号的路径参数。若 R 找不到本机已有包，请通过正常 R 库配置设置 `R_LIBS_USER`。测试的原始包必须匹配清单中的 SHA；原始文件没有再作为另一套算法副本上传。

测试只在 `.local_verification/` 写临时合成结果，此目录被排除。两组合成回归不是整篇论文模拟的全量重跑；表达式和函数定义对照证明这里没有改变算法代码，但不替代对方法本身统计性质的评估。保留原有的 1-SE 启发式性质及段内条件 CV 限制。

## 文件

- `R/scheme_A.R`：单文件算法入口。
- `SOURCE_MANIFEST.json`：来源、加载次序、合并变动和 SHA256。
- `tests/verify_equivalence.R`、`tests/run_variant.R`：等价性验证，不是额外算法依赖。
- `verification/EQUIVALENCE_REPORT.json`：本次验证记录。

原始代码及正在运行的任务未被修改。
