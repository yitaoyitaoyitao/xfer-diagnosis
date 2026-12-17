# A-7　自动注释器对照（CellTypist）：能否挡住「你自己门控差」

> 脚本 `code/a7b_adult_pancreas.py`（跑对照）+ `code/a7_summarize.py`（本报告）　|　口径：A=作者域, B=ruleA(本地门控), C=CellTypist

> **单数据集敏感性汇总**：数据集 `31f657dc`，主模型 `Adult_Pancreas_Fasolinoetal.2022`，n_ok=19、可配对 n_pairs=15。跨队列判定与读法见 `results/a7/A7_REPORT.md`（三队列）与 `results/a7_adult/A7B_ADULT_REPORT.md`（胰腺模型网格）。

## 1　三个量

| 数据集 | n_ok / n_pairs | 域重叠 J(A,C) | J(A,B) | rho(A,B) | rho(A,C) | Δrho | P(ruleA) | P(CellTypist) |
|---|---|---|---|---|---|---|---|---|
| 31f657dc | 19 / 15 | **0.438** | 0.257 | 0.906 | **0.866** | -0.040 | 0.262 | **0.734** |

> `n_ok` = ok 供者数；`n_pairs` = 三套端点均有定义、进入 rho 的供者数。J 中位对全部 ok 供者中有定义的行取（双域都为空时 J 无定义）。

## 2　边界（必须随表交代）

1. CellTypist 模型多为在作者注释上训练（`Cells_Adult_Breast`、`Human_Lung_Atlas`、胰腺 Organ Atlas 模型等），**不是独立的真值来源**；本节只主张「换实现会改变/不改变什么」，不主张「CellTypist 验证了作者标签」。
2. 逐细胞 best-match 只对与模型基因集有重叠的细胞给标签；本脚本已把三套域对齐到 `kept`（`n_dropped` 列，本期各队列均为 0，即 `kept` 等于全体；`n_cells` 为供者总细胞数）。
3. `Immune_All_Low` 只作第二意见（错判构成），**未用于交集**——它不含 fibroblast 类，在成纤维上必然给出非成纤维标签，取交集会得到空集。
4. CellTypist 的标签体系不含「pericyte/周细胞」细分（部分模型有 `Pericyte`），作者的 `PVL` 会被算作非成纤维，这一点与 ruleA 的处理一致，但比人工注释粗。
5. `n_pairs` 为三套端点均有定义的供者数（作者域或 CellTypist 域成纤维数为 0 时，`sfrp4_frac1_*` 无定义，该供者不入 rho）；不同模型/实现的 `n_pairs` 可不同，跨模型比较 rho 须限定同一供者集（见 `results/a7_adult/A7B_ADULT_REPORT.md` 的共同 12 供者表）。
