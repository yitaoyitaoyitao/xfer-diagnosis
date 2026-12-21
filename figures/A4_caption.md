# Figure 5 (A4)　Coupling between annotation error and abundance

**File** `figures/A4_coupling.png` / `A4_coupling.pdf`（fonttype 42）
**Script** `code/31_coupling_sim.py`
**Sources** `results/coupling/empirical_coupling.csv`、`results/coupling/coupling_curves.csv`、
`results/coupling/null_fpr.csv`

---

## 图注（English，投稿用）

**Fig. 5　Abundance-coupled annotation error scales abundance contrasts by exp(2β), while the state-contrast bias depends on the error mode.** (**a**) Per-sample yield factor (called/author) against reference-defined compartment fraction, log–log axes, for GSE176078 and GSE198732; dashed line, parity. Beta is half the log ratio of pooled yield between the upper and lower halves of reference-defined abundance (Methods 4.5); measured values are −0.158 [F20] in GSE176078 and −0.246 [F21] in GSE198732. (**b**) Cross-sample endpoint rho against beta for the two cohort structures with sampling of true positives; bands give the range across simulated cohorts and the vertical band marks the measured couplings. (**c**) Abundance-contrast bias (observed minus reference-defined log2 fold change) against beta; the line is 2β/ln2 and markers are the two cohorts. (**d**) State-endpoint bias against beta for the same homogeneous structures; stars are the observed cohorts. GSE176078 lies on the over-calling branch; GSE198732 is in a mixed regime. (**e**) Sign and size of abundance and state biases for each homogeneous error mode and each sign of beta, evaluated at beta = 0.35 and beta = −0.35; the dot marks GSE176078 only, and GSE198732 is not placed in a cell.

**Alt text:** Five-panel figure. (a) Per-sample yield factor against reference-defined compartment fraction for two cohorts, with measured coupling beta. (b) Endpoint rho against beta, flat over the measured couplings. (c) Abundance-contrast bias against beta following 2β/ln2. (d) State-endpoint bias against beta; GSE176078 lies on the over-calling branch and GSE198732 in a mixed regime. (e) Sign table of abundance and state biases for homogeneous error modes at beta = 0.35 and beta = −0.35; the dot marks GSE176078 only.

## 中文对照（内部核对，不投）

**图 5　与丰度耦合的注释误差把丰度对比缩放 exp(2β)，状态对比偏差随错误模式而变。**（a）两队列逐样本产额（called/author）对参考定义区室占比（双对数轴），虚线为 parity；β 为上、下半区参考定义丰度的合并产额对数比之半（Methods 4.5），实测 GSE176078 为 −0.158 [F20]、GSE198732 为 −0.246 [F21]。（b）两队列结构下跨样本终点 rho 对 β（含真阳抽样；色带为模拟队列范围，竖带为实测耦合）。（c）丰度对比偏差（观测减参考定义 log2 倍数变化）对 β；直线为 2β/ln2，标记为两队列。（d）同质结构下状态终点偏差对 β；星号为实测队列；GSE176078 落在过判支，GSE198732 为混合区制。（e）各同质错误模式 × β 符号在 β=0.35 与 β=−0.35 处的丰度/状态偏差符号与大小；圆点仅标 GSE176078，GSE198732 不放入任何格。

---

## 图上每个数字的出处

| 图上元素 | 来源 | 断言 |
|---|---|---|
| a 两个 beta | `empirical_coupling.csv` · `beta_hat` | F20、F21 |
| a 产率与参考定义占比的秩相关 | 同表 · `rho_mu_comp` | F24、F25 |
| b beta = 0 的地板 | `coupling_curves.csv`（GSE176078，beta=0）· `rho_ep_median` | F30 |
| b beta = 0.2 与 beta = 1 的 rho | 同表 | F32、F31 |
| b 负侧 beta = -0.2、-1 的 rho | 同表（GSE176078 / GSE198732） | F630、F631、F632 |
| c 恒等式直线 | 公式 2 beta / ln 2，非拟合 | — |
| c 两个实测压缩倍数 | `empirical_coupling.csv` · `comp_inflate` | F95、F96 |
| d 实测标记点 | 同表 · `ep_bias`（obs − reference；正号 = 高报） | F214、F213 |
| e 四个格子的数值 | 同质模拟在 beta=0.35 与 beta=-0.35 处的取值（定义值） | 未冻结（定义值） |
| e 橙点与混合情形注记 | 实测状态偏差 +0.39 [F213]、5/26 过判样本 [F216]、最高 1.67-fold [F217] | 已冻结 |

## 已知缺口

1. **面板 d 的两个实测标记点已冻结（2026-12-21）**：数值来自 `empirical_coupling.csv` 的 `ep_bias` 列，
   对应 F214（GSE176078，+0.50 [F214]）与 F213（GSE198732，+0.39 [F213]）；图注已写入数值。
2. **p 值未冻结**：产率与参考定义占比相关的 p 值（正文 §2.5 引用）不在断言表中，图注不写 p 值。

## 样式约定

- 负号用 ASCII，`axes.unicode_minus=False`；PDF fonttype 42。
- 面板 b 同时画出实测耦合所在的区间：只看曲线两端时，读者会漏掉「实测值落在平缓段」这一点。
- 图上数值读自 `results/`，图注中的每个数值都带 `[Fn]`，未冻结的数值不进图注。
- v45（2026-12-21）：原面板 e（零效应队列）移入 Supplementary Figure S1（Additional file 7）；原面板 f 重标为面板 e，其余面板字母不变。
