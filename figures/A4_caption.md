# Figure 4 (A4)　Coupling between annotation error and abundance

**File** `figures/A4_coupling.png` / `A4_coupling.pdf`（fonttype 42）
**Script** `code/31_coupling_sim.py`
**Sources** `results/coupling/empirical_coupling.csv`、`results/coupling/coupling_curves.csv`、
`results/coupling/null_fpr.csv`

---

## 图注（English，投稿用）

**Fig. 4　When annotation error is coupled to abundance, abundance contrasts and state contrasts are
scaled in opposite directions.**
(**a**) Per-sample yield factor mu (called/author) against the true compartment fraction (author annotation),
log–log axes, for GSE176078 (n = 23) and GSE198732 (n = 26); the dashed line marks parity. Yield is lower in
samples with a larger compartment. The coupling parameter beta is half the log ratio of the yield factor
between the upper and lower halves of true abundance (Methods 4.5): beta is -0.158 [F20] in GSE176078 and
-0.246 [F21] in GSE198732, and the rank correlations between yield and true fraction are -0.405 [F24] and
-0.895 [F25].
(**b**) Cross-sample Spearman rho (endpoint) against beta for the two cohort structures, with sampling of
true positives; shaded bands are the range across simulated cohorts, and the vertical band marks the measured
couplings. In the over-calling structure (GSE176078) rho is 0.978 [F30] at beta = 0 and 0.937 [F32] at
beta = 0.2, and falls to 0.676 [F31] at beta = 1. The measured couplings lie in the flat part of both curves.
(**c**) Abundance contrast bias (observed minus true log2 fold change) against beta. Line: the identity
bias = 2 beta / ln 2. Markers: the two observed cohorts, in which the reported contrast is 0.73 [F95]
(GSE176078) and 0.61 [F96] (GSE198732) of the true contrast.
(**d**) State-endpoint bias (observed minus true log2 fold change) against beta for the same two structures;
markers are the observed cohorts. The sign is opposite to that in panel c: over the measured range an
abundance enrichment is understated and a state shift is overstated. ep_bias is defined as observed minus true log2 fold change, so a positive value means the state
contrast is overstated (observed larger than true), not attenuated; the compression named in panel c
applies to the abundance contrast, in the opposite direction.
(**e**) Null cohorts with no true group difference. Vertical axis: percentage of simulated cohorts in which
rho passes the threshold and a between-group test on the observed endpoint is significant (p < 0.05), as a
function of beta, for each cohort structure. The rate depends on both beta and the error structure. In the
under-calling structure (GSE198732) at beta = -0.35 it is 96.7% [F26] of simulated cohorts (95% CI
94.0-98.2%) [F27] [F28]; in the over-calling structure (GSE176078) at the same beta it is 0.0% [F29], and in
both structures it is close to zero near beta = 0.
(**f**) Sign of the abundance bias and of the state bias for each error mode (over-calling, under-calling)
and each sign of beta.

**Alt text:** Six-panel figure on abundance-coupled annotation error. (a) Per-sample yield factor against true compartment fraction for two cohorts, with fitted coupling beta of −0.158 and −0.246. (b) Cross-sample rho against beta, flat over the measured couplings. (c) Abundance-contrast bias against beta following the line 2 beta / ln 2. (d) State-endpoint bias against beta, with sign opposite to panel c. (e) False-pass rate of null cohorts against beta. (f) Sign table of abundance and state biases by error mode and beta sign.

## 中文对照（内部核对，不投）

**图 4　注释误差与丰度耦合时，丰度对比与状态对比沿相反方向被缩放。**
（a）逐样本产率 mu（called/author）对真实区室占比（作者注释），双对数轴；GSE176078（n=23）与 GSE198732（n=26），
虚线为 parity。区室占比越大的样本产率越低。耦合参数 beta 定义为真实丰度上、下半两组产率之比对数的一半
（Methods 4.5）：GSE176078 为 -0.158 [F20]，GSE198732 为 -0.246 [F21]；产率与真实占比的秩相关分别为
-0.405 [F24] 与 -0.895 [F25]。
（b）两种队列结构下，跨样本终点 Spearman rho 对 beta 的变化（真阳数含抽样）；阴影为模拟队列之间的范围，
竖向色带为实测耦合所在的区间。过判结构（GSE176078）在 beta = 0 时 rho 为 0.978 [F30]，beta = 0.2 时为
0.937 [F32]，beta = 1 时降至 0.676 [F31]。实测耦合位于两条曲线的平缓段。
（c）丰度对比偏差（观测减真实的 log2 倍数变化）对 beta。直线为恒等式 bias = 2 beta / ln 2；标记点为两个实测队列，
报出对比分别为真实对比的 0.73 [F95]（GSE176078）与 0.61 [F96]（GSE198732）。
（d）同样两种结构下，状态终点偏差（观测减真实的 log2 倍数变化）对 beta；标记点为实测队列。偏差按「观测减真实」定义，
故正号表示状态对比被高报（观测大于真实），不是被压缩；压缩指面板 c 中丰度对比的方向，二者相反。
（e）无真实组间差异的零效应队列。纵轴为「rho 过线且观测终点的组间检验显著（p < 0.05）」的模拟队列占比，
横轴为 beta，两种错误结构各一条曲线。该比例同时随 beta 与错误结构变化。漏检结构（GSE198732）在 beta = -0.35 时，
96.7% [F26] 的模拟队列（95% CI 94.0-98.2%）[F27] [F28] 同时满足两个条件；过判结构（GSE176078）在同一 beta 下为
0.0% [F29]；两种结构在 beta 接近 0 时都接近零。
（f）两种错误模式（过判、漏检）与 beta 两种符号下，丰度偏差与状态偏差的符号对照。

---

## 图上每个数字的出处

| 图上元素 | 来源 | 断言 |
|---|---|---|
| a 两个 beta | `empirical_coupling.csv` · `beta_hat` | F20、F21 |
| a 产率与真实占比的秩相关 | 同表 · `rho_mu_comp` | F24、F25 |
| b beta = 0 的地板 | `coupling_curves.csv`（GSE176078，beta=0）· `rho_ep_median` | F30 |
| b beta = 0.2 与 beta = 1 的 rho | 同表 | F32、F31 |
| c 恒等式直线 | 公式 2 beta / ln 2，非拟合 | — |
| c 两个实测压缩倍数 | `empirical_coupling.csv` · `comp_inflate` | F95、F96 |
| d 实测标记点 | 同表 · `ep_bias`（obs − true；正号 = 高报） | **未冻结**（见缺口 1） |
| e 两条曲线 | `null_fpr.csv` · `rho_pass_and_sig` | 仅 beta = -0.35 两点已冻结（F26–F29） |
| f 四个格子的数值 | 公式 exp(2 beta) 在耦合强度两端处的取值 | 未冻结（定义值） |

## 已知缺口

1. **面板 d 的两个实测标记点（log2 值）未冻结**：它们来自 `empirical_coupling.csv` 的 `ep_bias` 列，
   在 `FREEZE.md` 的待补清单内。图注只描述符号，不写数值。
2. **面板 e 已与冻结表逐点核对（2026-12-15）**：`code/31_coupling_sim.py` 直接绘制 `null_fpr.csv` 的
   `rho_pass_and_sig` 列；从 `A4_coupling.png` 面板 e 坐标框按像素反读全部点（2 结构 × 13 个 beta），与表逐点一致。
   过判结构（GSE176078）峰值约三分之一（β = 0.35 处），漏检结构（GSE198732）峰值在 β = 0.35 与 β = -0.35 处
   （后者为 96.7% [F26]）。原「曲线与冻结表不完全对应、须重绘」的记录系更早一轮出图版本，已撤销。
3. **面板 e 的计数口径**：该比例是单门控模拟的结果（按真实丰度配对、对内随机分组），组间检验是观测终点上的
   丰度组间检验。其中的最高值只在漏检结构、单一耦合强度处成立，正文与摘要均不把它当作普遍值引用。
4. **p 值未冻结**：产率与真实占比相关的 p 值（正文 §2.5 引用）不在断言表中，图注不写 p 值。

## 样式约定

- 负号用 ASCII，`axes.unicode_minus=False`；PDF fonttype 42。
- 面板 b 同时画出实测耦合所在的区间：只看曲线两端时，读者会漏掉「实测值落在平缓段」这一点。
- 图上数值读自 `results/`，图注中的每个数值都带 `[Fn]`，未冻结的数值不进图注。
