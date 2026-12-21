# Supplementary Figure S1（原 Fig. 4e）　Null cohorts: rho stays high, tests do not false-reject

**File** `figures/S1_null_cohorts.png` (300 dpi) / `figures/S1_null_cohorts.pdf`（fonttype 42）
**Script** `code/31b_figS1.py`
**Sources** `results/coupling/null_fpr.csv`
**Additional file** `supplementary/Additional_file_7.pdf`（图 + 图注；v45 自原 Fig. 4e 移入）

---

## 图注（English，投稿用）

**Fig. S1　Null cohorts with no reference-defined group difference.** Donors are paired by reference-defined abundance and the group label is randomised within pairs. Solid lines with filled symbols: percentage of simulated cohorts in which endpoint rho reaches 0.85 [F252]; dotted lines with open symbols: percentage in which a two-sided Mann-Whitney test on the endpoint rejects at p < 0.05 (300 simulated cohorts per beta). The compartment-share test rejected in none of the cohorts at any beta. These are simulations under the stated pairing and randomisation, not empirical null tests.

**Alt text:** Single-panel figure. In simulated null cohorts under abundance-paired randomisation, the share of cohorts in which endpoint rho reaches 0.85 [F252] stays high, while the compartment-share test never rejects and endpoint rejection stays near the nominal level.

## 中文对照（内部核对，不投）

**图 S1　无参考定义组间差异的零队列。**供者按参考定义丰度配对，组标签在配对内随机，产额追踪供者自身的丰度半区而非随机标签。实线实心点：各 β 下 300 个模拟队列中终点 rho 达到 0.85 [F252] 的百分比；点线空心点：终点 rho 双侧 Mann-Whitney 检验 p<0.05 的百分比；区室占比检验在任何 β 下均未拒绝。这些是所述配对与随机化下的模拟，不是经验零检验。

---

## 图上每个数字的出处

| 图上元素 | 来源 | 断言 |
|---|---|---|
| rho 过线曲线（solid, filled） | `null_fpr.csv` · `rho_pass` | F316、F317（β = −0.35）；全表随 `--audit` 记 md5 |
| 终点检验拒绝曲线（dotted, open） | 同表 · `fpr_ep` | F318、F319、F320 |
| 占比检验恒为零（图内文字） | 同表 · `fpr_comp`（全表恒零） | 联合比例 F26–F29 |

## 已知缺口（自原 Fig. 4 图注移入）

1. **已按重跑后冻结表绘制（2026-12-18）**：`code/31b_figS1.py` 直接绘制 `null_fpr.csv` 的 `rho_pass`（实线）与
   `fpr_ep`（点线）列，占比检验恒为零以图内文字注明。旧版（2026-12-15 核对）画的是 `rho_pass_and_sig`，峰值
   96.7 个百分点，已随零效应家族重跑撤回。
2. **口径（2026-12-18 重做）**：按参考定义丰度配对供者、对内随机分组；耦合因子挂在样本自身的丰度半区（h）上，
   与随机化组标签独立；组间检验为区室占比与终点的双侧 Mann–Whitney。旧版把 β 施加在随机化组标签上
   （误差随组别变化），由此得到的 96.7 个百分点不是假通过率，已撤回；正文与摘要均不引用该数。
3. **p 值未冻结**：产率与参考定义占比相关的 p 值（正文 §2.5 引用）不在断言表中，图注不写 p 值。

## 样式约定

- 负号用 ASCII，`axes.unicode_minus=False`；PDF fonttype 42。
- 本图原为 Fig. 4 面板 e；v45（2026-12-21）按第三方对 v42 的审阅移入补充材料，数据表与数值未变。
