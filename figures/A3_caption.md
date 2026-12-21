# Figure 4 (A3)　Uniform dilution: the ranking survives, precision does not

**File** `figures/A3_dilution.png` / `A3_dilution.pdf`（fonttype 42）
**Script** `code/30_dilution_sim.py`
**Sources** `results/dilution/dilution_curves.csv`、`results/dilution/tp_noise_check.csv`、
`results/dilution/k_sigma_fitted_noise.csv`、`results/dilution/real_points.csv`

---

## 图注（English，投稿用）

**Fig. 4　Uniform dilution keeps the endpoint ranking and lowers annotation precision.** (**a**) Cross-sample Spearman rho (SFRP4 endpoint; Methods 4.3) under uniform over-calling in the GSE176078 structure; the contamination share is constant across samples. Solid line: analytic envelope, 1.00 [F10] without contamination to 0.995 [F11] at the highest level. Dashed line: the same total error spread unevenly. Dotted line: with cell-level sampling of true positives, rho is 0.980 [F14] at the start and declines slightly. Star: observed GSE176078 (rho 0.935 [F01]). (**b**) Simulated median per-sample precision over the same dilution, falling to 0.668 [F13] at half range and 0.512 [F12] at the highest level, near 1/(1+k). Star: observed GSE176078 precision (0.582 [F02]). (**c**) Precision–recall plane: over-calling keeps recall and lowers precision; under-calling keeps precision and lowers recall. Stars: observed GSE176078; diamond: GSE198732 (precision 0.950 [F05], recall 0.735 [F145]). (**d**) Cross-sample rho as the dispersion of contamination across samples increases; rho stays near the observed 0.935 [F01] and above 0.85 [F252].

**Alt text:** Four-panel dilution simulation in the GSE176078 structure. (a) Cross-sample rho stays high, from 1.00 [F10] to 0.995 [F11] at the highest contamination level. (b) Simulated per-sample precision falls to 0.512 [F12], near the bound 1/(1+k). (c) Precision–recall plane with over- and under-calling arms. (d) Rho remains near the observed 0.935 [F01] as contamination dispersion increases.

## 中文对照（内部核对，不投）

**图 4　均匀稀释保持终点排序但降低注释精度。**（a）GSE176078 结构下均匀过判的跨样本 Spearman rho（SFRP4 终点；Methods 4.3），污染份额在样本间恒定：实线为解析包络（无污染 1.00 [F10] 至最高档 0.995 [F11]），虚线为同量误差的不均匀分布，点线为含逐细胞真阳抽样（起点 0.980 [F14]，随后仅缓降）；星号为实测 GSE176078（rho 0.935 [F01]）。（b）同一稀释下模拟逐样本中位精度，半程降至 0.668 [F13]、最高档降至 0.512 [F12]，接近 1/(1+k)；星号为实测精度 0.582 [F02]。（c）精度–召回平面：过判保召回降精度，漏检保精度降召回；星号为 GSE176078，菱形为 GSE198732（精度 0.950 [F05]、召回 0.735 [F145]）。（d）跨样本 rho 随污染分散度增加；rho 接近实测 0.935 [F01] 且高于 0.85 [F252]。

---

## 图上每个数字的出处

| 图上元素 | 来源 | 断言 |
|---|---|---|
| a 解析包络两端 | `dilution_curves.csv`（model=over，level 取两端）· `rho_endpoint_median` | F10、F11 |
| a 含噪地板 | `tp_noise_check.csv`（model=over_noise，level=0）· `rho_endpoint_median` | F14 |
| a 实测星号 | `real_points.csv` · `rho_endpoint` | F01 |
| b 精度曲线 | `dilution_curves.csv` · `precision_median`（level 取两端与中点） | F13、F12 |
| b 实测星号 | `real_points.csv` · `precision_median` | F02 |
| c 过判臂终点 | 同 b | F12 |
| c 两个实测点 | `real_points.csv` | F02、F05、F145 |
| c 含噪地板 | 同 a | F14 |
| d 实测水平线 | `real_points.csv` | F01 |

## 已知缺口

1. **图例中的 sigma = 0.54 与 k = 0.72 未冻结**：前者是拟合得到的 k 的离散度，后者是 GSE176078 的隐含污染份额
   （`real_points.csv` 的 `k_implied`，取两位小数）。图注不引用这两个数。
2. **面板 c 图上标注的模拟工作点**中，只有 precision 的两个值已冻结（F12、F13）；recall 的值按构造等于
   parity 或保留比例，未单独登记。
3. **面板 c 的两条水平参考值**（确定性构造值、含噪地板）中，只有含噪地板已冻结（F14）。

## 样式约定

- 负号用 ASCII，`axes.unicode_minus=False`；PDF fonttype 42。
- 解析曲线与含噪曲线同时画出：只画解析曲线时 rho 近乎水平，读者会误以为它对污染没有反应。
- 图上数值读自 `results/`，图注中的每个数值都带 `[Fn]`，未冻结的数值不进图注。
