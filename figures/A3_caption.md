# Figure 3 (A3)　Uniform dilution: the ranking survives, precision does not

**File** `figures/A3_dilution.png` / `A3_dilution.pdf`（fonttype 42）
**Script** `code/30_dilution_sim.py`
**Sources** `results/dilution/dilution_curves.csv`、`results/dilution/tp_noise_check.csv`、
`results/dilution/k_sigma_fitted_noise.csv`、`results/dilution/real_points.csv`

---

## 图注（English，投稿用）

**Fig. 3　Uniform dilution keeps the endpoint ranking and lowers annotation precision.**
(**a**) Cross-sample Spearman rho (endpoint) under simulated uniform over-calling in the GSE176078
structure. The contamination share k is the same for every sample and increases from k = 0 to k = 0.95.
Solid line: analytic upper envelope, from 1.00 [F10] at k = 0 to 0.995 [F11] at k = 0.95. Dashed line: the
same total amount of error spread unevenly across samples. Dotted line: with cell-level sampling of true
positives, rho is 0.980 [F14] at k = 0 and declines only slightly over the range. Star: observed GSE176078,
rho 0.935 [F01].
(**b**) Simulated per-sample precision (median) along the same dilution, falling to 0.668 [F13] at k = 0.50
and to 0.512 [F12] at k = 0.95, close to the count-based bound 1/(1 + k). Star: observed GSE176078,
precision 0.582 [F02].
(**c**) The same two simulations in the precision–recall plane. Over-calling keeps recall and lowers
precision (0.512 [F12] at k = 0.95); under-calling keeps precision and lowers recall. Both arms keep a
perfect rank correlation by construction when true positives are deterministic; with sampling noise the
corresponding value is 0.980 [F14]. Star: observed GSE176078 (precision 0.582 [F02]); diamond: observed
GSE198732 (precision 0.950 [F05], recall 0.735 [F145]). The two cohorts sit on opposite arms.
(**d**) Cross-sample rho (endpoint) in the GSE176078 structure as the dispersion of k across samples
increases (log-normal sigma, horizontal axis): analytic (dashed) and with sampling noise (solid, shaded band
across simulated cohorts). The contamination share of GSE176078 is held fixed at its observed level. Over
the range shown rho stays close to the observed value 0.935 [F01] and above the conventional pass line.

**Alt text:** Four-panel dilution simulation in the GSE176078 structure. (a) Cross-sample rho stays high, from 1.00 at k = 0 to 0.995 at k = 0.95. (b) Simulated per-sample precision falls to 0.512 at k = 0.95, near the bound 1/(1+k). (c) In the precision–recall plane, over-calling and under-calling form two orthogonal arms while rank stays perfect. (d) rho remains near the observed 0.935 as the dispersion of k increases.

## 中文对照（内部核对，不投）

**图 3　均匀稀释保住终点排序，同时降低注释精度。**
（a）GSE176078 结构下模拟均匀过判时的跨样本终点 Spearman rho。每个样本的污染份额 k 相同，k 从 k = 0 增至 k = 0.95。
实线为解析上包络，k = 0 时为 1.00 [F10]，k = 0.95 时为 0.995 [F11]；虚线为同等总量的误差在样本间不均匀分布；
点线为真阳数按细胞抽样，k = 0 时 rho 为 0.980 [F14]，此后在整个区间内仅小幅下降。星号为实测 GSE176078，
rho 0.935 [F01]。
（b）同一稀释过程下模拟的逐样本 precision（中位）：k = 0.50 时降至 0.668 [F13]，k = 0.95 时降至 0.512 [F12]，
贴近计数上界 1/(1 + k)。星号为实测 GSE176078，precision 0.582 [F02]。
（c）同一两组模拟放到 precision–recall 平面。过判保持 recall、降低 precision（k = 0.95 时为 0.512 [F12]）；
漏检保持 precision、降低 recall。真阳数为确定性时，两支的秩相关都保持为 1（构造性质）；加入抽样噪声后
对应值为 0.980 [F14]。星号为实测 GSE176078（precision 0.582 [F02]），菱形为实测 GSE198732
（precision 0.950 [F05]、recall 0.735 [F145]），两者分居两支。
（d）GSE176078 结构下，k 的跨样本离散度（对数正态 sigma，横轴）增大时的跨样本终点 rho：虚线为解析结果，
实线为含抽样噪声的结果，阴影为模拟队列之间的范围。GSE176078 的污染份额固定在实测水平。在所示区间内，
rho 接近实测值 0.935 [F01]，并位于约定通过线之上。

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
