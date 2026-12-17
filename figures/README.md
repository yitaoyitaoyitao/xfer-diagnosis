# figures/（Paper A）

此处存放 Fig. 1–6，出图顺序即叙事顺序（见 `../PLAN.md` §4）。**投稿图号 = 文件名序号**：
`A1`→Fig. 1，`A2`→Fig. 2，依此类推。6 张图全部进正文。

## 写作自检（元信息区，以下不参与编号判定）

本文件是内部索引与出图纪律，不投。下列条目中的「一律」「必然」等词是操作要求，不是机制断言；
正文与图注仍须遵守 R5（机制句必须带失效条件）。

| 文件 | 正文图号 | 内容 | 状态 | 图注 |
|---|---|---|---|---|
| `A1_problem.pdf` | **Fig. 1** | a **图内表格**：两队列 rho 几乎相同而错误方向相反，靠调用比区分；b 176078 逐样本精度分布；c 稀释曲线（rho 近乎不动、精度贴 1/(1+k)）；d 同批模拟点在 rho–precision 平面 | ✅ 已成图（源 `../code/34_figA1.py`） | `A1_caption.md` |
| `A2_rho_precision.pdf` | **Fig. 2** | a **队列级** rho–precision（三队列实测点 + 过判/漏检模拟曲线，标 P=0.60 与 rho=0.85）；b **逐样本** ratio（对数）–实测 precision，叠 1/ratio 上界 | ✅ 已成图（源 `../code/32_figA2.py`；数据 `../results/dilution/A2_points.csv`） | `A2_caption.md` |
| `A3_dilution.pdf` | **Fig. 3** | 均匀稀释：a rho（解析 / 不均 / 含 TP 噪声三线）；b precision 沿稀释下降；c P–R 平面两臂正交；d rho 对 k 的跨样本离散 | ✅ 已成图（源 `../code/30_dilution_sim.py`） | `A3_caption.md` |
| `A4_coupling.pdf` | **Fig. 4** | 方向耦合 6 面板：a 实测 μ–真实占比；b rho–β（含 TP 噪声）；c 丰度偏差 = 2β/ln2 恒等式 + 实测锚点；d 状态偏差反向；e 零效应假证书率；f 决策格（模式 × 符号） | ✅ 已成图（源 `../code/31_coupling_sim.py`；面板 e 已与 `null_fpr.csv` 逐点核对，见下） | `A4_caption.md` |
| `A5_benchmark.pdf` | **Fig. 5** | a **30 单元双半热图**（左 rho / 右 pooled precision，共用色标，三处黑框标方向相反的反例）；b 实测 rho 对每供者目标细胞数 + 零错判门控的中心区间；c 30 单元 rho–precision 散点按规则分色 | ✅ 已成图（源 `../code/33_figA5.py`；数据 `../results/a6/`、`../results/coupling/reporting_standard/`） | `A5_caption.md` |
| `A6_workflow.pdf` | **Fig. 6** | a 四支决策（D1–D4）+ 唯一结论「便宜的只有排除」+ 右侧两条注记；b 两条计数界的活性随 ratio 的符号切换；c 第三条界的操作代价随阈值变化 | ✅ 已成图（源 `../code/35_figA6.py`） | `A6_caption.md` |

## 投稿前已核对的两件事（Fig. 4 面板 e）

1. **面板 e 与冻结表逐点一致（2026-12-15 核对，原「待重绘」warning 已撤销）**。`31_coupling_sim.py` 画的是
   `results/coupling/null_fpr.csv` 的 `rho_pass_and_sig` 列；过判结构（GSE176078）整条曲线最高 33.0%
   （β=+0.35），并非「接近全部」；漏检结构（GSE198732）最高 97.0%（β=+0.35），β=−0.35 为 96.7%。
   从 `A4_coupling.png` 面板 e 的坐标框按像素反读 2×13 个点，与表逐点一致（非陡变段 ≤0.2 个百分点；
   陡变段差异来自连线穿过采样列与坐标裁剪，按 marker 半径还原后一致）；重跑 31 的 PNG 与当前图逐字节相同。
   此前记录的「图与表不一致」应属更早一轮绘图版本，现图无须重绘。
2. **Fig. 4 面板 e 中漏检结构的最高值只在单一耦合强度处成立**（对应断言 F26–F28，即正文引用的那个值）。
   正文与摘要均按「单一结构、单一耦合强度」引用，图上若加标注也须写明这一条件，不得写成曲线的一般峰值。

## 出图纪律

- 负号一律写 ASCII，并设 `axes.unicode_minus=False`；PDF 用 `fonttype 42`。远端字体不含 unicode minus，
  若把负号写成排版字符，图上的刻度会显示成方框。
- 图上数值一律读自 `../results/`，脚本不手写结果数字（轴标签与图例文字除外）。
- 图注中每个数值都要带 `[Fn]`，且该编号必须已在 `../FREEZE.md` 中冻结；未冻结的数值不写进图注，
  只在图注末尾的「已知缺口」里说明存在但未登记。
- 图注检查：`python ../code/check_writing.py --dir figures`（与正文同一套紧邻规则）。
- 阈值计数（低于与等于该线各多少例）一律由 `../code/a_stats.py` 的 `prec_cut_text()` 生成，**不得手写**——
  26 例里有一个样本恰好落在线上，取严格小于与取小于等于相差一例，两图分头数必然对不上。
- Fig. 1b / 2b 画的是全部 26 个测序样本，其中低于 20 细胞供者下限的 3 例画成**空心点**；正文与 Methods 报的是
  23 位保留供者。两处口径不同，图注已显式写明，不得互相替换。两种口径的关键数字均已冻结：n=26 的
  rho 0.867（F170）、合并 precision 0.573（F171）对 n=23 的 rho 0.935（F01）、合并 precision 0.628（F47）。
