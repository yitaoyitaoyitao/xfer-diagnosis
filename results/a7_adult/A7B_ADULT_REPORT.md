# A-7b　胰腺队列用成人模型重跑 CellTypist（`31f657dc`）

> 生成：2026-12-16　|　原因：N1 指出 `31f657dc` 供者为 22–77 岁成人（`disease` 全 normal），
> 原 A-7 用的却是 `Fetal_Human_Pancreas`（9–19 周胚胎模型）。
> 本报告只回答一件事：**把模型换成成人的，§2.6 的三个数怎么变。**
> 口径与 A-7 一致：A=作者域（`cell_type`），B=本地 `ruleA`，C=CellTypist 成纤维/基质域；
> 逐细胞 best-match，无 majority voting，无 QC，基因名不动，同一批 19 个 ≥300 细胞的供者
> （另 1 个 D28 因 <300 细胞 skipped）。

## 0　运行记录

| 项 | 值 |
|---|---|
| 脚本 | `code/a7b_adult_pancreas.py`（sha256 `a71a606b…a222e008`）；由 `code/a7_celltypist.py`（sha256 `35fcfe88…`）复制，仅改 MODELS 默认主模型 + 新增 `--model-main/--model-second` |
| 数据 | `~/E/a5_benchmark/raw/31f657dc.h5ad`（121,916 细胞 × 20 供者） |
| 环境 | 远端 Ubuntu（`lan-ubuntu`），Python 3.10.22，CellTypist 1.7.1，Scanpy 1.10.4，AnnData 0.11.4；PCA/leiden 段单线程 BLAS（仅 `MAJORITY_VOTE` 开时执行；CellTypist annotate 本身不在该段内） |
| 命令 | `python a7b_adult_pancreas.py --dataset 31f657dc --root <h5ad> --outdir results/a7_adult/<model> --model-main <model>` |
| 模型文件（`~/.celltypist/data/models/`，md5） | `Adult_Human_Pancreas.pkl` `2320aafd…`；`Adult_Pancreas_Fasolinoetal.2022` `23b96dc6…`；`Adult_Pancreas_Tostietal.2021` `6b2a3f0f…`；`Adult_Pancreas_Muraroetal.2016` `3d5d9985…`；`Adult_Pancreas_Tritschleretal.2022` `7fc7fa5c…`；`Fetal_Human_Pancreas` `7437b7b3…`；`Immune_All_Low` `f0ecbcf5…`（逐模型 md5 已由脚本写入各目录 `*_meta.json`） |
| 模型来源 | CellTypist Organ Atlas – Pancreas（`celltypist.cog.sanger.ac.uk/Resources/Organ_atlas/Pancreas/models/`）。四份单研究模型按命名即 Fasolino 2022 / Tosti 2021 / Muraro 2016 / Tritschler 2022；**合并模型 `Adult_Human_Pancreas` 的内嵌元数据 `source` 为 `TBD`（2023-02-23，details：“cell types from the adult human pancreas”，14 类），其训练集不能从官方元数据确认** |
| 输出 | `results/a7_adult/{combined,Fasolino,Tosti,Muraro}/`（逐供者表、meta、a7_summary 等）；`a7b_model_comparison.csv`（由 `code/a7b_compare.py` 生成）；`curated_agreement.csv`（由 `code/a7b_curated_agreement.py` 生成） |
| 复跑校验 | 2026-12-16 用补丁后脚本重跑胎儿与成人合并模型（`results/a7_fixcheck_fetal/`、`results/a7_fixcheck_adult/`，远端）：19 个 ok 供者全部共有字段与归档产物**逐一相等（0 差异）**，`n_dropped` 全为 0；补丁后单次耗时 164 s / 187 s |

**模型标签检查（运行前）**

- `Adult_Human_Pancreas`：14 类，含 `Activated stellate cells`、`Quiescent stellate cells`；**14 个标签与 `31f657dc` 的 `Curated_annotation` 14 类逐一相同**。
- `Adult_Pancreas_Fasolinoetal.2022`：14 类，含 `stellates`、`immune_stellates`。
- `Adult_Pancreas_Tostietal.2021`：14 类，含 `Activated Stellate`、`Quiescent Stellate`。
- `Adult_Pancreas_Muraroetal.2016`：8 类，含 `mesenchymal`。
- `Adult_Pancreas_Tritschleretal.2022`：12 类全是胰岛内分泌（α/β/δ/PP 亚型），**无任何基质类标签** → 被脚本 FIB 标签断言拒绝运行。
- **逐细胞回判**（`curated_agreement.csv`，3 个抽查供者）：`Adult_Human_Pancreas` 预测标签与 `Curated_annotation` 完全一致率
  AFES448 0.971（34,167 细胞）、D30 0.984（686）、TUM_13 0.974（5,233）；误差几乎全是 acinar 亚型互混
  （Secretory↔Idling、Idling→Ductal），**基质/成纤维标签无互混**。

## 1　主结果（与原 A-7 同口径；19 个 ok 供者）

| 模型 | 发育阶段 / 来源 | n_j | n_pairs | J(A,C) 中位 | rho(A,B) | rho(A,C) | Pooled P(CellTypist) | Δrho |
|---|---|---|---|---|---|---|---|---|
| `Fetal_Human_Pancreas`（原 A-7） | 胚胎 9–19 周 | 15 | 14 | 0.714 | 0.886 | 0.938 | 0.910 | +0.053 |
| `Adult_Human_Pancreas`（合并） | 成体；来源 TBD | 15 | 15 | **1.000** | 0.906 | **1.000** | **0.998** | +0.094 |
| `Adult_Pancreas_Fasolinoetal.2022` | 成体；Fasolino | 17 | 15 | 0.438 | 0.906 | 0.866 | 0.734 | −0.040 |
| `Adult_Pancreas_Tostietal.2021` | 成体；Tosti | 19 | 15 | 0.655 | 0.906 | 0.982 | 0.736 | +0.076 |
| `Adult_Pancreas_Muraroetal.2016` | 成体；Muraro | 15 | 12 | 0.244 | 0.958 | 0.915 | 0.949 | −0.043 |
| `Adult_Pancreas_Tritschleretal.2022` | 成体；Tritschler | — | — | — | — | — | — | 无基质类，未运行 |

> 注：`n_j` = J(A,C) 有定义的供者数（双域皆空时 J 无定义）；`n_pairs` = 三套端点均有定义、进入 rho/precision 的供者数。
> **`rho(A,B)` 各行不同（0.886/0.906/0.958）只因 `n_pairs` 不同（14/15/12），不是 ruleA 变了**——同一 ruleA 在同一批供者上
> 只有一个 rho；跨模型比较请用下方共同 12 供者表（那时五个模型 rho(A,B) 同为 0.958）。
> 上表数值对 19 个 ok 供者中有定义的行走真中位数（J）；`a7b_model_comparison.csv` 的 `own` 行与上表口径一致。

**同一批 12 个供者上的配对比较**（`a7b_model_comparison.csv` 的 `common` 行）

| 模型 | n=12 | J(A,C) 中位 | rho(A,B) | rho(A,C) | P(C) | recall(C) |
|---|---|---|---|---|---|---|
| Fetal | 12 | 0.771 | 0.958 | 0.958 | 0.908 | 0.745 |
| Adult_Human_Pancreas | 12 | 1.000 | 0.958 | 1.000 | 0.9995 | 0.997 |
| Fasolino | 12 | 0.521 | 0.958 | 0.937 | 0.737 | 0.378 |
| Tosti | 12 | 0.740 | 0.958 | 0.986 | 0.932 | 0.929 |
| Muraro | 12 | 0.426 | 0.958 | 0.915 | 0.949 | 0.121 |

## 2　三条读法

1. **成人合并模型几乎把作者注释原样复现，不能当独立验证。** 14 个标签与 `Curated_annotation` 逐一相同；3 个抽查供者逐细胞一致率 97.1–98.4%（误差只在 acinar 亚型互混）；回判 19 个供者中 **11 个非零计数与原注释完全相等、4 个为 0 对 0、其余 4 个差 ≤3 个细胞**（AFES365 −3、AFES448 −1、TUM_13 +2、TUM_25 −2）；J 中位 1.000，rho(A,C)=1.000，合并 precision 0.998（仅 4 FP / 2,202 次 call）。模型元数据 `source: TBD`，**不能断言其训练集就是这四篇**；可证的是它与本队列注释同源/近同源——**in-sample 天花板，不是外部参考**。

2. **「换更好的注释器 rho 不动」不是稳健结论。** 原胎儿模型的 0.938 / 0.910 只是模型网格里的一个点：共同 12 供者上 rho(A,C) 从 0.915（Muraro）到 1.000（合并模型），precision(C) 从 0.737 到 0.9995；Fasolino 的 rho(A,C)=0.937 还略低于同一批供者上 ruleA 的 0.958（其 own 配对集上为 0.866 vs ruleA 0.886）。因此 §2.6 现在那句 *“CellTypist raises precision from 0.262 to 0.909 while rho moves only from 0.885 to 0.938”* **只在胎儿模型下成立**，写成单点证据会被这份网格直接反驳。

3. **成人单研究模型之间差异很大，且存在跨研究误判。** Tosti 模型在 5 个 Tritschler 供者（作者 stellate 0–1 个）上仍 call 出 31–194 个细胞（precision 因此只有 0.736）；Muraro 模型总 call 仅 254 个（TP 241，own recall 0.109、共同 12 供者 0.121），且完全不在 TUM_13/TUM_C1 上 call；Fasolino 模型 recall 0.374。**没有哪个成人模型可以“挑好看的”替换胎儿模型来收尾。**

## 3　对正文与 v2 的直接影响

- §2.6 / Methods 4.4 的胰腺 CellTypist 对照必须改成**模型敏感性网格**（上两表），并明说：
  - 成人合并模型与作者标签同源（14 类标签相同、逐细胞 97–98%），只能作天花板；
  - 胎儿模型是唯一非 in-sample 但**发育阶段不匹配**的胰腺模型；
  - CellTypist（1.7.1 / Organ Atlas）没有既独立于 `31f657dc`、又是成体、又含基质类的胰腺模型——`Adult_Human_PancreaticIslet` 全内分泌无基质类（J≡0），Tritschler 模型同样无基质类，`Cells_Adult_Breast` 代理 J(A,C)=0.059。
- 可保留的主句只能是：“在胰腺，换注释器会同时改变 precision（0.73–1.00）与 rho(A,C)（0.87–1.00；共同 12 供者 0.92–1.00），且可用的成人模型都与本队列同源；因此 **§2.6 的定量主张以肺、结肠为准**，胰腺只作敏感性范围展示并交代发育阶段/同源局限。”
- Table 1 / S8 / §2.2 / §2.3 的“fetal normal / fetal pancreas”仍须全部改为成人正常（来源 [10] Xu 2023 + 四篇原始研究），此点不因本重跑改变。

## 4　边界

1. 四个成人单研究模型来自本队列收录的四项研究，训练集与查询队列在**研究层面重叠**（供者层面很可能重叠）；**没有任何一个成人模型是独立外部真值**；本报告只用于回答“换成人模型后数字怎么动”，不用于主张“CellTypist 验证了作者标签”。
2. 合并模型的 `source` 字段为 `TBD`，正文推荐写 *the CellTypist adult pancreas model reproduces the curated annotation nearly exactly (14 identical labels; 97–98% per-cell agreement in three checked donors) and is therefore an in-sample ceiling rather than an independent reference*，不要写“trained on the same four studies”。
3. `n_pairs` 差异（14/15/12）来自**零分母端点**，不是丢了细胞：作者域或模型域成纤维数为 0 时 `sfrp4_frac1_*` 无定义（胎儿模型在 R237 上 C=0 而作者=1；Muraro 模型在 TUM_13/TUM_C1 上 C=0；R229/R239/R245/R266 作者=0 且两模型皆 0）。全部运行 `n_dropped=0`，细胞集一致。
4. 4 个“作者 0 且模型 0”的 Tritschler 供者 J 无定义，不入 J 中位；它们仍进入 pooled precision 的分母（若模型误 call 则计 FP，如 Tosti 模型）。
5. 2026-12-16 审计补丁后：`a7b` 与 `a7` 同步修了 HVG/PCA/leiden 门控（`MAJORITY_VOTE=False`）、`pos` 对齐 `kept`、`n_dropped`/`model_md5` 落盘；`a7_summarize` 改真中位、表头改 n_ok/n_pairs、单数据集目录不再套用三队列判定。**胰腺数值不变**；结肠未重跑（原 2 个因 HVG loess 抛错被丢的供者 `Wu_2024_Cell.COAD15`、`deVries_2023_Nature.HTO1` 是否回收待 v2 决定，F65/F66/F69 仍为 533 供者旧值）。
6. 本报告、`results/a7_adult/` 与新增脚本已随 2026-12-16 的 `python code/freeze.py --audit` 登记进 `freeze_manifest.json`；146 条断言全部通过。

---

## 复现

```bash
# 远端 ~/E/sfrp4_tnbc101/p2/xfersim
V=~/E/venvs/p2traj/bin/python
$V a7b_adult_pancreas.py --dataset 31f657dc --root ~/E/a5_benchmark/raw/31f657dc.h5ad \
   --outdir results/a7_adult/combined --model-main Adult_Human_Pancreas
$V a7b_adult_pancreas.py --dataset 31f657dc --root ~/E/a5_benchmark/raw/31f657dc.h5ad \
   --outdir results/a7_adult/Fasolino --model-main Adult_Pancreas_Fasolinoetal.2022
$V a7b_adult_pancreas.py --dataset 31f657dc --root ~/E/a5_benchmark/raw/31f657dc.h5ad \
   --outdir results/a7_adult/Tosti --model-main Adult_Pancreas_Tostietal.2021
$V a7b_adult_pancreas.py --dataset 31f657dc --root ~/E/a5_benchmark/raw/31f657dc.h5ad \
   --outdir results/a7_adult/Muraro --model-main Adult_Pancreas_Muraroetal.2016
$V a7b_curated_agreement.py --root ~/E/a5_benchmark/raw/31f657dc.h5ad \
   --donors D30,AFES448,TUM_13 --out results/a7_adult_check/curated_agreement.csv
# 本地（paperA_xfer_diagnosis/）
python code/a7_summarize.py --dir results/a7_adult/combined --outdir results/a7_adult/combined \
   --runner code/a7b_adult_pancreas.py
python code/a7_summarize.py --dir results/a7 --outdir results/a7          # 三队列主表
python code/a7b_compare.py                                               # 模型对比表
```
