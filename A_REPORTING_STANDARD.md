# Paper A · 报告标准（A 项交付）

> 生成日期：2026-12-13 16:50
> 修订：**2026-12-21（v39 同步）**——界限结构改为「两条计数上界（B1/B2）+ 一个容斥下界（B4，需第三计数 N_i）+ 一个依赖假设的诊断量（B3′）」；R0 纳入逐供者 N_i 与绝对计数；D2 由「排除」改为「标记待核查」；§10 换成终稿摘要。数值均带断言编号，对应 `FREEZE.md`。
> 定位：把「rho 不能当合格证」从**批评**改写为**可报告量的检查清单（阈值为暂定内部值）**
> **v41（2026-12-21，按 v40 审阅 M3 降级）**：本文件是**应报告量的检查清单**，不是已验证的报告标准；R1 哨兵（0.85–1.30）与 R2/D3 的 0.15/0.5 都是内部标定集上的**暂定工作值**，未经外部验证，不作为推荐操作点；只有 B1/B2 上界与 B4 容斥下界是无需标定的精确陈述。
> **v43（2026-12-21 同步）**：参考术语改为「fibroblast/CAF-like stromal compartment」（Methods 4.1/4.7 的参考集含 stellate、pericyte、mesenchymal、stromal 标签；较窄的仅 fibroblast/CAF 参考未评估）；零调用供者纳入区室占比 rho（全部保留供者，以占比零计入；KPMP ruleC 0.230 [F423]）；摘要 Background 与 §10 已同步。
> **v46（2026-12-21 同步）**：题目改为「High donor-level rank concordance can conceal annotation error and quantitative bias in single-cell compartments」；摘要按「定量保真度」主线整篇改写并与 §10 同步；新增参考标签构成表（Additional file 6, Tables S18–S19）、更窄 fibroblast/CAF 参考敏感性（Table S20–S23：结肠 271/588 位供者保留，5 个窄参考单元的 endpoint rho 全部过 0.85 线但每条规则合并精度下降，簇级规则 0.582 [F823] 低于 0.60 线；肺 15/18 位，胰腺 0/20 位）与阈值定位说明（0.85 为内部工作线，仅用于供者层 pseudobulk 相关；投影工具的单细胞相似度阈值更低）；「fibroblast/CAF-like stromal compartment」的窄参考不再写作未评估。
> 配套：`PLAN_V2.md` §1 的 C1/C5；脚本 `code/a_std_sim.py`；数值表 `results/coupling/reporting_standard/`，下界与份额 `results/v37_review/inclusion_exclusion_summary.csv`、`review_v38_support.csv`
> 一句话：**廉价的只有「上界」与「排除」，没有「证明」。标榜自己是「证明」的指标（rho）既不便宜也不成立；下界也能算，但它需要一个第三计数，而且常常很弱。**

---

## 0　核心设计：两条计数上界、一个容斥下界、一个条件性诊断

现行做法用 Spearman rho 做**合格证**（把「通过/不通过」作为二值结论）。这一节说明为什么合格证在信息上不可能，以及能替代它的东西是什么形状。

设 `called` = 规则判出的细胞数，`author` = 参考注释的目标细胞数，`TP` = 两者交集，`N` = 该供者的**全部细胞数**。恒有 `TP ≤ min(called, author)`，且由包含–排除 `TP ≥ called + author − N`。

| 界 | 公式 | 需要什么 | 方向 |
|---|---|---|---|
| **B1** | `precision = TP/called ≤ author/called = 1/ratio` | 只要两个计数 | 精确上界（过判侧） |
| **B2** | `recall = TP/author ≤ called/author = ratio` | 只要两个计数 | 精确上界（漏检侧） |
| **B3′** | `precision ≤ 1 − purity_out + δ`，`δ = 0.01`（90% 覆盖）/ `0.08`（全部） | 表达矩阵 + **与门控面板互斥**的 marker 面板，**且该面板覆盖本地主导的非目标谱系** | **依赖假设的诊断量**（读数高时可标记待核查，**不是界**） |
| **B4** | `TP_i ≥ max(0, called_i + author_i − N_i)`（逐供者）；`TP ≥ Σ_i max(0, ·)` | 三个计数：called、author、**逐供者总细胞数 `N_i`** | **容斥下界** |

（`purity_out` = 被判出细胞中由**独立 marker 面板** argmax 判为**非目标谱系**的比例；这些细胞几乎必然是 FP。**不能用「≥1 个 marker 阳性」的单标记并集**——它在真成纤维细胞自身上的地板是 0.25–0.45，远高于阈值，见 `A_R2_CALIBRATION.md` §3.2。）

**只用两个计数，能得到的只有上界；下界需要第三个计数。** 这个第三计数就是逐供者总细胞数 `N_i`：它直接取自表达矩阵，**不需要逐细胞标签**。`called_i + author_i > N_i` 时逐供者下界为正——条件是**两域的计数之和超过该供者总数**，并**不要求单个域各自覆盖大部分样本**。池化层面 `called + author ≤ N` 时池化下界为零，只有逐供者正部之和才可能非零。

终稿（v39 §3.2）把这套结构量化如下（断言见 `FREEZE.md`）：

- 在全部 30 [F601] 个成纤维/CAF 单元里，池化层面 `called + author ≤ N` 都成立，池化下界为零；逐供者正部之和在 11 [F600] 个单元为正，但作为 precision 下界至多 0.235 [F602]。
- 下界可以非平凡，但**非平凡性来自目标谱系占样本大部分，而不是标注质量更好**：肾 `ruleA` 的判出域与参考域分别占全部细胞的 50.5% [F633] 与 75.0% [F634]，两域计数之和在 63 [F635]/73 位供者中超过供者总数，逐供者求和得 TP ≥ 58,961 [F605]（池化 precision ≥ 0.531 [F606]，recall ≥ 0.358 [F607]）；PBMC `ruleC` 得 TP ≥ 812,318 [F608]（precision ≥ 0.691 [F609]，recall ≥ 0.923 [F610]，两域占比 94.4% [F638] 与 70.7% [F639]）。10 [F603] 个非 CAF 单元的下界全为正，precision 下界 ≥ 0.291 [F604]。
- 因此终稿的措辞是：**「一组廉价上界、一个在计数之和超过供者总数时为正的容斥下界、以及若干预警信号（warning signals），不是合格证」**。

**B3′ 的三个附加条件（2026-12-13 两次补，见 `A_R2_MECHANISM.md`、`A_R2_AMBIENT.md`）；它们决定的是这个读数能不能用，而不是它是不是界**：

1. **δ 只在面板覆盖了本地主导非目标谱系时有效。** 未覆盖时（如胰腺的腺泡细胞、肺的肺泡上皮不在面板里），`purity_out` 会低估污染 2–3 倍，δ 不可知，B3′ 作废，只能报读数不出界。
2. **读数只能是单侧的。** 低估只让「合格」显得比实际好，不会让「不合格」显得比实际好。因此 `purity_out ≥ 0.5` 可判不合格（132 个组合中 18 个，**18/18 的 precision < 0.5，零误报**）；`purity_out` 低**不能**判合格。
3. **δ 的取值按面板 × ambient 分三档，不得混用**（`A_R2_AMBIENT.md` §3.5、§5）：

   | 配置 | 前置条件 | δ（90% / 全部） |
   |---|---|---|
   | AUDIT 面板（28 基因） | — | **0.007 / 0.08**（不变） |
   | AUDIT2 扩展面板 + ambient 扣除 | ① `ambient_level_dom ≤ 1.5%` 且 ② `target_panel_silent_frac ≤ 5%` | **0.05 / 0.05**（实测 δ90 4.3–6.9 pp） |
   | AUDIT2 扩展面板 + ambient 扣除 | 两条件任一不成立 | **作废**，不得出界；须回落 AUDIT 面板并写明 `b`、`π₀` 实测值 |

   理由：扩展面板的剩余地板有硬下界 ≈ 目标面板静默率（胰腺中位 13%，个别供者 35%；肺 1.7%），静默细胞被误判率 0.59–1.00，**任何 ambient 估计都扣不掉**（oracle 与实测逐项相同）。所以「扩展面板能不能用」不是调参问题，是两个可测量的前置条件问题。

**B3′ 已经不是界，而是依赖假设的诊断量。** 它的 δ 依赖面板覆盖、ambient 与静默率，这些是假设而不是可观测的恒等式；终稿因此写明：off-target fraction reading R2 「is an assumption-dependent diagnostic, not a bound」（Fig. 6a 注记、§3.2 末段）。它仍可作单侧预警（≥0.5 标记待核查，18/18），但不得写成 precision 的下界。

**没有 N 时，两个计数只给上界。** 在只有两个计数的情形下，没有任何可观测量能给出 `precision` 的下界——「判出来的细胞里有多少是对的」只能靠外部真值或第三个计数回答。`N_i` 把集合论下界带进来，不依赖任何 marker 假设；它的代价是**常常很弱**：在 CAF 家族里池化下界在 30 [F601] 个单元全为零，逐供者正部至多 0.235 [F602] 的 precision 下界。任何声称能从两个计数给出这个下界的统计量，要么在算上界（如 `1/ratio`），要么在算别的东西（如 rho）。

**因此本标准的形态是「标记待核查」**：便宜地标记出需进一步核查的迁移（哨兵读数、下界），把「可用」留给真正的验证（标签、参考计数、或湿实验）。这不是保守，这是唯一诚实的写法。

> 两条上界还有一条便利性质：`ratio` 落在 1 的哪一侧，决定哪一条界是「活的」。
> `ratio > 1` → B1 紧（过判），B2 平凡；`ratio < 1` → B2 紧（漏检），B1 平凡（`1/ratio > 1`，不含信息）。
> 所以 **ratio 的符号本身就报告了失败方向**，而 rho 对这个方向完全无感（见 §6 的第一对走例）。

---

## 1　适用范围

**适用**：把某个细胞类型判定规则（门控阈值、marker 组合、聚类后 bulk 相关、自动注释器输出）从一个队列/平台/组织迁移到另一个，并需要在无标签情形下报告「这次迁移能不能用」。可用的数据按三层分（图 6a 的 D1–D4）：逐细胞标签；只有参考计数（半标签）；只有表达矩阵。`N_i` 与绝对 `called`/`author` 计数取自表达矩阵与参考计数，**不需要逐细胞标签**，所以容斥下界属于 D2 层级就能做的报告项。

**不适用**：
- 有完整逐细胞真值时——直接报 precision/recall，不需要本标准；
- 目标是「发现新细胞类型」——本标准只检查「判得对不对」，不检查「该不该有这个类型」；
- 单细胞悬液之外的模态（空间、bulk 去卷积）需要另改 B3′（off-target 诊断）的形式。

---

## 2　必报四项

| 编号 | 量 | 定义 | 数据要求 | 备注 |
|---|---|---|---|---|
| **R0** | `n_donors`、**每样本目标细胞数**（中位与范围）、**逐供者总细胞数 `N_i` 与绝对计数**（`called_i`、`author_i`；一个绝对计数配调用比即得另一个） | — | `N_i` 与绝对计数取自表达矩阵与参考计数，不需逐细胞标签 | **必须报**：B1/B2 的区间宽度、rho 的抽样地板都由供者数与每样本目标细胞数决定；**`N_i` 与绝对计数是把两计数上界变成容斥下界（B4）的第三计数**，缺它则 §0 的下界不可算。终稿 §3.3 把 R0 定义为：供者数、每供者目标细胞中位与范围、`N_i`、绝对 called/reference 计数 |
| **R1** | `ratio_i = called_i / author_i` | 逐样本；**合并值**（`Σcalled/Σauthor`）与**中位**并列 | 参考计数（半标签） | 合并与中位可差一个量级（胰腺 `ruleB`：ratio 合并 6.63 / 中位 1.01；precision 合并 0.135 / 中位 0.869），只报一个会误导 |
| **R2** | `purity_out`、`purity_in`、**`panel_lineages`**、**`dominant_offtarget`**、**`ambient_level_dom`**、**`target_panel_silent_frac`** | `purity_out`：判出细胞中由**独立面板**（与门控面板零基因重叠）argmax 判为非目标谱系、且领先 > 0.05 的比例；`purity_in`：判出细胞中表达 ≥2 个目标谱系（除门控 marker 本身）marker 的比例；`panel_lineages`：面板覆盖哪些非目标谱系（基因级清单）；`dominant_offtarget`：参考注释中数量最多的非目标谱系，**以及面板是否覆盖它**；`ambient_level_dom`：主导谱系面板在非表达参照群里的 UMI 占比**均值**（绝对值，不要用 fib/sentinel 比值——分母小到 0.0001% 时比值会给出 8.0 这种无意义的数）；`target_panel_silent_frac`：参考队列真目标细胞中目标面板分数 ≤0 的比例 | 仅表达矩阵 | 无标签可用；是 B3′（**依赖假设的诊断量，不是界**）的唯一来源。**面板互斥是硬要求**，否则指标与门控同源、且被 ambient 抬高（肺真成纤维地板 0.449）。**后四项也是硬要求**：不报面板覆盖、本地主导谱系、ambient 水平与静默率，`purity_out` 的读数就无法解释（同一条 0.15 在肺上灵敏度 100%、在胰腺上 76%，原因全在这四项；地板的下界 ≈ 静默率，见 `A_R2_AMBIENT.md` §4.1）。终稿 §3.3 的 R2 还强调：面板未覆盖本地主导谱系时，低读数不构成证据 |
| **R3** | `d_i = p̃_i − p_i` 及其中位/IQR | 端点位移；分解为 `k`（污染份额）、`q_fp`（错判细胞的阳性率）、`p_tp`（正确调用细胞的阳性率） | **逐细胞参考标签** + 表达矩阵 | **只在 D1 可得**：参考计数单独识别不了 `q_i` 与 `p_i`，故 D2 不可得；**这是替代 rho 的量**，见 §5 |

`ratio` 与 `d` 必须**逐样本**报，不接受只给一个汇总数：本文的核心事实是跨样本异质，任何汇总都会把它抹掉。

---

## 3　两条哨兵阈值（推导，不是拍的）

设可接受目标为 **precision ≥ 0.75 且 recall ≥ 0.75**。由 B1/B2：

| 哨兵 | 取值 | 推导 |
|---|---|---|
| 上界 | `ratio ≤ 1.30` | 由 B1，`ratio > 1.333` ⇒ `precision < 0.75`。取 1.30 作为 1/0.75 的保守取整 |
| 下界 | `ratio ≥ 0.85` | 由 B2，`ratio < 0.75` ⇒ `recall < 0.75`；取 0.85 使「宣称 recall=0.75」时留 10 个点的余量 |
| 纯度 | `purity_out ≤ 0.15` | **实测标定**（肺+胰腺 27 供者 / 132 组合，`A_R2_CALIBRATION.md`）：t=0.15 时肺过关组 0% 不合格（灵敏度 100%）、胰腺 21% 不合格（灵敏度 76%），合计 9% 漏检、9% 假性取消；AUC 0.975。注意**不是**由 B3 推出：指标对真实污染是**压缩**的，且压缩率跨队列不可移植（肺 0.90、胰腺 0.39），故解析值 `1 − 0.75 = 0.25` 会放行不合格单元（`A_R2_MECHANISM.md` §1、§4.1） |

**必须写明这三条是必要非充分条件**：落在区间内 **不**意味着 precision/recall 达标，只意味着**没有被标记**。正文若写成「ratio 在 0.85–1.30 之间即为合格」，就是把上界当成了证书——与本文批评的错误同型。反过来，**出哨兵也只是预警信号（warning signal）而非严格排除**：上哨兵是 1/0.75 的保守取整，下哨兵在 0.75 上留了 10 点余量，池化比刚好落在哨兵外仍可能与 precision 和 recall 达到 0.75 [F254] 的报告目标相容。终稿因此把两哨兵读作「标记待核查（flag for further checks）」，并且对**池化** ratio 读数（逐供者中位只作描述，不与哨兵比对）。

---

## 4　决策规则（按数据可得性分四支）

| 情形 | 能报什么 | 结论怎么下 |
|---|---|---|
| **D1** 有逐细胞标签 | R0–R3 全部 | 直接报 precision/recall；本标准只作一致性核对 |
| **D2** 有参考计数、无标签 | R0（含 `N_i` 与绝对计数）、R1、R2（若面板覆盖），以及逐供者容斥下界 B4；**R3 不可得**（`k_i`、`q_i`、`p_i` 需逐细胞参考标签） | 池化 `ratio` 出哨兵 或 `purity_out ≥ 0.15` [F250] → **标记为需进一步核查（flag, further checks）**，不是严格排除；下界为正（`called_i + author_i > N_i`）时把下界一并报出——它不依赖任何 marker 假设；否则 → 「未被标记」，并明写「precision 的下界只在计数之和超过供者总数的供者上为正，且常常很弱（CAF 家族 30 [F601] 个单元的池化下界全为零）」 |
| **D3** 无参考计数、有表达矩阵 | R0、R2 | 只能出 B3′。`purity_out ≥ 0.5` → **判不合格**（该区间 18/18 零误报）；`0.15 ≤ purity_out < 0.5` → 「疑似不合格，需本地标定」；`purity_out < 0.15` 且面板覆盖了本地主导谱系 → 「无可用证据」；**面板未覆盖主导谱系时，任何低读数都不构成证据** |
| **D4** 两者都没有 | — | 端点比较**不可识别**。必须明写这句话，不得用 rho/p 值替代 |

D3/D4 是绝大多数已发表工作的真实处境。**本标准对 D3/D4 的回答是「你不能说成功」，而不是「你失败了」**——这个区别决定了它能否被领域接受。D2 里只有在下界为正时才报下界的数字；为正时，它是唯一不依赖 marker 面板假设的定量保证（肾 `ruleA` 与 PBMC `ruleC` 的例子见 §0）。

---

## 5　rho 的位置：可报，但不得作判据

rho 不禁止报告，但报它必须同时满足两条：

1. 附 `n_donors` 与**每样本目标细胞数**（R0）；
2. 附**纯抽样噪声下的 95% 区间**（`k=0`、无错判、只有端点估计误差），并检查 0.85 是否落在区间内。

抽样地板（`code/a_std_sim.py`，seed=0，2000 次/格，`p ~ U(0.05,0.35)`，`k=0`）：

| 每样本目标细胞数 | n=9 | n=12 | n=15 | n=20 | n=30 |
|---|---|---|---|---|---|
| 50 | 0.44–0.97 | 0.51–0.96 | 0.59–0.95 | 0.65–0.94 | 0.71–0.92 |
| 100 | 0.59–0.98 | 0.68–0.98 | 0.73–0.97 | 0.78–0.96 | 0.82–0.95 |
| 200 | 0.73–1.00 | 0.79–0.99 | 0.83–0.98 | 0.85–0.98 | 0.89–0.97 |
| 500 | 0.83–1.00 | **0.88–0.99** | 0.90–0.99 | 0.92–0.99 | 0.94–0.99 |

读法：**即使判得 100% 正确（k=0），n=12、每样本 200 个目标细胞时，rho 也可能只有 0.79。** 此时 `rho ≥ 0.85` 这条线把「完全正确」与「明显失败」混在同一区间里——它没有分辨力。

推论（这条要写进正文）：**rho 的分辨率由「每样本目标细胞数」决定，不由 `n` 单独决定。** 低于 200 个目标细胞/样本时，`n` 加到 50 也救不回 0.85 线（0.75–0.91）。此前写的「n=12–15 时 ±0.15–0.30」是这套配置的一个特例，必须改成上面这张表的形式。

### 5.1　把本项目的四个队列放进这张表（**这是本文最有力的一段**）

按各队列**真实的逐样本目标细胞数**重算（`results/coupling/reporting_standard/cohort_floor.csv`，2000 次/队列）：

| 队列 | n | 目标细胞中位（范围） | 无误差地板（95%） | 实测 rho | 实测值是否在地板内 |
|---|---|---|---|---|---|
| GSE176078 | 23 | **180**（21–1291） | 0.76–0.97 | 0.935 | **是** |
| GSE198732 | 26 | **326**（48–3318） | 0.87–0.98 | 0.899 | **是** |
| 肺 `01ff5cf0` | 15 | **128**（33–547） | 0.71–0.97 | 0.468 | 否（远低于下界） |
| 胰腺 `31f657dc` | 12 | **87**（21–811） | 0.58–0.97 | 0.939 | **是** |
| 结肠 `05a8c945` | 285 | **250**（20–8506） | **0.955–0.977** | 0.879–0.983 | **1/5 越过上界**（`ruleA` 0.983） |

> **最后一行的口径不同，必须单独读**：前四行的地板用固定区间 `p~U(0.05,0.35)`；结肠的 p 铺到 0.705 且大量取 0，用固定区间会低估地板。该行改用**实测 p 固定、只重抽端点**（`rho_floor_observed_p.csv`），与前四行不是同一构造，**不可逐格比较半宽**。若用同一口径重算前四行：肺 0.732–0.961、胰腺 0.401–0.960，结论方向不变。

两句话，都不需要额外假设：

1. **`0.899 / 0.935 / 0.939` 三个值全部落在「一次完全正确的迁移」也会产生的区间内。** 其中 `176078` 已确知过判 72%、`198732` 已确知漏检 26%——**rho 连「迁移确实不完美」这件事都报不出来**（`176078` 的 `1−0.935 = 0.065`，远小于该队列地板的下半宽 0.10）。这不是「rho 判错了」，是它在这些样本量上**没有上行分辨力**。
2. **`0.468` 反而落在地板之外**——rho 有下行分辨力，能察觉严重的位次打乱。但那一次打乱的来源是 `k` 的跨供者离散（`KNUH12` 一个供者把 `k` 推到 2.28），而该队列的 precision 是 **0.753**，并不坏。所以「rho 能拒绝」也不等于「rho 的拒绝关于正确性」。

→ 合起来才是完整的表述：**rho 只有下行分辨力，且它的下行信号与正确性无关。** 这比「rho 不可靠」精确得多，也直接推出了本标准的形态（标记待核查，§0）。

> **n=285 之后要补一句**（否则上句会被审稿人用结肠挡回来）：**上行分辨力不是「没有」，而是「随 n 恢复」**。n≤26 时地板上界被顶到 0.96–0.98，任何实测都越不过去；n=285 时地板收窄到 [0.955, 0.977]，`ruleA` 0.983 越过了 0.015。**但越过的那个单元精度是 0.842，低于同队列里没越过的 `ruleC`（0.951）。** 所以准确的说法是：「上行可分辨 ≠ 上行有信息」——rho 恢复的是**排序的可测性**，不是**精度的可测性**。归一化到地板后，15 个单元的 rho 超出量与 precision 的秩相关是 **−0.06**。

> 注意 `GSE198732` 那一行：地板下界 0.87 高于 0.85 阈值，这是四个队列里唯一一个「0.85 线本身有意义」的情形；但因为目标细胞多（326），它的地板最窄。**阈值是否有意义取决于每样本细胞数，不取决于 n**——这一句必须写进正文，否则审稿人会以为我们在说「rho 一律无效」。

**替代 rho 的量是 `d`（R3）**，不是任何 rho 的变形。理由：`d_i` 逐样本可解释（「这个样本的端点被推偏了 −0.08，基数 0.25，即衰减 32%」），且其**离散度**直接决定秩是否被打乱——而秩相关只是这件事的一个派生汇总。报 `d` 的中位与 IQR，读者自己就能判断端点比较还能不能做；报 rho，读者得到的是一个 n 依赖的二值印象。

> `results/coupling/reporting_standard/displacement_units.csv` 给出 10 个单元的 `sd(d)/sd(p)`；扩到 15 单元后该量写在 `rho_floor_observed_p.csv`。
> **修订（15 单元）**：本段原写「不要用它当预测器」，依据是 `sd(d)/sd(p)` 0.59 的单元 rho 0.939、0.81 的单元 rho 0.684 这一对反例。加到 15 个单元后**该说法要收回**：`rho ≈ 1.231 − 0.672·(sd(d)/sd(p))`，**R² = 0.81**，Spearman **−0.893（p<1e-5）**；0.59/0.939 那一格是正向离群点（预测 0.834，残差 +0.105）。
> **但结论不变，只是理由换了**：`sd(d)/sd(p)` 能预测 **rho**，预测不了 **precision**——`rho ≈ f(sd(d)/sd(p))` 而 `P ≈ g(mean(d))`，两个量分居位移的「离散」轴与「幅度」轴。所以「用 rho 替代 d」依然错，错在**用离散量替代幅度量**，而不是错在「rho 不可预测」。

---

## 6　四个走例（真实数字，直接可进正文）

| 队列 / 规则 | R0（n / 目标细胞中位） | ratio（合并/中位） | 上界结论 | 实测 precision | 实测 recall | rho |
|---|---|---|---|---|---|---|
| GSE176078 / 双轨门控 | 23 / 180 | 1.72 / 1.72 | B1：`precision ≤ 0.582` | **0.582** | 1.00 | 0.935 |
| GSE198732 / ruleA | 26 / 326 | 0.78 / 0.78 | B2：`recall ≤ 0.781` | 0.950 | **0.735** | 0.899 |
| 肺 `01ff5cf0` / ruleA | 15 / 128 | 1.30 / 1.19 | B1：`precision ≤ 0.773` | 0.753 | 0.975 | 0.468 |
| 胰腺 `31f657dc` / ruleB | 12 / 87 | **6.63 / 1.01** | B1：`precision ≤ 0.151` | 0.135 | 0.894 | 0.939 |

**第一对是全文最重要的一对**：两个队列 rho 只差 0.036（0.935 / 0.899），但一个**过判 72%**（ratio 1.72，FP 占错误 99%），一个**漏检 26%**（ratio 0.78，FP 占错误 12%）。只看 rho，它们是同一件事；只看 ratio，方向立刻分开，而且**方向不需要任何标签就能读出来**。

第二对说明界的「紧度」：`176078` 的 B1 上界 0.582 与实测 precision 0.582 **逐位相同**，因为它的 recall 恰为 1.00；`198732` 的 B2 上界 0.781 与实测 recall 0.735 只差 0.046。**界的紧度依赖 recall 是否接近 1**——这一点必须写明，否则会被读成「无标签也能算出 precision」，那正是本文要反驳的说法。

> ⚠ 由此产生一处**必须改的旧判定**：`PAPER_A_REPORT` §4.1 把 GSE198732 记作「迁移成功」。按本标准，它是 **26% 漏检**（recall 0.735），不是干净的成功。旧写法之所以成立，是因为当时只把 precision 当质量指标；这正是本标准要纠正的**单侧**倾向。
>
> 注（v39 同步）：本表是设计期（2026-12-13）读数，ratio 与 recall 取逐供者中位口径。终稿 v39 同一对队列的**池化**口径为 GSE176078 比 1.58 [F577] / precision 0.628 [F47]，GSE198732 比 0.70 [F576] / recall 0.645 [F245]；两队列仍分居 parity 两侧、受不同界约束（Fig. 6b），结论逐项不变。引用时以终稿数值与断言编号为准。

---

## 7　与现行实践的对照

| 现行做法 | 问题 | 本标准 |
|---|---|---|
| 报 Spearman rho，阈值 0.85 | 无下界信息、有 n 依赖、方向不敏感 | 可报，但须附 R0 与抽样地板；不作判据 |
| 只报 precision（有标签时） | 掩盖漏检；单侧 | precision 与 recall 并列，且给出方向（ratio 的哪一侧） |
| 只报 recall | 掩盖过判（本文 176078：recall 1.00） | 同上 |
| 报「细胞数够用」 | 无阈值依据 | `ratio` 双侧哨兵，阈值由 B1/B2 推导 |
| 报 marker 阳性率 | 对阈值型规则循环（判出的都过阈值） | 改用**非目标谱系** marker 的污染率（`purity_out`），作**单侧诊断量**，不称下界 |
| 只给两个计数就声称 precision 有下界 | 两计数只能给上界；容斥下界需第三计数 `N_i` | 报 `N_i` 与绝对计数；下界仅在 `called_i + author_i > N_i` 时为正，且常很弱 |
| 把非目标占比当 precision 界 | δ 依赖面板覆盖、ambient 与静默率（假设，不是恒等式） | 作为依赖假设的诊断量单侧使用（≥0.5 标记待核查，18/18）；不作界 |
| 报聚类稳定性（ARI 等） | 与正确性无关，同 rho 的问题 | 不作判据，只在方法里交代 |

---

## 8　Methods 可直接抄的检查清单

> **Endpoint-level validation of cell-type assignment (minimum reporting set).**
> For each sample *i* we report: (R0) the number of donors, the median and range of target cells per donor, and the per-donor counts that make a lower bound computable — the total cell count `N_i` and the absolute called and reference counts (one absolute count with the call ratio determines the other); (R1) the call ratio `r_i = n_called,i / n_reference,i`, both pooled (`Σn_called/Σn_reference`) and as median with interquartile range, read against a two-sided sentinel of 0.85–1.30 derived from two exact count-only upper bounds, `precision ≤ 1/r` (for `r>1`) and `recall ≤ r` (for `r<1`); a pooled ratio outside the sentinels, or an off-target fraction at or above the calibrated cutoff, flags the transfer for further checks rather than strictly excluding it; (R2) the off-target fraction `purity_out`, the fraction of called cells assigned to a non-target lineage by a marker panel *disjoint from the gating panel*, reported together with the lineages the panel covers, the locally dominant off-target lineage, its ambient level and the fraction of true target cells on which the target panel is silent (cutoff 0.15, calibrated against reference annotations: AUC 0.98, 9% false cancellation and 9% missed failures at the cutoff; a single-marker union cannot be used, since it reads 0.25–0.45 on correctly assigned cells); this reading is one-sided and assumption-dependent and is not reported as a bound; (R3) where per-cell reference labels exist, the endpoint displacement `d_i = p̃_i − p_i` and its decomposition into contamination share `k_i`, misassigned-cell positive rate `q_i`, and correctly-assigned-cell positive rate `p_i`, satisfying `p̃_i = w_i p_{tp,i} + (1−w_i) q_i`.
> Where `N_i` is available, we also report the inclusion–exclusion lower bound `TP_i ≥ max(0, called_i + author_i − N_i)` per donor and its sum over donors; it is positive only where the called and reference counts within a donor sum past its total cell count, and at the pooled level only where `Σcalled + Σauthor > ΣN`.
> We do not use rank correlation as a validity criterion. Where reported, Spearman ρ is accompanied by *n*, the median number of target cells per sample, and the 95% interval obtained under a no-error null (`k = 0`); a threshold is considered informative only if it lies outside that interval.

---

## 9　未闭合项（诚实清单）

| 项 | 状态 | 代价 |
|---|---|---|
| **容斥下界在 CAF 家族里的非平凡性** | **已量化**（2026-12-21，v39 同步）：30 个 CAF 单元池化下界全为零 [F601]，逐供者正部 11 [F600]/30 为正、precision 下界至多 0.235 [F602]；10 [F603] 个非 CAF 单元全为正、precision 下界 ≥ 0.291 [F604]；肾 `ruleA`（TP ≥ 58,961 [F605]）与 PBMC `ruleC`（TP ≥ 812,318 [F608]）非平凡 | 见 `results/v37_review/inclusion_exclusion_summary.csv`、`review_v38_support.csv`；下界的非平凡性来自目标谱系占样本大部分，已写入终稿 §3.2；**不能再说「没有下界」** |
| **B3′ 的重新定位** | **已改**（2026-12-21，v39 同步）：从「条件成立时的上界」改称**依赖假设的诊断量，不是界**；单侧读数与 ≥0.5 标记 18/18 [F249] 不变 | 终稿 §3.2 末段与 Fig. 6a 注记；δ 三档标定不变（`A_R2_AMBIENT.md`） |
| **R2 阈值标定** | **已完成**（2026-12-13）：肺+胰腺 27 供者 / 132 组合，AUC 0.975、漏检 9%、假性取消 9%、`δ90 = 0.7 pp`、`δmax = 7.9 pp` | 见 `A_R2_CALIBRATION.md`；结肠 285 供者重跑中，跑完只重算不改结论 |
| **R2 的压缩机制** | **已拆解**（2026-12-13）：0.66 是混样假象（肺 0.90 / 胰腺 0.39）；漏检 = 面板缺口（腺泡/肺泡不在面板）× 两个人造阈值（0.05 边际、`au_off>0`）；补面板会把胰腺真成纤维误判抬到 0.29、δ 涨到 37 pp | 见 `A_R2_MECHANISM.md`；**结论：面板不能补，指标只能单侧使用** |
| 腺泡/胰岛 ambient 的定量校正 | **已做**（2026-12-13）：地板确为 ambient（R=fib/sentinel 0.78–1.12）；扣除后胰岛主导胰腺 δ90 46→**4.3 pp**、压缩比 1.42→**1.00**，与 oracle 相同；腺泡主导胰腺仍 19.8 pp（地板 0.32→0.18），**oracle 同样 20.1 pp**，硬下界 = 目标面板静默率 | 见 `A_R2_AMBIENT.md`；**结论：扩展面板条件可用，不能无条件用**；B3′ 按 §B3′ 第 3 条分三档 |
| 目标谱系 marker 面板的**特异性** | **已量化**：真成纤维地板 `pur1` 0.449 / `pur2` 0.121 / 独立面板 0.021（肺） | 见 `A_R2_CALIBRATION.md` §3.2；**面板选择敏感性（换一套 marker）仍未测**，半天 |
| Smart-seq2 / 低深度平台的细胞 calling 噪声未纳入 | 未做 | 逐供者表已含 12 个 10× 供者，够写 limitation |
| `d` 的逐样本 CI 未给 | 未做（需按 `Binom` 传播 `k`、`q`、`p`） | 半天 |
| 空间 / bulk 去卷积的 off-target 诊断形式 | 未做 | 不在本文范围，写为 outlook |

---

## 10　英文摘要（投稿用，A 项的真正目的）

> 本节已按 **v46 摘要**（`manuscript/00_abstract_v1.md`，2026-12-21；按 `40_clean_submission.py` 口径英文实测 238 词不含节标签 / 241 词含节标签）同步。`[Fn]` 为内部校验编号，投稿时删除。v46 按第三方对 v42 审阅 §12–§13 改为「定量保真度」主线：强供者层秩相关可与注释误差、漏检参考细胞及下游对比压缩并存；建议报告供者计数、调用比、相对参考的精度与召回、终点位移；计数不等式不能确定精度或召回。设计期旧摘要保留在文末附录备查。

**Background.** Single-cell annotations define the compartments used for downstream comparisons of abundance and cell state. Strong agreement between donor-level summaries may nevertheless conceal errors in compartment membership. We investigated whether cross-donor rank concordance constrains annotation error or distortion of downstream quantitative comparisons.

**Results.** We evaluated five annotation rules across six single-cell cohorts of 390 [F219] donors from four organs, using original annotations as a reference, not truth. Across 30 [F255] cohort–rule combinations, Spearman correlations between reference and computed within-compartment SFRP4-positive fractions ranged from −0.231 [F312] to 0.998 [F313]. Of 20 [F256] combinations with rho at or above 0.85 [F252], 2 [F261] had pooled precision below 0.60 [F253], including one with rho 0.939 [F43] and precision 0.135 [F42]. Conversely, 7 [F262] of 10 [F257] below the threshold reached the 0.60 [F253] precision line. Replacing SFRP4 with COL4A1 changed the threshold classification in 14 [F575] of 30 [F255] combinations. In GSE198732, endpoint rho was 0.899 [F04] and pooled precision 0.928 [F49], yet the reference-defined abundance contrast of 2.87-fold [F569] was reduced to 1.76-fold [F570]. In exploratory analyses of kidney epithelium and blood T cells, endpoint rho reached the threshold in 7 [F478] units while compartment-share rho did in 1 [F481]. Count-based inequalities constrained precision and recall but generally identified neither quantity.

**Conclusions.** Strong donor-level rank concordance does not establish cell-level annotation accuracy or preservation of downstream quantitative contrasts. We propose reporting donor-level cell counts, call ratios, reference-relative precision and recall where available, and endpoint displacement. These quantities distinguish preservation of donor ordering from quantitative fidelity and identify limitations that rank correlation alone cannot resolve.

**Keywords:** cell type annotation; label transfer; rank correlation; single-cell atlas; annotation error; reporting checklist

---

### 附录·设计期摘要（2026-12-13，保留备查，已被 v39 摘要取代）

> Cross-cohort transfer of cell-type gating rules is routinely certified by the Spearman correlation (ρ) between per-sample target-cell fractions and a reference annotation, with ρ ≥ 0.85 read as success. Using three breast, one lung and one pancreatic scRNA-seq cohorts, we show that this certificate is not identifiable from the data it is computed on. The endpoint fraction of sample *i* shifts by `d_i = k_i(q_i − p_i)/(1 + k_i)`, where `k_i` is the contamination share and `q_i`, `p_i` are the marker-positive rates of misassigned and correctly assigned cells; ρ is a function of the cross-sample dispersion of `d`, not of its magnitude. Across ten (cohort × rule) units no single observable ranks ρ (|ρ_S| ≤ 0.41, all P > 0.2), and in all four cohorts the observed ρ (0.899–0.939) lies inside the 95% interval obtained under a no-error null, although two of them over-call by 72% or under-call by 26%. Two cohorts with nearly identical ρ (0.935, 0.899) fail in opposite directions, a distinction ρ cannot make. We propose a minimum reporting set built on three cheap upper bounds (`precision ≤ 1/ratio`, `recall ≤ ratio`, `precision ≤ 1 − off-target purity`) that can disqualify a transfer without labels but cannot certify one. The third is one-sided: its sensitivity depends on whether the marker panel represents the locally dominant off-target lineage — omitting it under-reports contamination 2–3 fold in one tissue and not another, yet readings above 0.5 were disqualifying in 18/18 cases. Cheap disqualifiers, no cheap certificate: that asymmetry is the correct target for transfer diagnostics.

（约 245 词。若投 BIB 需压到 200 词以内，优先保留：three upper bounds、opposite directions、no single observable、ρ inside noise。）
