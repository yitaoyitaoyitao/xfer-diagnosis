# 摘要草稿 v4（主轴 A：秩相关不证明域可定量使用）

> 目标期刊：Genome Biology（Research 类型）；被拒后转 GigaScience
> 结构：Background → Results → Conclusions（Genome Biology 要求摘要分这三节，且摘要内不引参考文献）
> **v4 定稿摘要：英文实测 246 词（不含节标题）/ 249 词（含三个节标题）**（实测口径同 `40_clean_submission.py`，已去 `[Fn]`、按空白切分）；`[Fn]` 为内部校验编号，投稿时删除
> 上限依据：Genome Biology *Research* 投稿指南官方页面（2026-12-17 核对）：摘要不超过 250 词，Background / Results / Conclusions 三节，摘要内不引参考文献
> 本版已并入 `manuscript_review/GB_enquiry_abstract_250w.md` 的 250 词摘要（含 a8 决策表的漏放/误排数），英文与中文对照同步；变更记录见文末「本次改动（v4 定稿补入）」

---

## 英文稿

**Background.** Single-cell atlases are sorted into compartments by marker gating or label transfer; compartments serve as denominators for abundance and cell-state comparisons. Usability is usually judged by a cross-donor rank correlation (Spearman rho) between computed and author-annotated endpoints, with rho >= 0.85 read as a pass. We asked whether it certifies quantitative usability.

**Results.** We applied five gating rules to six cohorts from four organs (390 [F219] donors; three tumour, three non-tumour), scoring calls against the authors' labels, a reference, not truth. Across 30 [F255] dataset-by-rule units, endpoint rho ranged from 0.468 [F41] to 0.983 [F46] and pooled precision from 0.270 [F99] to 0.928 [F49]. Of 20 [F256] units reaching rho >= 0.85, two [F261] fell below the 0.60 [F253] usability line; of 10 [F257] not reaching it, seven [F262] were at or above 0.60 [F253]. The rho–precision rank association changed sign across rules (-0.43 [F115] to +0.66 [F118]). At common donor counts the threshold has little resolution: with author proportions fixed, a finite-cell endpoint-sampling reference gave median rho 0.804 [F108] in pancreas (12 donors) and 0.882 [F110] in lung (15 donors). Errors reached abundance contrasts, reporting a true 3.97-fold contrast [F87] as 2.90-fold [F88]. One breast cohort passed at 0.899 [F50] by endpoint rho and failed at 0.748 [F188] by compartment share.

**Conclusions.** A rank correlation above threshold reports that an ordering survived, not that a compartment is quantitatively usable; counts alone give only upper bounds on precision and recall. We propose reporting donor counts, call ratio, off-target purity and, where reference counts exist, endpoint displacement: disqualifiers that exclude an unusable transfer but cannot certify a usable one.
**Keywords:** cell type annotation; label transfer; rank correlation; single-cell atlas; annotation
error; reporting standard

---

## 引用

v4 起摘要不引参考文献（Genome Biology 要求摘要内不引文献）。v3 摘要引过的三篇仍是正文文献表的第 1–3 条
（scGate、popV、RNA-content 审计框架），题录见 `04_references.md`。

---

## 中文对照

**背景**：单细胞图谱按 marker 门控或标签迁移把细胞划成区室，区室随后充当丰度与细胞状态比较的分母。判断区室是否可用于定量，通常看算出的与作者注释的**终点**之间的跨供者秩相关（Spearman rho），rho≥0.85 视为通过。我们问：它能否证明定量可用。

**结果**：我们在来自 4 个器官的 6 个队列（390 [F219] 位供者；3 个肿瘤样本、3 个非肿瘤样本）上应用 5 条门控规则，以作者标签为参照而非真值逐项评分。在 30 [F255] 个数据集×规则单元上，终点 rho 从 0.468 [F41] 到 0.983 [F46]，合并精度从 0.270 [F99] 到 0.928 [F49]。rho 过线（≥0.85 [F252]）的 20 [F256] 个单元中，2 [F261] 个低于 0.60 [F253] 可用线；未过线的 10 [F257] 个中，7 [F262] 个在 0.60 [F253] 及以上。rho–precision 的秩关联随规则改变符号（-0.43 [F115] 到 +0.66 [F118]）。在常见供者数下阈值几乎没有分辨率：固定作者比例后，有限细胞端点抽样参考的 rho 中位为胰腺（12 位供者）0.804 [F108]、肺（15 位供者）0.882 [F110]。误差传到丰度对比：真实的 3.97 倍 [F87] 对比被报成 2.90 倍 [F88]。一个乳腺队列按终点 rho 以 0.899 [F50] 通过，按区室占比以 0.748 [F188] 未通过。

**结论**：秩相关超过阈值只说明排序被保住，不说明区室可用于定量；仅凭计数只能得到 precision 与 recall 的上界。我们建议报告供者数、调用比、非目标纯度，以及在有参考计数时的终点位移：这是一组排除条件，可排除不可用的迁移，但不能证明其可用。

**关键词**：细胞类型注释；标签迁移；秩相关；单细胞图谱；注释误差；报告标准

---

## 写作自检（按 AGENTS.md §6）

- [x] `freeze.py --verify` 退出码 0（248 条全过，2026-12-17）
- [x] `check_writing.py --dir manuscript` 退出码 0（紧邻规则）
- [x] 每个机制句都带失效条件或边界
- [x] 每个队列结论都写了"在哪几个队列上"
- [x] 未出现 §3 禁止表述（逐条对照过 7 项）
- [x] 新增数字（F107–F120）已补断言；两张新产物有生成脚本与六项自检
- [x] `test_writing_rules.py` 18 例全过（改检查器必跑）

## 本次改动（v2 → v3）

| # | 审核意见 | v2 | v3 | 依据 |
|---|---|---|---|---|
| 1 | 96.7% 句与模拟不符、只在 β=−0.35 成立 | "different rules … still passes rho>=0.85 and p<0.05 in 96.7%" | **整句删除**，改为「零错判门控的 rho 中位只有 0.804（n=12）」 | `31_coupling_sim.py` 的 null 分支是单门控配对置换，无「不同规则排序」，p 为丰度组间 Mann–Whitney |
| 2 | 「floor」是误称 | "resampling floor" | "a gate with zero classification error still returns a median rho"；结论段"the rho that a zero-error gate would attain" | 原表 `position=below` 有 9 个单元，中位数不是下界；新建 `floor_gate_correct.csv`（改名 `ceil_med`） |
| 3 | a5/a7 同单元两套数 | 混引 0.468 与 0.600/0.804 | CellTypist 句**只用胰腺**（0.885/0.938 对 0.262/0.909），完全避开肺的两套数；F111–F113 记录 n | 主矩阵要求作者成纤维细胞≥20，对照只要求≥300 细胞 |
| 4 | CellTypist 例选错、rho "stays" 不准 | "raises precision to 0.878 from 0.744 … rho stays at 0.804 and 0.600" | "rho of 0.885 and 0.938 go with precisions of 0.262 and 0.909"；补「在作者标签上训练、非独立参照」 | 肺两种实现 rho 均 <0.85，说明不了假通过 |
| 5 | 「precision tracks its mean」无产物 | "precision tracks its mean" | 撤回：改为"we could not show that precision tracks a different moment … report as dissociable" | 15 单元 P~mean_d R²=0.204（t=1.83，不显著），P~sd_p 0.354；新产物 `precision_moments.csv` |
| 6 | 未写出门控对象与端点 | 只有 "endpoint"、"domain" | Question 段补 SFRP4⁺ CAF、四区室、端点为供者内 SFRP4⁺ 比例、以作者标签为参照而非真值 | — |
| 7 | "under-calls 0.603-fold" 不通 | "under-calls 0.603-fold" | "calls only 60% of the true domain in fetal pancreas" | 胰腺数据集实为胎胰 |
| 8 | 3.97 组未说队列 | "The bias is directional:" | "in GSE176078 (n = 23)" | `empirical_coupling.csv` |
| 9 | 中文病句 / 中英不对应 | "故只能用固定系数的说法不成立"；"可估计的偏差" vs "The bias is directional" | "即便这条经验关系也不能用固定系数迁移"；中英均改为「偏差还会传到对比量上」 | — |
| 10 | 引用 [3] 不支持现在那句 | 明引 [3] 说"注释是结构性混杂" | 改为不加引用的弱化表述（"arguably"），[3] 仅保留在文献表 | PubMed 43122276 摘要讲的是 RNA-content 与基因集打分 |
| 11 | [3] 占位题名 | "RNA-content auditing framework for gene-set scoring" | Fu J. *Scoring cell types by RNA content…* | 已核 PubMed 题名页 |
| 12 | 排版 | R2 / >= / rho | 同上（投稿前全局替换为 R² / ≥ / ρ；编号投稿时删） | — |
| 13 | **审稿后自查发现**：CellTypist 句的 precision 用 "respectively" 隐式配对 | "0.262 [F61] and 0.909 [F60] for local gating and CellTypist respectively" | 改为带标签明写「local gating … CellTypist …」，并把两个 precision 各钉一条本数据集断言 F119/F120 | 英文 respectively 默认「前者对前者」，读者会把 0.262 派给 CellTypist；数值靠语序配对本就该避免 |

## 未解决的

**仍待办**

1. **[2] 卷页**：作者列表已核，卷页需按 DOI 在投稿系统拉取。[1] 本轮未复核。
2. **正文参考文献量**：摘要只需 3 条，正文若投 BMP 需补到 25 条以上（现有候选约 12 条）。
3. **「注释是结构性混杂」缺直接文献**：若要保留实证口吻，需补一篇单细胞注释误差 / 标签噪声的原始方法学论文。
4. **词数**：v3 为 521 词（v2 为 396）。BMP 投稿须知页本次抓取失败，摘要上限未确认；
   [3] 自身摘要约 330 词可作旁证但不能替代规定。若转投 250 词上限刊物需大砍。
5. **β 未跑的中间点**：GSE198732 实测 β̂ = −0.246，介于模拟网格 −0.2（0.3%）与 −0.35（96.7%）之间。
   摘要已不再引用该值，但正文若要用「假证书率随耦合强度变化」这张图，补跑 β = −0.25 更稳。

## 本次改动（v3 → v4，改投 Genome Biology）

| # | 改动 | v3 | v4 | 依据 |
|---|---|---|---|---|
| 1 | 结构 | Background / Question / Approach / Results / Conclusion 五节 | Background / Results / Conclusions 三节 | Genome Biology 的 Research 摘要分三节 |
| 2 | 引用 | 摘要内引 [1] [2] | 摘要内不引文献 | 同出版社官方页面要求摘要不引参考文献 |
| 3 | 词数 | 521 词 | 见文首实测值 | 同出版社其他期刊官方页面为 350 词上限（Genome Biology 自身页面未打开，属旁证） |
| 4 | 删去的数字 | COL1A1 三器官；结肠零错判门控中位；胰腺半宽 0.279；状态位移 1.07→1.52 与两个比值；分规则 +0.60；拟合 R2 与两条斜率 | 保留肺/胰腺零错判门控中位 | 压词数；删去的数字全部仍在正文与图注中 |
| 5 | 新增 | — | 关键词 6 个；结论段写明"只能得到上界、只排除不证明" | 关键词为该刊必填项；结论与正文 §3.2 对齐 |
| 6 | 保留的限定 | — | 作者标签为参照非真值；自动注释器非独立参照；拟合斜率随器官变化 | 第六轮审核确定的边界句，不因压词数而删 |

## 本次改动（v1 → v2，2026-12-16）

| # | 改动 | v1 | v2 | 依据 |
|---|---|---|---|---|
| 1 | 胰腺队列发育阶段标签 | Table 1 / Table S8 写 `fetal normal` | `normal (adult)`；Methods 4.1 补元数据（20 供者、22–77 岁、disease 全 normal、4 项原始研究、3 种 assay；F181–F186） | 公开 h5ad obs 的 `development_stage`/`disease` 无 fetal 字样；旧标签来自 CellTypist 模型名 `Fetal_Human_Pancreas`（N1） |
| 2 | 胰腺 Cohort 来源引用 | [16]（肺图谱） | [10]（Xu et al. 2023 胰腺整合） | 参考文献 10 为 CELLxGENE 胰腺整合；[16] 为肺图谱 |
| 3 | CellTypist 对照（胰腺） | 单模型 `Fetal_Human_Pancreas`：precision 0.262→0.909，rho 0.885→0.938 | 成人模型网格：三个单研究模型 precision 0.734–0.949（F172/F173）、rho 0.866–0.982（F175/F176），合并模型 0.998/1.000（F174/F177，同源天花板）；旧值降为敏感性 | 成人队列配成人模型；合并模型标签集与参考相同，不是独立验证；F178–F180 逐细胞一致率 0.971/0.984/0.974 |
| 4 | §2.2 归因 | "只能归到组织层面" | 组织差异叠加研究/assay 构成差异（四项研究、三种 assay） | 同一阈值在胰腺内部随研究/建库方式不同（Tosti/Fasolino/Muraro），不能全归因于组织 |
| 5 | 摘要词数 | 354 词（超 350） | 348 词 | 40_clean_submission.py 断言 ≤350（A1 增补后重新压词） |

| 6 | rho 口径（评审 A1） | Abstract/§1 描述成「作者注释的区室」而全篇用终点 rho | 主指标仍为 endpoint；§1 同时定义两个每样本比例；§2.3 + Table 2 并列两口径 rho，主动交代 GSE198732 在区室占比口径 0.748 跌破 0.85；Methods 4.3 定义两口径与主次理由；§3.4 补定义边界 | `results/dilution/real_points.csv` 的 `rho_comp`、`n_sensitivity.csv`；F187–F189 |

> 更正：上文「本次改动 v2 → v3」第 4 行依据里「胰腺数据集实为胎胰」一句是错的——该队列为成人正常胰腺，fetal 来自模型名。旧行保留作历史记录，以本表为准。

## 本次改动（v4 → v5，2026-12-17，回应 DSH 数据核对）

| # | 核对意见 | v4 | v5 | 依据 |
|---|---|---|---|---|
| 1 | 「error-free / zero-error gate」不是端点重抽的性质 | "an error-free gate, resampled from observed counts … so a correct gate more often fails than passes" | 改为 finite-cell endpoint-sampling reference：固定作者比例、按 n_i 细胞重估端点；删去「正确门控更常失败」 | `a_rho_floor_obs.py` 为 k=0 均值无位移的端点抽样分布；真零错判时 rho=1；胰腺中位 0.804 [F108] 是该抽样参考，不是门控结局 |
| 2 | GEO 乳腺两队列的区间在旧表中不存在 | 区间陈述覆盖两 GEO 队列 | 表扩展到 6 队列×5 规则 = 30 单元（S6 30 行）；观测 in/below/above = 9/19/2；基线 ruleA 为 2/3/1 | 30 单元 `floor_gate_correct.csv`；F199–F212 |
| 3 | 「编码方向」与 parity 条件 | — | 摘要未涉；正文改为 amplified；parity 句限定为同质模拟并写出实测 5/26 过 parity、+0.39 | F213–F217 |

## 本次改动（v4 定稿补入，2026-12-17：并入 250 词摘要与 a8 决策表）

| # | 改动 | 改前 | 改后 | 依据 |
|---|---|---|---|---|
| 1 | 摘要长度 | 345 词（≤350 的 BMC 口径） | **246 词**（不含节标题）/ 249 词（含节标题），≤250 词 | Genome Biology *Research* 指南（2026-12-17 核对）：摘要不超过 250 词；文本取自 `manuscript_review/GB_enquiry_abstract_250w.md`，补 `[Fn]` 后入稿 |
| 2 | 摘要新增的量化收益 | 无 | 20 个 ρ 过线单元中 2 个 precision<0.60（漏放），10 个未过线中 7 个 precision≥0.60（误排除） | `results/a8/decision_metrics.csv`；F256/F261/F257/F262/F253 |
| 3 | 摘要删去/合并 | 胰腺半宽 0.279、肺队列冻结污染/误判阳性率对照、自动注释器句、两个 GEO 乳腺 0.910/0.748 并列 | half-width、机制句、注释器句仍在正文与图注；乳腺句只保留 GSE198732 0.899/0.748；数值与断言未变 | 压至 250 词；保留 `a reference, not truth` 与 `cannot certify a usable one` 两条边界句 |
| 4 | 正文 §2.5 新增决策表一段 | 只有 2/7 两个方向句 | 补 25/5、18/3、漏放率 0.400、误排除率 0.280、不一致率 0.300，以及区室占比口径敏感性 17/1/9/4 及 0.200/0.360/0.333 | `results/a8/decision_table.csv`、`decision_metrics.csv`；F255–F273 |
| 5 | Methods 4.3 | 只定义两条线 | 补一句说明 a8 决策表由 `code/a8_decision_table.py` 从冻结表生成 | 复现路径 |
| 6 | `40_clean_submission.py` 摘要断言 | ≤350 词 | ≤250 词（与目标刊上限一致） | 防回归；`freeze.py --audit` 更新其 md5 |
| 7 | 中文对照与标题页词数 | 345 词记录、旧中文摘要 | 同步为 246 词版与新的中英对照 | `05_title_page.md` 两项词数 |
