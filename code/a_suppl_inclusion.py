#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Table S8 —— 各队列「测序样本数 / 纳入供者数 / 剔除理由」补充表。

只读既有产物，不重跑任何分析：
  - results/a6/gate_per_donor_all_plus.csv     每个数据集被筛查的供者行 + status
  - results/natural/176078_per_sample_precision.csv  GSE176078 26 个测序样本
  - results/dilution/sim_input_all26.csv       GSE176078 全部 26 样本的作者 CAF 总数（列 a）
  - results/coupling/reporting_standard/corpus_cohort.csv  保留供者的目标细胞中位与范围

输出：
  supplementary/Table_S8_cohort_inclusion.csv
  supplementary/Table_S8_cohort_inclusion.md

自检：
  1) 保留供者合计 = 390（Methods 4.1 正文口径）；
  2) 筛查合计 = 709 = 390 + 319 剔除（含 GSE176078 3 例与 GSE198732 2 例）；
  3) 各队列保留数与 corpus_cohort.csv 的 n_donors_ok 一致；
  4) GSE176078：筛查 26、保留 23、剔除 3，剔除者作者 CAF 为 8/15/13；
     GSE198732：筛查 28、保留 26、剔除 2（QC 后 110/171 < 300）。
"""
import csv
import os
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "supplementary")


def read(rel):
    with open(os.path.join(RES, rel), encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


LABEL = {  # 与 a_text_support.py 的 corpus() 一致；行序沿用正文 Table 1
    "05a8c945": ("colon", "tumour", "CELLxGENE"),
    "CZI_TNBC101": ("breast", "tumour (TNBC)", "CELLxGENE"),
    "GSE198732": ("breast", "normal (reduction mammoplasty)", "GEO"),
    "GSE176078": ("breast", "tumour", "GEO"),
    "01ff5cf0": ("lung", "tumour-adjacent normal", "CELLxGENE"),
    "31f657dc": ("pancreas", "normal (adult)", "CELLxGENE"),
}
ORDER = ["05a8c945", "CZI_TNBC101", "GSE198732", "GSE176078", "01ff5cf0", "31f657dc"]

REASON = ("author-annotated target-lineage cells < 20, or other cells < 100 "
          "(Methods 4.1; a5_gate.py MIN_FIB / MIN_NONFIB)")

REF = {  # 可引用的已冻结断言（FREEZE.md）
    "05a8c945": "F123, F125",
    "CZI_TNBC101": "F168",
    "GSE198732": "F167, F225, F229, F230",
    "GSE176078": "F169, F170, F171, F224",
    "01ff5cf0": "F121",
    "31f657dc": "F122, F124",
}


def main():
    gate = read("a6/gate_per_donor_all_plus.csv")
    tot = defaultdict(int)
    ok = defaultdict(int)
    for r in gate:
        ds = r["dataset"]
        tot[ds] += 1
        if r["status"] == "ok":
            ok[ds] += 1

    # GSE176078：gate 表只有 23 个保留供者；筛查数与剔除数从 26 样本上游表读
    p176 = read("natural/176078_per_sample_precision.csv")
    s26 = {r["sample"]: float(r["a"]) for r in read("dilution/sim_input_all26.csv")
           if r["cohort"] == "GSE176078"}
    low = [r for r in p176 if int(float(r["n_author_caf"])) < 20]
    low_caf = sorted(int(round(s26[r["gsm"]])) for r in low)
    assert len(p176) == 26, "176078 逐样本表应为 26 行，实为 %d" % len(p176)
    assert low_caf == [8, 13, 15], "3 个被剔除样本的作者 CAF 应为 8/15/13，实为 %s" % low_caf

    # GSE198732：gate 表 28 行（26 ok + 2 skipped(QC后<300)）；plus 表只保留 26 行 ok
    g198 = read("a6/gate_gse198732.csv")
    assert len(g198) == 28 and sum(1 for r in g198 if r["status"] == "ok") == 26, \
        "GSE198732 gate 表应为 28 行 / 26 ok"
    low198 = [r for r in g198 if r["status"] != "ok"]
    assert sorted(int(float(r["n_cells"])) for r in low198) == [110, 171], low198

    corpus = {r["dataset"]: r for r in read("coupling/reporting_standard/corpus_cohort.csv")}

    rows = []
    for ds in ORDER:
        organ, cond, src = LABEL[ds]
        if ds == "GSE176078":
            screened, kept, dropped = len(p176), ok[ds], len(low)
        elif ds == "GSE198732":
            screened, kept, dropped = len(g198), ok[ds], len(low198)
        else:
            screened, kept, dropped = tot[ds], ok[ds], tot[ds] - ok[ds]
        c = corpus[ds]
        assert kept == int(c["n_donors_ok"]), "%s 保留数 %d ≠ corpus %s" % (ds, kept, c["n_donors_ok"])
        if dropped:
            reason = REASON
            if ds == "GSE176078":
                reason = ("author-annotated fibroblasts < 20 (8, 15 and 13); "
                          "drawn as open symbols in Figs. 1b, 2b")
            elif ds == "GSE198732":
                reason = ("after QC < 300 cells (RM172 110, RM176 171); "
                          "skipped in a5_gate.py")
        else:
            reason = "-"
        rows.append({
            "cohort": ds, "organ": organ, "condition": cond, "source": src,
            "screened_samples": screened, "retained_donors": kept, "excluded": dropped,
            "exclusion_reason": reason,
            "target_cells_median": ("%g" % float(c["target_cells_median"])),
            "target_cells_min": c["target_cells_min"],
            "target_cells_max": c["target_cells_max"],
            "frozen_refs": REF[ds],
        })

    tot_s = sum(r["screened_samples"] for r in rows)
    tot_k = sum(r["retained_donors"] for r in rows)
    tot_d = sum(r["excluded"] for r in rows)
    assert tot_k == 390, "保留供者合计 %d ≠ 390" % tot_k
    assert tot_s == 709 and tot_d == 319, "筛查/剔除合计 %d / %d" % (tot_s, tot_d)

    os.makedirs(OUT, exist_ok=True)
    cols = list(rows[0].keys())
    with open(os.path.join(OUT, "Table_S8_cohort_inclusion.csv"),
              "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    md = []
    md.append("# Supplementary Table S8. Samples screened, donors retained and exclusions per cohort\n")
    md.append("| Cohort | Organ | Condition | Source | Screened samples | Retained donors | Excluded | "
              "Exclusion reason | Target cells per retained donor, median (range) | Frozen refs |")
    md.append("|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        md.append("| `%s` | %s | %s | %s | %d | %d | %d | %s | %s (%s–%s) | %s |" % (
            r["cohort"], r["organ"], r["condition"], r["source"],
            r["screened_samples"], r["retained_donors"], r["excluded"],
            "-" if r["exclusion_reason"] == "-" else r["exclusion_reason"],
            r["target_cells_median"], r["target_cells_min"], r["target_cells_max"],
            r["frozen_refs"]))
    md.append("| **Total** | | | | **%d** | **%d** | **%d** | | | |" % (tot_s, tot_k, tot_d))
    md.append("")
    md.append("**Notes.**")
    md.append("")
    md.append("1. Inclusion rule (Methods 4.1): a donor is retained when the authors' annotation contains "
              "at least 20 target-lineage cells (fibroblast, stellate, pericyte, mesenchymal or stromal) and "
              "at least 100 other cells; the other cells are kept because the misassigned population is the "
              "subject of the analysis.")
    md.append("2. One sample per donor in all six cohorts; for the two GEO cohorts (`GSE176078`, "
              "`GSE198732`) a sample is one GSM sample.")
    md.append("3. `GSE176078`: 26 sequenced samples from 26 donors, 23 retained. The 3 excluded samples have "
              "8, 15 and 13 author-annotated fibroblasts and are drawn as open symbols in Figs. 1b and 2b. "
              "Cohort-level statistics use the 23 retained donors (rho 0.935 [F01], pooled precision "
              "0.628 [F47]); using all 26 sequenced samples gives rho 0.867 [F170] and pooled precision "
              "0.573 [F171].")
    md.append("4. The per-donor table (Additional file 1, Table S1; 704 rows) contains the 314 screened but "
              "excluded donors of the three CELLxGENE cohorts plus the 390 retained donors; the 3 excluded "
              "`GSE176078` samples and the 2 excluded `GSE198732` samples never enter it, hence "
              "704 = 709 − 5.")
    md.append("4b. `GSE198732`: 28 samples screened, 26 retained; the 2 excluded samples (RM172 with 110 "
              "cells and RM176 with 171 after QC) fall below the 300-cell QC floor and are skipped in the "
              "gating table.")
    md.append("5. `GSE161529` (40 samples: 13 normal, 8 TNBC, 19 ER+) is not part of the six-cohort matrix. "
              "It is a week-3 reference cohort used only for cross-cohort checks and is listed here for "
              "completeness; it is not included in the totals above.")
    md.append("6. `31f657dc`: pancreas integration of Xu et al. [10]; 20 donors aged 22–77 years, all disease "
              "status normal, 12 retained. Pools four primary studies (Fasolino 2022; Muraro 2016; Tosti 2021; "
              "Tritschler 2022) and three assays (`10x 3' v2`, `10x 3' v3`, CEL-seq2). The earlier label "
              "\"fetal normal\" came from a CellTypist model name, not from the data (v2 correction).")
    md.append("")
    md.append("---")
    md.append("")
    md.append("## 中文对照（内部核对）")
    md.append("")
    md.append("| 队列 | 器官 | 条件 | 来源 | 测序样本数 | 纳入供者数 | 剔除数 | 剔除理由 | 保留供者目标细胞中位（范围） |")
    md.append("|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        reason_zh = "-" if r["exclusion_reason"] == "-" else (
            "作者注释成纤维细胞 <20（8、15、13）；图 1b、2b 空心点" if r["cohort"] == "GSE176078"
            else "QC 后 <300 细胞（RM172 110、RM176 171）；a5_gate.py 跳过" if r["cohort"] == "GSE198732"
            else "作者注释目标谱系细胞 <20 或其余细胞 <100（Methods 4.1）")
        md.append("| `%s` | %s | %s | %s | %d | %d | %d | %s | %s（%s–%s） |" % (
            r["cohort"], r["organ"], r["condition"], r["source"],
            r["screened_samples"], r["retained_donors"], r["excluded"], reason_zh,
            r["target_cells_median"], r["target_cells_min"], r["target_cells_max"]))
    md.append("| **合计** | | | | **%d** | **%d** | **%d** | | |" % (tot_s, tot_k, tot_d))
    md.append("")
    md.append("注：`GSE161529`（40 例：13 正常、8 TNBC、19 ER+）是 week-3 参照队列，只用于跨队列核对，"
              "不并入六队列主矩阵，也不计入合计。")
    md.append("注 6：`31f657dc` 是 Xu et al.[10] 的胰腺整合队列，20 位供者 22–77 岁、疾病状态全为 normal，"
              "保留 12 位；汇总四项原始研究（Fasolino 2022、Muraro 2016、Tosti 2021、Tritschler 2022）"
              "与三种 assay（10x 3' v2、10x 3' v3、CEL-seq2）。旧版「fetal normal」来自 CellTypist 模型名，"
              "不是数据本身（v2 更正）。")
    md.append("")
    with open(os.path.join(OUT, "Table_S8_cohort_inclusion.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(md))

    print("screened=%d retained=%d excluded=%d" % (tot_s, tot_k, tot_d))
    for r in rows:
        print(" ", r["cohort"], r["screened_samples"], r["retained_donors"], r["excluded"])
    print("WROTE", os.path.join(OUT, "Table_S8_cohort_inclusion.{csv,md}"))


if __name__ == "__main__":
    main()
