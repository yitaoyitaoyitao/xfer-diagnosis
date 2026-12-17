#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
a5_shortlist.py — A-5 注释可用性预筛 · 第 4 步（分级短名单 + 可行性裁决）

输入：results/coupling/benchmark/A5_cellxgene_candidates.csv（第 3 步产物）
输出：results/coupling/benchmark/A5_SHORTLIST.csv

分级规则（写死在代码里，可复核）：
  Tier A : 肿瘤 + 全组织（非亚群）+ 有 cell_type/donor_id + 供者≥10 + 3万–26万细胞 + h5ad≤3GB
  Tier B : 正常组织，其余同 A（能否入选取决于设计是否接受「正常对照作队列」）
  Tier C : 参考图谱（细胞数超上限），只能当 label transfer 的参考，不能当查询队列
  Excluded: 亚群/分选、类器官/PDX/细胞系、单核、pre-analysis、缺注释或缺供者

另外给每个候选一个 lineage_coverage 判定：cell_type 列表是否同时含
免疫(LINEAGE_IMM)、基质(LINEAGE_STR)、上皮(LINEAGE_EPI)——三类齐备才可能承载
A-5 需要的三类规则（双轨打分门控 / 单标记阈值 / 聚类后 bulk 相关）。
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

IN = Path(__file__).resolve().parents[1] / "results" / "coupling" / "benchmark" / "A5_cellxgene_candidates.csv"
OUT = Path(__file__).resolve().parents[1] / "results" / "coupling" / "benchmark" / "A5_SHORTLIST.csv"

COMPARTMENT = re.compile(
    r"\b(myeloid|neutrophil|endotheli|vascular|perivascular|fibroblast|stromal|epithelial|"
    r"mesenchymal|immune|leukocyte|lymphoid|T cells?|B cells?|plasma|NK|ILC|mast|"
    r"erythro|platelet)\b",
    re.I,
)
BAD_SOURCE = re.compile(r"organoid|xenograft|\bPDX\b|cell line|ipsc|zebrafish|mouse|macaque|embryo", re.I)

LINEAGE_IMM = re.compile(r"\b(T cell|B cell|NK|natural killer|macrophage|monocyte|dendritic|"
                         r"mast|neutrophil|plasma|lymphocyte|myeloid|leukocyte|immune)\b", re.I)
LINEAGE_STR = re.compile(r"fibroblast|stromal|endothel|pericyte|perivascular|mesenchym|smooth muscle", re.I)
LINEAGE_EPI = re.compile(r"epithel|basal|luminal|acinar|ductal|secretory|tuft|enteroendocrine|"
                         r"goblet|keratinocyte|malignant|tumou?r cell|cancer cell", re.I)


def tier(r) -> tuple[str, str]:
    cc = int(r["cell_count"] or 0)
    dn = int(r["n_donors"] or 0)
    mb = float(r["h5ad_mb"] or 0)
    tt = f"{r['title']} {r['collection']}"

    if not int(r["has_cell_type"]):
        return "Excluded", "no cell_type"
    if not int(r["has_donor_id"]):
        return "Excluded", "no donor_id"
    if BAD_SOURCE.search(tt) or re.search(r"nucle", r["suspension"], re.I):
        return "Excluded", "source_or_suspension"
    if int(r["is_subset"]) or COMPARTMENT.search(r["title"]):
        return "Excluded", "compartment_subset"
    if r["is_pre_analysis"] in (True, "True", "true"):
        return "Excluded", "pre_analysis"
    if cc > 400_000 or mb > 4000:
        return "Tier C", "reference_atlas_scale"
    if dn < 10 or cc < 30_000:
        return "Excluded", "too_small"
    return ("Tier A" if int(r["has_tumor"]) else "Tier B"), "ok"


def coverage(cts: str) -> tuple[str, int]:
    imm, st, epi = bool(LINEAGE_IMM.search(cts)), bool(LINEAGE_STR.search(cts)), bool(LINEAGE_EPI.search(cts))
    return ("".join(["I" if imm else "-", "S" if st else "-", "E" if epi else "-"]), sum([imm, st, epi]))


def main() -> int:
    rows = list(csv.DictReader(open(IN, encoding="utf-8-sig")))
    out = []
    for r in rows:
        t, why = tier(r)
        cov, n = coverage(r["cell_types"])
        out.append(
            {
                "tier": t,
                "tier_reason": why,
                "lineage_cov": cov,          # I/S/E 三类是否齐备
                "lineage_n": n,
                "tissue": r["tissue_tags"],
                "dataset_id": r["dataset_id"],
                "title": r["title"],
                "collection": r["collection"],
                "doi": r["doi"],
                "disease": r["disease"],
                "assay": r["assay"],
                "cell_count": r["cell_count"],
                "n_donors": r["n_donors"],
                "n_cell_types": r["n_cell_types"],
                "h5ad_mb": r["h5ad_mb"],
                "cell_types": r["cell_types"],
            }
        )

    order = {"Tier A": 0, "Tier B": 1, "Tier C": 2, "Excluded": 3}
    out.sort(key=lambda x: (order[x["tier"]], -x["lineage_n"], x["tissue"], -int(x["cell_count"] or 0)))

    with open(OUT, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    from collections import Counter

    print("分级统计:", dict(Counter(x["tier"] for x in out)))
    print()
    for t in ("Tier A", "Tier B"):
        sub = [x for x in out if x["tier"] == t]
        print(f"### {t}（n={len(sub)}）")
        for x in sub:
            print(
                f"  {x['dataset_id'][:8]} {x['tissue']:<16} cells={x['cell_count']:>7} "
                f"dn={x['n_donors']:>3} ct={x['n_cell_types']:>2} {x['lineage_cov']} "
                f"mb={x['h5ad_mb']:>6} | {x['title'][:44]}"
            )
        print()
    print(f"写出 {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
