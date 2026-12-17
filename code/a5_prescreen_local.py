#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
a5_prescreen_local.py — A-5 注释可用性预筛 · 第 1 步（纯本地，不发网络请求）

输入：week3/data_scan/gsm_scan/*.tsv（83 个 GSE 的逐 GSM 明细，字段 gsm/title/source/
      characteristics/supp/rows），由 week3/31_scan_gsm.py 于 2026-12-12 抓取。

目的：回答 A-5 的第一个问题——现有 TNBC 池里，到底有几个系列同时满足
      ① 有逐细胞矩阵；② 未分选；③ 作者注释可见（supp 文件名或 characteristics 里有细胞类型字段）。

判定规则（全部可复核）：
  matrix_type : triplet（barcodes+features+matrix）/ h5 / rds / csv / none
  sorted      : 从 characteristics + title 命中分选关键词（CD45+/EpCAM+/FACS/sorted/...）
  annot_hint  : supp 文件名命中注释类词（metadata/annot/celltype/label/cluster/seurat/ident）
                → 只是"可能有"，真实粒度必须开文件才能定（本脚本不下这个结论）
  ctype_field : characteristics 里直接写了 "cell type:" 字段（多为分选后的单一类型，不等于注释）

输出：results/coupling/benchmark/A5_local_pool.csv
"""
from __future__ import annotations

import csv
import glob
import re
import sys
from pathlib import Path

SCAN_DIR = Path(__file__).resolve().parents[2] / "week3" / "data_scan" / "gsm_scan"
OUT = Path(__file__).resolve().parents[1] / "results" / "coupling" / "benchmark" / "A5_local_pool.csv"

# --- supplementary 文件名里的注释信号（带边界，避免 metastatic 被 meta 命中）---
ANNOT = re.compile(
    r"(^|[_\-.])meta(data)?([_\-.]|$)|annot|cell[_\-]?type|celltype|"
    r"(^|[_\-.])label|cluster|seurat|(^|[_\-.])ident|cell_?annotation",
    re.I,
)
# 明显的元信息类文件，常用于"只有 barcode 无标签"的情形
BARCODE_ONLY = re.compile(r"barcode", re.I)

SORT = re.compile(
    r"cd45\s*[\+\-]|epcam\s*[\+\-]|facs|flow[\s\-]?sort|sorted|sorting|beads|enrich|deplet|"
    r"lin\s*[\-\u2212]|magnetic|\bcd3\s*\+|\bcd14\s*\+|\bcd19\s*\+",
    re.I,
)
NOSORT = re.compile(r"unsort|total cells|all cells|no sort|not sort|whole|unsorted", re.I)

H5 = re.compile(r"\.h5(ad)?$", re.I)
RDS = re.compile(r"\.rds$|\.rda$", re.I)
BARCODES = re.compile(r"barcode", re.I)
MATRIX = re.compile(r"matrix", re.I)
# 明确不是单细胞：ATAC 片段、bulk 定量
ATAC = re.compile(r"fragment|peaks|\.bed$|scatac", re.I)
BULK = re.compile(r"featurecount|rsem|tpm|fpkm|cpm|salmon|kallisto|counts\.(csv|txt)|\.bw$", re.I)


def classify_matrix(supp: list[str]) -> str:
    """证据等级分类。宁可标 ambiguous，也不把 bulk 当单细胞。"""
    if not supp:
        return "none"
    if any(H5.search(s) for s in supp):
        return "confident:h5"
    if any(RDS.search(s) for s in supp):
        return "confident:rds"
    if any(BARCODES.search(s) for s in supp) and any(MATRIX.search(s) for s in supp):
        return "confident:mtx"          # 10x 三件套（features 常放 series 级，故只要求两件）
    if any(ATAC.search(s) for s in supp):
        return "excluded:atac"
    if any(BULK.search(s) for s in supp):
        return "excluded:bulk"
    if any(MATRIX.search(s) for s in supp):
        return "ambiguous:matrix_only"  # 有 matrix 但无 barcode，可能是细胞×基因也可能是 bulk
    if any(re.search(r"\.(csv|tsv|txt)(\.gz)?$", s, re.I) for s in supp):
        return "ambiguous:table"
    return "none"


def main() -> int:
    files = sorted(glob.glob(str(SCAN_DIR / "*.tsv")))
    if not files:
        print(f"no scan files under {SCAN_DIR}", file=sys.stderr)
        return 1

    rows_out = []
    for f in files:
        gse = Path(f).stem
        with open(f, encoding="utf-8-sig") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        supp = []
        for r in rows:
            supp += [s.strip() for s in (r.get("supp") or "").split(";") if s.strip()]
        blob = " ".join(
            f"{r.get('title','')} {r.get('source','')} {r.get('characteristics','')}" for r in rows
        )

        mtype = classify_matrix(supp)
        annot_files = [s for s in supp if ANNOT.search(s)]
        barcode_only = bool(supp) and all(BARCODE_ONLY.search(s) or not ANNOT.search(s) for s in supp)
        ctype_field = bool(re.search(r"cell type\s*:", blob, re.I))
        sorted_hit = bool(SORT.search(blob))
        nosort_hit = bool(NOSORT.search(blob))

        # 分选判定：明确的 unsorted 优先；否则有 sorted 关键词即视为疑似分选
        if nosort_hit:
            sort_state = "unsorted_stated"
        elif sorted_hit:
            sort_state = "sorted_or_enriched"
        else:
            sort_state = "unknown"

        rows_out.append(
            {
                "gse": gse,
                "n_gsm": len(rows),
                "matrix_type": mtype,
                "sort_state": sort_state,
                "ctype_field_in_char": int(ctype_field),
                "annot_files_n": len(set(annot_files)),
                "annot_files_example": ";".join(sorted(set(annot_files))[:2])[:120],
                "supp_files_n": len(set(supp)),
                "barcode_only_split": int(barcode_only),
                "has_percell": int(mtype.startswith("confident")),
            }
        )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    cols = list(rows_out[0].keys())
    with open(OUT, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows_out)

    # --- 终端摘要 ---
    percell = [r for r in rows_out if r["has_percell"]]
    print(f"系列总数: {len(rows_out)}")
    print(f"有逐细胞矩阵: {len(percell)}")
    print()
    print(f"{'GSE':<12}{'n_GSM':>6}{'矩阵':>9}{'分选':>20}{'注释文件':>9}{'celltype字段':>12}")
    for r in sorted(percell, key=lambda x: -x["annot_files_n"]):
        print(
            f"{r['gse']:<12}{r['n_gsm']:>6}{r['matrix_type']:>9}{r['sort_state']:>20}"
            f"{r['annot_files_n']:>9}{r['ctype_field_in_char']:>12}"
        )
    ok = [r for r in percell if r["sort_state"] != "sorted_or_enriched"]
    print()
    print(f"未（疑似）分选且有逐细胞矩阵: {len(ok)}  ->  {', '.join(r['gse'] for r in ok)}")
    ok2 = [r for r in ok if r["annot_files_n"] > 0 or r["ctype_field_in_char"]]
    print(f"再叠加注释线索: {len(ok2)}  ->  {', '.join(r['gse'] for r in ok2)}")
    print(f"\n写出 {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
