#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""文献阈值先例表（prevalence 核查回写，2026-12-17）。

用途：为正文「0.85 是工作线（working line），不是已发表共同体标准」提供可机检的
文献锚点。抽取对象限定为同行评议投影/注释工具中，以相关系数/相似度作为单细胞
分配或 unassigned 判据的显式默认阈值；本表是定向文献抽取，不是系统综述，也不
构成流行率估计。

证据核验（2026-12-18 补核；初核 2026-12-17）：
- scmap：PMID 29608555 / doi:10.1038/nmeth.4644。scmap-cluster 默认相似度阈值
  0.7（三种相似度 cosine/Pearson/Spearman 至少两种一致，且最大值需超过阈值），
  scmap-cell 默认 0.5（只用 cosine，且最近 3 个邻居标签一致）。出版版正文在订阅墙后
  （PDF 请求返回付费墙 HTML，未抓取）；出版版补充材料已抓取：Supplementary Fig. 4
  图注 "0.5 (for scmap-cell) and 0.7 (for scmap-cluster) threshold were used"，
  Supplementary Note 2 "their maximum similarity is higher than a threshold (0.5 is
  the scmap default)"；规则文字与 bioRxiv v3 (doi:10.1101/150292) Methods 核对；
  包源码默认 scmapCluster threshold=0.7、scmapCell2Cluster w=3 threshold=0.5
  （github.com/hemberg-lab/scmap，2026-12-18 核）。
- clustifyr：PMID 32765839 / doi:10.12688/f1000research.22969.2；PMC7383722
  全文原句："minimum correlation cutoff of 0.5 or 0.4 is generally satisfactory"；
  备选规则 "0.8 * highest correlation coefficient among the clusters"（0.8 是
  乘数，不是绝对通过的阈值）。
- 未纳入本表（只记在 `Prevalence_audit_resolution_2026-12-17.md` 与
  `lit_search/CellMatchR_scmap_verification_2026-12-18.md`）：
  SingleR 的 quantile=0.8 是相关性分布的 80 分位，不是阈值；interpreTFM 的
  cosine >= 0.8 是空间 niche 复现判据（指标/对象不符）；CellMatchR（bioRxiv
  10.64898/2026.03.30.715265）全文已获取：无 threshold/cutoff 字样，按最高
  Spearman 取 argmax，少于两个参考一致时记 "undecided"，属「仅报告/比较」类，
  无 0.85 或任何数值通过线。

输出：results/a11/literature_cutoffs.csv（5 行）
用法：python code/a11_prevalence_check.py
"""

import csv
from pathlib import Path

RES = Path(__file__).resolve().parent.parent / "results"
OUT = RES / "a11"

FIELDS = [
    "record_id", "tool", "pmid", "doi", "level", "statistic", "cutoff_value",
    "cutoff_kind", "quote", "verification",
]

ROWS = [
    {
        "record_id": "scmap_cluster",
        "tool": "scmap",
        "pmid": "29608555",
        "doi": "10.1038/nmeth.4644",
        "level": "cluster-level cell projection",
        "statistic": "similarity threshold (cosine, Pearson, Spearman; at least two agree)",
        "cutoff_value": 0.7,
        "cutoff_kind": "absolute_default",
        "quote": ("if the maximum similarity value across all three similarities is below a "
                  "similarity threshold (default is .7), then the cell is also marked as "
                  "'unassigned'"),
        "verification": ("2026-12-18: published Supplementary Fig. 4 caption confirms 0.7 "
                         "(scmap-cluster) and 0.5 (scmap-cell); rule wording from bioRxiv v3 "
                         "Methods (doi:10.1101/150292); package default scmapCluster "
                         "threshold=0.7; published main text paywalled (not inspected)"),
    },
    {
        "record_id": "scmap_cell",
        "tool": "scmap",
        "pmid": "29608555",
        "doi": "10.1038/nmeth.4644",
        "level": "cell-level cell projection",
        "statistic": "cosine similarity threshold",
        "cutoff_value": 0.5,
        "cutoff_kind": "absolute_default",
        "quote": ("their maximum similarity is higher than a threshold (0.5 is the scmap "
                  "default)"),
        "verification": ("2026-12-18: verbatim from published Supplementary Note 2; "
                         "Supplementary Fig. 4 caption confirms 0.5 (scmap-cell); package "
                         "default scmapCell2Cluster w=3, threshold=0.5; preprint v3 states "
                         "the same default"),
    },
    {
        "record_id": "clustifyr_cutoff_04",
        "tool": "clustifyr",
        "pmid": "32765839",
        "doi": "10.12688/f1000research.22969.2",
        "level": "cluster-to-reference correlation",
        "statistic": "minimum correlation cutoff",
        "cutoff_value": 0.4,
        "cutoff_kind": "absolute_minimum",
        "quote": ("minimum correlation cutoff of 0.5 or 0.4 is generally satisfactory"),
        "verification": "PMC7383722 full-text XML fetched 2026-12-17; sentence verbatim",
    },
    {
        "record_id": "clustifyr_cutoff_05",
        "tool": "clustifyr",
        "pmid": "32765839",
        "doi": "10.12688/f1000research.22969.2",
        "level": "cluster-to-reference correlation",
        "statistic": "minimum correlation cutoff",
        "cutoff_value": 0.5,
        "cutoff_kind": "absolute_minimum",
        "quote": ("minimum correlation cutoff of 0.5 or 0.4 is generally satisfactory"),
        "verification": "PMC7383722 full-text XML fetched 2026-12-17; sentence verbatim",
    },
    {
        "record_id": "clustifyr_relative",
        "tool": "clustifyr",
        "pmid": "32765839",
        "doi": "10.12688/f1000research.22969.2",
        "level": "cluster-to-reference correlation",
        "statistic": "relative cutoff multiplier applied to highest correlation",
        "cutoff_value": 0.8,
        "cutoff_kind": "relative_multiplier_not_absolute",
        "quote": ("the cutoff threshold can be determined heuristically using 0.8 * highest "
                  "correlation coefficient among the clusters"),
        "verification": "PMC7383722 full-text XML fetched 2026-12-17; sentence verbatim",
    },
]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "literature_cutoffs.csv"
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(ROWS)
    # 自检：记录数、ID 唯一、取值在 [0,1]
    assert len(ROWS) == 5
    assert len({r["record_id"] for r in ROWS}) == 5
    assert all(0.0 <= float(r["cutoff_value"]) <= 1.0 for r in ROWS)
    print(f"[a11] wrote {path.relative_to(RES.parent)} ({len(ROWS)} rows)")


if __name__ == "__main__":
    main()
