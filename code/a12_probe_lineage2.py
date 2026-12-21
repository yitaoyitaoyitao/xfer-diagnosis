#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
A-12 第 0 步：第二谱系（non-CAF）候选数据集的**只读**元数据探测。

目的（对应交接邮件 §4）：
  在不解析全表达矩阵的前提下，确认
    (a) h5ad 的 obs 是否保留作者级原始标签（CELLxGENE 的 cell_type 是 ontology 映射版）；
    (b) 每供者目标谱系细胞数 / 非目标细胞数；
    (c) 有多少供者满足 a5_gate.py 的门槛（目标 >=20、非目标 >=100）；
    (d) X / raw 是否为整数 counts（供 counts 归一化用）；
    (e) 候选四区间 panel 与 endpoint 候选基因是否在 var_names 中。

本脚本**不写 results/**，只在 --out 指定路径写一个 JSON（默认 lineage2/results/_probe_meta.json）。

用法：
  python a12_probe_lineage2.py --h5 KPMP_scRNA_v1.5.h5ad --tag KPMP --target-regex "..." --out probe_kpmp.json
"""
import argparse
import json
import re
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

# 候选基因（只做存在性检查，不参与任何判定；最终 panel 以冻结文档为准）
CAND = {
    "kpmp": {
        "epi_panel": ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "KRT5", "KRT14", "MUC1",
                      "CDH1", "PAX8", "LHX1"],
        "immune_panel": ["PTPRC", "CD3D", "CD3E", "CD2", "MS4A1", "CD14", "LYZ", "NKG7", "CD68",
                         "CD3G", "CD79A", "FCGR3A", "C1QA"],
        "endo_panel": ["PECAM1", "CDH5", "VWF", "CLDN5", "EGFL7", "PLVAP", "KDR", "FLT1"],
        "fib_panel": ["COL1A1", "COL1A2", "COL3A1", "COL6A1", "DCN", "LUM", "PDGFRA", "FN1",
                      "FBLN1", "PDGFRB", "ACTA2", "RGS5"],
        "endpoint_cand": ["LRP2", "SLC34A1", "CUBN", "HAVCR1", "LCN2", "VCAM1", "SPP1", "KIM1",
                          "UMOD", "AQP1", "AQP2", "NPHS1", "NPHS2", "PODXL", "MIOX", "GPX3",
                          "SFRP4", "PROM1", "CD24"],
    },
    "onek1k": {
        "T_panel": ["CD3D", "CD3E", "CD3G", "TRAC", "CD2", "CD4", "CD8A", "CD8B", "IL7R",
                    "CCR7", "SELL", "TCF7", "TRBC1", "TRBC2", "CD27", "ICOS", "PDCD1"],
        "B_panel": ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "TNFRSF13C", "CD22", "IGHM",
                    "IGKC", "MZB1"],
        "myeloid_panel": ["CD14", "LYZ", "FCGR3A", "MS4A7", "CD68", "CSF1R", "S100A8", "S100A9",
                          "VCAN", "FCER1G", "TYROBP", "CST3", "LST1", "AIF1", "C1QA", "C1QB"],
        "NK_panel": ["NKG7", "GNLY", "KLRD1", "KLRF1", "NCAM1", "NCR1", "PRF1", "GZMB", "GZMA",
                     "FCGR3A", "KLRB1", "IL2RB", "XCL1", "XCL2"],
        "endpoint_cand": ["IL7R", "CCR7", "SELL", "TCF7", "CD27", "CD69", "HLA-DRA", "MKI67",
                          "GZMB", "GZMK", "PRF1", "IFNG", "CD8A", "CD4", "FOXP3", "SFRP4"],
    },
}


def top_counts(s, k=40):
    vc = s.astype(str).value_counts()
    return [{"value": str(i), "n": int(v)} for i, v in vc.head(k).items()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--target-regex", required=True,
                    help="作者标签里判为目标谱系的正则（re.I）")
    ap.add_argument("--label-col", default=None,
                    help="判目标用的 obs 列（默认 cell_type）")
    ap.add_argument("--out", required=True)
    ap.add_argument("--cand-set", default=None, choices=["kpmp", "onek1k"])
    args = ap.parse_args()

    h5 = Path(args.h5)
    info = {"tag": args.tag, "h5": str(h5), "file_size": h5.stat().st_size if h5.exists() else None,
            "target_regex": args.target_regex, "label_col": args.label_col or "cell_type"}

    a = ad.read_h5ad(h5, backed="r")
    obs = a.obs
    info["n_obs"] = int(a.n_obs)
    info["n_vars"] = int(a.n_vars)
    info["raw_present"] = bool(a.raw is not None)
    if a.raw is not None:
        info["raw_shape"] = list(map(int, a.raw.shape))
        info["raw_var_columns"] = list(a.raw.var.columns)
    info["X_backed_class"] = type(a.X).__name__
    info["var_columns"] = list(a.var.columns)
    try:
        info["var_names_head"] = [str(x) for x in list(a.var_names[:8])]
    except Exception as e:  # pragma: no cover
        info["var_names_head"] = f"err:{e}"
    for c in ("feature_name", "gene_symbol", "feature_id"):
        if c in a.var.columns:
            info[f"var_has_{c}"] = True

    # ---- obs 列概况
    cols = []
    for c in obs.columns:
        s = obs[c]
        rec = {"name": c, "dtype": str(s.dtype), "n_unique": int(s.nunique(dropna=False))}
        if rec["n_unique"] <= 120:
            rec["top"] = top_counts(s, 60) if rec["n_unique"] <= 60 else top_counts(s, 12)
        elif any(k in c.lower() for k in ("type", "author", "annot", "label", "cluster", "sub", "cell")):
            rec["top"] = top_counts(s, 30)
        cols.append(rec)
    info["obs_columns"] = cols

    # ---- donor 计数
    dn_col = "donor_id"
    dn = obs[dn_col].astype(str)
    info["n_donors"] = int(dn.nunique())
    per_donor = dn.value_counts()
    info["cells_per_donor"] = {"min": int(per_donor.min()), "median": float(per_donor.median()),
                               "max": int(per_donor.max()), "mean": round(float(per_donor.mean()), 1)}

    lab_col = args.label_col or "cell_type"
    lab = obs[lab_col].astype(str)
    pat = re.compile(args.target_regex, re.I)
    is_t = lab.map(lambda x: bool(pat.search(x)))
    info["label_col_used"] = lab_col
    info["n_target_cells"] = int(is_t.sum())
    info["target_frac"] = round(float(is_t.mean()), 5)
    tab = pd.crosstab(lab, is_t)
    info["labels_matching"] = sorted(set(lab[is_t]))
    info["labels_not_matching_count"] = int((~is_t).sum())

    dt = pd.DataFrame({"donor": dn.values, "is_t": is_t.values})
    g = dt.groupby("donor")["is_t"].agg(["sum", "count"])
    g["non"] = g["count"] - g["sum"]
    info["donors_ge20T"] = int((g["sum"] >= 20).sum())
    info["donors_ge100non"] = int((g["non"] >= 100).sum())
    info["donors_pass_both"] = int(((g["sum"] >= 20) & (g["non"] >= 100)).sum())
    info["target_per_donor_pass"] = {
        "median": float(g.loc[(g["sum"] >= 20) & (g["non"] >= 100), "sum"].median()) if info["donors_pass_both"] else None,
        "min": int(g.loc[(g["sum"] >= 20) & (g["non"] >= 100), "sum"].min()) if info["donors_pass_both"] else None,
        "max": int(g.loc[(g["sum"] >= 20) & (g["non"] >= 100), "sum"].max()) if info["donors_pass_both"] else None,
    }
    info["donors_pass_by_col"] = None

    # 若存在作者级候选列，则对每个候选列做一次同口径统计，便于判断用哪一列
    cand_cols = [c for c in obs.columns
                 if any(k in c.lower() for k in ("author", "subtype", "subclass", "fine", "annotation",
                                                 "celltype", "cell_type", "cluster", "label", "state"))
                 and c != lab_col]
    alt = {}
    for c in cand_cols[:12]:
        lc = obs[c].astype(str)
        mt = lc.map(lambda x: bool(pat.search(x)))
        alt[c] = {"n_unique": int(lc.nunique()), "n_match": int(mt.sum()),
                  "labels_match_sample": sorted(set(lc[mt]))[:20]}
    info["alt_label_columns"] = alt

    # ---- 候选基因存在性
    sym = None
    for c in ("feature_name", "gene_symbol"):
        if c in a.var.columns:
            sym = a.var[c].astype(str)
            break
    names = set(sym) if sym is not None else set(map(str, a.var_names))
    names_upper = {x.upper() for x in names}
    cand = CAND.get(args.cand_set or "")
    if cand:
        info["cand_genes"] = {k: {"present": [g for g in v if g.upper() in names_upper],
                                  "absent": [g for g in v if g.upper() not in names_upper]}
                              for k, v in cand.items()}

    # ---- X 是否为整数 counts（读极小块）
    try:
        chunk = a.X[:200, :]
        if hasattr(chunk, "toarray"):
            chunk = chunk.toarray()
        chunk = np.asarray(chunk)
        nz = chunk[chunk > 0]
        info["X_probe"] = {
            "shape_sample": list(chunk.shape),
            "min": float(chunk.min()), "max": float(chunk.max()),
            "is_integer_valued": bool(np.allclose(chunk, np.round(chunk), atol=1e-6)),
            "frac_integer_nonzero": round(float(np.mean(np.isclose(nz, np.round(nz), atol=1e-6))), 4) if nz.size else None,
            "n_nonzero_sample": int(nz.size),
        }
    except Exception as e:
        info["X_probe"] = f"err: {type(e).__name__}: {e}"

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(info, fh, ensure_ascii=False, indent=1)
    print(json.dumps({k: info[k] for k in ("tag", "n_obs", "n_vars", "raw_present",
                                           "n_donors", "n_target_cells", "target_frac",
                                           "donors_ge20T", "donors_ge100non", "donors_pass_both")},
                     ensure_ascii=False))
    print("wrote", args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
