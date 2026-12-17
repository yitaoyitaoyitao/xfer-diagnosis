#!/usr/bin/env python
"""
A-5 跑批 · 第 1 步：注释粒度 / 门控可行性 / 供者映射 三项核对。

只读 h5ad 的 obs 与 var（backed 模式，不加载 X），因此可在下载完成后立即运行。

产出（写入 --outdir）：
  probe_datasets.csv   每个数据集一行：细胞数/基因数/供者数/注释类数/X 是否 counts/层名
  probe_celltypes.csv  每数据集 × 每个作者注释：细胞数、占比、推断区室
  probe_donors.csv     每数据集 × 每供者：细胞数、作者 fib 数、作者非 fib 数、是否满足门控抽检前提
  probe_genes.csv      每数据集 × marker：是否存在

区室推断只用于"这份注释能不能承载门控检验"，不参与任何真值判定。
"""

import argparse
import csv
import os
import re
import sys
from pathlib import Path

import anndata as ad
import numpy as np

# 与 week3/02_process_samples.py 完全一致的区室签名（不新增基因，避免口径漂移）
COMPARTMENT = {
    "fib":    ["COL1A1", "COL1A2", "COL3A1", "COL6A1", "DCN", "LUM", "PDGFRA", "FN1", "FBLN1"],
    "immune": ["PTPRC", "CD3D", "CD3E", "CD2", "MS4A1", "CD14", "LYZ", "NKG7", "CD68"],
    "endo":   ["PECAM1", "CDH5", "VWF", "CLDN5", "EGFL7"],
    "epi":    ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT5", "KRT14", "MUC1"],
}
MARKERS = sorted({g for v in COMPARTMENT.values() for g in v}) + [
    "SFRP4", "ACTA2", "TAGLN", "IL6", "CXCL12", "HAS1", "CCL2",
]

# 作者标签 → 区室。保守匹配：只认明确词根，不猜模糊词。
# 注意：调用方会 lower() 标签，因此这里全部按小写书写，并用 re.I 兜底。
# 早期版本把 "T cell"/"B cell"/"NK" 写成大写，导致 lung/colon 的 T/B 细胞被全部判成 other，
# 免疫区室被低估 —— 该 bug 已在 2026-12-13 修正，勿再改回。
PAT = {
    "fib":    r"fibroblast|stellate|myofibro|pericyte|mesenchym|stromal",
    "immune": r"\bt[- ]cell|\bb[- ]cell|\bnk\b|natural killer|macrophage|monocyte|dendritic|mast"
              r"|plasma|lymphocyte|neutrophil|eosinophil|immun|myeloid|leukocyte"
              r"|mononuclear phagocyte|innate lymphoid",
    "endo":   r"endothelial|vascular|lymphatic",
    "epi":    r"epithelial|epitheli|acinar|ductal|keratinocyte|tuft|entero|colonocyte"
              r"|hepatocyte|alveolar|basal|luminal|goblet|club cell|ciliated|neuroendocrine"
              r"|malignant|tumou?r|adenocarcinom|squamous"
              r"|transit amplifying|crypt stem|m cell of gut",
}


def infer_comp(label: str) -> str:
    """返回 fib/immune/endo/epi/mixed/other。内皮优先于上皮（避免 'endothelial cell of lung' 被 epi 抢）。"""
    s = str(label).lower()
    if re.search(PAT["endo"], s, re.I):
        return "endo"
    hits = [k for k in ("fib", "immune", "epi") if re.search(PAT[k], s, re.I)]
    if len(hits) == 1:
        return hits[0]
    if len(hits) > 1:
        return "mixed"
    return "other"


def has_counts(a) -> str:
    """判断 X 是否为原始计数，供打分/归一化前决定是否需要用 layers。"""
    if "counts" in (a.layers.keys() if a.layers else []):
        return "layers:counts"
    try:
        sub = a.X[:200]
    except Exception:
        return "unknown(backed-slice-fail)"
    if hasattr(sub, "toarray"):
        sub = sub.toarray()
    sub = np.asarray(sub)
    if sub.size == 0:
        return "empty"
    v = sub[np.isfinite(sub)]
    if v.size == 0:
        return "all-nan"
    is_int = bool(np.allclose(v, np.round(v), atol=1e-6))
    return "int-like(可能 counts)" if is_int and v.max() > 20 else f"float(max={v.max():.2f})"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True, help="h5ad 目录")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--datasets", nargs="*", default=None, help="只查指定数据集（文件名主干）")
    args = ap.parse_args()

    raw, out = Path(args.raw), Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    rows_ds, rows_ct, rows_dn, rows_g = [], [], [], []

    files = sorted(raw.glob("*.h5ad"))
    if args.datasets:
        files = [f for f in files if f.stem in set(args.datasets)]
    for h5 in files:
        tag = h5.stem
        print(f"\n=== {tag} ({h5.stat().st_size/1e6:.1f} MB)", flush=True)
        a = ad.read_h5ad(h5, backed="r")
        obs_cols = list(a.obs.columns)
        # CELLxGENE 的 var_names 是 Ensembl ID，基因符号在 feature_name / gene_symbol 列。
        # 这里把两者都算进来，避免把"符号不在 index"误判成"基因缺失"。
        sym_cols = [c for c in ("feature_name", "gene_symbol") if c in a.var.columns]
        var_names = set(map(str, a.var_names))
        for c in sym_cols:
            var_names |= set(map(str, a.var[c]))
        print(f"  var 符号来源: index + {sym_cols}", flush=True)
        print(f"  n_obs={a.n_obs} n_vars={a.n_vars}", flush=True)
        print(f"  obs: {obs_cols}", flush=True)

        ct_col = next((c for c in ("cell_type", "celltype", "CellType", "author_cell_type")
                       if c in obs_cols), None)
        dn_col = next((c for c in ("donor_id", "donor", "patient", "sample", "batch")
                       if c in obs_cols), None)
        if ct_col is None or dn_col is None:
            print(f"  !! 缺列 ct={ct_col} donor={dn_col} —— 无法做真值比较", flush=True)

        n_ct = a.obs[ct_col].nunique() if ct_col else 0
        n_dn = a.obs[dn_col].nunique() if dn_col else 0
        rows_ds.append({
            "dataset": tag, "n_obs": a.n_obs, "n_vars": a.n_vars,
            "n_cell_types": n_ct, "n_donors": n_dn,
            "cell_type_col": ct_col, "donor_col": dn_col,
            "x_kind": has_counts(a),
            "layers": ";".join(map(str, a.layers.keys())) if a.layers else "",
            "has_raw": int(a.raw is not None),
            "obs_cols": ";".join(obs_cols)[:400],
        })

        if ct_col:
            vc = a.obs[ct_col].astype(str).value_counts()
            for lab, n in vc.items():
                rows_ct.append({
                    "dataset": tag, "cell_type": lab, "n_cells": int(n),
                    "pct": round(100.0 * n / a.n_obs, 3),
                    "comp_inferred": infer_comp(lab),
                })
            print(f"  注释类 {n_ct} 个；区室分布: "
                  f"{ {k: sum(1 for x in vc.index if infer_comp(x) == k) for k in ('fib','immune','endo','epi','mixed','other')} }",
                  flush=True)

        if dn_col and ct_col:
            df = a.obs[[dn_col, ct_col]].astype(str)
            df["is_fib"] = [infer_comp(x) == "fib" for x in df[ct_col]]
            for dn, sub in df.groupby(dn_col, observed=True):
                n_fib = int(sub["is_fib"].sum())
                n_tot = len(sub)
                # 门控检验前提：该供者既有 fib 又有非 fib，且两类都不至于太小
                ok = (n_fib >= 20) and (n_tot - n_fib >= 100)
                rows_dn.append({
                    "dataset": tag, "donor": dn, "n_cells": n_tot,
                    "n_fib_author": n_fib, "n_nonfib_author": n_tot - n_fib,
                    "fib_pct": round(100.0 * n_fib / n_tot, 2),
                    "gate_feasible": int(ok),
                })

        miss = [g for g in MARKERS if g not in var_names]
        for g in MARKERS:
            rows_g.append({"dataset": tag, "gene": g, "present": int(g not in miss)})
        print(f"  marker 缺失({len(miss)}): {miss}", flush=True)
        a.file.close()

    def dump(name, rows, cols=None):
        p = out / name
        if not rows:
            p.write_text("", encoding="utf-8-sig")
            return
        cols = cols or list(rows[0].keys())
        with open(p, "w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(rows)
        print(f"  -> {p} ({len(rows)} 行)")

    print("\n=== 写出 ===")
    dump("probe_datasets.csv", rows_ds)
    dump("probe_celltypes.csv", rows_ct, ["dataset", "cell_type", "n_cells", "pct", "comp_inferred"])
    dump("probe_donors.csv", rows_dn)
    dump("probe_genes.csv", rows_g, ["dataset", "gene", "present"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
