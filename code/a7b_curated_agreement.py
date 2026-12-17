#!/usr/bin/env python
"""
A-7b 附加核查：`Adult_Human_Pancreas` 的逐细胞预测与 `Curated_annotation` 的一致率。

为什么必须做：成人合并模型与 Curated_annotation 的 14 个标签逐一相同，且聚合的
成纤维计数几乎与作者注释相等——这说明两者同源/近同源（不能当中立外部验证）。
仅靠聚合计数的证据还不够直接，故抽查若干供者，逐细胞比较
`predicted_labels` 与 `obs["Curated_annotation"]`，记录完全一致率与主要混淆对。

在远端 xfersim 环境（有 celltypist 与 sparse_compat）运行：
    python a7b_curated_agreement.py --root ~/E/a5_benchmark/raw/31f657dc.h5ad \
        --donors D30,AFES448,TUM_13 --out results/a7_adult/curated_agreement.csv
"""
import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import scanpy as sc
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a7b_adult_pancreas as A7  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default="31f657dc")
    ap.add_argument("--root", required=True)
    ap.add_argument("--donors", default="D30,AFES448,TUM_13")
    ap.add_argument("--model-main", default="Adult_Human_Pancreas")
    ap.add_argument("--out", default="results/a7_adult/curated_agreement.csv")
    args = ap.parse_args()

    rows = []
    for dn, a, _truth, _ct in A7.iter_donors(args.dataset, Path(args.root), args.donors, 0):
        a = a.copy()
        a.layers["counts"] = a.X.copy()
        a.X = sp.csr_matrix(a.X).astype(np.float32)
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
        a.X = sp.csr_matrix(a.X)
        labs, kept = A7.run_celltypist(a, [args.model_main, "Immune_All_Low"])
        pred = labs[args.model_main]
        cur = a.obs["Curated_annotation"].astype(str).to_numpy()
        n_ok = int(kept.sum())
        agree = float((pred == cur).mean())
        mism = Counter((c, p) for c, p in zip(cur, pred) if c != p)
        top = "|".join(f"{c}->{p}:{n}" for (c, p), n in mism.most_common(3))
        rows.append({"donor": dn, "n_cells": int(a.n_obs), "n_kept": n_ok,
                     "n_dropped": int(a.n_obs - n_ok),
                     "per_cell_agreement": round(agree, 5),
                     "n_mismatch": int(sum(mism.values())),
                     "top_mismatches": top})
        print(f"{dn} kept={n_ok}/{a.n_obs} agreement={agree:.5f} top={top[:120]}")

    outp = Path(args.out)
    outp.parent.mkdir(parents=True, exist_ok=True)
    with open(outp, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"写出 {outp}")


if __name__ == "__main__":
    main()
