#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""21_process_198732.py — GSE198732（健康乳腺，缩小乳房成形术）逐供者处理

目的
----
为 SFRP4+ CAF 课题补 Normal 臂。GSE161529 的 Normal 只有 13 例，是主对比
（Normal vs TNBC）功效不足的根源。GSE198732 提供 28 例健康供者、未分选活细胞
（Live_singlet），是本课题能找到的口径最接近、供者数最多的 Normal 来源。

关键约束（决定了脚本写法）
--------------------------
1. **端点定义必须与 week3 逐字一致**：主终点是 `sfrp4_frac1_fibA`，其"成纤维"
   来自四区室打分 argmax + 0.05 边际（ruleA），不是作者注释。因此这里不能直接
   用作者 `Type == Fibroblast` 当分母，否则两队列端点不同名不同义。本脚本同时
   输出两套口径，用于量化"算法 vs 作者注释"的一致性——GSE176078 那次栽的正是
   跨平台套用固定阈值。
2. 只取 `Sort == Live_singlet`：另三个门（Basal/Epithelial/Luminal）是分选富集库，
   与 GSE161529 "Normal Total cells" 不可比。
3. 逐供者处理，与 week3 逐 GSM 处理等价；不跨供者合并后再聚类，避免把供者差异
   当成细胞状态差异。

用法
----
    python 21_process_198732.py --root /home/xiutao/E/sfrp4_normal198732 --outdir results
"""
import argparse
import importlib.util
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import anndata as ad

import scanpy as sc

SEED = 0
np.random.seed(SEED)
sc.settings.verbosity = 1

# week3 脚本目录（用于导入完全相同的常量与函数，避免定义漂移）
# 优先级：WEEK3_DIR 环境变量 > 同目录的 02_process_samples.py（复核树 code/week3_upstream/）> 原工程
_HERE = Path(__file__).resolve().parent
if os.environ.get("WEEK3_DIR"):
    WEEK3 = Path(os.environ["WEEK3_DIR"])
elif (_HERE / "02_process_samples.py").exists():
    WEEK3 = _HERE
else:
    WEEK3 = Path("/home/xiutao/E/sfrp4_week3")


def load_week3():
    """把 02_process_samples.py 作为模块导入，只取常量与打分函数。"""
    p = WEEK3 / "02_process_samples.py"
    spec = importlib.util.spec_from_file_location("w3", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def build_adata(mtx_dir, donor, genes, meta):
    m = scipy.io.mmread(str(mtx_dir / f"{donor}.mtx"))
    X = sp.csr_matrix(m).T.tocsr()          # 原始为 genes x cells，转成 cells x genes
    bars = [l.strip() for l in open(mtx_dir / f"{donor}_barcodes.tsv")]
    if X.shape[0] != len(bars):
        raise ValueError(f"{donor}: 矩阵 {X.shape} 与条码数 {len(bars)} 不一致")
    adata = ad.AnnData(X=X, obs=pd.DataFrame(index=bars), var=pd.DataFrame(index=genes))
    adata.var_names_make_unique()
    sub = meta.set_index("cell").reindex(bars)
    adata.obs["author_type"] = sub["Type"].astype(str).values
    adata.obs["sort_gate"] = sub["Sort"].astype(str).values
    adata.obs["batch"] = sub["Batch"].astype(str).values
    return adata


def process_donor(w3, adata, donor, min_cells=300, min_genes=200, max_mt=20.0, min_fib=30):
    n_raw = adata.n_obs
    # --- QC：与 02_process_samples.py 完全同序同参
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_genes(adata, min_cells=3)
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True,
                               percent_top=None, log1p=False)
    adata = adata[adata.obs["pct_counts_mt"] < max_mt].copy()
    n_qc = adata.n_obs
    if n_qc < min_cells:
        return None, f"QC 后细胞数不足（{n_qc} < {min_cells}）"

    median_umi = float(np.median(adata.obs["total_counts"]))
    mean_umi = float(np.mean(adata.obs["total_counts"]))
    median_ngene = float(np.median(adata.obs["n_genes_by_counts"]))
    mean_mt = float(np.mean(adata.obs["pct_counts_mt"]))

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.layers["lognorm"] = adata.X.copy()

    # --- 区室打分（与 week3 同一 COMPARTMENT 字典）
    for comp, gs in w3.COMPARTMENT.items():
        w3.score(adata, gs, f"sc_{comp}")
    sc_cols = [f"sc_{c}" for c in w3.COMPARTMENT]
    S = adata.obs[sc_cols].to_numpy()
    fib_i = sc_cols.index("sc_fib")
    others = np.delete(S, fib_i, axis=1)
    ruleA = (S[:, fib_i] > others.max(axis=1) + 0.05) & (S[:, fib_i] > 0)

    sfrp4 = w3.dense(adata[:, "SFRP4"].layers["lognorm"]) if "SFRP4" in adata.var_names \
        else np.zeros(adata.n_obs)
    sfrp4_cnt = w3.dense(adata[:, "SFRP4"].layers["counts"]) if "SFRP4" in adata.var_names \
        else np.zeros(adata.n_obs)
    is_auth = (adata.obs["author_type"].values == "Fibroblast")

    rec = {"gsm": donor, "label": "Normal", "source": "GSE198732",
           "n_raw": n_raw, "n_cells": n_qc,
           "median_umi": median_umi, "mean_umi": mean_umi,
           "median_genes": median_ngene, "mean_pct_mt": mean_mt,
           "n_fib_ruleA": int(ruleA.sum()),
           "fib_pct_of_cells_ruleA": float(ruleA.mean()) if n_qc else np.nan,
           "n_fib_author": int(is_auth.sum()),
           "fib_pct_of_cells_author": float(is_auth.mean()) if n_qc else np.nan}

    # --- 两套口径下的同一端点
    for tag, mask in (("fibA", ruleA), ("fibAuthor", is_auth)):
        v, c = sfrp4[mask], sfrp4_cnt[mask]
        rec[f"sfrp4_pct_expr_{tag}"] = float(np.mean(c > 0)) if c.size else np.nan
        rec[f"sfrp4_frac1_{tag}"] = w3.frac_above(v, 1.0)
        rec[f"sfrp4_frac2_{tag}"] = w3.frac_above(v, 2.0)
        rec[f"sfrp4_mean_{tag}"] = float(np.mean(v)) if v.size else np.nan
        rec[f"n_{tag}"] = int(mask.sum())

    # --- 规划一致性：算法口径 vs 作者注释
    inter = int(np.sum(ruleA & is_auth))
    rec["fib_rule_agreement"] = float(inter / max(1, np.sum(ruleA | is_auth)))
    rec["fib_rule_recall"] = float(inter / max(1, np.sum(is_auth)))
    rec["fib_rule_precision"] = float(inter / max(1, np.sum(ruleA)))

    # --- 非成纤维对照（回应"marker 是否成纤维特异"）
    nonfib = ~ruleA
    rec["sfrp4_mean_nonfib"] = float(np.mean(sfrp4[nonfib])) if nonfib.sum() else np.nan
    rec["sfrp4_frac1_nonfib"] = w3.frac_above(sfrp4[nonfib], 1.0)
    rec["sfrp4_all_pct_detect"] = float(np.mean(sfrp4_cnt > 0)) if n_qc else np.nan

    if rec["n_fib_ruleA"] < min_fib:
        return rec, f"成纤维不足（{rec['n_fib_ruleA']} < {min_fib}）"
    return rec, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="/home/xiutao/E/sfrp4_normal198732")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--min-cells", type=int, default=300)
    ap.add_argument("--min-fib", type=int, default=30)
    ap.add_argument("--only", default="")
    args = ap.parse_args()

    root = Path(args.root)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    mtx_dir = root / "data" / "mtx"

    genes = [l.strip() for l in open(mtx_dir / "genes.tsv")]
    meta = pd.read_csv(root / "data" / "meta_live.csv", encoding="utf-8-sig")
    meta["cell"] = meta["cell"].astype(str)

    w3 = load_week3()
    print(f"从 week3 导入 COMPARTMENT={list(w3.COMPARTMENT)} 基因数={len(genes)}", flush=True)

    donors = sorted(pd.read_csv(mtx_dir / "donor_cellcounts.csv").donor.astype(str))
    if args.only:
        donors = [d for d in donors if d in args.only.split(",")]

    rows, fails = [], []
    t0 = time.time()
    for i, d in enumerate(donors, 1):
        try:
            adata = build_adata(mtx_dir, d, genes, meta)
            rec, err = process_donor(w3, adata, d,
                                     min_cells=args.min_cells, min_fib=args.min_fib)
            if rec is None:
                fails.append({"gsm": d, "reason": err})
                print(f"[{i}/{len(donors)}] {d} 失败：{err}", flush=True)
                continue
            rec["status"] = "low_fib" if err else "ok"
            if err:
                fails.append({"gsm": d, "reason": err})
            rows.append(rec)
            print(f"[{i}/{len(donors)}] {d} cells={rec['n_cells']} "
                  f"fibA={rec['n_fib_ruleA']}({rec['fib_pct_of_cells_ruleA']:.2f}) "
                  f"authFib={rec['n_fib_author']} "
                  f"frac1_fibA={rec['sfrp4_frac1_fibA']:.3f} "
                  f"frac1_fibAuth={rec['sfrp4_frac1_fibAuthor']:.3f} "
                  f"agree={rec['fib_rule_agreement']:.2f}", flush=True)
            del adata
        except Exception as e:  # noqa: BLE001
            fails.append({"gsm": d, "reason": f"{type(e).__name__}: {e}"})
            print(f"[{i}/{len(donors)}] {d} 异常：{e}", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(outdir / "per_sample_metrics.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(fails).to_csv(outdir / "failures.csv", index=False, encoding="utf-8-sig")

    info = {"script": "21_process_198732.py", "dataset": "GSE198732",
            "source_tissue": "healthy breast, reduction mammoplasty (28 donors)",
            "cells_used": "Sort == Live_singlet only (unsorted live singlet gate)",
            "seed": SEED, "params": {"min_cells": args.min_cells, "min_genes": 200,
                                     "max_pct_mt": 20.0, "min_fib": args.min_fib,
                                     "target_sum": 1e4, "sfrp4_thr_lognorm": [1.0, 2.0]},
            "endpoint_definition": "sfrp4_frac1_fibA = fraction of ruleA fibroblasts "
                                   "with log1p(CP10K) SFRP4 >= 1.0",
            "n_donors_in": len(donors), "n_ok": int((df.status == "ok").sum())
            if len(df) else 0,
            "elapsed_s": round(time.time() - t0, 1)}
    (outdir / "run_info.json").write_text(json.dumps(info, ensure_ascii=False, indent=2),
                                          encoding="utf-8")
    print(f"完成：ok={(df.status == 'ok').sum() if len(df) else 0}/{len(donors)}，"
          f"耗时 {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
