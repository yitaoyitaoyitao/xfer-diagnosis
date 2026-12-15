#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
41_process_tnbc101.py — 第二个 TNBC 臂：ARTEMIS/CellxGene 101 例未治疗 TNBC。

数据: CZI CellxGene collection 0a117356-ecaa-4b82-a454-c15a4c9ec507
      "Single-cell atlas of untreated human triple negative breast cancer"
      (MD Anderson ARTEMIS 试验 NCT02276443; Nature 2026, PMID 42129561)
      427,823 cells / 101 donors / 10x 3' v2+v3 / suspension_type=cell（未分选）

口径与既有流程对齐（不在新队列上重新发明参数）：
  QC        : min_genes>=200, pct_mt<20, 供者细胞数>=300     （同 02）
  归一化    : raw counts -> CP10K -> log1p                   （同 02）
  成纤维判定: 主口径 = 作者注释 cell_type=='fibroblast'      （同 12，用作者注释）
             副口径 = 区室签名打分 ruleA（复用 02 的 COMPARTMENT/score，仅作一致性校验）
  端点      : SFRP4 log1p(CP10K) >= 1.0 占成纤维比例（frac1），>=2.0 与 counts>0 作敏感度

关键数据事实（已由 40/40b/40c 实测）：
  - X 是 log-normalized，raw.X 才是整数 counts -> 必须走 raw
  - 基因索引是 Ensembl ID，SFRP4 在 var['gene_symbols']
  - 101 供者中仅 29 个含被注释的 fibroblast（14,182 细胞）
  - 29 vs 72 例的 pCR 率无差异（Fisher p=0.269），仅细胞数更多（p=0.016）

用法:
    python 41_process_tnbc101.py --h5ad data/tnbc101_czi.h5ad --outdir results_tnbc101
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata import AnnData
import scanpy as sc

SEED = 0
np.random.seed(SEED)
sc.settings.verbosity = 1

# 与 02_process_samples.py 完全一致的区室签名（此处复制而非 import，避免跨目录耦合；
# 内容逐字相同，修改时须同步）
COMPARTMENT = {
    "fib":    ["COL1A1", "COL1A2", "COL3A1", "COL6A1", "DCN", "LUM", "PDGFRA", "FN1", "FBLN1"],
    "immune": ["PTPRC", "CD3D", "CD3E", "CD2", "MS4A1", "CD14", "LYZ", "NKG7", "CD68"],
    "endo":   ["PECAM1", "CDH5", "VWF", "CLDN5", "EGFL7"],
    "epi":    ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT5", "KRT14", "MUC1"],
}


def _install_sparse_shim():
    for name in ("csr_array", "csc_array", "coo_array"):
        cls = getattr(sp, name, None)
        if cls is None or hasattr(cls, "getnnz"):
            continue
        def _getnnz(self, axis=None, _cls=cls):
            return self._getnnz(axis=axis) if axis is not None else self._getnnz()
        cls.getnnz = _getnnz


_install_sparse_shim()


def read_col(obs: h5py.Group, name: str) -> np.ndarray:
    g = obs[name]
    if isinstance(g, h5py.Group):
        c = [x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][:]]
        codes = g["codes"][:]
        return np.array([c[i] if 0 <= i < len(c) else "" for i in codes], dtype=object)
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g[:]], dtype=object)


def dense(vec):
    return vec.toarray().ravel() if hasattr(vec, "toarray") else np.asarray(vec).ravel()


def score(adata, genes, name):
    g = [x for x in genes if x in adata.var_names]
    if len(g) < 2:
        adata.obs[name] = 0.0
        return 0
    sc.tl.score_genes(adata, g, score_name=name, ctrl_size=50, random_state=SEED)
    return len(g)


def frac_above(v, thr):
    return float(np.mean(v >= thr)) if v.size else float("nan")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--outdir", default="results_tnbc101")
    ap.add_argument("--min-cells", type=int, default=300)
    ap.add_argument("--min-genes", type=int, default=200)
    ap.add_argument("--max-mt", type=float, default=20.0)
    ap.add_argument("--only", default="", help="只跑指定 donor，逗号分隔")
    a = ap.parse_args()

    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    print("读取元数据与 raw counts ...", flush=True)
    with h5py.File(a.h5ad, "r") as f:
        obs = f["obs"]
        var = f["var"]
        genes = [x.decode() if isinstance(x, bytes) else str(x) for x in var["gene_symbols"][:]]
        pid = read_col(obs, "donor_id").astype(str)
        ctype = read_col(obs, "cell_type").astype(str)
        cstate = read_col(obs, "cell_state").astype(str) if "cell_state" in obs else np.array([""] * len(pid), dtype=object)
        pcr = read_col(obs, "pCR_status").astype(str) if "pCR_status" in obs else np.array([""] * len(pid), dtype=object)

        rX = f["raw"]["X"]
        n_obs, n_var = [int(x) for x in rX.attrs["shape"]]
        print(f"  矩阵 {n_obs:,} x {n_var:,}，组装 CSR（raw counts, float32）...", flush=True)
        X = sp.csr_matrix(
            (rX["data"][:].astype(np.float32), rX["indices"][:], rX["indptr"][:]),
            shape=(n_obs, n_var),
        )

    fib_donors = sorted(set(pid[ctype == "fibroblast"]))
    if a.only:
        keep = set(a.only.split(","))
        fib_donors = [d for d in fib_donors if d in keep]
    print(f"含 fibroblast 的供者 {len(fib_donors)} 例（101 例中）：{fib_donors[:8]}...", flush=True)

    var_df = pd.DataFrame({"gene_symbols": genes}).set_index("gene_symbols", drop=False)
    var_df.index.name = None

    rows, fails = [], []
    for i, d in enumerate(fib_donors, 1):
        t0 = time.time()
        try:
            mask = pid == d
            counts = X[mask]
            orig_idx = np.where(mask)[0]
            ad = AnnData(X=counts.copy(),
                         obs=pd.DataFrame({"donor": d},
                                          index=[str(j) for j in range(counts.shape[0])]),
                         var=var_df.copy())
            ad.var_names = pd.Index(genes, dtype=object)
            ad.var_names_make_unique()
            n_raw = ad.n_obs

            # ---- QC（与 02 一致）
            sc.pp.filter_cells(ad, min_genes=a.min_genes)
            sc.pp.filter_genes(ad, min_cells=3)
            ad.var["mt"] = ad.var_names.str.upper().str.startswith("MT-")
            sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
            ad = ad[ad.obs["pct_counts_mt"] < a.max_mt].copy()
            if ad.n_obs < a.min_cells:
                fails.append({"donor": d, "reason": f"QC 后细胞数不足（{ad.n_obs} < {a.min_cells}）"})
                print(f"[{i}/{len(fib_donors)}] {d} 跳过：QC 后 {ad.n_obs} 细胞", flush=True)
                continue

            # QC 后按原始行号回查标签（obs_names 即该供者内部行号，filter 过程保序）
            cell_pos = orig_idx[ad.obs_names.astype(int).to_numpy()]
            ct_d = ctype[cell_pos]
            cs_d = cstate[cell_pos]
            is_fib = ct_d == "fibroblast"
            is_caf = cs_d == "CAFs"
            n_qc = ad.n_obs
            med_umi = float(np.median(ad.obs["total_counts"]))

            ad.layers["counts"] = ad.X.copy()
            sc.pp.normalize_total(ad, target_sum=1e4)
            sc.pp.log1p(ad)
            ad.layers["lognorm"] = ad.X.copy()

            sfrp4 = dense(ad[:, "SFRP4"].layers["lognorm"]) if "SFRP4" in ad.var_names \
                else np.zeros(ad.n_obs)
            sfrp4_cnt = dense(ad[:, "SFRP4"].layers["counts"]) if "SFRP4" in ad.var_names \
                else np.zeros(ad.n_obs)

            out = {
                "donor": d, "label": "TNBC", "cohort": "CZI_TNBC101",
                "pCR_status": pcr[orig_idx][0] if len(orig_idx) else "",
                "n_raw": n_raw, "n_cells": n_qc, "median_umi": med_umi,
                "fib_pct_of_cells": float(is_fib.mean()),
                "n_fib_author": int(is_fib.sum()),
                "n_caf_state": int(is_caf.sum()),
            }

            # 作者口径
            for tag, m in (("auth", is_fib), ("cafstate", is_fib & is_caf)):
                v, c = sfrp4[m], sfrp4_cnt[m]
                out[f"sfrp4_pct_expr_{tag}"] = float(np.mean(c > 0)) if c.size else float("nan")
                out[f"sfrp4_frac1_{tag}"] = frac_above(v, 1.0)
                out[f"sfrp4_frac2_{tag}"] = frac_above(v, 2.0)
                out[f"sfrp4_mean_{tag}"] = float(np.mean(v)) if v.size else float("nan")
                out[f"n_{tag}"] = int(m.sum())

            # ---- 副口径：区室打分 ruleA（仅一致性校验）
            for comp, gs in COMPARTMENT.items():
                score(ad, gs, f"sc_{comp}")
            sc_cols = [f"sc_{c}" for c in COMPARTMENT]
            S = ad.obs[sc_cols].to_numpy()
            fib_i = sc_cols.index("sc_fib")
            others = np.delete(S, fib_i, axis=1)
            ruleA = (S[:, fib_i] > others.max(axis=1) + 0.05) & (S[:, fib_i] > 0)
            inter = np.sum(ruleA & is_fib)
            out["n_fib_ruleA"] = int(ruleA.sum())
            out["ann_precision"] = float(inter / max(1, ruleA.sum()))   # ruleA 中真是作者的 fib
            out["ann_recall"] = float(inter / max(1, is_fib.sum()))     # 作者 fib 中被 ruleA 捕获
            vA = sfrp4[ruleA]
            out["sfrp4_frac1_ruleA"] = frac_above(vA, 1.0)

            # 非成纤维对照（证明成纤维富集）
            nonfib = ~is_fib
            out["sfrp4_mean_nonfib"] = float(np.mean(sfrp4[nonfib])) if nonfib.sum() else float("nan")
            out["sfrp4_enrichment"] = (out["sfrp4_mean_auth"] / out["sfrp4_mean_nonfib"]
                                       if out.get("sfrp4_mean_nonfib") else float("nan"))

            rows.append(out)
            print(f"[{i}/{len(fib_donors)}] {d} cells={n_qc} fib={out['n_fib_author']} "
                  f"CAFs={out['n_caf_state']} frac1={out['sfrp4_frac1_auth']:.3f} "
                  f"(ruleA {out['sfrp4_frac1_ruleA']:.3f}) prec={out['ann_precision']:.2f} "
                  f"rec={out['ann_recall']:.2f} {time.time()-t0:.0f}s", flush=True)

        except Exception as e:  # noqa: BLE001
            print(f"[{i}/{len(fib_donors)}] {d} 失败 {type(e).__name__}: {e}", flush=True)
            traceback.print_exc()
            fails.append({"donor": d, "reason": f"{type(e).__name__}: {e}"})

    if not rows:
        sys.exit("全部供者失败")

    df = pd.DataFrame(rows)
    df.to_csv(outdir / "per_donor_metrics.csv", index=False, encoding="utf-8-sig")
    if fails:
        pd.DataFrame(fails).to_csv(outdir / "failures.csv", index=False, encoding="utf-8-sig")

    info = {
        "script": "41_process_tnbc101.py",
        "time": time.strftime("%Y-%m-%d %H:%M:%S"),
        "seed": SEED,
        "params": vars(a),
        "data_source": {
            "collection": "0a117356-ecaa-4b82-a454-c15a4c9ec507",
            "dataset_id": "af8c4fce-4c63-4671-b339-91a383cf36f6",
            "url": "https://datasets.cellxgene.cziscience.com/af8c4fce-4c63-4671-b339-91a383cf36f6.h5ad",
            "sra": "PRJNA1041570",
            "pmid": 42129561,
        },
        "n_donors_ok": len(df),
        "n_donors_failed": len(fails),
        "software": {"python": sys.version.split()[0], "scanpy": sc.__version__,
                     "numpy": np.__version__, "pandas": pd.__version__},
        "elapsed_s": round(time.time() - t_start, 1),
    }
    (outdir / "run_info.json").write_text(json.dumps(info, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\n完成 {len(df)} 例，失败 {len(fails)} 例，用时 {info['elapsed_s']}s")
    print(f"写出 {outdir/'per_donor_metrics.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
