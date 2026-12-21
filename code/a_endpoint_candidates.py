#!/usr/bin/env python
"""
a_endpoint_candidates.py — 主谱系敏感性终点基因的候选筛选（逐供者基线统计，只读）

目的
----
主终点目前只有一个基因（SFRP4，log1p(CP10K) >= 1 的细胞在区室内的比例）。外部评审要求
补一个敏感性终点基因。本脚本在**不看任何 rho / precision 结果**的前提下，统计每个候选基因
在作者注释成纤维细胞中的基线阳性比例与在高变基因集里的入选情况，供按预先写定的规则选取。

预先写定的选取规则（在任何 rho 计算之前固定）
----------------------------------------------
R1  不在任何门控面板里：COMPARTMENT（四区室评分）、AUDIT（审计面板）、MARKER_RULES（两条单标记规则）。
R2  在六个队列的表达矩阵中都存在。
R3  六个队列各自满足：390 个合格供者的「作者注释成纤维细胞中阳性比例」的逐供者中位数
    落在 [0.10, 0.90]（阳性 = log1p(CP10K) >= 1，与主终点同一阈值）。
    备用（仅当 R3 无基因通过时）：六队列均在 [0.05, 0.95] 且至少四个队列在 [0.10, 0.90]。
R4  并列时取「最居中」者：最大化 min_c min(m_c, 1 - m_c)，m_c 为队列 c 的中位阳性比例。
另报告（不参与选取）：基因在每供者 2000 个高变基因集里的入选供者比例；作者注释非成纤维细胞中的
阳性比例（特异性）。

自检
----
SFRP4 作为参照一并统计，逐供者与冻结表 `results/a6/gate_per_donor_all_plus.csv` 的
`sfrp4_frac1_author` / `sfrp4_frac1_nonfib` 比对（误差 <= 1e-6）。

用法（远端）
------------
  python a_endpoint_candidates.py --group cxg   --raw <h5ad 目录> --datasets 01ff5cf0 31f657dc --out <目录>
  python a_endpoint_candidates.py --group cxg   --raw <h5ad 目录> --datasets 05a8c945 --backed --out <目录>
  python a_endpoint_candidates.py --group breast --cohort gse176078|gse198732|czi --out <目录>
输出：`<out>/cand_<队列组>.csv`（逐供者一行，每基因三列：`inhvg_<g>`、`fibpos_<g>`、`nonfibpos_<g>`）。
"""

import argparse
import csv
import importlib.util
import re
import time
import traceback
from pathlib import Path

import numpy as np
import scanpy as sc

HERE = Path(__file__).resolve().parent


def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, HERE / fn)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


a5 = _load("a5", "a5_gate.py")

# 候选：按成纤维细胞 / CAF 状态的既有文献预先列出的基因（非穷举、非按结果挑选）；SFRP4 为参照
CANDIDATES = [
    "SFRP4",
    # 基质与 CAF 相关
    "POSTN", "FAP", "COL11A1", "INHBA", "CTHRC1", "SFRP2", "MMP11", "COL10A1", "ASPN", "COMP",
    "TNC", "AEBP1", "COL12A1", "COL4A1", "COL15A1", "MMP2", "TIMP1", "SPARC", "VIM",
    "FBLN2", "FBN1", "PRELP", "OGN", "COL6A3", "MFAP5", "LTBP1", "MMP3", "MMP1",
    "CCN2", "CYR61", "CCN5", "TGFB1", "TGFBR2",
    # 肌成纤维 / 收缩
    "TWIST1", "ZEB1", "S100A4", "ACTA2", "TAGLN", "MYL9", "CNN1", "NOTCH3",
    # 信号与分泌表型
    "SFRP1", "WNT5A", "WNT2", "BMP4", "IGF1", "CFD", "C3", "CXCL12", "IL6", "CXCL14",
    "HAS1", "HAS2", "PLA2G2A", "PTGIS", "ADH1B", "C7",
    # 正常成纤维标志
    "CD34", "PI16", "DPP4",
]


def gene_stats(sub, truth):
    n_fib, n_non = int(truth.sum()), int((~truth).sum())
    rec = {}
    hv = sub.var["highly_variable"].to_numpy().astype(bool)
    for g in CANDIDATES:
        if g not in sub.var_names:
            rec[f"inhvg_{g}"] = rec[f"fibpos_{g}"] = rec[f"nonfibpos_{g}"] = ""
            continue
        v = a5.dense(sub[:, g].X)
        pos = v >= 1.0
        rec[f"inhvg_{g}"] = int(bool(hv[sub.var_names.get_loc(g)]))
        rec[f"fibpos_{g}"] = round(float(np.mean(pos[truth])), 6) if n_fib else ""
        rec[f"nonfibpos_{g}"] = round(float(np.mean(pos[~truth])), 6) if n_non else ""
    return rec


def check_donor(sub, truth):
    a5.score_compartments(sub)      # 与冻结管线同序；只写 obs，不改 X
    a5.score_audit(sub)
    n_hvg = int(min(2000, max(200, sub.n_vars - 1)))
    sc.pp.highly_variable_genes(sub, n_top_genes=n_hvg, flavor="seurat", subset=False)
    rec = {"n_cells": int(sub.n_obs), "n_fib_author": int(truth.sum()), "status": "ok"}
    rec.update(gene_stats(sub, truth))
    return rec


def run_cxg(args, rows):
    import anndata as ad
    for h5 in sorted(Path(args.raw).glob("*.h5ad")):
        if h5.stem not in set(args.datasets):
            continue
        tag = h5.stem
        t0 = time.time()
        a = ad.read_h5ad(h5, backed="r") if args.backed else a5.load_counts(h5)[0]
        print(f"== {tag} shape={a.shape} backed={bool(args.backed)}", flush=True)
        truth_all = np.array([bool(re.search(a5.PAT_FIB, str(x), re.I))
                              for x in a.obs["cell_type"].astype(str)])
        dn_col = a.obs["donor_id"].astype(str).to_numpy()
        done = 0
        for dn in sorted(set(dn_col)):
            mask = dn_col == dn
            if int((truth_all & mask).sum()) < a5.MIN_FIB or int((~truth_all & mask).sum()) < a5.MIN_NONFIB:
                continue
            try:
                sub = a5.subset_donor(a, mask)
                sub.X = sub.X.astype(np.float32)
                sc.pp.normalize_total(sub, target_sum=1e4)
                sc.pp.log1p(sub)
                r = check_donor(sub, truth_all[mask])
                r.update(dataset=tag, donor=dn, gsm="")
                rows.append(r)
                done += 1
            except Exception:
                rows.append({"dataset": tag, "donor": dn, "gsm": "", "status": "error"})
                traceback.print_exc()
            if done % 25 == 0:
                print(f"  {tag} {done} donors, {time.time() - t0:.0f}s", flush=True)
        print(f"== {tag} done: {done} donors in {time.time() - t0:.0f}s", flush=True)
        if getattr(a, "file", None) is not None:
            a.file.close()


def run_breast(args, rows):
    b = _load("a6_breast_units", "a6_breast_units.py")
    ds_name = {"gse176078": "GSE176078", "gse198732": "GSE198732", "czi": "CZI_TNBC101"}[args.cohort]
    done = 0
    for gsm, donor, a, cell_type in b.READERS[args.cohort](a5, args.root):
        try:
            a, _ = b._prep(a, cell_type)
            a2 = b.qc_and_norm(a)
            if a2 is None:
                continue
            truth = a2.obs["cell_type"].map(
                lambda s: bool(re.search(a5.PAT_FIB, str(s), re.I))).to_numpy()
            if int(truth.sum()) < a5.MIN_FIB or int((~truth).sum()) < a5.MIN_NONFIB:
                continue
            r = check_donor(a2, truth)
            r.update(dataset=ds_name, donor=donor, gsm=gsm)
            rows.append(r)
            done += 1
        except Exception:
            rows.append({"dataset": ds_name, "donor": donor, "gsm": gsm, "status": "error"})
            traceback.print_exc()
    print(f"== {ds_name} done: {done} donors", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", required=True, choices=["cxg", "breast"])
    ap.add_argument("--raw")
    ap.add_argument("--datasets", nargs="*", default=[])
    ap.add_argument("--backed", action="store_true")
    ap.add_argument("--cohort", choices=["gse176078", "gse198732", "czi"])
    ap.add_argument("--root", default=None)
    ap.add_argument("--max-donors", type=int, default=0, help="试运行：只处理前 N 个合格供者（0 = 全部）")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    if args.group == "breast" and not args.root:
        args.root = {"gse176078": "/home/xiutao/E/sfrp4_gse176078/data/raw",
                     "gse198732": "/home/xiutao/E/sfrp4_normal198732",
                     "czi": "/home/xiutao/E/sfrp4_tnbc101/data/tnbc101_czi.h5ad"}[args.cohort]

    rows = []
    (run_breast if args.group == "breast" else run_cxg)(args, rows)
    if args.max_donors:
        rows = rows[: args.max_donors]

    cols = ["dataset", "donor", "gsm", "n_cells", "n_fib_author", "status"] + \
        [f"{p}_{g}" for g in CANDIDATES for p in ("inhvg", "fibpos", "nonfibpos")]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    name = args.cohort if args.group == "breast" else "_".join(args.datasets)
    with open(out / f"cand_{name}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    ok = [r for r in rows if r.get("status") == "ok"]
    print(f"[cand] {name}: donors={len(ok)} errors={len(rows) - len(ok)}", flush=True)


if __name__ == "__main__":
    main()
