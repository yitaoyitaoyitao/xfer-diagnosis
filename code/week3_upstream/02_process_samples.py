#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
02_process_samples.py
=====================
Week-3 裁决性验证 —— 第 2 步：逐样本处理，输出成纤维细胞中 SFRP4+ 的占比与状态。

为什么逐样本而不是整合
----------------------
本步要回答的是"同一个组织类型的样本里，成纤维细胞中 SFRP4+ 占多少"。
整合后合并所有细胞再算比例，会把批次差异混进生物学差异（Simpsons 悖论风险），
也会让正常组织与肿瘤的细胞数差异直接变成"权重差异"。因此：
    - 每个样本独立 QC、归一化、聚类、注释、统计；
    - 只在最后一步跨样本比较（03_analyze.py）。
这是本验证在方法学上的关键决定。

成纤维细胞判定采用双轨，互为交叉验证
------------------------------------
轨道 A（细胞级打分）：fib 签名高于 immune/endo/epi 三个区室签名。
轨道 B（簇级注释）：样本内 Leiden 聚类，取区室签名均值最大的类别为簇身份。
两轨结果都会输出；若两轨一致性低（<0.7），该样本会被标记为低可信，分析时可剔除。

SFRP4+ 阈值
-----------
SFRP4 属低表达基因，用 counts>0 会高估阳性率且受测序深度影响。因此主指标用
log1p(CP10K) 阈值：>=1.0（主）、>=2.0（敏感度）。同时输出 counts>0 的比例作为对照。
三个阈值都输出，任何结论都必须至少在两个阈值下同向，才认为稳健。

用法
----
    python 02_process_samples.py --manifest data/manifest.tsv --outdir results
    python 02_process_samples.py --manifest data/manifest.tsv --outdir results --save-h5ad

输出
----
    results/per_sample_metrics.csv   每样本一行，全部指标
    results/run_info.json            版本、参数、时间戳（可复现记录）
    results/fib_h5ad/<GSM>.h5ad      可选，仅成纤维细胞子集
"""

import argparse
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

import scanpy as sc

SEED = 0
np.random.seed(SEED)
sc.settings.verbosity = 1

# ---------------------------------------------------------------- 兼容垫片
# scanpy 1.11 的 neighbors 在部分样本上会拿到 scipy 的 csr_array（新版稀疏数组），
# 而它内部仍调用稀疏矩阵时代的 getnnz()，scipy>=1.15 已把该方法从 *_array 上移除，
# 报错 "'csr_array' object has no attribute 'getnnz'"。
# 这属于依赖版本冲突，不是数据问题；在进程内补回该方法即可，不改动解释器环境。
import scipy.sparse as _sp


def _install_sparse_shim():
    for name in ("csr_array", "csc_array", "coo_array"):
        cls = getattr(_sp, name, None)
        if cls is None or hasattr(cls, "getnnz"):
            continue
        def _getnnz(self, axis=None, _cls=cls):
            return self._getnnz(axis=axis) if axis is not None else self._getnnz()
        cls.getnnz = _getnnz


_install_sparse_shim()

# ---------------------------------------------------------------- 基因集
# 区室签名（用于判断细胞归属，不做精细亚群分类）
COMPARTMENT = {
    "fib":    ["COL1A1", "COL1A2", "COL3A1", "COL6A1", "DCN", "LUM", "PDGFRA", "FN1", "FBLN1"],
    "immune": ["PTPRC", "CD3D", "CD3E", "CD2", "MS4A1", "CD14", "LYZ", "NKG7", "CD68"],
    "endo":   ["PECAM1", "CDH5", "VWF", "CLDN5", "EGFL7"],
    "epi":    ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT5", "KRT14", "MUC1"],
}

# CAF 表型签名
MYCAF = ["ACTA2", "TAGLN", "MYL9", "CNN1", "MYH11", "TPM2"]
ICAF = ["IL6", "CXCL12", "LIF", "HAS1", "CXCL2", "CCL2", "PDGFRA"]
IFNG_SIG = ["STAT1", "IRF1", "CXCL9", "CXCL10", "CXCL11", "IDO1", "GBP1", "HLA-DRA"]
# 与原文机制轴直接对应的读出
AXIS_GENES = ["SFRP4", "TGFB1", "CD274", "STAT1", "SMAD3"]


def present(adata, genes):
    return [g for g in genes if g in adata.var_names]


def dense(vec):
    """兼容稀疏与稠密两种存储，统一取成 1 维 ndarray。"""
    return vec.toarray().ravel() if hasattr(vec, "toarray") else np.asarray(vec).ravel()


def score(adata, genes, name):
    g = present(adata, genes)
    if len(g) < 2:
        adata.obs[name] = 0.0
        return 0
    sc.tl.score_genes(adata, g, score_name=name, ctrl_size=50, random_state=SEED)
    return len(g)


def frac_above(vec, thr):
    return float(np.mean(vec >= thr)) if vec.size else np.nan


# ---------------------------------------------------------------- 单样本处理
def process_one(row, outdir, save_h5ad, min_cells, min_genes, max_mt):
    gsm, title, label, sdir = row["gsm"], row["title"], row["label"], row["dir"]
    t0 = time.time()
    adata = sc.read_10x_mtx(sdir, var_names="gene_symbols", make_unique=True, cache=False)
    adata.var_names_make_unique()
    if _sp.issparse(adata.X):  # 统一成传统 csr_matrix，规避 scanpy 对 csr_array 的兼容缺口
        adata.X = _sp.csr_matrix(adata.X)
    n_raw = adata.n_obs

    # --- QC
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_genes(adata, min_cells=3)
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    adata = adata[adata.obs["pct_counts_mt"] < max_mt].copy()
    if adata.n_obs < min_cells:
        return None, f"QC 后细胞数不足（{adata.n_obs} < {min_cells}）"

    n_qc = adata.n_obs
    median_umi = float(np.median(adata.obs["total_counts"]))
    mean_umi = float(np.mean(adata.obs["total_counts"]))
    mean_mt = float(np.mean(adata.obs["pct_counts_mt"]))

    # --- 归一化，保留原始 counts 与 lognorm 两层
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.layers["lognorm"] = adata.X.copy()

    # --- 区室打分
    n_gene_used = {}
    for comp, genes in COMPARTMENT.items():
        n_gene_used[comp] = score(adata, genes, f"sc_{comp}")

    sc_cols = [f"sc_{c}" for c in COMPARTMENT]
    S = adata.obs[sc_cols].to_numpy()

    # 轨道 A：细胞级规则
    fib_i = sc_cols.index("sc_fib")
    others = np.delete(S, fib_i, axis=1)
    ruleA = (S[:, fib_i] > others.max(axis=1) + 0.05) & (S[:, fib_i] > 0)

    # 轨道 B：簇级注释
    n_hvg = int(min(2000, max(200, adata.n_vars - 1)))
    sc.pp.highly_variable_genes(adata, n_top_genes=n_hvg, flavor="seurat", subset=False)
    sc.pp.scale(adata, max_value=10)
    n_pcs = min(30, adata.n_obs - 1, adata.n_vars - 1)
    sc.tl.pca(adata, n_comps=max(2, n_pcs), random_state=SEED)
    try:
        # 强制 sklearn 精确 kNN：默认走 pynndescent → umap → numba，
        # 在 numpy 2.2 + numba 0.68 下会因非连续 float32 数组报 TypingError（40 例中 8 例触发）。
        # 代价是略慢，但结果确定、无随机近似，对 1e3–2e4 细胞的单样本完全够用。
        sc.pp.neighbors(adata, n_neighbors=15, n_pcs=max(2, n_pcs), random_state=SEED,
                        transformer="sklearn")
    except TypeError:  # 老版本 scanpy 无 transformer 参数
        sc.pp.neighbors(adata, n_neighbors=15, n_pcs=max(2, n_pcs), random_state=SEED)
    try:
        sc.tl.leiden(adata, resolution=0.6, random_state=SEED, key_added="leiden")
    except Exception:  # noqa: BLE001  leidenalg 缺失时退回 louvain
        sc.tl.louvain(adata, resolution=0.6, random_state=SEED, key_added="leiden")

    # 关键：scale 已把 adata.X 覆盖为标准化后的稠密矩阵，
    # 而下游 score_genes 与表达统计都必须基于 log1p 归一化数据，这里显式还原。
    adata.X = adata.layers["lognorm"].copy()

    cl_mean = adata.obs.groupby("leiden", observed=True)[sc_cols].mean()
    cl_label = cl_mean.idxmax(axis=1)
    fib_clusters = set(cl_label[cl_label == "sc_fib"].index)
    ruleB = adata.obs["leiden"].isin(fib_clusters).to_numpy()

    # 两轨一致性：在"轨道 A 认为是 fib"的细胞里，轨道 B 也认为是 fib 的比例（取对称 F1 的近似）
    inter = np.sum(ruleA & ruleB)
    agree = float(inter / max(1, np.sum(ruleA | ruleB)))
    # 召回率：细胞级判为 fib 的细胞中，簇级也判为 fib 的比例。
    # Jaccard 会因"簇级多标了一个边界簇"而大幅下降（簇级天然覆盖更宽），
    # 因此用召回率作为主门控，Jaccard 保留为诊断指标。
    recall = float(inter / max(1, np.sum(ruleA)))

    # --- 回到 lognorm 表达（scale 后 X 已变，用 layer 还原）
    sfrp4 = dense(adata[:, "SFRP4"].layers["lognorm"]) if "SFRP4" in adata.var_names \
        else np.zeros(adata.n_obs)
    sfrp4_cnt = dense(adata[:, "SFRP4"].layers["counts"]) if "SFRP4" in adata.var_names \
        else np.zeros(adata.n_obs)

    out = {
        "gsm": gsm, "title": title, "label": label,
        "n_raw": n_raw, "n_cells": n_qc,
        "median_umi": median_umi, "mean_umi": mean_umi, "mean_pct_mt": mean_mt,
        "n_fib_ruleA": int(ruleA.sum()), "n_fib_ruleB": int(ruleB.sum()),
        "fib_rule_agreement": agree,
        "fib_rule_recall": recall,
        "fib_pct_of_cells_ruleA": float(ruleA.mean()),
        "fib_pct_of_cells_ruleB": float(ruleB.mean()),
    }

    for tag, mask in (("A", ruleA), ("B", ruleB)):
        v, c = sfrp4[mask], sfrp4_cnt[mask]
        out[f"sfrp4_pct_expr_fib{tag}"] = float(np.mean(c > 0)) if c.size else np.nan
        out[f"sfrp4_frac1_fib{tag}"] = frac_above(v, 1.0)
        out[f"sfrp4_frac2_fib{tag}"] = frac_above(v, 2.0)
        out[f"sfrp4_mean_fib{tag}"] = float(np.mean(v)) if v.size else np.nan
        out[f"n_fib{tag}"] = int(mask.sum())

    # 对照：非成纤维细胞中的 SFRP4（用于证明成纤维富集，回应 marker 特异性质疑）
    nonfib = ~ruleA
    out["sfrp4_mean_nonfib"] = float(np.mean(sfrp4[nonfib])) if nonfib.sum() else np.nan
    out["sfrp4_frac1_nonfib"] = frac_above(sfrp4[nonfib], 1.0)
    out["sfrp4_enrichment"] = (out["sfrp4_mean_fibA"] / out["sfrp4_mean_nonfib"]
                               if out.get("sfrp4_mean_nonfib") else np.nan)

    # --- 状态读出：全体成纤维 vs SFRP4+ 成纤维
    adata.obs["is_fib"] = ruleA
    adata.obs["sfrp4_pos"] = sfrp4 >= 1.0
    fib_mask = np.asarray(ruleA, dtype=bool)
    pos_mask = fib_mask & np.asarray(sfrp4 >= 1.0, dtype=bool)
    sub_all = adata[fib_mask].copy()
    sub_pos = adata[pos_mask].copy()

    for sig_name, genes in (("mycaf", MYCAF), ("icaf", ICAF), ("ifng", IFNG_SIG)):
        for tagname, sub in (("fibA", sub_all), ("posfibA", sub_pos)):
            if sub.n_obs >= 20:
                g = present(sub, genes)
                if len(g) >= 2:
                    sc.tl.score_genes(sub, g, score_name=f"_{sig_name}", ctrl_size=50, random_state=SEED)
                    out[f"{sig_name}_{tagname}"] = float(sub.obs[f"_{sig_name}"].mean())
                else:
                    out[f"{sig_name}_{tagname}"] = np.nan
            else:
                out[f"{sig_name}_{tagname}"] = np.nan

    # 机制轴单基因均值（在 SFRP4+ 成纤维中）
    for g in AXIS_GENES:
        key = f"axis_{g}_posfibA"
        if sub_pos.n_obs >= 20 and g in sub_pos.var_names:
            out[key] = float(np.mean(dense(sub_pos[:, g].layers["lognorm"])))
        else:
            out[key] = np.nan

    if save_h5ad and sub_all.n_obs > 0:
        (outdir / "fib_h5ad").mkdir(parents=True, exist_ok=True)
        keep = sub_all.copy()
        keep.X = keep.layers["lognorm"].copy()
        keep.write_h5ad(outdir / "fib_h5ad" / f"{gsm}.h5ad")

    out["elapsed_s"] = round(time.time() - t0, 1)
    return out, None


# ---------------------------------------------------------------- 主流程
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default="data/manifest.tsv")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--save-h5ad", action="store_true", help="保存成纤维细胞子集（占用磁盘较多）")
    ap.add_argument("--min-cells", type=int, default=300)
    ap.add_argument("--min-genes", type=int, default=200)
    ap.add_argument("--max-mt", type=float, default=20.0)
    ap.add_argument("--only", default="", help="只跑指定 GSM，逗号分隔，便于调试")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    man = pd.read_csv(args.manifest, sep="\t")
    if args.only:
        keep = set(args.only.split(","))
        man = man[man["gsm"].isin(keep)]
    print(f"待处理样本：{len(man)} 例（Normal {(man.label == 'Normal').sum()}，"
          f"TNBC {(man.label == 'TNBC').sum()}）", flush=True)

    rows, fails = [], []
    for i, (_, r) in enumerate(man.iterrows(), 1):
        print(f"\n[{i}/{len(man)}] {r['title']} ({r['gsm']}) ...", flush=True)
        try:
            out, err = process_one(r, outdir, args.save_h5ad,
                                   args.min_cells, args.min_genes, args.max_mt)
            if out is None:
                print(f"  跳过：{err}", flush=True)
                fails.append({"gsm": r["gsm"], "title": r["title"], "reason": err})
            else:
                rows.append(out)
                print(f"  完成：{out['n_cells']} 细胞，fib {out['n_fib_ruleA']}，"
                      f"SFRP4+ {out['sfrp4_frac1_fibA']:.3f}（A）/ {out['sfrp4_frac1_fibB']:.3f}（B），"
                      f"两轨一致 {out['fib_rule_agreement']:.2f}，{out['elapsed_s']}s", flush=True)
        except Exception as e:  # noqa: BLE001
            print(f"  失败：{type(e).__name__}: {e}", flush=True)
            traceback.print_exc()
            fails.append({"gsm": r["gsm"], "title": r["title"], "reason": f"{type(e).__name__}: {e}"})

    if not rows:
        sys.exit("全部样本失败，请检查数据路径与依赖。")

    df = pd.DataFrame(rows)
    df.to_csv(outdir / "per_sample_metrics.csv", index=False, encoding="utf-8-sig")
    print(f"\n已写出 {outdir / 'per_sample_metrics.csv'}（{len(df)} 行）")

    if fails:
        pd.DataFrame(fails).to_csv(outdir / "process_failures.csv", index=False, encoding="utf-8-sig")
        print(f"失败 {len(fails)} 例，详见 results/process_failures.csv")

    info = {
        "script": "02_process_samples.py",
        "time": time.strftime("%Y-%m-%d %H:%M:%S"),
        "seed": SEED,
        "params": vars(args),
        "software": {
            "python": sys.version.split()[0],
            "scanpy": sc.__version__,
            "numpy": np.__version__,
            "pandas": pd.__version__,
        },
        "n_samples_ok": len(df),
        "n_samples_failed": len(fails),
    }
    with open(outdir / "run_info.json", "w", encoding="utf-8") as f:
        json.dump(info, f, ensure_ascii=False, indent=2)
    print("完成。下一步：python 03_analyze.py --metrics results/per_sample_metrics.csv")


if __name__ == "__main__":
    main()
