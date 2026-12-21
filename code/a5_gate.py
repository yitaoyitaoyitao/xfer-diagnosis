#!/usr/bin/env python
"""
A-5 跑批 · 第 2 步：三族门控规则 vs 作者注释，逐供者计算 P/R/ratio。

规则族（全部以作者 cell_type 为真值，只换"调用方"）：
  R1 双轨打分门控  ruleA：四区室 score_genes 的 argmax + 0.05 边际（week3/02_process_samples.py 原实现）
                   ruleB：Leiden 簇级 argmax（同文件）
  R2 单标记阈值   COL1A1 lognorm >= 1.0（与 SFRP4 判阳阈值同一约定）；PDGFRA 作副指标
  R3 聚类后 bulk 相关  cluster 均值谱 vs 作者成纤维 pseudobulk 的 Pearson r，取 r>=0.8 的簇

真值：作者注释里的成纤维等价群（fibroblast / stellate / pericyte / stromal），由 infer_comp 判定。
区室签名与 week3 完全一致，不新增基因。

关键实现约束（都是踩过的坑）：
  - CELLxGENE 的 var_names 是 Ensembl ID，符号在 feature_name / gene_symbol 列
  - 31f657dc / 4dd00779 的 X 已是 log 归一化，原始 counts 在 .raw
  - 01ff5cf0 的 X 本身就是整数 counts，且无 .raw
  - 标签大小写：正则必须 re.I，否则 T/B 细胞全落到 other

用法：
  python a5_gate.py --raw raw --outdir results --datasets 01ff5cf0 31f657dc [--max-donors N]
"""

import argparse
import csv
import json
import os
import platform
import re
import sys
import time
import traceback
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from threadpoolctl import threadpool_limits

SEED = 0
COMPARTMENT = {
    "fib":    ["COL1A1", "COL1A2", "COL3A1", "COL6A1", "DCN", "LUM", "PDGFRA", "FN1", "FBLN1"],
    "immune": ["PTPRC", "CD3D", "CD3E", "CD2", "MS4A1", "CD14", "LYZ", "NKG7", "CD68"],
    "endo":   ["PECAM1", "CDH5", "VWF", "CLDN5", "EGFL7"],
    "epi":    ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT5", "KRT14", "MUC1"],
}
# 2026-12-13 修正：原正则漏掉 `CAF` / `CAFs` / `myoCAF` / `iCAF` 等缩写，
# 于是 GSE176078 的 `celltype_major == "CAFs"` 被判成非成纤维 → 该队列 0 个可行供者。
# 已跑的 3 个组织（肺/胰腺/结肠，CELLxGENE 的 `cell_type`）用的是全称 `fibroblast`，
# 故本次修正对 15 单元**零影响**（见 A6_MERGE_REPORT §1 的逐格复核）。
# 注意 `myoCAF`/`iCAF`/`apCAF` 中间有词边界，`\bcaf` 匹配不到，故并列 `caf`。
PAT_FIB = r"fibroblast|fibro|stellate|myofibro|pericyte|mesenchym|stromal|caf"
MARKER_RULES = {"COL1A1": 1.0, "PDGFRA": 1.0}

# --- R2 纯度审计（2026-12-13 加）
# 为什么需要**两套** marker：
#   ① 标准里 R2 的字面定义是「判出细胞中表达 ≥1 个非目标谱系 marker 的比例」，
#      用的是 COMPARTMENT 面板。但 ruleA/ruleB 的调用本身就建立在同一套面板的 argmax 上，
#      对这两条规则而言该指标与门控高度相关，且被 ambient RNA 抬高的底噪不为 0；
#   ② 因此再加一套与 COMPARTMENT **完全不重叠** 的审计面板 AUDIT（逐基因有交集检查见
#      a_r2_calib.py 的断言），用 argmax(+0.05) 判归属。它不参与任何门控，是外部审计。
# 关键量 off_marker_in_truefib = 真成纤维细胞中踩中非目标 marker 的比例，即该指标自身的
# 假阳性地板；若它高于阈值，则 B3 上界不成立（TP 也会被计入 purity_out）。
AUDIT = {
    "fib":    ["COL5A1", "COL5A2", "COL8A1", "PDGFRB", "MFAP4", "THY1", "ELN"],
    "immune": ["CD3G", "CD247", "CD79A", "CD79B", "AIF1", "TYROBP", "C1QA", "ITGAM"],
    "endo":   ["FLT1", "KDR", "ESAM", "RAMP2", "SOX17"],
    "epi":    ["KRT7", "KRT10", "KRT13", "SFN", "CEACAM6", "TFF1", "ELF3", "KRT15"],
}
AUTHOR_COMP = [
    (re.compile(PAT_FIB, re.I), "fib"),
    (re.compile(r"t cell|cd4|cd8|b cell|plasma|natural killer|\bnk\b|monocyte|macrophage|"
                r"dendritic|mast|neutrophil|lymphocyte|immune|myeloid|granulocyte", re.I), "immune"),
    (re.compile(r"endothelial|lymphatic|vein|artery|capillar", re.I), "endo"),
    (re.compile(r"epithelial|keratinocyte|basal|luminal|acinar|ductal|secretory|club|"
                r"alveolar|hepatocyte|enterocyte|goblet|tuft|neuroendocrine|mesothelial", re.I), "epi"),
]
PUR_OFF_GENES = ("immune", "endo", "epi")
MIN_FIB = 20        # 与 week3 的 min_caf 一致
MIN_NONFIB = 100
BULK_R = 0.80


def dense(m):
    return m.toarray().ravel() if hasattr(m, "toarray") else np.asarray(m).ravel()


def load_counts(h5: Path):
    """返回 (adata_with_counts, var_symbol_map)，统一把 var_names 换成基因符号。"""
    a = ad.read_h5ad(h5)
    src = "X"
    print(f"    [load] {Path(h5).name} n_obs={a.n_obs} raw={a.raw is not None}", flush=True)
    if a.raw is not None:
        a = ad.AnnData(X=a.raw.X, obs=a.obs.copy(), var=a.raw.var.copy())
        src = "raw"
    # 符号列
    sym = None
    for c in ("feature_name", "gene_symbol"):
        if c in a.var.columns:
            sym = a.var[c].astype(str).to_numpy()
            break
    if sym is not None:
        a.var["symbol"] = sym
        a.var_names = pd.Index(sym).astype(str)
        a.var_names_make_unique()
    return a, src


def subset_donor(src, mask):
    """从一个（可能 backed 的）AnnData 取出某供者的 counts 版 AnnData。

    CELLxGENE 多数文件的 X 已是 log1p，counts 在 .raw；backed 切片会连 .raw 一起带出。
    """
    sub = src[mask].to_memory() if getattr(src, "isbacked", False) else src[mask].copy()
    if sub.raw is not None:
        a = ad.AnnData(X=sub.raw.X, obs=sub.obs.copy(), var=sub.raw.var.copy())
    else:
        a = ad.AnnData(X=sub.X, obs=sub.obs.copy(), var=sub.var.copy())
    for c in ("feature_name", "gene_symbol"):
        if c in a.var.columns:
            a.var_names = pd.Index(a.var[c].astype(str))
            a.var_names_make_unique()
            break
    return a


def score_compartments(a):
    used = {}
    for comp, genes in COMPARTMENT.items():
        g = [x for x in genes if x in a.var_names]
        used[comp] = len(g)
        if g:
            sc.tl.score_genes(a, g, score_name=f"sc_{comp}", ctrl_size=50, random_state=SEED)
        else:
            a.obs[f"sc_{comp}"] = 0.0
    return used


def score_audit(a):
    """独立审计面板打分（与 COMPARTMENT 零重叠，不参与任何门控）。"""
    used = {}
    for comp, genes in AUDIT.items():
        g = [x for x in genes if x in a.var_names]
        used[comp] = len(g)
        if g:
            sc.tl.score_genes(a, g, score_name=f"au_{comp}", ctrl_size=50, random_state=SEED)
        else:
            a.obs[f"au_{comp}"] = 0.0
    return used


def author_comp(labels):
    """作者注释 → 粗区室（仅供诊断，不参与任何判据）。"""
    pats = AUTHOR_COMP
    out = np.empty(len(labels), dtype=object)
    for i, x in enumerate(labels):
        s = str(x)
        for pat, c in pats:
            if pat.search(s):
                out[i] = c
                break
        else:
            out[i] = "other"
    return out


def rule_a(a):
    cols = [f"sc_{c}" for c in COMPARTMENT]
    S = a.obs[cols].to_numpy()
    fi = cols.index("sc_fib")
    others = np.delete(S, fi, axis=1)
    return (S[:, fi] > others.max(axis=1) + 0.05) & (S[:, fi] > 0)


def rule_b(a):
    """簇级 argmax；失败时返回 None（不静默退化成 ruleA）。

    注意 1：这里必须用**显式副本**保存 lognorm。早期版本写 `a.raw = a` 是自引用，
    `sc.pp.scale` 就地改写 .X 时会连带污染暂存矩阵（是否发生取决于 scale 是否换新数组，
    属不可靠行为），故改为 copy()，勿改回。

    注意 2：HVG/PCA/neighbors/leiden 整段必须在 **BLAS 单线程**下跑。多线程 BLAS 的
    归约顺序不固定，PCA 末位差异会让 Leiden 的簇边界翻动——实测同一份数据
    `OMP_NUM_THREADS=4` 与默认值相比，27 个供者中 10 个的 ruleB/ruleC 计数改变
    （KNUH05 的 ruleB ratio 1.55→1.11），ruleA 不受影响。固定线程后跨环境逐字节可复现。
    """
    with threadpool_limits(limits=1, user_api="blas"):
        return _rule_b_core(a)


def _rule_b_core(a):
    n_hvg = int(min(2000, max(200, a.n_vars - 1)))
    sc.pp.highly_variable_genes(a, n_top_genes=n_hvg, flavor="seurat", subset=False)
    lognorm = a.X.copy()
    sc.pp.scale(a, max_value=10)
    n_pcs = int(min(30, a.n_obs - 1, a.n_vars - 1))
    sc.tl.pca(a, n_comps=max(2, n_pcs), random_state=SEED)
    try:
        sc.pp.neighbors(a, n_neighbors=15, n_pcs=max(2, n_pcs), random_state=SEED,
                        transformer="sklearn")
    except TypeError:
        sc.pp.neighbors(a, n_neighbors=15, n_pcs=max(2, n_pcs), random_state=SEED)
    key = "leiden"
    try:
        sc.tl.leiden(a, resolution=0.6, random_state=SEED, key_added=key)
    except Exception:
        sc.tl.louvain(a, resolution=0.6, random_state=SEED, key_added=key)
    a.X = lognorm
    cols = [f"sc_{c}" for c in COMPARTMENT]
    cl = a.obs.groupby(key, observed=True)[cols].mean()
    lab = cl.idxmax(axis=1)
    fib_cl = set(lab[lab == "sc_fib"].index)
    return a.obs[key].isin(fib_cl).to_numpy(), a.obs[key].astype(str).to_numpy()


def rule_bulk_corr(a, truth, clusters):
    """R3：cluster 均值谱 vs 作者成纤维 pseudobulk 的 Pearson r，r>=0.8 判成纤维。"""
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    hv = np.asarray(a.var["highly_variable"].to_numpy() if "highly_variable" in a.var else
                    np.ones(a.n_vars, bool))
    Xh = X[:, hv]
    fib_rows = np.where(truth)[0]
    if fib_rows.size < 10:
        return None
    ref = np.asarray(Xh[fib_rows].mean(axis=0)).ravel()
    calls = np.zeros(a.n_obs, bool)
    for cl in np.unique(clusters):
        m = clusters == cl
        mu = np.asarray(Xh[m].mean(axis=0)).ravel()
        if mu.std() == 0 or ref.std() == 0:
            continue
        r = float(np.corrcoef(ref, mu)[0, 1])
        if r >= BULK_R:
            calls[m] = True
    return calls


def metrics(called, truth):
    tp = int(np.sum(called & truth))
    nc = int(np.sum(called))
    na = int(np.sum(truth))
    p = tp / nc if nc else np.nan
    r = tp / na if na else np.nan
    return {
        "tp": tp, "called": nc, "author": na,
        "precision": round(p, 4) if nc else np.nan,
        "recall": round(r, 4) if na else np.nan,
        "ratio": round(nc / na, 4) if na else np.nan,
        "f1": round(2 * p * r / (p + r), 4) if nc and na and (p + r) > 0 else np.nan,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--datasets", nargs="*", default=None)
    ap.add_argument("--max-donors", type=int, default=None)
    ap.add_argument("--backed", action="store_true",
                    help="逐供者从磁盘切片（30 GB 级 h5ad 必须用，否则内存放不下）")
    ap.add_argument("--truth-regex", default=None,
                    help="覆盖 PAT_FIB 的参考标签正则（默认用 PAT_FIB；供 v46 较窄参考敏感性）")
    ap.add_argument("--shard", default=None,
                    help="i/n：只处理供者唯一顺序的第 i 片（0 起，i::n），用于并行；输出仍写同一 CSV")
    args = ap.parse_args()
    if args.truth_regex:
        global PAT_FIB
        PAT_FIB = args.truth_regex

    raw, out = Path(args.raw), Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    files = sorted(raw.glob("*.h5ad"))
    if args.datasets:
        files = [f for f in files if f.stem in set(args.datasets)]

    rows, meta = [], []
    t0 = time.time()

    for h5 in files:
        tag = h5.stem
        print(f"\n{'='*10} {tag}", flush=True)
        ct_col = "cell_type"
        dn_col = "donor_id"
        if args.backed:
            a = ad.read_h5ad(h5, backed="r")
            src = "backed"
            n_var = a.n_vars
        else:
            a, src = load_counts(h5)
            n_var = a.n_vars
        print(f"  counts 来源={src}  shape={a.shape}  供者={a.obs[dn_col].nunique()}", flush=True)

        truth_all = np.array([bool(re.search(PAT_FIB, str(x), re.I))
                              for x in a.obs[ct_col].astype(str)])
        print(f"  作者成纤维 {int(truth_all.sum())} 细胞", flush=True)

        donors = list(a.obs[dn_col].astype(str).unique())
        if args.max_donors:
            donors = donors[: args.max_donors]
        if args.shard:
            si, sn = (int(x) for x in args.shard.split("/"))
            assert 0 <= si < sn
            donors = donors[si::sn]

        for di, dn in enumerate(donors, 1):
            mask = (a.obs[dn_col].astype(str) == dn).to_numpy()
            n_fib = int((truth_all & mask).sum())
            n_non = int((~truth_all & mask).sum())
            if n_fib < MIN_FIB or n_non < MIN_NONFIB:
                rows.append({"dataset": tag, "donor": dn, "n_cells": int(mask.sum()),
                             "n_fib_author": n_fib, "status": "skipped(样本量不足)"})
                continue
            try:
                sub = subset_donor(a, mask)
                sub.X = sub.X.astype(np.float32)
                sc.pp.normalize_total(sub, target_sum=1e4)
                sc.pp.log1p(sub)
                used = score_compartments(sub)
                truth = truth_all[mask]
                rec = {"dataset": tag, "donor": dn, "n_cells": int(sub.n_obs),
                       "n_fib_author": n_fib, "n_nonfib_author": n_non,
                       "status": "ok",
                       "genes_fib": used["fib"], "genes_immune": used["immune"],
                       "genes_endo": used["endo"], "genes_epi": used["epi"]}

                # --- R2 纯度审计：三个口径 + 指标自身的假阳性地板
                # 三个口径的差别就是标定问题的核心：
                #   purity_out    : COMPARTMENT 面板里任一非目标 marker >= 1  （标准字面定义）
                #   purity_out2   : 其中 >= 2 个（单标记假阳性的粗滤）
                #   purity_outInd : AUDIT 独立面板 argmax(+0.05) 判非目标（与门控无交集）
                aud_used = score_audit(sub)
                off_genes = [g for c in PUR_OFF_GENES for g in COMPARTMENT[c] if g in sub.var_names]
                if off_genes:
                    off_cnt = np.column_stack(
                        [dense(sub[:, g].X) >= 1.0 for g in off_genes]).sum(axis=1)
                else:
                    off_cnt = np.zeros(sub.n_obs, dtype=int)
                au = sub.obs[[f"au_{c}" for c in AUDIT]].to_numpy()
                au_fib, au_off = au[:, 0], np.delete(au, 0, axis=1).max(axis=1)
                off_ind = (au_off > au_fib + 0.05) & (au_off > 0)
                acomp = author_comp(sub.obs[ct_col].astype(str).to_numpy())
                a_lab = sub.obs[ct_col].astype(str).to_numpy()
                rec["n_off_genes"] = len(off_genes)
                rec["n_audit_genes"] = ";".join(f"{c}={aud_used[c]}" for c in AUDIT)
                # 关键：真成纤维自身踩中非目标 marker 的比例 = 该指标的假阳性地板。
                rec["off_marker_in_truefib"] = round(float(np.mean(off_cnt[truth] >= 1)), 6) if truth.sum() else ""
                rec["off_marker_in_truefib2"] = round(float(np.mean(off_cnt[truth] >= 2)), 6) if truth.sum() else ""
                rec["off_ind_in_truefib"] = round(float(np.mean(off_ind[truth])), 6) if truth.sum() else ""

                ra = rule_a(sub)

                calls = {"ruleA": ra}
                for k, v in metrics(ra, truth).items():
                    rec[f"ruleA_{k}"] = v

                rb, cl = rule_b(sub)
                for k, v in metrics(rb, truth).items():
                    rec[f"ruleB_{k}"] = v
                rec["ruleB_agree_jaccard"] = round(
                    float(np.sum(ra & rb) / max(1, np.sum(ra | rb))), 4)
                calls["ruleB"] = rb

                bulk = rule_bulk_corr(sub, truth, cl)
                if bulk is None:
                    rec["ruleC_status"] = "skipped(作者 fib<10)"
                else:
                    rec["ruleC_status"] = "ok"
                    for k, v in metrics(bulk, truth).items():
                        rec[f"ruleC_{k}"] = v
                    calls["ruleC"] = bulk

                # R2 单标记阈值
                for g, thr in MARKER_RULES.items():
                    if g not in sub.var_names:
                        rec[f"marker{g}_status"] = "gene_absent"
                        continue
                    v = dense(sub[:, g].X)
                    called = v >= thr
                    rec[f"marker{g}_status"] = "ok"
                    for k, val in metrics(called, truth).items():
                        rec[f"marker{g}_{k}"] = val
                    calls[f"marker{g}"] = called

                # --- R2 逐规则纯度（calls 此时已含 ruleA/B/C + marker*；与 SFRP4 无关，故独立成段）
                for rtag, msk in calls.items():
                    nc = int(msk.sum())
                    rec[f"n_called_{rtag}"] = nc
                    if not nc:
                        rec[f"purity_out_{rtag}"] = ""
                        continue
                    rec[f"purity_out_{rtag}"] = round(float(np.mean(off_cnt[msk] >= 1)), 6)
                    rec[f"purity_out2_{rtag}"] = round(float(np.mean(off_cnt[msk] >= 2)), 6)
                    rec[f"purity_outInd_{rtag}"] = round(float(np.mean(off_ind[msk])), 6)
                    rec[f"off_true_{rtag}"] = round(float(np.mean(~truth[msk])), 6)
                    for c in ("immune", "endo", "epi", "other"):
                        rec[f"fpcomp_{c}_{rtag}"] = int(np.sum(msk & ~truth & (acomp == c)))
                    fp = msk & ~truth
                    if fp.sum():
                        u, cnts = np.unique(a_lab[fp], return_counts=True)
                        j = int(np.argmax(cnts))
                        rec[f"fp_toplabel_{rtag}"] = f"{u[j]}:{cnts[j]}"

                # --- 端点 + 污染项 q（一次算完全部规则）
                # 判阳口径与 week3 一致：log1p(CP10K) >= 1.0
                #   sfrp4_frac1_{tag}  门控域内 SFRP4+ 比例 = p̃（rho 的原料）
                #   sfrp4_frac1_nonfib 作者非成纤维细胞的 SFRP4+ 比例 = q_all（结构性，与规则无关）
                #   q_fp_{tag}         被错判进来的细胞（called & ~author）的 SFRP4+ 比例 = q
                #   k_{tag}            污染比 =(called-tp)/author，负值=漏选
                # 稀释式 p̃=(p+kq)/(1+k) 中的 q 要用 q_fp，不是 q_all —— 直接实测，不用恒等式反解，
                # 否则"模型对得上"会退化成自我验证。
                if "SFRP4" in sub.var_names:
                    sv = dense(sub[:, "SFRP4"].X)
                    pos = sv >= 1.0
                    rec["sfrp4_frac1_author"] = round(float(np.mean(pos[truth])), 6)
                    rec["sfrp4_frac1_nonfib"] = round(float(np.mean(pos[~truth])), 6)
                    # 变量名必须与数据集变量区分：这里曾用 tag，覆盖了外层数据集名，
                    # 导致第二个供者起 dataset 列全部写成 "ruleB"（2026-12-13 修正）。
                    for rtag, msk in calls.items():
                        rec[f"sfrp4_frac1_{rtag}"] = round(float(np.mean(pos[msk])), 6) if msk.sum() else ""
                        # p_tp 必须单独记：TP 是作者域的有偏子集（低 recall 规则尤甚），
                        # 只用 p 代入稀释式会在 k=0 时都对不上。
                        rec[f"p_tp_{rtag}"] = round(float(np.mean(pos[msk & truth])), 6) if (msk & truth).sum() else ""
                        fp = msk & ~truth
                        rec[f"n_fp_{rtag}"] = int(fp.sum())
                        rec[f"q_fp_{rtag}"] = round(float(np.mean(pos[fp])), 6) if fp.sum() else ""
                        rec[f"k_{rtag}"] = round(float(fp.sum() / n_fib), 6)
                else:
                    rec["sfrp4_status"] = "gene_absent"

                rows.append(rec)
                print(f"  [{di}/{len(donors)}] {dn} n={sub.n_obs} fib={n_fib} "
                      f"P_A={rec['ruleA_precision']} R_A={rec['ruleA_recall']} "
                      f"rA={rec['ruleA_ratio']} rB={rec.get('ruleB_ratio')}", flush=True)
            except Exception as e:
                rows.append({"dataset": tag, "donor": dn, "n_cells": int(mask.sum()),
                             "n_fib_author": n_fib, "status": f"error: {type(e).__name__}: {e}"})
                print(f"  !! {dn} 失败: {e}", flush=True)
                traceback.print_exc()

        meta.append({"dataset": tag, "counts_from": src, "n_obs": int(a.n_obs),
                     "n_vars": int(n_var), "n_donors_total": int(a.obs[dn_col].nunique()),
                     "n_fib_total": int(truth_all.sum()), "donors_run": len(donors)})
        if getattr(a, "isbacked", False) and a.file is not None:
            a.file.close()
        del a

    for r in rows:
        for k, v in list(r.items()):
            if isinstance(v, float) and not np.isfinite(v):
                r[k] = ""
    p = out / "gate_per_donor.csv"
    cols = sorted({k for r in rows for k in r})
    pref = ["dataset", "donor", "n_cells", "n_fib_author", "status"]
    cols = pref + [c for c in cols if c not in pref]
    with open(p, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    with open(out / "gate_run_meta.json", "w", encoding="utf-8") as fh:
        json.dump({
            "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "seed": SEED, "min_fib": MIN_FIB, "min_nonfib": MIN_NONFIB,
            "truth_regex": PAT_FIB,
            "bulk_r": BULK_R, "marker_rules": MARKER_RULES,
            "blas_threads_rule_b": 1,
            "env_omp_num_threads": os.environ.get("OMP_NUM_THREADS", "<unset>"),
            "compartment_genes": COMPARTMENT,
            "audit_genes": AUDIT,
            "purity_off_genes_n": "COMPARTMENT immune+endo+epi 的并集（逐基因 log1p(CP10K)>=1）",
            "python": platform.python_version(),
            "anndata": ad.__version__, "scanpy": sc.__version__,
            "numpy": np.__version__,
            "datasets": meta,
            "elapsed_sec": round(time.time() - t0, 1),
        }, fh, ensure_ascii=False, indent=2)
    print(f"\n写出 {p}（{len(rows)} 行，{time.time()-t0:.0f}s）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
