#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
A-13 第二谱系门控管线（非 CAF 目标谱系）——由 `a5_gate.py` 泛化，规则与阈值不变。

与 a5_gate.py 的差异（仅「目标从 fib 换成别的区室」所需的泛化）：
  1. 目标区室由冻结配置 `configs/lineage2_panels_frozen.json` 指定（target_key），
     区间 panel（COMPARTMENT / AUDIT）与单标记规则（ruleD/ruleE 的基因）也来自配置；
  2. 终点基因（endpoints：主 end / 敏感 end2）替代 SFRP4：`*_frac1_*` = 目标谱系细胞中
     log1p(CP10K) >= 1.0 的比例；
  3. 列名 n_target_author / *_frac1_* 替代 n_fib_author / sfrp4_frac1_*；
  4. 支持多进程（--workers N）与 `--backed`：Linux fork 后 worker 各自以 backed 模式
     打开 h5ad、只读取本供者切片（大文件 / 多 worker 时避免 fork-COW 内存膨胀）；
     ruleB 仍在 BLAS 单线程下运行（与 a5_gate 的固定线程口径一致）。

不变的规则（与 a5_gate.py 一致）：
  ruleA 四区室 score_genes argmax + margin 0.05（且 >0）
  ruleB Leiden(res=0.6) 簇级 argmax
  ruleC 簇均值谱 vs 作者目标谱系 pseudobulk 的 Pearson r >= 0.8
  ruleD/ruleE 单标记 lognorm >= 1.0（基因名见配置）
  逐供者门槛：目标区室 >= 20 细胞、非目标 >= 100 细胞
  seed 0；ctrl_size 50；HVG 至多 2000（Seurat flavor）

用法：
  python a13_gate_lineage2.py --config configs/lineage2_panels_frozen.json \
      --tag OneK1K --h5 raw/OneK1K.h5ad --outdir results/lineage2/OneK1K --workers 10 --backed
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

# 必须在 import numpy 之前定线程（多进程 worker 内亦继承）
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import multiprocessing as mp
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from threadpoolctl import threadpool_limits

SEED = 0
MIN_TARGET = 20
MIN_NON = 100
BULK_R = 0.80
MARGIN = 0.05

_G = {}


def dense(m):
    return m.toarray().ravel() if hasattr(m, "toarray") else np.asarray(m).ravel()


def _symbolize(a):
    """把 var_names 换成 feature_name/gene_symbol（同 a5_gate 口径）。"""
    sym = None
    for c in ("feature_name", "gene_symbol"):
        if c in a.var.columns:
            sym = a.var[c].astype(str).to_numpy()
            break
    if sym is not None:
        a.var["symbol"] = sym
        a.var_names = pd.Index(sym).astype(str)
        a.var_names_make_unique()
    return a


def load_counts(h5: Path):
    """返回 (adata_with_counts, src)，统一把 var_names 换成基因符号（同 a5_gate.load_counts）。"""
    a = ad.read_h5ad(h5)
    src = "X"
    print(f"    [load] {Path(h5).name} n_obs={a.n_obs} raw={a.raw is not None}", flush=True)
    if a.raw is not None:
        a = ad.AnnData(X=a.raw.X, obs=a.obs.copy(), var=a.raw.var.copy())
        src = "raw"
    _symbolize(a)
    # 内存：h5ad v0.1.0 的 CSR indices 是 int64；nnz<2^31 时转 int32
    if sp.issparse(a.X) and a.X.indices.dtype == np.int64 and a.X.nnz < 2 ** 31:
        a.X.indices = a.X.indices.astype(np.int32)
    return a, src


def subset_donor(src, mask, backed):
    """从（内存或 backed 的）AnnData 取出单供者 counts 版 AnnData（同 a5_gate.subset_donor）。"""
    sub = src[mask].to_memory() if backed else src[mask].copy()
    if sub.raw is not None:
        a = ad.AnnData(X=sub.raw.X, obs=sub.obs.copy(), var=sub.raw.var.copy())
    else:
        a = ad.AnnData(X=sub.X, obs=sub.obs.copy(), var=sub.var.copy())
    return _symbolize(a)


def score_panels(a, panels, prefix):
    used = {}
    for comp, genes in panels.items():
        g = [x for x in genes if x in a.var_names]
        used[comp] = len(g)
        if g:
            sc.tl.score_genes(a, g, score_name=f"{prefix}{comp}", ctrl_size=50, random_state=SEED)
        else:
            a.obs[f"{prefix}{comp}"] = 0.0
    return used


def rule_a(a, target_key, comps):
    cols = [f"sc_{c}" for c in comps]
    S = a.obs[cols].to_numpy()
    ti = cols.index(f"sc_{target_key}")
    others = np.delete(S, ti, axis=1)
    return (S[:, ti] > others.max(axis=1) + MARGIN) & (S[:, ti] > 0)


def rule_b(a, target_key, comps):
    """簇级 argmax；失败时返回 None（不静默退化成 ruleA）。与 a5_gate.rule_b 相同实现。"""
    with threadpool_limits(limits=1, user_api="blas"):
        return _rule_b_core(a, target_key, comps)


def _rule_b_core(a, target_key, comps):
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
    cols = [f"sc_{c}" for c in comps]
    cl = a.obs.groupby(key, observed=True)[cols].mean()
    lab = cl.idxmax(axis=1)
    tcl = set(lab[lab == f"sc_{target_key}"].index)
    return a.obs[key].isin(tcl).to_numpy(), a.obs[key].astype(str).to_numpy()


def rule_bulk_corr(a, truth, clusters):
    """ruleC：cluster 均值谱 vs 作者目标谱系 pseudobulk 的 Pearson r，r>=0.8 判目标。"""
    X = a.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    hv = np.asarray(a.var["highly_variable"].to_numpy() if "highly_variable" in a.var else
                    np.ones(a.n_vars, bool))
    Xh = X[:, hv]
    tgt_rows = np.where(truth)[0]
    if tgt_rows.size < 10:
        return None
    ref = np.asarray(Xh[tgt_rows].mean(axis=0)).ravel()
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


def author_comp_fn(labels, pats):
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


def _worker_init(h5path, backed):
    """worker 初始化：backed 模式下每个 worker 自己打开一份只读 h5ad（不共享父进程句柄）。"""
    if backed:
        _G["BACKED"] = ad.read_h5ad(h5path, backed="r")


def process_donor(dn):
    G = _G
    tag, cfg = G["tag"], G["cfg"]
    target_key = cfg["target_key"]
    comps = list(cfg["compartment"].keys())
    lab_col, dn_col = cfg["ref_col"], cfg.get("donor_col", "donor_id")
    backed = bool(G.get("backed"))
    pat = G["pat"]
    try:
        if backed:
            src = G["BACKED"]
            mask = (src.obs[dn_col].astype(str).to_numpy() == dn)
            sub = subset_donor(src, mask, backed=True)
        else:
            mask = (G["donor_arr"] == dn)
            sub = subset_donor(G["ANA"], mask, backed=False)
        n_cells = int(sub.n_obs)
        lab = sub.obs[lab_col].astype(str).to_numpy()
        truth = np.fromiter((bool(pat.search(x)) for x in lab), dtype=bool, count=n_cells)
        n_t = int(truth.sum())
        n_non = n_cells - n_t
        base = {"dataset": tag, "donor": dn, "n_cells": n_cells, "n_target_author": n_t}
        if n_t < MIN_TARGET or n_non < MIN_NON:
            base["status"] = "skipped(样本量不足)"
            return base

        sub.X = sub.X.astype(np.float32)
        sc.pp.normalize_total(sub, target_sum=1e4)
        sc.pp.log1p(sub)
        used = score_panels(sub, cfg["compartment"], "sc_")
        rec = dict(base)
        rec.update({"n_non_author": n_non, "status": "ok"})
        for c in comps:
            rec[f"genes_{c}"] = used[c]

        # --- R2 纯度审计（同 a5_gate：独立面板 argmax(+0.05) 与字面 off-marker 计数）
        aud_used = score_panels(sub, cfg["audit"], "au_")
        off_genes = [g for c in comps if c != target_key
                     for g in cfg["compartment"][c] if g in sub.var_names]
        if off_genes:
            off_cnt = np.column_stack([dense(sub[:, g].X) >= 1.0 for g in off_genes]).sum(axis=1)
        else:
            off_cnt = np.zeros(sub.n_obs, dtype=int)
        au_cols = [f"au_{c}" for c in comps]
        au = sub.obs[au_cols].to_numpy()
        ti = comps.index(target_key)
        au_t = au[:, ti]
        au_off = np.delete(au, ti, axis=1).max(axis=1)
        off_ind = (au_off > au_t + MARGIN) & (au_off > 0)
        acomp = author_comp_fn(lab, G["comp_pats"])
        a_lab = lab
        rec["n_off_genes"] = len(off_genes)
        rec["n_audit_genes"] = ";".join(f"{c}={aud_used[c]}" for c in comps)
        rec["off_marker_in_target"] = round(float(np.mean(off_cnt[truth] >= 1)), 6) if truth.sum() else ""
        rec["off_marker_in_target2"] = round(float(np.mean(off_cnt[truth] >= 2)), 6) if truth.sum() else ""
        rec["off_ind_in_target"] = round(float(np.mean(off_ind[truth])), 6) if truth.sum() else ""

        ra = rule_a(sub, target_key, comps)
        calls = {"ruleA": ra}
        for k, v in metrics(ra, truth).items():
            rec[f"ruleA_{k}"] = v

        rb, cl = rule_b(sub, target_key, comps)
        for k, v in metrics(rb, truth).items():
            rec[f"ruleB_{k}"] = v
        rec["ruleB_agree_jaccard"] = round(float(np.sum(ra & rb) / max(1, np.sum(ra | rb))), 4)
        calls["ruleB"] = rb

        bulk = rule_bulk_corr(sub, truth, cl)
        if bulk is None:
            rec["ruleC_status"] = "skipped(作者目标<10)"
        else:
            rec["ruleC_status"] = "ok"
            for k, v in metrics(bulk, truth).items():
                rec[f"ruleC_{k}"] = v
            calls["ruleC"] = bulk

        # ruleD / ruleE：单标记阈值（基因名来自冻结配置）
        for rname, gene in cfg["marker_rules"].items():
            if gene not in sub.var_names:
                rec[f"{rname}_status"] = "gene_absent"
                continue
            v = dense(sub[:, gene].X)
            called = v >= cfg.get("pos_threshold", 1.0)
            rec[f"{rname}_status"] = "ok"
            for k, val in metrics(called, truth).items():
                rec[f"{rname}_{k}"] = val
            calls[rname] = called

        # --- 逐规则纯度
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
            for c in comps:
                if c == target_key:
                    continue
                rec[f"fpcomp_{c}_{rtag}"] = int(np.sum(msk & ~truth & (acomp == c)))
            fp = msk & ~truth
            if fp.sum():
                u, cnts = np.unique(a_lab[fp], return_counts=True)
                j = int(np.argmax(cnts))
                rec[f"fp_toplabel_{rtag}"] = f"{u[j]}:{cnts[j]}"

        # --- 终点 + 污染项（同 a5_gate 的 SFRP4 段；支持主/次两个终点基因，前缀 end / end2）
        n_fp_done = set()
        for pfx, eg in cfg["endpoints"].items():
            if eg not in sub.var_names:
                rec[f"{pfx}_status"] = "gene_absent"
                continue
            sv = dense(sub[:, eg].X)
            pos = sv >= cfg.get("pos_threshold", 1.0)
            rec[f"{pfx}_frac1_author"] = round(float(np.mean(pos[truth])), 6)
            rec[f"{pfx}_frac1_nontarget"] = round(float(np.mean(pos[~truth])), 6)
            for rtag, msk in calls.items():
                rec[f"{pfx}_frac1_{rtag}"] = round(float(np.mean(pos[msk])), 6) if msk.sum() else ""
                rec[f"{pfx}_p_tp_{rtag}"] = round(float(np.mean(pos[msk & truth])), 6) if (msk & truth).sum() else ""
                fp = msk & ~truth
                rec[f"{pfx}_q_fp_{rtag}"] = round(float(np.mean(pos[fp])), 6) if fp.sum() else ""
                if rtag not in n_fp_done:
                    rec[f"n_fp_{rtag}"] = int(fp.sum())
                    rec[f"k_{rtag}"] = round(float(fp.sum() / n_t), 6)
                    n_fp_done.add(rtag)
        return rec
    except Exception as e:
        r = {"dataset": tag, "donor": dn, "status": f"error: {type(e).__name__}: {e}",
             "traceback": traceback.format_exc()[-800:]}
        return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--h5", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--backed", action="store_true",
                    help="worker 各自以 backed 模式打开 h5ad（大文件/多 worker 时必须）")
    ap.add_argument("--max-donors", type=int, default=None)
    args = ap.parse_args()

    cfg_all = json.load(open(args.config, encoding="utf-8"))
    if args.tag not in cfg_all["datasets"]:
        raise SystemExit(f"tag {args.tag} not in config datasets: {list(cfg_all['datasets'])}")
    cfg = cfg_all["datasets"][args.tag]

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    lab_col, dn_col = cfg["ref_col"], cfg.get("donor_col", "donor_id")
    pat = re.compile(cfg["target_regex"], re.I)
    comp_pats = [(re.compile(pats, re.I), c) for c, pats in cfg["author_comp_regex"].items()]

    if args.backed:
        a = ad.read_h5ad(args.h5, backed="r")
        src = "backed"
        n_obs, n_var = int(a.n_obs), int(a.n_vars)
        lab_arr = a.obs[lab_col].astype(str).to_numpy()
        truth_all = np.fromiter((bool(pat.search(x)) for x in lab_arr), dtype=bool, count=len(lab_arr))
        donor_arr = a.obs[dn_col].astype(str).to_numpy()
        if a.file is not None:
            a.file.close()
        del a
        print(f"  counts 来源={src}  shape=({n_obs}, {n_var})", flush=True)
        _G.update({"tag": args.tag, "cfg": cfg, "h5": args.h5, "backed": True,
                   "pat": pat, "comp_pats": comp_pats})
    else:
        ANA, src = load_counts(Path(args.h5))
        n_obs, n_var = int(ANA.shape[0]), int(ANA.shape[1])
        lab_arr = ANA.obs[lab_col].astype(str).to_numpy()
        truth_all = np.fromiter((bool(pat.search(x)) for x in lab_arr), dtype=bool, count=len(lab_arr))
        donor_arr = ANA.obs[dn_col].astype(str).to_numpy()
        print(f"  counts 来源={src}  shape=({n_obs}, {n_var})", flush=True)
        _G.update({"tag": args.tag, "cfg": cfg, "backed": False, "pat": pat,
                   "comp_pats": comp_pats, "ANA": ANA, "donor_arr": donor_arr})

    donors = list(pd.unique(donor_arr))
    if args.max_donors:
        donors = donors[: args.max_donors]
    print(f"  donors={len(donors)} target_cells={int(truth_all.sum())} ({truth_all.mean():.3f})", flush=True)

    rows = []
    t1 = time.time()
    if args.workers > 1:
        ctx = mp.get_context("fork")
        with ctx.Pool(processes=args.workers, initializer=_worker_init,
                      initargs=(args.h5, args.backed)) as pool:
            for i, r in enumerate(pool.imap_unordered(process_donor, donors, chunksize=1), 1):
                rows.append(r)
                if i % 20 == 0 or i == len(donors):
                    print(f"  [{i}/{len(donors)}] elapsed={time.time()-t1:.0f}s", flush=True)
    else:
        _worker_init(args.h5, args.backed)
        for i, dn in enumerate(donors, 1):
            r = process_donor(dn)
            rows.append(r)
            if i % 10 == 0 or i == len(donors):
                print(f"  [{i}/{len(donors)}] {dn} {r.get('status')} elapsed={time.time()-t1:.0f}s", flush=True)

    # 行序稳定：按 donor 排序
    rows.sort(key=lambda r: str(r["donor"]))
    for r in rows:
        for k, v in list(r.items()):
            if isinstance(v, float) and not np.isfinite(v):
                r[k] = ""
    p = out / "gate_per_donor.csv"
    cols = sorted({k for r in rows for k in r if k != "traceback"})
    pref = ["dataset", "donor", "n_cells", "n_target_author", "status"]
    cols = pref + [c for c in cols if c not in pref]
    with open(p, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    meta = {
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "tag": args.tag, "h5": str(args.h5), "config": str(args.config),
        "seed": SEED, "min_target": MIN_TARGET, "min_nontarget": MIN_NON,
        "bulk_r": BULK_R, "margin": MARGIN,
        "blas_threads_rule_b": 1, "workers": args.workers, "backed": bool(args.backed),
        "env_omp_num_threads": os.environ.get("OMP_NUM_THREADS", "<unset>"),
        "compartment_genes": cfg["compartment"], "audit_genes": cfg["audit"],
        "target_key": cfg["target_key"], "ref_col": lab_col, "donor_col": dn_col,
        "target_regex": cfg["target_regex"], "endpoints": cfg["endpoints"],
        "marker_rules": cfg["marker_rules"],
        "python": platform.python_version(), "anndata": ad.__version__,
        "scanpy": sc.__version__, "numpy": np.__version__,
        "n_obs": n_obs, "n_vars": n_var, "counts_from": src,
        "n_donors_total": len(donors),
        "n_target_total": int(truth_all.sum()),
        "n_ok": int(sum(1 for r in rows if r.get("status") == "ok")),
        "n_skipped": int(sum(1 for r in rows if str(r.get("status", "")).startswith("skipped"))),
        "n_error": int(sum(1 for r in rows if str(r.get("status", "")).startswith("error"))),
        "elapsed_sec": round(time.time() - t0, 1),
    }
    with open(out / "gate_run_meta.json", "w", encoding="utf-8") as fh:
        json.dump(meta, fh, ensure_ascii=False, indent=2)
    print(f"\n写出 {p}（{len(rows)} 行，ok={meta['n_ok']} skipped={meta['n_skipped']} error={meta['n_error']}，{time.time()-t0:.0f}s）", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
