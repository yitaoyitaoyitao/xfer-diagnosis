#!/usr/bin/env python
"""R2 遗留项 · 第 2 步：ambient 扣除 / 面板裁剪 后重打分，判定「双队列通用」能否救回。

第 1 步（a_r2_ambient_q.py v2）发现两件事，决定了本脚本的结构：
  ① 胰腺悬液的 ambient 主体是**胰岛**（INS/GCG），腺泡细胞本身几乎是空壳（中位 704 UMI，
     CPA1 中位 0），所以「腺泡 ambient」这个假设从一开始就选错了谱系；
  ② 真成纤维身上的面板信号可能**远高于**哨兵（免疫/内皮），此时它不是 ambient，
     而是细胞自身的（双细胞/错标/真表达）——任何 ambient 估计都扣不掉。

因此本脚本同时给出三条互斥的解释路径，让数据来选：

  E_nocorr   AUDIT2 原样（= V2，地板 0.29）
  E_amb{k}   AUDIT2 + 以**哨兵均值**估计的 ambient 扣除（k=1,2）
  E_ambor    AUDIT2 + 以**真成纤维自身均值**扣除（oracle，非可部署；给出「扣 ambient 这件事
             最多能做到多好」的上限）
  E_noIslet  从 AUDIT2 里**删掉胰岛面板**（若它几乎不贡献检出、却制造全部地板，这是最省的修法）

扣法（CP10K 空间常数扣除，等价于按细胞总 counts 缩放）：
    u'_cg = max(0, u_cg − k · b_p · 1e4 · w_g) ,  g ∈ panel p
    b_p   = 参照细胞群里面板 p 的 UMI 占比**均值**（不是中位数：大量 0 会塌到 0）
    w_g   = 参照细胞群里 g 在面板 p 内部的份额

门控调用一律在**未校正**矩阵上产生：R2 是审计器，测的是既有调用有多脏，校正只能
改变审计面板的读数，不能改变被审计的对象。

用法：
    OMP_NUM_THREADS=1 python code/a_r2_ambient_fix.py --raw raw \
        --datasets 31f657dc 01ff5cf0 --outdir results/coupling/r2_ambient
"""
import argparse
import csv
import os
import re
import sys

import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import a5_gate as G
from a_r2_audit2 import AUDIT2

P_EXT = dict(AUDIT2)
P_NOISLET = {k: v for k, v in AUDIT2.items() if k != "endo_islet"}
NONFIB_ALL = [c for c in AUDIT2 if c != "fib"]


def vec(x):
    return x.toarray().ravel() if hasattr(x, "toarray") else np.asarray(x).ravel()


def auc(pos, neg):
    if not pos or not neg:
        return float("nan")
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    gt = (pos[:, None] > neg[None, :]).sum() + 0.5 * (pos[:, None] == neg[None, :]).sum()
    return float(gt / (len(pos) * len(neg)))


def col_map(var_names):
    pos = {}
    for i, nm in enumerate(var_names):
        pos.setdefault(str(nm), []).append(i)
    return pos


def panel_cols(pos, genes):
    cols, names = [], []
    for g in genes:
        for j in pos.get(g, []):
            cols.append(j)
            names.append(g)
    return np.array(cols, dtype=int), names


def ref_params(Uc, ref, panels, colsp):
    """b_p = 参照群里面板 UMI 占比均值与标准差；w_g = 面板内份额。Uc 为 csc。"""
    out = {}
    for p in panels:
        cols, _ = colsp[p]
        if len(cols) == 0 or not ref.sum():
            out[p] = {"b": 0.0, "sd": 0.0, "w": np.zeros(max(1, len(cols)))}
            continue
        sub = Uc[:, cols]                      # CP10K
        umi = np.asarray(sub.sum(axis=1)).ravel() / 1e4
        b = float(umi[ref].mean())
        sd = float(umi[ref].std(ddof=1)) if int(ref.sum()) > 1 else 0.0
        w = np.asarray(sub[ref].sum(axis=0)).ravel()
        w = w / w.sum() if w.sum() > 0 else np.full(len(cols), 1.0 / len(cols))
        out[p] = {"b": b, "sd": sd, "w": w}
    return out


def subtract(Uc, panels, colsp, params, kspec):
    """kspec: 1.0 / 2.0 固定倍数，或 'cv' = 1 + SD/mean（扣到 ambient 的上包络）。

    'cv' 的理由：判定是**阈值**判定，一个刚好等于均值的细胞仍可能带 1 个游离 UMI
    越线，所以必须扣到 ambient 分布的上侧而不是均值。用 1+CV 让倍数随数据的离散度
    自适应，不引入需要手调的常数。
    """
    V = Uc.copy()
    for p in panels:
        cols, _ = colsp[p]
        pr = params.get(p)
        if pr is None or len(cols) == 0 or pr["b"] <= 0:
            continue
        if kspec == "cv":
            k = 1.0 + (pr["sd"] / pr["b"] if pr["b"] > 0 else 0.0)
        else:
            k = float(kspec)
        for j, d in zip(cols, k * pr["b"] * 1e4 * pr["w"]):
            lo, hi = V.indptr[j], V.indptr[j + 1]
            if hi > lo and d > 0:
                V.data[lo:hi] = np.maximum(0.0, V.data[lo:hi] - d)
    return V.tocsr()


def score_panels(Xm, obs, var, panels, prefix):
    t = ad.AnnData(X=Xm, obs=obs.copy(), var=var.copy())
    sc.pp.log1p(t)
    for comp, genes in panels.items():
        g = [x for x in genes if x in t.var_names]
        if g:
            sc.tl.score_genes(t, g, score_name="%s_%s" % (prefix, comp),
                              ctrl_size=50, random_state=G.SEED)
        else:
            t.obs["%s_%s" % (prefix, comp)] = 0.0
    comps = list(panels)
    S = t.obs[["%s_%s" % (prefix, c) for c in comps]].to_numpy(dtype=float)
    return S, comps


def flag_from(S, comps, guard):
    fi = comps.index("fib")
    fib = S[:, fi]
    off = np.delete(S, fi, axis=1).max(axis=1)
    mg = off - fib
    return ((mg > 0.05) & (off > 0)) if guard else (mg > 0.05)


def analyse(adata, mask, truth_all, tag, dn, rows, bins):
    n_fib = int((truth_all & mask).sum())
    n_non = int((~truth_all & mask).sum())
    if n_fib < G.MIN_FIB or n_non < G.MIN_NONFIB:
        return None
    sub = G.subset_donor(adata, mask)
    truth = truth_all[mask]
    comp = G.author_comp(sub.obs["cell_type"].astype(str).to_numpy())
    sent = (comp == "immune") | (comp == "endo")

    # ---------- 未校正矩阵（产生 calls）----------
    s0 = sub.copy()
    s0.X = s0.X.astype(np.float32)
    n = np.asarray(s0.X.sum(axis=1)).ravel()
    U = s0.X.multiply(1e4 / np.maximum(n, 1.0)[:, None]).tocsr().astype(np.float32)
    s0.X = U.copy()
    sc.pp.log1p(s0)
    G.score_compartments(s0)
    calls = {"ruleA": G.rule_a(s0)}
    rb, cl = G.rule_b(s0)
    calls["ruleB"] = rb
    for g, thr in G.MARKER_RULES.items():
        if g in s0.var_names:
            calls["marker%s" % g] = vec(s0[:, g].X) >= thr
    bulk = G.rule_bulk_corr(s0, truth, cl)
    if bulk is not None:
        calls["ruleC"] = bulk

    # ---------- ambient 参数 ----------
    pos = col_map(sub.var_names)
    colsp = {p: panel_cols(pos, AUDIT2[p]) for p in NONFIB_ALL}
    Uc = U.tocsc()
    # 哨兵：免疫+内皮；估计某个面板时排除该面板自己的谱系（否则会把真信号当 ambient）
    def ref_for(p):
        r = sent.copy()
        if p == "immune":
            r = r & (comp != "immune")
        if p == "endo":
            r = r & (comp != "endo")
        return r

    par_sent = {p: ref_params(Uc, ref_for(p), [p], colsp)[p] for p in NONFIB_ALL}
    par_fib = {p: ref_params(Uc, truth, [p], colsp)[p] for p in NONFIB_ALL}

    # 无标签版本：用 Leiden 簇，取面板均值低于簇间中位的那一半作为参照群
    # （部署时没有作者标签，这条才是可用的估计方式；与哨兵估计一致则说明可移植）
    par_clu = {}
    cl_arr = np.asarray(cl).astype(str)
    for p in NONFIB_ALL:
        cols, _ = colsp[p]
        if len(cols) == 0:
            par_clu[p] = {"b": 0.0, "w": np.zeros(1)}
            continue
        fp = np.asarray(Uc[:, cols].sum(axis=1)).ravel() / 1e4
        cm = {c: fp[cl_arr == c].mean() for c in np.unique(cl_arr)}
        thr = np.median(list(cm.values()))
        lowc = {c for c, v in cm.items() if v <= thr}
        ref = np.isin(cl_arr, list(lowc))
        par_clu[p] = ref_params(Uc, ref, [p], colsp)[p]

    # 主导面板 = 在真成纤维里 UMI 占比均值最大的非目标面板（数据驱动）
    dom = max(NONFIB_ALL, key=lambda p: par_fib[p]["b"])
    umi_dom = np.zeros(sub.n_obs)
    cdom, _ = colsp[dom]
    if len(cdom):
        # Uc 是 CP10K，换算回 UMI 数
        umi_dom = np.asarray(Uc[:, cdom].sum(axis=1)).ravel() / 1e4 * n

    # ---------- 各口径 ----------
    SPECS = [
        ("A0_base",   G.AUDIT, None, 0, True),
        ("E_nocorr",  P_EXT,   None, 0, False),
        ("E_guard",   P_EXT,   None, 0, True),
        ("E_amb1",    P_EXT,   par_sent, 1.0, False),
        ("E_ambcv",   P_EXT,   par_sent, "cv", False),
        ("E_ambcv2",  P_EXT,   par_sent, 2.0, False),
        ("E_ambcv_g", P_EXT,   par_sent, "cv", True),
        ("E_ambclu",  P_EXT,   par_clu, "cv", False),
        ("E_ambor",   P_EXT,   par_fib, "cv", False),
        ("E_noIslet", P_NOISLET, None, 0, False),
        ("E_noI_amb1", P_NOISLET, par_sent, "cv", False),
    ]
    per = {}
    for key, panels, par, k, guard in SPECS:
        Xm = subtract(Uc, [p for p in NONFIB_ALL if p in panels], colsp, par, k) if par else U.copy()
        S, comps = score_panels(Xm, sub.obs, sub.var, panels, "sv")
        fl = flag_from(S, comps, guard)
        per[key] = {"fl": fl, "comps": comps}
        del Xm, S

    # 过扣哨兵：主导面板 UMI ≥20 的细胞（不依赖注释）仍被判非目标的比例。
    # 若校正太狠，真腺泡/胰岛细胞会失语，这个数会塌下去。
    certain = umi_dom >= 20
    tgtrec = {key: (float(np.mean(v["fl"][certain])) if certain.sum() else "")
              for key, v in per.items()}

    out = []
    for rule, called in calls.items():
        if called is None:
            continue
        called = np.asarray(called, bool)
        if called.sum() == 0:
            continue
        fp = called & ~truth
        tp = called & truth
        rec = {"dataset": tag, "donor": dn, "rule": rule,
               "n_called": int(called.sum()), "n_fp": int(fp.sum()),
               "off_true": round(float(fp.sum() / called.sum()), 6),
               "dominant": dom, "n_sentinel": int(sent.sum()),
               "n_certain": int(certain.sum())}
        for p in NONFIB_ALL:
            rec["b_sent_%s" % p] = round(par_sent[p]["b"], 7)
            rec["b_fib_%s" % p] = round(par_fib[p]["b"], 7)
            rec["k_cv_%s" % p] = round(1.0 + par_sent[p]["sd"] / par_sent[p]["b"], 3) \
                if par_sent[p]["b"] > 0 else ""
        for key in per:
            rec["%s_pur" % key] = round(float(per[key]["fl"][called].mean()), 6)
            rec["%s_tpflag" % key] = round(float(per[key]["fl"][tp].mean()), 6) if tp.sum() else ""
            rec["%s_tgt" % key] = tgtrec[key]
        out.append(rec)

    # 逐区间：真成纤维按主导面板 UMI 数分箱，看地板集中在哪
    if truth.sum():
        edges = [(0, 1), (1, 2), (2, 5), (5, 50), (50, np.inf)]
        for lo, hi in edges:
            m = truth & (umi_dom >= lo) & (umi_dom < hi)
            if m.sum() < 5:
                continue
            bins.append({"dataset": tag, "donor": dn, "panel": dom,
                         "bin": ("%g-%g" % (lo, hi) if np.isfinite(hi) else ">=%g" % lo),
                         "n": int(m.sum()),
                         "flag_nocorr": round(float(per["E_nocorr"]["fl"][m].mean()), 4),
                         "flag_noIslet": round(float(per["E_noIslet"]["fl"][m].mean()), 4),
                         "flag_amb1": round(float(per["E_amb1"]["fl"][m].mean()), 4)})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--datasets", nargs="+", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--max-donors", type=int, default=None)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    pat = re.compile(G.PAT_FIB, re.I)
    rows, bins = [], []
    for tag in a.datasets:
        h5 = os.path.join(a.raw, "%s.h5ad" % tag)
        print("\n%s %s" % ("=" * 8, tag), flush=True)
        adata, src = G.load_counts(__import__("pathlib").Path(h5))
        truth_all = np.array([bool(pat.search(str(x))) for x in adata.obs["cell_type"].astype(str)])
        print("  counts=%s shape=%s" % (src, adata.shape), flush=True)
        donors = list(adata.obs["donor_id"].astype(str).unique())
        if a.max_donors:
            donors = donors[: a.max_donors]
        for k, dn in enumerate(donors, 1):
            mask = (adata.obs["donor_id"].astype(str) == dn).to_numpy()
            try:
                r = analyse(adata, mask, truth_all, tag, dn, rows, bins)
            except Exception as e:
                import traceback
                print("  !! %s %s: %s" % (dn, type(e).__name__, e), flush=True)
                traceback.print_exc()
                continue
            if not r:
                print("  [%d] %s 跳过" % (k, dn), flush=True)
                continue
            rows.extend(r)
            q = r[0]
            print("  [%d/%d] %s dom=%s b_sent=%.5f b_fib=%.5f floor(V2)=%s floor(noIslet)=%s floor(ambor)=%s"
                  % (k, len(donors), dn, q["dominant"],
                     q["b_sent_%s" % q["dominant"]], q["b_fib_%s" % q["dominant"]],
                     q["E_nocorr_tpflag"], q["E_noIslet_tpflag"], q["E_ambor_tpflag"]), flush=True)
        del adata

    p = os.path.join(a.outdir, "ambient_fix_donors.csv")
    cols = sorted({k for r in rows for k in r})
    pref = ["dataset", "donor", "rule", "n_called", "n_fp", "off_true", "dominant",
            "n_sentinel", "n_certain"]
    cols = pref + [c for c in cols if c not in pref]
    with open(p, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    print("\n写出 %s（%d 行）" % (p, len(rows)))
    if bins:
        p2 = os.path.join(a.outdir, "ambient_flag_bins.csv")
        with open(p2, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=list(bins[0]))
            w.writeheader()
            w.writerows(bins)
        print("写出 %s（%d 行）" % (p2, len(bins)))

    KEYS = ["A0_base", "E_nocorr", "E_guard", "E_amb1", "E_ambcv", "E_ambcv2",
            "E_ambcv_g", "E_ambclu", "E_ambor", "E_noIslet", "E_noI_amb1"]
    short = {"A0_base": "base", "E_nocorr": "V2", "E_guard": "V3", "E_amb1": "amb1",
             "E_ambcv": "ambCV", "E_ambcv2": "amb2", "E_ambcv_g": "ambCVg",
             "E_ambclu": "ambClu", "E_ambor": "ambO", "E_noIslet": "noIsl",
             "E_noI_amb1": "noIslA"}
    units = sorted({(r["dataset"], r["rule"]) for r in rows})

    print("\n【1】压缩比（读数/真值；1=忠实，<1=压缩）")
    print("%-24s%5s" % ("单元", "n") + "".join(short[k].rjust(9) for k in KEYS))
    for ds, rule in units:
        s = [r for r in rows if r["dataset"] == ds and r["rule"] == rule]
        line = ("%-24s%5d" % (ds + "/" + rule, len(s)))
        ot = np.mean([r["off_true"] for r in s])
        for k in KEYS:
            pu = np.mean([r["%s_pur" % k] for r in s])
            line += ("%9.2f" % (pu / ot)) if ot > 0 else "%9s" % "-"
        print(line)

    print("\n【2】地板 = 真成纤维被判非目标的比例（越低越好）")
    print("%-24s" % "单元" + "".join(short[k].rjust(9) for k in KEYS))
    for ds, rule in units:
        s = [r for r in rows if r["dataset"] == ds and r["rule"] == rule]
        line = "%-24s" % (ds + "/" + rule)
        for k in KEYS:
            v = [float(r["%s_tpflag" % k]) for r in s if r["%s_tpflag" % k] != ""]
            line += ("%9.3f" % np.mean(v)) if v else "%9s" % "-"
        print(line)

    print("\n【3】过扣哨兵：面板 UMI≥20 的细胞仍被判非目标的比例（越低越说明扣狠了）")
    print("%-24s" % "单元" + "".join(short[k].rjust(9) for k in KEYS))
    for ds, rule in units:
        s = [r for r in rows if r["dataset"] == ds and r["rule"] == rule]
        line = "%-24s" % (ds + "/" + rule)
        for k in KEYS:
            v = [float(r["%s_tgt" % k]) for r in s if r["%s_tgt" % k] != ""]
            line += ("%9.3f" % np.mean(v)) if v else "%9s" % "-"
        print(line)

    print("\n【4】上界违反 / δ / AUC（precision ≤ 1 − purity + δ）")
    print("%-10s%8s%12s%11s%11s%7s" % ("口径", "违反", "δ中位(pp)", "δ90(pp)", "δmax(pp)", "AUC"))
    for k in KEYS:
        over, pos, neg = [], [], []
        for r in rows:
            pur = r["%s_pur" % k]
            prec = (r["n_called"] - r["n_fp"]) / r["n_called"]
            d = pur - r["off_true"]
            if d > 1e-12:
                over.append(d)
            (pos if prec < 0.75 else neg).append(pur)
        print("%-10s%5d/%-3d%12.1f%11.1f%11.1f%7.3f"
              % (short[k], len(over), len(rows),
                 100 * np.median(over) if over else 0.0,
                 100 * np.quantile(over, 0.9) if len(over) > 3 else 0.0,
                 100 * max(over) if over else 0.0, auc(pos, neg)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
