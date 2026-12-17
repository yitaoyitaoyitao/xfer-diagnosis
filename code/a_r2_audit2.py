#!/usr/bin/env python
"""R2 压缩机制第 2 步：四种口径的对照，确认压缩是不是「面板覆盖缺口 + 符号门限」。

第 1 步（a_r2_compress.py）已定位：漏检 FP 里 75%（胰腺）/63%（肺）是
**腺泡细胞 / 肺泡上皮**，而 AUDIT 的 epi 面板只有导管/鳞状基因（KRT7/KRT13/SFN/
CEACAM6/TFF1…），对这些谱系打不出正分，于是
    ① 该细胞的 au_off ≈ −0.01（贴着 0），
    ② 被 `au_off > 0` 这个**人为符号门限**否掉，或
    ③ 纤维面板靠噪声胜出（margin ≤ −0.05，真被误判成纤维样）。

本脚本在一份数据上同时算 4 种口径，直接给出修补前后的标定：

    V0  base      AUDIT 原面板 + argmax(0.05) + au_off>0     （现行 R2，基准）
    V1  noguard   AUDIT 原面板 + argmax(0.05)，去掉 au_off>0  （检验符号门限）
    V2  ext       AUDIT2 扩面板 + argmax(0.05)，去掉 au_off>0 （补腺泡/肺泡/胰岛/间皮）
    V3  ext_guard AUDIT2 扩面板 + argmax(0.05) + au_off>0    （补面板但保留门限）

AUDIT2 在 AUDIT 基础上加 5 个谱系面板（腺泡、肺泡、胰岛、间皮、鳞状/基底），
全部非目标谱系，成纤维面板不变——这样「真成纤维被误判」的风险不会上升。

每个口径都报四个量：
    purInd      判出细胞中被判非成纤维的比例（指标读数）
    tp_flag     真成纤维被判非成纤维的比例（指标自身的假阳性地板）
    viol/tol    上界违反数与所需容差 δ（precision ≤ 1 − purity + δ）
    auc         以 precision<0.75 为「坏」的判别力

用法：
    python code/a_r2_audit2.py --raw /path/raw --datasets 01ff5cf0 31f657dc \
        --outdir results/coupling/r2_audit2
"""
import argparse
import csv
import os
import re
import sys
from collections import defaultdict

import numpy as np
import scanpy as sc

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import a5_gate as G

# 在第 1 步已确认漏检谱系的基础上补面板。原则：只补**非目标**谱系，fib 面板一字不改。
AUDIT2 = {
    "fib":    G.AUDIT["fib"],
    "immune": G.AUDIT["immune"],
    "endo":   G.AUDIT["endo"],
    "epi_ductal":   ["KRT7", "KRT10", "KRT13", "SFN", "CEACAM6", "TFF1", "ELF3", "KRT15"],
    "epi_acinar":   ["PRSS1", "CPA1", "CTRB1", "CTRB2", "CTRC", "CEL", "PNLIP", "GP2"],
    "epi_alveolar": ["SFTPC", "SFTPB", "SFTPA1", "AGER", "HOPX", "NAPSA"],
    "endo_islet":   ["INS", "GCG", "SST", "CHGA", "CHGB", "IAPP"],
    "mesothelial":  ["MSLN", "UPK3B", "CALB2", "WT1"],
}
VARIANTS = ["V0_base", "V1_noguard", "V2_ext", "V3_ext_guard"]


def dense(m):
    return G.dense(m)


def auc(pos, neg):
    if not pos or not neg:
        return float("nan")
    pos, neg = np.asarray(pos), np.asarray(neg)
    gt = (pos[:, None] > neg[None, :]).sum() + 0.5 * (pos[:, None] == neg[None, :]).sum()
    return float(gt / (len(pos) * len(neg)))


def score_panel(sub, panel, prefix):
    used = {}
    for comp, genes in panel.items():
        g = [x for x in genes if x in sub.var_names]
        used[comp] = len(g)
        if g:
            sc.tl.score_genes(sub, g, score_name=f"{prefix}_{comp}", ctrl_size=50, random_state=G.SEED)
        else:
            sub.obs[f"{prefix}_{comp}"] = 0.0
    return used


def off_flags(sub, panel, prefix):
    """返回 (off_max, margin, off_flag_guard, off_flag_noguard)。"""
    comps = list(panel)
    S = sub.obs[[f"{prefix}_{c}" for c in comps]].to_numpy(dtype=float)
    fi = comps.index("fib")
    fib = S[:, fi]
    off = np.delete(S, fi, axis=1).max(axis=1)
    margin = off - fib
    return off, margin, (margin > 0.05) & (off > 0), (margin > 0.05)


def analyse(a, mask, truth_all, dn, tag, out):
    n_fib = int((truth_all & mask).sum())
    n_non = int((~truth_all & mask).sum())
    if n_fib < G.MIN_FIB or n_non < G.MIN_NONFIB:
        return
    sub = G.subset_donor(a, mask)
    sub.X = sub.X.astype(np.float32)
    sc.pp.normalize_total(sub, target_sum=1e4)
    sc.pp.log1p(sub)

    G.score_compartments(sub)
    u1 = score_panel(sub, G.AUDIT, "au")
    u2 = score_panel(sub, AUDIT2, "ax")
    truth = truth_all[mask]

    off1, mg1, og1, on1 = off_flags(sub, G.AUDIT, "au")
    off2, mg2, og2, on2 = off_flags(sub, AUDIT2, "ax")

    ra = G.rule_a(sub)
    rb, cl = G.rule_b(sub)
    calls = {"ruleA": ra, "ruleB": rb}
    for g, thr in G.MARKER_RULES.items():
        if g in sub.var_names:
            calls[f"marker{g}"] = dense(sub[:, g].X) >= thr
    bulk = G.rule_bulk_corr(sub, truth, cl)
    if bulk is not None:
        calls["ruleC"] = bulk

    alab = sub.obs["cell_type"].astype(str).to_numpy()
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
               "off_true": round(float(fp.sum() / called.sum()), 6)}
        for v, fl in (("V0_base", og1), ("V1_noguard", on1),
                      ("V2_ext", on2), ("V3_ext_guard", og2)):
            rec[f"{v}_pur"] = round(float(fl[called].mean()), 6)
            rec[f"{v}_tpflag"] = round(float(fl[tp].mean()), 6) if tp.sum() else ""
        # 未检出 FP 的身份（用 V2 口径），供机制表
        miss2 = fp & ~on2
        if miss2.sum():
            lab = defaultdict(int)
            for s in alab[miss2]:
                lab[s] += 1
            top = sorted(lab.items(), key=lambda x: -x[1])[:6]
            rec["miss2_n"] = int(miss2.sum())
            rec["miss2_top"] = "; ".join(f"{k}={v}" for k, v in top)
        else:
            rec["miss2_n"] = 0
            rec["miss2_top"] = ""
        rec["panel_genes"] = ";".join(f"{c}={u2.get(c, 0)}" for c in AUDIT2)
        rec["panel_genes_v0"] = ";".join(f"{c}={u1.get(c, 0)}" for c in G.AUDIT)
        out.append(rec)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--datasets", nargs="+", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    pat = re.compile(G.PAT_FIB, re.I)
    rows = []
    for tag in a.datasets:
        h5 = os.path.join(a.raw, f"{tag}.h5ad")
        print(f"\n{'='*8} {tag}", flush=True)
        adata, src = G.load_counts(__import__("pathlib").Path(h5))
        truth_all = np.array([bool(pat.search(str(x))) for x in adata.obs["cell_type"].astype(str)])
        print(f"  counts={src} shape={adata.shape}", flush=True)
        for k, dn in enumerate(list(adata.obs["donor_id"].astype(str).unique()), 1):
            mask = (adata.obs["donor_id"].astype(str) == dn).to_numpy()
            analyse(adata, mask, truth_all, dn, tag, rows)
            print(f"  [{k}] {dn}", flush=True)
        del adata

    p = os.path.join(a.outdir, "audit2_donors.csv")
    with open(p, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"\n写出 {p}（{len(rows)} 行）")

    # ---- 汇总
    print("\n【1】四种口径的压缩比与地板（逐供者按单元平均）")
    hdr = f"{'单元':<26}{'n':>4}"
    for v in VARIANTS:
        hdr += f"{v[:9]:>10}"
    print(hdr)
    units = sorted({(r["dataset"], r["rule"]) for r in rows})
    for ds, rule in units:
        sub = [r for r in rows if r["dataset"] == ds and r["rule"] == rule]
        line = f"{ds+'/'+rule:<26}{len(sub):>4}"
        for v in VARIANTS:
            ot = np.mean([r["off_true"] for r in sub])
            pu = np.mean([r[f"{v}_pur"] for r in sub])
            line += f"{pu/ot if ot>0 else float('nan'):>10.2f}"
        print(line)
    print("（数值=purInd/off_true，越接近 1 表示指标越忠实）")

    print("\n【2】真成纤维被误判的比例（指标自身地板，越低越好）")
    print(f"{'单元':<26}" + "".join(f"{v[:9]:>10}" for v in VARIANTS))
    for ds, rule in units:
        sub = [r for r in rows if r["dataset"] == ds and r["rule"] == rule]
        line = f"{ds+'/'+rule:<26}"
        for v in VARIANTS:
            vals = [float(r[f"{v}_tpflag"]) for r in sub if r[f"{v}_tpflag"] != ""]
            line += f"{np.mean(vals) if vals else float('nan'):>10.3f}"
        print(line)

    print("\n【3】上界违反与所需容差（precision ≤ 1 − purity + δ）")
    print(f"{'口径':<12}{'违反':>6}{'δ中位(pp)':>11}{'δ90(pp)':>10}{'δmax(pp)':>10}{'AUC':>7}")
    for v in VARIANTS:
        over, pos, neg = [], [], []
        for r in rows:
            pur = r[f"{v}_pur"]
            prec = r["n_called"] - r["n_fp"]
            prec = prec / r["n_called"]
            d = pur - r["off_true"]
            if d > 1e-12:
                over.append(d)
            (pos if prec < 0.75 else neg).append(pur)
        n = len(rows)
        print(f"{v:<12}{len(over):>4}/{n:<2}"
              f"{100*np.median(over) if over else 0:>11.1f}"
              f"{100*np.quantile(over,0.9) if len(over)>3 else 0:>10.1f}"
              f"{100*max(over) if over else 0:>10.1f}{auc(pos,neg):>7.3f}")

    print("\n【4】V2 口径下仍未检出的 FP 是谁（按单元汇总 top 标签）")
    for ds, rule in units:
        sub = [r for r in rows if r["dataset"] == ds and r["rule"] == rule and r["miss2_n"]]
        if not sub:
            continue
        agg = defaultdict(int)
        for r in sub:
            for part in r["miss2_top"].split("; "):
                if "=" in part:
                    k, v = part.rsplit("=", 1)
                    if v.isdigit():
                        agg[k] += int(v)
        top = sorted(agg.items(), key=lambda x: -x[1])[:4]
        tot = sum(r["miss2_n"] for r in sub)
        print(f"  {ds}/{rule:<14} 漏检 {tot:>6}  " +
              "  ".join(f"{k[:34]}={v}" for k, v in top))


if __name__ == "__main__":
    sys.exit(main())
