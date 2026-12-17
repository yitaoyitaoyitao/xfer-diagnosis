#!/usr/bin/env python
"""R2 遗留项 · 第 1 步（v2）：逐面板 × 逐区室的 ambient 定量（只测量，不校正）。

v1 的错误（已修）：把「主导面板」按数据集名写死成腺泡，而实测胰腺悬液的 ambient
主体是**胰岛**（INS/GCG），并且真成纤维携带的量远高于免疫/内皮哨兵 —— 这两件事
都不在 v1 的假设里。本版改成完全不预设：6 个非目标面板 × 5 个区室全部列出。

每个 (数据集, 面板, 区室) 报：
    n           细胞数
    frac_mean   面板 UMI 占比均值   ← 估计 ambient 时应当用**均值**而非中位数
    frac_med    中位数              ← 大量细胞为 0 时分位数会塌到 0，不能用于估计
    frac_p90    90 分位
    umi_mean    每细胞面板 UMI 数
    ge1/ge2     ≥1 / ≥2 个面板 UMI 的细胞比例
另报每个面板**逐基因**在 真成纤维 / 哨兵 中的每细胞平均 counts —— 用来判断
「真成纤维里的信号是弥散 ambient，还是集中在少数基因（=双细胞/错标）」。

判据（写进报告的那一条）：
    R = frac_mean(fib) / frac_mean(sentinel)
    R ≈ 1  → 成纤维身上的信号就是 ambient，可扣
    R ≫ 1  → 该信号是细胞自身的（双细胞/错标/真表达），**任何 ambient 估计都扣不掉**

用法：
    OMP_NUM_THREADS=1 python code/a_r2_ambient_q.py --raw raw \
        --datasets 01ff5cf0 31f657dc --outdir results/coupling/r2_ambient
"""
import argparse
import csv
import os
import re
import sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import a5_gate as G
from a_r2_audit2 import AUDIT2

NONFIB = [c for c in AUDIT2 if c != "fib"]


def frac_stats(f, umi, masks):
    out = {}
    for c, m in masks.items():
        if m.sum() < 10:
            out[c] = None
            continue
        x = f[m]
        out[c] = {"n": int(m.sum()), "mean": float(x.mean()),
                  "med": float(np.median(x)), "p90": float(np.quantile(x, 0.90)),
                  "umi_mean": float(umi[m].mean()),
                  "ge1": float(np.mean(x > 0)),
                  "ge2": float(np.mean(umi[m] >= 2))}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--datasets", nargs="+", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    pat = re.compile(G.PAT_FIB, re.I)
    long_rows, gene_rows = [], []

    for tag in a.datasets:
        h5 = os.path.join(a.raw, f"{tag}.h5ad")
        print("\n%s %s" % ("=" * 8, tag), flush=True)
        adata, src = G.load_counts(__import__("pathlib").Path(h5))
        truth_all = np.array([bool(pat.search(str(x))) for x in adata.obs["cell_type"].astype(str)])
        print("  counts=%s shape=%s" % (src, adata.shape), flush=True)
        donors = list(adata.obs["donor_id"].astype(str).unique())

        for k, dn in enumerate(donors, 1):
            mask = (adata.obs["donor_id"].astype(str) == dn).to_numpy()
            n_fib = int((truth_all & mask).sum())
            n_non = int((~truth_all & mask).sum())
            if n_fib < G.MIN_FIB or n_non < G.MIN_NONFIB:
                print("  [%d] %s 跳过" % (k, dn), flush=True)
                continue
            sub = G.subset_donor(adata, mask)
            X = sub.X
            X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
            tot = np.asarray(X.sum(1)).ravel()
            if float(np.mean(np.isclose(tot, np.round(tot)))) < 0.99:
                print("  !! %s 非整数 counts，跳过" % dn, flush=True)
                continue
            tot = np.maximum(tot, 1.0)
            truth = truth_all[mask]
            comp = G.author_comp(sub.obs["cell_type"].astype(str).to_numpy())
            sent = (comp == "immune") | (comp == "endo")
            masks = {"fib": truth, "immune": comp == "immune", "endo": comp == "endo",
                     "epi": comp == "epi", "other": comp == "other",
                     "sentinel": sent, "nontarget_all": ~truth}

            pos = {}
            for i, nmv in enumerate(sub.var_names):
                pos.setdefault(str(nmv), []).append(i)

            for p in NONFIB:
                cols = []
                for g in AUDIT2[p]:
                    cols.extend(pos.get(g, []))
                if not cols:
                    continue
                cold = X[:, cols]
                umi = np.asarray(cold.sum(1)).ravel()
                f = umi / tot
                st = frac_stats(f, umi, masks)
                r = ""
                if st.get("fib") and st.get("sentinel") and st["sentinel"]["mean"] > 0:
                    r = round(st["fib"]["mean"] / st["sentinel"]["mean"], 3)
                for c, v in st.items():
                    if v is None:
                        continue
                    long_rows.append({
                        "dataset": tag, "donor": dn, "panel": p, "comp": c,
                        "n": v["n"], "frac_mean": round(v["mean"], 7),
                        "frac_med": round(v["med"], 7), "frac_p90": round(v["p90"], 7),
                        "umi_mean": round(v["umi_mean"], 4),
                        "ge1": round(v["ge1"], 4), "ge2": round(v["ge2"], 4),
                        "ratio_fib_over_sent": r if c == "fib" else "",
                        "n_genes_present": len(cols)})
                # 逐基因：真成纤维 vs 哨兵
                for g in AUDIT2[p]:
                    gi = pos.get(g, [])
                    if not gi:
                        continue
                    s = np.asarray(X[:, gi].sum(1)).ravel()
                    gene_rows.append({
                        "dataset": tag, "donor": dn, "panel": p, "gene": g,
                        "fib_mean": round(float(s[truth].mean()), 4) if truth.sum() else "",
                        "sent_mean": round(float(s[sent].mean()), 4) if sent.sum() else "",
                        "fib_ge1": round(float(np.mean(s[truth] >= 1)), 4) if truth.sum() else "",
                        "all_mean": round(float(s.mean()), 4)})
            print("  [%d/%d] %s n=%d fib=%d" % (k, len(donors), dn, sub.n_obs, n_fib), flush=True)
        del adata

    p1 = os.path.join(a.outdir, "ambient_panel_compartment.csv")
    with open(p1, "w", newline="", encoding="utf-8-sig") as f:
        cols = sorted({k for r in long_rows for k in r})
        cols = [c for c in ("dataset", "donor", "panel", "comp", "n", "frac_mean",
                            "frac_med", "frac_p90", "umi_mean", "ge1", "ge2",
                            "ratio_fib_over_sent", "n_genes_present") if c in cols]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(long_rows)
    p2 = os.path.join(a.outdir, "ambient_gene_level.csv")
    with open(p2, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(gene_rows[0]))
        w.writeheader()
        w.writerows(gene_rows)
    print("\n写出 %s（%d 行）/ %s（%d 行）" % (p1, len(long_rows), p2, len(gene_rows)))

    # ---- 汇总：面板 × 区室（跨供者均值）
    print("\n【1】面板 UMI 占比均值（跨供者平均，×100）")
    pans = sorted({r["panel"] for r in long_rows})
    comps = ["fib", "immune", "endo", "epi", "nontarget_all", "sentinel"]
    print("%-14s" % "panel" + "".join(c[:11].rjust(12) for c in comps) + "   R=fib/sent")
    for p in pans:
        line = "%-14s" % p
        for c in comps:
            v = [r["frac_mean"] for r in long_rows if r["panel"] == p and r["comp"] == c]
            line += ("%11.4f" % (100 * np.mean(v))).rjust(12) if v else "%12s" % "-"
        fv = [r["frac_mean"] for r in long_rows if r["panel"] == p and r["comp"] == "fib"]
        sv = [r["frac_mean"] for r in long_rows if r["panel"] == p and r["comp"] == "sentinel"]
        line += "%12.2f" % (np.mean(fv) / np.mean(sv)) if (fv and sv and np.mean(sv) > 0) else "%12s" % "-"
        print(line)

    print("\n【2】真成纤维里 ≥2 个面板 UMI 的细胞比例（= 无法用 ambient 解释的那部分）")
    print("%-14s" % "panel" + "".join(c[:11].rjust(12) for c in comps))
    for p in pans:
        line = "%-14s" % p
        for c in comps:
            v = [r["ge2"] for r in long_rows if r["panel"] == p and r["comp"] == c]
            line += ("%11.3f" % np.mean(v)).rjust(12) if v else "%12s" % "-"
        print(line)
    return 0


if __name__ == "__main__":
    sys.exit(main())
