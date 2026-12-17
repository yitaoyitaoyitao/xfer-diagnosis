#!/usr/bin/env python
"""R2 压缩机制拆解：为什么 purInd 只读到真实污染的 66%。

背景（A_R2_CALIBRATION.md §4）：
    purity_outInd ≈ 0.66 × off_true + 0.009   （132 个 供者×规则 组合，R²=0.66）
即「被错判进来的细胞里有 34% 在 AUDIT 独立面板上仍被判成成纤维」，指标因此系统性
低估污染。低估对 B3 上界是**安全方向**（界仍在真值之上，δ90=0.7pp），但代价是检出
功效损失（该取消的没取消）。本脚本回答：「那 34% 是谁」。

三种互斥机制（对每个漏检 FP 细胞做二选一 + 一个交叉标记）：
    M1 模糊 / 打分盲区：off_ind=False 且 margin ∈ (−0.05, 0.05]。纤维未明确胜出，
       属「这个细胞的转录组分不出区室」，多来自低复杂度细胞（n_genes 小）→ 任何
       纯度指标都测不到，是不可约损失。
    M2 成纤维样非成纤维：margin ≤ −0.05，纤维明确胜出。即该细胞的转录组真的像间质
       （EMT 样上皮、stellate–上皮过渡态、ambient 主导的低 RNA 细胞）。
    M1+M2 之和 = 全部漏检（按构造互斥）。
    交叉标记 author_other：作者标签本身落在 AUDIT 四区室之外（未知/增殖/肌上皮…），
       面板无对应区室可投 → 必然被算成「干净」；它跨 M1/M2 分布，单独统计。

判据（与 a5_gate.py 完全一致，勿改）：
    margin = max(au_immune, au_endo, au_epi) − au_fib
    off_ind = (margin > 0.05) & (au_off > 0)

用法：
    python code/a_r2_compress.py --raw /path/raw --datasets 01ff5cf0 31f657dc \
        --outdir results/coupling/r2_calib
"""
import argparse
import csv
import os
import re
import sys

import numpy as np
import scanpy as sc

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import a5_gate as G   # 复用同一套预处理/面板/门控，保证与标定表同源


def dense(m):
    return G.dense(m)


def analyse_donor(a, mask, truth_all, dn, tag, rows_cell, rows_donor):
    n_fib = int((truth_all & mask).sum())
    n_non = int((~truth_all & mask).sum())
    if n_fib < G.MIN_FIB or n_non < G.MIN_NONFIB:
        return

    sub = G.subset_donor(a, mask)
    sub.X = sub.X.astype(np.float32)
    sc.pp.normalize_total(sub, target_sum=1e4)
    sc.pp.log1p(sub)
    G.score_compartments(sub)
    G.score_audit(sub)
    truth = truth_all[mask]

    au = sub.obs[[f"au_{c}" for c in G.AUDIT]].to_numpy(dtype=float)
    au_fib = au[:, 0]
    au_off = np.delete(au, 0, axis=1).max(axis=1)
    margin = au_off - au_fib
    off_ind = (margin > 0.05) & (au_off > 0)

    X = sub.X
    n_genes = X.getnnz(axis=1) if hasattr(X, "getnnz") else (X > 0).sum(axis=1).ravel()
    n_genes = np.asarray(n_genes).ravel()
    tot = np.asarray(X.sum(axis=1)).ravel()

    acomp = G.author_comp(sub.obs["cell_type"].astype(str).to_numpy())
    alab = sub.obs["cell_type"].astype(str).to_numpy()

    ra = G.rule_a(sub)
    rb, cl = G.rule_b(sub)
    calls = {"ruleA": ra, "ruleB": rb}
    for g, thr in G.MARKER_RULES.items():
        if g in sub.var_names:
            calls[f"marker{g}"] = dense(sub[:, g].X) >= thr
    bulk = G.rule_bulk_corr(sub, truth, cl)
    if bulk is not None:
        calls["ruleC"] = bulk

    for rule, called in calls.items():
        if called is None:
            continue
        called = np.asarray(called, dtype=bool)
        fp = called & ~truth
        tp = called & truth
        if fp.sum() == 0:
            continue
        miss = fp & ~off_ind
        m2 = miss & (margin <= -0.05)          # 成纤维明确胜出
        m1 = miss & ~m2                        # 其余漏检 = 模糊
        idx = np.where(fp)[0]
        for i in idx:
            rows_cell.append({
                "dataset": tag, "donor": dn, "rule": rule,
                "author_comp": acomp[i], "author_label": alab[i],
                "au_fib": round(float(au_fib[i]), 4),
                "au_off": round(float(au_off[i]), 4),
                "margin": round(float(margin[i]), 4),
                "off_ind": int(off_ind[i]),
                "both_high": int(au_fib[i] > 1.0 and au_off[i] > 1.0),
                "n_genes": int(n_genes[i]),
                "total": round(float(tot[i]), 4),
            })
        rows_donor.append({
            "dataset": tag, "donor": dn, "rule": rule,
            "n_called": int(called.sum()), "n_tp": int(tp.sum()), "n_fp": int(fp.sum()),
            "off_true": round(float(fp.sum() / called.sum()), 6),
            "purInd": round(float(off_ind[called].mean()), 6),
            "missed": int(miss.sum()),
            "miss_rate": round(float(miss.sum() / fp.sum()), 4),
            "M1_ambig": int(m1.sum()),
            "M2_fiblike": int(m2.sum()),
            "author_other_in_miss": int((miss & (acomp == "other")).sum()),
            "tp_ngenes_med": float(np.median(n_genes[tp])) if tp.sum() else "",
            "fp_ngenes_med": float(np.median(n_genes[fp])),
            "miss_ngenes_med": float(np.median(n_genes[miss])) if miss.sum() else "",
        })


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--datasets", nargs="+", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--max-donors", type=int, default=0)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    rows_cell, rows_donor = [], []
    pat = re.compile(G.PAT_FIB, re.I)
    for tag in a.datasets:
        h5 = os.path.join(a.raw, f"{tag}.h5ad")
        print(f"\n{'='*8} {tag}", flush=True)
        adata, src = G.load_counts(__import__("pathlib").Path(h5))
        truth_all = np.array([bool(pat.search(str(x))) for x in adata.obs["cell_type"].astype(str)])
        print(f"  counts={src} shape={adata.shape} 供者={adata.obs['donor_id'].nunique()}", flush=True)
        donors = list(adata.obs["donor_id"].astype(str).unique())
        if a.max_donors:
            donors = donors[: a.max_donors]
        for k, dn in enumerate(donors, 1):
            mask = (adata.obs["donor_id"].astype(str) == dn).to_numpy()
            analyse_donor(adata, mask, truth_all, dn, tag, rows_cell, rows_donor)
            print(f"  [{k}/{len(donors)}] {dn}", flush=True)
        del adata

    def dump(name, rows):
        if not rows:
            print(f"!! {name} 无数据")
            return
        p = os.path.join(a.outdir, name)
        with open(p, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"写出 {p}（{len(rows)} 行）")

    dump("compress_donors.csv", rows_donor)
    dump("compress_cells.csv", rows_cell)

    print("\n【1】逐单元：模拟污染 vs 指标读数")
    print(f"{'数据集':<10}{'规则':<14}{'n':>4}{'off_true':>9}{'purInd':>8}{'漏检率':>7}{'比值':>7}")
    keys = sorted({(r["dataset"], r["rule"]) for r in rows_donor})
    for ds, rule in keys:
        sub = [r for r in rows_donor if r["dataset"] == ds and r["rule"] == rule]
        ot = np.mean([float(r["off_true"]) for r in sub])
        pu = np.mean([float(r["purInd"]) for r in sub])
        mr = np.mean([float(r["miss_rate"]) for r in sub])
        print(f"{ds:<10}{rule:<14}{len(sub):>4}{ot:>9.3f}{pu:>8.3f}{mr:>7.2f}"
              f"{(pu/ot if ot > 0 else float('nan')):>7.2f}")

    print("\n【2】漏检的机制拆分（占该单元全部 FP 的比例）")
    print(f"{'数据集':<10}{'规则':<14}{'FP':>7}{'M1模糊':>9}{'M2成纤样':>10}{'标签在面板外':>11}")
    for ds, rule in keys:
        sub = [r for r in rows_donor if r["dataset"] == ds and r["rule"] == rule]
        nfp = sum(r["n_fp"] for r in sub)
        if nfp == 0:
            continue
        m1 = sum(r["M1_ambig"] for r in sub) / nfp
        m2 = sum(r["M2_fiblike"] for r in sub) / nfp
        oth = sum(r["author_other_in_miss"] for r in sub) / max(1, sum(r["missed"] for r in sub))
        print(f"{ds:<10}{rule:<14}{nfp:>7}{m1:>9.2f}{m2:>10.2f}{oth:>11.2f}")

    print("\n【3】细胞复杂度：真阳 / 全部 FP / 漏检 FP 的 n_genes 中位")
    print(f"{'数据集':<10}{'规则':<14}{'TP':>8}{'FP':>8}{'漏检':>8}")
    for ds, rule in keys:
        sub = [r for r in rows_donor if r["dataset"] == ds and r["rule"] == rule]
        tp = np.median([float(r["tp_ngenes_med"]) for r in sub if r["tp_ngenes_med"] != ""])
        fp = np.median([float(r["fp_ngenes_med"]) for r in sub])
        ms = np.median([float(r["miss_ngenes_med"]) for r in sub if r["miss_ngenes_med"] != ""])
        print(f"{ds:<10}{rule:<14}{tp:>8.0f}{fp:>8.0f}{ms:>8.0f}")


if __name__ == "__main__":
    sys.exit(main())
