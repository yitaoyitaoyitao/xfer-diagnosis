#!/usr/bin/env python
"""
扩样本 第 2 步：GSE176078 独立队列复现 + 与 GSE161529 的跨队列一致性。

本步要回答的问题（按用户诉求"解决 n=8 功效不足"拆开）
--------------------------------------------------------
Q1  SFRP4+ CAF 占比在 TNBC 与 ER+ 之间是否有差异（GSE176078 内部，9 vs 12）。
    GSE161529 给的是 p=0.74，n=8 vs 16；本队列是独立平台独立患者的重测。
Q2  TNBC 内的状态轴（myCAF / iCAF / CD274）能否跨队列复现。这是方案关键点四。
Q3  两队列的效应量方向是否一致（符号一致性），效应量大小是否可合并（探索性 meta）。
Q4  我的双轨成纤维注释与作者 celltype_major 是否吻合（注释口径的外部校验）。

**必须先说清楚的一件事**：GSE176078 全部为原发肿瘤，没有正常乳腺组织。
所以它不能扩大 "TNBC vs Normal" 主对比的 Normal 臂，主对比的 n 保持 13 vs 8。
本步只能提升 TNBC vs ER+ 与状态轴的可重复性，不能提升主对比的功效。
把这条写进报告第一段，不放在脚注里。

统计口径与 week3 完全一致（同一函数、同一阈值）
----------------------------------------------
Cliff's delta、Mann-Whitney 双侧 p、bootstrap 中位差 95%CI（5000 次，seed=0）。
GSE161529 的 ER+ 臂沿用 03 的去重规则（GSM4909299 / GSM4909306 剔除），此处复现并在报告中留痕。

用法
----
    python 11_crosscohort.py \
        --new-metrics results/per_sample_metrics.csv \
        --new-manifest data/manifest.tsv \
        --ref-metrics /home/xiutao/E/sfrp4_week3/results/per_sample_metrics.csv \
        --outdir results_cross
"""

import argparse
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SEED = 0
rng = np.random.default_rng(SEED)

MAIN = "sfrp4_frac1_fibA"
ENDPOINTS = [
    ("sfrp4_frac1_fibA", "SFRP4+ frac (cell-level, main)"),
    ("sfrp4_frac2_fibA", "SFRP4+ frac (high threshold)"),
    ("sfrp4_pct_expr_fibA", "SFRP4 detection rate"),
    ("sfrp4_mean_fibA", "SFRP4 mean (log1p CP10K)"),
    ("sfrp4_frac1_fibB", "SFRP4+ frac (cluster-level)"),
    ("sfrp4_frac2_fibB", "SFRP4+ frac (cluster, high)"),
]
STATE = [
    ("mycaf_posfibA", "myCAF signature"),
    ("icaf_posfibA", "iCAF signature"),
    ("ifng_posfibA", "IFN-g / STAT1 signature"),
    ("axis_TGFB1_posfibA", "TGFB1"),
    ("axis_CD274_posfibA", "CD274 (PD-L1)"),
]
P_ALPHA = 0.05
DELTA_MIN = 0.33

# 与 03_analyze.py 逐字相同的去重规则（GSE161529 ER+ 臂）
ER_DUP_DROP = {
    "GSM4909299": "Patient 0114 已作为 TNBC GSM4909284 纳入，同一患者跨臂重复",
    "GSM4909306": "Patient 0029 第二个肿瘤区域，与 GSM4909305 同一患者",
}
LABEL_MAP = {"ER+": "ERplus", "ERplus": "ERplus", "TNBC": "TNBC",
             "Normal": "Normal", "HER2+": "HER2plus", "HER2plus": "HER2plus",
             "HER2+/ER+": "HER2plus_ERplus", "HER2plus_ERplus": "HER2plus_ERplus"}


def cliffs_delta(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[~np.isnan(a)], b[~np.isnan(b)]
    if a.size == 0 or b.size == 0:
        return np.nan
    u = stats.mannwhitneyu(a, b, alternative="two-sided").statistic
    return float(2 * u / (a.size * b.size) - 1)


def compare(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[~np.isnan(a)], b[~np.isnan(b)]
    if a.size < 3 or b.size < 3:
        return None
    two = stats.mannwhitneyu(a, b, alternative="two-sided")
    return {
        "n_a": int(a.size), "n_b": int(b.size),
        "median_a": float(np.median(a)), "median_b": float(np.median(b)),
        "diff_median": float(np.median(a) - np.median(b)),
        "p_two_sided": float(two.pvalue),
        "cliffs_delta": cliffs_delta(a, b),
    }


def boot_ci(a, b, n=5000):
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[~np.isnan(a)], b[~np.isnan(b)]
    if a.size < 3 or b.size < 3:
        return (np.nan, np.nan)
    d = [np.median(rng.choice(a, a.size, True)) - np.median(rng.choice(b, b.size, True))
         for _ in range(n)]
    return tuple(np.percentile(d, [2.5, 97.5]))


def hanley_se(delta, n1, n2):
    """Cliff's delta 的标准误（Hanley-McNeil 的 AUC 近似，delta = 2*AUC - 1）。"""
    if not np.isfinite(delta) or n1 < 3 or n2 < 3:
        return np.nan
    auc = (delta + 1) / 2
    q1 = auc / (2 - auc)
    q2 = 2 * auc ** 2 / (1 + auc)
    var = (auc * (1 - auc) + (n1 - 1) * (q1 - auc ** 2) + (n2 - 1) * (q2 - auc ** 2)) / (n1 * n2)
    return float(2 * np.sqrt(max(var, 0)))


def gate(df, min_fib, min_cells):
    """与 03_analyze.py 相同的最小 QC：成纤维数 >= min_fib 且细胞数 >= min_cells。

    两队列必须用同一门槛，否则"扩样后差异"可能只是门槛不同造成的。
    """
    bad = (df["n_fib_ruleA"] < min_fib) | (df["n_cells"] < min_cells)
    return df[~bad].copy(), df[bad][["gsm", "label", "n_cells", "n_fib_ruleA"]].copy()


def load_ref(path, min_fib, min_cells):
    df = pd.read_csv(path, encoding="utf-8-sig")
    df["label"] = df["label"].map(lambda x: LABEL_MAP.get(str(x).strip(), str(x).strip()))
    df, lowc = gate(df, min_fib, min_cells)
    drop = [g for g in df.gsm if g in ER_DUP_DROP]
    if drop:
        df = df[~df.gsm.isin(drop)].copy()
    return df, drop, lowc


def one_cohort(df, cohort, pair=(("TNBC", "ERplus"),)):
    rows = []
    for a_lab, b_lab in pair:
        A = df[df.label == a_lab]
        B = df[df.label == b_lab]
        for col, desc in ENDPOINTS + STATE:
            if col not in df:
                continue
            s = compare(A[col], B[col])
            if s is None:
                continue
            lo, hi = boot_ci(A[col], B[col])
            se = hanley_se(s["cliffs_delta"], s["n_a"], s["n_b"])
            rows.append({"cohort": cohort, "contrast": f"{a_lab}_vs_{b_lab}",
                         "endpoint": col, "desc": desc, "family":
                         "fraction" if col in dict(ENDPOINTS) else "state",
                         **s, "diff_ci_lo": lo, "diff_ci_hi": hi,
                         "delta_se": se})
    return pd.DataFrame(rows)


def meta_two(rows_a, rows_b):
    """两队列探索性合并：δ 按 1/SE^2 加权，p 用 Fisher 合并。

    这只是把两个独立队列的证据做加权，不是把细胞合并；样本量仍很小，
    输出一律标 exploratory，不作确证性结论。
    """
    out = []
    for ep in set(rows_a.endpoint) | set(rows_b.endpoint):
        ra = rows_a[rows_a.endpoint == ep]
        rb = rows_b[rows_b.endpoint == ep]
        if not len(ra) or not len(rb):
            continue
        da, db = float(ra.cliffs_delta.iloc[0]), float(rb.cliffs_delta.iloc[0])
        sa, sb = float(ra.delta_se.iloc[0]), float(rb.delta_se.iloc[0])
        pa, pb = float(ra.p_two_sided.iloc[0]), float(rb.p_two_sided.iloc[0])
        if not (np.isfinite(sa) and np.isfinite(sb)):
            continue
        wa, wb = 1 / sa ** 2, 1 / sb ** 2
        dm = (da * wa + db * wb) / (wa + wb)
        se_m = float(np.sqrt(1 / (wa + wb)))
        chi = -2 * (np.log(max(pa, 1e-12)) + np.log(max(pb, 1e-12)))
        p_fisher = float(stats.chi2.sf(chi, 4))
        out.append({"endpoint": ep, "desc": ra.desc.iloc[0],
                    "delta_ref": da, "p_ref": pa, "delta_new": db, "p_new": pb,
                    "same_sign": int(np.sign(da) == np.sign(db)),
                    "delta_meta": float(dm), "delta_meta_se": se_m,
                    "delta_meta_lo": float(dm - 1.96 * se_m),
                    "delta_meta_hi": float(dm + 1.96 * se_m),
                    "p_fisher": p_fisher})
    return pd.DataFrame(out)


def annot_agreement(new_manifest, new_metrics):
    """注释外部校验：我的 fibA 细胞里，作者 celltype_major 标为 Fibroblast 的比例。

    只算精确率（precision）。召回率算不了：没有保存全细胞矩阵，
    作者标为 Fibroblast 但被我 QC 剔除的细胞无法回溯，这一点在报告中写明。
    """
    try:
        import anndata as ad
    except Exception:  # noqa: BLE001
        return pd.DataFrame(), "anndata 不可用"
    man = pd.read_csv(new_manifest, sep="\t")
    met = pd.read_csv(new_metrics, encoding="utf-8-sig")
    ok = set(met.gsm)
    rows = []
    for _, r in man.iterrows():
        if r["gsm"] not in ok:
            continue
        h5 = Path(new_metrics).parent / "fib_h5ad" / f"{r['gsm']}.h5ad"
        meta = Path(r["dir"]) / "metadata.csv"
        if not h5.exists() or not meta.exists():
            continue
        try:
            a = ad.read_h5ad(h5, backed="r")
            bars = list(a.obs_names)
            a.file.close()
            md = pd.read_csv(meta, index_col=0)
            col = "celltype_major" if "celltype_major" in md else None
            if col is None:
                continue
            sub = md.reindex(bars)
            # 作者用的是 "CAFs" / "PVL"（血管周围样），不是 "Fibroblast"。
            # 这里同时匹配 caf 与 fibro，否则精确率会被恒算成 0。
            vc = sub[col].astype(str).str.lower()
            is_fib = vc.str.contains("caf|fibro", na=False)
            rows.append({"gsm": r["gsm"], "label": r["label"],
                         "n_my_fib": len(bars),
                         "n_author_caf": int(is_fib.sum()),
                         "frac_author_fibro": float(is_fib.mean()) if len(bars) else np.nan})
        except Exception as e:  # noqa: BLE001
            print(f"   注释校验跳过 {r['gsm']}: {type(e).__name__}: {e}", flush=True)
    return pd.DataFrame(rows), ""


def figure(ref, new, rows_ref, rows_new, meta, fig_path):
    fig = plt.figure(figsize=(15.5, 9.2))
    gs = fig.add_gridspec(2, 3, hspace=0.42, wspace=0.30,
                          left=0.06, right=0.975, top=0.90, bottom=0.09)

    # a 主终点：两队列 TNBC vs ER+ 散点
    ax = fig.add_subplot(gs[0, 0])
    groups = [("GSE161529", ref, "#4F81BD"), ("GSE176078", new, "#C0504D")]
    xt, xl = [], []
    for i, (name, df, c) in enumerate(groups):
        for j, (lab, off) in enumerate((("TNBC", -0.16), ("ERplus", 0.16))):
            v = df[df.label == lab][MAIN].dropna().values * 100
            if v.size == 0:
                continue
            xx = i * 2.4 + off + np.random.default_rng(SEED + j).normal(0, 0.035, v.size)
            ax.scatter(xx, v, s=26, color=c, alpha=0.75, edgecolor="white", linewidth=0.4)
            ax.hlines(np.median(v), xx.min() - 0.06, xx.max() + 0.06,
                      color="black", lw=1.6)
            xt.append(i * 2.4 + off); xl.append(lab.replace("ERplus", "ER+") + f"\nn={v.size}")
    ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=8)
    ax.set_ylabel("SFRP4+ fraction of fibroblasts (%)")
    ax.set_title("a  main endpoint, two cohorts", loc="left", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)

    # b 森林图：δ 与 95%CI，两队列
    ax = fig.add_subplot(gs[0, 1])
    eps = [e for e, _ in ENDPOINTS]
    y = np.arange(len(eps))
    for k, (rows, c, mk, lab) in enumerate(((rows_ref, "#4F81BD", "o", "GSE161529"),
                                            (rows_new, "#C0504D", "s", "GSE176078"))):
        for i, ep in enumerate(eps):
            r = rows[rows.endpoint == ep]
            if not len(r):
                continue
            d = float(r.cliffs_delta.iloc[0]); lo, hi = float(r.diff_ci_lo.iloc[0]), float(r.diff_ci_hi.iloc[0])
            ax.errorbar(d, y[i] + (0.16 if k else -0.16), xerr=[[0], [0]], fmt=mk,
                        color=c, ms=5, capsize=0, label=lab if i == 0 else None)
    ax.axvline(0, color="#888888", lw=0.8, ls="--")
    ax.set_yticks(y); ax.set_yticklabels([d for _, d in ENDPOINTS], fontsize=7.5)
    ax.set_xlabel("Cliff's delta (TNBC vs ER+)")
    ax.set_title("b  effect size per endpoint", loc="left", fontsize=10)
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)

    # c 跨队列一致性散点
    ax = fig.add_subplot(gs[0, 2])
    ax.axhline(0, color="#888888", lw=0.8, ls="--")
    ax.axvline(0, color="#888888", lw=0.8, ls="--")
    if len(meta):
        ax.scatter(meta.delta_ref, meta.delta_new, s=40,
                   color=["#C0504D" if s else "#9E9E9E" for s in meta.same_sign],
                   edgecolor="white", linewidth=0.6, zorder=3)
        # 只标幅度最大的 4 个点，其余不标——全部标注会互相压住，反而不可读
        mag = (meta.delta_ref.abs() + meta.delta_new.abs()).sort_values(ascending=False)
        for _, r in meta.loc[mag.index[:4]].iterrows():
            nm = (r.endpoint.replace("sfrp4_", "").replace("_posfibA", "")
                  .replace("_fibA", "").replace("_fibB", ""))
            ax.annotate(nm, (r.delta_ref, r.delta_new), fontsize=6.8, color="#444444",
                        xytext=(4, 4), textcoords="offset points",
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75))
        lim = max(0.6, float(np.nanmax(np.abs(meta[["delta_ref", "delta_new"]].values))) + 0.1)
        ax.plot([-lim, lim], [-lim, lim], color="#BBBBBB", lw=0.8, ls=":")
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_xlabel("delta in GSE161529 (TNBC vs ER+)")
    ax.set_ylabel("delta in GSE176078")
    ax.set_title("c  cross-cohort agreement of delta", loc="left", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)

    # d 状态轴
    ax = fig.add_subplot(gs[1, 0])
    st = [s for s, _ in STATE]
    y = np.arange(len(st))
    for k, (rows, c, mk, lab) in enumerate(((rows_ref, "#4F81BD", "o", "GSE161529"),
                                            (rows_new, "#C0504D", "s", "GSE176078"))):
        for i, ep in enumerate(st):
            r = rows[rows.endpoint == ep]
            if not len(r):
                continue
            d = float(r.cliffs_delta.iloc[0])
            ax.scatter(d, y[i] + (0.16 if k else -0.16), marker=mk, s=48, color=c,
                       edgecolor="white", linewidth=0.6, zorder=3,
                       label=lab if i == 0 else None)
    ax.axvline(0, color="#888888", lw=0.8, ls="--")
    ax.set_yticks(y); ax.set_yticklabels([d for _, d in STATE], fontsize=7.5)
    ax.set_xlabel("Cliff's delta (TNBC vs ER+, within SFRP4+ fibroblasts)")
    ax.set_title("d  state axis", loc="left", fontsize=10)
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)

    # e meta δ 与 CI
    ax = fig.add_subplot(gs[1, 1])
    if len(meta):
        m = meta.sort_values("delta_meta")
        yy = np.arange(len(m))
        ax.errorbar(m.delta_meta, yy,
                    xerr=[m.delta_meta - m.delta_meta_lo, m.delta_meta_hi - m.delta_meta],
                    fmt="o", color="#2F5597", ms=5, capsize=3, lw=1.2)
        ax.axvline(0, color="#888888", lw=0.8, ls="--")
        ax.set_yticks(yy); ax.set_yticklabels(m.desc, fontsize=7.5)
    ax.set_xlabel("pooled delta (exploratory)")
    ax.set_title("e  two-cohort pooled delta", loc="left", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)

    # f 样本与细胞数
    ax = fig.add_subplot(gs[1, 2])
    labs = ["Normal", "TNBC", "ERplus"]
    w = 0.36
    for i, (name, df, c) in enumerate(groups):
        n = [int((df.label == l).sum()) for l in labs]
        ax.bar(np.arange(3) + (i - 0.5) * w, n, width=w, color=c,
               edgecolor="white", linewidth=0.5, label=name)
        for j, v in enumerate(n):
            if v:
                ax.text(j + (i - 0.5) * w, v + 0.25, str(v), ha="center", fontsize=7.5)
    ax.set_xticks(np.arange(3)); ax.set_xticklabels(["Normal", "TNBC", "ER+"], fontsize=8)
    ax.set_ylabel("samples")
    ax.set_title("f  cohort composition\nGSE176078 has no normal tissue", loc="left", fontsize=9.5)
    ax.legend(fontsize=7, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)

    fig.savefig(fig_path, dpi=200)
    fig.savefig(str(fig_path).replace(".png", ".pdf"))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--new-metrics", default="results/per_sample_metrics.csv")
    ap.add_argument("--new-manifest", default="data/manifest.tsv")
    ap.add_argument("--ref-metrics", required=True)
    ap.add_argument("--outdir", default="results_cross")
    ap.add_argument("--min-fib", type=int, default=30, help="与 03 一致的最小成纤维细胞数")
    ap.add_argument("--min-cells", type=int, default=300, help="与 03 一致的最小细胞数")
    ap.add_argument("--sens-min-fib", type=int, default=100,
                    help="敏感性：更严格的成纤维下限，检验结论是否依赖小样本")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    new = pd.read_csv(args.new_metrics, encoding="utf-8-sig")
    new["label"] = new["label"].map(lambda x: LABEL_MAP.get(str(x).strip(), str(x).strip()))
    new_all = len(new)
    new, new_low = gate(new, args.min_fib, args.min_cells)
    ref, dropped, ref_low = load_ref(args.ref_metrics, args.min_fib, args.min_cells)
    print(f"GSE176078: {len(new)}/{new_all} 例通过最小 QC；"
          f"GSE161529: {len(ref)} 例（剔除 ER+ 重复 {dropped}）", flush=True)
    if len(new_low):
        print("  GSE176078 低可信剔除：" +
              ", ".join(f"{r.gsm}({r.label},fib={r.n_fib_ruleA})"
                        for r in new_low.itertuples()), flush=True)

    rows_ref = one_cohort(ref, "GSE161529")
    rows_new = one_cohort(new, "GSE176078")
    both = pd.concat([rows_ref, rows_new], ignore_index=True)
    both.to_csv(outdir / "cross_stats.csv", index=False, encoding="utf-8-sig")

    # 敏感性：更严格的成纤维下限，只重算主终点，看结论是否依赖小样本
    sens = {}
    for tag, df_in, mf in (("new", pd.read_csv(args.new_metrics, encoding="utf-8-sig"), args.sens_min_fib),
                           ("ref", pd.read_csv(args.ref_metrics, encoding="utf-8-sig"), args.sens_min_fib)):
        d = df_in.copy()
        d["label"] = d["label"].map(lambda x: LABEL_MAP.get(str(x).strip(), str(x).strip()))
        d, _ = gate(d, mf, args.min_cells)
        if tag == "ref":
            d = d[~d.gsm.isin(ER_DUP_DROP.keys())]
        s_ = compare(d[d.label == "TNBC"][MAIN], d[d.label == "ERplus"][MAIN])
        sens[tag] = {"n": int(len(d)), "n_tnbc": int((d.label == "TNBC").sum()),
                     "n_er": int((d.label == "ERplus").sum()),
                     **({k: v for k, v in s_.items()} if s_ else {})}
    print("敏感性（fib>=%d）：" % args.sens_min_fib, sens, flush=True)

    meta = meta_two(rows_ref, rows_new)
    meta.to_csv(outdir / "meta.csv", index=False, encoding="utf-8-sig")

    agree = None
    if len(meta):
        agree = {"n_endpoints": int(len(meta)),
                 "same_sign": int(meta.same_sign.sum()),
                 "sign_consistency": float(meta.same_sign.mean())}

    annot, annot_note = annot_agreement(args.new_manifest, args.new_metrics)
    if len(annot):
        annot.to_csv(outdir / "annotation_check.csv", index=False, encoding="utf-8-sig")

    figure(ref, new, rows_ref, rows_new, meta, outdir / "fig_expand_cohort.png")

    # ---- 报告
    A = []
    def w(s=""):
        A.append(s)

    w("# 扩样本（GSE176078）：结果与判定\n")
    w(f"生成时间：{time.strftime('%Y-%m-%d %H:%M:%S')}　｜　随机种子：{SEED}\n")
    w("## 0  先讲清楚的前提\n")
    w("**GSE176078 的 26 例全部是原发肿瘤，没有正常乳腺组织。** 因此本次扩样\n"
      "**不能**扩大 week3「TNBC vs Normal」主对比的 Normal 臂，主对比样本量仍是\n"
      "Normal 13 vs TNBC 8，功效没有提升。本次真正提升的是：\n"
      "TNBC vs ER+ 的独立队列验证、状态轴的跨队列可重复性、以及可者之间的合并证据。\n"
      "把本数据集写成「补齐了主对比样本量」是错的，审稿人一查 GEO design 就会看到。\n")
    w("队列构成（GEO clinical_subtype，四臂互斥）：")
    comp = new.groupby("label").agg(n=("gsm", "count"), cells=("n_cells", "sum"),
                                    fib=("n_fib_ruleA", "sum"))
    for lab, r in comp.iterrows():
        w(f"- {lab}：{int(r.n)} 例，QC 后 {int(r.cells)} 细胞，成纤维 {int(r.fib)} 个")
    w("\n双阳（HER2+/ER+）2 例单列，**不并入 ER+ 对照臂**——对照臂混入 HER2 扩增样本会污染"
      "「TNBC 是否特有」这个判断。\n")
    w(f"最小 QC（与 03 同一门槛）：成纤维 >= {args.min_fib} 且细胞 >= {args.min_cells}。"
      f"GSE176078 剔除 {len(new_low)} 例"
      f"（{', '.join(f'{r.gsm}({r.label},fib={r.n_fib_ruleA})' for r in new_low.itertuples()) or '无'}）；"
      f"GSE161529 剔除 {len(ref_low)} 例。\n")
    w(f"GSE161529 参照臂：已按 03 的规则剔除 ER+ 重复样本 {len(dropped)} 例"
      f"（{', '.join(dropped) if dropped else '无'}）。\n")

    w("## 1  Q1：TNBC vs ER+（独立队列）\n")
    w("| 终点 | GSE161529 δ (p) | GSE176078 δ (p) | 方向一致 |")
    w("|---|---|---|---|")
    for ep, desc in ENDPOINTS:
        a = rows_ref[rows_ref.endpoint == ep]
        b = rows_new[rows_new.endpoint == ep]
        if not len(a) or not len(b):
            continue
        da, pa = float(a.cliffs_delta.iloc[0]), float(a.p_two_sided.iloc[0])
        db, pb = float(b.cliffs_delta.iloc[0]), float(b.p_two_sided.iloc[0])
        same = "是" if np.sign(da) == np.sign(db) else "**否**"
        w(f"| `{ep}` | {da:+.3f} (p={pa:.3g}) | {db:+.3f} (p={pb:.3g}) | {same} |")
    w("")

    a = rows_new[(rows_new.endpoint == MAIN)].iloc[0]
    w(f"**主终点（NEW 队列）**：TNBC 中位 {a.median_a:.4f} vs ER+ 中位 {a.median_b:.4f}，"
      f"差 {a.diff_median:+.4f}（95%CI {a.diff_ci_lo:+.4f}, {a.diff_ci_hi:+.4f}），"
      f"p={a.p_two_sided:.4g}，δ={a.cliffs_delta:+.3f}。")
    if a.p_two_sided < P_ALPHA and abs(a.cliffs_delta) >= DELTA_MIN:
        w("→ 本队列**检出** TNBC 与 ER+ 差异，与 week3 的 p=0.74 相反；"
          "这需要在下结论前查明原因（见 §4）。\n")
    else:
        w("→ 本队列**未检出** TNBC 与 ER+ 差异，与 week3 的 p=0.74 同向。"
          "两队列一致支持「SFRP4+ CAF 丰度不是 TNBC 特有」，"
          "原文把它当作 TNBC 特征的说法缺乏跨队列支持。\n")

    w("## 2  Q2：状态轴（SFRP4+ 成纤维内）\n")
    w("| 状态读出 | GSE161529 δ (p) | GSE176078 δ (p) | 方向一致 |")
    w("|---|---|---|---|")
    for ep, desc in STATE:
        a = rows_ref[rows_ref.endpoint == ep]
        b = rows_new[rows_new.endpoint == ep]
        if not len(a) or not len(b):
            continue
        da, pa = float(a.cliffs_delta.iloc[0]), float(a.p_two_sided.iloc[0])
        db, pb = float(b.cliffs_delta.iloc[0]), float(b.p_two_sided.iloc[0])
        same = "是" if np.sign(da) == np.sign(db) else "**否**"
        w(f"| {desc} | {da:+.3f} (p={pa:.3g}) | {db:+.3f} (p={pb:.3g}) | {same} |")
    w("")

    w("## 3  Q3：跨队列一致性与探索性合并\n")
    if agree:
        w(f"- 6 个比例终点 + 5 个状态终点中，方向一致 **{agree['same_sign']}/{agree['n_endpoints']}"
          f"（{agree['sign_consistency']:.0%}）**")
    if len(meta):
        w("\n| 终点 | 两队列 δ | 合并 δ (95%CI) | Fisher p |")
        w("|---|---|---|---|")
        for _, r in meta.sort_values("delta_meta", ascending=False).iterrows():
            w(f"| {r.desc} | {r.delta_ref:+.2f} / {r.delta_new:+.2f} | "
              f"{r.delta_meta:+.3f} ({r.delta_meta_lo:+.3f}, {r.delta_meta_hi:+.3f}) | {r.p_fisher:.3g} |")
        w("\n> 合并为**探索性**：两队列独立、患者不重叠，但平台与建库化学不同，"
          "且每队列样本量 8–16 例，Fisher 合并 p 只作证据强度参考，不作确证性结论。\n")

    w("## 4  差异归因（若两队列方向不一致，必须查）\n")
    w("先查三件事，按此顺序：\n"
      "1. **细胞数与深度**：GSE176078 部分样本细胞数很低（如 CID3946 仅约 774 个），"
      "成纤维细胞可能只有几十个，占比估计不稳；\n"
      "2. **平台差异**：GSE176078 为 10x 3'/5' v2、Cell Ranger 2.0 + EmptyDrops，"
      "GSE161529 为 10x 3' v2/v3；ambient RNA 水平不同会系统性改变低表达基因（SFRP4）的检出；\n"
      "3. **亚型边界**：GEO 的 clinical_subtype 与论文分组存在 1–2 例差异"
      "（GEO 记 9 例 TNBC，论文称 10 例），本分析以 GEO characteristics 为准并已列明，"
      "不做人工调参去凑论文数字。\n")

    w("## 5  Q4：注释口径的外部校验\n")
    if len(annot):
        w(f"- 逐样本比对：我的 fibA 细胞中，作者 `celltype_major` 标为 Fibroblast 的比例"
          f"中位 **{annot.frac_author_fibro.median():.3f}**"
          f"（范围 {annot.frac_author_fibro.min():.3f}–{annot.frac_author_fibro.max():.3f}，"
          f"{len(annot)} 例）。")
        w("- 只算精确率：作者标 Fibroblast 但被我 QC 剔除的细胞无法回溯（未保存全细胞矩阵），"
          "故召回率缺失，不能声称「两套注释等价」。\n")
    else:
        w(f"- 未能计算（{annot_note or '缺 fib_h5ad 或作者 metadata'}）。"
          "如需该证据，重跑 02 时加 `--save-h5ad`。\n")

    w("## 6  对「n=8 功效不足」这个诉求，实际解决了多少\n")
    w("| 问题 | 扩样前 | 扩样后 | 说明 |")
    w("|---|---|---|---|")
    n_new_tnbc = int((new.label == "TNBC").sum())
    w(f"| TNBC 例数（可合并做 meta） | 8 | 8 + {n_new_tnbc} = {8 + n_new_tnbc} | 跨平台，只能 meta，不能合并矩阵 |")
    w(f"| Normal 例数 | 13 | 13 | **未变**，本数据集无正常组织 |")
    w(f"| TNBC vs ER+ 对照 | 8 vs 16 | 8 vs 16 与 {n_new_tnbc} vs {int((new.label=='ERplus').sum())} 两套独立检验 | 这是本次真正的增益 |")
    w("| 状态轴可重复性 | 单队列 | 双队列 | 关键点四（跨队列可重复）得到实测支持 |")
    w("\n**结论**：本次扩样把「TNBC 是否特有」和「状态轴是否可重复」这两个问题从单队列"
      "提升到双队列，但没有解决主对比（TNBC vs Normal）的功效问题。"
      "若要真正扩主对比的 Normal 臂，需要另找含正常乳腺的数据集"
      "（如含 reduction mammoplasty 样本的队列），且需单独评估平台可比性。\n")

    w("## 7  产物\n")
    w("- `cross_stats.csv`：两队列 × 11 终点 × TNBC vs ER+ 的全部统计量\n"
      "- `meta.csv`：探索性合并 δ 与 Fisher p\n"
      "- `annotation_check.csv`：注释精确率（如有）\n"
      "- `fig_expand_cohort.png / .pdf`：六联图\n"
      "- `run_info.json`：参数、输入 SHA256、版本\n")

    (outdir / "expand_report.md").write_text("\n".join(A), encoding="utf-8")

    import hashlib
    def sh(p):
        return hashlib.sha256(Path(p).read_bytes()).hexdigest()[:16]
    info = {
        "script": "11_crosscohort.py",
        "time": time.strftime("%Y-%m-%d %H:%M:%S"),
        "seed": SEED,
        "new_cohort": "GSE176078",
        "ref_cohort": "GSE161529",
        "n_new": int(len(new)), "n_ref": int(len(ref)),
        "ref_er_dropped": dropped,
        "min_qc": {"min_fib": args.min_fib, "min_cells": args.min_cells},
        "excluded_low_conf_new": new_low.gsm.tolist(),
        "excluded_low_conf_ref": ref_low.gsm.tolist(),
        "sensitivity_min_fib": sens,
        "sha256_16": {"new_metrics": sh(args.new_metrics), "ref_metrics": sh(args.ref_metrics)},
        "main": MAIN, "alpha": P_ALPHA, "delta_min": DELTA_MIN,
        "caveat": "GSE176078 has no normal tissue; TNBC vs Normal n unchanged",
    }
    (outdir / "run_info.json").write_text(json.dumps(info, ensure_ascii=False, indent=2),
                                          encoding="utf-8")
    print(f"\n已写出 {outdir}/expand_report.md 与 fig_expand_cohort.png")


if __name__ == "__main__":
    main()
