#!/usr/bin/env python
"""
A-5 · 第 5 步：污染项 q 的供者级估计，以及「rho 为什么动」的分解。

背景：A5_BATCH_REPORT §5.2 把「rho 时而跟随、时而不跟随」归因于「污染细胞的 SFRP4+ 率 q
的跨样本离散度」。这一步用实测数据把这个归因钉死或推翻。

四个量必须分清（混写会得到相反结论）：
  p       作者成纤维域内的 SFRP4+ 率（端点真值）
  q_all   作者全部非成纤维细胞的 SFRP4+ 率 —— 组织结构性，与门控规则无关
  q_fp    被该规则错判进来的细胞（called & ~author）的 SFRP4+ 率 —— 真正进入稀释式的 q
  p_tp    被正确调用的细胞内部的 SFRP4+ 率 —— TP 是作者域的有偏子集，低 recall 规则下 p_tp≠p
  w = tp/called，k = (called-tp)/author（污染比，负值 = 漏选）

恒等分解（每个组分都是实测的，不是反解，所以验算不是自证）：
  p̃ = w·p_tp + (1-w)·q_fp = p + w·(p_tp-p) + (1-w)·(q_fp-p)
                             └── 选择项 ──┘   └── 混入项 ──┘

秩保持的条件（Lemma 1 的正确落地）：
  p̃ 是 p 的仿射函数 ⇔ rho=1。两种充分情形：
  · k 跨样本恒定 → p̃=(p+kq)/(1+k) 仿射 → rho=1（与 q 是否离散无关）
  · q_i≡p_i（良性污染）→ p̃=p → rho=1（与 k 是否离散无关）
  所以「q 的跨供者离散度」既非充分也非必要条件；真正决定 rho 的是
  k 的离散度、q̄/p̄ 的比值，以及二者与 p 的耦合方向。

CODE_AUDIT 修复（2026-12-13）：
  P0-2  rho_both_const 是 p 的严格递增仿射 → 恒为 1，不是经验证据。
        已改名 rho_affine_check，只作实现核对，输出里死不进正文。
  P0-3  rho_if_q_eq_p ≡ rho_sel_only（p0b = w·p_tp+(1-w)·p = p+w(p_tp-p) 逐位相同）。
        已删列；需要该值请直接读 rho_sel_only。
  因此有信息的反事实只剩两条：rho_if_q_const（保留 k 的离散）与 rho_if_k_const（保留 q 的离散）。


用法：
  python a5_q.py --per-donor gate_per_donor.csv --outdir q_analysis [--n-rep 2000]
"""

import argparse
import csv
import math
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

TAGS = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]
NAMES = {"ruleA": "双轨·细胞级", "ruleB": "双轨·簇级", "ruleC": "聚类后 bulk 相关",
         "markerCOL1A1": "单标记 COL1A1", "markerPDGFRA": "单标记 PDGFRA"}
SEED = 0


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def sp(a, b):
    """Spearman；样本不足或某侧为常数时返回 (nan, nan)。"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) < 4 or len(np.unique(np.round(a, 12))) < 3 or len(np.unique(np.round(b, 12))) < 3:
        return float("nan"), float("nan")
    r, p = spearmanr(a, b)
    return float(r), float(p)


def cv(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if x.size < 2 or x.mean() == 0:
        return float("nan")
    return float(x.std(ddof=1) / x.mean())


def fmt(v, nd=4):
    return round(float(v), nd) if isinstance(v, (int, float, np.floating)) and math.isfinite(v) else ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-donor", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-rep", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()

    rows = [r for r in csv.DictReader(open(args.per_donor, encoding="utf-8-sig"))
            if r.get("status") == "ok"]
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    donor_rows, sum_rows, null_rows, resid_rows = [], [], [], []

    for ds in sorted({r["dataset"] for r in rows}):
        D = []
        for r in rows:
            if r["dataset"] != ds:
                continue
            rec = {"dataset": ds, "donor": r["donor"],
                   "n_cells": int(r["n_cells"]), "n_fib": int(r["n_fib_author"]),
                   "n_nonfib": int(r["n_nonfib_author"]),
                   "p": num(r["sfrp4_frac1_author"]), "q_all": num(r["sfrp4_frac1_nonfib"])}
            for t in TAGS:
                ptil = num(r.get(f"sfrp4_frac1_{t}"))
                if ptil is None:
                    continue
                called = num(r.get(f"{t}_called")) or 0.0
                nfp = num(r.get(f"n_fp_{t}")) or 0.0
                rec[f"{t}_called"] = called
                rec[f"{t}_nfp"] = nfp
                rec[f"{t}_w"] = (called - nfp) / called if called else None   # tp/called
                rec[f"{t}_k"] = num(r.get(f"k_{t}"))
                rec[f"{t}_q"] = num(r.get(f"q_fp_{t}"))
                rec[f"{t}_ptp"] = num(r.get(f"p_tp_{t}"))
                rec[f"{t}_ptil"] = ptil
                ptp, qq = rec[f"{t}_ptp"], rec[f"{t}_q"]
                if ptp is not None and qq is not None and called:
                    pred = ((called - nfp) * ptp + nfp * qq) / called
                    resid_rows.append({"dataset": ds, "donor": r["donor"], "rule": t,
                                       "called": called, "n_fp": nfp,
                                       "ptil_obs": ptil, "ptil_pred": round(pred, 6),
                                       "abs_err": round(abs(pred - ptil), 8)})
            D.append(rec)
        donor_rows.extend(D)

        for t in TAGS:
            dd = [x for x in D if f"{t}_ptil" in x]
            if len(dd) < 4:
                continue
            p = np.array([x["p"] for x in dd])
            nfib = np.array([x["n_fib"] for x in dd], float)
            ptil = np.array([x[f"{t}_ptil"] for x in dd])
            w = np.array([x[f"{t}_w"] for x in dd])
            k = np.array([x[f"{t}_k"] for x in dd])
            nfp = np.array([x[f"{t}_nfp"] for x in dd], float)
            called = np.array([x[f"{t}_called"] for x in dd], float)
            ptp = np.array([x[f"{t}_ptp"] if x[f"{t}_ptp"] is not None else x["p"] for x in dd])
            qv = np.array([x[f"{t}_q"] if x[f"{t}_q"] is not None else np.nan for x in dd])

            qbar = float(np.sum(np.where(np.isnan(qv), 0.0, qv) * nfp) / nfp.sum()) if nfp.sum() else float("nan")
            kbar = float(nfp.sum() / nfib.sum())
            wbar = float((called - nfp).sum() / called.sum())
            # 组织级 q（全部非成纤维），用于检验「错判细胞是否随机」：
            qall_pooled = float(np.sum([x["q_all"] * x["n_nonfib"] for x in dd]) /
                                np.sum([x["n_nonfib"] for x in dd]))
            qq = np.where(np.isnan(qv), 0.0, qv)     # 无 FP 的供者对混入项无贡献，记 0

            rho_obs, p_obs = sp(p, ptil)
            # CF0（代数核对，0 自由度）：k、q 同时取合并常数 → p̃=(p+k̄q̄)/(1+k̄)，
            # 是 p 的严格递增仿射；Spearman 在单调仿射下必为 1。此列不可能给出 1 以外的值
            # （CODE_AUDIT P0-2），保留只为核对实现，不作证据。
            p0 = (p + kbar * qbar) / (1 + kbar)
            rho_affine, _ = sp(p, p0)
            # CF0b 已删除（P0-3）：q_i≡p_i ⇒ p̃ = w·p_tp+(1-w)·p = p+w(p_tp-p)，与 CF3 同式。
            # CF1 令 q 恒定（保留 k 的跨供者离散）——若 rho 回到高位，则损伤来自 q 的离散
            ksafe = np.maximum(k, -0.95)
            p1 = p + ksafe * (qbar - p) / (1 + ksafe)
            rho_qconst, _ = sp(p, p1)
            # CF2 令 k 恒定（保留 q 的跨供者离散）——若 rho 回到高位，则损伤来自 k 的离散
            p2 = p + kbar * (qq - p) / (1 + kbar)
            rho_kconst, _ = sp(p, p2)
            # CF3 只留选择项（TP 组成）：p̃3 = p + w(p_tp-p)
            p3 = p + w * (ptp - p)
            rho_sel, _ = sp(p, p3)
            # CF4 只留混入项（不含 TP 组成）：p̃4 = p + (1-w)(q-p)
            p4 = p + (1 - w) * (qq - p)
            rho_mix, _ = sp(p, p4)

            sum_rows.append({
                "dataset": ds, "rule": t, "rule_name": NAMES[t], "n_donors": len(dd),
                "rho_obs": fmt(rho_obs), "rho_p": f"{p_obs:.3g}" if math.isfinite(p_obs) else "",
                "rho_affine_check": fmt(rho_affine),
                "rho_if_q_const": fmt(rho_qconst), "rho_if_k_const": fmt(rho_kconst),
                "rho_sel_only": fmt(rho_sel), "rho_mix_only": fmt(rho_mix),
                "note": ("rho_affine_check 为代数恒等（0 自由度，不作证据）；"
                         "q≡p 的反事实已删（与 rho_sel_only 同式）"),
                # 失真/信号比：d 的跨供者标准差 ÷ p 的跨供者标准差。
                # 纯描述量（由 p̃ 与 p 直接得到），不作为独立证据使用。
                "sd_d_over_sd_p": fmt(np.std(ptil - p, ddof=1) / p.std(ddof=1)) if p.std(ddof=1) > 0 else "",
                "p_mean": fmt(p.mean()), "p_sd": fmt(p.std(ddof=1)),
                "qbar_pooled": fmt(qbar, 5), "q_over_p": fmt(qbar / p.mean(), 4) if p.mean() > 0 else "",
                "q_all_pooled": fmt(qall_pooled, 5),
                "qbar_over_qall": fmt(qbar / qall_pooled, 1) if qall_pooled > 0 else "",
                "kbar_pooled": fmt(kbar), "k_sd": fmt(k.std(ddof=1)),
                "k_min": fmt(k.min()), "k_max": fmt(k.max()), "wbar": fmt(wbar),
                "q_mean_over_donors": fmt(np.nanmean(qv), 5),
                "q_sd_over_donors": fmt(np.nanstd(qv, ddof=1), 5),
                "q_cv_over_donors": fmt(cv(qv), 4),
                "corr_k_p": fmt(np.corrcoef(k, p)[0, 1], 3),
                "corr_k_nfib": fmt(np.corrcoef(k, nfib)[0, 1], 3),
                "p_min": fmt(p.min()), "p_max": fmt(p.max()),
                "ptil_min": fmt(ptil.min()), "ptil_max": fmt(ptil.max()),
            })

            # ---- 零模型：固定各供者细胞数与实测率，只让抽样随机 ----
            ntp = np.round(w * called)
            for scen, qsim in (("实测q", qq), ("良性q=p", p)):
                rs = []
                for _ in range(args.n_rep):
                    x_tp = rng.binomial(np.maximum(ntp, 0).astype(int), np.clip(ptp, 0, 1))
                    x_fp = rng.binomial(np.maximum(nfp, 0).astype(int), np.clip(qsim, 0, 1))
                    sim = (x_tp + x_fp) / np.maximum(ntp + nfp, 1)
                    r, _ = sp(p, sim)
                    if math.isfinite(r):
                        rs.append(r)
                null_rows.append({
                    "dataset": ds, "rule": t, "rule_name": NAMES[t], "scenario": scen,
                    "n_rep": len(rs),
                    "rho_mean": fmt(np.mean(rs) if rs else float("nan")),
                    "rho_sd": fmt(np.std(rs, ddof=1) if rs else float("nan")),
                    "rho_p025": fmt(np.percentile(rs, 2.5) if rs else float("nan")),
                    "rho_p975": fmt(np.percentile(rs, 97.5) if rs else float("nan")),
                    "rho_obs": fmt(rho_obs),
                })

    def dump(name, rows_, cols):
        p = out / name
        with open(p, "w", encoding="utf-8-sig", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
            wr.writeheader()
            for r in rows_:
                wr.writerow({k: ("" if isinstance(v, float) and not math.isfinite(v) else v)
                             for k, v in r.items()})
        print(f"写出 {p}（{len(rows_)} 行）")

    dump("q_donor_level.csv", donor_rows,
         ["dataset", "donor", "n_cells", "n_fib", "n_nonfib", "p", "q_all"] +
         [f"{t}_{s}" for t in TAGS for s in ("called", "w", "k", "q", "ptp", "ptil")])
    dump("q_rule_summary.csv", sum_rows,
         ["dataset", "rule", "rule_name", "n_donors", "rho_obs", "rho_p",
          "rho_affine_check", "rho_if_q_const", "rho_if_k_const", "rho_sel_only", "rho_mix_only", "sd_d_over_sd_p",
          "p_mean", "p_sd", "qbar_pooled", "q_over_p", "q_all_pooled", "qbar_over_qall",
          "kbar_pooled", "k_sd", "k_min", "k_max",
          "wbar", "q_mean_over_donors", "q_sd_over_donors", "q_cv_over_donors",
          "corr_k_p", "corr_k_nfib", "p_min", "p_max", "ptil_min", "ptil_max"])

    # ---------- 跨单元（数据集×规则）：哪个观测量能排序 rho？ ----------
    # n 很小（2 数据集 × 5 规则），只报排序相关，明确不做假设检验。
    cross = []
    cand = ["q_cv_over_donors", "q_over_p", "k_sd", "corr_k_p", "sd_d_over_sd_p"]
    if len(sum_rows) >= 4:
        for c in cand:
            xs, ys = [], []
            for r in sum_rows:
                x, y = num(r.get(c)), num(r.get("rho_obs"))
                if x is not None and y is not None:
                    xs.append(x)
                    ys.append(y)
            r_c, p_c = sp(xs, ys)
            cross.append({"n_cells": len(xs), "candidate": c,
                          "spearman_vs_rho": fmt(r_c, 3),
                          "p_value": f"{p_c:.3g}" if math.isfinite(p_c) else "",
                          "note": "描述性，n 个单元非独立，不作推断"})
    dump("q_crosscell.csv", cross, ["n_cells", "candidate", "spearman_vs_rho", "p_value", "note"])
    dump("q_null_rho.csv", null_rows,
         ["dataset", "rule", "rule_name", "scenario", "n_rep",
          "rho_mean", "rho_sd", "rho_p025", "rho_p975", "rho_obs"])
    dump("q_identity_residual.csv", resid_rows,
         ["dataset", "donor", "rule", "called", "n_fp", "ptil_obs", "ptil_pred", "abs_err"])

    print(f"\n恒等式残差 |p̃ - ((tp·p_tp+fp·q)/called)| 最大 "
          f"{max(r['abs_err'] for r in resid_rows):.2e}（{len(resid_rows)} 个供者×规则组合）")
    print(f"\n{'队列':<9}{'规则':<15}{'n':>3}{'rho':>7}{'仿射':>7}{'q恒':>7}{'k恒':>7}{'选择':>7}{'混入':>7}"
          f"{'q/p':>6}{'k_sd':>6}{'corr(k,p)':>9}")
    for r in sum_rows:
        print(f"{r['dataset']:<9}{r['rule_name']:<15}{r['n_donors']:>3}{str(r['rho_obs']):>7}"
              f"{str(r['rho_affine_check']):>7}{str(r['rho_if_q_const']):>7}{str(r['rho_if_k_const']):>7}"
              f"{str(r['rho_sel_only']):>7}"
              f"{str(r['rho_mix_only']):>7}{str(r['q_over_p']):>6}{str(r['k_sd']):>6}{str(r['corr_k_p']):>9}")
    print(f"\n{'队列':<9}{'规则':<15}{'q_fp(合并)':>10}{'q_all(合并)':>11}{'倍数':>8}")
    for r in sum_rows:
        print(f"{r['dataset']:<9}{r['rule_name']:<15}{str(r['qbar_pooled']):>10}"
              f"{str(r['q_all_pooled']):>11}{str(r['qbar_over_qall']):>8}")
    print(f"\n{'候选量':<22}{'n单元':>6}{'rho_s':>8}{'p':>9}")
    for r in cross:
        print(f"{r['candidate']:<22}{r['n_cells']:>6}{str(r['spearman_vs_rho']):>8}{str(r['p_value']):>9}")
    print(f"\n{'队列':<9}{'规则':<15}{'情景':<9}{'rho均值':>8}{'2.5%':>8}{'97.5%':>8}{'实测':>8}")
    for r in null_rows:
        print(f"{r['dataset']:<9}{r['rule_name']:<15}{r['scenario']:<9}{str(r['rho_mean']):>8}"
              f"{str(r['rho_p025']):>8}{str(r['rho_p975']):>8}{str(r['rho_obs']):>8}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
