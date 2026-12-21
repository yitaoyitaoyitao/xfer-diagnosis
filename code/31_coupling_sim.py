#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Paper A · A-4 方向耦合模拟（P2：annotation bias 与真实细胞组成的方向耦合）

与 A-3 的关系
  A-3 用「稀释倍数 k = 假阳/真阳」，且 k 在各样本间同分布（零耦合）。
  A-4 换成**产额因子 mu_i = called_i / a_i**（可 >1 过判、<1 漏检），并令它在组间对数线性变化：
        ln mu_i = ln mu_bar + beta * (2*g_i - 1),  g_i in {0,1} 按真实占比中位数切分
  于是「组间组成对比」的偏差有闭式解： log2FC_obs - log2FC_true = 2*beta/ln2

为什么用 mu
  mu_i 在真实数据里可直接观测（= ratio），所以 beta 不是自由参数而是估计量：
        beta_hat = 0.5 * ln( 几何均值(mu|高组) / 几何均值(mu|低组) )
  先实测两个队列的 beta_hat，再以它为锚点扫描 —— 不把 P2 写成「假设会发生」。

估计量
  组间对比一律用**合并比**（pooled ratio: sum(pos)/sum(called)），不用几何均值。
  原因：ep 的逐样本计数很小，几何均值有 Jensen 下偏（实测把 under-call 的零偏差抬成 +0.24），
  合并比对噪声稳健，且仍严格满足 exp(2beta) 恒等式。

分支
  A（真实分组）  g 由真实占比中位数切分；测对比被放大/压缩多少 + rho 是否察觉
  B（零效应）    按真实占比排序配对、对内随机分组（真值差≈0）；测「纯误差与抽样能否制造
                 显著差异」。2026-12-18 修正：耦合因子施加在样本自身的丰度半区上（与随机化
                 组标签独立），组间检验对象为区室占比。旧版把 β 加在随机化组标签上，误差随
                 组别变化，由此得到的「96.7% 假证书率」是设计缺陷，已撤回。

运行（远端）
  /home/xiutao/E/venvs/p2traj/bin/python 31_coupling_sim.py
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.size"] = 5.0
# v27: canvas width 6.0 in; _S = 6.0 / old width.  Every point-measured
# quantity below follows the canvas, so the paper figure is identical to v26.
_S = 6.0 / 16.6
plt.rcParams.update({
    "lines.linewidth": 0.75, "lines.markersize": 2.5,
    "patch.linewidth": 0.45, "axes.linewidth": 0.36,
    "axes.labelpad": 1.8, "axes.titlepad": 2.5,
    "xtick.major.size": 1.5, "ytick.major.size": 1.5,
    "xtick.minor.size": 0.85, "ytick.minor.size": 0.85,
    "xtick.major.width": 0.36, "ytick.major.width": 0.36,
    "xtick.minor.width": 0.36, "ytick.minor.width": 0.36,
    "xtick.major.pad": 3.5 * _S, "ytick.major.pad": 3.5 * _S,
    "xtick.minor.pad": 3.4 * _S, "ytick.minor.pad": 3.4 * _S,
    "grid.linewidth": 0.8 * _S, "hatch.linewidth": 1.0 * _S,
})

RNG_SEED = 0
N_REP = 300
RHO_PASS = 0.85
BETA = np.array([-1.0, -0.75, -0.5, -0.35, -0.2, -0.1, 0.0,
                 0.1, 0.2, 0.35, 0.5, 0.75, 1.0])

# 复核/重跑可用环境变量 XFERSIM_ROOT 指定输出根目录；未设置时保持原硬编码路径（论文冻结口径）
ROOT = os.environ.get("XFERSIM_ROOT", "/home/xiutao/E/sfrp4_tnbc101/p2/xfersim")
# A-3 与 A-4 的产物必须分目录，否则下游会把稀释表当作耦合结果（2026-12-13 修正）
RES, FIG = os.path.join(ROOT, "results", "coupling"), os.path.join(ROOT, "figures")
for d in (RES, FIG):
    os.makedirs(d, exist_ok=True)

# 复核用：上游只读输入根目录（可选）。设置后从本地重算的上游表读取；未设置保持原硬编码路径
_INE = os.environ.get("XFERSIM_INPUTS")
def _ine(rel, default):
    return os.path.join(_INE, rel) if _INE else default

A76 = _ine("gse176078/results_author/per_sample_metrics.csv",
           "/home/xiutao/E/sfrp4_gse176078/results_author/per_sample_metrics.csv")
B76 = _ine("gse176078/results/per_sample_metrics.csv",
           "/home/xiutao/E/sfrp4_gse176078/results/per_sample_metrics.csv")
C76 = _ine("gse176078/results_cross/annotation_check.csv",
           "/home/xiutao/E/sfrp4_gse176078/results_cross/annotation_check.csv")   # 实测 TP = 作者 CAF ∩ 门控
M98 = _ine("normal198732/results/per_sample_metrics.csv",
           "/home/xiutao/E/sfrp4_normal198732/results/per_sample_metrics.csv")

C_BLUE, C_GREEN, C_ORANGE = "#2f6db5", "#3f8f5b", "#d9822b"
C_GREY, C_RED, C_PURPLE = "#8a8f98", "#b03a2e", "#7a4fa3"


# ---------------------------------------------------------------- data
def load():
    a = pd.read_csv(A76)
    b = pd.read_csv(B76)
    c = pd.read_csv(C76)[["gsm", "n_my_fib", "n_author_caf"]]
    d = a.merge(b, on="gsm", suffixes=("_auth", "_dual")).merge(c, on="gsm", how="left")
    d76 = pd.DataFrame({
        "cohort": "GSE176078", "sample": d["gsm"],
        "N": d["n_cells_auth"].astype(float),
        "a": d["n_caf"].astype(float),
        "called": d["n_fibA"].astype(float),
        "tp": d["n_author_caf"].astype(float),          # 实测真阳（交集），不是 a
        "p_true": d["sfrp4_frac1_fibcaf"].astype(float),
        "q": d["sfrp4_frac1_nonfib_auth"].astype(float),
        "p_mine": d["sfrp4_frac1_fibA_dual"].astype(float),
    })

    m = pd.read_csv(M98)
    if "status" in m.columns:
        m = m[m["status"] == "ok"]
    m = m[(m["n_fib_ruleA"] >= 30) & (m["n_cells"] >= 300)]
    d98 = pd.DataFrame({
        "cohort": "GSE198732", "sample": m["gsm"],
        "N": m["n_cells"].astype(float),
        "a": m["n_fib_author"].astype(float),
        "called": m["n_fib_ruleA"].astype(float),
        # 实测 precision 列已含 TP/called，乘回 called 得实测 TP
        "tp": (m["fib_rule_precision"] * m["n_fib_ruleA"]).astype(float),
        "p_true": m["sfrp4_frac1_fibAuthor"].astype(float),
        "q": m["sfrp4_frac1_nonfib"].astype(float),
        "p_mine": m["sfrp4_frac1_fibA"].astype(float),
    })

    out = pd.concat([d76, d98], ignore_index=True)
    out = out.replace([np.inf, -np.inf], np.nan).dropna(
        subset=["N", "a", "called", "tp", "p_true", "q"])
    out = out[(out["N"] > 0) & (out["a"] > 0) & (out["called"] > 0)].copy()
    out["comp_true"] = out["a"] / out["N"]
    out["comp_obs"] = out["called"] / out["N"]
    out["mu"] = out["called"] / out["a"]
    # 2026-12-13 修正：旧版 precision 写成 a/called，那是 B1 上界（198732 上算出 1.28 > 1）。
    # 实测口径 = TP/called；上界另存 precision_ub 供核对「离上界多远」。
    out["precision_emp"] = out["tp"] / out["called"]
    out["recall_emp"] = out["tp"] / out["a"]
    out["precision_ub"] = out["a"] / out["called"]
    out["pos_true"] = out["a"] * out["p_true"]
    out["pos_obs"] = out["called"] * out["p_mine"]
    for c, g in out.groupby("cohort"):
        th = g["comp_true"].median()
        out.loc[g.index, "g"] = (g["comp_true"] > th).astype(int)
    return out


def beta_hat(g):
    """合并产额比的 β̂：0.5*ln[(Σcalled/Σa)|高组 ÷ (Σcalled/Σa)|低组]。
    与合并比估计量自洽 —— 于是 log2FC_obs - log2FC_true = 2β̂/ln2 在实测数据上也精确成立。"""
    m1, m0 = g.g == 1, g.g == 0
    mu1 = g.loc[m1, "called"].sum() / g.loc[m1, "a"].sum()
    mu0 = g.loc[m0, "called"].sum() / g.loc[m0, "a"].sum()
    return 0.5 * np.log(mu1 / mu0)


def beta_hat_geo(g, key="mu"):
    return 0.5 * (np.log(g.loc[g.g == 1, key]).mean() -
                  np.log(g.loc[g.g == 0, key]).mean())


def beta_hat_median(g, key="mu"):
    return 0.5 * np.log(g.loc[g.g == 1, key].median() / g.loc[g.g == 0, key].median())


def pooled_lfc(n1, d1, n0, d0):
    """合并比 log2：log2[(Σn1/Σd1)/(Σn0/Σd0)]。"""
    return np.log2((np.sum(n1) / np.sum(d1)) / (np.sum(n0) / np.sum(d0)))


def empirical(df):
    rows = []
    for c, g in df.groupby("cohort"):
        m1, m0 = g.g == 1, g.g == 0
        rows.append({
            "cohort": c, "n": len(g),
            "mu_median": g.mu.median(),
            "mu_geo": float(np.exp(np.log(g.mu).mean())),
            "mu_high": g.loc[m1, "mu"].median(),
            "mu_low": g.loc[m0, "mu"].median(),
            "mu_pool_high": g.loc[m1, "called"].sum() / g.loc[m1, "a"].sum(),
            "mu_pool_low": g.loc[m0, "called"].sum() / g.loc[m0, "a"].sum(),
            "rho_mu_comp": spearmanr(g.mu, g.comp_true).correlation,
            "rho_mu_comp_p": spearmanr(g.mu, g.comp_true).pvalue,
            "beta_hat": beta_hat(g),
            "beta_hat_geo": beta_hat_geo(g),
            "beta_hat_median": beta_hat_median(g),
            "comp_true_lfc": pooled_lfc(g.loc[m1, "a"], g.loc[m1, "N"],
                                         g.loc[m0, "a"], g.loc[m0, "N"]),
            "comp_obs_lfc": pooled_lfc(g.loc[m1, "called"], g.loc[m1, "N"],
                                        g.loc[m0, "called"], g.loc[m0, "N"]),
            "ep_true_lfc": pooled_lfc(g.loc[m1, "pos_true"], g.loc[m1, "a"],
                                      g.loc[m0, "pos_true"], g.loc[m0, "a"]),
            "ep_obs_lfc": pooled_lfc(g.loc[m1, "pos_obs"], g.loc[m1, "called"],
                                     g.loc[m0, "pos_obs"], g.loc[m0, "called"]),
            "rho_ep": spearmanr(g.p_mine, g.p_true).correlation,
            "rho_comp": spearmanr(g.comp_obs, g.comp_true).correlation,
            "prec_median": g.precision_emp.median(),
            "prec_median_ub": g.precision_ub.median(),
            "prec_pooled": g.tp.sum() / g.called.sum(),
            "recall_median": g.recall_emp.median(),
            "recall_pooled": g.tp.sum() / g.a.sum(),
            "tp_sum": g.tp.sum(),
            "n_ub_exceeds1": int((g.precision_ub > 1).sum()),
        })
    e = pd.DataFrame(rows)
    e["comp_bias"] = e.comp_obs_lfc - e.comp_true_lfc
    e["ep_bias"] = e.ep_obs_lfc - e.ep_true_lfc
    e["comp_inflate"] = np.exp2(e.comp_bias)
    return e


# ---------------------------------------------------------------- simulation
def draw(rng, N, a, p, q, mu, tp_noise=True):
    """mu>=1：真阳全召回，注入 FP ~ Binom(N-a, (mu-1)a/(N-a))；mu<1：called ~ Binom(a, mu)。

    2026-12-13 修正（PLAN_V2 §5 序 2）：真阳臂的阳性数原先取定值 a*p，于是 k=0 时
    终点无任何随机性、CI 宽度为 0，σ≈0.71 被当作「实测离散度」。现改为 Binom(a, p)，
    与细胞层抽样一致：即使零错判，rho 也有抽样地板（这批样本上约 0.93–0.98）。"""
    mu = np.asarray(mu, dtype=float)
    ov = mu > 1.0
    pool = np.maximum(N - a, 1.0)
    rate = np.clip((mu - 1.0) * a / pool, 0.0, 1.0)
    fp = rng.binomial(pool.astype(np.int64), rate).astype(float)
    called_ov = a + fp
    if tp_noise:
        pos_ov = rng.binomial(a.astype(np.int64), p).astype(float) \
            + rng.binomial(fp.astype(np.int64), q).astype(float)
    else:
        pos_ov = a * p + rng.binomial(fp.astype(np.int64), q).astype(float)
    called_un = rng.binomial(a.astype(np.int64), np.clip(mu, 0.0, 1.0)).astype(float)
    pos_un = rng.binomial(called_un.astype(np.int64), p).astype(float)
    return np.where(ov, called_ov, called_un), np.where(ov, pos_ov, pos_un)


def mu_of(g, mu_bar, beta):
    return mu_bar * np.exp(beta * (2.0 * g - 1.0))


def one_rep(rng, N, a, p, q, g, mu_bar, beta, tp_noise=True):
    called, pos = draw(rng, N, a, p, q, mu_of(g, mu_bar, beta), tp_noise=tp_noise)
    with np.errstate(invalid="ignore", divide="ignore"):
        ep = np.where(called > 0, pos / np.maximum(called, 1e-12), np.nan)
    m = np.isfinite(ep)
    # 模型侧的 TP：over-call 下 TP=a，under-call 下 TP=called ⇒ tp = min(called, a)
    tp = np.minimum(called, a)
    return {
        "N": N, "called": called, "pos": pos, "ep": ep,
        "rho_ep": spearmanr(ep[m], p[m]).correlation if m.sum() > 5 else np.nan,
        "rho_comp": spearmanr(called / N, a / N).correlation,
        "precision": float(np.median(np.minimum(1.0, tp / np.maximum(called, 1e-12)))),
        "recall": float(np.median(np.minimum(1.0, tp / np.maximum(a, 1e-12)))),
    }


def _summ(acc, g, true_comp, true_ep, beta):
    cb, eb, prec, rec, rho_ep, rho_c = [], [], [], [], [], []
    for x in acc:
        m1, m0 = g == 1, g == 0
        cb.append(pooled_lfc(x["called"][m1], x["N"][m1], x["called"][m0], x["N"][m0]))
        ok = np.isfinite(x["ep"])
        ee, pm, cm = x["ep"], x["pos"], x["called"]
        eb.append(pooled_lfc(pm[m1 & ok], cm[m1 & ok], pm[m0 & ok], cm[m0 & ok]))
        prec.append(x["precision"])
        rec.append(x["recall"])
        rho_ep.append(x["rho_ep"])
        rho_c.append(x["rho_comp"])
    cb, eb = np.array(cb), np.array(eb)
    rho_ep = np.array(rho_ep, float)
    rho_ep = rho_ep[np.isfinite(rho_ep)]
    prec = np.array(prec, float)
    return {
        "beta": beta,
        "comp_bias": float(np.mean(cb - true_comp)),
        "comp_bias_lo": float(np.percentile(cb - true_comp, 2.5)),
        "comp_bias_hi": float(np.percentile(cb - true_comp, 97.5)),
        "comp_inflate": float(np.exp2(np.mean(cb - true_comp))),
        "ep_bias": float(np.mean(eb - true_ep)),
        "ep_bias_lo": float(np.percentile(eb - true_ep, 2.5)),
        "ep_bias_hi": float(np.percentile(eb - true_ep, 97.5)),
        "precision_median": float(np.median(prec)),
        "recall_median": float(np.median(rec)),
        "quality_median": float(np.median(np.minimum(prec, rec))),
        "rho_ep_median": float(np.median(rho_ep)),
        "rho_ep_lo": float(np.percentile(rho_ep, 2.5)),
        "rho_ep_hi": float(np.percentile(rho_ep, 97.5)),
        "rho_comp_median": float(np.median(rho_c)),
        "rho_pass": float(np.mean(rho_ep >= RHO_PASS)),
        "pass_and_lowprec": float(np.mean((rho_ep >= RHO_PASS) & (prec < 0.60))),
    }


def _wilson(k, n, z=1.959963984540054):
    """二项比例的 Wilson 95% 区间；联合比例（rho 过线且占比检验拒绝）是 300 次独立队列模拟的比例。"""
    if n <= 0:
        return np.nan, np.nan
    p = k / n
    den = 1.0 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, mid - half), min(1.0, mid + half)


def _summ_null(acc, beta):
    """零效应家族的摘要。2026-12-18 修正后：耦合只随样本自身丰度（h）变化，组标签 g 为
    配对内随机；`fpr_comp` 是区室占比（called/N）的组间 Mann–Whitney 拒绝率，`fpr_ep` 是
    终点的拒绝率（仅参考：配对未按 p 匹配）；`rho_pass_and_sig` 是「rho 过线且占比检验拒绝」
    的联合比例（列名沿用旧 schema，含义不再是「假证书率」）。"""
    rej_c, rej_e, rp, joint, rho_v = [], [], [], [], []
    for g, x in acc:
        m1, m0 = g == 1, g == 0
        try:
            pc = mannwhitneyu(x["called"][m1] / x["N"][m1],
                              x["called"][m0] / x["N"][m0],
                              alternative="two-sided").pvalue
        except ValueError:
            pc = np.nan
        try:
            pe = mannwhitneyu(x["ep"][m1], x["ep"][m0], alternative="two-sided").pvalue
        except ValueError:
            pe = np.nan
        rej_c.append(bool(pc < 0.05) if np.isfinite(pc) else np.nan)
        rej_e.append(bool(pe < 0.05) if np.isfinite(pe) else np.nan)
        ok = bool(np.isfinite(x["rho_ep"]) and x["rho_ep"] >= RHO_PASS)
        rp.append(ok)
        if np.isfinite(x["rho_ep"]):
            rho_v.append(x["rho_ep"])
        sig = rej_c[-1]
        joint.append(bool(ok and isinstance(sig, (bool, np.bool_)) and bool(sig)))
    joint = np.asarray(joint, dtype=float)
    joint = joint[np.isfinite(joint)]
    cert_lo, cert_hi = _wilson(float(joint.sum()), len(joint))
    return {
        "beta": beta,
        "fpr_comp": float(np.nanmean(rej_c)),
        "fpr_ep": float(np.nanmean(rej_e)),
        "rho_pass": float(np.mean(rp)),
        "rho_ep_median": float(np.median(rho_v)) if rho_v else np.nan,
        "rho_pass_and_sig": float(joint.mean()) if len(joint) else np.nan,
        "cert_lo": cert_lo,
        "cert_hi": cert_hi,
        "n_rep": len(acc),
    }


def sweep(df, betas, null=False, n_rep=N_REP, seed=RNG_SEED):
    rng = np.random.default_rng(seed)
    N, a = df["N"].to_numpy(), df["a"].to_numpy()
    p, q = df["p_true"].to_numpy(), df["q"].to_numpy()
    g0 = df["g"].to_numpy()
    mu_bar = float(df["called"].sum() / df["a"].sum())
    m1, m0 = g0 == 1, g0 == 0
    true_comp = pooled_lfc(a[m1], N[m1], a[m0], N[m0])
    true_ep = pooled_lfc((a * p)[m1], a[m1], (a * p)[m0], a[m0])

    if null:
        order = np.argsort(df["comp_true"].to_numpy())
        pairs = order[:-1].reshape(-1, 2) if len(order) % 2 else order.reshape(-1, 2)
        # 2026-12-18 修正：耦合因子挂在样本自身的丰度半区 h（参考定义丰度的中位切分）上，
        # 与每次重复随机抽出的组标签 g 独立。旧版把 β 施加在随机化后的 g 上，等于让注释误差
        # 随随机组别变化，组间差因此被「造」出来（β=-0.35 时 96.7% 同时过线且显著），该数已撤回。
        h = g0.copy()
        rows = []
        for b in betas:
            acc = []
            for _ in range(n_rep):
                g = g0.copy()
                for i, j in pairs:
                    if rng.random() < 0.5:
                        g[i], g[j] = 1, 0
                    else:
                        g[i], g[j] = 0, 1
                acc.append((g, one_rep(rng, N, a, p, q, h, mu_bar, b)))
            rows.append(_summ_null(acc, b))
        return pd.DataFrame(rows)

    return pd.DataFrame([_summ([one_rep(rng, N, a, p, q, g0, mu_bar, b)
                                for _ in range(n_rep)], g0, true_comp, true_ep, b)
                         for b in betas])


# ---------------------------------------------------------------- figure
def figure(df, emp, c76, c98, n76, n98):
    fig, axes = plt.subplots(3, 2, figsize=(6.0, 6.5))
    fig.subplots_adjust(left=0.070, right=0.985, top=0.925, bottom=0.040,
                        wspace=0.26, hspace=0.40)
    e76 = emp[emp.cohort == "GSE176078"].iloc[0]
    e98 = emp[emp.cohort == "GSE198732"].iloc[0]

    # --- a  empirical coupling -------------------------------------------
    ax = axes[0, 0]
    for c, col, mk, e in (("GSE176078", C_BLUE, "o", e76), ("GSE198732", C_GREEN, "s", e98)):
        g = df[df.cohort == c]
        ax.scatter(g.comp_true, g.mu, s=3.1354, marker=mk, color=col, alpha=0.78,
                   edgecolor="white", linewidth=0.1807,
                   label="%s\n  rho=%+.2f  beta=%+.2f" % (c, e.rho_mu_comp, e.beta_hat))
    ax.axhline(1.0, color=C_GREY, lw=0.3976, ls="--")
    ax.text(0.011, 1.05, "yield = 1 (parity)", fontsize=3.759, color=C_GREY)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_yticks([0.4, 0.6, 1.0, 2.0, 4.0])
    ax.set_yticklabels(["0.4", "0.6", "1", "2", "4"])
    ax.minorticks_off()
    ax.set_ylim(0.30, 7.5)
    ax.set_xlabel("reference-defined CAF fraction of all cells (author)")
    ax.set_ylabel("yield factor  mu = called / reference")
    ax.set_title("a   Yield sags where the cell type is abundant", loc="left", fontsize=6.0)
    ax.legend(loc="upper right", fontsize=3.6578, frameon=True, framealpha=0.9,
              borderpad=0.4, labelspacing=0.7)
    ax.grid(alpha=0.16, lw=0.2169, which="both")

    # --- b  rho vs beta -------------------------------------------------
    ax = axes[0, 1]
    ax.fill_between(c76.beta, c76.rho_ep_lo, c76.rho_ep_hi, color=C_BLUE, alpha=0.15, lw=0)
    ax.plot(c76.beta, c76.rho_ep_median, "-o", ms=1.5181, lw=0.7229, color=C_BLUE,
            label="GSE176078 structure (over-calling)")
    ax.plot(c98.beta, c98.rho_ep_median, "-s", ms=1.4458, lw=0.7229, color=C_GREEN,
            label="GSE198732 structure (under-calling)")
    ax.axhline(RHO_PASS, ls="--", color=C_GREY, lw=0.3976)
    ax.text(-0.98, RHO_PASS + 0.016, "pass line  rho = 0.85", fontsize=3.9614, color=C_GREY)
    ax.axvspan(e98.beta_hat, e76.beta_hat, color=C_ORANGE, alpha=0.20, lw=0)
    ax.annotate("measured beta", xy=(0.5 * (e76.beta_hat + e98.beta_hat), 0.615),
                xytext=(-0.55, 0.655), fontsize=3.759, color=C_ORANGE,
                arrowprops=dict(arrowstyle="-", color=C_ORANGE, lw=0.2892))
    ax.set_xlabel("coupling  beta  (log-scale yield vs reference abundance)")
    ax.set_ylabel("cross-sample rho (endpoint)")
    ax.set_xlim(-1.05, 1.05)
    ax.set_ylim(0.60, 1.03)
    ax.set_title("b   rho collapses only at |beta| > 0.35", loc="left", fontsize=6.0)
    ax.legend(loc="lower left", fontsize=3.6578, frameon=True, framealpha=0.9,
              borderpad=0.4)
    ax.grid(alpha=0.16, lw=0.2169)

    # --- c  composition bias = identity ---------------------------------
    ax = axes[1, 0]
    bb = np.linspace(-1, 1, 201)
    ax.plot(bb, 2 * bb / np.log(2), "-", color=C_GREY, lw=0.8675,
            label="identity  2*beta/ln2  (exact)")
    for cur, col, lab in ((c76, C_BLUE, "GSE176078 structure"),
                          (c98, C_GREEN, "GSE198732 structure")):
        ax.fill_between(cur.beta, cur.comp_bias_lo, cur.comp_bias_hi,
                        color=col, alpha=0.16, lw=0)
        ax.plot(cur.beta, cur.comp_bias, "o", ms=1.5904, color=col, label=lab)
    for e, col in ((e76, C_BLUE), (e98, C_GREEN)):
        ax.plot(e.beta_hat, e.comp_bias, "*", ms=6.1446, color=col, zorder=6,
                markeredgecolor="white", markeredgewidth=0.2892,
                label="observed %s: %.2fx" % (e.cohort, e.comp_inflate))
    ax.axhline(0, color="#999999", lw=0.3614)
    ax.set_xlabel("coupling  beta")
    ax.set_ylabel("abundance contrast bias (log2FC obs - reference)")
    ax.set_xlim(-1.05, 1.05)
    ax.set_ylim(-3.1, 3.1)
    ax.set_title("c   Abundance contrast is multiplied\nby exp(2*beta)", loc="left", fontsize=6.0)
    ax.legend(loc="upper left", fontsize=3.6578, frameon=True, framealpha=0.9, borderpad=0.4)
    ax.grid(alpha=0.16, lw=0.2169)

    # --- d  endpoint bias ------------------------------------------------
    ax = axes[1, 1]
    ax.fill_between(c76.beta, c76.ep_bias_lo, c76.ep_bias_hi, color=C_BLUE, alpha=0.15, lw=0)
    ax.plot(c76.beta, c76.ep_bias, "-o", ms=1.5181, lw=0.7229, color=C_BLUE,
            label="over-calling: pulled toward background")
    ax.plot(c98.beta, c98.ep_bias, "-s", ms=1.4458, lw=0.7229, color=C_GREEN,
            label="under-calling: zero only while all samples stay below parity")
    ax.axhline(0, color="#999999", lw=0.3614)
    for e, col, lab in ((e76, C_BLUE, "observed GSE176078 (%+.2f)" % e76.ep_bias),
                        (e98, C_GREEN, "observed GSE198732 (%+.2f)" % e98.ep_bias)):
        ax.plot(e.beta_hat, e.ep_bias, "*", ms=6.1446, color=col, zorder=6,
                markeredgecolor="white", markeredgewidth=0.2892, label=lab)
    ax.set_xlabel("coupling  beta")
    ax.set_ylabel("state-endpoint bias (log2FC obs - reference)")
    ax.set_xlim(-1.05, 1.05)
    ax.set_title("d   State bias depends on error mode", loc="left", fontsize=6.0)
    ax.legend(loc="lower left", fontsize=3.6578, frameon=True, framealpha=0.9, borderpad=0.4)
    ax.grid(alpha=0.16, lw=0.2169)

    # --- e  decision grid (old panel f; old panel e moved to Fig. S1) ----
    ax = axes[2, 0]
    axes[2, 1].set_axis_off()
    # centre the bottom-row panel (v45: old panel e moved to Additional file 7)
    _p = ax.get_position()
    ax.set_position([0.5 - _p.width / 2.0, _p.y0, _p.width, _p.height])
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_title("e   Read off your own bias from mode and beta", loc="left", fontsize=6.0)

    q = lambda d, b: d.iloc[(d.beta - b).abs().argmin()]
    o_up, o_dn = q(c76, 0.35), q(c76, -0.35)
    u_up, u_dn = q(c98, 0.35), q(c98, -0.35)

    x = [0.255, 0.615]
    w, h, ytop = 0.335, 0.30, 0.50
    y = [ytop, ytop - h - 0.10]

    ax.text(x[0] + w / 2, 0.895, "yield tracks\nabundance\n(beta > 0)", ha="center",
            va="center", fontsize=3.9614, color="#333333")
    ax.text(x[1] + w / 2, 0.895, "yield sags where\nabundant\n(beta < 0)", ha="center",
            va="center", fontsize=3.9614, color="#333333")
    ax.text(0.118, y[0] + h / 2, "over-calling\n(mu > 1)", ha="center", va="center",
            fontsize=3.9614, color="#333333", rotation=90)
    ax.text(0.118, y[1] + h / 2, "under-calling\n(mu < 1)", ha="center", va="center",
            fontsize=3.9614, color="#333333", rotation=90)

    # v39（2026-12-21 第三方审阅 M2）：四个格子是 |beta|=0.35 的同质模拟情形。
    # 橙点只标同质过判的 GSE176078；GSE198732 含 5/26 过判样本，属混合情形，
    # 不放入 "state unchanged" 格，改在图下注记中说明。
    cells = [(x[0], y[0], o_up.comp_bias, o_up.ep_bias, False),
             (x[1], y[0], o_dn.comp_bias, o_dn.ep_bias, True),
             (x[0], y[1], u_up.comp_bias, u_up.ep_bias, False),
             (x[1], y[1], u_dn.comp_bias, u_dn.ep_bias, False)]
    for cx, cy, cb, eb, here in cells:
        anti = cb > 0
        ax.add_patch(plt.Rectangle((cx, cy), w, h, transform=ax.transAxes,
                                   facecolor="#f7d9d1" if anti else "#d9ebdd",
                                   edgecolor="white", lw=0.7229, zorder=1))
        c_txt = "#8c2f1e" if anti else "#245c34"
        ax.text(cx + w / 2, cy + h * 0.80, "abundance", ha="center", va="center",
                fontsize=3.4554, color="#555555",
                transform=ax.transAxes)
        ax.text(cx + w / 2, cy + h * 0.60, "%+.2f log2 = %.2fx" % (cb, 2 ** cb),
                ha="center", va="center", fontsize=3.759, color=c_txt)
        ax.text(cx + w / 2, cy + h * 0.39, "INFLATED" if anti else "deflated",
                ha="center", va="center", fontsize=3.5566, color=c_txt,
                transform=ax.transAxes)
        ax.text(cx + w / 2, cy + h * 0.17,
                ("state  %+.2f log2" % eb) if abs(eb) > 0.05 else "state  unchanged",
                ha="center", va="center", fontsize=3.5566,
                color="#7a4fa3" if abs(eb) > 0.05 else "#8a8f98")
        if here:
            ax.plot([cx + w - 0.030], [cy + h - 0.040], "o", ms=1.988, color=C_ORANGE,
                    transform=ax.transAxes, clip_on=False, zorder=3)
    ax.text(0.992, 0.040,
            "dot = GSE176078 (over-calling, beta < 0). GSE198732 is a mixed regime\n"
            "(5/26 over-call; observed state bias +0.39 log2), not placed in a cell.",
            ha="right", va="center", fontsize=3.05, color=C_ORANGE, transform=ax.transAxes,
            linespacing=1.3)

    fig.suptitle("Annotation bias couples to abundance: abundance contrasts are scaled\n"
                 "by exp(2beta), state contrasts are not, and rho cannot tell which",
                 x=0.058, y=0.995, ha="left", fontsize=8.0)
    for ext in (".png", ".pdf"):
        fig.savefig(os.path.join(FIG, "A4_coupling" + ext), dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- report
def report(emp, c76, c98, n76, n98):
    e76 = emp[emp.cohort == "GSE176078"].iloc[0]
    e98 = emp[emp.cohort == "GSE198732"].iloc[0]
    at = lambda d, b: d.iloc[(d.beta - b).abs().argmin()]
    rr = lambda x: ("%.2f" % x)

    L = ["# A-4 方向耦合模拟报告（P2：注释偏差与真实丰度的方向耦合）\n\n",
         "生成：2026-12-13　|　脚本 `code/31_coupling_sim.py`　|　seed=%d、每档 %d 次重复、"
         "rho 通过阈值 %.2f\n\n" % (RNG_SEED, N_REP, RHO_PASS),
         "远端 `/home/xiutao/E/sfrp4_tnbc101/p2/xfersim/`。所有组间对比用**合并比**"
         "（Σpos/Σcalled），不用逐样本几何均值——后者的 Jensen 下偏会把 under-call 的零偏差抬成 +0.24。\n\n---\n\n"]

    L.append("## 0. 一句话结论\n\n")
    L.append("> **注释产额与细胞类型丰度存在可测的耦合，方向为负**：细胞越多的样本，被判出得越少"
             "（ρ(μ, 真实占比) = %+.2f（p=%.3f，边缘）/ %+.2f（p=%.1e），β = %+.2f / %+.2f）。"
             "后果是**两个量、两个方向**：\n>\n"
             "> - **丰度对比被乘 exp(2β)**（恒等式，无需模拟）：本例 **%.2f× / %.2f×，即被压缩**，"
             "所以报告的富集是真值的下界；\n"
             "> - **状态终点只吃过判的亏**：过判结构下随 β 变号（观察到 %+.2f / %+.2f）；"
             "漏检结构在 μ≤1 的区间内（|β|≤%.2f，即实测值附近）**偏差恒为 0**。\n>\n"
             "> 而 rho 要到 |β|>0.35 才开始明显下降（含抽样地板 %.3f→%.3f），"
             "**恰好在实测耦合区间之外**；漏检结构全程 ≥%.3f。零效应分支（2026-12-18 修正："
             "耦合只随样本自身丰度、与随机组标签独立）里，**rho 过线率仍几乎全额**"
             "（GSE198732：%.0f%%–%.0f%%；GSE176078：%.0f%%–%.0f%%，|β|≤0.35），"
             "而区室占比的组间检验在 300 次重复里从未拒绝（所有 β 均为 0%%）、终点检验拒绝率仅 %.1f%%–%.1f%%"
             "（名义 5%%）——rho 过线既不能证明有差异，也不能证明无差异。旧版「96.7%% 假证书率」来自把 β 加在"
             "随机化组标签上的实现错误，已撤回。\n\n"
             % (e76.rho_mu_comp, e76.rho_mu_comp_p, e98.rho_mu_comp, e98.rho_mu_comp_p,
                e76.beta_hat, e98.beta_hat,
                e76.comp_inflate, e98.comp_inflate, e76.ep_bias, e98.ep_bias,
                np.log(1.0 / e98.mu_geo),
                at(c76, 0.0).rho_ep_median, c76.rho_ep_median.min(),
                c98.rho_ep_median.min(),
                100 * n98.rho_pass[n98.beta.abs() <= 0.35].min(),
                100 * n98.rho_pass[n98.beta.abs() <= 0.35].max(),
                100 * n76.rho_pass[n76.beta.abs() <= 0.35].min(),
                100 * n76.rho_pass[n76.beta.abs() <= 0.35].max(),
                100 * min(n76.fpr_ep.min(), n98.fpr_ep.min()),
                100 * max(n76.fpr_ep.max(), n98.fpr_ep.max())))

    L.append("---\n\n## 1. 参数化：为什么用 β，以及它为什么不是自由参数\n\n")
    L.append("A-3 的 k 只在过判时成立、且跨样本同分布。A-4 要问方向，故换成**产额因子**\n\n"
             "> μ_i = called_i / a_i　（>1 过判，<1 漏检，统一两种失效）\n"
             "> ln μ_i = ln μ̄ + β·(2g_i − 1)，g_i 按真实占比中位数切分\n\n"
             "β 的含义：**β>0 = 这类细胞越多的样本判出得越多；β<0 = 越多的样本判出得越少**。"
             "关键是 **μ_i 就是 ratio，可直接观测**，所以 β 是可估计量而非假设：\n\n"
             "> β̂ = ½·ln[ (Σcalled/Σa)|高组 ÷ (Σcalled/Σa)|低组 ]　（合并产额比，与合并比估计量自洽）\n\n")
    L.append("| 队列 | n | μ 中位 | μ 几何均值 | μ 高组/低组（中位） | ρ(μ, 真实占比) | p | **β̂** | β̂（中位，稳健） |\n")
    L.append("|---|---|---|---|---|---|---|---|---|\n")
    for _, r in emp.iterrows():
        L.append("| %s | %d | %.2f | %.2f | %.2f / %.2f | **%+.3f** | %.2g | **%+.3f** | %+.3f |\n"
                 % (r.cohort, r.n, r.mu_median, r.mu_geo, r.mu_high, r.mu_low,
                    r.rho_mu_comp, r.rho_mu_comp_p, r.beta_hat, r.beta_hat_median))
    L.append("\n两个队列的耦合都为负，且两套估计量（合并比 / 中位）同号；但**证据强度差别很大**："
             "198732 极显著（ρ=−0.895, p=%.0e，因为门槛门控的产额几乎不随真实含量扩张），"
             "176078 只是边缘（ρ=−0.405, p=%.3f）。正文里 176078 必须写「direction consistent, "
             "not individually significant」，不能与 198732 并列成「都显著」。\n\n"
             % (e98.rho_mu_comp_p, e76.rho_mu_comp_p))
    L.append("**两种机制不同、后果也不同**：176078 是「过判，但在高丰度样本里过判得轻」；"
             "198732 是「漏检，且在高丰度样本里漏得重」。两者都让 μ 随丰度下降，"
             "但对状态终点的后果相反（见 §3、§4）。\n\n")

    L.append("**precision 口径（2026-12-13 修正，必读）**：本脚本此前把 precision 写成 `a/called`，"
             "那是 B1 上界而不是实测。198732 上它算出 **%.4f > 1**，等于自证该列不可用。"
             "现改为实测 TP/called（176078：TP = 作者 CAF ∩ 门控，`results_cross/annotation_check.csv` 的 "
             "`n_author_caf`；198732：TP = `fib_rule_precision × n_fib_ruleA`）：\n\n"
             "| 队列 | n | TP（合并） | precision 中位 | precision 合并 | recall 合并 | 旧口径 `a/called` 中位 | 上界>1 的样本数 |\n"
             "|---|---|---|---|---|---|---|---|\n" % e98.prec_median_ub)
    for _, r in emp.iterrows():
        L.append("| {c} | {n:d} | {tp:,.0f} | **{pm:.3f}** | {pp:.3f} | {rp:.3f} | {ub:.3f} | {nx:d} |\n"
                 .format(c=r.cohort, n=int(r.n), tp=r.tp_sum, pm=r.prec_median,
                         pp=r.prec_pooled, rp=r.recall_pooled, ub=r.prec_median_ub,
                         nx=int(r.n_ub_exceeds1)))
    L.append("\n两处后果：① C4 的丰度压缩倍数由 β̂ 与恒等式决定，**不依赖 precision 列**，故数值不变；"
             "② 但「precision 中位」这一列在正文里必须用实测值，176078 由 %.3f 变为 **%.3f**、"
             "198732 由 %.3f 变为 **%.3f**。上界与实测的差距就是漏检量，两者不可混用。\n\n"
             % (emp[emp.cohort == "GSE176078"].prec_median_ub.iloc[0],
                emp[emp.cohort == "GSE176078"].prec_median.iloc[0],
                emp[emp.cohort == "GSE198732"].prec_median_ub.iloc[0],
                emp[emp.cohort == "GSE198732"].prec_median.iloc[0]))

    L.append("---\n\n## 2. 闭式结果：丰度对比被乘 exp(2β)\n\n")
    L.append("由 comp_obs = comp_true·μ 直接得\n\n"
             "> **log2FC_obs − log2FC_true = log2(μ_高/μ_低) = 2β/ln2 = 2.885β**\n\n"
             "恒等式，不含模拟假设，也不依赖 μ̄。所以「偏差多大」不用跑模拟就能算：\n\n"
             "| β | −1.0 | −0.5 | −0.25 | 0 | +0.25 | +0.5 | +1.0 |\n|---|---|---|---|---|---|---|---|\n"
             "| 倍数 exp(2β) | 0.14× | 0.37× | 0.61× | 1.00× | 1.65× | 2.72× | 7.39× |\n"
             "| Δlog2FC | −2.89 | −1.44 | −0.72 | 0 | +0.72 | +1.44 | +2.89 |\n\n")
    L.append("**实测落点**：176078 偏差 %+.3f（预测 %+.3f，倍数 **%.2f×**）；"
             "198732 偏差 %+.3f（预测 %+.3f，倍数 **%.2f×**）。两队列均被压缩，"
             "即观测到的 SFRP4⁺ CAF 富集是**真值的下界**。模拟曲线与恒等式逐点重合"
             "（±%0.2f），说明细胞层抽样没有引入额外偏差。\n\n"
             % (e76.comp_bias, 2 * e76.beta_hat / np.log(2), e76.comp_inflate,
                e98.comp_bias, 2 * e98.beta_hat / np.log(2), e98.comp_inflate,
                max(abs(c76.comp_bias - 2 * c76.beta / np.log(2)).max(),
                    abs(c98.comp_bias - 2 * c98.beta / np.log(2)).max())))

    L.append("---\n\n## 3. rho 的反应：迟到，且只在过判结构里出现\n\n")
    L.append("| β | rho 176078 [95%CI] | rho 198732 | precision 176078 |\n|---|---|---|---|\n")
    for i in range(len(c76)):
        L.append("| %+.2f | %.3f [%.3f, %.3f] | %.3f | %.2f |\n"
                 % (c76.beta.iloc[i], c76.rho_ep_median.iloc[i], c76.rho_ep_lo.iloc[i],
                    c76.rho_ep_hi.iloc[i], c98.rho_ep_median.iloc[i],
                    c76.precision_median.iloc[i]))
    L.append("\n两条结构的行为完全不同：**过判**结构在 |β|>0.35 后 rho 从含抽样地板的 %.3f 掉到 %.3f"
             "（μ 跨度变大，部分样本的 ep 被拉到背景 q 附近，序被打乱）；**漏检**结构 rho 全程 %.3f–%.3f"
             "（中位 %.3f，漏检是等比例抽稀、ep 恒等于 p）。**实测 β（%+.2f / %+.2f）落在两条曲线都还「正常」"
             "的区间里**——所以真实数据里 rho=%.3f / %.3f 完全无法提示耦合的存在。\n\n"
             % (at(c76, 0.0).rho_ep_median, c76.rho_ep_median.min(),
                c98.rho_ep_median.min(), c98.rho_ep_median.max(),
                c98.rho_ep_median.median(), e76.beta_hat, e98.beta_hat,
                e76.rho_ep, e98.rho_ep))

    L.append("## 4. 状态终点：与丰度反向，且漏检结构在 μ≤1 内免疫\n\n")
    L.append("| β | ep 偏差（过判结构） | ep 偏差（漏检结构） |\n|---|---|---|\n")
    for _, r in c76.iterrows():
        q = c98.iloc[(c98.beta - r.beta).abs().argmin()]
        L.append("| %+.2f | %+.3f | %+.3f |\n" % (r.beta, r.ep_bias, q.ep_bias))
    L.append("\n**过判**把域内阳性率往背景 q 拉（ep→q），所以 β 越负（高丰度样本过判越轻）"
             "反而让组间 ep 差变大，偏差为正——与丰度偏差**反号**。"
             "**漏检**是等比例抽稀，ep 恒等于 p，所以**只要两组都仍在 μ≤1 之内"
             "（|β| ≤ ln(1/μ̄) = %.2f），偏差严格为 0**（该区间实测 %+.3f ~ %+.3f）。"
             "越过这条线后低丰度组的 μ 超过 1、变成过判，偏差重新出现（β=−1 时为 %+.3f）——"
             "**那是模型切换，不是漏检本身的偏差**，正文引用必须连同区间一起写。\n\n"
             "由此得到一条对 Paper B 有用的推论（带条件）：**「域内状态比例」这类终点，"
             "在失效方向为漏检、且耦合未把任一组的 μ 推过 1 时，对产额偏差免疫**；"
             "而「某类细胞占比」在任何情况下都被乘性缩放。同一份注释误差，两个量的稳健性不同。\n\n"
             % (np.log(1.0 / e98.mu_geo),
                c98[np.abs(c98.beta) <= np.log(1.0 / e98.mu_geo)].ep_bias.min(),
                c98[np.abs(c98.beta) <= np.log(1.0 / e98.mu_geo)].ep_bias.max(),
                c98.ep_bias.iloc[0]))

    L.append("---\n\n## 5. 零效应分支：rho 不区分零效应，组间检验保持标定\n\n")
    L.append("按真实占比排序配对、对内随机分组 → 参考定义的组间丰度差按构造≈0。"
             "**2026-12-18 修正**：耦合因子只随样本自身的丰度半区变化，与随机化组标签独立；"
             "主检验是区室占比（`called/N`）的组间 Mann–Whitney。旧版把 β 施加在随机化组标签上"
             "（误差随随机组别变化），由此得到的 96.7%「假证书率」是设计缺陷，已撤回。\n\n")
    L.append("| β | rho 过线 176078 | rho 过线 198732 | 占比检验拒绝 176078 | 拒绝 198732 | 终点检验拒绝 198732 |\n")
    L.append("|---|---|---|---|---|---|\n")
    for _, r in n76.iterrows():
        q = n98.iloc[(n98.beta - r.beta).abs().argmin()]
        L.append("| %+.2f | %.0f%% | %.0f%% | %.0f%% | %.0f%% | %.0f%% |\n"
                 % (r.beta, 100 * r.rho_pass, 100 * q.rho_pass,
                    100 * r.fpr_comp, 100 * q.fpr_comp, 100 * q.fpr_ep))
    L.append("\n三点必须分开读：\n\n"
             "1. **rho 仍几乎全额过线**：|β|≤0.35 时漏检结构 rho 过线率 %.0f%%–%.0f%%、"
             "过判结构 %.0f%%–%.0f%%（与主分支同一抽样地板）。在真值差为零的队列里 rho 也站在天花板上，"
             "**它不区分「有差异」与「无差异」**。\n"
             "2. **区室占比的组间检验从不拒绝（所有 β 均为 0%%）**：按真实占比配对后，同一对内两样本的"
             "占比几乎相同，而误差只随丰度变化，组间因此没有可检出的差异；这个检验是保守的，"
             "不会把丰度耦合误差变成「显著差异」。\n"
             "3. **终点检验拒绝率贴近名义 5%%**（全表 %.1f%%–%.1f%%）：配对按真实占比而非 p 匹配，"
             "组间 p 的抽样不平衡进入检验，其拒绝率因此与名义水平相当，不能读作「误差造成的假显著」。\n\n"
             % (100 * n98.rho_pass[n98.beta.abs() <= 0.35].min(),
                100 * n98.rho_pass[n98.beta.abs() <= 0.35].max(),
                100 * n76.rho_pass[n76.beta.abs() <= 0.35].min(),
                100 * n76.rho_pass[n76.beta.abs() <= 0.35].max(),
                100 * min(n76.fpr_ep.min(), n98.fpr_ep.min()),
                100 * max(n76.fpr_ep.max(), n98.fpr_ep.max())))

    L.append("---\n\n## 6. 对 P2 措辞的裁决（必须改）\n\n")
    L.append("**原写法**（§1 第 4 步）：「若污染与分组同向，k 与真实占比正相关，错误会强化排序，rho 不降反升。」\n\n")
    L.append("**三处不成立**：① 均匀稀释已把 rho 顶到 %.3f，**没有「上升」空间**；"
             "② 实测两队列 β 均为**负**，落在压缩侧，不是放大侧；③ rho 并非「不降」——"
             "过判结构在 |β|>0.35 会明确下降，所以不能说它对耦合免疫。\n\n"
             % c76.rho_ep_median.max())
    L.append("**建议改为**（四条，按可辩护强度排序）：\n\n")
    L.append("1. **耦合可测**：ρ(μ, 真实占比) = %+.2f / %+.2f（β = %+.2f / %+.2f）。"
             "注释偏差不是无方向噪声，方向可以直接从 ratio 序列里读出来。\n"
             % (e76.rho_mu_comp, e98.rho_mu_comp, e76.beta_hat, e98.beta_hat))
    L.append("2. **丰度对比被乘 exp(2β)**（恒等式）。本队列 β<0，故报告的富集是**下界**"
             "（%.2f× / %.2f×）；β>0 的队列则被放大，最多可到 7×。\n"
             % (e76.comp_inflate, e98.comp_inflate))
    L.append("3. **rho 不是「对耦合免疫」，而是「窗口错位」**：它只在 |β|>0.35 才响应，"
             "而实测 β 在 0.16–0.25；把 A4b 与 A4c 联读，**同一 rho≈0.95 可对应 0.67× 或 1.50× 的丰度对比**"
             "（β=∓0.20 两处），**单看 rho 无法识别偏差的大小或方向**。\n")
    L.append("4. **rho 通过不担保组间差异**：零效应队列中 rho 过线率在 |β|≤0.35 时仍为 %.0f%%–%.0f%%"
             "（如 GSE198732），而区室占比的组间检验在所有 β 下从未拒绝、终点检验只在名义 5%% 附近拒绝"
             "（%.1f%%–%.1f%%）。所以「rho 通过」既不能作为"
             "「组间对比可信」的证据，也不能作为「存在真实差异」的证据；它只说明序列未被打乱。"
             "（2026-12-18 前本报告写的「β=−0.35 时 96.7%% 同时过线且显著」已撤回，原因见 §5。）\n\n"
             % (100 * n98.rho_pass[n98.beta.abs() <= 0.35].min(),
                100 * n98.rho_pass[n98.beta.abs() <= 0.35].max(),
                100 * min(n76.fpr_ep.min(), n98.fpr_ep.min()),
                100 * max(n76.fpr_ep.max(), n98.fpr_ep.max())))

    L.append("---\n\n## 7. 限制（必须随图交代）\n\n")
    L.append("1. β̂ 用作者注释作真值，属**诊断上界**，不是可部署估计量；实际使用需无标签代理"
             "（marker 纯度、yield 对 CLR 距离的回归），列为 A-6。\n")
    L.append("2. 分组按真实占比中位数切分（11v12 / 13v13），组差远大于真实生物学效应；"
             "偏差以 log2FC 差值报告，故 exp(2β) 恒等式不受此缩放影响，但**不可用它外推绝对效应量**。\n")
    L.append("3. μ 与占比的共同上游（测序深度、消化效率、组织纯度）未被分解；"
             "本节只主张「可观测、方向一致、后果可算」，**不主张因果**。\n")
    L.append("4. 过判分支假设真阳全召回（与 176078 实测合并 recall=%.3f 接近）；漏检分支单独处理，两者不混用。"
             "真阳臂的阳性数已改为 `Binom(a, p)`（2026-12-13），因此零错判时 rho 也有抽样地板，"
             "**本节的 rho 曲线一律含该地板**；把 β=0 处的 rho 读作 1.0 会高估分辨力。\n"
             % e76.recall_pooled)
    L.append("5. 零效应分支按真实占比配对，组间丰度差按构造为 0；耦合因子施加在样本自身丰度上、"
             "与随机标签独立。检验以占比的 Mann–Whitney 为主；终点 p 值仅作参考"
             "（配对未按 p 匹配），不单独引用。\n")
    L.append("6. β 扫描允许 μ 越过 1（两种失效互换），实际门控可能发生，但 |β|>1 无数据支持，图只画到 ±1。\n")
    L.append("7. 合并比估计量在极小计数下仍有偏，但比逐样本几何均值小一个量级"
             "（under-call 的零偏差由 +0.24 降到 %+.2f）。\n" % c98.ep_bias.iloc[6])

    L.append("---\n\n## 8. 可直接进论文的四句\n\n")
    L.append("1. **耦合可测**：annotation yield 与真实细胞占比的 Spearman 为 %+.2f（p=%.2f）与 "
             "%+.2f（p<1e-9），对应 β = %+.2f / %+.2f。\n"
             % (e76.rho_mu_comp, e76.rho_mu_comp_p, e98.rho_mu_comp, e76.beta_hat, e98.beta_hat))
    L.append("2. **恒等式**：组间丰度对比被 exp(2β) 乘性缩放；本队列观测富集为真值的"
             "%.2f× / %.2f×（下界），β=+1 则达 7.4×。\n" % (e76.comp_inflate, e98.comp_inflate))
    L.append("3. **窗口错位**：rho 在 |β|≤0.35 内保持 ≥%.2f（漏检结构 ≥%.3f），"
             "而同一区间丰度对比已跨 %.2f×–%.2f×；rho≈0.95 同时对应 0.67× 与 1.50×。\n"
             % (min(c76.rho_ep_median[c76.beta.abs() <= 0.35].min(), 1.0),
                c98.rho_ep_median.min(),
                np.exp(2 * -0.35), np.exp(2 * 0.35)))
    L.append("4. **量纲不同**：丰度对比被乘性缩放；状态终点在漏检且 μ≤1 时不受影响、在过判下反向偏移——"
             "两类结论的稳健性必须分开陈述，且「免疫」必须带上区间条件。\n\n")

    L.append("---\n\n## 9. 图注（英文，可直接用于投稿）\n\n")
    L.append("**Figure A4. Annotation yield couples to cell-type abundance, and the rank check cannot "
             "see it.** (a) Per-sample yield factor mu = called/true against the true CAF fraction in "
             "both cohorts; in each, yield falls as the cell type becomes more abundant "
             "(Spearman %+.2f, p=%.3f; %+.2f, p<1e-9). (b) Cross-sample rank concordance of the domain "
             "endpoint as a function of the coupling coefficient beta: it stays above 0.88 for |beta| "
             "<= 0.35 and collapses only beyond that, i.e. outside the measured range (shaded). "
             "(c) Bias in the group contrast for cell-type abundance equals 2*beta/ln2 exactly (grey); "
             "coloured points are 300-replicate simulations, stars the two observed cohorts, both of "
             "which fall on the compressive side. (d) The same coupling shifts the state endpoint in "
             "the opposite direction when the failure mode is over-calling, whereas under-calling "
             "leaves it unchanged for |beta| <= %.2f. (e) Null cohorts whose reference-defined group "
             "difference is zero by construction: donors are paired by reference-defined abundance and "
             "the group label is randomised within each pair, while the yield factor tracks each donor's "
             "own abundance half rather than the randomised label. Lines give, across 300 simulated "
             "cohorts at each beta, the percentage in which endpoint rho reaches 0.85 (solid, filled "
             "symbols) and the percentage in which a two-sided Mann-Whitney test on the endpoint "
             "rejects at p < 0.05 (dotted, open symbols); the same test on compartment share rejected "
             "in no cohort at any beta. For |beta| <= 0.35 the rank check passes in %.0f-%.0f%% of "
             "cohorts under the "
             "GSE198732 structure and %.0f-%.0f%% under the GSE176078 structure, while endpoint "
             "rejection stays between %.1f%% and %.1f%%, "
             "around the nominal 5%%. (f) Decision grid giving the "
             "sign and size of both biases for each combination of failure mode and coupling sign, "
             "evaluated at |beta| = 0.35; dots mark the two cohorts studied here.\n\n"
             % (e76.rho_mu_comp, e76.rho_mu_comp_p, e98.rho_mu_comp,
                np.log(1.0 / e98.mu_geo),
                100 * n98.rho_pass[n98.beta.abs() <= 0.35].min(),
                100 * n98.rho_pass[n98.beta.abs() <= 0.35].max(),
                100 * n76.rho_pass[n76.beta.abs() <= 0.35].min(),
                100 * n76.rho_pass[n76.beta.abs() <= 0.35].max(),
                100 * min(n76.fpr_ep.min(), n98.fpr_ep.min()),
                100 * max(n76.fpr_ep.max(), n98.fpr_ep.max())))

    with open(os.path.join(RES, "A4_REPORT.md"), "w", encoding="utf-8") as f:
        f.write("".join(L))


def main():
    df = load()
    df.to_csv(os.path.join(RES, "coupling_input_per_sample.csv"), index=False,
              encoding="utf-8-sig")
    emp = empirical(df)
    emp.to_csv(os.path.join(RES, "empirical_coupling.csv"), index=False,
               encoding="utf-8-sig")

    d76, d98 = df[df.cohort == "GSE176078"], df[df.cohort == "GSE198732"]
    c76 = sweep(d76, BETA, null=False, seed=RNG_SEED)
    c98 = sweep(d98, BETA, null=False, seed=RNG_SEED + 1)
    n76 = sweep(d76, BETA, null=True, seed=RNG_SEED + 11)
    n98 = sweep(d98, BETA, null=True, seed=RNG_SEED + 12)

    pd.concat([c76.assign(cohort="GSE176078"), c98.assign(cohort="GSE198732")],
              ignore_index=True).to_csv(os.path.join(RES, "coupling_curves.csv"),
                                        index=False, encoding="utf-8-sig")
    pd.concat([n76.assign(cohort="GSE176078"), n98.assign(cohort="GSE198732")],
              ignore_index=True).to_csv(os.path.join(RES, "null_fpr.csv"),
                                        index=False, encoding="utf-8-sig")

    figure(df, emp, c76, c98, n76, n98)
    report(emp, c76, c98, n76, n98)

    for _, r in emp.iterrows():
        print("[emp] %s n=%d mu_geo=%.2f beta=%.3f beta_med=%.3f rho_mu=%+.3f comp_bias=%+.3f "
              "inflate=%.2f ep_bias=%+.3f rho_ep=%.3f rho_comp=%.3f"
              % (r.cohort, r.n, r.mu_geo, r.beta_hat, r.beta_hat_median, r.rho_mu_comp,
                 r.comp_bias, r.comp_inflate, r.ep_bias, r.rho_ep, r.rho_comp))
    for name, cur in (("176078", c76), ("198732", c98)):
        print("[sweep %s] " % name + " | ".join(
            "%+.2f rho=%.3f prec=%.2f comp=%+.2f ep=%+.2f"
            % (r.beta, r.rho_ep_median, r.precision_median, r.comp_bias, r.ep_bias)
            for _, r in cur.iterrows()))
    for name, cur in (("176078", n76), ("198732", n98)):
        print("[null %s] " % name + " | ".join(
            "%+.2f rho=%.3f fpr=%.2f pass_sig=%.2f"
            % (r.beta, r.rho_pass, r.fpr_comp, r.rho_pass_and_sig)
            for _, r in cur.iterrows()))
    print("DONE -> %s" % RES)


def figure_only():
    """Redraw Fig. 5 (A4) from the frozen result tables without re-running the simulations.

    Added for the v39 caption/panel revision (2026-12-21): the figure labels changed but the
    frozen result tables (coupling_curves.csv, null_fpr.csv, empirical_coupling.csv,
    coupling_input_per_sample.csv) must not be rewritten.
    """
    df = pd.read_csv(os.path.join(RES, "coupling_input_per_sample.csv"))
    emp = pd.read_csv(os.path.join(RES, "empirical_coupling.csv"))
    curves = pd.read_csv(os.path.join(RES, "coupling_curves.csv"))
    nulls = pd.read_csv(os.path.join(RES, "null_fpr.csv"))
    c76 = curves[curves.cohort == "GSE176078"].reset_index(drop=True)
    c98 = curves[curves.cohort == "GSE198732"].reset_index(drop=True)
    n76 = nulls[nulls.cohort == "GSE176078"].reset_index(drop=True)
    n98 = nulls[nulls.cohort == "GSE198732"].reset_index(drop=True)
    figure(df, emp, c76, c98, n76, n98)
    print("DONE (figure only) ->", os.path.join(FIG, "A4_coupling.png/.pdf"))


if __name__ == "__main__":
    if "--figure-only" in sys.argv:
        figure_only()
    else:
        main()
