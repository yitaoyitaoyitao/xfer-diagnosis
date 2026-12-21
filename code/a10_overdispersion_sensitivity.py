#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""端点抽样参考的过离散敏感性（P2-2，2026-12-17）。

§2.3 的端点抽样参考把每个供者的端点读成 `p̂_i ~ Binom(n_i, p_i)/n_i`：给定实测作者域
比例 `p_i` 与目标细胞数 `n_i`，只在有限细胞数上重抽。二项模型默认细胞在供者内相互
独立；真实组织里同一供者的细胞可能相关（供者内过离散）。本敏感性把二项换成
**beta-binomial**：

    θ_i ~ Beta(κ p_i, κ (1 − p_i)),  κ = (1 − ICC) / ICC
    p̂_i ~ Binom(n_i, θ_i) / n_i

ICC = 0 退化为原二项参考（ρ=0 行必须复现 F108/F110/F109/F101/F102 的冻结中位与半宽），
ICC > 0 时抽样分布围绕同一 p_i 额外变宽。ICC 网格 0 / 0.01 / 0.05 / 0.10，各 2,000 次
重抽、seed 0（与 `a_rho_floor_obs.py` 同口径：固定实测 p、同一 n、Spearman(p, p̂)）。

预期方向（写入 §2.3 边界）：ICC 越正中位 rho 越低、区间越宽；在常见供者数下抽样参考
本来就有中位低于 0.85 的问题，过离散只会加重，不会把阈值变成有分辨力的标准。本表是
**敏感性**，不估计 ICC 本身（逐细胞原料不在冻结产物里）。

输出：results/a10/overdispersion_sensitivity.csv（24 行 = 6 队列 × 4 ICC）。
用法：python code/a10_overdispersion_sensitivity.py
"""

import csv
from pathlib import Path

import numpy as np

RES = Path(__file__).resolve().parent.parent / "results"
OUT = RES / "a10"
SEED = 0
NREP = 2000
ICCS = (0.0, 0.01, 0.05, 0.10)
COHORTS = ("01ff5cf0", "05a8c945", "31f657dc", "CZI_TNBC101", "GSE176078", "GSE198732")


def num(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def rankdata(a):
    a = np.asarray(a, dtype=float)
    order = np.argsort(a, kind="mergesort")
    s = a[order]
    ranks = np.empty(len(a))
    i = 0
    while i < len(a):
        j = i
        while j + 1 < len(a) and s[j + 1] == s[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1
        i = j + 1
    return ranks


def spearman(x, y):
    return float(np.corrcoef(rankdata(x), rankdata(y))[0, 1])


def simulate(p, n, icc, seed=SEED, nrep=NREP):
    rng = np.random.default_rng(seed)
    p = np.asarray(p, dtype=float)
    n = np.rint(np.asarray(n, dtype=float)).astype(int)
    ok = np.isfinite(p) & (n >= 1)
    p, n = p[ok], n[ok]
    out = []
    for _ in range(nrep):
        if icc <= 0:
            ph = rng.binomial(n, p) / n
        else:
            kap = (1.0 - icc) / icc
            a = np.where(p > 0, p * kap, 1e-12)
            b = np.where(p < 1, (1.0 - p) * kap, 1e-12)
            th = np.clip(rng.beta(a, b), 1e-9, 1 - 1e-9)
            ph = rng.binomial(n, th) / n
        if np.all(ph == ph[0]):
            continue
        out.append(spearman(p, ph))
    out = np.array(out)
    lo, med, hi = np.percentile(out, [2.5, 50, 97.5])
    return float(lo), float(med), float(hi), float((hi - lo) / 2.0), int(len(out))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = [r for r in csv.DictReader(open(RES / "a6" / "gate_per_donor_all_plus.csv",
                                              encoding="utf-8-sig"))
            if r.get("status") == "ok"]
    out = []
    for ds in COHORTS:
        sub = [r for r in rows if r["dataset"] == ds]
        p = [num(r.get("sfrp4_frac1_author")) for r in sub]
        n = [num(r.get("n_fib_author")) for r in sub]
        for icc in ICCS:
            lo, med, hi, hw, nok = simulate(p, n, icc)
            out.append({
                "dataset": ds, "n_donors": len(sub), "icc": "%.2f" % icc,
                "rho_median": "%.4f" % med, "ci_lo": "%.4f" % lo, "ci_hi": "%.4f" % hi,
                "halfwidth": "%.4f" % hw, "n_rep_ok": nok,
            })
    # 自检 A：ICC=0 必须复现已冻结的二项参考（中位/半宽）
    fixed = {
        "01ff5cf0": (0.882, 0.114), "05a8c945": (0.968, 0.011), "31f657dc": (0.804, 0.279),
    }
    for r in out:
        if r["icc"] == "0.00" and r["dataset"] in fixed:
            m, hw = fixed[r["dataset"]]
            assert abs(float(r["rho_median"]) - m) < 1e-3, (r, m)
            assert abs(float(r["halfwidth"]) - hw) < 2e-3, (r, hw)
    # 自检 B：同一队列内 ICC 越大，中位不升、半宽不降
    for ds in COHORTS:
        rs = [r for r in out if r["dataset"] == ds]
        meds = [float(r["rho_median"]) for r in rs]
        hws = [float(r["halfwidth"]) for r in rs]
        assert meds == sorted(meds, reverse=True), (ds, meds)
        assert hws == sorted(hws), (ds, hws)
    # 自检 C：ICC=0.05 的胰腺/肺中位低于 0.85（结论方向不变）
    p05 = [r for r in out if r["icc"] == "0.05"]
    for ds in ("31f657dc", "01ff5cf0"):
        v = [r for r in p05 if r["dataset"] == ds][0]
        assert float(v["rho_median"]) < 0.85, v
    with open(OUT / "overdispersion_sensitivity.csv", "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print("[a10] overdispersion_sensitivity.csv  %d 行（6 队列 × %d ICC；3 项自检通过）"
          % (len(out), len(ICCS)))
    for r in out:
        print("      %-10s ICC=%s  med=%s  half=%s  [%s, %s]"
              % (r["dataset"], r["icc"], r["rho_median"], r["halfwidth"], r["ci_lo"], r["ci_hi"]))


if __name__ == "__main__":
    main()
