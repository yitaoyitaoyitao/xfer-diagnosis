#!/usr/bin/env python
"""
A-7b 模型对比表：把胰腺 5 套 CellTypist 模型的敏感性结果折成一张表。

2026-12-16 新建（审计补丁）：原 `a7b_model_comparison.csv` 是由一次性命令行拼出来的，
无生成脚本、无法复算；且其中的 `own` 行把 J(A,C) 中位也算在「可配对供者子集」上，
与 `a7_summary.csv`（全部 ok 供者上有定义的行）口径不同（Fasolino 0.474 vs 0.438）。
本脚本统一口径：
  * J 中位：对 `n_ok` 个 ok 供者中 J 有定义的行取（双域皆空时 J 无定义）；
  * rho / pooled precision / recall：对 `n_pairs`（三套端点均有定义）取；
  * `common` 行：限定在五套模型都能配对的共同供者上（胰腺为 12 个），
    此时所有模型的 rho(A,B) 必须完全相同（同一 ruleA、同一供者集）——这是一个自检。
输出：results/a7_adult/a7b_model_comparison.csv
"""
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "a7_adult" / "a7b_model_comparison.csv"

MODELS = [
    ("Fetal_Human_Pancreas", "Fetal",
     "results/a7/celltypist_31f657dc.csv"),
    ("Adult_Human_Pancreas", "AdultCombined",
     "results/a7_adult/combined/celltypist_31f657dc.csv"),
    ("Adult_Pancreas_Fasolinoetal.2022", "AdultFasolino",
     "results/a7_adult/Fasolino/celltypist_31f657dc.csv"),
    ("Adult_Pancreas_Tostietal.2021", "AdultTosti",
     "results/a7_adult/Tosti/celltypist_31f657dc.csv"),
    ("Adult_Pancreas_Muraroetal.2016", "AdultMuraro",
     "results/a7_adult/Muraro/celltypist_31f657dc.csv"),
]


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def load(rel):
    rows = list(csv.DictReader(open(ROOT / rel, encoding="utf-8-sig")))
    return {r["donor"]: r for r in rows if r.get("status") == "ok"}


def rank(xs):
    idx = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(idx):
        j = i
        while j + 1 < len(idx) and xs[idx[j + 1]] == xs[idx[i]]:
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            r[idx[k]] = avg
        i = j + 1
    return r


def pear(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    nu = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = math.sqrt(sum((x - ma) ** 2 for x in a))
    db = math.sqrt(sum((y - mb) ** 2 for y in b))
    return nu / (da * db) if da and db else float("nan")


def spearman(a, b):
    return pear(rank(a), rank(b)) if len(a) >= 4 else float("nan")


def median(v):
    v = sorted(x for x in v if x is not None)
    if not v:
        return float("nan")
    m = len(v) // 2
    return v[m] if len(v) % 2 else (v[m - 1] + v[m]) / 2.0


def pair_donors(R):
    """三套端点均有定义的供者。"""
    out = []
    for d, r in R.items():
        a, b, c = (num(r.get("sfrp4_frac1_author")), num(r.get("sfrp4_frac1_ruleA")),
                   num(r.get("sfrp4_frac1_celltypist")))
        if a is not None and b is not None and c is not None:
            out.append(d)
    return out


def summarize_rows(R, donors):
    rows = [R[d] for d in donors]
    j = [num(r.get("jaccard_author_celltypist")) for r in rows]
    jd = [x for x in j if x is not None]
    pairs = [d for d in donors if d in set(pair_donors(R))]
    A = [num(R[d]["sfrp4_frac1_author"]) for d in pairs]
    B = [num(R[d]["sfrp4_frac1_ruleA"]) for d in pairs]
    C = [num(R[d]["sfrp4_frac1_celltypist"]) for d in pairs]
    nC = sum(num(r["n_fib_celltypist"]) or 0 for r in rows)
    nI = sum(num(r["n_inter_celltypist"]) or 0 for r in rows)
    nB = sum(num(r["n_fib_ruleA"]) or 0 for r in rows)
    nIB = sum(num(r["n_inter_ruleA"]) or 0 for r in rows)
    nA = sum(num(r["n_fib_author"]) or 0 for r in rows)
    return {
        "n_ok": len(rows), "n_j": len(jd), "n_pairs": len(pairs),
        "J_median": round(median(jd), 4),
        "rho_AB": round(spearman(A, B), 4),
        "rho_AC": round(spearman(A, C), 4),
        "rho_BC": round(spearman(B, C), 4),
        "precC": round(nI / nC, 4) if nC else "",
        "precB": round(nIB / nB, 4) if nB else "",
        "recallC": round(nI / nA, 4) if nA else "",
        "calledC": int(nC), "TP_C": int(nI), "author_fib": int(nA),
    }


def main():
    D = {key: load(rel) for _, key, rel in MODELS}
    common = sorted(set.intersection(*[set(pair_donors(R)) for R in D.values()]))

    out = []
    for mname, key, rel in MODELS:
        R = D[key]
        own = summarize_rows(R, sorted(R))
        row = {"model": mname, "key": key, "set": "own",
               "n_donors_total": len(R), **own}
        out.append(row)
    for mname, key, rel in MODELS:
        R = D[key]
        cm = summarize_rows(R, common)
        out.append({"model": mname, "key": key, "set": "common",
                    "n_donors_total": len(R), **cm})

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    # 自检：共同供者集上，五套模型的 rho(A,B) 必须完全相同（同一 ruleA、同一批 12 供者）
    rab = {r["rho_AB"] for r in out if r["set"] == "common"}
    if len(rab) != 1:
        raise SystemExit(f"!! common 行 rho_AB 不一致：{rab}")

    print(f"common donors ({len(common)}): {', '.join(common)}")
    for r in out:
        print(f"{r['set']:6} {r['key']:14} n_ok={r['n_ok']:2d} n_j={r['n_j']:2d} n_pairs={r['n_pairs']:2d} "
              f"J={r['J_median']:.4f} rhoAB={r['rho_AB']:.4f} rhoAC={r['rho_AC']:.4f} "
              f"P_C={r['precC']} recallC={r['recallC']}")
    print(f"写出 {OUT}")


if __name__ == "__main__":
    main()
