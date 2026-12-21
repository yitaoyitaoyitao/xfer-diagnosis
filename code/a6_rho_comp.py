#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
A-6 补：30 单元的双 rho 口径（endpoint 与 compartment share 并列）

背景
----
§2.3 / Table 2 原先只在两个 GEO 乳腺队列上并列两个 rho 定义；其余四个队列
（01ff5cf0 肺、05a8c945 结肠、31f657dc 胰腺、CZI_TNBC101 乳腺）与 30 单元矩阵
只有 endpoint 口径。本脚本只读 `results/a6/gate_per_donor_all_plus.csv`，
对 6 数据集 × 5 规则 = 30 单元补算 compartment-share rho，使两口径全矩阵并列。

口径（与 `30_dilution_sim.py` 的 real_points 完全一致）
------------------------------------------------------
  endpoint          = Spearman(sfrp4_frac1_<rule>, sfrp4_frac1_author)
  compartment share = Spearman(called / N, author / N)
其中 N = 该样本全部细胞数，called = `<rule>_called`，author = `n_fib_author`。
rho_endpoint 的供者集与 `a5_rho.py` / `rho_endpoint_plus.csv` 相同：status == ok 且两列 endpoint 均有定义；
rho_comp 的供者集是 status == ok 且 N>0、author>0 的全部保留供者（零调用供者 called=0，
called/N = 0 有定义，必须计入；2026-12-21 v43 修订，原实现误与 endpoint 取同一子集）；
逐单元断言 rho_endpoint 与 `rho_endpoint_plus.csv` 的 rho 一致（复算核对，不重跑上游）。

输出（results/a6/）
------------------
  rho_comp_plus.csv      30 行：dataset, rule, rule_name, n_donors, n_donors_comp,
                         rho_endpoint, rho_comp, pass_endpoint, pass_comp, flip
  rho_comp_summary.csv   1 行：rho_threshold, n_units, n_pass_endpoint, n_pass_comp,
                         n_flip_total, n_flip_ep_to_comp, n_flip_comp_to_ep

自检
----
  1) 30 单元键与 rho_endpoint_plus.csv 一一对应，n_donors 相同；
  2) 30 个 rho_endpoint 与 rho_endpoint_plus.csv 逐单元差 < 1e-4；
  3) GSE176078(ruleA) 的 compartment-share rho = 0.9101、GSE198732(ruleA) = 0.7484，
     与 `results/dilution/real_points.csv` 一致；
  4) 通过计数与逐单元判定一致。

用法：python code/a6_rho_comp.py
"""
import csv
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
A6 = os.path.join(RES, "a6")

RULES = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]
RHO_PASS = 0.85


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def _rank(v):
    """平均秩（ties 取平均），与 scipy.stats.spearmanr 的 rank 一致。"""
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r


def _pearson(x, y):
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    if sx == 0 or sy == 0:
        return float("nan")
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy)


def spearman(x, y):
    return _pearson(_rank(x), _rank(y))


def main():
    with open(os.path.join(A6, "gate_per_donor_all_plus.csv"), encoding="utf-8-sig") as fh:
        rows = [r for r in csv.DictReader(fh) if r.get("status") == "ok"]
    with open(os.path.join(A6, "rho_endpoint_plus.csv"), encoding="utf-8-sig") as fh:
        ref = {(r["dataset"], r["rule"]): r for r in csv.DictReader(fh)}
    assert len(ref) == 30, len(ref)

    out = []
    for (ds, rule), rr in ref.items():
        sub = [r for r in rows if r["dataset"] == ds]
        pairs, comp_pairs = [], []
        for r in sub:
            N = num(r.get("n_cells"))
            c = num(r.get(f"{rule}_called"))
            a = num(r.get("n_fib_author"))
            e_author = num(r.get("sfrp4_frac1_author"))
            e_rule = num(r.get(f"sfrp4_frac1_{rule}"))
            if None in (N, c, a):
                continue
            if N <= 0 or a <= 0:
                continue
            # 区室占比对零调用供者有定义（called/N = 0）：全部保留供者进入 rho_comp
            comp_pairs.append((c / N, a / N))
            if e_author is None or e_rule is None:
                continue
            # endpoint 对零调用供者无定义：与 rho_endpoint_plus 同一供者子集
            pairs.append((c / N, a / N, e_rule, e_author))
        assert len(pairs) == int(rr["n_donors"]), (ds, rule, len(pairs), rr["n_donors"])
        assert len(comp_pairs) >= len(pairs), (ds, rule, len(comp_pairs), len(pairs))
        if len(pairs) < 4:
            raise ValueError("单元供者不足：%s %s n=%d" % (ds, rule, len(pairs)))

        re = spearman([p[2] for p in pairs], [p[3] for p in pairs])
        rc = spearman([p[0] for p in comp_pairs], [p[1] for p in comp_pairs])
        assert abs(re - float(rr["rho"])) < 1e-4, (ds, rule, re, rr["rho"])
        pe = int(re >= RHO_PASS)
        pc = int(rc >= RHO_PASS)
        flip = ""
        if pe == 1 and pc == 0:
            flip = "endpoint_only"
        elif pe == 0 and pc == 1:
            flip = "comp_only"
        out.append({
            "dataset": ds, "rule": rule, "rule_name": rr["rule_name"],
            "n_donors": len(pairs), "n_donors_comp": len(comp_pairs),
            "rho_endpoint": round(re, 4), "rho_comp": round(rc, 4),
            "pass_endpoint": pe, "pass_comp": pc, "flip": flip,
        })

    assert len(out) == 30, len(out)
    # 与两个已发布值对表（real_points.csv）
    with open(os.path.join(RES, "dilution", "real_points.csv"), encoding="utf-8-sig") as fh:
        rp = {r["cohort"]: r for r in csv.DictReader(fh)}
    for ds in ("GSE176078", "GSE198732"):
        row = [r for r in out if r["dataset"] == ds and r["rule"] == "ruleA"][0]
        assert abs(row["rho_comp"] - float(rp[ds]["rho_comp"])) < 1e-4, (ds, row, rp[ds])
        assert abs(row["rho_endpoint"] - float(rp[ds]["rho_endpoint"])) < 1e-4, (ds, row, rp[ds])

    header = ["dataset", "rule", "rule_name", "n_donors", "n_donors_comp",
              "rho_endpoint", "rho_comp", "pass_endpoint", "pass_comp", "flip"]
    with open(os.path.join(A6, "rho_comp_plus.csv"), "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header)
        w.writeheader()
        w.writerows(out)

    summ = {
        "rho_threshold": RHO_PASS,
        "n_units": len(out),
        "n_pass_endpoint": sum(r["pass_endpoint"] for r in out),
        "n_pass_comp": sum(r["pass_comp"] for r in out),
        "n_flip_total": sum(1 for r in out if r["flip"] in ("endpoint_only", "comp_only")),
        "n_flip_ep_to_comp": sum(1 for r in out if r["flip"] == "endpoint_only"),
        "n_flip_comp_to_ep": sum(1 for r in out if r["flip"] == "comp_only"),
    }
    assert summ["n_flip_total"] == summ["n_flip_ep_to_comp"] + summ["n_flip_comp_to_ep"]
    assert summ["n_pass_endpoint"] == 20 and summ["n_pass_comp"] == 17, summ
    with open(os.path.join(A6, "rho_comp_summary.csv"), "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ.keys()))
        w.writeheader()
        w.writerow(summ)

    # 打印 ruleA 六队列
    print("rho_comp_plus.csv 已写出，30 单元：通过 endpoint=%d、comp=%d；flip=%d（ep->comp %d，comp->ep %d）"
          % (summ["n_pass_endpoint"], summ["n_pass_comp"], summ["n_flip_total"],
             summ["n_flip_ep_to_comp"], summ["n_flip_comp_to_ep"]))
    for r in out:
        if r["rule"] == "ruleA":
            print("  %-12s n=%-4d rho_endpoint=%.4f rho_comp=%.4f pass_ep=%d pass_comp=%d %s"
                  % (r["dataset"], r["n_donors"], r["rho_endpoint"], r["rho_comp"],
                     r["pass_endpoint"], r["pass_comp"], r["flip"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
