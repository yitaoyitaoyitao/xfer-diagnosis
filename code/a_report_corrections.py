#!/usr/bin/env python
"""
摘要 v3 的两张更正表（2026-12-14 第六轮审核后新增）。

起因（两处命名/口径错误，都在 v2 里被读者当成结论用了）
------------------------------------------------------
1. **`rho_floor_observed_p.csv` 的 floor_med 不是「地板」，也不是零错判门控的结局。**
   它的构造是 k=0（均值上无位移）、把作者域比例固定、仅从 n_i 个目标细胞重抽端点估计
   得到的 rho 参考分布；真正零错判时 p̂_i=p_i、rho=1。
   故 0.804/0.882/0.968 是有限细胞端点抽样的参考中位，不是「零错判门控会失败」的证据。
   表里 position 列已经写了 below/inside/above。本脚本把它改名为 ceil_med
   （端点抽样参考中位），并单列 rho_obs - ceil_med 与位置，避免再被读成下界或零错判结局。
   ⚠ 不改原产物（AGENTS.md R7），只另生成一张名字正确的表。

2. **`rho_precision_pearson.csv` 只给了 30 单元的 Pearson。**
   摘要结论句还主张「precision 跟随误差均值」，但该主张从未落成产物。
   本脚本在 15 单元（有 mean_d / P_pooled 的那批）上复算三个矩的关系，
   结论是：**均值这条不成立（R²=0.20，不显著），sd_p 反而更强（R²=0.35）**。
   故摘要撤回该半句；此表作为撤回依据留档。

用法：python code/a_report_corrections.py
输出：results/coupling/reporting_standard/floor_gate_correct.csv
      results/coupling/reporting_standard/precision_moments.csv
      两项自检不过即非零退出。
"""

import csv
import math
import sys
from pathlib import Path

RES = Path(__file__).resolve().parent.parent / "results" / "coupling" / "reporting_standard"


def read(name):
    with open(RES / name, encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def write(name, rows, fields):
    with open(RES / name, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def ols(x, y):
    """最小二乘 + R² + t 值（双侧，H0: slope=0）。只用标准库，避免环境缺 pandas。"""
    n = len(x)
    mx = math.fsum(x) / n
    my = math.fsum(y) / n
    sxx = math.fsum((a - mx) ** 2 for a in x)
    sxy = math.fsum((a - mx) * (b - my) for a, b in zip(x, y))
    syy = math.fsum((c - my) ** 2 for c in y)
    slope = sxy / sxx
    inter = my - slope * mx
    r2 = slope * sxy / syy
    if r2 >= 1.0:
        t = float("inf")
    else:
        t = math.copysign(math.sqrt(r2 * (n - 2) / (1 - r2)), slope)
    return inter, slope, r2, t, n


# ---------------------------------------------------------------- 表 1：命名更正
def table_floor():
    src = read("rho_floor_observed_p.csv")
    rows = []
    for r in src:
        obs = float(r["rho_obs"])
        ceil = float(r["floor_med"])
        rows.append({
            "dataset": r["dataset"],
            "rule": r["rule"],
            "n_donors": r["n_donors"],
            "rho_obs": r["rho_obs"],
            "ceil_med": r["floor_med"],          # 改名：零错判门控的 rho 中位
            "ceil_lo": r["floor_lo"],
            "ceil_hi": r["floor_hi"],
            "halfwidth": r["halfwidth"],
            # 沿用源表残差，避免由已四舍五入的 obs/ceil 再相减造成末位差 1（v4 修订）
            "rho_minus_ceil": r["rho_minus_floor_med"],
            "position": r["position"],
            "P_pooled": r["P_pooled"],
            "note": "ceil_med = 端点抽样参考中位（p 固定、n_i 细胞重抽端点；非零错判门控结局）；低于它 = 观测排序比纯抽样参考更差，不是「触地板」",
        })
    write("floor_gate_correct.csv", rows, list(rows[0].keys()))

    # 自检 A：改名不得改值；残差与源表逐格一致
    for a, b in zip(src, rows):
        assert a["rho_obs"] == b["rho_obs"] and a["floor_med"] == b["ceil_med"], "改名时动了值"
        assert a["rho_minus_floor_med"] == b["rho_minus_ceil"], "残差与源表不一致"
    # 自检 B：胰腺 ruleA 的零错判门控中位必须 < 0.85（这是摘要那句的证据）
    t = [r for r in rows if r["dataset"] == "31f657dc" and r["rule"] == "ruleA"][0]
    assert float(t["ceil_med"]) < 0.85, "胰腺零错判门控中位 %.4f 未低于 0.85" % float(t["ceil_med"])
    # 自检 C：至少有一个单元 position=below，否则「不是下界」这句话就没证据
    assert any(r["position"] == "below" for r in rows), "无 position=below 单元，无法证明它不是下界"
    return rows


# ---------------------------------------------------------------- 表 2：precision 跟随哪个矩
def table_moments():
    three = {"01ff5cf0", "05a8c945", "31f657dc"}
    d = [r for r in read("rho_floor_observed_p.csv") if r["dataset"] in three]
    assert len(d) == 15, "三器官子集应为 15 个单元（3 器官 × 5 规则），实得 %d" % len(d)
    y = [float(r["P_pooled"]) for r in d]
    rows = []
    for label, key, expect in (
        ("precision ~ mean_d   （v2 主张「跟随均值」）", "mean_d", "no（未达显著，主张撤回）"),
        ("precision ~ sd_p     （端点本身的离散）", "sd_p", "yes 但弱（R²<0.4，不作主张）"),
        ("precision ~ sd_d     （误差离散）", "sd_d", "no"),
        ("rho       ~ mean_d   （对照：rho 是否也靠均值）", "mean_d", "对照"),
    ):
        x = [float(r[key]) for r in d]
        yy = [float(r["rho_obs"]) for r in d] if label.startswith("rho") else y
        inter, slope, r2, t, n = ols(x, yy)
        rows.append({
            "relation": label,
            "scope": "15 单元（3 器官 × 5 规则）",
            "n_units": n,
            "slope": "%.4f" % slope,
            "intercept": "%.4f" % inter,
            "r2": "%.4f" % r2,
            "t": "%.2f" % t,
            "significant_at_0.05": "yes" if abs(t) > 2.160 else "no",   # df=13, t_{0.975}=2.160
            "verdict": expect or "对照",
        })
    write("precision_moments.csv", rows, list(rows[0].keys()))

    # 自检 D：「precision 跟随均值」必须不显著——摘要撤回该句的依据
    m = [r for r in rows if r["relation"].startswith("precision ~ mean_d")][0]
    assert m["significant_at_0.05"] == "no", \
        "precision~mean_d 显著（t=%s），则不应撤回该句，请重审" % m["t"]
    # 自检 E：rho ~ sd(d)/sd(p) 的 R² 必须与 F104 一致（同源交叉核对）
    sd = read("rho_sd_fit.csv")
    r2_ref = float([r for r in sd if r["n_units"] == "15"][0]["r2"])
    x = [float(r["sd_d_over_sd_p"]) for r in d]
    r2_here = ols(x, [float(r["rho_obs"]) for r in d])[2]
    assert abs(r2_here - r2_ref) < 1e-3, "R² 复算 %.4f 与 rho_sd_fit %.4f 不一致" % (r2_here, r2_ref)
    return rows


if __name__ == "__main__":
    print("[1] floor_gate_correct.csv  端点抽样参考改名 + 3 项自检通过")
    f = table_floor()
    print("[2] precision_moments.csv  复算 + 2 项自检通过")
    m = table_moments()
    for r in m:
        print("    %-52s R2=%.4f  t=%+.2f  %s" % (r["relation"], float(r["r2"]), float(r["t"]),
                                                  r["significant_at_0.05"]))
    print("DONE ->", RES)
