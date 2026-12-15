# -*- coding: utf-8 -*-
"""单研究内的跨样本 rho —— 排除「多研究合并把端点铺宽、把 rho 抬高」这个混杂。

为什么必须做：
  结肠 05a8c945 的 285 个合格样本来自 29 个研究，作者注释各自独立。
  合并算 rho 时，p 的铺开程度远大于单研究（0.000–0.705 vs 单研究内 0.0x–0.3x），
  而 p 越宽，任何单调畸变都越容易保住秩 —— rho 会被结构性抬高。
  在地板里用实测 p 已经控制了抽样噪声，但没有控制「研究间注释异质」。
  这里按研究切开，看 rho 是否仍高；若仍高，则「rho 易通过」不是合并假象。

输出：results/coupling/reporting_standard/rho_within_study.csv
"""
import argparse
import csv
import os
import re
import statistics as st

from scipy.stats import spearmanr

RULES = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]
MIN_N = 20          # 单研究至少多少个合格样本才纳入
MIN_DISTINCT = 3    # 作者域至少几个不同取值（否则 rho 无定义）


def num(x):
    try:
        v = float(x)
        return v if v == v and abs(v) != float("inf") else None
    except (TypeError, ValueError):
        return None


def study_of(donor):
    m = re.match(r"(.+?)\.", donor)
    return m.group(1) if m else donor


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-donor",
                    default="results/coupling/benchmark/a5_batch/gate_per_donor_all.csv")
    ap.add_argument("--dataset", default="05a8c945")
    ap.add_argument("--outdir", default="results/coupling/reporting_standard")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    rows = [r for r in csv.DictReader(open(a.per_donor, encoding="utf-8-sig"))
            if r.get("status") == "ok" and r["dataset"] == a.dataset]
    by_study = {}
    for r in rows:
        by_study.setdefault(study_of(r["donor"]), []).append(r)

    out = []
    for study in sorted(by_study):
        sub = by_study[study]
        if len(sub) < MIN_N:
            continue
        rec = {"dataset": a.dataset, "study": study, "n_samples": len(sub)}
        for rule in RULES:
            pairs = [(num(r.get("sfrp4_frac1_author")), num(r.get(f"sfrp4_frac1_{rule}")))
                     for r in sub]
            pairs = [(x, y) for x, y in pairs if x is not None and y is not None]
            if len(pairs) < 8 or len({x for x, _ in pairs}) < MIN_DISTINCT:
                rec[rule] = ""
                continue
            aa, gg = zip(*pairs)
            rec[rule] = round(float(spearmanr(aa, gg).statistic), 4)
        out.append(rec)

    p = os.path.join(a.outdir, "rho_within_study.csv")
    cols = ["dataset", "study", "n_samples"] + RULES
    with open(p, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(out)

    print(f"{'study':<34}{'n':>4}" + "".join(r.rjust(12) for r in RULES))
    for rec in out:
        line = f"{rec['study'][:34]:<34}{rec['n_samples']:>4}"
        for r in RULES:
            v = rec[r]
            line += f"{v:>12.3f}" if v != "" else f"{'-':>12}"
        print(line)
    print()
    for rule in RULES:
        vs = [rec[rule] for rec in out if rec[rule] != ""]
        if vs:
            print(f"{rule:<14} 中位 {st.median(vs):.3f}  范围 {min(vs):.3f}–{max(vs):.3f}"
                  f"  ≥0.85 占 {100 * sum(1 for v in vs if v >= 0.85) / len(vs):.0f}%  (n={len(vs)})")
    print(f"\n写出 {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
