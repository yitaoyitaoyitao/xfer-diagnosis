#!/usr/bin/env python
"""
A-5 跑批 · 第 3 步：把逐供者表汇总成队列级口径。

为什么用"合并比"而不是"中位数"：
  - 合并比 sum(TP)/sum(called) 与 sum(TP)/sum(author) 是可加量的比值，等价于把整个队列当一个样本；
  - 中位数会被 called=0 的供者（precision 无定义）和极小样本拉偏；
  - 正文引用的 176078 / 198732 也是合并口径（0.628 / 0.928），保持可比。

同时输出错误分解：FP 与 FN 在总错误中的占比 —— 这才是 P3 要的"失效方向"。

用法：python a5_summarize.py --per-donor gate_per_donor.csv --outdir .
"""

import argparse
import csv
import json
import math
import statistics as st
from pathlib import Path

RULES = {
    "ruleA": "双轨·细胞级(argmax+0.05)",
    "ruleB": "双轨·簇级",
    "ruleC": "聚类后 bulk 相关",
    "markerCOL1A1": "单标记 COL1A1>=1",
    "markerPDGFRA": "单标记 PDGFRA>=1",
}


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-donor", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    rows = list(csv.DictReader(open(args.per_donor, encoding="utf-8-sig")))
    ok = [r for r in rows if r.get("status") == "ok"]
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    pooled, medians = [], []
    for ds in sorted({r["dataset"] for r in ok}):
        sub = [r for r in ok if r["dataset"] == ds]
        for key, name in RULES.items():
            # P1-3 修复（CODE_AUDIT）：分母只算「真正贡献了分子」的供者。
            # 原写法 author 取全部 ok 供者，而 tp 只取 tp/called 非空的供者，
            # 一旦某规则对部分供者返回空（ruleC skipped 等）即分子漏、分母全，
            # recall 与 ratio 系统性偏低。现在把 n_fib_author 挂在同一行记录上。
            pairs = [(num(r.get(f"{key}_tp")), num(r.get(f"{key}_called")),
                      int(r["n_fib_author"])) for r in sub]
            pairs = [(t, c, a) for t, c, a in pairs
                     if t is not None and c is not None]
            author = sum(a for _, _, a in pairs)
            if not pairs:
                pooled.append({"dataset": ds, "rule": key, "rule_name": name,
                               "n_donors": 0, "note": "该规则无可用供者"})
                continue
            tp = sum(t for t, _, _ in pairs)
            called = sum(c for _, c, _ in pairs)
            P = tp / called if called else None
            R = tp / author if author else None
            fp = called - tp
            fn = author - tp
            err = fp + fn
            pooled.append({
                "dataset": ds, "rule": key, "rule_name": name,
                "n_donors": len(pairs), "n_donors_ok": len(sub),
                "author_dropped": sum(int(r["n_fib_author"]) for r in sub) - author,
                "tp": tp, "called": called, "author": author,
                "precision_pooled": round(P, 4) if P is not None else "",
                "recall_pooled": round(R, 4) if R is not None else "",
                "ratio_pooled": round(called / author, 3) if author else "",
                "fp": fp, "fn": fn,
                "fp_share": round(fp / err, 4) if err else "",
                "fn_share": round(fn / err, 4) if err else "",
                "donors_called_zero": sum(1 for _, c, _ in pairs if c == 0),
            })
            # 中位数口径（仅作稳健性参考，不进正文）
            Ps = [num(r.get(f"{key}_precision")) for r in sub]
            Rs = [num(r.get(f"{key}_recall")) for r in sub]
            Qs = [num(r.get(f"{key}_ratio")) for r in sub]
            Ps = [x for x in Ps if x is not None]
            Rs = [x for x in Rs if x is not None]
            Qs = [x for x in Qs if x is not None]
            medians.append({
                "dataset": ds, "rule": key,
                "n_P": len(Ps), "P_median": round(st.median(Ps), 4) if Ps else "",
                "P_min": round(min(Ps), 4) if Ps else "",
                "P_max": round(max(Ps), 4) if Ps else "",
                "n_R": len(Rs), "R_median": round(st.median(Rs), 4) if Rs else "",
                "ratio_median": round(st.median(Qs), 3) if Qs else "",
            })

    def dump(name, data):
        if not data:
            return
        cols = []
        for r in data:
            for k in r:
                if k not in cols:
                    cols.append(k)
        with open(out / name, "w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(data)

    dump("summary_pooled.csv", pooled)
    dump("summary_medians.csv", medians)

    print(f"{'队列':<10}{'规则':<26}{'n':>3} {'P':>7}{'R':>7}{'ratio':>7}"
          f"{'FP占比':>8}{'FN占比':>8}")
    for r in pooled:
        if r.get("precision_pooled") == "" or r.get("precision_pooled") is None:
            print(f"{r['dataset']:<10}{r['rule_name']:<26}{r['n_donors']:>3}  —")
            continue
        print(f"{r['dataset']:<10}{r['rule_name']:<26}{r['n_donors']:>3} "
              f"{r['precision_pooled']:>7.3f}{r['recall_pooled']:>7.3f}"
              f"{r['ratio_pooled']:>7.2f}{r['fp_share']:>8.1%}{r['fn_share']:>8.1%}")
    print(f"\n写出 {out/'summary_pooled.csv'}、{out/'summary_medians.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
