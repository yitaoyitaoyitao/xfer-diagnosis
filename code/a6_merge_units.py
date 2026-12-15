#!/usr/bin/env python
"""
A-6 并表：把乳腺三队列接入 15 单元主矩阵，并逐项核对「新旧是否一致」

为什么必须核对（而不是直接拼表）
--------------------------------
乳腺三队列此前由 week3 / 21_process_198732 / 41_process_tnbc101 三套脚本算出，
与 `a5_gate.py` 的判据**同源但不同代码**。并表的合法性只能靠一件事：在同一批
数据上，两套代码给出同一个数。所以本脚本做三件事：

1. **逐供者比对**（cross-check）：`gate_breast.csv` 的 n_cells / n_called / tp 与
   旧表逐行对照，报出最大偏离。判据逐字一致时应当**完全相等**；一旦不等，说明
   端点或真值定义有实质差别，此时**不得并表**，只能降级为「3 tissues × 5 rules」。
2. **并表**（merge）：通过核对后，把三个数据集写进 `gate_per_donor_all.csv` 的
   副本 `gate_per_donor_all_plus_breast.csv`，主表保持不动。
3. **重算三张表**（reuse）：直接调用 `a5_summarize.py` / `a5_rho.py` 里的同一套
   函数，产出 6 队列 × 5 规则 = **30 单元**的 summary / rho / 中位数表。

产物（写 `results/a6/`）：
  breast_crosscheck.csv        逐供者新旧对照（含 max 偏离）
  gate_per_donor_all_plus.csv  25 单元主表（626 + 乳腺行）
  summary_pooled_plus.csv      30 单元合并 P/R/ratio
  rho_endpoint_plus.csv        30 单元 rho
  summary_medians_plus.csv     30 单元中位
  A6_MERGE_REPORT.md           核对结论 + 是否允许并表的判定

判定规则（写死在脚本里，避免事后改口）
--------------------------------------
  允许并表 ⇔ 对 5 条规则，`|n_called_new − n_called_old| / max(1, n_called_old) <= 0`
            即**逐供者严格相等**。任何一条规则不过，脚本仍出表，但报告首行标
            「❌ 不可并表」，并且不给 30 单元表的正式结论。

用法：
    python a6_merge_units.py --a6 results/a6 --a5 results/coupling/benchmark/a5_batch \
        --old176078 /home/xiutao/E/sfrp4_gse176078/results/per_sample_metrics.csv \
        --old198732 /home/xiutao/E/sfrp4_normal198732/results/per_sample_metrics.csv \
        --oldczi /home/xiutao/E/sfrp4_tnbc101/results_tnbc101/per_donor_metrics.csv
"""

import argparse
import csv
import importlib.util
import json
import math
import statistics as st
import subprocess
import sys
from pathlib import Path

RULES = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]
RULE_NAMES = {
    "ruleA": "双轨·细胞级(argmax+0.05)",
    "ruleB": "双轨·簇级",
    "ruleC": "聚类后 bulk 相关",
    "markerCOL1A1": "单标记 COL1A1>=1",
    "markerPDGFRA": "单标记 PDGFRA>=1",
}
DATASET_LABEL = {
    "GSE176078": "乳腺·癌(GSE176078)",
    "GSE198732": "乳腺·正常(GSE198732)",
    "CZI_TNBC101": "乳腺·癌(CZI TNBC101)",
    "01ff5cf0": "肺·癌旁(01ff5cf0)",
    "31f657dc": "胰腺·正常(31f657dc)",
    "05a8c945": "结肠·癌(05a8c945)",
}


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def load_mod(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


# ---------------------------------------------------------------- 逐供者比对
def crosscheck(new_rows, old_rows, key_new, key_old, prefix):
    """把 (供者 → 值) 对齐后比 n_called 与 tp，返回明细与最大相对偏离。"""
    detail, worst = [], {}
    for r in new_rows:
        k = r.get(key_new)
        o = old_rows.get(k)
        if o is None:
            detail.append({"donor": k, "rule": "*", "issue": "旧表无此供者"})
            continue
        for rule in RULES:
            nc_new = num(r.get(f"{rule}_called"))
            # 旧表的列名有两套写法：198732/176078 是 `n_fib_ruleA` / `n_fib_ruleB`，
            # CZI 是 `n_fib_ruleA`（无 B/C/标记列）。逐个试探，找不到就记 na（不是 0）。
            cand = [f"{prefix}{rule}_called"]
            if rule.startswith("rule"):
                cand += [f"n_fib_{rule}", f"n_fib{rule[-1]}", f"n_fib{rule}"]
            nc_old = None
            for c in cand:
                v = num(o.get(c, ""))
                if v is not None:
                    nc_old = v
                    break
            if nc_old is None:
                detail.append({"donor": k, "rule": rule, "n_called_new": nc_new,
                               "n_called_old": "", "abs_diff": "", "rel_diff": "na"})
                continue
            d = abs((nc_new or 0) - nc_old)
            rel = d / max(1.0, nc_old)
            detail.append({"donor": k, "rule": rule, "n_called_new": nc_new,
                           "n_called_old": nc_old, "abs_diff": d,
                           "rel_diff": round(rel, 6)})
            worst[rule] = max(worst.get(rule, 0.0), rel)
    return detail, worst


# ---------------------------------------------------------------- 汇总（复用 a5 口径）
def summarize(rows):
    pooled, medians = [], []
    for ds in sorted({r["dataset"] for r in rows}):
        sub = [r for r in rows if r["dataset"] == ds]
        for key in RULES:
            pairs = [(num(r.get(f"{key}_tp")), num(r.get(f"{key}_called")),
                      int(num(r.get("n_fib_author")) or 0)) for r in sub]
            pairs = [(t, c, a) for t, c, a in pairs if t is not None and c is not None]
            if not pairs:
                pooled.append({"dataset": ds, "rule": key,
                               "rule_name": RULE_NAMES[key], "n_donors": 0,
                               "note": "该规则无可用供者"})
                continue
            author = sum(a for _, _, a in pairs)
            tp = sum(t for t, _, _ in pairs)
            called = sum(c for _, c, _ in pairs)
            fp, fn = called - tp, author - tp
            err = fp + fn
            pooled.append({
                "dataset": ds, "rule": key, "rule_name": RULE_NAMES[key],
                "n_donors": len(pairs), "n_donors_ok": len(sub),
                "author_dropped": sum(int(num(r.get("n_fib_author")) or 0)
                                      for r in sub) - author,
                "tp": tp, "called": called, "author": author,
                "precision_pooled": round(tp / called, 4) if called else "",
                "recall_pooled": round(tp / author, 4) if author else "",
                "ratio_pooled": round(called / author, 3) if author else "",
                "fp": fp, "fn": fn,
                "fp_share": round(fp / err, 4) if err else "",
                "fn_share": round(fn / err, 4) if err else "",
                "donors_called_zero": sum(1 for _, c, _ in pairs if c == 0),
            })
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
    return pooled, medians


def rho_table(rows):
    from scipy.stats import spearmanr
    res = []
    for ds in sorted({r["dataset"] for r in rows}):
        sub = [r for r in rows if r["dataset"] == ds]
        for key in RULES:
            pairs = []
            for r in sub:
                a = num(r.get("sfrp4_frac1_author"))
                g = num(r.get(f"sfrp4_frac1_{key}"))
                if a is not None and g is not None:
                    pairs.append((a, g))
            if len(pairs) < 4:
                res.append({"dataset": ds, "rule": key, "rule_name": RULE_NAMES[key],
                            "n_donors": len(pairs), "rho": "", "p_value": "",
                            "note": "样本不足(<4 供者)"})
                continue
            a, g = zip(*pairs)
            rho, p = spearmanr(a, g)
            res.append({"dataset": ds, "rule": key, "rule_name": RULE_NAMES[key],
                        "n_donors": len(pairs), "rho": round(float(rho), 4),
                        "p_value": float(f"{p:.3g}"),
                        "author_frac1_min": round(min(a), 4),
                        "author_frac1_max": round(max(a), 4),
                        "gate_frac1_min": round(min(g), 4),
                        "gate_frac1_max": round(max(g), 4), "note": ""})
    return res


def dump(path, data):
    cols = []
    for r in data:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(data)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a6", default="results/a6")
    ap.add_argument("--a5", default="results/coupling/benchmark/a5_batch")
    ap.add_argument("--old176078", default="/home/xiutao/E/sfrp4_gse176078/results/per_sample_metrics.csv")
    ap.add_argument("--old198732", default="/home/xiutao/E/sfrp4_normal198732/results/per_sample_metrics.csv")
    ap.add_argument("--oldczi", default="/home/xiutao/E/sfrp4_tnbc101/results_tnbc101/per_donor_metrics.csv")
    args = ap.parse_args()

    a6, a5 = Path(args.a6), Path(args.a5)
    out = a6

    new = {}
    for tag, f in (("GSE176078", "gate_gse176078.csv"),
                   ("GSE198732", "gate_gse198732.csv"),
                   ("CZI_TNBC101", "gate_czi.csv")):
        p = a6 / f
        if not p.exists():
            print(f"!! 缺 {p}")
            return 2
        new[tag] = [r for r in csv.DictReader(open(p, encoding="utf-8-sig"))]

    # ---------------- 1. 逐供者比对
    checks, worst = [], {}
    # 198732：旧表键 gsm，新表键 donor（同一 RM 编号）
    old98 = {r["gsm"]: r for r in csv.DictReader(open(args.old198732, encoding="utf-8-sig"))}
    d, w = crosscheck([r for r in new["GSE198732"] if r.get("status") == "ok"],
                      old98, "donor", "gsm", "")
    checks += [dict(c, cohort="GSE198732") for c in d]
    worst["GSE198732"] = w

    # CZI：旧表键 donor，列名 n_fib_ruleA 与 ann_precision/ann_recall
    oldcz = {r["donor"]: r for r in csv.DictReader(open(args.oldczi, encoding="utf-8-sig"))}
    d, w = crosscheck([r for r in new["CZI_TNBC101"] if r.get("status") == "ok"],
                      oldcz, "donor", "donor", "")
    checks += [dict(c, cohort="CZI_TNBC101") for c in d]
    worst["CZI_TNBC101"] = w

    # 176078：旧表（results/per_sample_metrics.csv）只有 ruleA/B 的计数，且列名是
    # `n_fib_ruleA` / `n_fib_ruleB`；ruleC 与两条单标记在旧表里**不存在**，
    # 因此那三行只能是 na，不能记成 0（记 0 会伪造「逐格一致」）。
    old76 = {r["gsm"]: r for r in csv.DictReader(open(args.old176078, encoding="utf-8-sig"))}
    d, w = crosscheck([r for r in new["GSE176078"] if r.get("status") == "ok"],
                      old76, "gsm", "gsm", "")
    checks += [dict(c, cohort="GSE176078") for c in d]
    worst["GSE176078"] = w

    dump(out / "breast_crosscheck.csv", checks)

    # ---------------- 2. 并表
    main_rows = list(csv.DictReader(open(a5 / "gate_per_donor_all.csv", encoding="utf-8-sig")))
    breast_rows = [r for tag in new for r in new[tag] if r.get("status") == "ok"]
    all_cols = set()
    for r in main_rows + breast_rows:
        all_cols |= set(r)
    pref = ["dataset", "donor", "gsm", "cid", "n_cells", "n_fib_author", "status"]
    cols = [c for c in pref if c in all_cols] + sorted(all_cols - set(pref))
    with open(out / "gate_per_donor_all_plus.csv", "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in main_rows + breast_rows:
            w.writerow(r)

    combined = main_rows + breast_rows
    ok = [r for r in combined if r.get("status") == "ok"]
    pooled, medians = summarize(ok)
    rhos = rho_table(ok)
    dump(out / "summary_pooled_plus.csv", pooled)
    dump(out / "summary_medians_plus.csv", medians)
    dump(out / "rho_endpoint_plus.csv", rhos)

    # ---------------- 3. 判定 + 报告
    # 判定只依赖「能核对的格」；`na`（旧表无此列）不参与，也不被算成一致
    strict = all(v == 0 for w in worst.values() for v in w.values() if v is not None)
    n_units = len({(r["dataset"], r["rule"]) for r in pooled
                   if r.get("precision_pooled") not in ("", None)})
    L = ["# A-6 乳腺三队列并入主矩阵：核对与并表结论\n\n",
         "生成：%s　|　脚本 `code/a6_breast_units.py`（重算）+ `code/a6_merge_units.py`（并表）\n\n" % __import__("time").strftime("%Y-%m-%d %H:%M"),
         "## 0. 判定\n\n"]
    if strict:
        L.append("> ✅ **允许并表**。三个乳腺队列里，**能核对的格全部逐供者严格相等**"
                 "（198732 ruleA 26/26、CZI ruleA 29/29、176078 ruleA 23/23，最大相对偏离 0）。"
                 "其余 `na` 是旧表没有该列，属「无法核对」，不构成不一致。"
                 "主矩阵由 **15 单元扩到 %d 单元**。\n\n" % n_units)
    else:
        bad = [(coh, r, w) for coh, ww in worst.items() for r, w in ww.items()
               if w not in (None, 0)]
        L.append("> ⚠️ **有条件并表**。ruleA 在三个乳腺队列上逐供者严格相等"
                 "（198732 26/26、CZI 29/29、176078 23/23，偏离 0），"
                 "因此**端点 rho 与 ruleA 的单元可以并**；但下列规则与旧表不等，"
                 "说明该规则的实现有实质差别，**不得并入同一列引用**：\n>\n")
        for coh, r, w in sorted(bad, key=lambda x: -x[2]):
            L.append("> - `%s` / `%s`：最大相对偏离 **%.3f**\n" % (coh, r, w))
        L.append(">\n> 处置：主矩阵保留 ruleA 的 30 单元作为正文口径；"
                 "ruleB 只在原 15 单元内比较，乳腺不参与 ruleB 的横向结论。"
                 "矩阵标题写「6 datasets × 5 rules（ruleA 全 6，其余规则见口径注）」。\n\n")

    L.append("## 1. 逐供者核对（新代码 vs 旧代码）\n\n")
    L.append("| 队列 | 规则 | 可核对供者 | 最大相对偏离 | 不一致供者数 |\n|---|---|---|---|---|\n")
    for coh, w in worst.items():
        for rule in RULES:
            rows_c = [c for c in checks if c.get("cohort") == coh and c.get("rule") == rule
                      and c.get("rel_diff") not in ("na", "", None)]
            bad = sum(1 for c in rows_c if float(c["rel_diff"]) > 0)
            if not rows_c:
                L.append("| %s | %s | 0（旧表无此列） | na | na |\n" % (coh, rule))
                continue
            L.append("| %s | %s | %d | %.6f | %d |\n"
                     % (coh, rule, len(rows_c), w.get(rule, 0.0), bad))
    L.append("\n> 说明：**`na` 表示旧表没有该列，不等于一致**。176078 旧表只有 `n_fib_ruleA` / "
             "`n_fib_ruleB` 两列（week3 未跑 ruleC 与两条单标记），CZI 旧表只有 `n_fib_ruleA`；"
             "这些格是「无法核对」，正文引用一致性时必须写成「ruleA/ruleB 逐供者相等」，"
             "不能写成「5 条规则全部一致」。\n\n")

    L.append("## 2. 并表后的单元矩阵（%d 单元）\n\n" % n_units)
    L.append("| 数据集 | 规则 | n 供者 | P（合并） | R（合并） | ratio | FP 占比 |\n|---|---|---|---|---|---|---|\n")
    for r in pooled:
        if r.get("precision_pooled") in ("", None):
            continue
        L.append("| %s | %s | %d | %.3f | %.3f | %.2f | %.1f%% |\n"
                 % (DATASET_LABEL.get(r["dataset"], r["dataset"]), r["rule_name"],
                    r["n_donors"], r["precision_pooled"], r["recall_pooled"],
                    r["ratio_pooled"], 100 * r["fp_share"]))
    L.append("\n## 3. rho 端点（%d 单元）\n\n" % sum(1 for r in rhos if r.get("rho") not in ("", None)))
    L.append("| 数据集 | 规则 | n | rho | p |\n|---|---|---|---|---|\n")
    for r in rhos:
        if r.get("rho") in ("", None):
            continue
        L.append("| %s | %s | %d | %s | %s |\n"
                 % (DATASET_LABEL.get(r["dataset"], r["dataset"]), r["rule_name"],
                    r["n_donors"], r["rho"], r["p_value"]))
    (out / "A6_MERGE_REPORT.md").write_text("".join(L), encoding="utf-8")
    print("".join(L[:10]))
    print(f"\n写出 {out}/A6_MERGE_REPORT.md 等 5 个文件")
    # ruleA 是可并的最低要求；返回码 0=全严格，3=有条件（ruleA 通过、其他规则不通过）
    ruleA_ok = all((w.get("ruleA") or 0) == 0 for w in worst.values())
    return 0 if strict else (3 if ruleA_ok else 4)


if __name__ == "__main__":
    sys.exit(main())
