#!/usr/bin/env python
"""R2 的 `purity_out` 三口径标定：定义是否成立、阈值应设在哪。

问题：标准 A_REPORTING_STANDARD 里 R2 的字面定义是「判出细胞中表达 ≥1 个非目标谱系
marker 的比例」，阈值 0.15 由 `purity_out > 0.15 ⇒ precision < 0.85`（B3）解析推出。
这条推导依赖一个没写出来的前提：**踩中非目标 marker 的细胞必不是真目标细胞**。
若真成纤维本身因 ambient RNA 表达 PTPRC/EPCAM，该前提不成立，B3 就成了错的界。

判据（严格）：precision = tp/called = 1 − off_true，故
    B3（precision ≤ 1 − purity_out） ⟺  purity_out ≤ off_true
所以 **validity 的正确检验是 `purity_out ≤ off_true`**：指标必须**低估**污染才安全。
`purity_out > off_true` 意味着它把真目标细胞也算成污染 → 给出的上界比真 precision 还低，
会**假性取消**一个合格的迁移。

三个口径：
  pur1   COMPARTMENT 面板任一非目标 marker ≥1（标准字面定义）
  pur2   其中 ≥2 个（滤掉单基因 dropout/ambient）
  purInd AUDIT 独立面板 argmax(+0.05)，与门控面板零重叠

输出：results/coupling/r2_calib/{r2_donors,r2_units,r2_sweep,r2_floor,fp_composition}.csv

用法：
  python code/a_r2_calib.py --per-donor results/coupling/r2_calib/gate_lung_panc.csv
"""
import argparse
import csv
import math
import os
import statistics as st
from collections import defaultdict

import numpy as np
from scipy.stats import rankdata, spearmanr

RULES = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]
NAMES = {"ruleA": "双轨·细胞级", "ruleB": "双轨·簇级", "ruleC": "聚类后 bulk",
         "markerCOL1A1": "单标记 COL1A1", "markerPDGFRA": "单标记 PDGFRA"}
VARIANTS = [("pur1", "purity_out"), ("pur2", "purity_out2"), ("purInd", "purity_outInd")]
PREC_TARGET = 0.75          # 与哨兵 ratio∈[0.85,1.30] 的推导目标一致
ANALYTIC = {"pur1": 1 - PREC_TARGET, "pur2": 1 - PREC_TARGET, "purInd": 1 - PREC_TARGET}


def ff(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def auc(pos, neg):
    """秩基 AUC（Mann-Whitney），并列取平均秩。"""
    if not pos or not neg:
        return float("nan")
    y = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
    r = rankdata(np.r_[pos, neg])
    n1, n0 = len(pos), len(neg)
    return float((r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def load(paths):
    rows = []
    for p in paths:
        for r in csv.DictReader(open(p, encoding="utf-8-sig")):
            if r.get("status") != "ok":
                continue
            rows.append(r)
    return rows


def donor_level(rows):
    """展开成 (数据集, 供者, 规则) 一行，只保留三个口径都有的组合。"""
    out = []
    for r in rows:
        ds, dn = r["dataset"], r["donor"]
        for t in RULES:
            off = ff(r.get(f"off_true_{t}"))
            p = ff(r.get(f"{t}_precision"))
            if off is None or p is None:
                continue
            rec = {"dataset": ds, "donor": dn, "rule": t, "rule_name": NAMES[t],
                   "n_called": int(ff(r.get(f"n_called_{t}")) or 0),
                   "n_fib": int(ff(r.get("n_fib_author")) or 0),
                   "off_true": off, "precision": p,
                   "recall": ff(r.get(f"{t}_recall")), "ratio": ff(r.get(f"{t}_ratio"))}
            ok = True
            for key, col in VARIANTS:
                v = ff(r.get(f"{col}_{t}"))
                if v is None:
                    ok = False
                    break
                rec[key] = v
            if not ok:
                continue
            for c in ("immune", "endo", "epi", "other"):
                rec[f"fp_{c}"] = int(ff(r.get(f"fpcomp_{c}_{t}")) or 0)
            rec["fp_top"] = r.get(f"fp_toplabel_{t}", "")
            for key, _ in VARIANTS:
                rec[f"slack_{key}"] = round(rec["off_true"] - rec[key], 6)
                rec[f"valid_{key}"] = int(rec[key] <= rec["off_true"] + 1e-12)
            out.append(rec)
    return out


def unit_level(dl):
    units = defaultdict(list)
    for r in dl:
        units[(r["dataset"], r["rule"])].append(r)
    out = []
    for (ds, t), v in sorted(units.items(), key=lambda kv: (kv[0][0], RULES.index(kv[0][1]))):
        rec = {"dataset": ds, "rule": t, "rule_name": NAMES[t], "n_donors": len(v),
               "off_true_med": round(st.median([x["off_true"] for x in v]), 4),
               "precision_med": round(st.median([x["precision"] for x in v]), 4),
               "n_bad_prec": sum(1 for x in v if x["precision"] < PREC_TARGET)}
        for key, _ in VARIANTS:
            val = [x[key] for x in v]
            rec[f"{key}_med"] = round(st.median(val), 4)
            rec[f"{key}_viol"] = sum(1 for x in v if not x[f"valid_{key}"])
            rec[f"{key}_slack_med"] = round(st.median([x[f"slack_{key}"] for x in v]), 4)
            rho = spearmanr(val, [x["off_true"] for x in v])
            rec[f"{key}_rho_vs_off"] = round(float(rho.statistic), 3) if len(v) > 3 else ""
        out.append(rec)
    return out


def sweep(dl):
    """阈值扫描：t 以上判「不合格」。阳性 = precision < 0.75。"""
    out = []
    grid = [round(0.005 * i, 3) for i in range(0, 121)]
    pos_all = [x for x in dl if x["precision"] < PREC_TARGET]
    neg_all = [x for x in dl if x["precision"] >= PREC_TARGET]
    for key, _ in VARIANTS:
        for t in grid:
            tp = sum(1 for x in pos_all if x[key] > t)
            fp = sum(1 for x in neg_all if x[key] > t)
            tpr = tp / len(pos_all) if pos_all else float("nan")
            fpr = fp / len(neg_all) if neg_all else float("nan")
            out.append({"variant": key, "t": t, "n_pos": len(pos_all), "n_neg": len(neg_all),
                        "tp": tp, "fp": fp, "tpr": round(tpr, 4), "fpr": round(fpr, 4),
                        "youden": round(tpr - fpr, 4),
                        "auc": round(auc([x[key] for x in pos_all],
                                         [x[key] for x in neg_all]), 4)})
    return out, pos_all, neg_all


def floor(dl):
    """按真实污染分层，看 metric 的读数 —— 即校准曲线 / 假阳性地板。"""
    bins = [(0.0, 0.05), (0.05, 0.15), (0.15, 0.30), (0.30, 1.01)]
    out = []
    for lo, hi in bins:
        sub = [x for x in dl if lo <= x["off_true"] < hi]
        if not sub:
            continue
        rec = {"off_true_range": f"[{lo:.2f},{hi:.2f})", "n": len(sub),
               "precision_med": round(st.median([x["precision"] for x in sub]), 4)}
        for key, _ in VARIANTS:
            val = sorted(x[key] for x in sub)
            rec[f"{key}_med"] = round(st.median(val), 4)
            rec[f"{key}_p90"] = round(val[int(0.9 * (len(val) - 1))], 4)
            rec[f"{key}_max"] = round(val[-1], 4)
        out.append(rec)
    return out


def operational(dl, ts):
    """在给定阈值下的实际操作表现：过关组与被打掉组的真实精确率。"""
    out = []
    for key, _ in VARIANTS:
        for t in ts:
            pas = [x for x in dl if x[key] <= t]
            flg = [x for x in dl if x[key] > t]
            rec = {"variant": key, "t": t, "n_pass": len(pas), "n_flag": len(flg)}
            if pas:
                pv = [x["precision"] for x in pas]
                rec["pass_prec_med"] = round(st.median(pv), 3)
                rec["pass_prec_min"] = round(min(pv), 3)
                rec["pass_bad_n"] = sum(1 for v in pv if v < PREC_TARGET)
                rec["pass_bad_frac"] = round(rec["pass_bad_n"] / len(pv), 3)
            if flg:
                fv = [x["precision"] for x in flg]
                rec["flag_prec_med"] = round(st.median(fv), 3)
                rec["flag_prec_max"] = round(max(fv), 3)
                rec["flag_good_n"] = sum(1 for v in fv if v >= PREC_TARGET)
                rec["flag_good_frac"] = round(rec["flag_good_n"] / len(fv), 3)
            out.append(rec)
    return out


def tolerance(dl):
    """B3 若改写成 precision ≤ 1 − purity_out + δ，δ 要多大（超出量分位）。"""
    out = []
    for key, _ in VARIANTS:
        over = sorted(max(0.0, x[key] - x["off_true"]) for x in dl)
        out.append({"variant": key, "viol_n": sum(1 for x in dl if not x[f"valid_{key}"]),
                    "n": len(dl),
                    "over_med_pp": round(100 * st.median(over), 2),
                    "over_p90_pp": round(100 * over[int(0.9 * (len(over) - 1))], 2),
                    "over_max_pp": round(100 * over[-1], 2),
                    "delta90_pp": round(100 * over[int(0.9 * (len(over) - 1))], 2)})
    return out


def best_t(sub, key, grid=None):
    """单队列内 Youden 最优阈值。用于检验「阈值能否跨队列迁移」。"""
    grid = grid or [round(0.005 * i, 3) for i in range(0, 121)]
    pos = [x[key] for x in sub if x["precision"] < PREC_TARGET]
    neg = [x[key] for x in sub if x["precision"] >= PREC_TARGET]
    if not pos or not neg:
        return None
    best = None
    for t in grid:
        tpr = sum(1 for v in pos if v > t) / len(pos)
        fpr = sum(1 for v in neg if v > t) / len(neg)
        j = tpr - fpr
        if best is None or j > best["J"]:
            best = {"t": t, "J": round(j, 3), "tpr": round(tpr, 3), "fpr": round(fpr, 3)}
    return best


def at_t(sub, key, t=0.15):
    pos = [x[key] for x in sub if x["precision"] < PREC_TARGET]
    neg = [x[key] for x in sub if x["precision"] >= PREC_TARGET]
    if not pos or not neg:
        return {}
    return {"tpr": round(sum(1 for v in pos if v > t) / len(pos), 3),
            "fpr": round(sum(1 for v in neg if v > t) / len(neg), 3)}


def by_dataset(dl):
    out = []
    for ds in sorted({x["dataset"] for x in dl}):
        sub = [x for x in dl if x["dataset"] == ds]
        pos = [x for x in sub if x["precision"] < PREC_TARGET]
        neg = [x for x in sub if x["precision"] >= PREC_TARGET]
        rec = {"dataset": ds, "n": len(sub), "n_bad": len(pos),
               "off_true_med": round(st.median([x["off_true"] for x in sub]), 3)}
        for key, _ in VARIANTS:
            rec[f"{key}_viol"] = sum(1 for x in sub if not x[f"valid_{key}"])
            rec[f"{key}_auc"] = round(auc([x[key] for x in pos], [x[key] for x in neg]), 3)
            rec[f"{key}_med"] = round(st.median([x[key] for x in sub]), 3)
            b = best_t(sub, key)
            if b:
                rec[f"{key}_best_t"] = b["t"]
                rec[f"{key}_best_J"] = b["J"]
            a15 = at_t(sub, key, 0.15)
            rec[f"{key}_t15_tpr"] = a15.get("tpr", "")
            rec[f"{key}_t15_fpr"] = a15.get("fpr", "")
        out.append(rec)
    return out


def fp_comp(dl):
    agg = defaultdict(lambda: defaultdict(int))
    for r in dl:
        k = (r["dataset"], r["rule"])
        for c in ("immune", "endo", "epi", "other"):
            agg[k][c] += r[f"fp_{c}"]
    out = []
    for (ds, t), c in sorted(agg.items(), key=lambda kv: (kv[0][0], RULES.index(kv[0][1]))):
        tot = sum(c.values())
        if not tot:
            continue
        out.append({"dataset": ds, "rule": t, "rule_name": NAMES[t], "n_fp": tot,
                    **{f"{k}_n": v for k, v in c.items()},
                    **{f"{k}_share": round(v / tot, 4) for k, v in c.items()}})
    return out


def dump(path, rows, cols=None):
    if not rows:
        return
    cols = cols or list(rows[0])
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-donor", nargs="+", required=True)
    ap.add_argument("--outdir", default="results/coupling/r2_calib")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    rows = load(a.per_donor)
    dl = donor_level(rows)
    if not dl:
        raise SystemExit("没有可用行：检查表里是否有 purity_out*_<rule> 与 off_true_<rule>")
    print(f"供者×规则组合 {len(dl)}（来自 {len(rows)} 个 ok 供者）")

    units = unit_level(dl)
    sw, pos, neg = sweep(dl)
    fl = floor(dl)
    fp = fp_comp(dl)
    op = operational(dl, [0.10, 0.12, 0.14, 0.15, 0.20, 0.25, 0.30, 0.50])
    tol = tolerance(dl)
    bd = by_dataset(dl)

    dump(os.path.join(a.outdir, "r2_donors.csv"), dl)
    dump(os.path.join(a.outdir, "r2_units.csv"), units)
    dump(os.path.join(a.outdir, "r2_sweep.csv"), sw)
    dump(os.path.join(a.outdir, "r2_floor.csv"), fl)
    dump(os.path.join(a.outdir, "fp_composition.csv"), fp)
    dump(os.path.join(a.outdir, "r2_operational.csv"), op)
    dump(os.path.join(a.outdir, "r2_tolerance.csv"), tol)
    dump(os.path.join(a.outdir, "r2_by_dataset.csv"), bd)

    # ---------- 打印 ----------
    print("\n【1】B3 是否成立：purity_out ≤ off_true（违反=会假性取消合格迁移）")
    print(f"{'口径':<8}{'违反率':>8}{'平均超出(pp)':>13}{'中位松弛(pp)':>14}{'ρ(vs off_true)':>15}")
    for key, _ in VARIANTS:
        n = len(dl)
        viol = sum(1 for x in dl if not x[f"valid_{key}"])
        over = [x[key] - x["off_true"] for x in dl if x[key] > x["off_true"]]
        slack = st.median([x[f"slack_{key}"] for x in dl])
        rho = spearmanr([x[key] for x in dl], [x["off_true"] for x in dl])
        print(f"{key:<8}{viol:>5}/{n:<3}{100*st.mean(over) if over else 0:>12.1f}"
              f"{100*slack:>14.1f}{rho.statistic:>15.2f}")

    print("\n【2】分层校准：真实污染 off_true 落在各段的 metric 读数")
    print(f"{'off_true':<14}{'n':>4}{'真实污染中位':>13}{'pur1':>8}{'pur2':>8}{'purInd':>8}")
    for r in fl:
        print(f"{r['off_true_range']:<14}{r['n']:>4}{r['off_true_range'] and '':>0}"
              f"{'':>0}{r['pur1_med']:>8.3f}{r['pur2_med']:>8.3f}{r['purInd_med']:>8.3f}")

    print("\n【3】阈值扫描（阳性=precision<0.75）：三口径的 AUC 与可用阈值")
    print(f"{'口径':<8}{'AUC':>7}{'解析阈':>8}{'该阈TPR':>8}{'该阈FPR':>8}"
          f"{'最优t':>7}{'J':>7}{'TPR':>7}{'FPR':>7}")
    for key, _ in VARIANTS:
        s = [x for x in sw if x["variant"] == key]
        ta = ANALYTIC[key]
        at = min(s, key=lambda x: abs(x["t"] - ta))
        best = max(s, key=lambda x: x["youden"])
        # 在 FPR<=0.10 的约束下取最大 TPR
        feas = [x for x in s if x["fpr"] <= 0.10]
        b2 = max(feas, key=lambda x: x["tpr"]) if feas else None
        line = (f"{key:<8}{at['auc']:>7.3f}{ta:>8.2f}{at['tpr']:>8.2f}{at['fpr']:>8.2f}"
                f"{best['t']:>7.2f}{best['youden']:>7.2f}{best['tpr']:>7.2f}{best['fpr']:>7.2f}")
        if b2:
            line += f"   | FPR≤10% 时最优 t={b2['t']:.2f} TPR={b2['tpr']:.2f}"
        print(line)

    print("\n【4】单元级（数据集×规则）")
    print(f"{'数据集':<10}{'规则':<15}{'n':>3}{'真实污染':>9}{'P中位':>8}"
          f"{'pur1':>7}{'pur2':>7}{'purInd':>7}{'pur1违反':>9}{'purInd违反':>10}")
    for r in units:
        print(f"{r['dataset']:<10}{r['rule_name']:<15}{r['n_donors']:>3}{r['off_true_med']:>9.3f}"
              f"{r['precision_med']:>8.3f}{r['pur1_med']:>7.3f}{r['pur2_med']:>7.3f}"
              f"{r['purInd_med']:>7.3f}{r['pur1_viol']:>6}/{r['n_donors']:<3}"
              f"{r['purInd_viol']:>7}/{r['n_donors']:<3}")

    print("\n【5】B3 若要保留为可用的界，容差 δ 需多大（precision ≤ 1 − purity + δ）")
    print(f"{'口径':<8}{'违反':>6}{'δ(中位,pp)':>12}{'δ90(pp)':>10}{'δmax(pp)':>10}")
    for r in tol:
        print(f"{r['variant']:<8}{r['viol_n']:>3}/{r['n']:<3}{r['over_med_pp']:>11.1f}"
              f"{r['over_p90_pp']:>10.1f}{r['over_max_pp']:>10.1f}")

    print("\n【6】操作阈值：过关组 / 被打掉组的真实精确率")
    print(f"{'口径':<8}{'t':>5}{'过关n':>7}{'P中位':>7}{'P最小':>7}{'过关里不合格':>12}"
          f"{'打掉n':>7}{'P中位':>7}{'打掉里合格':>10}")
    for r in op:
        print(f"{r['variant']:<8}{r['t']:>5.2f}{r['n_pass']:>7}"
              f"{r.get('pass_prec_med', float('nan')):>7.2f}{r.get('pass_prec_min', float('nan')):>7.2f}"
              f"{r.get('pass_bad_frac', float('nan')):>12.2f}{r['n_flag']:>7}"
              f"{r.get('flag_prec_med', float('nan')):>7.2f}"
              f"{r.get('flag_good_frac', float('nan')):>10.2f}")

    print("\n【7】分队列（含阈值迁移性：t=0.15 在每队列的 TPR/FPR，及队列内最优 t）")
    print(f"{'数据集':<10}{'n':>4}{'不合格':>7}{'真实污染':>9}{'pur1违反':>9}{'purInd违反':>11}"
          f"{'pur1 AUC':>9}{'purInd AUC':>11}{'Ind最优t':>9}{'Ind@0.15 TPR':>13}{'FPR':>7}")
    for r in bd:
        print(f"{r['dataset']:<10}{r['n']:>4}{r['n_bad']:>7}{r['off_true_med']:>9.3f}"
              f"{r['pur1_viol']:>9}{r['purInd_viol']:>11}"
              f"{r['pur1_auc']:>9.3f}{r['purInd_auc']:>11.3f}"
              f"{r.get('purInd_best_t', float('nan')):>9.2f}"
              f"{r.get('purInd_t15_tpr', float('nan')):>13.2f}"
              f"{r.get('purInd_t15_fpr', float('nan')):>7.2f}")

    print("\n【8】判出细胞里被错判进来的区室构成（作者标签，供正文用）")
    print(f"{'数据集':<10}{'规则':<15}{'FP':>7}{'免疫':>7}{'内皮':>7}{'上皮':>7}{'其他':>7}")
    for r in fp:
        print(f"{r['dataset']:<10}{r['rule_name']:<15}{r['n_fp']:>7}"
              f"{r['immune_share']*100:>6.1f}%{r['endo_share']*100:>6.1f}%"
              f"{r['epi_share']*100:>6.1f}%{r['other_share']*100:>6.1f}%")

    print(f"\n写出 {a.outdir}/r2_{{donors,units,sweep,floor}}.csv 与 fp_composition.csv")


if __name__ == "__main__":
    main()
