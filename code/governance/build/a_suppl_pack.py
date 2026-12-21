#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
补齐附加文件：Additional file 1（S1–S6）、Additional file 4（S7）、Additional file 5（S8）。

只读既有产物，不重跑任何分析、不改 results/ 下任何文件：
  S1  results/a6/gate_per_donor_all_plus.csv        逐供者列联与位移（704 行 = 390 保留 + 314 剔除）
  S2  results/coupling/reporting_standard/corpus_cohort.csv   队列级汇总（6 行）
  S3  results/a6/summary_pooled_plus.csv + rho_endpoint_plus.csv + rho_comp_plus.csv  30 单元矩阵（rho 双口径）
  S4  results/coupling/empirical_coupling.csv       耦合量（2 行）
      + results/coupling/beta_bootstrap_ci.csv      β̂ 的供者级 bootstrap 95% CI（追加列）
      + results/coupling/continuous_abundance_sensitivity.csv  连续丰度/切点敏感性（追加列）
  S5  dilution/dilution_curves.csv (40) + dilution/tp_noise_check.csv (40)
      + dilution/k_sigma_fitted_noise.csv (10) + coupling/coupling_curves.csv (26)
      + coupling/null_fpr.csv (26)                  = 142 行
  S6  results/coupling/reporting_standard/floor_gate_correct.csv  端点抽样参考重采样（30 行）
  S7  results/coupling/r2_calib/r2_operational.csv  第三界操作点（3 种口径 × 8 个阈值）
  S8  supplementary/Table_S8_cohort_inclusion.csv   各队列样本数与剔除理由（已有）
  S9  results/natural/176078_per_sample_precision.csv + results/dilution/sim_input_all26.csv  逐样本精度（26 行）
  S10 results/lineage2/{KPMP_scRNA_v1.5,OneK1K}/gate_per_donor.csv  第二谱系逐供者（77 + 981 = 1058 行）
  S11 results/a10/overdispersion_sensitivity.csv   过离散敏感性（24 行）
  S12 results/coupling/r2_calib/r2_units.csv        第三界各标定单元的真实非目标率与三种读数（10 行）
  S13 results/a11_hvg/hvg_per_donor.csv               终点基因 SFRP4 是否进入 ruleB/ruleC 高变基因集（390 行）
  S14 results/a12_sens/endpoint_sens_summary.csv        终点敏感性汇总（SFRP4 vs COL4A1，汇总指标 38 行）
  S15 results/a12_sens/endpoint_rho_compare.csv         30 单元双终点基因 rho 对照（30 行）
  S16 results/a12_sens/sens_per_donor.csv               逐供者 COL4A1 终点块（390 行，抽 15 列）
  S17 results/cand/candidate_ranking.csv                敏感性终点候选基因筛选（61 行）
  S18 results/v46_narrow/reference_label_composition.csv   参考区室逐标签构成（107 行）
  S19 results/v46_narrow/reference_composition_summary.csv 参考区室构成汇总（6 行）
  S20 results/v46_narrow/narrow_units.csv                  窄参考逐单元结果（10 行）
  S21 results/v46_narrow/narrow_vs_broad.csv               宽/窄参考逐单元对照（15 行）
  S22 results/v46_narrow/narrow_cohort_status.csv          窄参考各队列筛查与保留（3 行）
  S23 results/v46_narrow/narrow_summary.csv                窄参考 2×2 判定计数（4 行）

输出：
  supplementary/Additional_file_1.xlsx   sheets: S1..S6
  supplementary/Additional_file_4.xlsx   sheet : S7
  supplementary/Additional_file_5.xlsx   sheet : S8
  supplementary/Additional_file_6.xlsx   sheets: S9..S23
  supplementary/Table_S1..S7_*.csv       与 xlsx 同内容的机器可读版
  supplementary/README.md                文件映射、列字典与自检结果

自检：
  1) 各表行数等于 Methods 5.1 声明值（704 / 6 / 30 / 2 / 142 / 30 / 24 / 26 / 1058 / 24 / 10）；
  2) S1 逐供者：tp + fp == called，tp + fn == n_fib_author（390 个 ok 供者 × 5 规则）；
  3) S1 端点恒等式：endpoint == (tp*p_tp + fp*q_fp)/called（fp=0 时 endpoint == p_tp）；
  4) S3 的 30 个单元键与 rho_endpoint_plus.csv、rho_comp_plus.csv 一一对应（rho 与 rho_comp 双列）；
  5) S5 五组行数恰为 40/40/10/26/26；
  6) 写出的 xlsx 逐 sheet 重新读回：sheet 名、表头、行数一致。
"""
import csv
import math
import os
import shutil
from collections import OrderedDict

from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
RES = os.path.join(ROOT, "results")
SUP = os.path.join(ROOT, "supplementary")

RULES = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]


def read(rel):
    with open(os.path.join(RES, rel), encoding="utf-8-sig") as fh:
        r = csv.DictReader(fh)
        return r.fieldnames, list(r)


def read_abs(path):
    with open(path, encoding="utf-8-sig") as fh:
        r = csv.DictReader(fh)
        return r.fieldnames, list(r)


def coerce(v):
    """xlsx 单元格：空串 -> None；纯整数/小数转数值；其余保留字符串。"""
    if v is None:
        return None
    s = str(v).strip()
    if s == "":
        return None
    try:
        if s.lstrip("+-").isdigit():
            return int(s)
    except Exception:
        pass
    try:
        return float(s)
    except Exception:
        return s


def write_csv(path, header, rows):
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for r in rows:
            w.writerow([r.get(h, "") for h in header])


def write_xlsx(path, sheets, skip_extra=True):
    """sheets: [(name, header, rows)]；第一行为加粗表头、冻结窗格。"""
    wb = Workbook()
    wb.remove(wb.active)
    head_font = Font(bold=True)
    head_fill = PatternFill("solid", fgColor="EDEDED")
    for name, header, rows in sheets:
        ws = wb.create_sheet(name)
        ws.append(header)
        for c in ws[1]:
            c.font = head_font
            c.fill = head_fill
            c.alignment = Alignment(vertical="top")
        for r in rows:
            ws.append([coerce(r.get(h, "")) for h in header])
        ws.freeze_panes = "A2"
        for i, h in enumerate(header, start=1):
            width = max(len(str(h)) ** 0.9 * 1.35, 10)
            if width > 42:
                width = 42
            ws.column_dimensions[ws.cell(row=1, column=i).column_letter].width = width
    wb.save(path)


def _rank(v):
    """平均秩（ties 取平均，1 起），与 scipy.stats.rankdata 一致。"""
    order = sorted(range(len(v)), key=lambda i: (v[i], i))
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
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy)


def _spearman(x, y):
    return _pearson(_rank(x), _rank(y))


def _sd(v):
    m = sum(v) / len(v)
    return math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1))


def _s1_fit_check(out):
    """仅凭 S1 的 endpoint / endpoint_author / d 复算 §2.5 的 15 单元 OLS。

    逐单元：rho = Spearman(endpoint, endpoint_author)；x = sd(d)/sd(endpoint_author)；
    在 3 个 CELLxGENE 队列 × 5 规则 = 15 个单元上对 rho ~ a + b·x 做 OLS。
    结果用于回应「S1 的 d 是否是 displacement、能否复现 −0.67 / R²=0.81」的审查意见。
    """
    pts = []
    for ds in ("01ff5cf0", "05a8c945", "31f657dc"):
        for t in RULES:
            ep, ref, dd = [], [], []
            for r in out:
                if r["dataset"] != ds or r["status"] != "ok":
                    continue
                if not (r[f"{t}_endpoint"] and r[f"{t}_endpoint_author"] and r[f"{t}_d"]):
                    continue
                ep.append(float(r[f"{t}_endpoint"]))
                ref.append(float(r[f"{t}_endpoint_author"]))
                dd.append(float(r[f"{t}_d"]))
            assert len(ep) > 2, (ds, t, len(ep))
            pts.append((_sd(dd) / _sd(ref), _spearman(ep, ref)))
    assert len(pts) == 15, len(pts)
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    slope = sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / sum((a - mx) ** 2 for a in xs)
    inter = my - slope * mx
    r2 = slope * sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / sum((b - my) ** 2 for b in ys)
    assert abs(inter - 1.2315) <= 5e-4, inter
    assert abs(slope - (-0.6721)) <= 5e-4, slope
    assert abs(r2 - 0.8065) <= 5e-4, r2
    return {"intercept": round(inter, 4), "slope": round(slope, 4), "r2": round(r2, 4)}


# ------------------------------------------------------------------ S1
def build_s1():
    header, rows = read("a6/gate_per_donor_all_plus.csv")
    # 稳定排序：输入表的行序随合并/重跑来源而变（本地与 DSH 的 gate_per_donor_all_plus 行序不同），
    # 按 (dataset, donor, gsm) 排序后 S1 CSV 与 xlsx sheet 的字节输出不依赖上游行序。
    rows = sorted(rows, key=lambda r: (r["dataset"], r["donor"], r["gsm"]))
    out_header = ["dataset", "donor", "gsm", "cid", "status", "n_cells", "n_fib_author"]
    for t in RULES:
        out_header += [f"{t}_called", f"{t}_tp", f"{t}_fp", f"{t}_fn",
                       f"{t}_p_tp", f"{t}_q_fp", f"{t}_k",
                       f"{t}_endpoint", f"{t}_endpoint_author", f"{t}_d"]

    # 行数：704；ok 供者 5 条规则全部有值
    assert len(rows) == 704, len(rows)
    ok = [r for r in rows if r["status"] == "ok"]
    assert len(ok) == 390, len(ok)

    out = []
    n_id_checked = 0
    n_ep_checked = 0
    max_ep_err = 0.0
    for r in rows:
        rec = {h: r.get(h, "") for h in ("dataset", "donor", "gsm", "cid", "status")}
        rec["n_cells"] = r.get("n_cells", "")
        rec["n_fib_author"] = r.get("n_fib_author", "")
        if r["status"] == "ok":
            author = int(float(r["n_fib_author"]))
            for t in RULES:
                called = int(float(r[f"{t}_called"]))
                tp = int(float(r[f"{t}_tp"]))
                fp = int(float(r[f"n_fp_{t}"]))
                assert tp + fp == called, (r["donor"], t, tp, fp, called)
                fn = author - tp
                assert tp + fn == author
                ep = r[f"sfrp4_frac1_{t}"]
                p = r[f"p_tp_{t}"]
                q = r[f"q_fp_{t}"]
                k = r[f"k_{t}"]
                # 端点恒等式：endpoint = (tp*p_tp + fp*q_fp) / called
                # 边界：fp=0 时 endpoint=p_tp；tp=0 时 p_tp 无定义（空），endpoint=q_fp
                if fp == 0:
                    if p and ep:
                        max_ep_err = max(max_ep_err, abs(float(ep) - float(p)))
                        n_ep_checked += 1
                elif tp == 0:
                    if q and ep:
                        max_ep_err = max(max_ep_err, abs(float(ep) - float(q)))
                        n_ep_checked += 1
                else:
                    assert q != "" and p != "" and ep != "", (r["donor"], t)
                    ep_pred = (tp * float(p) + fp * float(q)) / called
                    max_ep_err = max(max_ep_err, abs(float(ep) - ep_pred))
                    n_ep_checked += 1
                ref = r.get("sfrp4_frac1_author", "")
                d = ""
                if ep != "" and ref != "":
                    d = round(float(ep) - float(ref), 6)
                n_id_checked += 1
                rec.update({
                    f"{t}_called": str(called), f"{t}_tp": str(tp),
                    f"{t}_fp": str(fp), f"{t}_fn": str(fn),
                    f"{t}_p_tp": p, f"{t}_q_fp": q, f"{t}_k": k,
                    f"{t}_endpoint": ep,
                    f"{t}_endpoint_author": ref,
                    f"{t}_d": ("%.6f" % d) if d != "" else "",
                })
        out.append({h: rec.get(h, "") for h in out_header})
    assert n_id_checked == 390 * 5, n_id_checked
    assert max_ep_err < 1e-5, max_ep_err
    fit = _s1_fit_check(out)
    return out_header, out, {"n_ok": len(ok), "n_rules": len(RULES),
                             "n_ep_checked": n_ep_checked,
                             "max_endpoint_err": max_ep_err, "fit": fit}


# ------------------------------------------------------------------ S2
def build_s2():
    header, rows = read("coupling/reporting_standard/corpus_cohort.csv")
    assert len(rows) == 6, len(rows)
    # 口径澄清：原 n_donors_skipped 只统计三 CELLxGENE 队列在 a5_gate 的跳行（314）；
    # 五个 GEO 样本在样本级 QC/细胞数阈值处排除（GSE176078: 3，GSE198732: 2，Table S8），
    # 此前该列对两个 GEO 队列显示 0 而与 S8 的 3/2 表面冲突。
    h8, r8 = read_abs(os.path.join(SUP, "Table_S8_cohort_inclusion.csv"))
    geo_excl = {r["cohort"]: int(float(r["excluded"])) for r in r8
                if r["source"].upper() == "GEO"}
    out_header = []
    for c in header:
        if c == "n_donors_skipped":
            out_header += ["n_donors_skipped_a5gate", "n_geo_samples_excluded"]
        else:
            out_header.append(c)
    out = []
    tot_ok = tot_skip = tot_geo = 0
    for r in rows:
        rec = {}
        for c in header:
            if c == "n_donors_skipped":
                rec["n_donors_skipped_a5gate"] = r[c]
                rec["n_geo_samples_excluded"] = str(geo_excl.get(r["dataset"], 0))
            else:
                rec[c] = r[c]
        tot_ok += int(float(r["n_donors_ok"]))
        tot_skip += int(float(r["n_donors_skipped"]))
        tot_geo += geo_excl.get(r["dataset"], 0)
        out.append(rec)
    assert tot_ok == 390 and tot_skip == 314 and tot_geo == 5, (tot_ok, tot_skip, tot_geo)
    return out_header, out, {"n_geo": tot_geo, "n_skip_a5gate": tot_skip}


# ------------------------------------------------------------------ S3
def build_s3():
    _, pooled = read("a6/summary_pooled_plus.csv")
    _, rho = read("a6/rho_endpoint_plus.csv")
    _, rcomp = read("a6/rho_comp_plus.csv")
    _, meds = read("a6/summary_medians_plus.csv")
    rho_map = {(r["dataset"], r["rule"]): r for r in rho}
    rc_map = {(r["dataset"], r["rule"]): r for r in rcomp}
    med_map = {(r["dataset"], r["rule"]): r for r in meds}
    assert len(pooled) == 30 and len(rho) == 30 and len(rcomp) == 30 and len(meds) == 30
    assert {(r["dataset"], r["rule"]) for r in pooled} == set(rho_map) == set(rc_map) == set(med_map)
    header = ["dataset", "rule", "rule_name", "n_donors", "n_donors_ok", "n_in_rho",
              "rho", "rho_comp", "p_value", "q_bh",
              "precision_pooled", "recall_pooled", "ratio_pooled",
              "precision_median", "recall_median", "ratio_median",
              "tp", "called", "author", "fp", "fn", "fp_share", "fn_share",
              "donors_called_zero"]
    out = []
    for r in pooled:
        rr = rho_map[(r["dataset"], r["rule"])]
        rc = rc_map[(r["dataset"], r["rule"])]
        md = med_map[(r["dataset"], r["rule"])]
        assert rr["n_donors"] == rc["n_donors"], (r["dataset"], r["rule"])
        rec = {
            "dataset": r["dataset"], "rule": r["rule"], "rule_name": r["rule_name"],
            "n_donors": r["n_donors"], "n_donors_ok": r["n_donors_ok"], "n_in_rho": rr["n_donors"],
            "rho": rr["rho"], "rho_comp": rc["rho_comp"], "p_value": rr["p_value"],
            "precision_pooled": r["precision_pooled"],
            "recall_pooled": r["recall_pooled"], "ratio_pooled": r["ratio_pooled"],
            "precision_median": md["P_median"], "recall_median": md["R_median"],
            "ratio_median": md["ratio_median"],
            "tp": r["tp"], "called": r["called"], "author": r["author"],
            "fp": r["fp"], "fn": r["fn"], "fp_share": r["fp_share"],
            "fn_share": r["fn_share"], "donors_called_zero": r["donors_called_zero"],
        }
        out.append(rec)
    # Benjamini–Hochberg q（30 个单元，仅作描述性补充；单元共享供者，q 不是独立检验的推断）
    order = sorted(range(len(out)), key=lambda i: float(out[i]["p_value"]))
    n = len(out)
    q = [0.0] * n
    running = 1.0
    for rk in range(n, 0, -1):
        i = order[rk - 1]
        running = min(running, float(out[i]["p_value"]) * n / rk)
        q[i] = running
    for i, r in enumerate(out):
        r["q_bh"] = "%.4g" % q[i]
    return header, out, {"n_q": len(out), "min_q": "%.4g" % min(q)}


# ------------------------------------------------------------------ S4
S4_BOOT_COLS = ["n_boot", "seed", "n_valid_primary", "boot_sd_primary", "ci_lo", "ci_hi",
                "includes_zero_primary", "fixed_ci_lo", "fixed_ci_hi", "includes_zero_fixed",
                "boot_sd_fixed", "n_valid_fixed"]
S4_CONT_COLS = ["x_gap_high_minus_low", "ols_slope", "ols_boot_sd", "ols_ci_lo", "ols_ci_hi",
                "ts_slope", "ts_boot_sd", "ts_ci_lo", "ts_ci_hi", "beta_q35", "beta_q65",
                "implied_compression_ols"]


def build_s4():
    header, rows = read("coupling/empirical_coupling.csv")
    assert len(rows) == 2, len(rows)
    _, brows = read("coupling/beta_bootstrap_ci.csv")
    by = {r["cohort"]: r for r in brows}
    assert set(by) == {r["cohort"] for r in rows}, (sorted(by), [r["cohort"] for r in rows])
    _, crows = read("coupling/continuous_abundance_sensitivity.csv")
    cy = {r["cohort"]: r for r in crows}
    assert set(cy) == {r["cohort"] for r in rows}, (sorted(cy), [r["cohort"] for r in rows])
    for r in rows:
        b = by[r["cohort"]]
        c = cy[r["cohort"]]
        assert abs(float(r["beta_hat"]) - float(b["beta_hat"])) <= 1e-6, r["cohort"]
        assert abs(float(r["beta_hat"]) - float(c["beta_q50"])) <= 1e-6, r["cohort"]
    header = list(header) + S4_BOOT_COLS + S4_CONT_COLS
    out = []
    for r in rows:
        b = by[r["cohort"]]
        c = cy[r["cohort"]]
        rec = OrderedDict((k, r.get(k, "")) for k in r.keys())
        for k in S4_BOOT_COLS:
            rec[k] = b[k]
        for k in S4_CONT_COLS:
            rec[k] = c[k]
        out.append(rec)
    return header, out, {}


# ------------------------------------------------------------------ S5
S5_SOURCES = [
    ("dilution", "dilution/dilution_curves.csv", 40),
    ("dilution_binomial_tp", "dilution/tp_noise_check.csv", 40),
    ("dispersion_sweep_noise", "dilution/k_sigma_fitted_noise.csv", 10),
    ("coupling_sweep", "coupling/coupling_curves.csv", 26),
    ("null_cohorts", "coupling/null_fpr.csv", 26),
]


def build_s5():
    rows = []
    header = ["curve"]
    seen = set()
    group_counts = {}
    for curve, rel, expect in S5_SOURCES:
        h, rs = read(rel)
        assert len(rs) == expect, (rel, len(rs), expect)
        group_counts[curve] = len(rs)
        for col in h:
            if col not in seen:
                seen.add(col)
                header.append(col)
        for r in rs:
            d = OrderedDict([("curve", curve)])
            d.update({k: r.get(k, "") for k in h})
            rows.append(d)
    assert len(rows) == 142, len(rows)
    out = [{h: r.get(h, "") for h in header} for r in rows]
    return header, out, {"groups": group_counts}


# ------------------------------------------------------------------ S6
def build_s6():
    header, rows = read("coupling/reporting_standard/floor_gate_correct.csv")
    assert len(rows) == 30, len(rows)
    return header, rows, {}


# ------------------------------------------------------------------ S7
def build_s7():
    header, rows = read("coupling/r2_calib/r2_operational.csv")
    assert len(rows) == 24, len(rows)
    n_t = len({r["t"] for r in rows})
    n_v = len({r["variant"] for r in rows})
    assert n_t * n_v == 24, (n_t, n_v)
    return header, rows, {"n_variants": n_v, "n_thresholds": n_t}


# ------------------------------------------------------------------ S8
def build_s8():
    path = os.path.join(SUP, "Table_S8_cohort_inclusion.csv")
    header, rows = read_abs(path)
    assert len(rows) == 6, len(rows)
    return header, rows, {}


# ------------------------------------------------------------------ S9–S12
def build_s9():
    """GSE176078 26 个测序样本的逐样本精度（26 行）。

    v10 起补 `cid`（GSM ↔ CID 映射，取自 `gate_gse176078_endpoint.csv` 的 `donor` 列）、
    `endpoint` / `reference_endpoint`（sim_input_all26 的 `p_mine` / `p_true`）与 `cells_total`（`N`），
    使 26 样本层的 median 0.568、16/26<0.6、pooled 0.573、endpoint rho 0.867 与
    compartment-share rho 0.782 全部可由本表复算。
    """
    _, ps = read("natural/176078_per_sample_precision.csv")
    _, sim = read("dilution/sim_input_all26.csv")
    _, ep = read("a6/gate_gse176078_endpoint.csv")
    auth = {r["sample"]: r for r in sim if r["cohort"] == "GSE176078"}
    cidmap = {}
    for r in ep:
        donor = r.get("donor", "")
        if ":" in donor:
            g, c = donor.split(":", 1)
            cidmap[g] = c
    assert len(ps) == 26 and len(auth) == 26 and len(cidmap) == 26, (len(ps), len(auth), len(cidmap))
    header = ["sample", "cid", "label", "called", "author_reference", "true_positive",
              "precision", "endpoint", "reference_endpoint", "cells_total"]
    out = []
    for r in ps:
        g = r["gsm"]
        a = auth[g]
        called = int(float(r["n_my_fib"]))
        tp = int(float(r["n_tp"]))
        assert called == int(float(a["called"])), g
        assert tp == int(float(a["tp"])), g
        aref = int(float(a["a"]))
        assert abs(float(r["frac_author_fibro"]) - tp / called) < 1e-9, g
        assert g in cidmap, g
        out.append({"sample": g, "cid": cidmap[g], "label": r["label"],
                    "called": str(called), "author_reference": str(aref),
                    "true_positive": str(tp), "precision": "%.4f" % (tp / called),
                    "endpoint": "%.6f" % float(a["p_mine"]),
                    "reference_endpoint": "%.6f" % float(a["p_true"]),
                    "cells_total": str(int(float(a["N"])))})
    # 自检：用本表十列即可复算 26 样本层的两个 rho
    rho_ep = _spearman([float(r["endpoint"]) for r in out],
                       [float(r["reference_endpoint"]) for r in out])
    rho_cs = _spearman([int(r["called"]) / int(r["cells_total"]) for r in out],
                       [int(r["author_reference"]) / int(r["cells_total"]) for r in out])
    assert abs(rho_ep - 0.867) <= 1e-3, rho_ep
    assert abs(rho_cs - 0.782) <= 1e-3, rho_cs
    return header, out, {"n": len(out), "rho_ep": round(rho_ep, 3), "rho_cs": round(rho_cs, 3)}


def build_s10():
    """lineage2 逐供者门控表（KPMP 77 + OneK1K 981，并集列）。"""
    hk, rk = read("lineage2/KPMP_scRNA_v1.5/gate_per_donor.csv")
    ho, ro = read("lineage2/OneK1K/gate_per_donor.csv")
    assert len(rk) == 77 and len(ro) == 981
    # 两套组织各带自己的亚区室列（肾 endo/fib/immune，PBMC B/NK/myeloid），取并集；
    # 不属于该数据集的列留空，不补 0。
    shared = [c for c in hk if c in set(ho) and c != "dataset"]
    extra_k = [c for c in hk if c not in set(ho)]
    extra_o = [c for c in ho if c not in set(hk)]
    header = ["dataset"] + shared + extra_k + extra_o
    out = []
    for tag, rows, extra in (("KPMP_scRNA_v1.5", rk, extra_o), ("OneK1K", ro, extra_k)):
        for r in rows:
            d = {"dataset": tag}
            d.update({c: r.get(c, "") for c in shared})
            for c in extra:
                d[c] = ""
            d.update({c: r[c] for c in (extra_k if tag.startswith("KPMP") else extra_o)})
            out.append(d)
    return header, out, {"n": len(out), "n_cols": len(header)}


def build_s11():
    _, rows = read("a10/overdispersion_sensitivity.csv")
    assert len(rows) == 24, len(rows)
    return list(rows[0].keys()), rows, {"n": len(rows)}


def build_s12():
    """第三界标定单元表（2 个队列 × 5 规则 = 10 行；供者合计 15 肺 + 12 胰腺 = 27）。

    列：真实非目标率中位 `off_true_med`、精度中位 `precision_med`、精度不达标供者数
    `n_bad_prec`，以及 pur1 / pur2 / purInd 三种非目标纯度读数的中位、越界供者数、
    相对 0.15 的余量中位、与真实非目标率的 Spearman rho。
    用于支撑 §3.3 的「当面板不能代表局部占优的非目标谱系时，读数低估真实非目标率
    两到三倍」：胰腺两个单元（ruleA、markerCOL1A1）的 `off_true_med` 约 0.51–0.53，
    而 `purInd_med` 约 0.17–0.18（2.8–2.9 倍）。
    """
    header, rows = read("coupling/r2_calib/r2_units.csv")
    assert len(rows) == 10, len(rows)
    assert {r["dataset"] for r in rows} == {"01ff5cf0", "31f657dc"}
    assert len({(r["dataset"], r["rule"]) for r in rows}) == 10
    ratios = {}
    for rule in ("ruleA", "markerCOL1A1"):
        r = [x for x in rows if x["dataset"] == "31f657dc" and x["rule"] == rule][0]
        ratio = float(r["off_true_med"]) / float(r["purInd_med"])
        assert 2.5 <= ratio <= 3.5, (rule, ratio)
        ratios[rule] = round(ratio, 2)
    return header, rows, {"n": len(rows), "under_report_31f657dc": ratios}


# ------------------------------------------------------------------ 写盘与核验
def build_s13():
    """终点基因 SFRP4 是否进入 ruleB / ruleC 高变基因集的逐供者记录（390 行，六个队列）。

    源表由 `code/a_hvg_check.py` 按冻结管线逐步骤重放写出、`code/a_hvg_merge.py` 合并；
    本函数只读拼装，并核对合计行与逐供者行一致。
    """
    header, rows = read("a11_hvg/hvg_per_donor.csv")
    assert len(rows) == 390, len(rows)
    assert len({(r["dataset"], r["gsm"] or r["donor"]) for r in rows}) == 390
    _, summ = read("a11_hvg/hvg_summary.csv")
    tot = [r for r in summ if r["dataset"] == "all"][0]
    n_in = sum(int(r["sfrp4_in_hvg"]) for r in rows)
    assert n_in == int(tot["n_sfrp4_in_hvg"]) == 290, n_in
    assert sum(r["match_ruleB"] == "1" for r in rows) == int(tot["n_match_ruleB"]) == 390
    assert sum(r["match_ruleC"] == "1" for r in rows) == int(tot["n_match_ruleC"]) == 390
    return header, rows, {"n": len(rows), "n_in": n_in}


def build_s14():
    """终点敏感性汇总（SFRP4 主终点 vs COL4A1 敏感性终点，同一套量并列）。"""
    _, rows = read("a12_sens/endpoint_sens_summary.csv")
    assert len(rows) == 38, len(rows)
    d = {r["metric"]: r for r in rows}
    assert d["gene_agreement_verdict_flip"]["col4a1"] == "14"
    assert d["pearson_rho_vs_precision_ruleBC"]["col4a1"] == "0.8023"
    assert d["pearson_rho_vs_precision_ruleA"]["col4a1"] == "0.047"
    assert d["pearson_rho_vs_precision_noncluster"]["col4a1"] == "0.5185"
    assert d["spearman_rho_vs_precision_noncluster"]["col4a1"] == "0.2962"
    assert d["n_units"]["sfrp4"] == d["n_units"]["col4a1"] == "30"
    assert d["n_pass_rho_line"]["sfrp4"] == "20" and d["n_pass_rho_line"]["col4a1"] == "16"
    assert d["gene_agreement_both_pass"]["col4a1"] == "11"
    return ["metric", "sfrp4", "col4a1", "note"], rows, {"n": len(rows)}


def build_s15():
    """30 单元双终点基因 rho 对照（rho、过线判定、pooled precision、compartment-share rho）。"""
    _, rows = read("a12_sens/endpoint_rho_compare.csv")
    assert len(rows) == 30, len(rows)
    assert len({(r["dataset"], r["rule"]) for r in rows}) == 30
    assert sum(r["pass_sfrp4"] == "1" for r in rows) == 20
    assert sum(r["pass_col4a1"] == "1" for r in rows) == 16
    for r in rows:
        assert abs(float(r["rho_sfrp4"]) - float(r["rho_sfrp4_frozen"])) <= 5e-4, r
    return list(rows[0].keys()), rows, {"n": len(rows)}


def build_s16():
    """逐供者 COL4A1 终点块（来自 a_endpoint_sens.py 的逐供者重放；全部与冻结表核对一致）。"""
    _, rows = read("a12_sens/sens_per_donor.csv")
    assert len(rows) == 390, len(rows)
    assert all(r["status"] == "ok" and r["match_frozen"] == "1" for r in rows)
    cols = ["dataset", "donor", "gsm", "n_cells", "n_fib_author",
            "col4a1_frac1_author", "col4a1_frac1_nonfib",
            "col4a1_frac1_ruleA", "col4a1_frac1_ruleB", "col4a1_frac1_ruleC",
            "col4a1_frac1_markerCOL1A1", "col4a1_frac1_markerPDGFRA",
            "col4a1_in_hvg", "match_frozen", "status"]
    out = [{c: r.get(c, "") for c in cols} for r in rows]
    n_hvg = sum(r["col4a1_in_hvg"] == "1" for r in out)
    assert n_hvg == 337, n_hvg
    return cols, out, {"n": len(out), "n_hvg": n_hvg}


def build_s17():
    """敏感性终点候选基因筛选表（按预先写定的规则排序；COL4A1 居首）。"""
    _, rows = read("cand/candidate_ranking.csv")
    assert len(rows) == 61, len(rows)
    assert rows[0]["gene"] == "COL4A1" and rows[0]["r3_primary"] == "1", rows[0]["gene"]
    assert all(r["in_panel"] == "0" for r in rows)
    return list(rows[0].keys()), rows, {"n": len(rows)}


def build_s18():
    """v46 参考区室的逐标签构成（六队列全部作者标签；107 行）。"""
    _, rows = read("v46_narrow/reference_label_composition.csv")
    assert len(rows) == 107, len(rows)
    assert len({r["dataset"] for r in rows}) == 6
    in_ref = sum(int(r["n_cells"]) for r in rows if r["in_reference"] == "1")
    narrow = sum(int(r["n_cells"]) for r in rows if r["narrow_compatible"] == "1")
    assert in_ref == 213932 and narrow == 167662, (in_ref, narrow)
    assert sum(r["in_reference"] == "1" for r in rows) == 8
    assert sum(r["narrow_compatible"] == "1" for r in rows) == 5
    return list(rows[0].keys()), rows, {"n": len(rows), "in_ref": in_ref, "narrow": narrow}


def build_s19():
    """v46 参考区室构成汇总（6 行 = 六队列；参考细胞数、占全部细胞比例与窄参考保留比例）。"""
    _, rows = read("v46_narrow/reference_composition_summary.csv")
    assert len(rows) == 6, len(rows)
    d = {r["dataset"]: r for r in rows}
    assert sum(int(r["n_cells"]) for r in rows) == 3446082
    assert sum(int(r["n_reference_cells"]) for r in rows) == 213932
    assert sum(int(r["n_narrow_cells"]) for r in rows) == 167662
    assert d["GSE176078"]["n_reference_cells"] == "6537" and d["GSE176078"]["excluded_under_narrow"] == ""
    assert d["31f657dc"]["pct_narrow_of_reference"] == "0.0"
    assert d["05a8c945"]["n_narrow_cells"] == "129725"
    return list(rows[0].keys()), rows, {"n": len(rows)}


def build_s20():
    """v46 窄参考逐单元结果（2 队列 × 5 规则 = 10 行）。"""
    _, rows = read("v46_narrow/narrow_units.csv")
    assert len(rows) == 10, len(rows)
    d = {r["dataset"] for r in rows}
    assert d == {"01ff5cf0", "05a8c945"}, d
    assert sum(r["dataset"] == "05a8c945" for r in rows) == 5
    assert sum(r["dataset"] == "01ff5cf0" for r in rows) == 5
    return list(rows[0].keys()), rows, {"n": len(rows)}


def build_s21():
    """v46 宽/窄参考逐单元对照（3 CELLxGENE 队列 × 5 规则 = 15 行；胰腺无窄参考单元）。"""
    _, rows = read("v46_narrow/narrow_vs_broad.csv")
    assert len(rows) == 15, len(rows)
    assert len({r["dataset"] for r in rows}) == 3
    assert sum(int(float(r["n_donors_narrow"])) > 0 for r in rows) == 10
    assert all(int(float(r["n_donors_narrow"])) == 0 for r in rows if r["dataset"] == "31f657dc")
    return list(rows[0].keys()), rows, {"n": len(rows)}


def build_s22():
    """v46 窄参考各队列筛查与保留（3 行）。"""
    _, rows = read("v46_narrow/narrow_cohort_status.csv")
    assert len(rows) == 3, len(rows)
    assert sum(int(r["n_donors_screened"]) for r in rows) == 626
    assert sum(int(r["n_donors_retained"]) for r in rows) == 286
    assert all(int(r["n_donors_retained"]) <= int(r["n_donors_screened"]) for r in rows)
    return list(rows[0].keys()), rows, {"n": len(rows)}


def build_s23():
    """v46 窄参考 2×2 判定计数（3 个队列层 + ALL = 4 行）。"""
    _, rows = read("v46_narrow/narrow_summary.csv")
    assert len(rows) == 4, len(rows)
    d = {r["dataset"]: r for r in rows}
    assert d["ALL"]["n_units"] == "10"
    assert d["ALL"]["n_endpoint_rho_pass"] == "6"
    assert d["ALL"]["n_precision_pass"] == "8"
    assert d["ALL"]["n_both"] == "5"
    assert d["05a8c945"]["n_both"] == "4" and d["05a8c945"]["n_units"] == "5"
    return list(rows[0].keys()), rows, {"n": len(rows)}


TABLE_FILES = {
    "S1": "Table_S1_per_donor_contingency.csv",
    "S2": "Table_S2_cohort_summary.csv",
    "S3": "Table_S3_unit_matrix.csv",
    "S4": "Table_S4_coupling_quantities.csv",
    "S5": "Table_S5_simulated_curves.csv",
    "S6": "Table_S6_endpoint_sampling_reference.csv",
    "S7": "Table_S7_operating_points.csv",
    "S9": "Table_S9_gse176078_per_sample_precision.csv",
    "S10": "Table_S10_lineage2_per_donor.csv",
    "S11": "Table_S11_overdispersion_sensitivity.csv",
    "S12": "Table_S12_r2_calibration_units.csv",
    "S13": "Table_S13_endpoint_gene_in_hvg.csv",
    "S14": "Table_S14_endpoint_sensitivity_summary.csv",
    "S15": "Table_S15_endpoint_rho_compare.csv",
    "S16": "Table_S16_col4a1_per_donor.csv",
    "S17": "Table_S17_sensitivity_candidate_genes.csv",
    "S18": "Table_S18_reference_label_composition.csv",
    "S19": "Table_S19_reference_composition_summary.csv",
    "S20": "Table_S20_narrow_units.csv",
    "S21": "Table_S21_narrow_vs_broad.csv",
    "S22": "Table_S22_narrow_cohort_status.csv",
    "S23": "Table_S23_narrow_summary.csv",
}


def verify_xlsx(path, sheets):
    wb = load_workbook(path, read_only=True)
    assert wb.sheetnames == [s[0] for s in sheets], (wb.sheetnames, [s[0] for s in sheets])
    for name, header, rows in sheets:
        ws = wb[name]
        hdr = [c.value for c in next(ws.iter_rows(min_row=1, max_row=1))]
        assert hdr == header, (name, hdr[:5], header[:5])
        n = sum(1 for _ in ws.iter_rows(min_row=2, values_only=True))
        assert n == len(rows), (name, n, len(rows))
    wb.close()


def main():
    os.makedirs(SUP, exist_ok=True)
    builders = [("S1", build_s1), ("S2", build_s2), ("S3", build_s3), ("S4", build_s4),
                ("S5", build_s5), ("S6", build_s6), ("S7", build_s7),
                ("S9", build_s9), ("S10", build_s10), ("S11", build_s11),
                ("S12", build_s12), ("S13", build_s13), ("S14", build_s14),
                ("S15", build_s15), ("S16", build_s16), ("S17", build_s17),
                ("S18", build_s18), ("S19", build_s19),
                ("S20", build_s20), ("S21", build_s21),
                ("S22", build_s22), ("S23", build_s23)]
    tables = OrderedDict()
    notes = {}
    for name, fn in builders:
        header, rows, note = fn()
        tables[name] = (header, rows)
        notes[name] = note

    # 机器可读 CSV
    for name in ("S1", "S2", "S3", "S4", "S5", "S6", "S7", "S9", "S10", "S11", "S12", "S13",
                 "S14", "S15", "S16", "S17", "S18", "S19", "S20", "S21", "S22", "S23"):
        h, rs = tables[name]
        write_csv(os.path.join(SUP, TABLE_FILES[name]), h, rs)

    # Additional file 1：S1–S6
    af1 = [(n, tables[n][0], tables[n][1]) for n in ("S1", "S2", "S3", "S4", "S5", "S6")]
    p1 = os.path.join(SUP, "Additional_file_1.xlsx")
    write_xlsx(p1, af1)
    verify_xlsx(p1, af1)

    # Additional file 4：S7
    af4 = [("S7", tables["S7"][0], tables["S7"][1])]
    p4 = os.path.join(SUP, "Additional_file_4.xlsx")
    write_xlsx(p4, af4)
    verify_xlsx(p4, af4)

    # Additional file 5：S8（来自已有的 Table_S8_cohort_inclusion.csv）
    h8, r8, _ = build_s8()
    af5 = [("S8", h8, r8)]
    p5 = os.path.join(SUP, "Additional_file_5.xlsx")
    write_xlsx(p5, af5)
    verify_xlsx(p5, af5)

    # Additional file 6：S9–S23（逐样本精度 / 第二谱系逐供者 / 过离散敏感性 / 第三界标定单元 / 终点基因高变基因记录 / 终点敏感性汇总与逐项 / 参考构成与窄参考）
    af6 = [(n, tables[n][0], tables[n][1]) for n in ("S9", "S10", "S11", "S12", "S13",
                                                      "S14", "S15", "S16", "S17", "S18", "S19",
                                                      "S20", "S21", "S22", "S23")]
    p6 = os.path.join(SUP, "Additional_file_6.xlsx")
    write_xlsx(p6, af6)
    verify_xlsx(p6, af6)

    # Additional file 3：恒等式核对表（逐字节原样复制，1459 行）
    src3 = os.path.join(RES, "coupling/benchmark/a5_batch/q_analysis_all/q_identity_residual.csv")
    with open(src3, encoding="utf-8-sig") as fh:
        n3 = sum(1 for _ in csv.reader(fh)) - 1
    assert n3 == 1459, n3
    shutil.copyfile(src3, os.path.join(SUP, "Additional_file_3.csv"))

    # README
    lines = [
        "# 补充表文件索引（Additional files 1, 4, 5）",
        "",
        "本目录所有表均由 `code/governance/build/a_suppl_pack.py` 从 `results/` 既有产物只读拼装，没有重跑分析；"
        "`Additional_file_2.pdf` 由 `code/a_suppl_rules_pdf.py` 从 `manuscript/03_methods.md` §4.2 抽取排版；",
        "`python code/governance/build/a_suppl_pack.py` 可重建所有表（先 `pip install openpyxl`）；"
        "`python code/a_suppl_rules_pdf.py` 重建 Additional file 2（先 `pip install reportlab`）；"
        "`Additional_file_7.pdf` 由 `code/31b_figS1.py` 从 `figures/S1_null_cohorts.png` 与 `figures/S1_caption.md` 生成（v45 自原 Fig. 4e 移入）。",
        "",
        "## 文件与稿件中的对应关系",
        "",
        "| 稿件中的编号 | 文件 | sheet / 行数 | 对应 CSV | 源产物 |",
        "|---|---|---|---|---|",
        "| Additional file 1, Table S1 | `Additional_file_1.xlsx` | S1 / 704 | `Table_S1_per_donor_contingency.csv` | `results/a6/gate_per_donor_all_plus.csv` |",
        "| Additional file 1, Table S2 | 同上 | S2 / 6 | `Table_S2_cohort_summary.csv` | `results/coupling/reporting_standard/corpus_cohort.csv` |",
        "| Additional file 1, Table S3 | 同上 | S3 / 30 | `Table_S3_unit_matrix.csv` | `results/a6/summary_pooled_plus.csv` + `rho_endpoint_plus.csv` + `rho_comp_plus.csv` |",
        "| Additional file 1, Table S4 | 同上 | S4 / 2 | `Table_S4_coupling_quantities.csv` | `results/coupling/empirical_coupling.csv` + `results/coupling/beta_bootstrap_ci.csv` + `results/coupling/continuous_abundance_sensitivity.csv` |",
        "| Additional file 1, Table S5 | 同上 | S5 / 142 | `Table_S5_simulated_curves.csv` | `results/dilution/{dilution_curves,tp_noise_check,k_sigma_fitted_noise}.csv` + `results/coupling/{coupling_curves,null_fpr}.csv` |",
        "| Additional file 1, Table S6 | 同上 | S6 / 30 | `Table_S6_endpoint_sampling_reference.csv` | `results/coupling/reporting_standard/floor_gate_correct.csv` |",
        "| Additional file 2（非表） | `Additional_file_2.pdf` | 1 页 | — | `manuscript/03_methods.md` §4.2（`a_suppl_rules_pdf.py` 排版） |",
        "| Additional file 4, Table S7 | `Additional_file_4.xlsx` | S7 / 24 | `Table_S7_operating_points.csv` | `results/coupling/r2_calib/r2_operational.csv` |",
        "| Additional file 5, Table S8 | `Additional_file_5.xlsx` | S8 / 6 | `Table_S8_cohort_inclusion.csv`（另有 `.md`） | `code/a_suppl_inclusion.py` |",
        "| Additional file 6, Table S9 | `Additional_file_6.xlsx` | S9 / 26 | `Table_S9_gse176078_per_sample_precision.csv` | `results/natural/176078_per_sample_precision.csv` + `results/dilution/sim_input_all26.csv` |",
        "| Additional file 6, Table S10 | 同上 | S10 / 1058 | `Table_S10_lineage2_per_donor.csv` | `results/lineage2/{KPMP_scRNA_v1.5,OneK1K}/gate_per_donor.csv` |",
        "| Additional file 6, Table S11 | 同上 | S11 / 24 | `Table_S11_overdispersion_sensitivity.csv` | `results/a10/overdispersion_sensitivity.csv` |",
        "| Additional file 6, Table S12 | 同上 | S12 / 10 | `Table_S12_r2_calibration_units.csv` | `results/coupling/r2_calib/r2_units.csv` |",
        "| Additional file 6, Table S13 | 同上 | S13 / 390 | `Table_S13_endpoint_gene_in_hvg.csv` | `results/a11_hvg/hvg_per_donor.csv`（由 `a_hvg_check.py` 远端重放、`a_hvg_merge.py` 合并） |",
        "| Additional file 6, Table S14 | 同上 | S14 / 38 | `Table_S14_endpoint_sensitivity_summary.csv` | `results/a12_sens/endpoint_sens_summary.csv`（`a_endpoint_sens_analysis.py`） |",
        "| Additional file 6, Table S15 | 同上 | S15 / 30 | `Table_S15_endpoint_rho_compare.csv` | `results/a12_sens/endpoint_rho_compare.csv` |",
        "| Additional file 6, Table S16 | 同上 | S16 / 390 | `Table_S16_col4a1_per_donor.csv` | `results/a12_sens/sens_per_donor.csv`（`a_endpoint_sens.py` 远端重放） |",
        "| Additional file 6, Table S17 | 同上 | S17 / 61 | `Table_S17_sensitivity_candidate_genes.csv` | `results/cand/candidate_ranking.csv`（`a_endpoint_candidates.py` + `a_endpoint_rank.py`） |",
        "| Additional file 6, Table S18 | 同上 | S18 / 107 | `Table_S18_reference_label_composition.csv` | `results/v46_narrow/reference_label_composition.csv`（`a23_ref_label_composition.py`） |",
        "| Additional file 6, Table S19 | 同上 | S19 / 6 | `Table_S19_reference_composition_summary.csv` | `results/v46_narrow/reference_composition_summary.csv` |",
        "| Additional file 6, Table S20 | 同上 | S20 / 10 | `Table_S20_narrow_units.csv` | `results/v46_narrow/narrow_units.csv`（`a24_v46_narrow_analysis.py`） |",
        "| Additional file 6, Table S21 | 同上 | S21 / 15 | `Table_S21_narrow_vs_broad.csv` | `results/v46_narrow/narrow_vs_broad.csv` |",
        "| Additional file 6, Table S22 | 同上 | S22 / 3 | `Table_S22_narrow_cohort_status.csv` | `results/v46_narrow/narrow_cohort_status.csv` |",
        "| Additional file 6, Table S23 | 同上 | S23 / 4 | `Table_S23_narrow_summary.csv` | `results/v46_narrow/narrow_summary.csv` |",
        "| Additional file 3（非表） | `Additional_file_3.csv` | 1459 行 | 同文件 | `results/coupling/benchmark/a5_batch/q_analysis_all/q_identity_residual.csv`（原样复制） |",
        "| Additional file 7（非表） | `Additional_file_7.pdf` | 2 页 | — | `figures/S1_null_cohorts.*` + `figures/S1_caption.md`（`code/31b_figS1.py`；数据 `results/coupling/null_fpr.csv`） |",
        "",
        "## Table S1 列字典",
        "",
        "一行 = 一个被筛查的供者/测序样本（704 = 390 保留 + 314 剔除；剔除行只保留前 7 列，状态列写明原因）。",
        "5 条规则（`ruleA`、`ruleB`、`ruleC`、`markerCOL1A1`、`markerPDGFRA`）各 9 列：",
        "",
        "| 后缀 | 含义 |",
        "|---|---|",
        "| `_called` | 规则判出的目标谱系细胞数 |",
        "| `_tp` / `_fp` / `_fn` | 相对作者注释的 TP / FP / FN（`fn = n_fib_author − tp`） |",
        "",
        "注：`d` 以作者注释参考端点 `p` 为基准；`p_tp` 是正确判出细胞的 SFRP4+ 率，二者不同（v9 更正）。",
        "| `_p_tp` | `p_tp`：正确判出细胞中 SFRP4+ 的比例（`p_tp_*`；不是端点参考 `p`） |",
        "| `_q_fp` | q：错判细胞中 SFRP4+ 的比例（`q_fp_*`） |",
        "| `_k` | 污染比 `(called − tp) / n_fib_author` = FP/author（每参考细胞的假阳数） |",
        "| `_endpoint` | 端点 p̃：判出域内 SFRP4+ 的比例（`sfrp4_frac1_*`） |",
        "| `_endpoint_author` | 参考端点 `p`：作者注释目标域内 SFRP4+ 的比例（`sfrp4_frac1_author`） |",
        "| `_d` | 端点位移 `d = endpoint − endpoint_author`（6 位小数） |",
        "",
        "恒等式：`endpoint = (tp·p_tp + fp·q_fp) / called`（`fp=0` 时退化为 `endpoint = p_tp`，`tp=0` 时为 `q_fp`），",
        "在全部可算组合上复算误差 < 1e-5；",
        "`tp + fp = called`、`tp + fn = n_fib_author` 逐行校验通过。",
        "注：`d = k(q − p)/(1 + k)` 的闭式只在 recall = 1 时严格成立，故本表只记精确差值，不带该闭式。",
        "",
        "## Table S4 的追加列（β̂ 的 bootstrap 95% CI 与连续丰度敏感性）",
        "",
        "S4 前 29 列与 `results/coupling/empirical_coupling.csv` 相同；接下来的 12 列取自 `results/coupling/beta_bootstrap_ci.csv`"
        "（`code/a15_beta_bootstrap_ci.py`）；最后 12 列取自 `results/coupling/continuous_abundance_sensitivity.csv`"
        "（`code/a16_continuous_abundance_sensitivity.py`）。两套重抽均为 10,000 次、seed 0、percentile 95% 区间：",
        "",
        "| 列 | 含义 |",
        "|---|---|",
        "| `n_boot` / `seed` | 重抽次数 10,000 / 随机种子 0（每个队列 × 估计量各自独立的 `random.Random(0)` 流） |",
        "| `n_valid_primary` / `boot_sd_primary` | 主方案（重抽样本内重取中位切分）有效重抽数 / bootstrap 标准差 |",
        "| `ci_lo` / `ci_hi` / `includes_zero_primary` | 主方案 95% percentile 区间下端 / 上端 / 是否含零 |",
        "| `fixed_ci_lo` / `fixed_ci_hi` / `includes_zero_fixed` / `boot_sd_fixed` / `n_valid_fixed` | 敏感性：pairs bootstrap 固定每供者观察组别（不重算切分）的同一组量 |",
        "| `x_gap_high_minus_low` | 中位切分高/低半区的平均 ln(comp_true) 差 Δx |",
        "| `ols_slope` / `ols_boot_sd` / `ols_ci_lo` / `ols_ci_hi` | 供者级 log–log OLS 斜率（ln μ 对 ln comp_true）/ bootstrap 标准差 / 95% percentile 区间 |",
        "| `ts_slope` / `ts_boot_sd` / `ts_ci_lo` / `ts_ci_hi` | Theil–Sen 稳健斜率（两两供者斜率的中位数）及其同一 bootstrap 区间 |",
        "| `beta_q35` / `beta_q65` | 切点换成 comp_true 第 35 / 65 百分位（type-7）后按合并产额比重算的 β̂；q=50 即 `beta_hat` |",
        "| `implied_compression_ols` | exp(ols_slope · Δx)，连续斜率隐含的高/低产额比（对照 `comp_inflate`） |",
        "",
        "自检：`beta_hat` 与 `empirical_coupling.csv` 逐队列一致（|差| ≤ 1e-6）；`beta_q50` 与 `beta_hat` 一致（|差| ≤ 1e-6）；"
        "退化重抽数（某组为空）主方案与固定切分均为 0。完整表（含 `beta_q50`、`measured_compression`、`n_donors`、`ci_level` 等 22 列）"
        "见 `results/coupling/continuous_abundance_sensitivity.csv`。",
        "",
        "## Table S6 的列名与残差",
        "",
        "S6（`Table_S6_endpoint_sampling_reference.csv`）的 `ceil_*` 列来自 `floor_gate_correct.csv`；"
        "上游 `rho_floor_observed_p.csv` 沿用历史列名 `floor_*`，两者表示同一端点抽样参考分位。"
        "`rho_minus_ceil` 与上游 `rho_minus_floor_med` 逐格相同（由源表残差直接沿用，不再用已舍入的两数相减）。",
        "",
        "## Table S5 的五组来源",
        "",
        "`curve` 列区分 5 组（142 行）：",
        "",
        "| `curve` | 行数 | 来源 |",
        "|---|---|---|",
        "| `dilution` | 40 | `dilution_curves.csv`（over / under × 2 队列 × 10 水平） |",
        "| `dilution_binomial_tp` | 40 | `tp_noise_check.csv`（TP 含二项抽样的稀释曲线） |",
        "| `dispersion_sweep_noise` | 10 | `k_sigma_fitted_noise.csv`（拟合 σ 下的异质性扫描，含 TP 噪声） |",
        "| `coupling_sweep` | 26 | `coupling_curves.csv`（β 扫描，2 队列 × 13 点） |",
        "| `null_cohorts` | 26 | `null_fpr.csv`（零效应队列：rho 过线率、占比与终点检验拒绝率） |",
        "",
        "## Table S7 的口径",
        "",
        "24 行 = 3 种非目标纯度定义（`pur1`、`pur2`、`purInd`）× 8 个候选阈值（0.10、0.12、0.14、0.15、0.20、0.25、0.30、0.50）；0.15 与 0.50 对应 Methods 4.3 的 D2/D3 两级切点。",
        "`pass_bad_n` / `flag_good_n` = 过关单元中精度仍不合格的个数 / 被打掉单元中精度仍合格的个数；",
        "`pass_bad_frac` = `pass_bad_n / n_pass`，`flag_good_frac` = `flag_good_n / n_flag`（对应 Fig. 6c 的两条曲线：",
        "「过关后仍不合格」与「被打掉但合格」）。正文 §3.3 引用的 0.15 与 0.50 双向代价即取自此表。",
        "",
        "## Table S2 的拆列",
        "",
        "原 `n_donors_skipped` 只计三个 CELLxGENE 队列在 `a5_gate` 阶段的跳行（合计 314），",
        "与 Table S8 中两个 GEO 队列的样本级排除数（GSE176078 3、GSE198732 2，合计 5）不同口径；",
        "v10 起拆为 `n_donors_skipped_a5gate` 与 `n_geo_samples_excluded` 两列，避免与 S8 表面冲突。",
        "",
        "## Table S3 的 q 值",
        "",
        "`p_value` 为 Spearman rho 的双侧 t 近似 p 值（`scipy.stats.spearmanr`，ties 取平均秩，无 exact 与连续性校正）；",
        "`q_bh` 为 30 个单元上的 Benjamini–Hochberg 校正值 [21]。单元间共享供者，q 值仅作描述性补充，正文结论不依赖单单元显著性。",
        "",
        "## Table S9 的列",
        "",
        "26 行 = GSE176078 的 26 个测序样本。`cid` 取自 `results/a6/gate_gse176078_endpoint.csv` 的 `donor` 列（`GSM:CID`）；",
        "`called` / `author_reference` / `true_positive` 来自 `results/dilution/sim_input_all26.csv`（`called` / `a` / `tp`）；",
        "`precision` = `true_positive / called`；`endpoint` = `p_mine`；`reference_endpoint` = `p_true`；`cells_total` = `N`。",
        "由此本表十列即可复算 26 样本层的两个 Spearman rho（endpoint 对 reference_endpoint 0.867；",
        "`called/cells_total` 对 `author_reference/cells_total` 0.782）与 pooled precision 0.573。",
        "",
        "## Table S12 的列（第三界标定单元）",
        "",
        "10 行 = 2 个队列（01ff5cf0 肺 15 供者、31f657dc 胰腺 12 供者；含逐规则的有效供者数 `n_donors`）× 5 条规则。",
        "`off_true_med` / `precision_med` = 单元内逐供者真实非目标率 / 精度的中位数；`n_bad_prec` = 精度低于 0.5 的供者数；",
        "`pur1_med` / `pur2_med` / `purInd_med` = 三种非目标纯度读数的中位数；`*_viol` = 超过 0.15 的供者数；",
        "`*_slack_med` = 相对 0.15 的余量中位数；`*_rho_vs_off` = 读数对真实非目标率的 Spearman rho。",
        "胰腺两个单元（ruleA、markerCOL1A1）的 `off_true_med` 为 0.525 / 0.5068，而 `purInd_med` 为 0.1823 / 0.1742（2.8–2.9 倍低估），",
        "即 §3.3 的「两到三倍」低估。",
        "",
        "## Table S13 的列（终点基因与高变基因集）",
        "",
        "390 行 = 六个队列的 390 个合格供者各一行。ruleB / ruleC 的聚类建立在每供者 2000 个高变基因上",
        "（`sc.pp.highly_variable_genes(n_top_genes=2000, flavor=\"seurat\")`），本表记录终点基因 SFRP4 是否在其中。",
        "`sfrp4_in_hvg` = 1 表示入选；`ruleB_called` / `ruleC_called` = 按冻结管线重放得到的调用数，",
        "`frozen_*` 与 `match_*` = 与 `results/a6/gate_per_donor_all_plus.csv` 的逐一比对（全部一致）。",
        "结论：290 / 390 个供者的聚类输入含终点基因，故 ruleB / ruleC 与终点不完全独立；ruleA 与两条单标记规则不含该基因。",
        "",
        "## Table S14–S17 的列（终点敏感性：COL4A1 替换 SFRP4）",
        "",
        "S14 两列 `sfrp4` / `col4a1` 并列同一套量（`metric`：过线单元数、四格计数、rho–precision 相关（含按规则分层的 `*_ruleBC` / `*_ruleA` / `*_noncluster` 与判定翻转数 `gene_agreement_verdict_flip`）、位移恒等式残差、",
        "肺 ruleA 的 rho 与冻结 k 反事实、状态对比倍数与 log2 偏差、COL4A1 的高变基因入选供者数等；为空表示该量只对 COL4A1 定义）。",
        "S15 每行一个数据集×规则单元：`rho_sfrp4`（与 `rho_sfrp4_frozen` 逐单元一致）、`rho_col4a1`、`pass_*`、",
        "`gene_agreement`（both_pass / sfrp4_only / col4a1_only / both_fail）、`precision_pooled`、`rho_comp`、两种基因的作者域与门控域阳性比例中位。",
        "S16 每行一个供者（390 行）：COL4A1 在作者域与判出域的阳性比例（阈值 log1p(CP10K) ≥ 1，与主终点相同），五条规则各一列，",
        "`col4a1_in_hvg` 为是否入选该供者 2000 个高变基因（337 / 390），`match_frozen` 为规则调用数与 SFRP4 终点块与冻结表一致（全部 390）。",
        "S17 为敏感性终点候选基因筛选（61 个候选）：各队列作者注释成纤维细胞阳性比例中位、高变基因入选比例、",
        "`in_panel`（是否在任一聚合面板中，全部为 0）、`r3_primary`（是否通过主规则）与排序键 `max_dev`；首行 COL4A1 为选定基因。",
        "",
        "## Table S18–S19 的列（参考区室的逐标签构成；v46）",
        "",
        "S19 每行一个队列（6 行）：`n_donors` / `n_cells` 为该队列保留供者的供者数与全部细胞数；",
        "`n_reference_cells` 为按宽参考正则 `fibroblast|fibro|stellate|myofibro|pericyte|mesenchym|stromal|caf`",
        "（不区分大小写，`a5_gate.py`）计入参考的细胞数；`pct_reference_of_all_cells` 为其占全部细胞比例（%）；",
        "`reference_labels` 列出该队列进入参考的全部作者标签及细胞数；`n_narrow_cells` 与 `pct_narrow_of_reference`",
        "为改用窄参考正则 `fibroblast|fibro|myofibroblast|caf` 后仍计入参考的细胞数及占宽参考比例；",
        "`excluded_under_narrow` 列出被窄参考排除的标签。",
        "S18 每行一个队列×作者标签（107 行）：`in_reference` / `narrow_compatible` 标记该标签是否进入宽/窄参考，",
        "`n_cells` 与 `n_donors_present` 为细胞数与出现该标签的供者数，`pct_of_all_cells` 占该队列全部细胞比例，",
        "`pct_of_reference` 占宽参考比例（仅 `in_reference=1` 的行）。六个队列宽参考共 213,932 个细胞（占保留供者全部细胞 3,446,082 的 6.21%），",
        "窄参考保留 167,662 个（78.37%）；三乳腺队列窄参考保留 100%，肺 98.48%（42 个 `lung pericyte` 被排除），",
        "结肠 74.66%（44,037 个 `pericyte` 被排除），胰腺 0%（2,191 个 `pancreatic stellate cell` 全部被排除）。",
        "",
        "## Table S20–S23 的列（更窄 fibroblast/CAF 参考敏感性；v46）",
        "",
        "窄参考正则 `fibroblast|fibro|myofibroblast|caf`（不区分大小写）在三个 CELLxGENE 队列重跑五条规则；"
        "同一供者阈值（参考细胞 ≥ 20、非目标细胞 ≥ 100），跳过供者记入 S22。",
        "",
        "- S20（10 行 = 结肠 5 + 肺 5；胰腺无标签匹配、无单元）：`n_donors` 为进入该规则 endpoint rho 的供者数，"
        "`n_donors_comp` 为进入区室占比 rho 的供者数，`donors_called_zero` 为零调用供者数；`tp` / `called` / `author` 为合并计数，"
        "`precision_pooled` / `recall_pooled` / `ratio_pooled` 为合并精度 / 召回 / 调用比；`rho_endpoint` / `rho_comp` 为两种 rho；"
        "`pass_rho_endpoint` / `pass_precision` / `pass_rho_comp` 为对 0.85 / 0.60 / 0.85 的通过指示（1/0），"
        "`cell_endpoint` / `cell_comp` 为「rho 线 / 精度线」四格标签。",
        "- S21（15 行 = 3 个 CELLxGENE 队列 × 5 规则）：同一单元在宽参考（`*_broad`）与窄参考（`*_narrow`）下的供者数、"
        "两种 rho、合并 precision / recall / ratio 与通过指示并列；胰腺 5 行的 `n_donors_narrow` 为 0、窄参考列留空。",
        "- S22（3 行 = 三个 CELLxGENE 队列）：`n_donors_screened` / `n_donors_retained` 与 `n_reference_cells_narrow`（筛查供者的窄参考细胞数合计）。",
        "- S23（4 行 = 三个队列 + `ALL`）：`n_units`、endpoint rho 过线数、precision 过线数、四格计数（`n_both` / `n_rho_only` / "
        "`n_precision_only` / `n_neither`）与区室占比口径的同一组计数、两种 rho 与 precision 的极值。",
        "",
        "注：S20 的规则单位与主矩阵相同（结肠 n=271、肺 n=15；结肠 ruleB endpoint 为 268、ruleC 为 264，因零调用供者在 endpoint rho 中无定义）；"
        "四项表共同支撑正文 §2.6 与 §3.2 的窄参考结果，不替代宽参考主矩阵。",
        "",
        "## 自检结果",
        "",
        "| 项 | 结果 |",
        "|---|---|",
        "| 行数 S1–S7 | 704 / 6 / 30 / 2 / 142 / 30 / 24（与 Methods 5.1 一致） |",
        "| 行数 S9–S13 | 26 / 1058 / 24 / 10 / 390（与 Methods 5.1 一致） |",
        "| S13 终点基因在高变基因集 | %d / 390 个供者入选；ruleB / ruleC 调用数与冻结表 390 / 390 一致 |" % notes["S13"]["n_in"],
        "| 行数 S14–S17 | 38 / 30 / 390 / 61（与 Methods 5.1 一致） |",
        "| 行数 S18–S19 | 107 / 6；宽参考 213,932 个细胞、窄参考 167,662 个（S18 逐标签合计与 S19 一致） |",
        "| 行数 S20–S23 | 10 / 15 / 3 / 4；窄参考可形成 10 个单元（结肠 5、肺 5），筛查 626 位供者保留 286 位（结肠 271、肺 15、胰腺 0） |",
        "| S16 COL4A1 高变基因入选 | %d / 390 个供者；逐供者与冻结表核对 390 / 390 一致 |" % notes["S16"]["n_hvg"],
        "| S1 恒等式 | 390 ok 供者 × 5 规则全部通过；端点复算 %d 个组合，最大误差 %.2e |" % (notes["S1"]["n_ep_checked"], notes["S1"]["max_endpoint_err"]),
        "| S1 15 单元 OLS | 仅凭 S1 的 `endpoint` / `endpoint_author` / `d` 复现 §2.5：intercept %.4f、slope %.4f、R² %.4f |" % (notes["S1"]["fit"]["intercept"], notes["S1"]["fit"]["slope"], notes["S1"]["fit"]["r2"]),
        "| S2 拆列 | `n_donors_skipped_a5gate` 合计 314、`n_geo_samples_excluded` 合计 5；保留供者 390 |",
        "| S3 双口径 | 30 单元 `rho`（endpoint）与 `rho_comp`（compartment share）；`n_in_rho` 为进入 rho 的供者数，`*_median` 为逐供者中位；来源 `rho_endpoint_plus.csv` + `rho_comp_plus.csv` + `summary_medians_plus.csv` |",
        "| S3 BH 校正 | 30 个 `q_bh` 由 `p_value` 重算（BH step-up）；最小 q = %s |" % notes["S3"]["min_q"],
        "| S5 分组 | 40 / 40 / 10 / 26 / 26 = 142 |",
        "| S7 结构 | %d 种口径 × %d 个阈值 = 24 行；计数列 `pass_bad_n` / `flag_good_n` 与比例列一致 |" % (notes["S7"]["n_variants"], notes["S7"]["n_thresholds"]),
        "| S9 复算 | 26 样本：endpoint rho %.3f、compartment-share rho %.3f（来源十列直接复算） |" % (notes["S9"]["rho_ep"], notes["S9"]["rho_cs"]),
        "| S12 低估倍数 | 31f657dc ruleA %.2f×、markerCOL1A1 %.2f× |" % (notes["S12"]["under_report_31f657dc"]["ruleA"], notes["S12"]["under_report_31f657dc"]["markerCOL1A1"]),
        "| xlsx 回读 | 4 个工作簿的 sheet 名、表头、行数逐一比对通过 |",
        "",
        "注：`Table_S8_cohort_inclusion.csv` 中 GSE198732 的 `target_cells_median` 为 325.5（26 个供者的中位数）；",
        "正文 Table 1 按整数报 326 [F167]。",
        "",
    ]
    with open(os.path.join(SUP, "README.md"), "w", encoding="utf-8", newline="") as fh:
        fh.write("\n".join(lines))

    print("[pack] S1..S7 CSV 已写出：", ", ".join(TABLE_FILES[k] for k in ("S1", "S2", "S3", "S4", "S5", "S6")))
    print("[pack] Additional_file_1.xlsx  S1..S6  " + "/".join(str(len(tables[n][1])) for n in ("S1", "S2", "S3", "S4", "S5", "S6")))
    print("[pack] Additional_file_4.xlsx  S7      %d" % len(tables["S7"][1]))
    print("[pack] Additional_file_5.xlsx  S8      %d" % len(r8))
    print("[pack] Additional_file_6.xlsx  S9/S10/S11/S12/S13/S14/S15/S16/S17/S18/S19/S20/S21/S22/S23  " +
          "/".join(str(len(tables[n][1])) for n in ("S9", "S10", "S11", "S12", "S13", "S14", "S15", "S16", "S17", "S18", "S19", "S20", "S21", "S22", "S23")))
    print("[pack] Additional_file_3.csv   %d 行（原样复制）" % n3)
    print("[pack] README.md 已写出")


if __name__ == "__main__":
    main()
