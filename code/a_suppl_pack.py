#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
补齐附加文件：Additional file 1（S1–S6）、Additional file 4（S7）、Additional file 5（S8）。

只读既有产物，不重跑任何分析、不改 results/ 下任何文件：
  S1  results/a6/gate_per_donor_all_plus.csv        逐供者列联与位移（704 行 = 390 保留 + 314 剔除）
  S2  results/coupling/reporting_standard/corpus_cohort.csv   队列级汇总（6 行）
  S3  results/a6/summary_pooled_plus.csv + rho_endpoint_plus.csv + rho_comp_plus.csv  30 单元矩阵（rho 双口径）
  S4  results/coupling/empirical_coupling.csv       耦合量（2 行）
  S5  dilution/dilution_curves.csv (40) + dilution/tp_noise_check.csv (40)
      + dilution/k_sigma_fitted_noise.csv (10) + coupling/coupling_curves.csv (26)
      + coupling/null_fpr.csv (26)                  = 142 行
  S6  results/coupling/reporting_standard/floor_gate_correct.csv  端点抽样参考重采样（30 行）
  S7  results/coupling/r2_calib/r2_operational.csv  第三界操作点（18 行 = 3 种口径 × 6 个阈值）
  S8  supplementary/Table_S8_cohort_inclusion.csv   各队列样本数与剔除理由（已有）

输出：
  supplementary/Additional_file_1.xlsx   sheets: S1..S6
  supplementary/Additional_file_4.xlsx   sheet : S7
  supplementary/Additional_file_5.xlsx   sheet : S8
  supplementary/Table_S1..S7_*.csv       与 xlsx 同内容的机器可读版
  supplementary/README.md                文件映射、列字典与自检结果

自检：
  1) 各表行数等于 Methods 5.1 声明值（704 / 6 / 30 / 2 / 142 / 30 / 18）；
  2) S1 逐供者：tp + fp == called，tp + fn == n_fib_author（390 个 ok 供者 × 5 规则）；
  3) S1 端点恒等式：endpoint == (tp*p_tp + fp*q_fp)/called（fp=0 时 endpoint == p_tp）；
  4) S3 的 30 个单元键与 rho_endpoint_plus.csv、rho_comp_plus.csv 一一对应（rho 与 rho_comp 双列）；
  5) S5 五组行数恰为 40/40/10/26/26；
  6) 写出的 xlsx 逐 sheet 重新读回：sheet 名、表头、行数一致。
"""
import csv
import os
import shutil
from collections import OrderedDict

from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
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
                       f"{t}_endpoint", f"{t}_d"]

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
                d = ""
                if ep != "" and p != "":
                    d = round(float(ep) - float(p), 6)
                n_id_checked += 1
                rec.update({
                    f"{t}_called": str(called), f"{t}_tp": str(tp),
                    f"{t}_fp": str(fp), f"{t}_fn": str(fn),
                    f"{t}_p_tp": p, f"{t}_q_fp": q, f"{t}_k": k,
                    f"{t}_endpoint": ep,
                    f"{t}_d": ("%.6f" % d) if d != "" else "",
                })
        out.append({h: rec.get(h, "") for h in out_header})
    assert n_id_checked == 390 * 5, n_id_checked
    assert max_ep_err < 1e-5, max_ep_err
    return out_header, out, {"n_ok": len(ok), "n_rules": len(RULES),
                             "n_ep_checked": n_ep_checked,
                             "max_endpoint_err": max_ep_err}


# ------------------------------------------------------------------ S2
def build_s2():
    header, rows = read("coupling/reporting_standard/corpus_cohort.csv")
    assert len(rows) == 6, len(rows)
    return header, rows, {}


# ------------------------------------------------------------------ S3
def build_s3():
    _, pooled = read("a6/summary_pooled_plus.csv")
    _, rho = read("a6/rho_endpoint_plus.csv")
    _, rcomp = read("a6/rho_comp_plus.csv")
    rho_map = {(r["dataset"], r["rule"]): r for r in rho}
    rc_map = {(r["dataset"], r["rule"]): r for r in rcomp}
    assert len(pooled) == 30 and len(rho) == 30 and len(rcomp) == 30
    assert {(r["dataset"], r["rule"]) for r in pooled} == set(rho_map) == set(rc_map)
    header = ["dataset", "rule", "rule_name", "n_donors", "n_donors_ok",
              "rho", "rho_comp", "p_value", "precision_pooled", "recall_pooled", "ratio_pooled",
              "tp", "called", "author", "fp", "fn", "fp_share", "fn_share",
              "donors_called_zero"]
    out = []
    for r in pooled:
        rr = rho_map[(r["dataset"], r["rule"])]
        rc = rc_map[(r["dataset"], r["rule"])]
        assert rr["n_donors"] == rc["n_donors"], (r["dataset"], r["rule"])
        rec = {
            "dataset": r["dataset"], "rule": r["rule"], "rule_name": r["rule_name"],
            "n_donors": r["n_donors"], "n_donors_ok": r["n_donors_ok"],
            "rho": rr["rho"], "rho_comp": rc["rho_comp"], "p_value": rr["p_value"],
            "precision_pooled": r["precision_pooled"],
            "recall_pooled": r["recall_pooled"], "ratio_pooled": r["ratio_pooled"],
            "tp": r["tp"], "called": r["called"], "author": r["author"],
            "fp": r["fp"], "fn": r["fn"], "fp_share": r["fp_share"],
            "fn_share": r["fn_share"], "donors_called_zero": r["donors_called_zero"],
        }
        out.append(rec)
    return header, out, {}


# ------------------------------------------------------------------ S4
def build_s4():
    header, rows = read("coupling/empirical_coupling.csv")
    assert len(rows) == 2, len(rows)
    return header, rows, {}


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
    assert len(rows) == 18, len(rows)
    n_t = len({r["t"] for r in rows})
    n_v = len({r["variant"] for r in rows})
    assert n_t * n_v == 18, (n_t, n_v)
    return header, rows, {"n_variants": n_v, "n_thresholds": n_t}


# ------------------------------------------------------------------ S8
def build_s8():
    path = os.path.join(SUP, "Table_S8_cohort_inclusion.csv")
    header, rows = read_abs(path)
    assert len(rows) == 6, len(rows)
    return header, rows, {}


# ------------------------------------------------------------------ 写盘与核验
TABLE_FILES = {
    "S1": "Table_S1_per_donor_contingency.csv",
    "S2": "Table_S2_cohort_summary.csv",
    "S3": "Table_S3_unit_matrix.csv",
    "S4": "Table_S4_coupling_quantities.csv",
    "S5": "Table_S5_simulated_curves.csv",
    "S6": "Table_S6_endpoint_sampling_reference.csv",
    "S7": "Table_S7_operating_points.csv",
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
                ("S5", build_s5), ("S6", build_s6), ("S7", build_s7)]
    tables = OrderedDict()
    notes = {}
    for name, fn in builders:
        header, rows, note = fn()
        tables[name] = (header, rows)
        notes[name] = note

    # 机器可读 CSV
    for name in ("S1", "S2", "S3", "S4", "S5", "S6", "S7"):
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
        "本目录所有表均由 `code/a_suppl_pack.py` 从 `results/` 既有产物只读拼装，没有重跑分析；"
        "`Additional_file_2.pdf` 由 `code/a_suppl_rules_pdf.py` 从 `manuscript/03_methods.md` §4.2 抽取排版；",
        "`python code/a_suppl_pack.py` 可重建所有表（先 `pip install openpyxl`）；"
        "`python code/a_suppl_rules_pdf.py` 重建 Additional file 2（先 `pip install reportlab`）。",
        "",
        "## 文件与稿件中的对应关系",
        "",
        "| 稿件中的编号 | 文件 | sheet / 行数 | 对应 CSV | 源产物 |",
        "|---|---|---|---|---|",
        "| Additional file 1, Table S1 | `Additional_file_1.xlsx` | S1 / 704 | `Table_S1_per_donor_contingency.csv` | `results/a6/gate_per_donor_all_plus.csv` |",
        "| Additional file 1, Table S2 | 同上 | S2 / 6 | `Table_S2_cohort_summary.csv` | `results/coupling/reporting_standard/corpus_cohort.csv` |",
        "| Additional file 1, Table S3 | 同上 | S3 / 30 | `Table_S3_unit_matrix.csv` | `results/a6/summary_pooled_plus.csv` + `rho_endpoint_plus.csv` + `rho_comp_plus.csv` |",
        "| Additional file 1, Table S4 | 同上 | S4 / 2 | `Table_S4_coupling_quantities.csv` | `results/coupling/empirical_coupling.csv` |",
        "| Additional file 1, Table S5 | 同上 | S5 / 142 | `Table_S5_simulated_curves.csv` | `results/dilution/{dilution_curves,tp_noise_check,k_sigma_fitted_noise}.csv` + `results/coupling/{coupling_curves,null_fpr}.csv` |",
        "| Additional file 1, Table S6 | 同上 | S6 / 30 | `Table_S6_endpoint_sampling_reference.csv` | `results/coupling/reporting_standard/floor_gate_correct.csv` |",
        "| Additional file 2（非表） | `Additional_file_2.pdf` | 1 页 | — | `manuscript/03_methods.md` §4.2（`a_suppl_rules_pdf.py` 排版） |",
        "| Additional file 4, Table S7 | `Additional_file_4.xlsx` | S7 / 18 | `Table_S7_operating_points.csv` | `results/coupling/r2_calib/r2_operational.csv` |",
        "| Additional file 5, Table S8 | `Additional_file_5.xlsx` | S8 / 6 | `Table_S8_cohort_inclusion.csv`（另有 `.md`） | `code/a_suppl_inclusion.py` |",
        "| Additional file 3（非表） | `Additional_file_3.csv` | 1459 行 | 同文件 | `results/coupling/benchmark/a5_batch/q_analysis_all/q_identity_residual.csv`（原样复制） |",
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
        "| `_p_tp` | p：正确判出细胞中 SFRP4+ 的比例（`p_tp_*`） |",
        "| `_q_fp` | q：错判细胞中 SFRP4+ 的比例（`q_fp_*`） |",
        "| `_k` | 污染比 `(called − tp) / n_fib_author` |",
        "| `_endpoint` | 端点 p̃：判出域内 SFRP4+ 的比例（`sfrp4_frac1_*`） |",
        "| `_d` | 端点位移 `d = endpoint − p_tp`（6 位小数） |",
        "",
        "恒等式：`endpoint = (tp·p_tp + fp·q_fp) / called`（`fp=0` 时退化为 `endpoint = p_tp`，`tp=0` 时为 `q_fp`），",
        "在全部可算组合上复算误差 < 1e-5；",
        "`tp + fp = called`、`tp + fn = n_fib_author` 逐行校验通过。",
        "注：`d = k(q − p)/(1 + k)` 的闭式只在 recall = 1 时严格成立，故本表只记精确差值，不带该闭式。",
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
        "| `null_cohorts` | 26 | `null_fpr.csv`（零偏置队列的假证书率） |",
        "",
        "## Table S7 的口径",
        "",
        "18 行 = 3 种非目标纯度定义（`pur1`、`pur2`、`purInd`）× 6 个候选阈值（0.10、0.12、0.14、0.15、0.20、0.25）。",
        "`pass_bad_frac` = 过关单元里仍不合格的比例（对应 Fig. 6c 的「still bad after passing」），",
        "`flag_good_frac` = 被打掉单元里其实合格的比例（对应「good but discarded」）。",
        "只为图注提供数值，正文不引用。",
        "",
        "## 自检结果",
        "",
        "| 项 | 结果 |",
        "|---|---|",
        "| 行数 S1–S7 | 704 / 6 / 30 / 2 / 142 / 30 / 18（与 Methods 5.1 一致） |",
        "| S1 恒等式 | 390 ok 供者 × 5 规则全部通过；端点复算 %d 个组合，最大误差 %.2e |" % (notes["S1"]["n_ep_checked"], notes["S1"]["max_endpoint_err"]),
        "| S3 双口径 | 30 单元 `rho`（endpoint）与 `rho_comp`（compartment share）同供者集；来源 `rho_endpoint_plus.csv` + `rho_comp_plus.csv` |",
        "| S5 分组 | 40 / 40 / 10 / 26 / 26 = 142 |",
        "| S7 结构 | %d 种口径 × %d 个阈值 = 18 行 |" % (notes["S7"]["n_variants"], notes["S7"]["n_thresholds"]),
        "| xlsx 回读 | 3 个工作簿的 sheet 名、表头、行数逐一比对通过 |",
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
    print("[pack] Additional_file_3.csv   %d 行（原样复制）" % n3)
    print("[pack] README.md 已写出")


if __name__ == "__main__":
    main()
