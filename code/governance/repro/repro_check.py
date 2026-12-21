#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""全闸门第 6 步：在独立目录中重跑关键分析，并与冻结 md5 比对；同时做独立复算（三态）。

为什么单独一个脚本
------------------
`gate.sh` / `release.sh` 只检查「数字有没有被改、正文引用对不对」；它们不回答
「这些表还能不能从输入重新算出来、算出来是否同一字节」。本脚本把这件事做成
**只写独立目录**的可重复运行检查，避免一边验证一边覆盖 `results/` 冻结产物。

它做两件事
----------
A. 重跑（re-run，字节级）：把 `code/`、`configs/`、`results/` 拷进 `<outdir>/sandbox/`，
   删掉待检产物后按原参数重跑脚本；重跑产物与 `freeze_manifest.json` 的冻结 md5 比对。
   - 默认固定中间产物层（--stage fixed）：a8、a9、a10、a11、a15、a16，输入是已冻结的
     `results/` 表，纯重算（a9/a10 需 numpy；缺失则该步记为 na 并写明原因）。
   - 原始输入层（--stage raw 或 all，需 --raw-dir 指向含 h5ad 的目录）：a13×2 + a14
     对 KPMP / OneK1K 两个 h5ad 从头跑五规则门控与汇总；需要 anndata/scanpy/numpy，
     且 raw 文件 md5 必须与 `configs/lineage2_panels_frozen.json` 的 `file_md5` 一致。
     任何一项不满足都诚实记为 na / 失败，不伪装通过。
B. 独立复算（independent check，三态）：不调用原分析脚本，直接从更低一层的冻结表
   用另一份实现重算关键量，与冻结汇总表逐项比对（一致 / 不一致 / na）：
   - IC1 a6 30 单元：由 `gate_per_donor_all_plus.csv` 重算 pooled precision/recall/ratio
     与终点 rho，对 `summary_pooled_plus.csv` / `rho_endpoint_plus.csv`；
   - IC2 lineage2 10 单元：由两个 `gate_per_donor.csv` 重算 pooled 三项与两种 rho、
     供者计数，对 `summary_lineage2_units.csv`；IC3 由 units 表重算决策四格与三种比率，
     对 `decision_lineage2_counts.csv`；
   - IC4 耦合与连续敏感性：由 `coupling_input_per_sample.csv` 重算 β̂、exp(2β)、
     OLS/Theil–Sen 斜率、x_gap、隐含压缩、q35/q50/q65 切分 β，对
     `empirical_coupling.csv`、`beta_bootstrap_ci.csv`、`continuous_abundance_sensitivity.csv`，
     并核对 CI 次序、包含零标记、n_valid+n_degenerate==n_boot 等恒等式。

所有产物都写在 --outdir 下（默认 `_repro_check/`，不得指向 `results/`）：
  <outdir>/sandbox[_N]/          重跑沙箱（仓内副本；每次新建、不删旧目录，不会回写真实 results/）
  <outdir>/logs/<step>.log       各步 stdout/stderr
  <outdir>/repro_report.csv      字节级重跑比对（含 frozen_md5 / rerun_md5）
  <outdir>/independent_check.csv 独立复算逐项比对
  <outdir>/summary.json          计数与元数据

用法（在 paperA_xfer_diagnosis/ 下）
-------------------------------------
    python code/governance/repro/repro_check.py --outdir _repro_check
    python code/governance/repro/repro_check.py --outdir _repro_check --stage all --raw-dir raw --workers 8
    python code/governance/repro/repro_check.py --outdir _repro_check --steps a15,a16
退出码：0 无不一致/失败（na 会显著列出）；1 有 不一致 或 失败；2 参数/环境错误。
"""
import argparse
import csv
import hashlib
import json
import math
import os
import random
import shutil
import statistics
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]   # code/governance/repro/repro_check.py -> 仓库根
MANIFEST = ROOT / "freeze_manifest.json"

# ------------------------------------------------------------------ 固定层步骤
FIXED_STEPS = [
    ("a8", "code/a8_decision_table.py", [],
     ["a8/decision_table.csv", "a8/decision_metrics.csv", "a8/threshold_sensitivity.csv"]),
    ("a9", "code/a9_unit_sensitivity.py", ["numpy"],
     ["a9/cohort_level.csv", "a9/leave_one_out.csv", "a9/bootstrap.csv", "a9/donor_weight.csv"]),
    ("a10", "code/a10_overdispersion_sensitivity.py", ["numpy"],
     ["a10/overdispersion_sensitivity.csv"]),
    ("a11", "code/a11_prevalence_check.py", [],
     ["a11/literature_cutoffs.csv"]),
    ("a15", "code/a15_beta_bootstrap_ci.py", [],
     ["coupling/beta_bootstrap_ci.csv"]),
    ("a16", "code/a16_continuous_abundance_sensitivity.py", [],
     ["coupling/continuous_abundance_sensitivity.csv"]),
]

# 原始输入层：第二谱系 h5ad → 门控 → 汇总
RAW_OUTPUTS = [
    "lineage2/KPMP_scRNA_v1.5/gate_per_donor.csv",
    "lineage2/OneK1K/gate_per_donor.csv",
    "lineage2/summary_lineage2_units.csv",
    "lineage2/summary_lineage2_overview.csv",
    "lineage2/summary_lineage2_scale.csv",
    "lineage2/decision_lineage2_counts.csv",
]
RAW_SUMMARY_OUTPUTS = [p for p in RAW_OUTPUTS if not p.endswith("gate_per_donor.csv")]


# ------------------------------------------------------------------ 基础工具
def md5_file(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def has_module(name):
    r = subprocess.run([sys.executable, "-c", "import %s" % name],
                       capture_output=True)
    return r.returncode == 0


def run_logged(cmd, cwd, logpath):
    logpath.parent.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    env["PYTHONHASHSEED"] = "0"
    t0 = time.time()
    with open(logpath, "w", encoding="utf-8") as lf:
        lf.write("$ (cwd=%s) %s\n\n" % (cwd, " ".join(str(c) for c in cmd)))
        lf.flush()
        r = subprocess.run([str(c) for c in cmd], cwd=str(cwd), env=env,
                           stdout=lf, stderr=subprocess.STDOUT)
    return r.returncode, time.time() - t0


def md5_cmp(frozen, got):
    if frozen is None:
        return "na", "冻结清单无此文件"
    if got is None:
        return "失败", "重跑未产出该文件"
    return ("一致" if frozen == got else "不一致"), ""


# ------------------------------------------------------------------ 沙箱准备
def prepare_sandbox(outdir, skip_rel):
    """新建本次运行的沙箱（不删除已有目录：sandbox / sandbox_2 / ...）。

    skip_rel 里的 results/ 相对路径在拷贝时直接不复制——它们是本次要被重写的产物，
    重跑后必须由脚本自己产出，避免把旧副本误当成本次结果。
    """
    sandbox = outdir / "sandbox"
    k = 1
    while sandbox.exists():
        k += 1
        sandbox = outdir / ("sandbox_%d" % k)
    sandbox.mkdir(parents=True)
    ign = shutil.ignore_patterns("__pycache__", "*.pyc")
    shutil.copytree(ROOT / "code", sandbox / "code", ignore=ign)
    if (ROOT / "configs").is_dir():
        shutil.copytree(ROOT / "configs", sandbox / "configs", ignore=ign)

    def ignore_results(d, names):
        rel = os.path.relpath(d, str(ROOT / "results")).replace(os.sep, "/")
        out = []
        for n in names:
            if n == "__pycache__":
                out.append(n)
                continue
            key = n if rel in (".", "") else rel + "/" + n
            if key in skip_rel:
                out.append(n)
        return out

    shutil.copytree(ROOT / "results", sandbox / "results", ignore=ignore_results)
    return sandbox


# ------------------------------------------------------------------ A. 重跑
def run_fixed_steps(outdir, sandbox, manifest_files, steps, report):
    ok_deps = {}

    def dep_ok(deps):
        for d in deps:
            if d not in ok_deps:
                ok_deps[d] = has_module(d)
        missing = [d for d in deps if not ok_deps[d]]
        return missing

    for name, script, deps, outs in FIXED_STEPS:
        if steps and name not in steps:
            continue
        missing = dep_ok(deps)
        if missing:
            for rel in outs:
                report.append(dict(
                    stage="fixed", step=name, artifact="results/" + rel,
                    frozen_md5=manifest_files.get("results/" + rel, ""),
                    rerun_md5="", status="na", elapsed_sec="0.0",
                    note="未执行：缺依赖 %s" % ",".join(missing)))
            print("[fixed] %-4s na（缺依赖 %s）" % (name, ",".join(missing)))
            continue
        # 待检产物在拷贝沙箱时已被跳过（不存在旧副本），下面的 md5 只能来自本次重跑
        rc, dt = run_logged([sys.executable, script], sandbox, outdir / "logs" / ("fixed_%s.log" % name))
        n_ok = n_bad = n_miss = 0
        for rel in outs:
            p = sandbox / "results" / rel
            frozen = manifest_files.get("results/" + rel)
            got = md5_file(p) if p.exists() else None
            if p.exists():
                st, note = md5_cmp(frozen, got)
            else:
                st, note = "失败", "脚本 rc=%d 未产出该文件（见 logs/fixed_%s.log）" % (rc, name)
            if rc != 0 and st == "一致":
                pass  # 文件一致但脚本非零退出仍单列 note
            if rc != 0:
                note = (note + "；" if note else "") + "脚本 rc=%d（见 logs/fixed_%s.log）" % (rc, name)
            report.append(dict(
                stage="fixed", step=name, artifact="results/" + rel,
                frozen_md5=frozen or "", rerun_md5=got or "", status=st,
                elapsed_sec="%.1f" % dt, note=note))
            n_ok += st == "一致"
            n_bad += st == "不一致"
            n_miss += st == "失败"
        print("[fixed] %-4s %5.1fs  rc=%d  一致 %d / 不一致 %d / 失败 %d"
              % (name, dt, rc, n_ok, n_bad, n_miss))


def run_raw_stage(outdir, sandbox, manifest_files, raw_dir, workers, report):
    cfg_path = sandbox / "configs" / "lineage2_panels_frozen.json"
    cfg = json.load(open(cfg_path, encoding="utf-8"))
    tag_files = [(tag, d["file_name"], d["file_md5"]) for tag, d in cfg["datasets"].items()]

    if not raw_dir:
        for rel in RAW_OUTPUTS:
            report.append(dict(stage="raw", step="lineage2", artifact="results/" + rel,
                               frozen_md5=manifest_files.get("results/" + rel, ""),
                               rerun_md5="", status="na", elapsed_sec="0.0",
                               note="未执行：未提供 --raw-dir"))
        print("[raw]  na（未提供 --raw-dir）")
        return
    raw_dir = Path(raw_dir)

    # 1) raw 输入存在性与 md5（与冻结配置一致）
    reason = None
    for tag, fn, exp in tag_files:
        fp = raw_dir / fn
        if not fp.is_file():
            reason = "缺 raw 文件 %s" % fn
            break
        got = md5_file(fp)
        if got != exp:
            reason = "raw 文件 %s md5 不符（期望 %s，实得 %s）" % (fn, exp[:12], got[:12])
            break
    if reason is None:
        for dep in ("numpy", "anndata", "scanpy", "sklearn"):
            if not has_module(dep):
                reason = "缺依赖 %s" % dep
                break
    if reason:
        for rel in RAW_OUTPUTS:
            report.append(dict(stage="raw", step="lineage2", artifact="results/" + rel,
                               frozen_md5=manifest_files.get("results/" + rel, ""),
                               rerun_md5="", status="na", elapsed_sec="0.0",
                               note="未执行：" + reason))
        print("[raw]  na（%s）" % reason)
        return

    # 2) 逐数据集门控（a13）
    t_all = 0.0
    for tag, fn, exp in tag_files:
        outdir_tag = sandbox / "results" / "lineage2" / tag
        outdir_tag.mkdir(parents=True, exist_ok=True)
        cmd = [sys.executable, "code/a13_gate_lineage2.py",
               "--config", "configs/lineage2_panels_frozen.json",
               "--tag", tag, "--h5", raw_dir / fn,
               "--outdir", "results/lineage2/%s" % tag,
               "--workers", workers, "--backed"]
        rc, dt = run_logged(cmd, sandbox, outdir / "logs" / ("raw_a13_%s.log" % tag))
        t_all += dt
        rel = "lineage2/%s/gate_per_donor.csv" % tag
        p = sandbox / "results" / rel
        frozen = manifest_files.get("results/" + rel)
        got = md5_file(p) if p.exists() else None
        st, note = md5_cmp(frozen, got) if rc == 0 else ("失败", "a13 rc=%d（见 logs/raw_a13_%s.log）" % (rc, tag))
        if rc != 0:
            st = "失败"
        report.append(dict(stage="raw", step="a13:" + tag, artifact="results/" + rel,
                           frozen_md5=frozen or "", rerun_md5=got or "", status=st,
                           elapsed_sec="%.1f" % dt, note=note))
        print("[raw]  a13 %-16s %6.1fs rc=%d  %s" % (tag, dt, rc, st))

    # 3) 汇总（a14）：旧汇总表在拷贝沙箱时已跳过，由 a14 重新写出
    rc, dt = run_logged([sys.executable, "code/a14_lineage2_summary.py"], sandbox,
                        outdir / "logs" / "raw_a14.log")
    t_all += dt
    for rel in RAW_SUMMARY_OUTPUTS:
        p = sandbox / "results" / rel
        frozen = manifest_files.get("results/" + rel)
        got = md5_file(p) if p.exists() else None
        if rc != 0:
            st, note = "失败", "a14 rc=%d（见 logs/raw_a14.log）" % rc
        elif got is None:
            st, note = "失败", "a14 未产出该文件"
        else:
            st, note = md5_cmp(frozen, got)
        report.append(dict(stage="raw", step="a14", artifact="results/" + rel,
                           frozen_md5=frozen or "", rerun_md5=got or "", status=st,
                           elapsed_sec="%.1f" % dt if rel == RAW_SUMMARY_OUTPUTS[0] else "0.0",
                           note=note))
        print("[raw]  a14 %-45s %s" % (rel, st))


# ------------------------------------------------------------------ B. 独立复算
def rd_csv(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def rank(v):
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


def spearman(x, y):
    n = len(x)
    if n < 3:
        return None
    rx, ry = rank(x), rank(y)
    mx, my = sum(rx) / n, sum(ry) / n
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    if den == 0:
        return None
    return sum((a - mx) * (b - my) for a, b in zip(rx, ry)) / den


def _decimals(s):
    """冻结值的小数位数；非普通十进制（含 e）返回 None。"""
    s = str(s).strip()
    if not s or "e" in s.lower() or "." not in s:
        return 0 if s and s.lstrip("-").isdigit() else None
    return len(s.split(".")[1])


def ic_row(rows, check_id, target, field, frozen, got, tol, note=""):
    """三态入库：一致 / 不一致 / na。

    冻结表按显示精度存储（如 pooled 四项 4 位、ratio 部分 3 位、连续量 6 位）；
    显示位 ≤6 时用「按冻结值显示位数四舍五入后相等」判定，避免把显示舍入当不一致；
    超过 6 位（全精度存储）才用容差 tol。
    """
    fz = None if frozen in (None, "") else num(frozen)
    if got is None and fz is None:
        st, diff = "na", ""
    elif got is None or fz is None:
        st, diff = "不一致", "一侧缺失"
    else:
        diff = abs(got - fz)
        dp = _decimals(frozen)
        if dp is not None and dp <= 6:
            st = "一致" if round(got, dp) == round(fz, dp) else "不一致"
        else:
            st = "一致" if diff <= tol else "不一致"
    rows.append(dict(check_id=check_id, target=target, field=field,
                     frozen=("" if frozen is None else str(frozen)),
                     recomputed=("" if got is None else ("%.6f" % got)),
                     abs_diff=("" if diff == "" else ("%.2e" % diff)),
                     status=st, note=note))


def independent_checks(root, out_rows):
    """所有独立复算只读 root/results 下的冻结表，不调用 code/ 下任何分析脚本。"""
    # ---------- IC1：a6 30 单元 pooled 三项 + 终点 rho ----------
    gp_path = root / "results" / "a6" / "gate_per_donor_all_plus.csv"
    sp_path = root / "results" / "a6" / "summary_pooled_plus.csv"
    rho_path = root / "results" / "a6" / "rho_endpoint_plus.csv"
    if gp_path.is_file() and sp_path.is_file() and rho_path.is_file():
        gp = rd_csv(gp_path)
        byd = defaultdict(list)
        for r in gp:
            byd[r["dataset"]].append(r)
        for s in rd_csv(sp_path):
            for rule in [s["rule"]]:
                ok = [r for r in byd[s["dataset"]] if r.get("status") == "ok"]
                tp = sum(num(r["%s_tp" % rule]) or 0.0 for r in ok if num(r["%s_tp" % rule]) is not None)
                called = sum(num(r["%s_called" % rule]) or 0.0 for r in ok if num(r["%s_called" % rule]) is not None)
                author = sum(num(r["%s_author" % rule]) or 0.0 for r in ok if num(r["%s_author" % rule]) is not None)
                prec = tp / called if called > 0 else None
                rec = tp / author if author > 0 else None
                ratio = called / author if author > 0 else None
                tgt = "%s/%s" % (s["dataset"], rule)
                for fld, val in (("precision_pooled", prec), ("recall_pooled", rec),
                                 ("ratio_pooled", ratio)):
                    ic_row(out_rows, "IC1_a6_pooled", tgt, fld, s.get(fld), val, 5e-5,
                           "冻结表 4 位小数；由 gate_per_donor_all_plus.csv 重算")
        for s in rd_csv(rho_path):
            ok = [r for r in byd[s["dataset"]] if r.get("status") == "ok"]
            xs, ys = [], []
            for r in ok:
                x = num(r["sfrp4_frac1_%s" % s["rule"]])
                y = num(r["sfrp4_frac1_author"])
                if x is not None and y is not None:
                    xs.append(x)
                    ys.append(y)
            v = spearman(xs, ys)
            ic_row(out_rows, "IC1_a6_rho", "%s/%s" % (s["dataset"], s["rule"]), "rho",
                   s.get("rho"), v, 5e-5, "终点 rho（sfrp4_frac1）")
    else:
        out_rows.append(dict(check_id="IC1_a6_pooled", target="(input)", field="-",
                             frozen="", recomputed="", abs_diff="", status="na",
                             note="缺 a6 逐供者或汇总表"))

    # ---------- IC2/IC3：lineage2 10 单元 + 决策四格 ----------
    l2_dir = root / "results" / "lineage2"
    units_path = l2_dir / "summary_lineage2_units.csv"
    if units_path.is_file():
        units = rd_csv(units_path)
        gper = {}
        for tag in sorted(set(u["dataset"] for u in units)):
            p = l2_dir / tag / "gate_per_donor.csv"
            if p.is_file():
                gper[tag] = rd_csv(p)
        for u in units:
            tag, rule = u["dataset"], u["rule"]
            if tag not in gper:
                for fld in ("pooled_precision", "pooled_recall", "pooled_ratio",
                            "rho_endpoint", "rho_comp", "n_donors", "n_donors_rho"):
                    ic_row(out_rows, "IC2_lineage2", "%s/%s" % (tag, rule), fld,
                           u.get(fld), None, 5e-5, "缺 %s/gate_per_donor.csv" % tag)
                continue
            ok = [r for r in gper[tag] if r.get("status") == "ok"]
            pooled = []
            for r in ok:
                N = num(r.get("n_cells"))
                c = num(r.get("%s_called" % rule))
                a = num(r.get("n_target_author"))
                t = num(r.get("%s_tp" % rule))
                if None in (N, c, a, t) or N <= 0 or a <= 0:
                    continue
                pooled.append((N, c, a, t, r))
            valid = []
            for N, c, a, t, r in pooled:
                ea = num(r.get("end_frac1_author"))
                er = num(r.get("end_frac1_%s" % rule))
                if ea is None or er is None:
                    continue
                valid.append((N, c, a, ea, er))
            tp = sum(x[3] for x in pooled)
            called = sum(x[1] for x in pooled)
            author = sum(x[2] for x in pooled)
            got = {
                "pooled_precision": tp / called if called > 0 else None,
                "pooled_recall": tp / author if author > 0 else None,
                "pooled_ratio": called / author if author > 0 else None,
                "rho_endpoint": spearman([v[4] for v in valid], [v[3] for v in valid]),
                "rho_comp": spearman([v[1] / v[0] for v in valid], [v[2] / v[0] for v in valid]),
                "n_donors": float(len(pooled)),
                "n_donors_rho": float(len(valid)),
            }
            for fld, val in got.items():
                ic_row(out_rows, "IC2_lineage2", "%s/%s" % (tag, rule), fld,
                       u.get(fld), val, 5e-5,
                       "由 %s/gate_per_donor.csv 重算" % tag)

        # IC3：决策四格（由 units 的 pass_* 标志重算）
        dec_path = l2_dir / "decision_lineage2_counts.csv"
        if dec_path.is_file():
            for d in rd_csv(dec_path):
                scope, rho_def = d["scope"], d["rho_def"]
                rho_col = "pass_rho_endpoint" if rho_def == "endpoint" else "pass_rho_comp"
                sub = [u for u in units if scope == "ALL" or u["dataset"] == scope]
                cells = {"pass_pass_n": 0, "pass_fail_n": 0, "fail_pass_n": 0, "fail_fail_n": 0}
                for u in sub:
                    rp = str(u.get(rho_col)).strip() in ("1", "1.0")
                    pp = str(u.get("pass_precision")).strip() in ("1", "1.0")
                    key = ("pass_pass_n" if (rp and pp) else
                           "pass_fail_n" if (rp and not pp) else
                           "fail_pass_n" if (not rp and pp) else "fail_fail_n")
                    cells[key] += 1
                tgt = "%s/%s" % (scope, rho_def)
                for fld, val in cells.items():
                    ic_row(out_rows, "IC3_lineage2_decision", tgt, fld, d.get(fld),
                           float(val), 1e-9, "由 units 表 pass_* 标志重算")
                prec_fail = cells["pass_fail_n"] + cells["fail_fail_n"]
                prec_pass = cells["pass_pass_n"] + cells["fail_pass_n"]
                n_u = len(sub)
                rates = {
                    "miss_rate_among_low_precision":
                        (cells["pass_fail_n"] / prec_fail) if prec_fail else None,
                    "false_exclusion_rate_among_precise":
                        (cells["fail_pass_n"] / prec_pass) if prec_pass else None,
                    "disagreement_rate":
                        ((cells["pass_fail_n"] + cells["fail_pass_n"]) / n_u) if n_u else None,
                }
                for fld, val in rates.items():
                    frozen = d.get(fld, "")
                    # 冻结表空串表示分母为 0（na），不是 0
                    if frozen in (None, "") and val is None:
                        out_rows.append(dict(check_id="IC3_lineage2_decision", target=tgt,
                                             field=fld, frozen="", recomputed="", abs_diff="",
                                             status="na", note="分母为 0，不可定义"))
                    else:
                        ic_row(out_rows, "IC3_lineage2_decision", tgt, fld, frozen, val, 5e-5,
                               "四格重算比率")
    else:
        out_rows.append(dict(check_id="IC2_lineage2", target="(input)", field="-",
                             frozen="", recomputed="", abs_diff="", status="na",
                             note="缺 summary_lineage2_units.csv"))

    # ---------- IC4：耦合 β、bootstrap CI 恒等式、连续丰度敏感性 ----------
    inp = root / "results" / "coupling" / "coupling_input_per_sample.csv"
    emp_p = root / "results" / "coupling" / "empirical_coupling.csv"
    boot_p = root / "results" / "coupling" / "beta_bootstrap_ci.csv"
    cont_p = root / "results" / "coupling" / "continuous_abundance_sensitivity.csv"
    if inp.is_file() and emp_p.is_file():
        inp_rows = rd_csv(inp)
        byc = defaultdict(list)
        for r in inp_rows:
            byc[r["cohort"]].append(r)
        emp = {r["cohort"]: r for r in rd_csv(emp_p)}
        boot = {r["cohort"]: r for r in rd_csv(boot_p)} if boot_p.is_file() else {}
        cont = {r["cohort"]: r for r in rd_csv(cont_p)} if cont_p.is_file() else {}

        def q7(vals, p):
            v = sorted(vals)
            h = (len(v) - 1) * p
            lo = int(math.floor(h))
            hi = min(lo + 1, len(v) - 1)
            return v[lo] + (h - lo) * (v[hi] - v[lo])

        def beta_split(x, called, a, cut):
            hi = [i for i in range(len(x)) if x[i] > cut]
            lo = [i for i in range(len(x)) if x[i] <= cut]
            if not hi or not lo:
                return None
            mh = sum(called[i] for i in hi) / sum(a[i] for i in hi)
            ml = sum(called[i] for i in lo) / sum(a[i] for i in lo)
            return 0.5 * math.log(mh / ml)

        for cohort, rr in sorted(byc.items()):
            x = [num(r["comp_true"]) for r in rr]
            called = [num(r["called"]) for r in rr]
            a = [num(r["a"]) for r in rr]
            mu = [c / aa for c, aa in zip(called, a)]
            med = statistics.median(x)
            beta = beta_split(x, called, a, med)
            ic_row(out_rows, "IC4_coupling", cohort, "beta_hat",
                   emp[cohort].get("beta_hat"), beta, 1e-6,
                   "由 coupling_input_per_sample.csv 中位切分重算")
            infl = math.exp(2 * beta) if beta is not None else None
            ic_row(out_rows, "IC4_coupling", cohort, "comp_inflate",
                   emp[cohort].get("comp_inflate"), infl, 1e-6, "exp(2β)")
            if cohort in boot:
                b = boot[cohort]
                ic_row(out_rows, "IC4_coupling", cohort, "beta_hat(bootstrap 表)",
                       b.get("beta_hat"), beta, 2e-5, "两表同一 β̂")
                lo_, hi_, est = num(b.get("ci_lo")), num(b.get("ci_hi")), num(b.get("beta_hat"))
                ok_order = (lo_ < est < hi_) if None not in (lo_, hi_, est) else None
                ic_row(out_rows, "IC4_boot_invariant", cohort, "ci_lo<beta_hat<ci_hi",
                       "1", None if ok_order is None else float(ok_order), 1e-9,
                       "恒等式检查")
                if None not in (lo_, hi_, est):
                    flag = "yes" if (lo_ <= 0.0 <= hi_) else "no"
                    # includes_zero_primary 是字符串 yes/no，手工比较
                    got_f = 1.0 if flag == "yes" else 0.0
                    fz_f = 1.0 if str(b.get("includes_zero_primary", "")).strip() == "yes" else 0.0
                    out_rows.append(dict(
                        check_id="IC4_boot_invariant", target=cohort,
                        field="includes_zero_primary", frozen=str(b.get("includes_zero_primary")),
                        recomputed=flag, abs_diff="%.1e" % abs(got_f - fz_f),
                        status="一致" if fz_f == got_f else "不一致",
                        note="CI 端点是否跨零"))
                nv, nd, nb = (num(b.get("n_valid_primary")), num(b.get("n_degenerate_primary")),
                              num(b.get("n_boot")))
                if None not in (nv, nd, nb):
                    out_rows.append(dict(
                        check_id="IC4_boot_invariant", target=cohort,
                        field="n_valid+n_degenerate==n_boot", frozen=str(int(nb)),
                        recomputed=str(int(nv + nd)), abs_diff="%.1e" % abs(nv + nd - nb),
                        status="一致" if abs(nv + nd - nb) < 1e-9 else "不一致",
                        note="bootstrap 有效次数守恒"))
            if cohort in cont:
                c = cont[cohort]
                lx = [math.log(v) for v in x]
                ly = [math.log(v) for v in mu]
                mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
                ols = (sum((u - mx) * (v - my) for u, v in zip(lx, ly))
                       / sum((u - mx) ** 2 for u in lx))
                ts = statistics.median([(ly[j] - ly[i]) / (lx[j] - lx[i])
                                        for i in range(len(lx)) for j in range(i + 1, len(lx))
                                        if lx[j] != lx[i]])
                hi_idx = [i for i in range(len(x)) if x[i] > med]
                lo_idx = [i for i in range(len(x)) if x[i] <= med]
                xgap = sum(lx[i] for i in hi_idx) / len(hi_idx) - sum(lx[i] for i in lo_idx) / len(lo_idx)
                for fld, val in (("ols_slope", ols), ("ts_slope", ts)):
                    ic_row(out_rows, "IC4_continuous", cohort, fld, c.get(fld), val, 2e-5,
                           "由 ln(mu)=ln(called/a) 对 ln(comp_true) 重算")
                ic_row(out_rows, "IC4_continuous", cohort, "x_gap_high_minus_low",
                       c.get("x_gap_high_minus_low"), xgap, 2e-5, "中位切分两组 ln(comp_true) 均值差")
                ic_row(out_rows, "IC4_continuous", cohort, "implied_compression_ols",
                       c.get("implied_compression_ols"), math.exp(ols * xgap), 2e-5,
                       "exp(gamma_OLS * x_gap)")
                ic_row(out_rows, "IC4_continuous", cohort, "measured_compression",
                       c.get("measured_compression"), math.exp(2 * beta), 2e-5,
                       "应与 empirical_coupling.comp_inflate 一致")
                for fld, q in (("beta_q35", 0.35), ("beta_q50", 0.50), ("beta_q65", 0.65)):
                    cut = q7(x, q)
                    ic_row(out_rows, "IC4_continuous", cohort, fld,
                           c.get(fld), beta_split(x, called, a, cut), 2e-5,
                           "q%s 分位切分重算 β̂" % fld[-2:])
                # 连续斜率 CI 包含点估计
                for pre in ("ols", "ts"):
                    lo_, hi_, est = num(c.get("%s_ci_lo" % pre)), num(c.get("%s_ci_hi" % pre)), num(c.get("%s_slope" % pre))
                    if None not in (lo_, hi_, est):
                        ok_order = lo_ < est < hi_
                        out_rows.append(dict(
                            check_id="IC4_cont_invariant", target=cohort,
                            field="%s_ci_lo<slope<%s_ci_hi" % (pre, pre), frozen="1",
                            recomputed="1" if ok_order else "0", abs_diff="0.0",
                            status="一致" if ok_order else "不一致",
                            note="CI 包含点估计"))
    else:
        out_rows.append(dict(check_id="IC4_coupling", target="(input)", field="-",
                             frozen="", recomputed="", abs_diff="", status="na",
                             note="缺 coupling_input_per_sample.csv 或 empirical_coupling.csv"))


# ------------------------------------------------------------------ 输出
def write_csv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description="独立目录重跑 + 冻结 md5 比对 + 独立复算")
    ap.add_argument("--outdir", default="_repro_check",
                    help="独立检查目录（所有产物都写在这里；默认为仓库根下 _repro_check）")
    ap.add_argument("--stage", choices=["fixed", "raw", "all"], default="fixed")
    ap.add_argument("--steps", default="",
                    help="只跑 fixed 层的指定步骤（逗号分隔：a8,a9,a10,a11,a15,a16）")
    ap.add_argument("--raw-dir", default="",
                    help="raw 层输入目录（含 KPMP_scRNA_v1.5.h5ad 与 OneK1K.h5ad）")
    ap.add_argument("--workers", type=int, default=4, help="a13 并行 worker 数")
    ap.add_argument("--skip-independent", action="store_true", help="只做重跑，不做独立复算")
    args = ap.parse_args()

    t0 = time.time()
    outdir = Path(args.outdir)
    if not outdir.is_absolute():
        outdir = ROOT / outdir
    outdir = outdir.resolve()
    try:
        outdir.relative_to(ROOT / "results")
        print("!! --outdir 不能指向 results/（冻结产物只能读）")
        return 2
    except ValueError:
        pass
    outdir.mkdir(parents=True, exist_ok=True)

    if not MANIFEST.is_file():
        print("!! 缺 freeze_manifest.json，先跑 python code/governance/gate/freeze.py --audit")
        return 2
    manifest = json.load(open(MANIFEST, encoding="utf-8"))
    mf = manifest.get("files", {})

    steps = {s.strip() for s in args.steps.split(",") if s.strip()}
    valid = {s[0] for s in FIXED_STEPS}
    if steps - valid:
        print("!! 未知 --steps: %s（可选：%s）" % (",".join(sorted(steps - valid)), ",".join(sorted(valid))))
        return 2

    print("[repro] outdir = %s" % outdir)
    print("[repro] 冻结清单：%d 条断言 / %d 个文件 md5" % (manifest.get("n_assertions", 0), len(mf)))

    if args.stage in ("fixed", "all"):
        if steps:
            skip_rel = {rel for name, _, _, outs in FIXED_STEPS if name in steps for rel in outs}
        else:
            skip_rel = {rel for _, _, _, outs in FIXED_STEPS for rel in outs}
    else:
        skip_rel = set()
    if args.stage in ("raw", "all"):
        skip_rel |= set(RAW_OUTPUTS)
    sandbox = prepare_sandbox(outdir, skip_rel)
    print("[repro] 沙箱已准备：%s（code/ configs/ results/ 副本，跳过 %d 个待重写产物）"
          % (sandbox, len(skip_rel)))

    report = []
    if args.stage in ("fixed", "all"):
        run_fixed_steps(outdir, sandbox, mf, steps, report)
    if args.stage in ("raw", "all"):
        run_raw_stage(outdir, sandbox, mf, args.raw_dir.strip(), args.workers, report)

    ic_rows = []
    if not args.skip_independent:
        independent_checks(ROOT, ic_rows)

    rep_fields = ["stage", "step", "artifact", "frozen_md5", "rerun_md5", "status", "elapsed_sec", "note"]
    write_csv(outdir / "repro_report.csv", report, rep_fields)
    ic_fields = ["check_id", "target", "field", "frozen", "recomputed", "abs_diff", "status", "note"]
    write_csv(outdir / "independent_check.csv", ic_rows, ic_fields)

    def counts(rows):
        c = defaultdict(int)
        for r in rows:
            c[r["status"]] += 1
        return dict(c)

    rc_counts = counts(report)
    ic_counts = counts(ic_rows)
    summary = {
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "outdir": str(outdir),
        "stage": args.stage,
        "steps": sorted(steps) if steps else "all-fixed",
        "manifest_assertions": manifest.get("n_assertions"),
        "manifest_files": len(mf),
        "repro_counts": rc_counts,
        "independent_counts": ic_counts,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    json.dump(summary, open(outdir / "summary.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)

    print("\n=== 重跑比对（repro_report.csv） ===")
    print("  %s" % rc_counts)
    for r in report:
        if r["status"] in ("不一致", "失败"):
            print("  ❌ [%s] %s %s: %s %s" % (r["step"], r["artifact"], r["status"], r["note"],
                                               (r["frozen_md5"][:8] + "→" + r["rerun_md5"][:8])))
    print("\n=== 独立复算（independent_check.csv） ===")
    print("  %s" % ic_counts)
    bad_ic = [r for r in ic_rows if r["status"] == "不一致"]
    for r in bad_ic[:20]:
        print("  ❌ %s %s.%s: 冻结=%s 复算=%s" % (r["check_id"], r["target"], r["field"],
                                                 r["frozen"], r["recomputed"]))
    na_ic = [r for r in ic_rows if r["status"] == "na"]
    for r in na_ic[:10]:
        print("  ⏭ %s %s.%s: na（%s）" % (r["check_id"], r["target"], r["field"], r["note"]))
    if len(na_ic) > 10:
        print("  ⏭ … 另 %d 项 na" % (len(na_ic) - 10))

    fails = rc_counts.get("不一致", 0) + rc_counts.get("失败", 0) + ic_counts.get("不一致", 0)
    print("\n[repro] 报告：%s / %s / %s" % (outdir / "repro_report.csv",
                                            outdir / "independent_check.csv",
                                            outdir / "summary.json"))
    if fails:
        print("[repro] ❌ 未通过：不一致/失败 共 %d 项；na 共 %d 项"
              % (fails, rc_counts.get("na", 0) + ic_counts.get("na", 0)))
        return 1
    print("[repro] ✅ 无 不一致 / 失败；na（未执行）%d 项"
          % (rc_counts.get("na", 0) + ic_counts.get("na", 0)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
