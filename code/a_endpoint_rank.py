#!/usr/bin/env python
"""
a_endpoint_rank.py — 汇总 a_endpoint_candidates.py 的逐供者统计，按预先写定的规则给候选基因排序。

规则（与 a_endpoint_candidates.py 文档串一致，在任何 rho 计算之前固定）
  R1 不在 COMPARTMENT / AUDIT / MARKER_RULES 任一面板中
  R2 六个队列的表达矩阵中都存在（该队列全部合格供者均有统计值）
  R3 六队列各自的「作者注释成纤维细胞阳性比例」逐供者中位数均在 [0.10, 0.90]
     备用：六队列均在 [0.05, 0.95] 且至少四队列在 [0.10, 0.90]
  R4 并列取 max min_c min(m_c, 1 - m_c) 最小者（最不居中者最靠后），即按离 0.5 最远的队列距离升序
只读输入：results/cand/cand_*.csv、results/a6/gate_per_donor_all_plus.csv、code/a5_gate.py（面板定义）
输出：results/cand/candidate_ranking.csv，并在标准输出打印自检与排序表。
"""
import csv
import re
import statistics as st
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CAND = ROOT / "results" / "cand"
FROZEN = ROOT / "results" / "a6" / "gate_per_donor_all_plus.csv"
COHORTS = ["01ff5cf0", "31f657dc", "05a8c945", "GSE176078", "GSE198732", "CZI_TNBC101"]
TISSUE = {"01ff5cf0": "lung", "31f657dc": "pancreas", "05a8c945": "colon",
          "GSE176078": "GSE176078", "GSE198732": "GSE198732", "CZI_TNBC101": "CZI_TNBC101"}


def panels():
    src = (ROOT / "code" / "a5_gate.py").read_text(encoding="utf-8")
    used = set()
    for name in ("COMPARTMENT", "AUDIT"):
        m = re.search(rf"^{name}\s*=\s*\{{(.*?)^\}}", src, re.S | re.M)
        used |= set(re.findall(r'"([A-Z0-9]+)"', m.group(1)))
    m = re.search(r"^MARKER_RULES\s*=\s*\{(.*?)\}", src, re.M)
    used |= set(re.findall(r'"([A-Z0-9]+)"', m.group(1)))
    return used


def load():
    rows = []
    for f in sorted(CAND.glob("cand_*.csv")):
        with open(f, newline="", encoding="utf-8") as fh:
            rows += list(csv.DictReader(fh))
    return rows


def main():
    used = panels()
    rows = load()
    ok = [r for r in rows if r["status"] == "ok"]
    assert all(r["status"] == "ok" for r in rows), "存在 status != ok 的供者"
    genes = [c[len("fibpos_"):] for c in rows[0] if c.startswith("fibpos_")]
    print(f"[load] rows={len(rows)} ok={len(ok)} genes={len(genes)}")

    # --- 自检：供者集合与 SFRP4 阳性比例对冻结表
    with open(FROZEN, newline="", encoding="utf-8-sig") as fh:
        fz = [r for r in csv.DictReader(fh)
              if r["dataset"] in COHORTS and r["sfrp4_frac1_author"] != ""]  # 只留合格供者
    fz_key = {(r["dataset"], r["donor"]): float(r["sfrp4_frac1_author"]) for r in fz}
    # GSE176078 的冻结表供者名为 `<GSM>:<CID>`，候选表分 donor / gsm 两列，按键统一
    cand_key = {(r["dataset"], f"{r['gsm']}:{r['donor']}" if r["dataset"] == "GSE176078" else r["donor"]): r
                for r in ok}
    only_f = sorted(set(fz_key) - set(cand_key))
    only_c = sorted(set(cand_key) - set(fz_key))
    maxdiff = 0.0
    n_cmp = 0
    for k, v in fz_key.items():
        if k in cand_key and cand_key[k]["fibpos_SFRP4"] != "":
            maxdiff = max(maxdiff, abs(float(cand_key[k]["fibpos_SFRP4"]) - v))
            n_cmp += 1
    print(f"[selfcheck] frozen={len(fz_key)} cand={len(cand_key)} only_frozen={only_f} only_cand={only_c}")
    print(f"[selfcheck] SFRP4 fibpos compared={n_cmp} max|diff|={maxdiff:.2e}")
    assert not only_f and not only_c, "供者集合与冻结表不一致"
    assert maxdiff <= 1e-6, "SFRP4 阳性比例与冻结表不一致"

    by_c = {c: [r for r in ok if r["dataset"] == c] for c in COHORTS}
    print("[n] " + " ".join(f"{c}={len(by_c[c])}" for c in COHORTS))

    out = []
    for g in genes:
        rec = {"gene": g, "in_panel": int(g in used)}
        med, nhv, medn, present = {}, {}, {}, {}
        for c in COHORTS:
            fv = [float(r[f"fibpos_{g}"]) for r in by_c[c] if r[f"fibpos_{g}"] != ""]
            present[c] = len(fv) == len(by_c[c])
            med[c] = st.median(fv) if fv else float("nan")
            nv = [float(r[f"nonfibpos_{g}"]) for r in by_c[c] if r[f"nonfibpos_{g}"] != ""]
            medn[c] = st.median(nv) if nv else float("nan")
            hv = [int(r[f"inhvg_{g}"]) for r in by_c[c] if r[f"inhvg_{g}"] != ""]
            nhv[c] = sum(hv) / len(hv) if hv else float("nan")
        rec["present_all6"] = int(all(present.values()))
        vals = [med[c] for c in COHORTS]
        rec["med_min"] = round(min(vals), 4)
        rec["med_max"] = round(max(vals), 4)
        # 离 0.5 最远的队列距离（越小越居中）
        rec["max_dev"] = round(max(abs(v - 0.5) for v in vals), 4)
        rec["n_cohort_10_90"] = sum(0.10 <= v <= 0.90 for v in vals)
        rec["r3_primary"] = int(rec["present_all6"] and not rec["in_panel"] and rec["n_cohort_10_90"] == 6)
        rec["r3_backup"] = int(rec["present_all6"] and not rec["in_panel"]
                               and rec["med_min"] >= 0.05 and rec["med_max"] <= 0.95 and rec["n_cohort_10_90"] >= 4)
        for c in COHORTS:
            t = TISSUE[c]
            rec[f"medfib_{t}"] = round(med[c], 4)
            rec[f"mednonfib_{t}"] = round(medn[c], 4)
            rec[f"inhvg_{t}"] = round(nhv[c], 3)
        rec["inhvg_all"] = round(sum(nhv[c] * len(by_c[c]) for c in COHORTS) / len(ok), 3)
        rec["mednonfib_mean"] = round(sum(medn[c] for c in COHORTS) / 6, 4)
        out.append(rec)

    out.sort(key=lambda r: (not r["r3_primary"], not r["r3_backup"], not r["present_all6"],
                            r["max_dev"], r["gene"]))
    outp = CAND / "candidate_ranking.csv"
    with open(outp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(f"[write] {outp.relative_to(ROOT)} rows={len(out)}")
    print(f"[rule] in_panel={sum(r['in_panel'] for r in out)} present_all6={sum(r['present_all6'] for r in out)} "
          f"r3_primary={sum(r['r3_primary'] for r in out)} r3_backup_only={sum(r['r3_backup'] and not r['r3_primary'] for r in out)}")
    hdr = f"{'gene':9s} {'pan':>3s} {'all6':>4s} {'P':>1s}{'B':>1s} {'n10-90':>6s} {'min':>6s} {'max':>6s} {'maxdev':>6s} {'nonfib':>6s} | " + " ".join(f"{TISSUE[c][:5]:>6s}" for c in COHORTS) + " | inhvg_all"
    print(hdr)
    for r in out:
        print(f"{r['gene']:9s} {r['in_panel']:3d} {r['present_all6']:4d} {r['r3_primary']:1d}{r['r3_backup']:1d} "
              f"{r['n_cohort_10_90']:6d} {r['med_min']:6.3f} {r['med_max']:6.3f} {r['max_dev']:6.3f} "
              f"{r['mednonfib_mean']:6.3f} | " + " ".join(f"{r[f'medfib_{TISSUE[c]}']:6.3f}" for c in COHORTS)
              + f" | {r['inhvg_all']:.3f}")


if __name__ == "__main__":
    main()
