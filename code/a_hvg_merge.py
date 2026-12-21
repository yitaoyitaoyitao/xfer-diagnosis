#!/usr/bin/env python
"""
a_hvg_merge.py — 汇总 `a_hvg_check.py` 的逐供者高变基因核查（只读拼装，不重跑门控）

输入：`results/a11_hvg/hvg_<队列组>.csv`（在远端由 `a_hvg_check.py` 写出后原样拷回）
输出：
  results/a11_hvg/hvg_per_donor.csv    390 行，六个队列的合格供者各一行
  results/a11_hvg/hvg_summary.csv       6 个队列各一行 + 合计行（dataset = all）

Table S13 与冻结断言（F538–F545）都读这两个文件；分队列的原始 CSV 保留作溯源。
"""
import csv
import os
from collections import OrderedDict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = os.path.join(ROOT, "results", "a11_hvg")
ORDER = ["01ff5cf0", "31f657dc", "05a8c945", "GSE176078", "GSE198732", "CZI_TNBC101"]
FILES = ["hvg_01ff5cf0_31f657dc.csv", "hvg_05a8c945.csv",
         "hvg_czi.csv", "hvg_gse176078.csv", "hvg_gse198732.csv"]


def main():
    rows, header = [], None
    for fn in FILES:
        with open(os.path.join(SRC, fn), encoding="utf-8") as fh:
            rd = csv.DictReader(fh)
            header = header or rd.fieldnames
            assert rd.fieldnames == header, fn
            rows += list(rd)
    assert len(rows) == 390, len(rows)
    assert all(r["status"] == "ok" for r in rows)
    assert len({(r["dataset"], r["gsm"] or r["donor"]) for r in rows}) == 390
    rows.sort(key=lambda r: (ORDER.index(r["dataset"]), r["gsm"] or r["donor"]))

    with open(os.path.join(SRC, "hvg_per_donor.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=header, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    out = []
    for ds in ORDER + ["all"]:
        sub = [r for r in rows if ds == "all" or r["dataset"] == ds]
        inn = sum(r["sfrp4_in_hvg"] == "1" for r in sub)
        out.append(OrderedDict([
            ("dataset", ds), ("n_donors", len(sub)), ("n_sfrp4_in_hvg", inn),
            ("frac_sfrp4_in_hvg", "%.4f" % (inn / len(sub))),
            ("n_match_ruleB", sum(r["match_ruleB"] == "1" for r in sub)),
            ("n_match_ruleC", sum(r["match_ruleC"] == "1" for r in sub)),
        ]))
    with open(os.path.join(SRC, "hvg_summary.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    for r in out:
        print("[hvg-merge]", dict(r))


if __name__ == "__main__":
    main()
