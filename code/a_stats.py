#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Paper A 图件共用口径（单一真源）

为什么单独成一个文件
--------------------
「26 例里有 17 例精确率 ≤0.60」这句话在 **A1 面板 c**（逐样本精确率分布）
和 **A2 面板 b**（ratio–precision 平面）都要标一次。26 例里恰好有 1 例
**正好落在 0.600 整**（GSM5354522），所以 `<0.60` 与 `≤0.60` 差 1 个样本
（16 vs 17）；分头手写必然出现两种失败：两图给出不同的数，或把 26 例口径
与「剔除极端样本后 25 例」口径混写。此处只算一次，所有图共用。

统一写法
--------
    <0.6 = 16 / <=0.6 = 17 (n=26)

即「两个阈值并写、差值即卡在线上那 1 例」；不写「17/26 ≤0.6」这种只给上界的
形式，因为读者无法判断 16 还是 17，也无法与 n=25 的剔除口径对照。

口径边界（改动前先读）
----------------------
* 单位是**样本**（GSE176078 的 26 例），不是细胞、不是供者。
* 计数带 EPS 容差，避免 0.5999999 / 0.6000001 的浮点噪声。
* 剔除极端样本（GSM5354533：判 924 / 作者 13）后 n=25，
  对应 `<0.6 = 15 / <=0.6 = 16`、中位 0.581 —— 与 26 例口径**不可并写**。
* 图内用 ASCII `<=`（远端 WenQuanYi Zen Hei 的排版纪律同负号）；
  正文/markdown 用 `≤`，通过 ascii_only=False 切换。

用法
----
    import a_stats
    a_stats.prec_cut_text(prec)                    # '<0.6 = 16 / <=0.6 = 17 (n=26)'
    a_stats.prec_cut_text(prec, ascii_only=False)  # '<0.6 = 16 / ≤0.6 = 17 (n=26)'
    a_stats.prec_cut_counts(prec)                  # {'n':26,'lt':16,'le':17,'n_at_cut':1}
"""

PREC_CUT = 0.60
RHO_PASS = 0.85
EPS = 1e-9


def prec_cut_counts(prec, cut=PREC_CUT):
    """数样本：严格小于 cut、小于等于 cut、恰好等于 cut。"""
    vals = [float(v) for v in prec]
    lt = sum(1 for v in vals if v < cut - EPS)
    le = sum(1 for v in vals if v <= cut + EPS)
    return {"n": len(vals), "lt": lt, "le": le, "n_at_cut": le - lt}


def prec_cut_text(prec, cut=PREC_CUT, ascii_only=True, with_n=True):
    """统一的阈值计数写法：'<0.6 = 16 / <=0.6 = 17 (n=26)'"""
    c = prec_cut_counts(prec, cut)
    le_sym = "<=" if ascii_only else "\u2264"
    txt = "<%g = %d / %s%g = %d" % (cut, c["lt"], le_sym, cut, c["le"])
    if with_n:
        txt += " (n=%d)" % c["n"]
    return txt


if __name__ == "__main__":
    # 自检：读本地 26 例输入表，打印两种符号下的统一写法
    import csv
    import os

    here = os.path.dirname(os.path.abspath(__file__))
    p = os.path.join(here, "..", "results", "dilution", "sim_input_all26.csv")
    rows = [r for r in csv.DictReader(open(p, encoding="utf-8-sig"))
            if r["cohort"] == "GSE176078"]
    prec = [float(r["precision"]) for r in rows]
    print("ascii :", prec_cut_text(prec))
    print("unicode:", prec_cut_text(prec, ascii_only=False))
    print("counts :", prec_cut_counts(prec))
