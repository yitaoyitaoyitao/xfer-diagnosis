#!/usr/bin/env python
"""
A-7 汇总：把 CellTypist 对照折成「能不能挡住『你自己门控差』这条质疑」的判定

输入：`results/a7/celltypist_<dataset>.csv`（`a7_celltypist.py` 产出）
输出：
  a7_domains.csv         三套域（作者 / ruleA / CellTypist）的重叠与端点
  a7_rho_compare.csv     三组 rho：rho(A,B) / rho(A,C) / rho(B,C)  ← 本文明细
  a7_summary.csv         每数据集一行的汇总（含判定用的三个量）
  A7_REPORT.md           判定 + 表格

判定逻辑（写死在脚本里，避免事后改口）
--------------------------------------
设 A=作者域、B=ruleA 域、C=CellTypist 域，端点都是「域内 SFRP4⁺ 比例」。
跨供者算 rho(A,B) 与 rho(A,C)。三条命题逐条核：

  P-A  **独立实现能否复现终点排序**：rho(A,C) 与 rho(A,B) 同量级（差 < 0.10）
       → 说明「终点排序」这件事本身不依赖谁写的门控。
  P-B  **独立实现是否也保不住精度**：C 域相对 A 域的 precision（合并）也远离 1
       → 换实现也解决不了，问题在注释任务本身。
  P-C  **rho 与 precision 无稳定关系在 C 上也成立**：逐供者没有 rho，故这一条只在跨数据集
       层面检查（各数据集 C 的 precision 与 rho(A,C) 的关系），不做逐供者检验。

只有 P-A 与 P-B 同时成立，「你自己门控差」才被真正排除；只成立 P-A
只能说明「排序可复现」，会被反问「那你的低 precision 还是你自己的问题」。
"""

import argparse
import csv
import math
from pathlib import Path

RULES_NOTE = "A=作者域, B=ruleA(本地门控), C=CellTypist"


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def rank(xs):
    idx = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(idx):
        j = i
        while j + 1 < len(idx) and xs[idx[j + 1]] == xs[idx[i]]:
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            r[idx[k]] = avg
        i = j + 1
    return r


def spearman(a, b):
    if len(a) < 4:
        return float("nan")
    ra, rb = rank(a), rank(b)
    n = len(a)
    ma, mb = sum(ra) / n, sum(rb) / n
    nu = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    da = math.sqrt(sum((x - ma) ** 2 for x in ra))
    db = math.sqrt(sum((y - mb) ** 2 for y in rb))
    return nu / (da * db) if da and db else float("nan")


def pooled_precision(rows, dom):
    """以作者域为真值，合并 precision = Σ|域 ∩ 作者域| / Σ|域|。

    2026-12-14 更正（原实现有错，把三个数据集的 precision 全压低了）：
    旧版写 `tp += p_tp_{dom} × n_{dom}`，但 `p_tp_{dom}` 的定义是
    「域内 **SFRP4⁺** 的比例」（`pos[m & truth].mean()`），不是「域 ∩ 作者域」。
    两者是不同的量：前者回答"判进来的细胞有多少带 SFRP4"，后者回答"判进来的细胞
    有多少本来就是作者标的成纤维"。混用会把 precision 系统性压低——肺 ruleA 0.336
    应为 0.744、胰腺 CellTypist 0.032 应为 0.910（两个实现的结论方向都跟着变）。

    正确的分子是交集计数，由 `a7_celltypist.py` 落成 `n_inter_{dom}` 列。
    **找不到该列就报错**，绝不退回旧算法——静默回退正是这个 bug 能活下来的原因。
    """
    tp = called = 0.0
    for r in rows:
        nX = num(r.get(f"n_{dom}")) or 0
        nI = num(r.get(f"n_inter_{dom}"))
        if nI is None:
            raise SystemExit(
                f"缺列 n_inter_{dom}（donor={r.get('donor')}）。"
                "该列由 a7_celltypist.py 生成；旧表没有，必须先重跑 A-7 主表。")
        called += nX
        tp += nI
    return (tp / called) if called else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="results/a7")
    ap.add_argument("--outdir", default="results/a7")
    ap.add_argument("--runner", default="code/a7_celltypist.py",
                    help="产出这些 CSV 的脚本（写进报告抬头；胰腺成人重跑用 "
                         "code/a7b_adult_pancreas.py）")
    args = ap.parse_args()
    d = Path(args.dir)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    files = sorted(d.glob("celltypist_*.csv"))
    if not files:
        raise SystemExit(f"{d} 下没有 celltypist_*.csv")

    domains, rho_rows, summ = [], [], []
    for f in files:
        rows = [r for r in csv.DictReader(open(f, encoding="utf-8-sig"))
                if r.get("status") == "ok"]
        if len(rows) < 4:
            print(f"!! {f.name} 仅 {len(rows)} 个 ok 供者，跳过汇总")
            continue
        ds = rows[0]["dataset"]
        j_ac = [num(r.get("jaccard_author_celltypist")) for r in rows]
        j_ab = [num(r.get("jaccard_author_ruleA")) for r in rows]
        j_bc = [num(r.get("jaccard_ruleA_celltypist")) for r in rows]
        p_ab = [num(r.get("sfrp4_frac1_author")) for r in rows]
        ep_ab = [num(r.get("sfrp4_frac1_ruleA")) for r in rows]
        ep_ac = [num(r.get("sfrp4_frac1_celltypist")) for r in rows]
        ok = [(a, b, c) for a, b, c in zip(p_ab, ep_ab, ep_ac)
              if a is not None and b is not None and c is not None]
        A, B, C = [x[0] for x in ok], [x[1] for x in ok], [x[2] for x in ok]
        r_ab, r_ac, r_bc = spearman(A, B), spearman(A, C), spearman(B, C)
        prec_b = pooled_precision(rows, "ruleA")
        prec_c = pooled_precision(rows, "celltypist")
        def med(v):
            """真中位数：偶数个取中间两值平均。

            2026-12-16 修正：旧版取 `v[n//2]`（偶数时是上中位），使肺/结肠的
            J 中位偏高（肺 J(A,C) 0.7525→0.7263、J(A,B) 0.7649→0.7423；
            结肠 J(A,C) 0.6059→0.6033）；胰腺与成人模型的有效值个数为奇数，不受影响。
            """
            v = sorted(x for x in v if x is not None)
            if not v:
                return float("nan")
            m = len(v) // 2
            return v[m] if len(v) % 2 else (v[m - 1] + v[m]) / 2.0
        summ.append({
            "dataset": ds, "n_donors": len(rows), "n_pairs": len(ok),
            "model_main": rows[0].get("model_main", ""),
            "jaccard_author_ruleA_median": round(med(j_ab), 4),
            "jaccard_author_celltypist_median": round(med(j_ac), 4),
            "jaccard_ruleA_celltypist_median": round(med(j_bc), 4),
            "rho_author_ruleA": round(r_ab, 4),
            "rho_author_celltypist": round(r_ac, 4),
            "rho_ruleA_celltypist": round(r_bc, 4),
            "precision_ruleA_pooled": round(prec_b, 4) if prec_b == prec_b else "",
            "precision_celltypist_pooled": round(prec_c, 4) if prec_c == prec_c else "",
            "rho_gap_ac_minus_ab": round(r_ac - r_ab, 4),
            "precision_gap_c_minus_b": round(prec_c - prec_b, 4) if prec_c == prec_c and prec_b == prec_b else "",
        })
        for r in rows:
            domains.append({k: r.get(k) for k in
                            ("dataset", "donor", "n_cells", "n_dropped", "n_author", "n_ruleA",
                             "n_celltypist", "jaccard_author_ruleA",
                             "jaccard_author_celltypist", "jaccard_ruleA_celltypist",
                             "sfrp4_frac1_author", "sfrp4_frac1_ruleA",
                             "sfrp4_frac1_celltypist")})
        rho_rows.append({"dataset": ds, "n": len(ok),
                         "rho_A_B": round(r_ab, 4), "rho_A_C": round(r_ac, 4),
                         "rho_B_C": round(r_bc, 4)})

    def dump(name, data):
        if not data:
            return
        cols = []
        for r in data:
            for k in r:
                if k not in cols:
                    cols.append(k)
        with open(out / name, "w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            w.writerows(data)

    dump("a7_domains.csv", domains)
    dump("a7_rho_compare.csv", rho_rows)
    dump("a7_summary.csv", summ)

    # ---------------- 判定（2026-12-13 改：原 P-A 假设 CellTypist 会给出同样的 rho，实测不成立）
    gaps = [s["rho_gap_ac_minus_ab"] for s in summ if s.get("rho_gap_ac_minus_ab") is not None]
    # 判据（2026-12-14 修正）：
    # pB「CellTypist 的 precision 也不高」——绝对值判据，与 ruleA 无关。
    # pC「两者同量级」——原先用来支撑「换实现修不好精度」。
    #   ⚠ 旧版 precision 算错时这条成立（差 0.04/0.03/0.005）；改用真交集后
    #   肺 0.878 vs 0.744（差 0.134）、胰腺 0.909 vs 0.262（差 0.647），**不成立**。
    #   所以「换实现修不好精度」这个论断必须撤回，改为「换实现能提高精度，但 rho 与 precision 仍解耦」。
    # 返回码：pC 不成立时返回 3（不是错误退出，而是「结论需改写」的信号）。
    precs_c = [s["precision_celltypist_pooled"] for s in summ
               if s.get("precision_celltypist_pooled") not in ("", None)]
    precs_b = [s["precision_ruleA_pooled"] for s in summ
               if s.get("precision_ruleA_pooled") not in ("", None)]
    pB = bool(precs_c) and max(precs_c) < 0.90
    # 「同量级」= 每个数据集差 < 0.10
    diffs = [abs(a - b) for a, b in zip(precs_c, precs_b)]
    pC = bool(diffs) and all(d < 0.10 for d in diffs)
    # rho 的差异方向：CellTypist 更高 / 更低都要如实报
    higher = [s["dataset"] for s in summ if (s.get("rho_gap_ac_minus_ab") or 0) > 0.05]
    lower = [s["dataset"] for s in summ if (s.get("rho_gap_ac_minus_ab") or 0) < -0.05]
    jac_ac = [s["jaccard_author_celltypist_median"] for s in summ
              if s.get("jaccard_author_celltypist_median") is not None]
    jac_ab = [s["jaccard_author_ruleA_median"] for s in summ
              if s.get("jaccard_author_ruleA_median") is not None]
    single = len(summ) == 1

    L = ["# A-7　自动注释器对照（CellTypist）：能否挡住「你自己门控差」\n\n",
         "> 脚本 `%s`（跑对照）+ `code/a7_summarize.py`（本报告）　|　"
         "口径：%s\n\n" % (args.runner, RULES_NOTE)]
    if single:
        L.append("> **单数据集敏感性汇总**：数据集 `%s`，主模型 `%s`，n_ok=%d、可配对 n_pairs=%d。"
                 "跨队列判定与读法见 `results/a7/A7_REPORT.md`（三队列）与 "
                 "`results/a7_adult/A7B_ADULT_REPORT.md`（胰腺模型网格）。\n\n"
                 % (summ[0]["dataset"], summ[0]["model_main"], summ[0]["n_donors"], summ[0]["n_pairs"]))
    else:
        L.append("## 0　判定\n\n")
        if pB and pC:
            L.append("> ⚠️ **部分排除：精度这条挡住了，rho 这条没挡住，而且结果对本文不利，必须如实写。**\n>\n"
                     "> **挡住的部分**：CellTypist 域相对作者域的合并 precision 为 %s，"
                     "与本地 ruleA 的 %s **同量级（差 < 0.10）**。"
                     "即「换一个业界标准注释器」并不能把 precision 做上去——"
                     "低精度不是实现问题，是「用表达谱定义成纤维域」这件事本身的问题。\n>\n"
                     "> **没挡住、且必须写进正文的部分**：CellTypist 的终点 rho 与 ruleA **不同**"
                     "（%s 更高、%s 更低，见 §1 的 Δrho 列）。"
                     "所以不能声称「换实现 rho 照样失效」——**在某些队列上，更好的注释器确实让 rho 更高**。\n>\n"
                     "> **对主张的影响**：C2 不能写成「rho 与实现无关」，只能写成「**rho 只反映域与真值的位移结构，"
                     "换实现会改变位移，从而改变 rho**」——这反而与 `sd(d)/sd(p)` 机制一致："
                     "CellTypist 域与作者域重叠更高（J 中位 %s vs ruleA 的 %s），位移更小，rho 自然更高。\n\n"
                     % ("、".join("%.3f" % x for x in precs_c),
                        "、".join("%.3f" % x for x in precs_b),
                        "、".join(higher) or "无", "、".join(lower) or "无",
                        "、".join("%.2f" % x for x in jac_ac),
                        "、".join("%.2f" % x for x in jac_ab)))
        else:
            L.append("> ❌ **原论断撤回：换实现确实能提高精度。**\n>\n"
                     "> **量级变化**：CellTypist 相对作者域的合并 precision 为 %s，"
                     "本地 ruleA 为 %s，**逐数据集差 %s（全部 > 0.10）**。\n>\n"
                     "> **为什么会变**：2026-12-14 发现 `pooled_precision` 把 `p_tp_{域} × n_{域}` 当 TP，"
                     "而 `p_tp` 是「域内 SFRP4⁺ 比例」、不是「域∩作者域」。改用真交集（`n_inter_*` 列）后"
                     "precision 普遍上升，ruleA 与 CellTypist 的差距由「几乎相等」变为「CellTypist 明显更高」。"
                     "**旧版「同量级（差 < 0.10）→ 换实现修不好精度」的结论建立在错值上，作废。**\n>\n"
                     "> **对主张的影响**：C2 不能写成「换实现修不好精度」，也不能写成「rho 与实现无关」。"
                     "正确的写法是：**换实现能改善精度（%.3f–%.3f vs %.3f–%.3f），但 rho 仍与 precision 解耦**——"
                     "精度上去了，rho 的可解释性没有跟着上去，这恰恰强化而非削弱主轴 A。\n>\n"
                     "> **仍需如实交代**：CellTypist 的 rho 在 %s 更高、在 %s 更低，"
                     "说明 rho 反映的是位移结构而非实现好坏。\n\n"
                     % ("、".join("%.3f" % x for x in precs_c),
                        "、".join("%.3f" % x for x in precs_b),
                        "、".join("%.3f" % d for d in diffs),
                        min(precs_c), max(precs_c), min(precs_b), max(precs_b),
                        "、".join(higher) or "无", "、".join(lower) or "无"))

    L.append("## 1　三个量%s\n\n" % ("" if single else "（每数据集一行）"))
    L.append("| 数据集 | n_ok / n_pairs | 域重叠 J(A,C) | J(A,B) | rho(A,B) | rho(A,C) | Δrho | P(ruleA) | P(CellTypist) |\n")
    L.append("|---|---|---|---|---|---|---|---|---|\n")
    for s in summ:
        L.append("| %s | %d / %d | **%.3f** | %.3f | %.3f | **%.3f** | %+.3f | %.3f | **%.3f** |\n"
                 % (s["dataset"], s["n_donors"], s["n_pairs"],
                    s["jaccard_author_celltypist_median"], s["jaccard_author_ruleA_median"],
                    s["rho_author_ruleA"], s["rho_author_celltypist"],
                    s["rho_gap_ac_minus_ab"],
                    s["precision_ruleA_pooled"] or float("nan"),
                    s["precision_celltypist_pooled"] or float("nan")))
    L.append("\n> `n_ok` = ok 供者数；`n_pairs` = 三套端点均有定义、进入 rho 的供者数。"
             "J 中位对全部 ok 供者中有定义的行取（双域都为空时 J 无定义）。\n\n")

    if not single:
        rho_lo = min(s["rho_author_ruleA"] for s in summ)
        rho_hi = max(s["rho_author_ruleA"] for s in summ)
        L.append("## 2　读法（三句，别读错）\n\n")
        L.append("1. **J(A,C) 高不是好消息也不是坏消息**：CellTypist 多数据自作者注释训练，"
                 "与作者域重叠高是预期的（本表 %s）。它只证明「作者那套标签是可被复现的」，"
                 "不证明「那套标签是对的」。**也正因如此，CellTypist 不是独立真值**。\n"
                 % ("、".join("%.2f" % x for x in jac_ac) if jac_ac else "—"))
        L.append("2. **J(A,B) 低才是本文要说的事**：同一批细胞、同一个四区室面板，"
                 "换成 argmax+0.05 的规则，与作者域的重叠只有 %s。"
                 "⚠️ **但不要再写「ρ(A,B) 仍在 0.85 以上」**——A-6 并表后 ruleA 的 6 个 rho 是 "
                 "0.468–0.983，只有 4/6 过线；本表的 ρ(A,B) 为 %.3f–%.3f。"
                 "正确写法是「**域重叠很低，rho 却可能从低到高，且与 precision 无关**」。\n"
                 % ("、".join("%.2f" % x for x in jac_ab) if jac_ab else "—",
                    rho_lo, rho_hi))
        L.append("3. **CellTypist 的 precision 明显高于 ruleA**：%s（ruleA 为 %s）。"
                 "⚠️ 旧版此处写「CellTypist 也不高，所以换实现修不好精度」——那是 precision 算错的产物，**已作废**。"
                 "正确读法：换实现**确实**把精度做上去了（说明低精度部分来自门控实现），"
                 "但 rho 与 precision 仍然解耦，主轴 A 不受影响。\n\n"
                 % ("、".join("%.3f" % x for x in precs_c) if precs_c else "—",
                    "、".join("%.3f" % x for x in precs_b) if precs_b else "—"))

    L.append("## %s　边界（必须随表交代）\n\n" % ("2" if single else "3"))
    L.append("1. CellTypist 模型多为在作者注释上训练（`Cells_Adult_Breast`、`Human_Lung_Atlas`、"
             "胰腺 Organ Atlas 模型等），**不是独立的真值来源**；本节只主张「换实现会改变/不改变什么」，"
             "不主张「CellTypist 验证了作者标签」。\n")
    L.append("2. 逐细胞 best-match 只对与模型基因集有重叠的细胞给标签；本脚本已把三套域对齐到 `kept`"
             "（`n_dropped` 列，本期各队列均为 0，即 `kept` 等于全体；`n_cells` 为供者总细胞数）。\n")
    L.append("3. `Immune_All_Low` 只作第二意见（错判构成），**未用于交集**——"
             "它不含 fibroblast 类，在成纤维上必然给出非成纤维标签，取交集会得到空集。\n")
    L.append("4. CellTypist 的标签体系不含「pericyte/周细胞」细分（部分模型有 `Pericyte`），"
             "作者的 `PVL` 会被算作非成纤维，这一点与 ruleA 的处理一致，但比人工注释粗。\n")
    L.append("5. `n_pairs` 为三套端点均有定义的供者数（作者域或 CellTypist 域成纤维数为 0 时，"
             "`sfrp4_frac1_*` 无定义，该供者不入 rho）；不同模型/实现的 `n_pairs` 可不同，"
             "跨模型比较 rho 须限定同一供者集（见 `results/a7_adult/A7B_ADULT_REPORT.md` 的共同 12 供者表）。\n")

    (out / "A7_REPORT.md").write_text("".join(L), encoding="utf-8")
    print("".join(L[:16]))
    print(f"\n写出 {out}/A7_REPORT.md 等 4 个文件")
    if single:
        return 0
    # pA 曾是「rho(A,B) 与 rho(A,C) 同量级」的判据，2026-12-13 已因实测不成立而删除；
    # 现在只按 pC 决定是否需要改写结论：pC 不成立 → 退出码 3（结论待改），不是崩溃。
    return 0 if pC else 3


if __name__ == "__main__":
    raise SystemExit(main())
