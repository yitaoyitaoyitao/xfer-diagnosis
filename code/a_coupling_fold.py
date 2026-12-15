#!/usr/bin/env python
"""
倍数换算：把 `empirical_coupling.csv` 里的 lfc 换算成「倍数」。

为什么单独写一个脚本（上一版就是漏了这一步）
--------------------------------------------
`lfc_as_fold.csv` 上一版是**在对话里现算、没有生成脚本**的，而且换算底数用错了：
`31_coupling_sim.py` 的 `pooled_lfc` 是 `np.log2(...)`，所以 1 个 lfc 单位 = 2 倍，
不是 e 倍。错用 exp 会让 176078 的区室丰度从 3.97× 虚报成 7.31×，而同一份产物里的
`comp_inflate` 用的却是 `np.exp2`（0.730）——两个数字放在一起自相矛盾。

底数的证据（三条独立同向，不是猜的）：
  1. `pooled_lfc` 的函数体就是 `np.log2`
  2. 恒等式 `log2FC_obs − log2FC_true = 2β̂/ln2` 在本表上精确成立
     （176078：2×(−0.15751)/ln2 = −0.45447，`comp_bias` = −0.45447）
  3. `comp_inflate = np.exp2(comp_bias)`，即 2^(comp_bias)

换算口径
--------
    *_x      = 2 ** *_lfc
    ratio_*  = 2 ** (comp_*_lfc − ep_*_lfc)
               ≡ comp_*_x / ep_*_x        （自洽，脚本内会核对）

`ep` 是 endpoint（状态终点：域内 SFRP4⁺ 比例 `pos_true/a`），**不是 epithelial**。
分组：同一队列内按 `comp_true` 中位数把供者分成高/低两组（`g = comp_true > median`），
即「区室丰富 vs 贫乏」两组。

自检（不通过即非零退出）
------------------------
  a. 每条断言值 = 2 ** 源表 lfc（差值 ≤ 1e-6）
  b. 恒等式 2β̂/ln2 ≈ comp_bias（差值 ≤ 1e-6）
  c. ratio × ep_x = comp_x（比值与分项自洽）
  d. 重新蒸发（用表内 *_x 反算）与源表 lfc 一致

用法：
    python code/a_coupling_fold.py                 # 只写 results/coupling/lfc_as_fold.csv
    python code/a_coupling_fold.py --check-only     # 只跑自检，不写文件
"""

import argparse
import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "results" / "coupling" / "empirical_coupling.csv"
OUT = ROOT / "results" / "coupling" / "lfc_as_fold.csv"

# 与 31_coupling_sim.py 的 pooled_lfc 一致：是 log2，不是 ln
LOG_BASE = 2.0
BASE_SYM = "2"

PAIRS = [("comp", "comp_true", "comp_obs"), ("ep", "ep_true", "ep_obs")]
TOL = 1e-6


def read_src():
    if not SRC.exists():
        sys.exit(f"缺源表 {SRC}")
    with open(SRC, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def fold(lfc):
    return LOG_BASE ** float(lfc)


def build(rows):
    out = []
    for r in rows:
        rec = {"cohort": r["cohort"]}
        for _, t, o in PAIRS:
            rec[f"{t}_lfc"] = float(r[f"{t}_lfc"])
            rec[f"{o}_lfc"] = float(r[f"{o}_lfc"])
            rec[f"{t}_x"] = fold(r[f"{t}_lfc"])
            rec[f"{o}_x"] = fold(r[f"{o}_lfc"])
        rec["ratio_true_lfc"] = rec["comp_true_lfc"] - rec["ep_true_lfc"]
        rec["ratio_obs_lfc"] = rec["comp_obs_lfc"] - rec["ep_obs_lfc"]
        rec["ratio_true"] = fold(rec["ratio_true_lfc"])
        rec["ratio_obs"] = fold(rec["ratio_obs_lfc"])
        out.append(rec)
    return out


def selfcheck(rows, recs):
    """四条自检；任何一条不过即非零退出。"""
    probs = []
    by = {r["cohort"]: r for r in rows}
    for rec in recs:
        c = rec["cohort"]
        # a. 换算 = 2 ** lfc
        for k in ("comp_true", "comp_obs", "ep_true", "ep_obs"):
            want = LOG_BASE ** rec[f"{k}_lfc"]
            if abs(rec[f"{k}_x"] - want) > TOL:
                probs.append(f"{c} {k}_x {rec[f'{k}_x']:.6f} ≠ 2**{rec[f'{k}_lfc']:.6f}")
        # c. ratio × ep_x = comp_x（比值与分项自洽）
        for s in ("true", "obs"):
            lhs = rec[f"ratio_{s}"] * rec[f"ep_{s}_x"]
            if abs(lhs - rec[f"comp_{s}_x"]) > TOL * max(1.0, rec[f"comp_{s}_x"]):
                probs.append(f"{c} ratio_{s}×ep_{s}_x = {lhs:.6f} ≠ comp_{s}_x "
                             f"{rec[f'comp_{s}_x']:.6f}")
        # d. 反算：log2(x) 回到源表 lfc
        for k in ("comp_true", "comp_obs", "ep_true", "ep_obs"):
            back = math.log(rec[f"{k}_x"], LOG_BASE)
            if abs(back - float(by[c][f"{k}_lfc"])) > TOL:
                probs.append(f"{c} 反算 {k} {back:.6f} ≠ 源表 {by[c][f'{k}_lfc']}")
    # b. 恒等式：log2FC_obs − log2FC_true = 2β̂/ln2（源表自带交叉验证）
    for r in rows:
        left = float(r["comp_obs_lfc"]) - float(r["comp_true_lfc"])
        right = 2.0 * float(r["beta_hat"]) / math.log(2.0)
        if abs(left - right) > TOL:
            probs.append(f"{r['cohort']} 恒等式 {left:.6f} ≠ 2β̂/ln2 {right:.6f}"
                         "（若只差 ln2 因子，说明 pooled_lfc 其实用的是 ln）")
        if abs(left - float(r["comp_bias"])) > TOL:
            probs.append(f"{r['cohort']} 恒等式 {left:.6f} ≠ comp_bias {r['comp_bias']}")
    return probs


def write(recs):
    cols = ["cohort",
            "comp_true_lfc", "comp_obs_lfc", "ep_true_lfc", "ep_obs_lfc",
            "comp_true_x", "comp_obs_x", "ep_true_x", "ep_obs_x",
            "ratio_true_lfc", "ratio_obs_lfc", "ratio_true", "ratio_obs"]
    with open(OUT, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for rec in recs:
            w.writerow({k: (rec[k] if k == "cohort" else f"{rec[k]:.6f}") for k in cols})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check-only", action="store_true")
    args = ap.parse_args()

    rows = read_src()
    recs = build(rows)
    probs = selfcheck(rows, recs)

    print(f"[fold] 底数 = {BASE_SYM}（pooled_lfc = np.log2）；队列 {len(recs)} 个")
    print(f"{'cohort':<12}{'量':<6}{'真实':>8}{'报出':>8}{'方向':>8}")
    for rec in recs:
        for name, t, o in PAIRS:
            d = "↓压缩" if rec[f"{o}_x"] < rec[f"{t}_x"] else "↑放大"
            print(f"{rec['cohort']:<12}{name:<6}{rec[f'{t}_x']:>8.3f}{rec[f'{o}_x']:>8.3f}{d:>8}")
        d = "↓压缩" if rec["ratio_obs"] < rec["ratio_true"] else "↑放大"
        print(f"{rec['cohort']:<12}{'ratio':<6}{rec['ratio_true']:>8.2f}"
              f"{rec['ratio_obs']:>8.2f}{d:>8}")

    if probs:
        print("\n❌ 自检未通过：")
        for p in probs:
            print("  -", p)
        return 1
    print("\n✅ 自检通过：换算=2**lfc、ratio 与分项自洽、反算一致、恒等式成立")

    if args.check_only:
        print("[fold] --check-only，未写文件")
        return 0
    write(recs)
    print(f"[fold] 写出 {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
