# -*- coding: utf-8 -*-
"""把新队列（结肠 05a8c945）的逐供者表并入已有的两队列表，产出三队列并表。

为什么要并表而不是分开算：
  - `a5_rho.py` / `a5_summarize.py` / `a_std_sim.py` 全部按 `dataset` 分组，
    并表后每个队列仍是独立单元，不会把结肠混进肺/胰腺的合并比；
  - 但「跨队列」的量（抽样地板随 n 的曲线、rho 与 P 的跨单元相关）必须用同一张表，
    否则分母不一致。

列处理：取并集，缺失填空。**不重排已有行**，结肠行追加在后 —— 保证已有 27 供者
的数字逐字节可比（旧表 md5 已记入 A5_BATCH_REPORT.md）。

用法：
  python a_merge_cohorts.py --base gate_per_donor.csv --add colon_r2/gate_per_donor.csv \
      --out gate_per_donor_all.csv --snapshot gate_per_donor_2cohort.csv
"""
import argparse
import csv
import hashlib
import sys
from pathlib import Path


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True, help="两队列表（肺 01ff5cf0 + 胰 31f657dc）")
    ap.add_argument("--add", required=True, help="新队列表（结肠 05a8c945）")
    ap.add_argument("--out", required=True)
    ap.add_argument("--snapshot", default="", help="若提供，先把 base 复制到此名作快照")
    a = ap.parse_args()

    base_p, add_p = Path(a.base), Path(a.add)
    base = list(csv.DictReader(open(base_p, encoding="utf-8-sig")))
    add = list(csv.DictReader(open(add_p, encoding="utf-8-sig")))

    # 列并集：base 顺序优先，add 的新列追加在后
    cols = list(base[0].keys())
    for c in add[0].keys():
        if c not in cols:
            cols.append(c)

    # 数据集不得重叠，否则「追加」会静默覆盖语义
    ds_base = {r["dataset"] for r in base}
    ds_add = {r["dataset"] for r in add}
    if ds_base & ds_add:
        print(f"[ERROR] 数据集重叠：{sorted(ds_base & ds_add)}", file=sys.stderr)
        return 2

    rows = base + add
    if a.snapshot:
        snap = Path(a.snapshot)
        snap.write_bytes(base_p.read_bytes())
        print(f"快照 → {snap}  md5={md5(snap)}")

    out_p = Path(a.out)
    with open(out_p, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore", restval="")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})

    # ---- 核验：旧行必须逐格不变 ----
    back = list(csv.DictReader(open(out_p, encoding="utf-8-sig")))
    assert len(back) == len(rows), (len(back), len(rows))
    bad = 0
    for i, r in enumerate(base):
        for c in base[0]:
            if str(back[i].get(c, "")) != str(r.get(c, "")):
                bad += 1
    print(f"并表 {len(base)} + {len(add)} = {len(rows)} 行，{len(cols)} 列")
    print(f"旧行逐格校验：{'通过（0 差异）' if bad == 0 else f'失败 {bad} 处'}")
    print(f"base md5={md5(base_p)}\nadd  md5={md5(add_p)}\nout  md5={md5(out_p)}")
    for ds in sorted({r["dataset"] for r in rows}):
        sub = [r for r in rows if r["dataset"] == ds]
        ok = [r for r in sub if r.get("status") == "ok"]
        print(f"  {ds}  rows={len(sub)}  ok={len(ok)}")
    return 0 if bad == 0 else 3


if __name__ == "__main__":
    raise SystemExit(main())
