# 结肠 A-7 重跑 · 收尾步骤

> 2026-12-14 09:2x 启动，3 片并行。跑完后按下面做。

## 1　等它跑完

```bash
ssh lan-ubuntu 'cat /home/xiutao/E/sfrp4_tnbc101/p2/xfersim/colon_done.txt'   # 出现 ALL_DONE 即完成
ssh lan-ubuntu 'grep -ch "\[ok\]" /home/xiutao/E/sfrp4_tnbc101/p2/xfersim/a7col_0*.log'
```

## 2　合并三片（**必须按 donor 去重并核对总数 = 588**）

```bash
ssh lan-ubuntu 'cd /home/xiutao/E/sfrp4_tnbc101/p2/xfersim && \
  head -1 results/a7_colon/c00/celltypist_05a8c945.csv > results/a7_new/celltypist_05a8c945.csv && \
  for i in 00 01 02; do tail -n +2 results/a7_colon/c$i/celltypist_05a8c945.csv >> results/a7_new/celltypist_05a8c945.csv; done && \
  wc -l results/a7_new/celltypist_05a8c945.csv'
```

预期行数 = 588 + 1（表头）。**不等于就停下**——分片是按行切的，`split -n l/3` 可能把某供者切进两片。

## 3　重跑汇总

```bash
ssh lan-ubuntu 'cd /home/xiutao/E/sfrp4_tnbc101/p2/xfersim && \
  /home/xiutao/E/venvs/p2traj/bin/python a7_summarize.py --dir results/a7_new --outdir results/a7_new'
```

## 4　拉回本地替换

```bash
scp lan-ubuntu:/home/xiutao/E/sfrp4_tnbc101/p2/xfersim/results/a7_new/celltypist_05a8c945.csv \
    paperA_xfer_diagnosis/results/a7/
scp lan-ubuntu:/home/xiutao/E/sfrp4_tnbc101/p2/xfersim/results/a7_new/a7_summary.csv \
    paperA_xfer_diagnosis/results/a7/
```

## 5　改断言（F60/F61/F65/F66 的 precision 与 report 数字）

改完必须 `python code/freeze.py --audit` + `bash code/gate.sh`。

## 6　重写 A7_REPORT.md 的第 0 节与 §1 表

**原结论作废**：旧报告说「CellTypist 与 ruleA 同量级（差 < 0.10）→ 换实现修不好精度」。
新值肺 0.878 vs 0.744、胰腺 0.910 vs 0.262，方向反了：**换实现精度明显更好**。
主张需要重写为「换实现能提高精度，但 rho 与 precision 仍然解耦」——
这条要看结肠落地后是否成立。
