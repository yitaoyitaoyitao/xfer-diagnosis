# micromamba activate Seurat
# radian
suppressWarnings(suppressMessages(library(Matrix)))
base <- "/home/xiutao/exDrive/smb_share/PaperA_manual_check/raw/GSE198732/"

meta <- readRDS("GSE198732_RM.metadata.rds")
x    <- readRDS("GSE198732_RM.raw.counts.matrix.rds")

cat("counts dim:", paste(dim(x), collapse=" x "), " class:", class(x), "\n")
#counts dim: 32738 x 86136  class: dgCMatrix

cmn <- colnames(x); rmn <- rownames(x)
cat("overlap cells:", length(intersect(cmn, rownames(meta))), "/", length(cmn), "\n")
#overlap cells: 86136 / 86136

# 只保留未分选活细胞门（Live_singlet）——这是本队列唯一未经过分选的群体，
# 也是唯一能与 GSE161529 "Normal Total cells" 口径对应的部分。
keep <- rownames(meta)[meta$Sort == "Live_singlet"]
keep <- intersect(keep, cmn)
cat("live_singlet cells matched:", length(keep), "\n")
#live_singlet cells matched: 44546
writeLines(rmn, file.path(base, "genes.tsv"))
x <- x[, keep, drop = FALSE]

smp <- as.character(meta[keep, "Sample"])
cat("donors kept:", length(unique(smp)), "\n")
#donors kept: 28
donors <- sort(unique(smp))
counts_tab <- data.frame(donor = donors, n_cells = as.integer(table(smp)[donors]),
                         stringsAsFactors = FALSE)
write.csv(counts_tab, file.path(base, "donor_cellcounts.csv"), row.names = FALSE)

for (d in donors) {
  cells <- keep[smp == d]
  sub <- x[, cells, drop = FALSE]
  writeMM(sub, file.path(base, "mtx", paste0(d, ".mtx")))
  writeLines(cells, file.path(base, "mtx", paste0(d, "_barcodes.tsv")))
  cat(sprintf("  %-8s cells=%6d nnz=%d\n", d, length(cells), length(sub@x)))
}
  # RM142    cells=  1241 nnz=4395794
  # RM166    cells=   457 nnz=1258609
  # RM169    cells=   471 nnz=1136877
  # RM172    cells=   110 nnz=216703
  # RM176    cells=   171 nnz=397948
  # RM181    cells=  1111 nnz=2419213
  # RM183    cells=   477 nnz=1311684
  # RM192    cells=   839 nnz=2851169
  # RM193    cells=   647 nnz=1749370
  # RM198    cells=  2563 nnz=6319221
  # RM203    cells=  1033 nnz=2557492
  # RM216    cells=   617 nnz=1909655
  # RM222    cells=   812 nnz=2100095
  # RM231    cells=  1346 nnz=3341464
  # RM234    cells=  2134 nnz=5240277
  # RM248    cells=  2012 nnz=5572975
  # RM249    cells=  1598 nnz=4888091
  # RM253    cells=   664 nnz=1942634
  # RM261    cells=   731 nnz=1673114
  # RM263    cells=  4203 nnz=11469607
  # RM264    cells=  4080 nnz=6409055
  # RM272    cells=  6035 nnz=11156034
  # RM273    cells=  2525 nnz=5700469
  # RM274    cells=   768 nnz=1545287
  # RM278    cells=   779 nnz=2028330
  # RM282    cells=  4961 nnz=11578587
  # RM288    cells=  1423 nnz=3676746
  # RM307    cells=   738 nnz=1588206


# 元数据子集另存（含作者细胞类型注释 Type）
m2 <- meta[keep, , drop = FALSE]
m2$cell <- rownames(m2)
write.csv(m2, file.path(base, "meta_live.csv"), row.names = FALSE)
cat("done. meta_live rows:", nrow(m2), "\n")
#done. meta_live rows: 44546
