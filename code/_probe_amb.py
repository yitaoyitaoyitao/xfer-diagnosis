import sys, re, numpy as np, scipy.sparse as sp
sys.path.insert(0, "scripts")
import a5_gate as G
from pathlib import Path

DS = sys.argv[1] if len(sys.argv) > 1 else "31f657dc"
a, src = G.load_counts(Path("raw/%s.h5ad" % DS))
X = a.X.tocsr(); nm = np.asarray(a.var_names); lab = a.obs["cell_type"].astype(str).to_numpy()
tot = np.asarray(X.sum(1)).ravel()
print("dataset", DS, "counts", src, a.shape, "library", int(tot.sum()), "mean/cell", int(tot.mean()))

def g(name):
    w = np.where(nm == name)[0]
    if not len(w):
        return np.zeros(a.n_obs)
    return np.asarray(X[:, int(w[0])].todense()).ravel()

cts = ["pancreatic acinar cell", "type B pancreatic cell", "pancreatic A cell",
       "pancreatic stellate cell", "macrophage", "endothelial cell",
       "pancreatic ductal cell", "epithelial cell", "alveolar type II fibroblast",
       "alveolar macrophage", "fibroblast of lung", "bronchial epithelial cell",
       "respiratory goblet cell", "alveolar type 1 fibroblast", "natural killer cell",
       "T cell", "CD4-positive, alpha-beta T cell", "capillary endothelial cell"]
for ct in cts:
    m = lab == ct
    if m.sum() < 5:
        continue
    ins = np.median(g("INS")[m]); gcg = np.median(g("GCG")[m])
    cpa = np.median(g("CPA1")[m]); cel = np.median(g("CEL")[m])
    sft = np.median(g("SFTPC")[m])
    print("%-34s n=%6d tot_med=%8.0f INS=%7.0f GCG=%6.0f CPA1=%6.0f CEL=%5.0f SFTPC=%5.0f"
          % (ct, m.sum(), np.median(tot[m]), ins, gcg, cpa, cel, sft))

tt = np.where(np.array([bool(re.search(r"t cell|cd4|cd8", s, re.I)) for s in lab]))[0]
print("T-like n", len(tt))
if len(tt):
    c = int(tt[0]); row = X[c].toarray().ravel(); o = np.argsort(-row)[:12]
    print("  T cell idx", c, "total", int(tot[c]), [(str(nm[i]), int(row[i])) for i in o])
    print("  CD3D/CD3E/CD2/PTPRC:", [(k, int(g(k)[c])) for k in ["CD3D", "CD3E", "CD2", "PTPRC"]])

fib = np.array([bool(re.search(r"fibroblast|stellate|myofibro|pericyte|mesenchym|stromal", s, re.I)) for s in lab])
for panel, genes in (("islet", ["INS", "GCG", "SST", "CHGA", "CHGB", "IAPP"]),
                     ("acinar", ["PRSS1", "CPA1", "CTRB1", "CTRB2", "CTRC", "CEL", "PNLIP", "GP2"]),
                     ("alveolar", ["SFTPC", "SFTPB", "SFTPA1", "AGER", "HOPX", "NAPSA"])):
    gs = [x for x in genes if x in nm]
    cols = [int(np.where(nm == x)[0][0]) for x in gs]
    s = np.asarray(X[fib][:, cols].sum(1)).ravel()
    print("%-10s present %d genes; true-fib UMI/cell mean=%.3f ge1=%.3f ge2=%.3f max=%d  frac_of_UMI=%.5f"
          % (panel, len(gs), s.mean(), float((s >= 1).mean()), float((s >= 2).mean()),
             int(s.max()), s.sum() / tot[fib].sum()))
    # 免疫/内皮哨兵
    sent = np.array([bool(re.search(r"macrophage|endothelial|natural killer|t cell|b cell|plasma|monocyte|dendritic|mast", s0, re.I)) for s0 in lab])
    s2 = s[sent & fib.__invert__()] if sent.sum() else np.array([0.0])
    print("%-10s sentinel UMI/cell mean=%.3f ge1=%.3f  n_sent=%d" % ("", s2.mean(), float((s2 >= 1).mean()), int(sent.sum())))
