import sys, re, numpy as np, scipy.sparse as sp
sys.path.insert(0, "scripts")
import scanpy as sc
import a5_gate as G
from a_r2_audit2 import AUDIT2
from pathlib import Path

DS = sys.argv[1]; DONORS = sys.argv[2].split(",")
a0, src = G.load_counts(Path("raw/%s.h5ad" % DS))
pat = re.compile(G.PAT_FIB, re.I)
truth_all = np.array([bool(pat.search(str(x))) for x in a0.obs["cell_type"].astype(str)])
print("dataset", DS, src, a0.shape)

for dn in DONORS:
    mask = (a0.obs["donor_id"].astype(str) == dn).to_numpy()
    sub = G.subset_donor(a0, mask)
    truth = truth_all[mask]
    X = sub.X
    X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
    n = np.asarray(X.sum(1)).ravel()
    s = sub.copy(); s.X = s.X.astype(np.float32)
    U = s.X.multiply(1e4 / np.maximum(n, 1.0)[:, None]).tocsr().astype(np.float32)
    s.X = U.copy(); sc.pp.log1p(s)
    for comp, genes in AUDIT2.items():
        g = [x for x in genes if x in s.var_names]
        if g:
            sc.tl.score_genes(s, g, score_name="a_" + comp, ctrl_size=50, random_state=G.SEED)
    comps = list(AUDIT2)
    S = s.obs[["a_" + c for c in comps]].to_numpy(float)
    fi = comps.index("fib")
    fib = S[:, fi]; off = np.delete(S, fi, axis=1).max(1); mg = off - fib
    flag = mg > 0.05
    print("\n--", dn, "cells", int(mask.sum()), "true_fib", int(truth.sum()))
    for lab, m in (("fib", truth), ("nonfib", ~truth)):
        if m.sum() < 10: continue
        print("  %-7s N_med=%7.0f  fibscore med=%6.3f p10=%6.3f p90=%6.3f  offscore med=%6.3f"
              % (lab, np.median(n[m]), np.median(fib[m]), np.quantile(fib[m], .1),
                 np.quantile(fib[m], .9), np.median(off[m])))
    print("  true_fib: N<500 %.2f  fibscore<=0 %.2f  flagged %.3f"
          % (np.mean(n[truth] < 500), np.mean(fib[truth] <= 0), np.mean(flag[truth])))
    f = flag[truth]
    print("  flagged  fibscore med=%6.3f  N_med=%6.0f | not flagged fibscore med=%6.3f N_med=%6.0f"
          % (np.median(fib[truth][f]) if f.sum() else np.nan, np.median(n[truth][f]) if f.sum() else np.nan,
             np.median(fib[truth][~f]) if (~f).sum() else np.nan, np.median(n[truth][~f]) if (~f).sum() else np.nan))
