import sys, re, numpy as np, scipy.sparse as sp, csv
sys.path.insert(0, "scripts")
import scanpy as sc
import a5_gate as G
from a_r2_audit2 import AUDIT2
from pathlib import Path

pat = re.compile(G.PAT_FIB, re.I)
out = []
for DS in ("31f657dc", "01ff5cf0"):
    a0, src = G.load_counts(Path("raw/%s.h5ad" % DS))
    truth_all = np.array([bool(pat.search(str(x))) for x in a0.obs["cell_type"].astype(str)])
    for dn in list(a0.obs["donor_id"].astype(str).unique()):
        mask = (a0.obs["donor_id"].astype(str) == dn).to_numpy()
        if int((truth_all & mask).sum()) < G.MIN_FIB or int((~truth_all & mask).sum()) < G.MIN_NONFIB:
            continue
        sub = G.subset_donor(a0, mask)
        truth = truth_all[mask]
        X = sub.X
        X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
        n = np.asarray(X.sum(1)).ravel()
        s = sub.copy(); s.X = s.X.astype(np.float32)
        s.X = s.X.multiply(1e4 / np.maximum(n, 1.0)[:, None]).tocsr().astype(np.float32)
        sc.pp.log1p(s)
        for comp, genes in AUDIT2.items():
            g = [x for x in genes if x in s.var_names]
            if g:
                sc.tl.score_genes(s, g, score_name="a_" + comp, ctrl_size=50, random_state=G.SEED)
        comps = list(AUDIT2)
        S = s.obs[["a_" + c for c in comps]].to_numpy(float)
        fi = comps.index("fib")
        fib = S[:, fi]; off = np.delete(S, fi, axis=1).max(1)
        flag = (off - fib) > 0.05
        # 静默：纤维面板分数 <= 0；以及被判非目标的真成纤维里有多少是静默的
        sil = fib[truth] <= 0
        out.append({"dataset": DS, "donor": dn, "n_fib": int(truth.sum()),
                    "silent_frac": round(float(sil.mean()), 4),
                    "N_lt500": round(float(np.mean(n[truth] < 500)), 4),
                    "floor": round(float(flag[truth].mean()), 4),
                    "floor_among_silent": round(float(flag[truth][sil].mean()), 4) if sil.sum() else "",
                    "floor_among_active": round(float(flag[truth][~sil].mean()), 4) if (~sil).sum() else "",
                    "share_of_floor_from_silent": round(float(sil.sum() and (flag[truth] & sil).sum() / max(1, flag[truth].sum())), 4)})
        print(dn, out[-1], flush=True)

p = "results/ambient_silent.csv"
with open(p, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
print("written", p)
