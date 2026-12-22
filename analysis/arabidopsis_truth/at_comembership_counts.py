"""Co-membership universe of the primary and sensitivity Arabidopsis truths (regulons of 5 to 500 genes; truth structure only).
Usage: python3 -E -P at_comembership_counts.py <results/arabidopsis_truth>"""
import os, sys
import numpy as np, pandas as pd
from scipy import sparse
OUT = sys.argv[1]; rows = []
for tag in ["primary_top1000_m1000to0_any", "sensitivity_top500_m1000to0_nearest"]:
    E = pd.read_csv(os.path.join(OUT, f"edges_{tag}.csv.gz"))
    sz = E.groupby("regulator").size(); keep = sz[(sz >= 5) & (sz <= 500)].index
    Eg = E[E.regulator.isin(keep)]
    genes = sorted(set(Eg.target)); gi = {g: i for i, g in enumerate(genes)}; ri = {r: i for i, r in enumerate(keep)}
    M = sparse.csr_matrix((np.ones(len(Eg)), ([ri[r] for r in Eg.regulator], [gi[g] for g in Eg.target])), shape=(len(keep), len(genes)))
    C = (M.T @ M).tocoo(); pos = int((C.row < C.col).sum()); n = len(genes); pairs = n * (n - 1) // 2
    gpg = np.asarray(M.sum(0)).ravel()
    rows.append(dict(rule=tag, groups=len(keep), genes_in_groups=n, pairs=pairs, positive_pairs=pos, base_rate=pos / pairs,
                     groups_per_gene_median=float(np.median(gpg)), groups_per_gene_max=int(gpg.max())))
pd.DataFrame(rows).to_csv(os.path.join(OUT, "comembership_counts.csv"), index=False); print(pd.DataFrame(rows).to_string())
