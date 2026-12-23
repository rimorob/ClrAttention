"""Entropy of the walk from each gene against the number of steps k. No truth is used.
For each gene i, H_i(k) = entropy of row i of P^k (computed exactly), N_i(k) = exp(H) = genes effectively occupied.
Operators (signed first score S, lazy walk stay 1/2): 'top50' top-50 positive partners, width 1 (current);
'all_w1' every other gene is a partner, width 1; 'all_matched' every gene a partner, one global width giving the same
median effective partners as top50. Each has a rewired control: the same row weights sent to randomly chosen targets.
Stated before running: all_w1 saturates within a few steps, because thousands of near-zero scores together outweigh
the top partners.
A 'pause' is an interior local minimum of the growth slope d log N / d log k followed by a later rise; its depth is
the rise. No threshold is applied: real and rewired distributions are compared."""
import sys, time
import numpy as np, scipy.sparse as sp

ds = sys.argv[1]; out = "results/entropy_curves"; K = 64
G = int(open(f"{out}/S_{ds}.n").read())
S = np.fromfile(f"{out}/S_{ds}.f32", dtype=np.float32).reshape(G, G).astype(np.float32)
np.fill_diagonal(S, -np.inf)
rng = np.random.default_rng(1)

def top50():
    idx = np.argpartition(-S, 50, axis=1)[:, :50]; v = np.take_along_axis(S, idx, 1)
    w = np.where(v > 0, np.exp(v - v.max(1, keepdims=True)), 0.0); tot = w.sum(1)
    w = w / np.where(tot > 0, tot, 1)[:, None]
    return idx, w.astype(np.float32), tot > 0

def sparse_lazy(idx, w, has):
    A = sp.csr_matrix((w.ravel(), (np.repeat(np.arange(G), 50), idx.ravel())), shape=(G, G))
    stay = np.where(has, 0.5, 1.0)
    return (sp.diags(stay) + 0.5 * A).tocsr().astype(np.float32)

def dense_A(tau):
    M = S / tau; M = M - M.max(1, keepdims=True); np.exp(M, out=M); M /= M.sum(1, keepdims=True)
    return M

def eff(A):   # effective partners per row
    return np.exp(-np.sum(A * np.log(np.where(A > 0, A, 1.0)), axis=1))

def lazy_dense(A):
    P = 0.5 * A; P[np.diag_indices(G)] += 0.5
    return P

def curves(P, label):
    N = np.empty((G, K), dtype=np.float32); Q = P.toarray() if sp.issparse(P) else P.copy(); t0 = time.time()
    for k in range(K):
        if k: Q = np.asarray(P @ Q, dtype=np.float32)
        N[:, k] = eff(Q)
    print(f"{ds} {label}: median N at k=1,3,9,27,64 = {np.round(np.median(N[:, [0, 2, 8, 26, 63]], 0), 1)}  ({time.time()-t0:.0f}s)", flush=True)
    return N

res = {}; info = {}
idx, w, has = top50()
e = np.exp(-np.sum(w * np.log(np.where(w > 0, w, 1.0)), axis=1)); target = float(np.median(e[has])); info["top50_eff"] = target
info["genes_without_partner"] = int((~has).sum())
res["top50"] = curves(sparse_lazy(idx, w, has), "top50")
# rewired top50: same weights, 50 distinct random targets (never self)
ridx = np.stack([rng.choice(G - 1, 50, replace=False) for _ in range(G)]); ridx += (ridx >= np.arange(G)[:, None])
res["top50_rewired"] = curves(sparse_lazy(ridx, w, has), "top50 rewired")

def rewire_dense(A):
    B = np.zeros_like(A)
    for i in range(G):
        o = np.r_[0:i, i + 1:G]; B[i, o] = A[i, o][rng.permutation(G - 1)]
    return B

lo, hi = 0.02, 2.0
for _ in range(30):
    mid = (lo * hi) ** 0.5
    if np.median(eff(dense_A(mid))) > target: hi = mid
    else: lo = mid
info["matched_width"] = mid
for name, tau in [("all_w1", 1.0), ("all_matched", mid)]:
    A = dense_A(tau); info[name + "_eff"] = float(np.median(eff(A)))
    res[name] = curves(lazy_dense(A), name)
    res[name + "_rewired"] = curves(lazy_dense(rewire_dense(A)), name + " rewired")
print(info)
np.savez_compressed(f"{out}/curves_{ds}.npz", **res, **{f"info_{k}": v for k, v in info.items()})
