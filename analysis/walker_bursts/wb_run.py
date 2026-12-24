"""Single walkers on the real networks and their rewired controls (operators as in analysis/entropy_curves/ec_run.py).
One walker from every gene, 8192 steps. No truth is used.
  top50       : top-50 positive partners, width 1 (current method)
  all_matched : every gene a partner, one width matching top50's median effective partners
Rewired: the same row weights sent to randomly chosen targets.
    python wb_run.py m3d|yeast   (needs results/walker_bursts/S_<ds>.f32 from ec_export.R)"""
import json, sys
import numpy as np
from wb_lib import walk, summarise, lazy_dense, lazy_sparse

ds = sys.argv[1]; out = "results/walker_bursts"; T = 8192
G = int(open(f"{out}/S_{ds}.n").read())
S = np.fromfile(f"{out}/S_{ds}.f32", dtype=np.float32).reshape(G, G)
np.fill_diagonal(S, -np.inf)
rng = np.random.default_rng(1)

def eff(p):
    return np.exp(-np.sum(p * np.log(np.where(p > 0, p, 1.0)), axis=1))

def dense_A(tau):
    M = S / tau; M = M - M.max(1, keepdims=True); np.exp(M, out=M); M /= M.sum(1, keepdims=True)
    return M

idx = np.argpartition(-S, 50, axis=1)[:, :50]; v = np.take_along_axis(S, idx, 1)
w = np.where(v > 0, np.exp(v - v.max(1, keepdims=True)), 0.0); tot = w.sum(1); has = tot > 0
w = w / np.where(has, tot, 1)[:, None]
target = float(np.median(eff(w)[has]))
ridx = np.stack([rng.choice(G - 1, 50, replace=False) for _ in range(G)]); ridx += (ridx >= np.arange(G)[:, None])
lo, hi = 0.02, 2.0
for _ in range(30):
    mid = (lo * hi) ** 0.5
    if np.median(eff(dense_A(mid))) > target: hi = mid
    else: lo = mid

res = {"info": {"top50_eff": target, "matched_width": mid, "genes": G, "steps": T}}

def do(name, C, ix):
    res[name] = summarise(walk(C, ix, T, 1))
    print(ds, name, "done", flush=True)

do("top50", *lazy_sparse(idx, w, has))
do("top50_rewired", *lazy_sparse(ridx, w, has))
A = dense_A(mid)
do("all_matched", *lazy_dense(A))
for i in range(G):
    o = np.r_[0:i, i + 1:G]; A[i, o] = A[i, o][rng.permutation(G - 1)]
do("all_matched_rewired", *lazy_dense(A))
json.dump(res, open(f"{out}/walkers_{ds}.json", "w"), indent=1)
