import sys, json, numpy as np
sys.path.insert(0, "/tmp/claude-1000/s/692659097110/scratchpad/opus_basins")
from exact_slope import summarize, lazy, dense_from
out = "/home/boris/Projects/ClrAttention/results/walker_bursts"
res = {}
for ds in ("m3d", "yeast"):
    G = int(open(f"{out}/S_{ds}.n").read())
    S = np.fromfile(f"{out}/S_{ds}.f32", dtype=np.float32).reshape(G, G); np.fill_diagonal(S, -np.inf)
    idx = np.argpartition(-S, 50, axis=1)[:, :50]; v = np.take_along_axis(S, idx, 1).astype(np.float64); del S
    w = np.where(v > 0, np.exp(v - v.max(1, keepdims=True)), 0.0); w /= w.sum(1, keepdims=True)
    A = dense_from(idx, w, G); P = lazy(A + A.T)
    pi = (A + A.T).sum(1); pi /= pi.sum(); cs = np.cumsum(np.sort(pi)[::-1])
    print(ds, "symmetrised: genes holding half of stationary mass", int(np.searchsorted(cs, .5)) + 1, "exp entropy of pi", round(float(np.exp(-(pi*np.log(pi)).sum())),1), flush=True)
    o, ts = summarize(ds + "/sym", P, None, 18, True); res[ds] = o
json.dump(res, open("/tmp/claude-1000/s/692659097110/scratchpad/opus_basins/real_sym.json", "w"), indent=0)
