import sys, json, numpy as np
sys.path.insert(0, "/tmp/claude-1000/s/692659097110/scratchpad/opus_basins")
from exact_slope import summarize, lazy, dense_from
out = "/home/boris/Projects/ClrAttention/results/walker_bursts"
res = {}
for ds in ("m3d", "yeast"):
    G = int(open(f"{out}/S_{ds}.n").read())
    S = np.fromfile(f"{out}/S_{ds}.f32", dtype=np.float32).reshape(G, G); np.fill_diagonal(S, -np.inf)
    idx = np.argpartition(-S, 50, axis=1)[:, :50]; v = np.take_along_axis(S, idx, 1).astype(np.float64)
    w = np.where(v > 0, np.exp(v - v.max(1, keepdims=True)), 0.0); tot = w.sum(1); has = tot > 0
    print(ds, "genes without positive partners", int((~has).sum()), "eff partners q10/50/90", np.round(np.quantile(1/((w/np.where(has,tot,1)[:,None])**2).sum(1)[has], [.1,.5,.9]),1))
    w[~has, 0] = 1e-12; idx[~has, 0] = np.flatnonzero(~has)  # isolated: self loop
    P = lazy(dense_from(idx, w, G)); del S
    # reciprocity of the top partner
    top = idx[np.arange(G), w.argmax(1)]; recip = np.mean(idx[top, w[top].argmax(1)] == np.arange(G))
    print(ds, "share of genes whose top partner's top partner is themselves", round(float(recip), 3))
    o, ts = summarize(ds, P, None, 18, True); res[ds] = o
    rng = np.random.default_rng(1); ridx = np.stack([rng.choice(G - 1, 50, replace=False) for _ in range(G)]); ridx += (ridx >= np.arange(G)[:, None])
    o, ts = summarize(ds + "/rewired", lazy(dense_from(ridx, w, G)), None, 18, False); res[ds + "/rewired"] = o
res["ts"] = ts.tolist()
json.dump(res, open("/tmp/claude-1000/s/692659097110/scratchpad/opus_basins/real.json", "w"), indent=0)
