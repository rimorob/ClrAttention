"""Exact (no simulation) per-gene exploration curves: D_i(t) = exp(entropy of row i of P^t), t on a sqrt(2) log grid.
Slope s_i(t) = dlog D / dlog t. A basin = an interior dip of s (fill fast, stall, escape, stall). Statistic per gene:
prominence of deepest interior minimum of s = min(max s before, max s after) - s(t*). Plateau size D_i(t*) and depth t*."""
import sys, json, numpy as np
sys.path.insert(0, "/home/boris/Projects/ClrAttention/analysis/walker_bursts")
G, K = 2000, 20
rng = np.random.default_rng(11)

def dense_from(idx, w, n):
    P = np.zeros((n, n)); np.add.at(P, (np.repeat(np.arange(n), idx.shape[1]), idx.ravel()), w.ravel()); return P

def lazy(P):
    P = 0.5 * P / P.sum(1, keepdims=True); P[np.diag_indices(len(P))] += 0.5; return P

def modules(share):
    sizes = []
    while sum(sizes) < G: sizes.append(int(np.exp(rng.uniform(np.log(25), np.log(100)))))
    mod = np.repeat(np.arange(len(sizes)), sizes)[:G]; nb = np.empty((G, K), int)
    for i in range(G):
        inside = np.flatnonzero(mod == mod[i]); inside = inside[inside != i]
        nb[i] = rng.choice(inside, K, replace=len(inside) < K); o = rng.random(K) < share; nb[i, o] = rng.integers(0, G, o.sum())
    return nb, mod

def geo2d():
    x = rng.random((G, 2)); d = np.abs(x[:, None] - x[None]); d = np.minimum(d, 1 - d); d = (d ** 2).sum(-1)
    np.fill_diagonal(d, np.inf); return np.argsort(d, 1)[:, :K]

def hetero(nb, sigma):
    """symmetric edge score (same for i->j and j->i), then softmax with width 1, like the real pipeline"""
    n = len(nb); E = {}
    sc = np.empty(nb.shape)
    for i in range(n):
        for k, j in enumerate(nb[i]):
            key = (min(i, j), max(i, j))
            if key not in E: E[key] = rng.normal(0, sigma)
            sc[i, k] = E[key]
    w = np.exp(sc - sc.max(1, keepdims=True)); return w / w.sum(1, keepdims=True)

def curves(P, tmax_oct):
    n = len(P); ts, Ds = [], []
    Q = P.copy(); prev = None
    def ent(M):
        M = np.clip(M, 1e-300, None); return np.exp(-(M * np.log(M)).sum(1))
    ts.append(1); Ds.append(ent(P))
    for k in range(1, tmax_oct + 1):
        Qh = Q            # P^(2^(k-1))
        Q = Qh @ Qh       # P^(2^k)
        if k >= 2:
            R = Qh @ prevQ  # 2^(k-1)+2^(k-2) = 3*2^(k-2)
            ts.append(3 * 2 ** (k - 2)); Ds.append(ent(R))
        ts.append(2 ** k); Ds.append(ent(Q)); prevQ = Qh
    o = np.argsort(ts); return np.array(ts)[o], np.array(Ds)[o].T

def stats(ts, D):
    lt = np.log(ts); s = np.diff(np.log(D), axis=1) / np.diff(lt)        # slope between grid points
    n, m = s.shape
    runmax_l = np.maximum.accumulate(s, 1); runmax_r = np.maximum.accumulate(s[:, ::-1], 1)[:, ::-1]
    prom = np.full((n, m), 0.0)
    prom[:, 1:-1] = np.minimum(runmax_l[:, :-2], runmax_r[:, 2:]) - s[:, 1:-1]
    j = prom.argmax(1); P = prom[np.arange(n), j]
    tstar = np.sqrt(ts[j] * ts[j + 1]); Dstar = np.sqrt(D[np.arange(n), j] * D[np.arange(n), j + 1])
    return P, tstar, Dstar, s

def spectrum_plateau(P, kmax=150):
    ev = np.sort(np.abs(np.linalg.eigvals(P)))[::-1][1:kmax + 1]
    its = -1 / np.log(np.clip(ev, 1e-12, 1 - 1e-15))
    r = its[:-1] / its[1:]
    return its, r

def summarize(name, P, truth=None, oct_=18, spec=True):
    ts, D = curves(P, oct_)
    pr, tstar, Dstar, s = stats(ts, D)
    out = {"prom_q": np.round(np.quantile(pr, [.1, .25, .5, .75, .9]), 3).tolist(),
           "tstar_med": float(np.median(tstar)), "Dstar_q": np.round(np.quantile(Dstar, [.1, .5, .9]), 1).tolist(),
           "median_slope_curve": np.round(np.median(s, 0), 2).tolist()}
    if truth is not None:
        sz = np.bincount(truth)[truth]; out["corr_logDstar_logmodsize"] = float(np.corrcoef(np.log(Dstar), np.log(sz))[0, 1])
    if spec:
        its, r = spectrum_plateau(P)
        out["max_timescale_ratio"] = float(r.max()); out["argmax_k"] = int(r.argmax() + 1)
        out["top_ratios"] = np.round(np.sort(r)[::-1][:3], 2).tolist()
    print(name, json.dumps(out), flush=True); return out, ts

if __name__ == "__main__":
    res = {}
    nbT, modT = modules(0.02); nbL, modL = modules(0.10)
    ring = (np.arange(G)[:, None] + np.r_[-10:0, 1:11]) % G
    g2 = geo2d(); rnd = rng.integers(0, G, (G, K))
    uni = np.full((G, K), 1.0 / K)
    nets = {"tight": (nbT, modT), "leaky": (nbL, modL), "ring": (ring, None), "geo2d": (g2, None), "random": (rnd, None)}
    sig = float(sys.argv[1]) if len(sys.argv) > 1 else 1.5
    for nm, (nb, tr) in nets.items():
        for wn, w in (("uniform", uni), (f"hetero{sig}", hetero(nb, sig))):
            P = lazy(dense_from(nb, w, G))
            eff = 1 / (w ** 2).sum(1)
            print(nm, wn, "effective partners q10/50/90", np.round(np.quantile(eff, [.1, .5, .9]), 1))
            o, ts = summarize(f"{nm}/{wn}", P, tr); res[f"{nm}/{wn}"] = o
    res["ts"] = ts.tolist()
    json.dump(res, open(f"/tmp/claude-1000/s/692659097110/scratchpad/opus_basins/toys_sig{sig}.json", "w"), indent=0)
