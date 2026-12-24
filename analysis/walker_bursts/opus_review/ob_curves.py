"""Exact exploration curves, dip statistic, timescale ratios and trap measures for one score matrix over softmax widths.
No truth is used. Directed operator: lazy (stay 1/2), top-50 positive partners, weights exp(score / width).
Reversible operator: lazy walk on A + A^T.
    python ob_curves.py DS KIND SCRATCH WIDTHS   e.g. m3d null /tmp/... 0.5,1,2,4,8
Writes results/walker_bursts/opus_review/curves_DS_KIND.json and per-gene arrays genes_DS_KIND.npz."""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
from exact_slope import curves, stats, lazy, dense_from
from wb_lib import walk, diversity, lazy_sparse

ds, kind, scratch = sys.argv[1], sys.argv[2], sys.argv[3]
widths = [float(x) for x in sys.argv[4].split(",")]
OUT = "results/walker_bursts/opus_review"; os.makedirs(OUT, exist_ok=True)
src = f"results/walker_bursts/S_{ds}" if kind == "real_export" else f"{scratch}/S_{ds}_{kind}"
G = int(open(src + ".n").read())
S = np.fromfile(src + ".f32", dtype=np.float32).reshape(G, G); np.fill_diagonal(S, -np.inf)
idx = np.argpartition(-S, 50, axis=1)[:, :50]; v = np.take_along_axis(S, idx, 1).astype(np.float64); del S
Q = lambda x, q: np.round(np.quantile(x, q), 3).tolist()

def half_mass(p):
    c = np.cumsum(np.sort(p)[::-1]) / p.sum(); return int(np.searchsorted(c, 0.5)) + 1

def summary(P, ts, D):
    pr, tstar, Dstar, s = stats(ts, D)
    late = ts[1:] >= 256
    return pr, tstar, Dstar, {"prom_q10_50_90_99": Q(pr, [.1, .5, .9, .99]), "tstar_q10_50_90": Q(tstar, [.1, .5, .9]),
            "Dstar_q10_50_90": Q(Dstar, [.1, .5, .9]), "median_slope_curve": np.round(np.median(s, 0), 2).tolist(),
            "median_late_slope": float(np.median(s[:, late])), "share_genes_late_slope_below_-0.05": float(np.mean(np.median(s[:, late], 1) < -0.05))}

res = {"ds": ds, "kind": kind, "genes": G, "widths": {}}; arrays = {}
for tau in widths:
    t0 = time.time()
    w = np.where(v > 0, np.exp((v - v.max(1, keepdims=True)) / tau), 0.0); tot = w.sum(1); has = tot > 0
    w = w / np.where(has, tot, 1)[:, None]
    eff = 1 / (w[has] ** 2).sum(1)
    top = idx[np.arange(G), w.argmax(1)]; recip = float(np.mean(idx[top, w[top].argmax(1)] == np.arange(G)))
    r = {"effective_partners_q10_50_90": Q(eff, [.1, .5, .9]), "top_partner_reciprocity": recip}
    # trap measures (simulated walkers, as trap.py)
    C, ix = lazy_sparse(idx, w, has); tr = walk(C, ix, 8192, 1)[:, 4096:]
    Dw = diversity(tr, 128).ravel()
    r["walker_genes_in_128_q25_50_75_95"] = Q(Dw, [.25, .5, .75, .95]); r["walker_share_windows_under_10"] = float(np.mean(Dw < 10))
    r["walker_genes_half_time"] = half_mass(np.bincount(tr.ravel(), minlength=G).astype(float)); del tr
    # directed, exact
    A = dense_from(idx, w, G); nh = np.flatnonzero(~has); A[nh, nh] = 1.0   # rows without partners attend to themselves
    P = lazy(A.copy()); ts, D = curves(P, 18)
    pr, tstar, Dstar, r["directed"] = summary(P, ts, D)
    M = P.copy()
    for _ in range(18): M = M @ M
    pi = M.mean(0); r["directed"]["stationary_genes_half_mass"] = half_mass(pi); del M
    arrays[f"dir_w{tau}_prom"] = pr.astype(np.float32); arrays[f"dir_w{tau}_tstar"] = tstar.astype(np.float32); arrays[f"dir_w{tau}_Dstar"] = Dstar.astype(np.float32)
    # reversible, exact
    W = A + A.T; d = W.sum(1); P = lazy(W.copy()); ts, D = curves(P, 18)
    pr, tstar, Dstar, r["reversible"] = summary(P, ts, D)
    r["reversible"]["stationary_genes_half_mass"] = half_mass(d)
    Ms = W / np.sqrt(np.outer(d, d)); ev = np.sort(np.linalg.eigvalsh(Ms))[::-1]; ev = 0.5 + 0.5 * ev
    its = -1 / np.log(np.clip(ev[1:151], 1e-12, 1 - 1e-15)); rat = its[:-1] / its[1:]
    r["reversible"]["timescale_ratio_max"] = float(rat.max()); r["reversible"]["timescale_ratio_argmax_k"] = int(rat.argmax() + 1)
    r["reversible"]["timescale_ratios_top3"] = np.round(np.sort(rat)[::-1][:3], 2).tolist()
    arrays[f"rev_w{tau}_prom"] = pr.astype(np.float32); arrays[f"rev_w{tau}_tstar"] = tstar.astype(np.float32); arrays[f"rev_w{tau}_Dstar"] = Dstar.astype(np.float32)
    res["widths"][str(tau)] = r; del A, W, P, Ms
    print(ds, kind, "width", tau, f"{time.time() - t0:.0f}s", json.dumps({k: r[k] for k in r if k not in ("directed", "reversible")}),
          "| dir prom", r["directed"]["prom_q10_50_90_99"], "half", r["directed"]["stationary_genes_half_mass"], "late", round(r["directed"]["median_late_slope"], 2),
          "| rev prom", r["reversible"]["prom_q10_50_90_99"], "ratio", round(r["reversible"]["timescale_ratio_max"], 2), flush=True)
res["ts"] = ts.tolist()
json.dump(res, open(f"{OUT}/curves_{ds}_{kind}.json", "w"), indent=1)
np.savez_compressed(f"{OUT}/genes_{ds}_{kind}.npz", **arrays)
