"""Walkers lined up on the moment they cross between communities found from the network's own links (Leiden,
modularity, default resolution). No truth is used. For a window of w steps centred at offset o from a crossing:
D = exp(entropy of the genes visited in it), averaged over crossings. A dumbbell gives low - high - low around o = 0.
    python wb_aligned.py toys|m3d|yeast [shuffled]
Toys run first: modules must show a clear bump and the boundary-free ring and random network must not."""
import json, sys
import numpy as np, igraph as ig, leidenalg
from wb_lib import walk, diversity, lazy_sparse

what = sys.argv[1]; SHUF = "shuffled" in sys.argv[2:]; out = "results/walker_bursts"; T = 8192; NEV = 20000
WS = [8, 32, 128]
POS = [0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512]
OFFS = [-o for o in POS[:0:-1]] + POS

def communities(C, idx):
    n, K = C.shape; p = np.diff(C, axis=1, prepend=0.0)
    i = np.repeat(np.arange(n), K); j = idx.ravel(); v = p.ravel(); keep = (i != j) & (v > 0)
    a = np.minimum(i[keep], j[keep]); b = np.maximum(i[keep], j[keep])
    key, inv = np.unique(a * n + b, return_inverse=True)
    g = ig.Graph(n=n, edges=np.column_stack([key // n, key % n]).tolist())
    part = leidenalg.find_partition(g, leidenalg.ModularityVertexPartition, weights=np.bincount(inv, weights=v[keep]).tolist(), seed=1)
    return np.array(part.membership), float(part.modularity)

def aligned(C, idx):
    com, Q = communities(C, idx)
    if SHUF:                                            # control: same community sizes, labels dealt to random genes
        com = np.random.default_rng(4).permutation(com)
    traj = walk(C, idx, T, 1); lab = com[traj]
    pad = POS[-1] + max(WS)
    r, t = np.nonzero(lab[:, pad:T - pad] != lab[:, pad - 1:T - pad - 1]); t = t + pad
    n_all = r.size
    pick = np.random.default_rng(2).choice(n_all, min(NEV, n_all), replace=False); r, t = r[pick], t[pick]
    sizes = np.bincount(com)
    res = {"modularity": Q, "communities_of_10_or_more": int((sizes >= 10).sum()), "median_size_by_gene": float(np.median(sizes[com])),
           "steps_per_crossing": float(n_all and traj.shape[0] * (T - 2 * pad) / n_all), "D": {}}
    for w in WS:
        res["D"][w] = []
        for o in OFFS:
            cols = t[:, None] + o - w // 2 + np.arange(w)[None, :]
            res["D"][w].append(float(diversity(traj[r[:, None], cols], w).mean()))
    return res

def toy_operators():
    G, K = 2000, 20; rng = np.random.default_rng(7)
    def modules(share):
        sizes = []
        while sum(sizes) < G:
            sizes.append(int(np.exp(rng.uniform(np.log(25), np.log(100)))))
        mod = np.repeat(np.arange(len(sizes)), sizes)[:G]; nb = np.empty((G, K), int)
        for i in range(G):
            inside = np.flatnonzero(mod == mod[i]); inside = inside[inside != i]
            nb[i] = rng.choice(inside, K, replace=len(inside) < K); o = rng.random(K) < share; nb[i, o] = rng.integers(0, G, o.sum())
        return nb
    nets = {"modules_tight": modules(0.02), "modules_loose": modules(0.10),
            "ring": (np.arange(G)[:, None] + np.r_[-10:0, 1:11]) % G, "random": rng.integers(0, G, (G, K))}
    p = np.full((G, K + 1), 0.5 / K); p[:, 0] = 0.5
    return {k: (np.cumsum(p, 1), np.concatenate([np.arange(G)[:, None], nb], 1)) for k, nb in nets.items()}

def real_operators(ds):   # top-50 positive partners, width 1, and the same weights to random targets
    G = int(open(f"{out}/S_{ds}.n").read())
    S = np.fromfile(f"{out}/S_{ds}.f32", dtype=np.float32).reshape(G, G); np.fill_diagonal(S, -np.inf)
    idx = np.argpartition(-S, 50, axis=1)[:, :50]; v = np.take_along_axis(S, idx, 1)
    w = np.where(v > 0, np.exp(v - v.max(1, keepdims=True)), 0.0); tot = w.sum(1); has = tot > 0
    w = w / np.where(has, tot, 1)[:, None]
    rng = np.random.default_rng(1)
    ridx = np.stack([rng.choice(G - 1, 50, replace=False) for _ in range(G)]); ridx += (ridx >= np.arange(G)[:, None])
    return {"real": lazy_sparse(idx, w, has), "rewired": lazy_sparse(ridx, w, has)}

ops = toy_operators() if what == "toys" else real_operators(what)
res = {"offsets": OFFS, "nets": {}}
for name, (C, idx) in ops.items():
    r = res["nets"][name] = aligned(C, idx)
    print(f"{what} {name}: modularity {r['modularity']:.2f}, {r['communities_of_10_or_more']} communities of 10+, "
          f"median community size by gene {r['median_size_by_gene']:.0f}, {r['steps_per_crossing']:.0f} steps per crossing", flush=True)
    for w in WS:
        D = np.array(r["D"][w]); mid = len(POS) - 1; base = (D[0] + D[-1]) / 2
        print(f"   w={w:3d} far {base:.2f}  at crossing {D[mid]:.2f}  bump {100 * (D[mid] / base - 1):+.0f}%  "
              f"before/after at 32 steps {D[mid - 6]:.2f} / {D[mid + 6]:.2f}", flush=True)
json.dump(res, open(f"{out}/aligned_{what}{'_shuffled' if SHUF else ''}.json", "w"), indent=1)
