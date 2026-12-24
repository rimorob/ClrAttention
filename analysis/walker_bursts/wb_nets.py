"""Toy and real walk operators (same construction as wb_aligned.py), with the planted modules of the toys."""
import numpy as np
from wb_lib import lazy_sparse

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
        truth["modules_tight" if share < 0.05 else "modules_loose"] = mod
        return nb
    truth = {}
    nets = {"modules_tight": modules(0.02), "modules_loose": modules(0.10),
            "ring": (np.arange(G)[:, None] + np.r_[-10:0, 1:11]) % G, "random": rng.integers(0, G, (G, K))}
    p = np.full((G, K + 1), 0.5 / K); p[:, 0] = 0.5
    return {k: (np.cumsum(p, 1), np.concatenate([np.arange(G)[:, None], nb], 1)) for k, nb in nets.items()}, truth

def real_operators(ds, out):   # top-50 positive partners, width 1, and the same weights to random targets
    G = int(open(f"{out}/S_{ds}.n").read())
    S = np.fromfile(f"{out}/S_{ds}.f32", dtype=np.float32).reshape(G, G); np.fill_diagonal(S, -np.inf)
    idx = np.argpartition(-S, 50, axis=1)[:, :50]; v = np.take_along_axis(S, idx, 1)
    w = np.where(v > 0, np.exp(v - v.max(1, keepdims=True)), 0.0); tot = w.sum(1); has = tot > 0
    w = w / np.where(has, tot, 1)[:, None]
    rng = np.random.default_rng(1)
    ridx = np.stack([rng.choice(G - 1, 50, replace=False) for _ in range(G)]); ridx += (ridx >= np.arange(G)[:, None])
    return {"real": lazy_sparse(idx, w, has), "rewired": lazy_sparse(ridx, w, has)}

