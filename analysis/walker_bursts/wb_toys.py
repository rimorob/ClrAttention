"""Can the walker statistics tell discrete modules from local clustering without boundaries? Toy networks only.
All have 2000 genes and about 20 partners per gene.
  modules_tight / modules_loose : modules of 25-100 genes; 2% / 10% of a gene's partners are outside its module
  ring   : each gene linked to its 10 neighbours on each side (local clustering, no boundaries)
  random : partners drawn at random (no structure)"""
import json, os
import numpy as np
from wb_lib import WINDOWS, XS, walk, summarise

G, K = 2000, 20
rng = np.random.default_rng(7)

def operator(nb):
    p = np.full((G, K + 1), 0.5 / K); p[:, 0] = 0.5
    return np.cumsum(p, 1), np.concatenate([np.arange(G)[:, None], nb], 1)

def modules(out_share):
    sizes = []
    while sum(sizes) < G:
        sizes.append(int(np.exp(rng.uniform(np.log(25), np.log(100)))))
    mod = np.repeat(np.arange(len(sizes)), sizes)[:G]
    nb = np.empty((G, K), int)
    for i in range(G):
        inside = np.flatnonzero(mod == mod[i]); inside = inside[inside != i]
        nb[i] = rng.choice(inside, K, replace=len(inside) < K)
        out = rng.random(K) < out_share
        nb[i, out] = rng.integers(0, G, out.sum())
    return nb

nets = {"modules_tight": modules(0.02), "modules_loose": modules(0.10),
        "ring": (np.arange(G)[:, None] + np.r_[-10:0, 1:11]) % G, "random": rng.integers(0, G, (G, K))}
res = {}
for name, nb in nets.items():
    res[name] = summarise(walk(*operator(nb), 8192, 1))
    print(name)
    for w in WINDOWS:
        r = res[name][w]
        print(f"  w={w:3d} D/w {r['D_over_w']:.2f} overlap {r['overlap']:.2f}  bursts>= {dict(zip(XS.tolist(), np.round(r['burst'], 3).tolist()))}"
              f"  switches>= {dict(zip(XS.tolist(), np.round(r['switch'], 3).tolist()))}")
os.makedirs("results/walker_bursts", exist_ok=True)
json.dump(res, open("results/walker_bursts/toys.json", "w"), indent=1)
