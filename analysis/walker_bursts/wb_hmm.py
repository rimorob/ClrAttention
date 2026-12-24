"""Two-state model per starting gene, fitted to several walkers from that gene. No truth is used in the fit.
    state HOME: the gene visited is drawn from a distribution q learned for this starting gene
    state AWAY: drawn from the background (visit frequencies of all walkers)
Walkers start HOME; leave with probability a per step and return with probability b. Fitted by expectation-maximisation.
shared home = overlap sum sqrt(q q') between a gene's home and the homes of 5 genes drawn from it (added after the toys
showed that the ring also gets states). Per starting gene: home size exp(entropy of q), residence 1/a, ambiguity = mean of 4 p (1 - p) over steps (0 = every
step clearly home or away), log-likelihood gain per step over background alone.
    python wb_hmm.py toys|m3d|yeast
Toys have known modules, so there AWAY can be scored against 'the walker is outside its starting module' (AUC)."""
import json, sys
import numpy as np, numba as nb
from wb_lib import walk
from wb_nets import toy_operators, real_operators

NW, T, ITER, PSEUDO, MEMBERS = 16, 1024, 30, 0.5, 5
out = "results/walker_bursts"

@nb.njit(cache=False)
def fit(u, pi, n_init):
    NW_, T_ = u.shape; K = pi.size
    q = 1e-12 * pi
    for w in range(NW_):
        for t in range(n_init):
            q[u[w, t]] += 1.0
    q /= q.sum(); a, b = 0.01, 0.001
    g = np.empty((NW_, T_)); al = np.empty((T_, 2)); be = np.empty((T_, 2)); c = np.empty(T_); ll = 0.0
    for it in range(ITER):
        num = PSEUDO * pi; xha = xah = nh = na = 0.0; ll = 0.0
        for w in range(NW_):
            al[0, 0] = q[u[w, 0]]; al[0, 1] = 0.0; c[0] = al[0, 0]; al[0, 0] /= c[0]
            for t in range(1, T_):
                h = (al[t - 1, 0] * (1 - a) + al[t - 1, 1] * b) * q[u[w, t]]
                o = (al[t - 1, 0] * a + al[t - 1, 1] * (1 - b)) * pi[u[w, t]]
                c[t] = h + o; al[t, 0] = h / c[t]; al[t, 1] = o / c[t]
            be[T_ - 1, 0] = 1.0; be[T_ - 1, 1] = 1.0
            for t in range(T_ - 2, -1, -1):
                h = q[u[w, t + 1]] * be[t + 1, 0] / c[t + 1]; o = pi[u[w, t + 1]] * be[t + 1, 1] / c[t + 1]
                be[t, 0] = (1 - a) * h + a * o; be[t, 1] = b * h + (1 - b) * o
                xha += al[t, 0] * a * o; xah += al[t, 1] * b * h
                nh += al[t, 0] * be[t, 0]; na += al[t, 1] * be[t, 1]
            for t in range(T_):
                gh = al[t, 0] * be[t, 0]; g[w, t] = 1.0 - gh; num[u[w, t]] += gh; ll += np.log(c[t])
        q = num / num.sum()
        a = min(max(xha / max(nh, 1e-12), 1e-6), 0.5); b = min(max(xah / max(na, 1e-12), 1e-6), 0.5)
    return q, a, b, g, ll

def auc(score, label):
    n1 = label.sum(); n0 = label.size - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    _, inv, cnt = np.unique(score, return_inverse=True, return_counts=True)
    rank = (np.cumsum(cnt) - (cnt - 1) / 2)[inv]
    return float((rank[label].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))

def run(C, idx, genes, module=None):
    trajs = np.stack([walk(C, idx, T, 100 + w) for w in range(NW)], axis=1)        # start genes x walkers x steps
    n = C.shape[0]; bg = np.bincount(trajs.ravel(), minlength=n) + 1.0; bg /= bg.sum()
    rng = np.random.default_rng(5); rows = []

    def one(s):
        ids, inv = np.unique(trajs[s], return_inverse=True)
        u = inv.reshape(NW, T).astype(np.int64); pi = bg[ids]
        q, a, b, g, ll = fit(u, pi, 32)
        return ids, u, pi, q, a, b, g, ll

    for s in genes:
        ids, u, pi, q, a, b, g, ll = one(s)
        p = q[q > 0]
        r = {"gene": int(s), "home_size": float(np.exp(-(p * np.log(p)).sum())), "residence": float(1 / a), "return": float(b),
             "ambiguity": float((4 * g * (1 - g)).mean()), "share_home": float(1 - g.mean()),
             "gain": float((ll - np.log(pi[u]).sum()) / u.size)}
        dense = np.zeros(n); dense[ids] = q                  # do genes of this home learn the same home?
        over = []
        for m in rng.choice(n, MEMBERS, p=dense / dense.sum()):
            ids2, _, _, q2 = one(m)[:4]
            over.append(float(np.sqrt(dense[ids2] * q2).sum()))
        r["shared_home"] = float(np.mean(over))
        if module is not None:
            r["auc"] = auc(g.ravel(), (module[trajs[s]] != module[s]).ravel()); r["true_size"] = int((module == module[s]).sum())
        rows.append(r)
    return rows

def report(label, rows):
    med = {k: float(np.nanmedian([r[k] for r in rows])) for k in rows[0] if k != "gene"}
    print(label, "median " + "  ".join(f"{k} {v:.3g}" for k, v in med.items()), flush=True)

if __name__ == "__main__":
    what = sys.argv[1]; res = {}
    if what == "toys":
        ops, truth = toy_operators()
        rng = np.random.default_rng(3); genes = rng.choice(2000, 300, replace=False)
        for name, (C, idx) in ops.items():
            res[name] = run(C, idx, genes, truth.get(name)); report(f"toys {name}", res[name])
    else:
        rng = np.random.default_rng(3)
        for name, (C, idx) in real_operators(what, out).items():
            genes = rng.choice(C.shape[0], 500, replace=False)
            res[name] = run(C, idx, genes); report(f"{what} {name}", res[name])
    json.dump(res, open(f"{out}/hmm_{what}.json", "w"))
