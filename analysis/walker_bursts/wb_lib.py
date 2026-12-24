"""Single random walkers and statistics of their recent history. No truth is used.
An operator is (C, idx): row i of C is the cumulative transition probability over the targets idx[i] (lazy walk, stay 1/2
included); idx None means the targets are all genes in order.
Windows of w steps (w doubling from 4 to 256), non-overlapping, per walker:
  D  = exp(entropy of the visit frequencies in a window): genes occupied by this walker in this window
  O  = share of the visits of the next window that land on genes seen in this window
A burst is a window whose D exceeds both neighbours (prominence = D_i - max of neighbours, divided by the median D).
A switch is a window pair whose O falls below both neighbouring pairs (prominence = min of neighbours - O_i)."""
import numpy as np

WINDOWS = [4, 8, 16, 32, 64, 128, 256]
XS = np.array([0.05, 0.1, 0.2, 0.3, 0.5])

def walk(C, idx, T, seed):
    n = C.shape[0]; K = C.shape[1]; rng = np.random.default_rng(seed)
    C = C.astype(np.float64); C /= C[:, -1:]
    flat = (C + np.arange(n)[:, None]).ravel()
    x = np.arange(n); traj = np.empty((n, T), dtype=np.int32)
    for t in range(T):
        pos = np.searchsorted(flat, x + rng.random(n), side="right") - x * K
        pos = np.minimum(pos, K - 1)
        x = pos if idx is None else idx[x, pos]
        traj[:, t] = x
    return traj

def diversity(traj, w):
    n, T = traj.shape; m = T // w
    a = np.sort(traj[:, :m * w].reshape(n * m, w), axis=1)
    start = np.ones(a.shape, bool); start[:, 1:] = a[:, 1:] != a[:, :-1]
    s = np.flatnonzero(start.ravel()); ln = np.diff(np.append(s, a.size))
    H = np.log(w) - np.bincount(s // w, weights=ln * np.log(ln), minlength=n * m) / w
    return np.exp(H).reshape(n, m)

def overlap(traj, w):
    n, T = traj.shape; m = T // w
    a = traj[:, :m * w].reshape(n, m, w)
    G = int(traj.max()) + 1
    key = (np.arange(n * (m - 1)).reshape(n, m - 1, 1) * G)
    prev = np.sort((key + a[:, :-1]).ravel()); nxt = (key + a[:, 1:]).ravel()
    hit = prev[np.minimum(np.searchsorted(prev, nxt), prev.size - 1)] == nxt
    return hit.reshape(n, m - 1, w).mean(2)

def summarise(traj):
    out = {}
    for w in WINDOWS:
        D = diversity(traj, w); O = overlap(traj, w); med = float(np.median(D))
        burst = (D[:, 1:-1] - np.maximum(D[:, :-2], D[:, 2:])) / med
        dip = np.minimum(O[:, :-2], O[:, 2:]) - O[:, 1:-1]
        out[w] = {"D_over_w": med / w, "overlap": float(np.median(O)),
                  "burst": [float((burst >= x).mean()) for x in XS], "switch": [float((dip >= x).mean()) for x in XS]}
    return out

def lazy_dense(A):
    P = 0.5 * A; P[np.diag_indices(len(P))] += 0.5
    return np.cumsum(P, axis=1), None

def lazy_sparse(idx, w, has):
    n = len(idx); full = np.concatenate([np.arange(n)[:, None], idx], axis=1)
    p = np.concatenate([np.where(has, 0.5, 1.0)[:, None], 0.5 * w], axis=1)
    return np.cumsum(p, axis=1), full
