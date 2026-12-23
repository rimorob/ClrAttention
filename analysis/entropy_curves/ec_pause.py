"""Pause analysis and figures for the walk-entropy curves (ec_run.py output). No truth is used.

Slope g(k) = d log N / d log k between successive steps. Pause (as stated before running): an interior local minimum
of g followed by a later rise; a gene's depth is the largest such rise, 0 if it has none. No threshold.
Added after seeing the first curves, and labelled as such: 'pause while still growing' keeps only minima with g >= 0,
because a walk that overshoots and then settles (g negative, then back to 0) also counts under the stated definition."""
import json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = "results/entropy_curves"
DS = [("m3d", "E. coli (M3D)"), ("yeast", "Yeast")]
OPS = [("top50", "Top-50 partners, unit width\n(current method)"), ("all_w1", "Every gene a partner,\nunit width"),
       ("all_matched", "Every gene a partner,\nwidth matched to top-50")]
BLUE, ORANGE, INK, MUTED, GRID = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#e6e5e0"
k = np.arange(1, 65)

def depths(N, growing_only):
    g = np.diff(np.log(N.astype(np.float64)), axis=1) / np.diff(np.log(k))        # genes x 63
    later = np.maximum.accumulate(g[:, ::-1], axis=1)[:, ::-1]                    # max of g from j on
    mid = g[:, 1:-1]
    ismin = (mid < g[:, :-2]) & (mid <= g[:, 2:])
    if growing_only:
        ismin &= mid >= 0
    d = np.where(ismin, later[:, 2:] - mid, 0.0)
    return d.max(1), d.argmax(1) + 1.5                                            # depth, step at the minimum

summary = {}; data = {}
for ds, _ in DS:
    z = np.load(f"{out}/curves_{ds}.npz")
    for op, _ in OPS:
        for name in (op, op + "_rewired"):
            N = z[name]; data[ds, name] = N
            med = np.median(N, 0)
            s = {"median_N": {int(i): round(float(med[i - 1]), 1) for i in (1, 2, 3, 5, 9, 16, 27, 64)},
                 "peak_k_of_median": int(med.argmax() + 1), "peak_median_N": round(float(med.max()), 1),
                 "first_k_within_5pct_of_peak": int(np.argmax(med >= 0.95 * med.max()) + 1)}
            for lab, gr in (("stated", False), ("growing", True)):
                d, at = depths(N, gr); data[ds, name, lab] = d, at
                has = d > 0
                s[lab] = {"genes_with_pause": round(float(has.mean()), 4),
                          "depth_quantiles_50_90_99": [round(float(q), 3) for q in np.quantile(d, [0.5, 0.9, 0.99])],
                          "share_depth_ge_0.1": round(float((d >= 0.1).mean()), 4),
                          "share_depth_ge_0.3": round(float((d >= 0.3).mean()), 4),
                          "median_step_of_pause": round(float(np.median(at[has])), 1) if has.any() else None}
            summary[f"{ds}/{name}"] = s
json.dump(summary, open(f"{out}/pause_summary.json", "w"), indent=1)

plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6})

def panel_grid():
    fig, ax = plt.subplots(2, 3, figsize=(10, 6.2), sharex=True, sharey="row")
    for c, (_, title) in enumerate(OPS):
        ax[0, c].set_title(title, fontsize=9)
    return fig, ax

def legend(fig):
    h = [plt.Line2D([], [], color=BLUE, lw=2), plt.Line2D([], [], color=ORANGE, lw=2, ls="--")]
    fig.legend(h, ["Real network", "Rewired control (same weights, random targets)"], loc="upper center",
               ncol=2, frameon=False)

# figure 1: genes occupied against steps
fig, ax = panel_grid()
for r, (ds, dsname) in enumerate(DS):
    for c, (op, _) in enumerate(OPS):
        a = ax[r, c]
        for name, col, ls in ((op, BLUE, "-"), (op + "_rewired", ORANGE, "--")):
            q = np.quantile(data[ds, name], [0.1, 0.5, 0.9], axis=0)
            a.fill_between(k, q[0], q[2], color=col, alpha=0.15, lw=0)
            a.plot(k, q[1], color=col, lw=2, ls=ls)
        a.axvline(9, color=MUTED, lw=0.8, ls=":")
        a.set_xscale("log", base=2); a.set_yscale("log")
        a.set_xticks([1, 2, 4, 8, 16, 32, 64], ["1", "2", "4", "8", "16", "32", "64"])
    ax[r, 0].set_ylabel(f"{dsname}\ngenes occupied, exp(entropy)")
for c in range(3):
    ax[1, c].set_xlabel("walk steps k")
ax[0, 0].text(9.6, 0.04, "k = 9", transform=ax[0, 0].get_xaxis_transform(), color=MUTED, fontsize=8)
legend(fig)
fig.text(0.5, 0.005, "Line: median gene. Band: 10th to 90th percentile of genes.", ha="center", color=MUTED, fontsize=8)
fig.tight_layout(rect=(0, 0.02, 1, 0.95))
fig.savefig(f"{out}/entropy_vs_steps.png", dpi=200)

# figure 2: share of genes with a pause at least x deep (pause while still growing)
for lab, fname, what in (("growing", "pause_depth_growing.png", "pause while still growing"),
                         ("stated", "pause_depth_stated.png", "pause as stated before running")):
    fig, ax = panel_grid()
    for r, (ds, dsname) in enumerate(DS):
        for c, (op, _) in enumerate(OPS):
            a = ax[r, c]
            for name, col, ls in ((op, BLUE, "-"), (op + "_rewired", ORANGE, "--")):
                d = np.sort(data[ds, name, lab][0])
                x = np.linspace(0.01, 1.5, 300)
                a.plot(x, 1 - np.searchsorted(d, x, side="left") / d.size, color=col, lw=2, ls=ls)
            a.set_ylim(0, 0.6 if lab == "stated" else 0.25); a.set_xlim(0, 1.5)
        ax[r, 0].set_ylabel(f"{dsname}\nshare of genes")
    for c in range(3):
        ax[1, c].set_xlabel("pause depth at least (rise in growth slope)")
    legend(fig)
    fig.text(0.5, 0.005, what.capitalize() + ".", ha="center", color=MUTED, fontsize=8)
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    fig.savefig(f"{out}/{fname}", dpi=200)

for key, s in summary.items():
    print(key, json.dumps(s))
