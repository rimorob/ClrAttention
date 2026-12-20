"""Page 2: what it does and what it does not claim. Every plotted and tabulated number is read from results/pareto/pareto_points.csv and
results/global_temp_ladder/effective_partners.csv; the statements about the table are asserted against the numbers before they are printed."""
import numpy as np, pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from common import *

D = pd.read_csv("results/pareto/pareto_points.csv", keep_default_na=False)
D["ladder_value"] = pd.to_numeric(D["ladder_value"], errors="coerce")
EP = pd.read_csv("results/global_temp_ladder/effective_partners.csv")
DS = [("m3d", "E. coli expression compendium", "truth: RegulonDB regulons"), ("ecomac", "E. coli EcoMAC compendium", "truth: RegulonDB regulons"),
      ("k562", "K562 human cell line", "truth: DoRothEA confidence A-B"), ("hepg2", "HepG2 human cell line", "truth: DoRothEA confidence A-B")]
XC, YC = "tf_gene_aupr_over_base", "comembership_aupr_over_base"

def get(ds, mid):
    r = D[(D.dataset == ds) & (D.method_id == mid) & (D.ladder == "")]; assert len(r) == 1, (ds, mid); return r.iloc[0]
def ladder(ds):
    r = D[(D.dataset == ds) & (D.ladder == "global-temperature ladder")].sort_values("ladder_value"); assert len(r) == 13; return r
def unit(ds):
    r = ladder(ds); r = r[np.isclose(r.ladder_value, 1.0)]; assert len(r) == 1; return r.iloc[0]

# ---- assertions behind every sentence of the captions -----------------------------------------------------------------------
for ds, _, _ in DS:
    c, l, u = get(ds, "CLR"), get(ds, "local"), unit(ds)
    assert u[XC] > c[XC] and u[XC] > l[XC] and u[YC] < l[YC]
    assert (u[YC] > c[YC]) == (ds != "hepg2")
assert abs(unit("m3d")[XC] - 4.947) < 5e-4 and ladder("m3d")[XC].max() > unit("m3d")[XC]
for ds in ("m3d", "ecomac"): assert (np.diff(ladder(ds)[YC].values) > 0).all()                    # co-membership rises with temperature (E. coli)
for ds in ("hepg2",): assert (np.diff(ladder(ds)[YC].values) > 0).all()
for ds in ("m3d", "ecomac", "hepg2"):
    L = ladder(ds); k = int(np.argmax(L[XC].values)); assert 0.5 <= L.ladder_value.values[k] <= 1.5, (ds, L.ladder_value.values[k])   # edge peak near 1/2 to 1.4
    assert (np.diff(L[XC].values[k:]) < 0).all()                                                  # then falls
assert 1.08 < ladder("k562")[YC].min() and ladder("k562")[YC].max() < 1.11
EFF = {r.dataset: r.eff_mean for r in EP[(EP.op == "T+0.00")].itertuples()}
assert all(18.5 < EFF[d] < 36.5 for d, _, _ in DS)

# ---- panel G: scatter ---------------------------------------------------------------------------------------------------------
GREY = "#6b6a66"
OFF = {  # label offsets in points (dx, dy, ha)
 ("m3d", "CLR"): (-6, -9, "right"), ("m3d", "local"): (-8, 6, "right"), ("m3d", "GENIE3"): (-8, 0, "right"), ("m3d", "GRNBoost2"): (6, -3, "left"),
 ("ecomac", "CLR"): (7, -3, "left"), ("ecomac", "local"): (-8, 5, "right"), ("ecomac", "GENIE3"): (0, -9, "center"), ("ecomac", "GRNBoost2"): (-6, 9, "right"),
 ("k562", "CLR"): (6, -3, "left"), ("k562", "local"): (-6, 6, "right"), ("k562", "GENIE3"): (6, 2, "left"), ("k562", "GRNBoost2"): (7, 0, "left"),
 ("hepg2", "CLR"): (0, 9, "center"), ("hepg2", "local"): (6, 8, "left"), ("hepg2", "GENIE3"): (-5, -9, "right"), ("hepg2", "GRNBoost2"): (6, -3, "left")}
NAME = {"CLR": "CLR (2007)", "local": "registered", "GENIE3": "GENIE3", "GRNBoost2": "GRNBoost2"}

def panel_g(fig, ov, x0, y0, pw, ph, gx, gy):
    axes = {}
    for k, (ds, title, truth) in enumerate(DS):
        r, c = divmod(k, 2)
        ax = ax_in(fig, x0 + c * (pw + gx), y0 + r * (ph + gy) + 0.3, pw, ph - 0.3)
        L = ladder(ds); u = unit(ds)
        ax.plot(L[XC], L[YC], "-", color=PAL["violet"], lw=1.3, zorder=2); ax.scatter(L[XC], L[YC], s=9, color=PAL["violet"], zorder=3, lw=0)
        for row, txt in ((L.iloc[0], "1/16"), (L.iloc[-1], "4")):
            pass
        ax.scatter(u[XC], u[YC], s=95, color=PAL["aqua"], edgecolor=INK["primary"], linewidth=1.2, zorder=6)
        pts = {"CLR": dict(marker="D", s=34, color=PAL["orange"], edgecolor=INK["primary"], linewidth=0.7), "local": dict(marker="s", s=32, color="white", edgecolor=PAL["violet"], linewidth=1.3),
               "GENIE3": dict(marker="^", s=34, color=GREY, edgecolor="white", linewidth=0.4), "GRNBoost2": dict(marker="v", s=34, color=GREY, edgecolor="white", linewidth=0.4)}
        for mid, kw in pts.items():
            p = get(ds, mid); ax.scatter(p[XC], p[YC], zorder=5, **kw)
            dx, dy, ha = OFF[(ds, mid)]; ax.annotate(NAME[mid], (p[XC], p[YC]), xytext=(dx, dy), textcoords="offset points", fontsize=7, ha=ha, va="center", color=INK["primary"])
        lo_off = {"m3d": (0, -8), "ecomac": (-14, -3), "k562": (-13, -3), "hepg2": (0, -8)}[ds]
        for row, txt, off in ((L.iloc[0], "1/16", lo_off), (L.iloc[-1], "4", (0, 8))):
            ax.annotate(txt, (row[XC], row[YC]), xytext=off, textcoords="offset points", fontsize=7, color=PAL["violet"], ha="center", va="center", fontweight="bold")
        ax.annotate("1", (u[XC], u[YC]), ha="center", va="center", fontsize=7, fontweight="bold", color=INK["primary"], zorder=7)
        ax.grid(color=INK["grid"], lw=0.4); ax.set_axisbelow(True)
        ax.tick_params(labelsize=7, length=2, width=0.4, pad=1.5, colors=INK["secondary"])
        for s in ("top", "right"): ax.spines[s].set_visible(False)
        for s in ("left", "bottom"): ax.spines[s].set_linewidth(0.5); ax.spines[s].set_color(INK["secondary"])
        xr = ax.get_xlim(); yr = ax.get_ylim(); ax.set_xlim(xr[0] - 0.04 * (xr[1] - xr[0]), xr[1] + 0.06 * (xr[1] - xr[0])); ax.set_ylim(yr[0] - 0.04 * (yr[1] - yr[0]), yr[1] + 0.13 * (yr[1] - yr[0]))
        if r == 1: ax.set_xlabel("direct TF-to-gene edges: AUPR over base rate", fontsize=7, labelpad=2, color=INK["secondary"])
        else: ax.set_xlabel("")
        if c == 0: ax.set_ylabel("co-membership:\nAUPR over base rate", fontsize=7, labelpad=2, color=INK["secondary"])
        ov.text(x0 + c * (pw + gx) - 0.0, y0 + r * (ph + gy) + 0.02, title, fontsize=8, fontweight="bold", va="top")
        ov.text(x0 + c * (pw + gx), y0 + r * (ph + gy) + 0.17, truth + " (1 = random on both axes)", fontsize=7, va="top", color=INK["secondary"])
        axes[ds] = ax
    return axes

def lead_para(fig, ov, x, y, w, term, text, fs=7, lh=1.22):
    tw = _width(fig, ov, term + " ", fs, "bold"); words = text.split(); lines, cur, first = [], "", True
    for wd in words:
        trial = (cur + " " + wd).strip(); lim = w - (tw if first else 0)
        if cur and _width(fig, ov, trial, fs) > lim: lines.append(cur); cur = wd; first = False
        else: cur = trial
    lines.append(cur); step = fs * lh / 72
    ov.text(x, y, term, fontsize=fs, fontweight="bold", va="top")
    for k, ln in enumerate(lines): ov.text(x + (tw if k == 0 else 0), y + k * step, ln, fontsize=fs, va="top")
    return y + len(lines) * step

from common import _width

def build():
    fig, ov = new_page(); X0 = MARGIN; cw = 10.4
    ov.text(X0, 0.27, "What the unit temperature does on real data, and what it does not claim", fontsize=13, fontweight="bold", va="top")
    ov.add_patch(Rectangle((X0, 0.58), cw, 0.34, fc="#eef6f2", ec=PAL["aqua"], lw=1.1, zorder=0))
    ov.text(X0 + cw / 2, 0.75, "Summary: one temperature dial moves the same score between direct-edge and module accuracy; unit temperature is a descriptive choice, not a tested result.", fontsize=8.6, ha="center", va="center", fontweight="bold")
    GW = 6.5; RX = X0 + GW + 0.25; RW = cw - GW - 0.25
    # ---------------- G -------------------------------------------------------------------------------------------------
    ov.text(X0, 1.05, "G", fontsize=12, fontweight="bold", va="top"); ov.text(X0 + 0.25, 1.07, "The single dial: temperature trades direct-edge accuracy against module accuracy", fontsize=8.6, fontweight="bold", va="top")
    # legend
    hs = [Line2D([], [], color=PAL["violet"], lw=1.3, marker="o", ms=3, label="temperature ladder, 1/16 to 4"), Line2D([], [], ls="", marker="o", ms=7, mfc=PAL["aqua"], mec="k", mew=1.1, label="unit temperature"),
          Line2D([], [], ls="", marker="D", ms=5, mfc=PAL["orange"], mec="k", mew=0.6, label="CLR (2007)"), Line2D([], [], ls="", marker="s", ms=5, mfc="white", mec=PAL["violet"], mew=1.2, label="registered version"),
          Line2D([], [], ls="", marker="^", ms=5, mfc=GREY, mec="white", label="GENIE3"), Line2D([], [], ls="", marker="v", ms=5, mfc=GREY, mec="white", label="GRNBoost2")]
    lg = fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(X0 / W, 1 - 1.3 / H), ncol=6, fontsize=7, frameon=False, handletextpad=0.3, columnspacing=1.0, borderpad=0)
    pw, ph, gx, gy = 2.75, 1.68, 0.5, 0.3
    panel_g(fig, ov, X0 + 0.45, 1.5, pw, ph, gx, gy)
    yG = 1.5 + 2 * ph + gy + 0.38
    capG = (f"Each panel is one dataset. Every point is one scoring of the same genes, read two ways: how well it ranks true transcription factor (TF) to gene edges (horizontal) and how well it ranks pairs of genes that share a regulon or a complex (vertical). "
            "Both axes are the area under the precision-recall curve (AUPR) divided by the base rate, the fraction of scored pairs that are true, so 1 means no better than random; panels have different axis ranges. "
            "The violet line joins 13 temperatures, 1/16 to 4 in half-octave steps, with the walk fixed at nine steps; the aqua circle, labelled 1, is unit temperature, and the two ends are labelled. "
            "Moving along the line trades one read-out for the other. The pattern is clearest in the E. coli panels, where co-membership rises steadily with temperature while edge accuracy peaks near 1/2 to 1 and then falls; HepG2 shows the same shape over a narrower range, and in K562 co-membership barely moves (about 1.09 to 1.10). "
            "CLR (context likelihood of relatedness, 2007), the registered version and two external methods (GENIE3, random-forest regression; GRNBoost2, gradient boosting) are shown for reference.")
    ov.text(X0, yG, "G", fontsize=8, fontweight="bold", va="top")
    yG2 = para(fig, ov, X0 + 0.2, yG, GW - 0.2, capG, fs=7, lh=1.22)
    # ---------------- terms ----------------------------------------------------------------------------------------------
    yT = yG2 + 0.12
    ov.add_patch(Rectangle((X0, yT), GW, 8.2 - yT, fc="#f7f6f3", ec="#e0deda", lw=0.6, zorder=0))
    ov.text(X0 + 0.08, yT + 0.05, "Terms used", fontsize=8, fontweight="bold", va="top")
    terms = [("Context likelihood of relatedness (CLR):", "each pair's mutual information (how much one gene's level tells you about another's) as a z-score against each gene's own background, two directions combined."),
             ("Temperature:", "the divisor of the CLR scores in the softmax that gives attention weights; 1 is the unit temperature, larger values flatten the weights."),
             ("Effective partners:", "exp of the entropy of a gene's attention weights, the number of partners it effectively listens to."),
             ("Registered version:", "the earlier version of this method, which gives each gene its own temperature so that every gene has exactly 10 effective partners."),
             ("Regulon:", "the genes controlled by one regulator. Complex: proteins that work together as one machine."),
             ("AUPR over base rate:", "average precision of a ranked list of pairs divided by the fraction of pairs that are true; 1 is random.")]
    colw = (GW - 0.3) / 2; ycol = [yT + 0.24, yT + 0.24]
    for n, (t, d) in enumerate(terms):
        c = 0 if n < 3 else 1
        ycol[c] = lead_para(fig, ov, X0 + 0.08 + c * (colw + 0.14), ycol[c], colw, t, d, fs=7, lh=1.2) + 0.05
    print("terms box bottom needs", round(max(ycol), 2), "of 8.2")
    # ---------------- H -------------------------------------------------------------------------------------------------
    ov.text(RX, 1.05, "H", fontsize=12, fontweight="bold", va="top"); ov.text(RX + 0.25, 1.07, "AUPR over base rate: direct edges / co-membership", fontsize=8.6, fontweight="bold", va="top")
    cols = [("Dataset", 0.86), ("CLR\n(2007)", 0.74), ("Registered\nversion", 0.74), ("Unit\ntemperature", 0.74), ("Effective\npartners*", 0.52)]
    xs = [RX]; [xs.append(xs[-1] + w) for _, w in cols]; scale = RW / xs[-1] * 0 + 1
    yh = 1.4; rh = 0.27
    ov.add_patch(Rectangle((xs[3], yh - 0.03), cols[3][1], 0.46 + 4 * rh + 0.05, fc="#e3f4ec", ec="none", zorder=0))
    for (t, w), x in zip(cols, xs): ov.text(x + 0.04, yh + 0.02, t, fontsize=7, fontweight="bold", va="top", ha="left", linespacing=1.1)
    ov.plot([RX, xs[-1]], [yh + 0.42] * 2, color=INK["secondary"], lw=0.6)
    names = {"m3d": "E. coli expression compendium", "ecomac": "E. coli EcoMAC", "k562": "K562", "hepg2": "HepG2"}
    for k, (ds, _, _) in enumerate(DS):
        y = yh + 0.46 + k * rh
        c, l, u = get(ds, "CLR"), get(ds, "local"), unit(ds); vals = [c, l, u]
        lab = {"m3d": "E. coli\ncompendium", "ecomac": "E. coli\nEcoMAC", "k562": "K562", "hepg2": "HepG2"}[ds]
        ov.text(xs[0] + 0.04, y + rh / 2, lab, fontsize=7, va="center", linespacing=1.05)
        r3 = lambda v: round(float(v), 3)
        bx = max(r3(v[XC]) for v in vals); by = max(r3(v[YC]) for v in vals)
        for j, v in enumerate(vals):
            x = xs[1 + j] + 0.04
            a, b = f"{v[XC]:.3f}", f"{v[YC]:.3f}"
            t1 = ov.text(x, y + rh / 2, a, fontsize=7, va="center", fontweight="bold" if r3(v[XC]) == bx else "normal")
            ov.text(x + 0.30, y + rh / 2, "/", fontsize=7, va="center", color=INK["muted"])
            ov.text(x + 0.38, y + rh / 2, b, fontsize=7, va="center", fontweight="bold" if r3(v[YC]) == by else "normal")
        ov.text(xs[4] + 0.04, y + rh / 2, f"{EFF[ds]:.1f}", fontsize=7, va="center")
        ov.plot([RX, xs[-1]], [y + rh + 0.01] * 2, color=INK["grid"], lw=0.5)
    yH = yh + 0.46 + 4 * rh + 0.1
    yH = para(fig, ov, RX, yH, RW, "* mean effective partners per gene at unit temperature. Bold = highest of the three for that read-out.", fs=7, color=INK["secondary"])
    capH = ("Values are AUPR over base rate for direct TF-to-gene edges / co-membership, read from the same result table as panel G. "
            f"Unit temperature beats CLR on direct edges in all four datasets and on co-membership in three; in HepG2 its co-membership is slightly below CLR ({unit('hepg2')[YC]:.3f} against {get('hepg2','CLR')[YC]:.3f}). "
            "Relative to the registered version, unit temperature gains on direct edges in all four datasets and gives up a little co-membership in all four. "
            "The last column shows that at unit temperature each gene listens to about 19 to 36 partners on average, without any per-gene fitting.")
    ov.text(RX, yH + 0.1, "H", fontsize=8, fontweight="bold", va="top")
    yH2 = para(fig, ov, RX + 0.2, yH + 0.1, RW - 0.2, capH, fs=7, lh=1.22)
    # ---------------- I -------------------------------------------------------------------------------------------------------
    yI = yH2 + 0.12
    ov.add_patch(Rectangle((RX, yI), RW, 8.2 - yI, fc="#fbf8ee", ec="#c9bb86", lw=1.0, zorder=0))
    ov.text(RX + 0.08, yI + 0.06, "I", fontsize=12, fontweight="bold", va="top"); ov.text(RX + 0.33, yI + 0.08, "What this does and does not show", fontsize=8.6, fontweight="bold", va="top")
    items = [("Shows.", "On four datasets, one fixed temperature of 1 gives direct-edge accuracy above both CLR and the registered version on all four, co-membership above CLR on three of four, and a little less co-membership than the registered version on all four. The temperature dial moves one score continuously between the two accuracies."),
             ("Descriptive, not a test.", "The truth sets (RegulonDB, DoRothEA, CollecTRI) were all used in earlier analyses of this project, so every comparison here is descriptive, not a held-out test."),
             ("The choice of 1.", f"The temperature of 1 is argued from the scale of the scores (CLR scores are already standardised per gene), not fitted. But highlighting it was decided after the curve had been viewed, and it is not the maximum of the curve: in the E. coli expression compendium a temperature of 1/2 scores higher on direct edges ({ladder('m3d')[np.isclose(ladder('m3d').ladder_value, 0.5)].iloc[0][XC]:.2f} against {unit('m3d')[XC]:.2f})."),
             ("Next step.", "A held-out test on an untouched bacterial dataset is planned."),
             ("Direct edges need more than the dial.", "Direct-edge accuracy also depends on specificity, that is, which of several co-expressed genes is the actual regulator. The dial does not address that."),
             ("Limits.", "No intervals are shown, and many differences, especially in the two human datasets, are in the second or third decimal. The two E. coli compendia overlap, so they are not independent replicates. The walk is fixed at nine steps throughout.")]
    y = yI + 0.34
    for t, d in items: y = lead_para(fig, ov, RX + 0.1, y, RW - 0.2, t, d, fs=7, lh=1.22) + 0.07
    print("I box needs", round(y, 2), "of 8.2")
    return fig

if __name__ == "__main__":
    import sys
    f = build(); f.savefig(sys.argv[1] if len(sys.argv) > 1 else "/tmp/p2.png", dpi=300)
