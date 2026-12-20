"""Page 1: how it works. Every matrix, arrow width and fill is read from the toy CSV files written by toy_compute.R (checked there against the project code)."""
import numpy as np, pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle
from common import *

TOY = "analysis/graphical_abstract_unit_temp/toy"
rd = lambda f: pd.read_csv(f"{TOY}/{f}.csv", index_col=0).values
MI, S, A, F = rd("MI"), rd("S2"), rd("A2"), rd("FINAL2"); P = {t: rd(f"P{t}") for t in (0, 1, 3, 9)}

genes = pd.read_csv(f"{TOY}/genes.csv"); G = len(genes)
LAB = ["R", "T1", "T2", "T3", "C1", "C2", "C3", "O1", "O2", "O3", "O4"]
HI = 3                                                    # highlighted gene: T3 (index 3)
Xm = pd.read_csv(f"{TOY}/X.csv", index_col=0).values      # simulated expression, genes x samples
ap = pd.read_csv(f"{TOY}/toy_ap.csv"); N = Xm.shape[1]

# row z-scores exactly as the CLR step (all G entries incl. the zeroed diagonal, sd with G - 1)
def zrow(M): M = M - M.sum(1, keepdims=True) / G; return M / np.sqrt((M ** 2).sum(1, keepdims=True) / (G - 1))
Z = zrow(MI)
ZA, ZB = Z[HI, 0], Z[0, HI]                               # T3 seen from R's side and R seen from T3's side
assert abs((max(ZA, 0) + max(ZB, 0)) / np.sqrt(2) - S[HI, 0]) < 1e-9
EFF = genes.eff_partners.values; PP = 0.0

POS = {"R": (0.25, 0.72), "T1": (0.16, 0.32), "T2": (0.58, 0.86), "T3": (0.60, 0.45), "C1": (1.02, 0.17), "C2": (1.45, 0.25), "C3": (1.27, 0.46),
       "O1": (1.02, 0.78), "O2": (1.42, 0.80), "O3": (0.95, 0.47), "O4": (0.40, 0.14)}
XY = np.array([POS[l] for l in LAB]) * np.array([1, 0.8]); RN = 0.085

def heat(ax, M, cmap, vmax, labels=True, diag_grey=True, vmin=0):
    Mm = np.ma.array(M, mask=np.eye(G, dtype=bool) if diag_grey else None)
    cm = cmap.copy(); cm.set_bad("#d6d5d1")
    ax.imshow(Mm, cmap=cm, vmin=vmin, vmax=vmax, interpolation="nearest", aspect="equal")
    ax.set_xticks(range(G)); ax.set_yticks(range(G))
    ax.set_xticklabels(LAB if labels else [], fontsize=7, rotation=90); ax.set_yticklabels(LAB if labels else [], fontsize=7)
    ax.tick_params(length=1.5, width=0.4, pad=1); ax.xaxis.tick_top()
    for s in ax.spines.values(): s.set_linewidth(0.5)
    # thin separators between the toy's gene groups (regulator + targets | complex | unrelated)
    for b in (3.5, 6.5): ax.axhline(b, color="white", lw=0.8); ax.axvline(b, color="white", lw=0.8)

def cbar_h(fig, x, y, w, cmap, vmax, label, ticks=None, h=0.07):
    ax = ax_in(fig, x, y, w, h); ax.imshow(np.linspace(0, 1, 200)[None, :], cmap=cmap, aspect="auto", extent=[0, vmax, 0, 1])
    ax.set_yticks([]); ax.set_xticks(ticks if ticks is not None else [0, vmax]); ax.tick_params(labelsize=7, length=1.5, width=0.4, pad=1)
    for s in ax.spines.values(): s.set_linewidth(0.4)
    ax.set_xlabel(label, fontsize=7, labelpad=1, color=INK["secondary"])

def network(ax, fill=None, fillcmap=None, arrows=None, links=None, hi=HI, norm=lambda v: v, labelfs=7):
    ax.set_xlim(0, 1.6); ax.set_ylim(0, 0.8); ax.set_aspect("equal"); ax.axis("off")
    if links is not None:
        for i in range(G):
            for j in range(i + 1, G):
                w = max(links[i, j], links[j, i])
                if w > 0.1: ax.plot(*zip(XY[i], XY[j]), color="#c9c8c4", lw=0.6 + 2.0 * w, zorder=1, solid_capstyle="round")
    if arrows is not None:
        for j in range(G):
            if arrows[j] > 0:
                ax.add_patch(FancyArrowPatch(XY[hi], XY[j], arrowstyle="-|>", mutation_scale=5 + 9 * arrows[j], lw=0.5 + 9 * arrows[j], color=PAL["violet"], zorder=3,
                                             shrinkA=RN * 72 * 1.55 / 1.6 * 1.0, shrinkB=RN * 72 * 1.55 / 1.6 * 1.15, alpha=0.95, capstyle="butt"))
    for k in range(G):
        if fill is None: fc = "white"; tc = INK["primary"]
        else: v = norm(fill[k]); fc = fillcmap(v); tc = "white" if v > 0.62 else INK["primary"]
        ax.add_patch(Circle(XY[k], RN, fc=fc, ec=INK["primary"] if k == hi else INK["secondary"], lw=1.3 if k == hi else 0.5, zorder=4))
        ax.text(*XY[k], LAB[k], fontsize=labelfs, ha="center", va="center", color=tc, zorder=5, fontweight="bold" if k == hi else "normal")

def build():
    fig, ov = new_page()
    cw = 10.4; gap = 0.14; pw = (cw - 5 * gap) / 6; X0 = MARGIN
    px = [X0 + k * (pw + gap) for k in range(6)]
    # ---- header --------------------------------------------------------------------------------------------------
    ov.text(X0, 0.27, "Attention and a walk on top of context likelihood of relatedness (CLR), at unit temperature: how it works", fontsize=13, fontweight="bold", va="top")
    ov.add_patch(Rectangle((X0, 0.58), cw, 0.34, fc="#eef6f2", ec=PAL["aqua"], lw=1.1, zorder=0))
    ov.text(X0 + cw / 2, 0.75, "Summary: CLR scores become attention weights at temperature 1, a nine-step walk spreads the evidence, and a second CLR gives one score for edges and modules.",
            fontsize=8.6, ha="center", va="center", fontweight="bold")
    # 2007 / added-here brackets
    yb = 1.1
    for (a, b, txt, col) in [(1, 2, "2007 method: mutual information, then CLR, read out directly", INK["secondary"]), (3, 5, "Added here: attention, walk, second CLR, then read out", PAL["aqua"])]:
        x1, x2 = px[a], px[b] + pw
        ov.plot([x1, x1, x2, x2], [yb + 0.1, yb, yb, yb + 0.1], color=col, lw=1.1)
        ov.text((x1 + x2) / 2, yb - 0.04, txt, fontsize=7.5, ha="center", va="bottom", color=INK["primary"], fontweight="bold")
    ov.text(px[0], yb - 0.04, "Input", fontsize=7.5, va="bottom", fontweight="bold")
    ov.plot([px[0], px[0] + pw], [yb + 0.1, yb + 0.1], color=INK["muted"], lw=0)

    ytitle, yart, hart = 1.3, 1.72, 3.3
    titles = ["Expression matrix", "Mutual information", "Context likelihood of relatedness (CLR)", "Attention: softmax at temperature 1", "Lazy random walk, 9 steps", "Second CLR, two read-outs"]
    for k in range(6):
        card(ov, px[k], ytitle - 0.04, pw, 0.4 + hart + 0.13, fc="white", ec="#cfcdc8")
        ov.text(px[k] + 0.06, ytitle, "ABCDEF"[k], fontsize=12, fontweight="bold", va="top")
        para(fig, ov, px[k] + 0.30, ytitle + 0.0, pw - 0.34, titles[k], fs=7.6, weight="bold", lh=1.15)
        if k < 5: ov.annotate("", xy=(px[k + 1] - 0.005, yart + 0.62), xytext=(px[k] + pw + 0.005, yart + 0.62), arrowprops=dict(arrowstyle="-|>", color=INK["muted"], lw=1.0, mutation_scale=7))
    HM = 1.15; hx = lambda k: px[k] + 0.30       # heatmap left edge (room for gene labels), heatmap size HM in square
    hy = yart + 0.22

    # ---- A expression ---------------------------------------------------------------------------------------------
    order = np.argsort(Xm[0]); Zx = (Xm - Xm.mean(1, keepdims=True)) / Xm.std(1, keepdims=True)
    ax = ax_in(fig, hx(0), hy, HM, HM); ax.imshow(Zx[:, order], cmap=CM["expr"], vmin=-2.5, vmax=2.5, aspect="auto", interpolation="nearest")
    ax.set_yticks(range(G)); ax.set_yticklabels(LAB, fontsize=7); ax.set_xticks([]); ax.tick_params(length=1.5, width=0.4, pad=1); ax.xaxis.tick_top()
    ax.set_xlabel(f"{N} samples", fontsize=7, labelpad=2, color=INK["secondary"])
    for b in (3.5, 6.5): ax.axhline(b, color="white", lw=0.8)
    cbar_h(fig, hx(0), hy + HM + 0.27, HM, CM["expr"].reversed(), 1, "expression: low to high", ticks=[])
    for n, (i, j) in enumerate([(0, 1), (4, 5)]):
        sx = ax_in(fig, px[0] + 0.30 + n * 0.68, hy + HM + 0.82, 0.5, 0.5)
        sx.scatter(Xm[i], Xm[j], s=2.5, color=INK["secondary"], lw=0); sx.set_xticks([]); sx.set_yticks([]); clean(sx, ("left", "bottom"))
        sx.set_xlabel(LAB[i], fontsize=7, labelpad=1); sx.set_ylabel(LAB[j], fontsize=7, labelpad=1); sx.spines["left"].set_linewidth(0.5); sx.spines["bottom"].set_linewidth(0.5)
    ov.text(px[0] + pw / 2, hy + HM + 0.7, "two related pairs", fontsize=7, ha="center", va="bottom", color=INK["secondary"], style="italic")
    para(fig, ov, px[0] + 0.06, hy + HM + 1.52, pw - 0.12, "R regulator, T1-T3 its targets, C1-C3 a complex, O1-O4 unrelated genes.", fs=7, color=INK["secondary"])

    # ---- B mutual information -----------------------------------------------------------------------------------
    vm = np.percentile(MI[~np.eye(G, dtype=bool)], 99)
    ax = ax_in(fig, hx(1), hy, HM, HM); heat(ax, MI, CM["mi"], vm)
    cbar_h(fig, hx(1), hy + HM + 0.32, HM, CM["mi"], vm, "mutual information", ticks=[])
    # two dot strips: row of T3 and the row with the most different mean
    rm = np.array([MI[i, np.arange(G) != i].mean() for i in range(G)]); oth = int(np.argmax(np.abs(rm - rm[HI]) + (np.arange(G) == HI) * -9))
    ysy = hy + HM + 0.95
    ov.text(px[1] + pw / 2, ysy - 0.08, "one row of the matrix per gene", fontsize=7, ha="center", va="bottom", color=INK["secondary"], style="italic")
    lo, hi = 0, vm * 1.15
    for n, g in enumerate([HI, oth]):
        sx = ax_in(fig, hx(1), ysy + n * 0.34, HM, 0.22); vals = MI[g, np.arange(G) != g]
        sx.scatter(vals, np.zeros_like(vals), s=9, color=PAL["blue"], lw=0, alpha=0.9, clip_on=False); sx.axvline(vals.mean(), color=INK["primary"], lw=0.9)
        sx.set_xlim(lo, hi); sx.set_ylim(-1, 1); sx.set_yticks([]); sx.set_xticks([]); clean(sx, ("bottom",)); sx.spines["bottom"].set_linewidth(0.4)
        ov.text(hx(1) - 0.05, ysy + n * 0.34 + 0.11, LAB[g], fontsize=7, ha="right", va="center")
    ov.text(hx(1) + HM / 2, ysy + 0.34 * 2 - 0.05, "line: the gene's mean", fontsize=7, ha="center", va="top", color=INK["secondary"])

    # ---- C CLR ----------------------------------------------------------------------------------------------------
    ax = ax_in(fig, hx(2), hy, HM, HM); heat(ax, S, CM["clr"], 3.0)
    cbar_h(fig, hx(2), hy + HM + 0.32, HM, CM["clr"], 3.0, "CLR score", ticks=[0, 3])
    yy = hy + HM + 0.78
    ov.text(px[2] + pw / 2, yy, f"pair T3 and R", fontsize=7.5, fontweight="bold", ha="center", va="top")
    rows = [f"z (T3 sees R) = {ZA:.2f}", f"z (R sees T3) = {ZB:.2f}", f"score = (z + z) / √2", f"= {S[HI, 0]:.2f}"]
    for k, t in enumerate(rows): ov.text(px[2] + 0.12, yy + 0.19 + k * 0.17, t, fontsize=7.5, va="top")
    ov.text(px[2] + 0.12, yy + 0.19 + 4 * 0.17 + 0.03, "negative z set to 0", fontsize=7, va="top", color=INK["secondary"], style="italic")

    # ---- D attention -------------------------------------------------------------------------------------------------
    nw = pw - 0.08; nh = nw * 0.8 / 1.6
    ax = ax_in(fig, px[3] + 0.04, yart + 0.1, nw, nh); network(ax, arrows=A[HI] ** 1.0)
    ov.text(px[3] + pw / 2, yart + 0.1 + nh + 0.02, "arrow width = attention weight of T3", fontsize=7, ha="center", va="top", color=INK["secondary"], style="italic")
    cand = [j for j in np.argsort(-A[HI]) if A[HI, j] > 0]
    bx = ax_in(fig, px[3] + 0.42, yart + 0.1 + nh + 0.42, pw - 0.62, 0.15 * len(cand) + 0.1)
    bx.barh(range(len(cand)), [A[HI, j] for j in cand], color=PAL["violet"], height=0.7); bx.set_ylim(len(cand) - 0.4, -0.6)
    bx.set_yticks(range(len(cand))); bx.set_yticklabels([LAB[j] for j in cand], fontsize=7); bx.set_xlim(0, 0.4); bx.set_xticks([0, 0.2, 0.4]); bx.tick_params(labelsize=7, length=1.5, width=0.4, pad=1)
    clean(bx, ("left", "bottom")); [bx.spines[s].set_linewidth(0.4) for s in ("left", "bottom")]
    for n, j in enumerate(cand): bx.text(A[HI, j] + 0.012, n, f"{A[HI, j]:.2f}", fontsize=7, va="center")
    bx.set_xlabel("weights, row of T3", fontsize=7, labelpad=1, color=INK["secondary"])
    yq = yart + 0.1 + nh + 0.42 + 0.15 * len(cand) + 0.1 + 0.36
    ov.text(px[3] + 0.08, yq, f"effective partners of T3: {EFF[HI]:.1f}", fontsize=7, va="top")
    ov.text(px[3] + 0.08, yq + 0.15, f"mean over the 11 toy genes: {EFF.mean():.1f}", fontsize=7, va="top", color=INK["secondary"])

    # ---- E walk ----------------------------------------------------------------------------------------------------------
    sq = lambda v: np.sqrt(np.clip(v, 0, 1))
    nwE = 1.32; nhE = nwE * 0.8 / 1.6; blk = nhE + 0.36
    for n, t in enumerate((0, 3, 9)):
        y0 = yart + 0.0 + n * blk
        ov.text(px[4] + 0.07, y0, f"step {t}", fontsize=7.5, fontweight="bold", va="top")
        ax = ax_in(fig, px[4] + (pw - nwE) / 2, y0 + 0.13, nwE, nhE); network(ax, fill=P[t][HI], fillcmap=CM["walk"], links=A, norm=sq)
        ov.text(px[4] + pw / 2, y0 + 0.13 + nhE + 0.0, f"on R: {P[t][HI, 0]:.2f}   on C1-C3: {P[t][HI, 4:7].sum():.2f}", fontsize=7, ha="center", va="top", color=INK["secondary"])
    ov.text(px[4] + pw / 2, yart + 3 * blk + 0.0, "fill = where a walk from T3 is", fontsize=7, ha="center", va="top", color=INK["secondary"], style="italic")

    # ---- F final score and read-outs --------------------------------------------------------------------------------------
    vmx = 3.0
    ax = ax_in(fig, hx(5), hy, HM, HM); heat(ax, F, CM["fin"], vmx)
    cbar_h(fig, hx(5), hy + HM + 0.32, HM, CM["fin"], vmx, "final score", ticks=[0, 3])
    ms = 0.62; ym = hy + HM + 0.95
    edge = np.zeros((G, G), bool); edge[0, 1:4] = True; edge[1:4, 0] = True
    grp = np.array([0, 1, 1, 1, 2, 2, 2, 0, 0, 0, 0]); co = (grp[:, None] == grp[None, :]) & (grp[:, None] > 0) & ~np.eye(G, dtype=bool); co[0] = False; co[:, 0] = False
    for n, (mask, name) in enumerate([(edge, "direct edges"), (co, "co-membership")]):
        mx = ax_in(fig, px[5] + 0.16 + n * (ms + 0.2), ym, ms, ms); heat(mx, F, CM["fin"], vmx, labels=False)
        mx.set_xticks([]); mx.set_yticks([])
        ii, jj = np.where(mask); mx.scatter(jj, ii, s=6, color=INK["primary"], edgecolor="white", linewidths=0.4, zorder=5)
        ov.text(px[5] + 0.16 + n * (ms + 0.2) + ms / 2, ym + ms + 0.04, ["(a) direct\nedges", "(b) co-\nmembership"][n], fontsize=7, ha="center", va="top")
    ov.text(px[5] + pw / 2, ym - 0.05, "dots mark the true pairs", fontsize=7, ha="center", va="bottom", color=INK["secondary"], style="italic")

    # ---- captions ----------------------------------------------------------------------------------------------------------
    yc = ytitle - 0.04 + 0.4 + hart + 0.13 + 0.14
    T3O1_C, T3O1_F = S[HI, 7], F[HI, 7]
    cap = [
     f"The input is a table of expression levels, one row per gene and one column per sample (here 11 genes and {N} simulated samples). The toy has a regulator (R) with three targets (T1-T3) that follow it with decreasing strength, a three-gene complex (C1-C3) whose members share one hidden factor, and four unrelated genes (O1-O4). Samples are ordered by the regulator's level; the scatter plots show one regulator-target pair and one complex pair.",
     "Mutual information measures how much knowing one gene's level tells you about another's, without assuming a straight line (B-spline estimator, order 3). Each pair gets one number, so the matrix is symmetric (diagonal set to zero). The regulator and complex blocks stand out, but the dot strips show the catch: each gene has its own baseline, so a value that is high for one gene can be ordinary for another.",
     f"CLR judges each pair against each gene's own background. Within a gene's row, mutual information is converted to a z-score (distance from the row mean in units of the row's spread); the two directions are combined as (z + z) / √2, and negative values are set to zero. In the toy, T3 and R score {S[HI,0]:.2f} while most unrelated pairs fall to zero. The scores are now on a comparable scale for every gene.",
     f"Each gene keeps its top 50 positive CLR partners (in this 11-gene toy, every positive one) and weights them by a softmax with the temperature fixed at 1: weight proportional to exp(score). Each row sums to 1, and a gene with no positive partner attends to itself. T3 spreads its attention over {EFF[HI]:.1f} effective partners; on the real datasets the mean at temperature 1 is 19 to 36.",
     f"The attention matrix A gives the lazy walk P = 0.5 I + 0.5 A: at each step stay put or follow attention. Fill shows where a walk that starts at T3 is after 0, 3 and 9 steps, with its probability on R and on the complex printed below. Evidence travels along indirect paths, so T3 reaches R through T1 and T2 as well as directly. This toy is so small that nine steps nearly saturate; in thousands of genes they do not.",
     f"A second CLR z-scores the logarithm of each row of the nine-step walk over reachable pairs, clips at zero and combines the two directions as in C: this is the final score. The same score is read out as direct regulator-to-target edges (a) and as pairs in the same regulon or complex (b). T3's link to unrelated gene O1 falls from {T3O1_C:.2f} to {T3O1_F:.2f}. Toy average precision: co-membership {ap.AP_CLR[1]:.2f} with CLR, {ap.AP_final[1]:.2f} after; edges {ap.AP_CLR[0]:.2f} with CLR, {ap.AP_final[0]:.2f} after.",
    ]
    ycap_end = 0
    for k in range(6):
        card(ov, px[k], yc - 0.05, pw, 1.95, fc="#f7f6f3", ec="#e0deda")
        e = para(fig, ov, px[k] + 0.07, yc, pw - 0.14, cap[k], fs=7, lh=1.22); ycap_end = max(ycap_end, e)
    print("page 1: longest caption ends at y =", round(ycap_end, 2), "(card bottom", round(yc - 0.05 + 1.97, 2), ")")

    # ---- Reading the figure -------------------------------------------------------------------------------------------------
    yr = yc - 0.05 + 1.95 + 0.08
    ov.add_patch(Rectangle((X0, yr), cw, 0.97, fc="#fbf8ee", ec="#d9cfa8", lw=0.8, zorder=0))
    ov.text(X0 + 0.08, yr + 0.05, "Reading the figure", fontsize=8.5, fontweight="bold", va="top")
    txt = ("One simulated matrix of 11 genes runs left to right through the method; every matrix, arrow width and fill is computed (and checked against an independent re-computation), not drawn by hand. "
           "Colours follow one key: blue is mutual information, orange is CLR, violet is softmax attention, magenta is the walk, aqua is the final score. "
           "The 2007 method stops after C and reads the CLR score directly; steps D to F let evidence travel along indirect paths, so whole modules light up. "
           "The registered version of this method instead gives every gene its own temperature, chosen to force exactly 10 effective partners; here one temperature (1) is used for every gene and every dataset. "
           "In standard attention the logits are scaled to unit scale before the softmax; CLR scores are already standardised per gene, so, the argument goes, a temperature of 1 needs no tuning. "
           "The toy is an illustration, not evidence; page 2 gives the real-data results and their limits.")
    para(fig, ov, X0 + 0.08, yr + 0.24, cw - 0.16, txt, fs=7.5, lh=1.25)
    return fig

if __name__ == "__main__":
    import sys
    f = build(); f.savefig(sys.argv[1] if len(sys.argv) > 1 else "/tmp/p1.png", dpi=300)
