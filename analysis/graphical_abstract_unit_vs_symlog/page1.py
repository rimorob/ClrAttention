"""Page 1: how the two candidates are built. The flow strip is schematic; every matrix, bar and number in the toy panels is read from the CSV files written by
toy_compute.R (checked there against the production code and an independent re-computation)."""
import numpy as np, pandas as pd
from matplotlib.patches import Circle, Rectangle, FancyBboxPatch
import common
import data as dt
PEND = dt.FOURTH is None
from common import *
from common import _width

TOY = "analysis/graphical_abstract_unit_vs_symlog/toy"
rd = lambda f: pd.read_csv(f"{TOY}/{f}.csv", index_col=0).values
MI, S, Au, Al = rd("MI"), rd("S2"), rd("A_uni"), rd("A_loc")
P9u, P9l = rd("P9_uni"), rd("P9_loc")
Fu, Fl, Fs, Fsu = rd("F_reg_uni"), rd("F_reg_loc"), rd("F_sym"), rd("F_sym_uni")
Lsym, Zsym = rd("L_sym"), rd("Z_sym")
pair = pd.read_csv(f"{TOY}/pair.csv").set_index("quantity").value
genes = pd.read_csv(f"{TOY}/genes.csv"); G = len(genes)
LAB = ["R", "T1", "T2", "T3", "C1", "C2", "C3", "O1", "O2", "O3", "O4"]
HI, RR = 3, 0                       # i = T3, j = R
effu, effl = genes.eff_unit.values, genes.eff_local_KT.values
assert abs(pair["first CLR score"] - S[HI, RR]) < 1e-9 and abs(pair["final symlog"] - Fs[HI, RR]) < 1e-9

def heat(ax, M, cmap, vmax, vmin=0, labels=True, marks=()):
    Mm = np.ma.array(M, mask=np.eye(G, dtype=bool)); cm = cmap.copy(); cm.set_bad("#d6d5d1")
    ax.imshow(Mm, cmap=cm, vmin=vmin, vmax=vmax, interpolation="nearest", aspect="equal")
    ax.set_xticks(range(G) if labels else []); ax.set_yticks(range(G) if labels else [])
    if labels: ax.set_xticklabels(LAB, fontsize=7, rotation=90); ax.set_yticklabels(LAB, fontsize=7)
    ax.tick_params(length=1.5, width=0.4, pad=1); ax.xaxis.tick_top()
    for s in ax.spines.values(): s.set_linewidth(0.5)
    for b in (3.5, 6.5): ax.axhline(b, color="white", lw=0.8); ax.axvline(b, color="white", lw=0.8)
    for (i, j) in marks: ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=INK["primary"], lw=1.3, zorder=6))

def cbar_h(fig, x, y, w, cmap, vmin, vmax, label, ticks, h=0.07):
    ax = ax_in(fig, x, y, w, h); ax.imshow(np.linspace(0, 1, 200)[None, :], cmap=cmap, aspect="auto", extent=[vmin, vmax, 0, 1])
    ax.set_yticks([]); ax.set_xticks(ticks); ax.tick_params(labelsize=7, length=1.5, width=0.4, pad=1)
    for s in ax.spines.values(): s.set_linewidth(0.4)
    ax.set_xlabel(label, fontsize=7, labelpad=1, color=INK["secondary"])

def box(ov, x, y, w, h, bar, title, body, fig, fs=7, tfs=7.6, ec="#cfcdc8", fc="white", lw=0.7):
    card(ov, x, y, w, h, fc=fc, ec=ec, lw=lw)
    ov.add_patch(Rectangle((x, y + 0.04), 0.05, h - 0.08, fc=bar, ec="none", zorder=2))
    ye = para(fig, ov, x + 0.11, y + 0.05, w - 0.16, title, fs=tfs, weight="bold", lh=1.12)
    return para(fig, ov, x + 0.11, ye + 0.03, w - 0.16, body, fs=fs, lh=1.18, color=INK["secondary"] if False else INK["primary"])

def arrow(ov, p0, p1, color, lw=1.2, rad=0.0):
    ov.annotate("", xy=p1, xytext=p0, arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, mutation_scale=7, shrinkA=0, shrinkB=0, connectionstyle=f"arc3,rad={rad}"))

def badge(ov, x, y, letter, text, fig):
    ov.add_patch(Circle((x + 0.1, y + 0.1), 0.1, fc=INK["primary"], ec="none", zorder=3))
    ov.text(x + 0.1, y + 0.105, letter, color="white", fontsize=8.5, fontweight="bold", ha="center", va="center", zorder=4)
    ov.text(x + 0.26, y + 0.1, text, fontsize=8, fontweight="bold", va="center", ha="left")

def build(height=20.0):
    fig, ov = new_page(height)
    cw = 10.4; X0 = MARGIN
    ov.text(X0, 0.27, "Two candidate versions of attention on context likelihood of relatedness (CLR): how they are built and where they differ", fontsize=13, fontweight="bold", va="top")
    ov.add_patch(Rectangle((X0, 0.58), cw, 0.34, fc="#eef6f2", ec=PAL["aqua"], lw=1.1, zorder=0))
    ov.text(X0 + cw / 2, 0.75, "Summary: both candidates share the first CLR, the walk and the evaluation; they differ at two points at once, how sharply each gene attends and how the walk is turned into a score.",
            fontsize=8.4, ha="center", va="center", fontweight="bold")

    # ------------------------------------------------------------------ flow strip (schematic)
    ys = 1.42; hs = 1.74; hl = 0.82
    ws = dict(expr=0.72, mi=0.92, clr=1.2, cand=1.02, A=1.6, walk=1.0, B=1.7, fin=0.92); gap = 0.13
    xs = {}; x = X0
    for k, w in ws.items(): xs[k] = x; x += w + gap
    assert x - gap <= X0 + cw + 0.02, x - gap
    ov.text(xs["expr"], ys - 0.07, "Shared steps (identical in both candidates)", fontsize=7.6, fontweight="bold", va="bottom", color=INK["secondary"])
    ov.plot([xs["expr"], xs["cand"] + ws["cand"]], [ys - 0.04] * 2, color=INK["muted"], lw=1.0)
    badge(ov, xs["A"], ys - 0.3, "A", "Choice A: attention rule", fig)
    ov.text(xs["walk"], ys - 0.07, "Shared walk rule", fontsize=7.6, fontweight="bold", va="bottom", color=INK["secondary"]); ov.plot([xs["walk"], xs["walk"] + ws["walk"]], [ys - 0.04] * 2, color=INK["muted"], lw=1.0)
    badge(ov, xs["B"], ys - 0.3, "B", "Choice B: read-out", fig)
    ov.text(xs["fin"], ys - 0.07, "Same evaluation", fontsize=7.6, fontweight="bold", va="bottom", color=INK["secondary"]); ov.plot([xs["fin"], xs["fin"] + ws["fin"]], [ys - 0.04] * 2, color=INK["muted"], lw=1.0)
    # shared boxes
    shared = [("expr", INK["secondary"], "Expression table", "One row per gene, one column per sample."),
              ("mi", PAL["blue"], "Mutual information", "For every gene pair: how much one gene's level tells you about the other's (B-spline estimator, order 3)."),
              ("clr", PAL["orange"], "First CLR", "Each pair's mutual information as a z-score within each gene's row; the two directions combined as (z + z) / \u221a2; negatives set to 0."),
              ("cand", PAL["violet"], "Candidate partners", "Each gene keeps its top 50 partners that have a positive first CLR score.")]
    for k, bar, t, b in shared:
        box(ov, xs[k], ys, ws[k], hs, bar, t, b, fig)
    ymid = ys + hs / 2
    for a, b in [("expr", "mi"), ("mi", "clr"), ("clr", "cand")]: arrow(ov, (xs[a] + ws[a], ymid), (xs[b], ymid), INK["muted"], 1.0)
    # lanes: unit temperature (upper), symmetrised-log (lower)
    ly = [ys, ys + hs - hl]; LC = [UNIT, SYMLOG]; LN = ["Unit temperature candidate", "Symmetrised-log candidate"]
    Atxt = ["Unit temperature: weights = softmax(score / 1). The same temperature 1 for every gene and every dataset.",
            "Per-gene temperature: each gene's temperature is set so that it has exactly 10 effective partners."]
    Btxt = ["Registered read-out: z-score each row of log P\u2079 over reachable pairs, set negatives to 0, then combine the two directions.",
            "Symmetrised-log read-out: average log P\u2079(i to j) and log P\u2079(j to i) first, then z-score each row (no clipping), then combine."]
    for k in range(2):
        box(ov, xs["A"], ly[k], ws["A"], hl, PAL["violet"], "Attention weights", Atxt[k], fig, ec=LC[k], lw=1.5)
        box(ov, xs["B"], ly[k], ws["B"], hl, PAL["aqua"], "Second normalisation, then score", Btxt[k], fig, ec=LC[k], lw=1.5)
        arrow(ov, (xs["cand"] + ws["cand"], ymid + (-0.12 if k == 0 else 0.12)), (xs["A"], ly[k] + hl / 2), LC[k], 1.4, rad=0.0)
        arrow(ov, (xs["A"] + ws["A"], ly[k] + hl / 2), (xs["walk"], ymid + (-0.12 if k == 0 else 0.12)), LC[k], 1.4)
        arrow(ov, (xs["walk"] + ws["walk"], ymid + (-0.12 if k == 0 else 0.12)), (xs["B"], ly[k] + hl / 2), LC[k], 1.4)
        arrow(ov, (xs["B"] + ws["B"], ly[k] + hl / 2), (xs["fin"], ymid + (-0.12 if k == 0 else 0.12)), LC[k], 1.4)
    box(ov, xs["walk"], ys, ws["walk"], hs, PAL["magenta"], "Lazy random walk", "Stay put with probability 0.5, otherwise move by the attention weights; 9 steps. P\u2079(i to j) is the chance that a walk from i is at j.", fig)
    box(ov, xs["fin"], ys, ws["fin"], hs, PAL["aqua"], "Final score", "One score per gene pair; read out as transcription factor to gene edges and as co-membership.", fig)
    # lane legend
    yl = ys + hs + 0.06
    for k in range(2):
        xx = X0 + k * 2.6
        ov.plot([xx, xx + 0.32], [yl + 0.07] * 2, color=LC[k], lw=2.4); ov.text(xx + 0.4, yl + 0.07, LN[k], fontsize=7.4, va="center", fontweight="bold")
    para(fig, ov, X0, yl + 0.24, cw, "Two more combinations of the two choices exist: the registered local version (per-gene attention, registered read-out) and a fourth, unit temperature attention with the symmetrised-log read-out, " + ("whose real-data scores are still being computed (it is a placeholder on page 2)." if PEND else "which is not one of the two candidates and was scored on the real data afterwards (page 2)."), fs=7, color=INK["secondary"], style="italic")
    yc0 = yl + 0.5
    capflow = ("The strip is the whole pipeline in one line. Everything in the left four boxes and in the walk and evaluation is identical for both candidates, so any difference in their scores comes from the two boxes drawn twice. "
               "Choice A decides how widely a gene spreads its attention over its candidate partners: the unit temperature candidate uses one temperature of 1 for every gene, which on real data gives a mean of 19 to 36 effective partners per gene, "
               "while the symmetrised-log candidate chooses each gene's temperature so that it has exactly 10 effective partners (a gene with 10 or fewer candidates simply weights them equally). "
               "Choice B decides how the nine-step walk matrix is turned into a score: the registered read-out standardises each row of the walk and then combines the two directions of a pair; the symmetrised-log read-out combines the two directions of the walk first, in log space, and standardises afterwards. "
               "The unit temperature candidate takes the first option in both places; the symmetrised-log candidate takes the second in both places.")
    ye = para(fig, ov, X0 + 0.05, yc0, cw - 0.1, capflow, fs=7, lh=1.22)
    card(ov, X0, yc0 - 0.05, cw, ye - yc0 + 0.1, fc="#f7f6f3", ec="#e0deda")

    # ------------------------------------------------------------------ toy row
    yt = ye + 0.22; pw = (cw - 4 * 0.14) / 5; px = [X0 + k * (pw + 0.14) for k in range(5)]
    ov.text(X0, yt - 0.02, "One simulated example with 11 genes (the same toy as in the earlier graphical abstract), followed through both candidates for the pair T3 and R (T3 is gene i, R is gene j)", fontsize=8.2, fontweight="bold", va="bottom")
    hart = 4.1; ytop = yt + 0.02
    titles = ["First CLR scores (shared)", "Attention weights of T3 under the two rules", "Nine-step walk P\u2079 for the pair", "Read-out 1: registered", "Read-out 2: symmetrised-log"]
    for k in range(5):
        card(ov, px[k], ytop, pw, hart + 0.4, fc="white", ec="#cfcdc8")
        ov.text(px[k] + 0.06, ytop + 0.04, "CDEFG"[k], fontsize=12, fontweight="bold", va="top")
        para(fig, ov, px[k] + 0.30, ytop + 0.05, pw - 0.34, titles[k], fs=7.6, weight="bold", lh=1.12)
    HM = 1.4; hy = ytop + 0.62
    # ---- C first CLR
    ax = ax_in(fig, px[0] + 0.3, hy, HM, HM); heat(ax, S, CM["clr"], 3.0, marks=[(HI, RR), (RR, HI)])
    cbar_h(fig, px[0] + 0.3, hy + HM + 0.27, HM, CM["clr"], 0, 3.0, "first CLR score", [0, 3])
    yy = hy + HM + 0.72
    ov.text(px[0] + 0.1, yy, "pair T3 and R (outlined)", fontsize=7.5, fontweight="bold", va="top")
    for k, t in enumerate([f"z (T3 sees R) = {pair['CLR z, row i']:.2f}", f"z (R sees T3) = {pair['CLR z, row j']:.2f}", f"score = (z + z) / \u221a2 = {S[HI, RR]:.2f}"]):
        ov.text(px[0] + 0.1, yy + 0.19 + k * 0.17, t, fontsize=7.5, va="top")
    ov.text(px[0] + 0.1, yy + 0.19 + 3 * 0.17 + 0.03, "negative z set to 0 first", fontsize=7, va="top", color=INK["secondary"], style="italic")
    para(fig, ov, px[0] + 0.1, yy + 0.19 + 4 * 0.17 + 0.2, pw - 0.2, "Genes: R is a regulator, T1 to T3 its targets (following it with decreasing strength), C1 to C3 a complex whose members share one hidden factor, O1 to O4 unrelated genes. 80 simulated samples.", fs=7, color=INK["secondary"], lh=1.2)
    # ---- D attention weights, two bar charts
    cand = [j for j in np.argsort(-Au[HI]) if Au[HI, j] > 0]
    assert set(cand) == {j for j in range(G) if Al[HI, j] > 0}
    SP = 1.58; y00 = ytop + 0.5
    for n, (A, eff, name) in enumerate([(Au, effu, "unit temperature: temperature 1"), (Al, effl, "per-gene temperature (toy target 3 effective partners)")]):
        y0 = y00 + n * SP
        yl_ = para(fig, ov, px[1] + 0.07, y0, pw - 0.14, name, fs=7.2, weight="bold", lh=1.12)
        bx = ax_in(fig, px[1] + 0.42, y0 + 0.34, pw - 0.78, 0.115 * len(cand) + 0.08)
        bx.barh(range(len(cand)), [A[HI, j] for j in cand], color=PAL["violet"], height=0.72); bx.set_ylim(len(cand) - 0.4, -0.6)
        bx.set_yticks(range(len(cand))); bx.set_yticklabels([LAB[j] for j in cand], fontsize=7); bx.set_xlim(0, 0.6); bx.set_xticks([0, 0.25, 0.5]); bx.tick_params(labelsize=7, length=1.5, width=0.4, pad=1)
        clean(bx, ("left", "bottom")); [bx.spines[s_].set_linewidth(0.4) for s_ in ("left", "bottom")]
        for m, j in enumerate(cand): bx.text(A[HI, j] + 0.012, m, f"{A[HI, j]:.2f}", fontsize=7, va="center")
        ov.text(px[1] + 0.07, y0 + 0.34 + 0.115 * len(cand) + 0.08 + 0.2, f"effective partners of T3: {eff[HI]:.1f}", fontsize=7.2, va="top", fontweight="bold")
    para(fig, ov, px[1] + 0.07, y00 + 2 * SP - 0.04, pw - 0.14, "Bars: weight of each candidate partner in T3's row. Real data: unit temperature gives a mean of 19 to 36 effective partners, the per-gene rule exactly 10.", fs=7, color=INK["secondary"], lh=1.2, style="italic")
    # ---- E walk matrices
    lg = lambda M: np.log10(np.clip(M, 1e-12, None))
    allv = np.concatenate([lg(P9u)[~np.eye(G, dtype=bool)], lg(P9l)[~np.eye(G, dtype=bool)]]); vlo, vhi = np.percentile(allv, 1), allv.max()
    hm = 0.85; SE = 1.28
    for n, (Pm, name) in enumerate([(P9u, "unit temperature operator"), (P9l, "per-gene temperature operator")]):
        y0 = y00 + n * SE
        ov.text(px[2] + 0.07, y0, name, fontsize=7.2, fontweight="bold", va="top")
        ov.text(px[2] + 0.07, y0 + 0.17, "darker = more likely (log scale)", fontsize=7, va="top", color=INK["secondary"], style="italic")
        ax = ax_in(fig, px[2] + 0.1, y0 + 0.36, hm, hm); heat(ax, lg(Pm), CM["walk"], vhi, vmin=vlo, labels=False, marks=[(HI, RR), (RR, HI)]); ax.set_xticks([]); ax.set_yticks([])
        ov.text(px[2] + 0.1 + hm + 0.1, y0 + 0.36 + 0.14, f"T3 to R:\n{Pm[HI, RR]:.3f}", fontsize=7.2, va="top", linespacing=1.15, fontweight="bold")
        ov.text(px[2] + 0.1 + hm + 0.1, y0 + 0.36 + 0.56, f"R to T3:\n{Pm[RR, HI]:.3f}", fontsize=7.2, va="top", linespacing=1.15, fontweight="bold")
    para(fig, ov, px[2] + 0.07, y00 + 2 * SE - 0.02, pw - 0.14, "Outlined cells: the pair T3 and R, in both directions. Each matrix has one row per starting gene and one column per end gene, in the order R, T1 to T3, C1 to C3, O1 to O4.", fs=7, color=INK["secondary"], lh=1.2, style="italic")
    # ---- F / G read-outs: four blocks, one per cell of the grid that has a read-out for this pair
    def blk(x, y0, label, col, rows, dashed=False, bold_last=True):
        ov.add_patch(Rectangle((x, y0 + 0.02), 0.05, 0.55 + 0.152 * len(rows) - 0.12, fc="white" if dashed else col, ec=col, lw=0.8 if dashed else 0, ls="--" if dashed else "-"))
        yy_ = para(fig, ov, x + 0.1, y0, pw - 0.3, label, fs=7.2, weight="bold", lh=1.12) + 0.04
        for k, t in enumerate(rows): ov.text(x + 0.1, yy_ + k * 0.152, t, fontsize=7.2, va="top", fontweight="bold" if (bold_last and k == len(rows) - 1) else "normal")
    def reg_rows(zi, zj, f): return [f"z of log P\u2079, row T3: {zi:.2f}", f"z of log P\u2079, row R: {zj:.2f}", "negatives set to 0 (none here)", f"score = (z + z) / \u221a2 = {f:.2f}"]
    def sl_rows(Pm, key, f):
        li, lj = np.log(Pm[HI, RR]), np.log(Pm[RR, HI]); assert abs((li + lj) / 2 - pair["L_ij " + key]) < 1e-9
        return [f"log P\u2079: {li:.2f} and {lj:.2f}", f"average L = {pair['L_ij ' + key]:.2f}", f"z of L, row T3: {pair['z_ij ' + key]:.2f}", f"z of L, row R: {pair['z_ji ' + key]:.2f}", f"score = (z + z) / \u221a2 = {f:.2f}"]
    SB = 1.22
    blk(px[3] + 0.07, y00, "on the unit temperature walk: unit temperature candidate", UNIT, reg_rows(pair["z_ij registered unit"], pair["z_ji registered unit"], pair["final registered unit"]))
    blk(px[3] + 0.07, y00 + SB, "on the per-gene walk: registered local version", LOCAL, reg_rows(pair["z_ij registered local"], pair["z_ji registered local"], pair["final registered local"]))
    blk(px[4] + 0.07, y00, "on the per-gene walk: symmetrised-log candidate", SYMLOG, sl_rows(P9l, "symlog", pair["final symlog"]))
    blk(px[4] + 0.07, y00 + SB, "on the unit temperature walk: fourth combination (not a candidate)", GREY, sl_rows(P9u, "symlog on unit", pair["final symlog on unit"]), dashed=True)
    for k0, (Fa, Fb, ca, cb) in enumerate([(Fu, Fl, UNIT, LOCAL), (Fs, Fsu, SYMLOG, GREY)]):
        yh_ = y00 + 2 * SB + 0.42
        ov.text(px[3 + k0] + 0.07, yh_ - 0.2, "final scores for all pairs (upper block left, lower block right)" if False else "final scores, all pairs:", fontsize=7, va="top", color=INK["secondary"], style="italic")
        for n, (Fm, cc) in enumerate(((Fa, ca), (Fb, cb))):
            ax = ax_in(fig, px[3 + k0] + 0.12 + n * 0.9, yh_, 0.78, 0.78); heat(ax, Fm, CM["fin"], 3.0, labels=False, marks=[(HI, RR), (RR, HI)]); ax.set_xticks([]); ax.set_yticks([])
            for sp in ax.spines.values(): sp.set_edgecolor(cc); sp.set_linewidth(1.6 if cc != GREY else 1.0); sp.set_linestyle("--" if cc == GREY else "-")
            para(fig, ov, px[3 + k0] + 0.12 + n * 0.9 - 0.04, yh_ + 0.82, 0.86, [["unit temperature", "registered local"], ["symmetrised-log", "fourth combination"]][k0][n], fs=7, ha="center", color=INK["primary"], lh=1.1)
    ov.text(px[3] + 0.07, y00 + 2 * SB - 0.05, "Both read-outs act on the same kind of walk matrix; only the order of the steps differs.", fontsize=7, va="top", color=INK["secondary"], style="italic") if False else None

    # ------------------------------------------------------------------ captions
    ycap = ytop + hart + 0.42 + 0.1
    ratio_u = P9u[HI, RR] / P9u[RR, HI]; ratio_l = P9l[HI, RR] / P9l[RR, HI]
    cap = [
        f"Both candidates start from the same first CLR (orange): within each gene's row, mutual information is turned into a z-score, negatives are set to 0 and the two directions are combined. T3 and R, the pair followed here, score {S[HI,RR]:.2f}. "
        "The z-score of T3's row (1.90) is much higher than that of R's row because R's row contains other strong partners, which is exactly the context CLR adds. Nothing on this panel differs between the candidates.",
        f"Each gene's top positive partners get attention weights. Top: temperature 1 for every gene gives T3 {effu[HI]:.1f} effective partners (the number of partners it effectively listens to; mean over the 11 toy genes {effu.mean():.1f}). Bottom: the per-gene rule picks T3's temperature so that it has exactly {effl[HI]:.0f} (every gene: {effl.mean():.1f}). "
        "On real data the target is 10 and the temperature 1 rule gives a mean of 19 to 36 effective partners; this toy has only 10 possible partners per gene, so a target of 10 would just give equal weights and the toy uses 3. The rule is the same, the number is scaled to the toy.",
        f"A lazy walk of 9 steps turns each attention matrix into P\u2079, the chance that a walker starting at one gene is at another. The two directions of a pair differ: on the unit temperature walk T3 to R is {P9u[HI,RR]:.3f} but R to T3 only {P9u[RR,HI]:.3f} ({ratio_u:.1f} times less). "
        f"On the per-gene walk the figures are {P9l[HI,RR]:.3f} and {P9l[RR,HI]:.3f} ({ratio_l:.1f} times). In this toy that gap follows how much walk mass each gene attracts overall (correlation 0.97 across all pairs), the asymmetry the second read-out is meant to remove.",
        f"The registered read-out standardises each row of log P\u2079 on its own, clips negative values at 0 and only then combines the two directions. On the unit temperature walk the pair scores {pair['final registered unit']:.2f}; "
        f"the same read-out on the per-gene walk, the registered local version, gives {pair['final registered local']:.2f}. The first is the final score of the unit temperature candidate; the second is the reference version and is not a candidate on this page.",
        f"The symmetrised-log read-out first averages log P\u2079 in the two directions ({np.log(P9l[HI,RR]):.2f} and {np.log(P9l[RR,HI]):.2f} give {pair['L_ij symlog']:.2f}), so the pair has one number before any standardising. The rows of that symmetric matrix are then standardised without clipping and the two directions combined: {pair['final symlog']:.2f} on the per-gene walk, the symmetrised-log candidate. "
        f"The same read-out on the unit temperature walk gives {pair['final symlog on unit']:.2f}; this fourth combination is dashed because it is not one of the two candidates ({'its real-data scores are still being computed' if PEND else 'page 2 gives its real-data scores'}). Pairs unreachable in both directions would get the lowest value minus 1 (none here)."]
    ycap_end = max(ycap + len(wrap(fig, ov, c, pw - 0.14, 7)) * 7 * 1.2 / 72 for c in cap)
    for k in range(5):
        card(ov, px[k], ycap - 0.05, pw, ycap_end - ycap + 0.1, fc="#f7f6f3", ec="#e0deda")
        para(fig, ov, px[k] + 0.07, ycap, pw - 0.14, cap[k], fs=7, lh=1.2)
    yr = ycap_end + 0.13
    ov.text(X0 + 0.08, yr + 0.04, "Reading the figure", fontsize=8.2, fontweight="bold", va="top")
    txt = ("Colours follow the earlier graphical abstract: blue is mutual information, orange is CLR, violet is softmax attention, magenta is the walk, aqua is the final score. Candidate identity is shown by outline colour (see the key below): aqua for the unit temperature candidate, brown for the symmetrised-log candidate, violet for the registered local version, dashed grey for the fourth combination. "
           "Every matrix, bar and number in panels C to G is computed, and was checked against the project code and an independent recomputation. The toy illustrates the mechanics; it is not evidence about which candidate is better. Page 2 gives the real-data comparison.")
    ye2 = para(fig, ov, X0 + 0.08, yr + 0.22, cw - 0.16, txt, fs=7, lh=1.2)
    ov.add_patch(Rectangle((X0, yr), cw, ye2 + 0.42 - yr, fc="#fbf8ee", ec="#d9cfa8", lw=0.8, zorder=0))
    ykey = ye2 + 0.14; xk = X0 + 0.08
    for col, lab in [(PAL["blue"], "mutual information"), (PAL["orange"], "CLR"), (PAL["violet"], "attention weights"), (PAL["magenta"], "walk"), (PAL["aqua"], "final score"), (UNIT, "unit temperature candidate"), (SYMLOG, "symmetrised-log candidate"), (LOCAL, "registered local version"), (GREY, "fourth combination")]:
        ov.add_patch(Rectangle((xk, ykey), 0.16, 0.12, fc=col, ec="none")); ov.text(xk + 0.22, ykey + 0.06, lab, fontsize=7, va="center"); xk += 0.22 + _width(fig, ov, lab, 7) + 0.14
    ye2 = ykey + 0.12
    return fig, ye2 + 0.1

if __name__ == "__main__":
    import sys
    f, _ = build(); f.savefig(sys.argv[1] if len(sys.argv) > 1 else "/tmp/p1.png", dpi=150)
