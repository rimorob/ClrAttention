"""Page 2: the two-by-two grid, what is shared and what differs, and how the candidates compare on the current data. Every plotted and tabulated number comes from data.py
(files under results/); the sentences about the numbers are asserted there before they are printed."""
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, FancyArrowPatch, FancyBboxPatch, Circle
import common
from common import *
from common import _width
import data as dt

NAME = {"CLR": "CLR (2007)", "local": "registered local", "unit": "unit temperature", "symlog": "symmetrised-log", "fourth": "fourth combination"}
STY = {"CLR": dict(marker="D", s=36, color=CLRC, edgecolor=INK["primary"], linewidth=0.7), "local": dict(marker="s", s=38, color="white", edgecolor=LOCAL, linewidth=1.4),
       "unit": dict(marker="o", s=70, color=UNIT, edgecolor=INK["primary"], linewidth=1.0), "symlog": dict(marker="^", s=70, color=SYMLOG, edgecolor=INK["primary"], linewidth=1.0),
       "fourth": dict(marker="v", s=60, color="white", edgecolor=GREY, linewidth=1.3)}

def style_ax(ax):
    ax.grid(color=INK["grid"], lw=0.4); ax.set_axisbelow(True)
    ax.tick_params(labelsize=7, length=2, width=0.4, pad=1.5, colors=INK["secondary"])
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_linewidth(0.5); ax.spines[s].set_color(INK["secondary"])

def marker_icon(ov, x, y, key, scale=1.0):
    kw = dict(STY[key]); ov.scatter([x], [y], zorder=8, clip_on=False, **{**kw, "s": kw["s"] * 1.6 * scale})

def strips(fig, ov, x0, y0, w):
    """one dot strip per dataset (rows) and score (columns); each strip has its own axis range, so only the order and spacing within a strip are comparable"""
    cols = [("tf", "Transcription factor\nto gene"), ("cm", "Co-membership"), ("cx", "Complexes\n(human only)")]
    lw_ = 0.95; cwd = (w - lw_) / 3; rhs = 0.47; ys0 = y0 + 0.4
    for j, (m, t) in enumerate(cols): ov.text(x0 + lw_ + j * cwd + 0.05, y0, t, fontsize=7.6, fontweight="bold", va="top", linespacing=1.1)
    for r, (ds, title) in enumerate(dt.DS):
        yy = ys0 + r * rhs
        ov.text(x0, yy + 0.17, title.replace(" human cell line", "").replace("E. coli expression compendium", "E. coli compendium").replace("E. coli EcoMAC compendium", "E. coli EcoMAC"), fontsize=7.4, fontweight="bold", va="center")
        if r > 0: ov.plot([x0, x0 + w], [yy - 0.03] * 2, color=INK["grid"], lw=0.5)
        for j, (m, t) in enumerate(cols):
            xx = x0 + lw_ + j * cwd + 0.05
            if m == "cx" and ds not in dt.HUMAN:
                ov.text(xx + 0.1, yy + 0.16, "not available", fontsize=7, va="center", color=INK["muted"], style="italic"); continue
            ax = ax_in(fig, xx, yy + 0.03, cwd - 0.2, 0.26)
            vals = [dt.SC[(ds, k)][m] for k in dt.KEYS]; lo, hi = min(vals), max(vals); pad = 0.12 * (hi - lo)
            for key in dt.KEYS: ax.scatter(dt.SC[(ds, key)][m], 0, zorder=5, clip_on=False, **{**STY[key], "s": STY[key]["s"] * 0.8})
            ax.set_xlim(lo - pad - 0.001, hi + pad + 0.001); ax.set_ylim(-1, 1); ax.set_yticks([]); clean(ax, ("bottom",)); ax.spines["bottom"].set_linewidth(0.5); ax.spines["bottom"].set_color(INK["secondary"])
            ax.tick_params(labelsize=7, length=2, width=0.4, pad=1.5, colors=INK["secondary"]); ax.grid(axis="x", color=INK["grid"], lw=0.4); ax.set_axisbelow(True)
            from matplotlib.ticker import MaxNLocator
            ax.xaxis.set_major_locator(MaxNLocator(nbins=3, steps=[1, 2, 2.5, 5, 10]))

def build(height=20.0):
    fig, ov = new_page(height); X0 = MARGIN; cw = 10.4
    ov.text(X0, 0.27, "The two candidates side by side: what is shared, what differs, and how they compare on the current data", fontsize=13, fontweight="bold", va="top")
    ov.add_patch(Rectangle((X0, 0.58), cw, 0.34, fc="#eef6f2", ec=PAL["aqua"], lw=1.1, zorder=0))
    ov.text(X0 + cw / 2, 0.75, ("Summary: the candidates differ in two places at once; neither is better on every score, and the two alone cannot say which change causes which difference." if dt.FOURTH is None else "Summary: the candidates differ in two places at once and neither is better on every score; the fourth combination, which changes one choice at a time, is reported alongside them."), fontsize=8.4, ha="center", va="center", fontweight="bold")

    # ================================================================ H: the 2 x 2 grid
    gx0 = X0; gy0 = 1.1; GW = 5.35
    ov.text(gx0, gy0, "H", fontsize=12, fontweight="bold", va="top"); ov.text(gx0 + 0.25, gy0 + 0.02, "Two choices make four combinations", fontsize=8.6, fontweight="bold", va="top")
    rh = 1.1; hdrw = 1.25; cwid = (GW - hdrw - 0.3) / 2; chh = 0.5
    yh = gy0 + 0.3; ycell = [yh + chh + 0.05, yh + chh + 0.05 + rh + 0.3]; xcell = [gx0 + hdrw + 0.04, gx0 + hdrw + 0.04 + cwid + 0.3]
    colh = [("Registered read-out", "z-score each row of log P⁹, then combine the two directions"), ("Symmetrised-log read-out", "combine the two directions of log P⁹ first, then z-score each row")]
    for k in range(2):
        ov.text(xcell[k] + 0.02, yh, colh[k][0], fontsize=7.6, fontweight="bold", va="top")
        para(fig, ov, xcell[k] + 0.02, yh + 0.16, cwid - 0.04, colh[k][1], fs=7, color=INK["secondary"], lh=1.15)
    ov.add_patch(Circle((gx0 + 0.1, yh + 0.1), 0.0, fc="none")) if False else None
    badge_b = ov.text(xcell[0] - 0.95, yh + 0.0, "B", fontsize=8, fontweight="bold", color="white", ha="center", va="center", bbox=dict(boxstyle="circle,pad=0.25", fc=INK["primary"], ec="none")) if False else None
    ov.text(gx0, yh + 0.0, "Choice B:", fontsize=7.6, fontweight="bold", va="top"); ov.text(gx0, yh + 0.15, "read-out", fontsize=7.6, fontweight="bold", va="top")
    rowh = [("Per-gene temperature", "each gene's temperature is set so it has exactly 10 effective partners"), ("One temperature", "1, for every gene and every dataset")]
    cells = {(0, 0): ("local", "Registered local version", "the earlier reference version, not a candidate here", "solid"),
             (0, 1): ("symlog", "Symmetrised-log candidate", "per-gene attention with the symmetrised-log read-out", "cand"),
             (1, 0): ("unit", "Unit temperature candidate", "one temperature of 1 with the registered read-out", "cand"),
             (1, 1): ("fourth", "Fourth combination", "temperature 1 with the symmetrised-log read-out", "dash")}
    for r in range(2):
        ov.text(gx0, ycell[r] + 0.02, "Choice A:" if r == 0 else "", fontsize=7.6, fontweight="bold", va="top")
        y_ = para(fig, ov, gx0, ycell[r] + (0.17 if r == 0 else 0.02), hdrw - 0.08, rowh[r][0], fs=7.6, weight="bold", lh=1.12)
        para(fig, ov, gx0, y_ + 0.02, hdrw - 0.08, rowh[r][1], fs=7, color=INK["secondary"], lh=1.15)
        if r == 0: ov.text(gx0, ycell[r] + 0.02, "Choice A:", fontsize=7.6, fontweight="bold", va="top")
        for c in range(2):
            key, nm, sub, kind = cells[(r, c)]
            ec = {"local": LOCAL, "symlog": SYMLOG, "unit": UNIT, "fourth": GREY}[key]
            ov.add_patch(FancyBboxPatch((xcell[c], ycell[r]), cwid, rh, boxstyle="round,pad=0,rounding_size=0.05", fc="white" if kind != "dash" else "#f4f3f0", ec=ec, lw=2.0 if kind == "cand" else 1.2, ls="--" if kind == "dash" else "-", zorder=1))
            marker_icon(ov, xcell[c] + 0.2, ycell[r] + 0.2, key)
            ov.text(xcell[c] + 0.4, ycell[r] + 0.09, nm, fontsize=7.8, fontweight="bold", va="top")
            y2 = para(fig, ov, xcell[c] + 0.1, ycell[r] + 0.38, cwid - 0.2, sub, fs=7, color=INK["secondary"], lh=1.18)
            if key == "fourth":
                msg = ("Run afterwards to separate the two choices; real-data scores pending." if dt.FOURTH is None else "Run afterwards to separate the two choices; not one of the two candidates.")
                para(fig, ov, xcell[c] + 0.1, y2 + 0.05, cwid - 0.2, msg, fs=7, lh=1.18, style="italic")
            if key == "unit": para(fig, ov, xcell[c] + 0.1, y2 + 0.05, cwid - 0.2, "Mean effective partners on real data: " + ", ".join(f"{dt.EFF[d]:.1f}" for d, _ in dt.DS) + " (panel I order).", fs=7, lh=1.18)
            if key == "symlog": para(fig, ov, xcell[c] + 0.1, y2 + 0.05, cwid - 0.2, "Differs from the unit temperature candidate in both choices.", fs=7, lh=1.18)
            if key == "local": para(fig, ov, xcell[c] + 0.1, y2 + 0.05, cwid - 0.2, "Shares one choice with each candidate.", fs=7, lh=1.18)
    # diagonal link between the two candidates, across the gap between the cells
    p0 = (xcell[0] + cwid + 0.02, ycell[1] - 0.02); p1 = (xcell[1] - 0.02, ycell[0] + rh + 0.02)
    ov.annotate("", xy=p1, xytext=p0, arrowprops=dict(arrowstyle="<|-|>", color=INK["primary"], lw=1.3, mutation_scale=8), zorder=7)
    ov.text((p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2, "A + B", fontsize=7, ha="center", va="center", fontweight="bold", bbox=dict(fc="white", ec=INK["primary"], boxstyle="round,pad=0.18", lw=0.8), zorder=9)
    ygc = ycell[1] + rh + 0.14
    capH = ("Rows change the attention rule (choice A); columns change the read-out (choice B). The two candidates sit on opposite corners, so they differ in both choices (the arrow marked A + B), "
            "so a comparison of the two alone cannot say whether a difference comes from the attention rule or from the read-out. Comparing either candidate with the registered local version changes one choice at a time; the fourth combination completes the grid, so that each choice can be changed on its own in both directions.")
    ye = para(fig, ov, gx0, ygc, GW, capH, fs=7, lh=1.2)
    card(ov, gx0 - 0.03, ygc - 0.04, GW + 0.06, ye - ygc + 0.09, fc="#f7f6f3", ec="#e0deda")
    para(fig, ov, gx0, ygc, GW, capH, fs=7, lh=1.2)
    yrow1_end = ye + 0.1

    # ================================================================ I: same / different  (right of the grid)
    rx = X0 + GW + 0.22; rw = cw - GW - 0.22
    ov.text(rx, gy0, "What is the same and what is different", fontsize=8.6, fontweight="bold", va="top")
    y = gy0 + 0.3
    ov.add_patch(Rectangle((rx, y), rw, 1.12, fc="#f1f6f4", ec="#c9dcd4", lw=0.8, zorder=0))
    ov.text(rx + 0.08, y + 0.05, "Same in both candidates", fontsize=8, fontweight="bold", va="top")
    same = [("Input and first steps:", "the same expression data, the same mutual information (B-spline estimator, order 3) and the same first CLR (clipped, two directions combined)."),
            ("Candidate partners:", "each gene's top 50 partners with a positive first CLR score."),
            ("Walk:", "the same lazy random walk (stay with probability 0.5, otherwise move by the attention weights) run for 9 steps."),
            ("Evaluation:", "the same truth sets and the same scoring of the final score for every dataset.")]
    yy = y + 0.27
    for t, d in same: yy = lead_para(fig, ov, rx + 0.1, yy, rw - 0.2, t, d, fs=7, lh=1.2) + 0.04
    y2 = y + 1.12 + 0.1
    ov.add_patch(Rectangle((rx, y2), rw, 1.78, fc="#fbf3ef", ec="#e5c9bc", lw=0.8, zorder=0))
    ov.text(rx + 0.08, y2 + 0.05, "Different between the candidates", fontsize=8, fontweight="bold", va="top")
    diff = [("A. Attention rule.", "Unit temperature: weights proportional to exp(score), one temperature (1) for every gene, so a gene with many strong partners spreads its attention widely; on real data a gene listens to 19 to 36 partners on average. "
            "Symmetrised-log: each gene's temperature is tuned so that it has exactly 10 effective partners (a gene with 10 or fewer candidates weights them equally)."),
            ("B. Read-out.", "Unit temperature: z-score each row of log P⁹, set negatives to 0, then combine the directions. Symmetrised-log: average log P⁹(i to j) and log P⁹(j to i), z-score each row without clipping, then combine."),
            ("Why symmetrise first.", "P⁹(i to j) and P⁹(j to i) differ largely because the two genes attract different amounts of walk mass (their stationary mass: the share of walkers a gene holds after a very long walk). Averaging in log space removes that gap before the row z-scores are computed.")]
    yy = y2 + 0.27
    for t, d in diff: yy = lead_para(fig, ov, rx + 0.1, yy, rw - 0.2, t, d, fs=7, lh=1.2) + 0.05
    assert yy < y2 + 1.78, ("different box overflows", yy, y2 + 1.78)
    ytop2 = max(yrow1_end, y2 + 1.78) + 0.2

    # ================================================================ plots and table
    LW = 6.3
    ov.text(X0, ytop2, "I", fontsize=12, fontweight="bold", va="top"); ov.text(X0 + 0.25, ytop2 + 0.02, "Scores of the four versions, one strip per dataset and score", fontsize=8.6, fontweight="bold", va="top")
    hs = [Line2D([], [], ls="", marker="D", ms=5, mfc=CLRC, mec="k", mew=0.6, label=NAME["CLR"]), Line2D([], [], ls="", marker="s", ms=5, mfc="white", mec=LOCAL, mew=1.3, label=NAME["local"]),
          Line2D([], [], ls="", marker="o", ms=7, mfc=UNIT, mec="k", mew=1.0, label=NAME["unit"] + " (candidate)"), Line2D([], [], ls="", marker="^", ms=7, mfc=SYMLOG, mec="k", mew=1.0, label=NAME["symlog"] + " (candidate)")]
    hs.append(Line2D([], [], ls="", marker="v", ms=6, mfc="white", mec=GREY, mew=1.3, label=NAME["fourth"] + (" (pending)" if dt.FOURTH is None else "")))
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(X0 / W, 1 - (ytop2 + 0.27) / common.H), ncol=3 if False else 5, fontsize=7, frameon=False, handletextpad=0.2, columnspacing=0.7, borderpad=0)
    strips(fig, ov, X0, ytop2 + 0.52, LW)
    ycap = ytop2 + 0.52 + 0.4 + 4 * 0.47 + 0.12
    capIJ = ("Each marker is one scoring of the same genes against one truth set. Scores are the area under the precision-recall curve relative to random: 1 means no better than random and larger is better. "
             "Transcription factor to gene asks how highly the true regulator-to-target pairs are ranked; co-membership asks the same for pairs of genes that share a regulon or a complex; the complexes score uses complexes alone and exists only for the human datasets. "
             "Truth sets: RegulonDB regulons for the two E. coli datasets and DoRothEA (confidence A-B) regulons for the two human ones. Each strip has its own axis range, so compare the order and spacing within a strip, not positions between strips; the table to the right has the numbers.")
    ye2 = para(fig, ov, X0, ycap, LW, capIJ, fs=7, lh=1.2)
    card(ov, X0 - 0.03, ycap - 0.04, LW + 0.06, ye2 - ycap + 0.09, fc="#f7f6f3", ec="#e0deda"); para(fig, ov, X0, ycap, LW, capIJ, fs=7, lh=1.2)

    # ---- K: table
    tx = X0 + LW + 0.25; tw = cw - LW - 0.25
    ov.text(tx, ytop2, "J", fontsize=12, fontweight="bold", va="top"); ov.text(tx + 0.25, ytop2 + 0.02, "The numbers, and regret", fontsize=8.6, fontweight="bold", va="top")
    cols = [("", 1.3), ("Transcription\nfactor to gene", 0.78), ("Co-\nmembership", 0.72), ("Complexes", 0.62), ("Regret\n(percent)", 0.5)]
    scale = tw / sum(w for _, w in cols); cols = [(t, w * scale) for t, w in cols]
    xs = [tx]; [xs.append(xs[-1] + w) for _, w in cols]
    yt0 = ytop2 + 0.3
    for (t, w), x in zip(cols, xs): ov.text(x + w - 0.04 if t else x, yt0, t, fontsize=7, fontweight="bold", va="top", ha="right" if t else "left", linespacing=1.1)
    ov.plot([tx, xs[-1]], [yt0 + 0.3] * 2, color=INK["secondary"], lw=0.6)
    y = yt0 + 0.33; rhh = 0.132
    for ds, title in dt.DS:
        ov.text(tx, y + 0.01, title, fontsize=7, fontweight="bold", va="top"); y += rhh - 0.01
        keys = dt.KEYS
        for key in keys:
            p = dt.SC[(ds, key)]
            ref = [k for k in keys if k != "fourth"] if True else keys
            for j, (m, fmt) in enumerate([("tf", "{:.3f}"), ("cm", "{:.3f}"), ("cx", "{:.2f}")]):
                if m == "cx" and ds not in dt.HUMAN: ov.text(xs[1 + j] + cols[1 + j][1] - 0.04, y, "n/a", fontsize=7, va="top", ha="right", color=INK["muted"]); continue
                top = max(round(dt.SC[(ds, k)][m], 3 if m != "cx" else 2) for k in ref)
                isb = round(p[m], 3 if m != "cx" else 2) == top and key != "fourth"
                ov.text(xs[1 + j] + cols[1 + j][1] - 0.04, y, fmt.format(p[m]), fontsize=7, va="top", ha="right", fontweight="bold" if isb else "normal")
            marker_x = tx + 0.07; marker_icon(ov, marker_x, y + 0.055, key, scale=0.42)
            ov.text(tx + 0.17, y, NAME[key], fontsize=7, va="top")
            ov.text(xs[4] + cols[4][1] - 0.04, y, dt.pct(dt.REGRET[(ds, key)]), fontsize=7, va="top", ha="right")
            y += rhh
        y += 0.03
        ov.plot([tx, xs[-1]], [y - 0.015] * 2, color=INK["grid"], lw=0.5)
    if dt.FOURTH is None:
        ov.text(tx + 0.17, y + 0.0, "Fourth combination: scores pending (not yet in this table)", fontsize=7, va="top", style="italic", color=INK["secondary"]); y += rhh
    capK = ("Bold marks the highest value among the four established versions in that column. Regret is 1 minus the product of the transcription-factor-to-gene and co-membership scores divided by the best such product on that dataset among a set of versions fixed in advance (percent; 0 means the version has the best product). "
            "One number per dataset, so it hides which score a version gives up. " + ("" if dt.FOURTH is None else "For the fourth combination the best product is taken among the fixed set and the fourth combination itself, so its regret cannot be negative; on K562 its product is above the fixed set's best by {:.1f} percent, and the other versions keep their regret against the fixed set.".format(-100 * dt.RAW4["k562"])))
    yk0 = ye2 + 0.12; yk = para(fig, ov, X0, yk0, LW, capK, fs=7, lh=1.2)
    card(ov, X0 - 0.03, yk0 - 0.04, LW + 0.06, yk - yk0 + 0.09, fc="#f7f6f3", ec="#e0deda"); para(fig, ov, X0, yk0, LW, capK, fs=7, lh=1.2)
    ybot = max(yk, y + 0.05) + 0.2

    # ================================================================ plain-words reading, caveats, terms
    CW3 = [cw * 0.40 - 0.1, cw * 0.30 - 0.1, cw * 0.30 - 0.1]; bx = [X0, X0 + CW3[0] + 0.15, X0 + CW3[0] + CW3[1] + 0.3]
    b = dt.below_unit; l = dt.below_local
    sc = dt.SC
    say = [("Symmetrised-log wins co-membership.", "Among CLR, the registered local version, unit temperature and itself, its co-membership score is the highest on all four datasets "
            f"({sc[('m3d','symlog')]['cm']:.3f}, {sc[('ecomac','symlog')]['cm']:.3f}, {sc[('k562','symlog')]['cm']:.3f}, {sc[('hepg2','symlog')]['cm']:.3f})."),
           ("It pays on complexes.", f"On the two human datasets its complexes score is {dt.pct(b['k562'])} and {dt.pct(b['hepg2'])} percent below unit temperature ({sc[('k562','symlog')]['cx']:.2f} against {sc[('k562','unit')]['cx']:.2f}; {sc[('hepg2','symlog')]['cx']:.2f} against {sc[('hepg2','unit')]['cx']:.2f}) "
            f"and {dt.pct(l['k562'])} and {dt.pct(l['hepg2'])} percent below the registered local version."),
           ("It pays on transcription factor to gene.", f"Against unit temperature its score is lower on all four datasets ({sc[('m3d','symlog')]['tf']:.3f} against {sc[('m3d','unit')]['tf']:.3f}, {sc[('ecomac','symlog')]['tf']:.3f} against {sc[('ecomac','unit')]['tf']:.3f}, "
            f"{sc[('k562','symlog')]['tf']:.3f} against {sc[('k562','unit')]['tf']:.3f}, {sc[('hepg2','symlog')]['tf']:.3f} against {sc[('hepg2','unit')]['tf']:.3f})."),
           ("Unit temperature wins the other two.", "It has the highest transcription-factor-to-gene score on all four datasets and the highest complexes score on both human datasets, but a lower co-membership score than the registered local version everywhere."),
           ("Neither dominates.", f"Regret is {', '.join(dt.pct(dt.REGRET[(d, 'unit')]) for d, _ in dt.DS)} percent for unit temperature and {', '.join(dt.pct(dt.REGRET[(d, 'symlog')]) for d, _ in dt.DS)} percent for symmetrised-log (E. coli compendium, EcoMAC, K562, HepG2)."),
           *([("Fourth combination.", "With temperature 1, the symmetrised-log read-out raises co-membership and keeps complexes on both human datasets (table), "
              f"but on both E. coli datasets it lowers co-membership well below unit temperature with the registered read-out ({sc[('m3d','unit')]['cm']:.2f} to {sc[('m3d','fourth')]['cm']:.2f}; {sc[('ecomac','unit')]['cm']:.2f} to {sc[('ecomac','fourth')]['cm']:.2f}) and lowers transcription factor to gene on all four datasets. "
              "With per-gene attention the same read-out raises co-membership on all four. So the effect of the read-out depends on the attention rule (the two choices interact), and its benefit is not additive on E. coli.")] if dt.FOURTH else []),
           ("What the two candidates alone cannot say.", "The two differ in two places at once, so a comparison of the two cannot say which of the two changes causes which difference. "
            + ("The fourth combination is being scored to separate them." if dt.FOURTH is None else "The fourth combination, scored afterwards, is added to the table and the strips; it changes one choice at a time relative to each candidate."))]
    cave = [("Spent truth sets.", "The ladder and read-out choices were made on truth sets that have already been used, so every comparison is descriptive, not a held-out test."),
            ("No intervals.", "Scores are single numbers without confidence intervals; many differences, especially in the human data, are in the second or third decimal."),
            ("Fewer datasets than it looks.", "The E. coli expression compendium and EcoMAC overlap and form one compendium, so there are three independent datasets, not four."),
            ("Truth is curated, not complete.", "The human truth sets are regulons from curated databases (DoRothEA); missing edges count as false."),
            ("Neither candidate is registered.", "Both are candidates under study; the registered version remains the per-gene temperature with the registered read-out."),
            ("Untouched data.", "A fresh bacterial dataset (Bacillus subtilis) is kept sealed and has not been used for any of this.")]
    terms = [("Context likelihood of relatedness (CLR):", "a pair's mutual information as a z-score against each gene's own background."),
             ("z-score:", "distance from a row's average in units of the row's spread."),
             ("Temperature:", "divisor of the scores before the softmax; larger values flatten the weights."),
             ("Effective partners:", "exp of the entropy of a gene's weights, the number of partners it effectively listens to."),
             ("P⁹:", "after 9 steps of the lazy walk, P⁹(i to j) is the chance a walker that started at gene i is at gene j."),
             ("Datasets:", "E. coli expression compendium and EcoMAC are two compendia of bacterial expression data; K562 (a leukaemia line) and HepG2 (a liver cancer line) are human cell lines. RegulonDB and DoRothEA are curated databases of regulator-to-target links."),
             ("Co-membership:", "a pair of genes that belong to the same regulon or the same complex."),
             ("Transcription factor to gene:", "a regulatory link from a transcription factor (a protein that switches genes on or off) to a gene it controls."),
             ("Regulon:", "the genes controlled by one regulator; complex: proteins working together as one machine."),
             ("Score:", "area under the precision-recall curve relative to random; 1 is random."),
             ("Regret:", "1 minus a version's product of its two scores divided by the best product on that dataset (panel J)."),
             ]
    def box_text(x, title, items, fc, ec, y0):
        ov.add_patch(Rectangle((x, y0), cwi, 1, fc=fc, ec=ec, lw=0.9, zorder=0)); ov.text(x + 0.08, y0 + 0.05, title, fontsize=8.4, fontweight="bold", va="top")
        yy = y0 + 0.3
        for t, d in items: yy = lead_para(fig, ov, x + 0.1, yy, cwi - 0.2, t, d, fs=7, lh=1.2) + 0.05
        return yy
    def height(items, wbox):
        yy = 0.3
        for t, d in items: yy = lead_para(fig, ov, 0, yy, wbox - 0.2, t, d, fs=7, lh=1.2, dry=True) + 0.05
        return yy + 0.08
    yb = ybot
    hbox = max(height(say, CW3[0]), height(cave, CW3[1]), height(terms, CW3[2]))
    for x, wb, (title, items, fc, ec) in zip(bx, CW3, [("What the data does and does not say", say, "#fbf8ee", "#c9bb86"), ("Caveats", cave, "#fbf3ef", "#e5c9bc"), ("Terms used", terms, "#f7f6f3", "#cfcdc8")]):
        ov.add_patch(Rectangle((x, yb), wb, hbox, fc=fc, ec=ec, lw=0.9, zorder=0)); ov.text(x + 0.08, yb + 0.05, title, fontsize=8.4, fontweight="bold", va="top")
        yy = yb + 0.3
        for t, d in items: yy = lead_para(fig, ov, x + 0.1, yy, wb - 0.2, t, d, fs=7, lh=1.2) + 0.05
        assert yy <= yb + hbox + 0.02, (title, yy, yb + hbox)
    return fig, yb + hbox + 0.1

if __name__ == "__main__":
    import sys
    f, _ = build(); f.savefig(sys.argv[1] if len(sys.argv) > 1 else "/tmp/p2.png", dpi=150)
