"""Walk-step explainer: probability tree for one lazy attention walk on two toy 3-gene networks.
All numbers are computed from the same formulas as the method (unit temperature, lazy step 1/2).
Toy z values are illustrative, not data."""
import itertools, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, FancyArrowPatch

OUT = sys.argv[1] if len(sys.argv) > 1 else "walk_step_explainer"
G = ["a", "b", "c"]
COL = {"a": "#3b6ea5", "b": "#d08c2e", "c": "#3f9a69"}
INK, GREY, LIGHT = "#222831", "#8a8f98", "#e9ecf1"

def attention(z, tau=1.0):
    z = np.array(z, float); np.fill_diagonal(z, 0)
    A = np.zeros_like(z)
    for i in range(3):
        cand = [j for j in range(3) if j != i and z[i, j] > 0]      # positive partners only
        if cand:
            w = np.exp(z[i, cand] / tau); A[i, cand] = w / w.sum()
    return A

def lazy(A): return 0.5 * np.eye(3) + 0.5 * A

# toy z (symmetric CLR scores, negative already set to 0)
chain = np.array([[0, 3, 1], [3, 0, 3], [1, 3, 0]], float)        # a - b - c, weak indirect a - c
conv  = np.array([[0, 0, 3], [0, 0, 3], [3, 3, 0]], float)        # a -> c <- b, a and b independent
NETS = [
    dict(name="Chain  a → b → c", z=chain, pos={"a": (0, 0), "b": (1, 0), "c": (2, 0)},
         note="a and c are only weakly linked directly (z = 1),\nbut the walk still reaches c through b."),
    dict(name="Convergent  a → c ← b", z=conv, pos={"a": (0, .8), "b": (0, -.8), "c": (1.6, 0)},
         note="a and b are independent (z ≤ 0, so not partners),\nyet they meet at c: P²(a→b) > 0."),
]

fig, ax = plt.subplots(figsize=(17.5, 21.6))
ax.set_xlim(0, 175); ax.set_ylim(-65, 151); ax.axis("off")

def box(x, y, w, h, text, fc="#ffffff", ec=INK, fs=10.5, bold=False, lw=1.3):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=fc, ec=ec, lw=lw))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, color=INK,
            fontweight="bold" if bold else "normal", linespacing=1.3)

def arrow(p, q, rad=0.0, color=INK, lw=1.4, style="-|>", ls="-"):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=12, lw=lw, color=color,
                                 connectionstyle=f"arc3,rad={rad}", linestyle=ls, shrinkA=0, shrinkB=0))

# ---- header flowchart ------------------------------------------------------------------
ax.text(2, 148.5, "One step of the attention walk, followed as a probability tree", fontsize=17, fontweight="bold", color=INK, va="center")
steps = [
    ("1  Score", "CLR z for every pair, sign kept;\nonly pairs with a positive\nscore can be partners"),
    ("2  Attend", "each gene turns its z's into\nprobabilities: softmax(z / τ)\nτ = attention width"),
    ("3  Step", "matrix P: P_ij = chance of\ngoing from gene i to j in one\nstep (½ to stay; else ½ ×\nattention)"),
    ("4  Repeat", "P⁹ = P × P × … × P (9 times):\nP⁹_ij = chance of being at j\n9 steps after starting at i"),
    ("5  Read out", "row z of log P⁹, then the two\ndirections combined:\nfinal pair score"),
]
bx, bw, by, bh, gap = 2, 30, 132, 12, 5.5
for k, (t, d) in enumerate(steps):
    x = bx + k * (bw + gap)
    ax.add_patch(FancyBboxPatch((x, by), bw, bh, boxstyle="round,pad=0.4,rounding_size=1.2",
                                fc="#fff4dc" if k == 2 else "#f1e9f7" if k == 1 else "#f3f6fb", ec=INK, lw=1.3))
    ax.text(x + 1.5, by + bh - 2.1, t, fontsize=11.5, fontweight="bold", color=INK, va="center")
    ax.text(x + bw / 2, by + 4.1, d, fontsize=9, ha="center", va="center", color=INK, linespacing=1.25)
    if k < len(steps) - 1: arrow((x + bw + 0.6, by + bh / 2), (x + bw + gap - 0.6, by + bh / 2))
x3 = bx + 2 * (bw + gap); x4 = bx + 3 * (bw + gap)
ax.text((x3 + x4 + bw) / 2, 94.6, "trees A and B zoom into steps 3 and 4 at τ = 1; panel C into step 5", ha="center", fontsize=9.5, color="#a15c00", style="italic")

# ---- temperature band: the only place T enters ----------------------------------------------
PURPLE = "#6b3fa0"
ax.add_patch(FancyBboxPatch((2, 97.5), 171, 30.0, boxstyle="round,pad=0.4,rounding_size=1.5", fc="#faf7fd", ec=PURPLE, lw=1.4))
arrow((bx + (bw + gap) + bw / 2, 131.4), (bx + (bw + gap) + bw / 2, 128.2), color=PURPLE, lw=1.8)
ax.text(5, 124.5, "Attention width τ acts in step 2, and nowhere else", fontsize=13, fontweight="bold", color=PURPLE, va="center")
ax.text(5, 120.2, "attention of gene i to partner j  =  exp(z_ij / τ)  ÷  Σ_k exp(z_ik / τ)", fontsize=10.5, color=INK, va="center")
for k, line in enumerate(["τ sets how unevenly the moving half is split among partners.",
                          "Small τ: the strongest partner takes nearly all.  Large τ: equal split.",
                          "τ does not change who is a partner (z ≤ 0 never is),",
                          "the ½ chance of staying, or the 9 steps.",
                          "Unit width: τ = 1 for every gene. (Older documents say temperature.)",
                          "Registered local: each gene gets its own τ, set so that",
                          "it listens to about 10 partners' worth (effective partners)."]):
    ax.text(5, 116.3 - 2.55 * k, line, fontsize=9.3, color=INK, va="center")

ax.text(74, 124.5, "Example: gene a in the chain (z to b = 3, z to c = 1)", fontsize=10.5, fontweight="bold", color=INK, va="center")
for x, t in [(74, "τ"), (82, "attention of a:  to b | to c"), (125, "effective\npartners"), (140, "row a of P⁹:  a | b | c")]:
    ax.text(x, 120.6, t, fontsize=8.8, fontweight="bold", color=GREY, va="center", linespacing=1.15)
TEMPS = [("0.25", 0.25), ("0.5", 0.5), ("1", 1.0), ("2", 2.0), ("10000", 1e4)]
TEMP_ROWS = []
for k, (lab, T) in enumerate(TEMPS):
    y = 116.8 - 3.5 * k
    A = attention(chain, T); w = A[0, 1:]; eff = float(np.exp(-(w[w > 0] * np.log(w[w > 0])).sum()))
    P9r = np.linalg.matrix_power(lazy(A), 9)[0]; TEMP_ROWS.append((lab, w, eff, P9r))
    if T == 1.0: ax.add_patch(plt.Rectangle((72.5, y - 1.85), 98.5, 3.7, fc="#ece2f5", ec="none", zorder=1.5))
    ax.text(74, y, lab, fontsize=10, color=INK, va="center", fontweight="bold" if T == 1.0 else "normal", zorder=3)
    W = 38.0
    ax.add_patch(plt.Rectangle((82, y - 1.35), W * w[0], 2.7, fc=COL["b"], ec="white", lw=1, zorder=2))
    ax.add_patch(plt.Rectangle((82 + W * w[0], y - 1.35), W * w[1], 2.7, fc=COL["c"], ec="white", lw=1, zorder=2))
    ax.text(83, y, f"{w[0]:.3f}", fontsize=8.6, color="white", va="center", fontweight="bold", zorder=3)
    ax.text(121, y, f"{w[1]:.3f}", fontsize=8.6, color=COL["c"], va="center", ha="left", fontweight="bold", zorder=3)
    ax.text(129, y, f"{eff:.2f}", fontsize=9.6, color=INK, va="center", zorder=3)
    for m, g in enumerate(G):
        ax.text(142 + m * 10, y, f"{P9r[m]:.3f}", fontsize=9.6, color=COL[g], va="center", fontweight="bold", zorder=3)
ax.text(74, 99.2, "In the convergent toy τ changes nothing: a and b have one partner each, and c's two partners are tied.",
        fontsize=8.8, color=PURPLE, va="center", style="italic")

# ---- tree rows ----------------------------------------------------------------------------
def draw_row(net, yc, tag):
    z = net["z"]; A = attention(z); P = lazy(A)
    P2 = P @ P; P9 = np.linalg.matrix_power(P, 9)
    # setup panel: mini network + attention table
    ax.text(2, yc + 21.5, tag + "  " + net["name"], fontsize=13, fontweight="bold", color=INK, va="center")
    pos = net["pos"]; sx, sy, sc = 6.5, yc + 9.6, 6.0
    xy = {g: (sx + pos[g][0] * sc, sy + pos[g][1] * sc * 0.82) for g in G}
    for i, j in itertools.combinations(range(3), 2):
        if z[i, j] > 0:
            p, q = xy[G[i]], xy[G[j]]
            if G[i] == "a" and G[j] == "c" and abs(p[1] - q[1]) < 1e-9:
                t = np.linspace(0, 1, 40); ax.plot(p[0] + t * (q[0] - p[0]), p[1] + 5.0 * 4 * t * (1 - t), color=GREY,
                                                   lw=0.8 + 0.9 * z[i, j], zorder=1)
                ax.text((p[0] + q[0]) / 2, p[1] + 5.6, f"z={z[i,j]:g}", fontsize=8, color=GREY, ha="center", va="bottom")
                continue
            ax.plot([p[0], q[0]], [p[1], q[1]], color=GREY, lw=0.8 + 0.9 * z[i, j], zorder=1, solid_capstyle="round")
            m = ((p[0] + q[0]) / 2, (p[1] + q[1]) / 2)
            off = (0, -1.9) if abs(p[1] - q[1]) < 1e-9 else (-4.6, 0)
            ax.text(m[0] + off[0], m[1] + off[1], f"z={z[i,j]:g}", fontsize=8, color=GREY, ha="center", va="center")
    for g in G:
        ax.add_patch(Circle(xy[g], 1.45, fc=COL[g], ec="white", lw=1, zorder=3))
        ax.text(*xy[g], g, color="white", fontsize=10, fontweight="bold", ha="center", va="center", zorder=4)
    ax.text(2, yc + 2.2, "attention A (row listens to column)", fontsize=8.5, color=INK, va="center", fontweight="bold")
    for r, g in enumerate(G):
        y = yc - 2.7 - r * 3.1
        ax.text(2, y, g, fontsize=9.5, color=COL[g], fontweight="bold", va="center")
        for c, h in enumerate(G):
            v = A[r, c]
            ax.text(8 + c * 5.6, y, "–" if r == c else f"{v:.2f}", fontsize=9.5, va="center", ha="left",
                    color=GREY if (r == c or v == 0) else INK)
    for c, h in enumerate(G): ax.text(8.0 + c * 5.6, yc - 0.1, h, fontsize=8.5, color=COL[h], fontweight="bold", ha="left", va="center")
    ax.text(2, yc - 12.4, "P = ½·I + ½·A  (stay ½, move ½·A)", fontsize=8.5, color=INK, va="center")
    ax.text(2, yc - 15.6, net["note"], fontsize=8.6, color="#a15c00", va="center", style="italic", linespacing=1.3)

    # tree
    x0, x1, x2 = 40, 72, 104
    ys2 = [yc + 14.4 - 3.6 * k for k in range(9)]
    ys1 = [np.mean(ys2[3 * k:3 * k + 3]) for k in range(3)]
    ax.text(x0, yc + 19.5, "t = 0", ha="center", fontsize=9.5, color=GREY, fontweight="bold")
    ax.text(x1, yc + 19.5, "t = 1", ha="center", fontsize=9.5, color=GREY, fontweight="bold")
    ax.text(x2, yc + 19.5, "t = 2", ha="center", fontsize=9.5, color=GREY, fontweight="bold")
    ax.text(x0, yc + 16.3, "start at a", ha="center", fontsize=8.5, color=GREY)

    def node(x, y, g, p, dead=False, r=1.35):
        ax.add_patch(Circle((x, y), r, fc=("#ffffff" if dead else COL[g]), ec=("#c5c9d0" if dead else "white"),
                            lw=1.1, ls=("--" if dead else "-"), zorder=3))
        ax.text(x, y, "×" if dead else g, color=("#b0b4bb" if dead else "white"), fontsize=9.5,
                fontweight="bold", ha="center", va="center", zorder=4)
        if p is not None and not dead:
            if x > 90: ax.text(x + r + 0.8, y, f"{p:.3f}", fontsize=8.8, color=INK, va="center", ha="left")
            else: ax.text(x, y + r + 1.0, f"{p:.3f}", fontsize=8.8, color=INK, va="bottom", ha="center",
                          bbox=dict(fc="white", ec="none", pad=0.6))

    def edge(p, q, prob, dead, label_dx=0, kind=""):
        col = "#c5c9d0" if dead else INK
        ax.plot([p[0] + 1.4, q[0] - 1.4], [p[1], q[1]], color=col, lw=0.8 + (0 if dead else 2.8 * prob),
                ls="--" if dead else "-", zorder=1, solid_capstyle="round")
        f = 0.62
        mx, my = p[0] + f * (q[0] - p[0]), p[1] + f * (q[1] - p[1])
        lab = "not a partner" if dead else (f"stay {prob:.2f}" if kind == "stay" else f"{prob:.3f}")
        ax.text(mx, my, lab, fontsize=7.4, color=("#b0b4bb" if dead else INK), ha="center", va="center", zorder=5,
                bbox=dict(fc="white", ec="none", pad=0.5))

    node(x0, yc, "a", 1.0)
    for k, g1 in enumerate(G):
        pr = P[0, k]; dead1 = pr == 0
        p1 = pr
        edge((x0, yc), (x1, ys1[k]), pr, dead1, kind="stay" if k == 0 else "")
        node(x1, ys1[k], g1, p1, dead1)
        for m, g2 in enumerate(G):
            pr2 = P[k, m]; dead2 = pr2 == 0 or dead1
            node_y = ys2[3 * k + m]
            edge((x1, ys1[k]), (x2, node_y), pr2, dead2, label_dx=1.2, kind="stay" if m == k else "")
            node(x2, node_y, g2, p1 * pr2, dead2, r=1.15)

    # merge: leaves of the same colour add up
    xm = 125
    ax.text(xm + 7, yc + 19.5, "t = 2, summed by gene", ha="center", fontsize=9.5, color=GREY, fontweight="bold")
    for m, g in enumerate(G):
        y = yc + 9 - m * 9
        ax.add_patch(Circle((xm, y), 1.2, fc=COL[g], ec="white", zorder=3))
        ax.text(xm, y, g, color="white", fontsize=9, fontweight="bold", ha="center", va="center", zorder=4)
        ax.add_patch(plt.Rectangle((xm + 2.2, y - 1.3), 13 * P2[0, m], 2.6, fc=COL[g], ec="none", alpha=.9))
        ax.text(xm + 2.6 + 13 * P2[0, m], y, f"{P2[0, m]:.3f}", fontsize=9, va="center", color=INK)
    ax.text(xm + 7, yc - 14.0, "row a of P²", fontsize=8.5, ha="center", color=GREY)

    # t=9
    xn = 155
    ax.text(xn + 7, yc + 19.5, "t = 9", ha="center", fontsize=9.5, color=GREY, fontweight="bold")
    for m, g in enumerate(G):
        y = yc + 9 - m * 9
        ax.add_patch(Circle((xn, y), 1.2, fc=COL[g], ec="white", zorder=3))
        ax.text(xn, y, g, color="white", fontsize=9, fontweight="bold", ha="center", va="center", zorder=4)
        ax.add_patch(plt.Rectangle((xn + 2.2, y - 1.3), 13 * P9[0, m], 2.6, fc=COL[g], ec="none", alpha=.9))
        ax.text(xn + 2.6 + 13 * P9[0, m], y, f"{P9[0, m]:.3f}", fontsize=9, va="center", color=INK)
    ax.text(xn + 7, yc - 14.0, "row a of P⁹", fontsize=8.5, ha="center", color=GREY)
    arrow((xm + 18.5, yc), (xn - 3.2, yc), color=GREY, lw=1.2)
    ax.text((xm + 18.5 + xn - 3.2) / 2, yc + 1.5, "7 more\nsteps", fontsize=8, color=GREY, ha="center", va="bottom")
    return dict(P=P, A=A, P2=P2, P9=P9)

res = {}
res["chain"] = draw_row(NETS[0], 70, "A")
res["conv"] = draw_row(NETS[1], 24, "B")


# ---- panel C: the read-out -------------------------------------------------------------
def row_z(M):
    """Row z of log M over off-diagonal entries (sample sd), as gl_zmat; exact ties (sd ~ 0) give 0."""
    L = np.log(M); Z = np.zeros((3, 3))
    for i in range(3):
        o = [j for j in range(3) if j != i]
        sd = L[i, o].std(ddof=1)
        if sd > 1e-9: Z[i, o] = (L[i, o] - L[i, o].mean()) / sd
    return Z

def readouts(P9):
    Z = row_z(P9); S = (Z + Z.T) / np.sqrt(2)
    a = (np.log(P9) + np.log(P9).T) / 2                      # symmetrised log
    Zs = row_z(np.exp(a)); Ss = (Zs + Zs.T) / np.sqrt(2)
    return dict(Z=Z, S=S, a=a, Zs=Zs, Ss=Ss)

PAIRS = [(0, 1), (0, 2), (1, 2)]

def matrix(x, y, M, title, fmt, tint=True, w=4.6, h=3.3):
    ax.text(x + 1.5 * w, y + 4.6, title, ha="center", va="center", fontsize=8.8, fontweight="bold", color=INK)
    for k, g in enumerate(G):
        ax.text(x + (k + .5) * w, y + 1.7, g, ha="center", va="center", fontsize=8.5, fontweight="bold", color=COL[g])
        ax.text(x - 1.4, y - (k + .5) * h, g, ha="center", va="center", fontsize=8.5, fontweight="bold", color=COL[g])
    for i in range(3):
        for j in range(3):
            v = M[i, j]; diag = i == j
            fc = "#f2f3f5" if diag else ("#ffffff" if not tint else ("#dbe8f5" if v > 1e-9 else "#fbe5d0" if v < -1e-9 else "#ffffff"))
            ax.add_patch(plt.Rectangle((x + j * w, y - (i + 1) * h), w, h, fc=fc, ec="#c5c9d0", lw=0.8))
            txt = "–" if diag else ("0.00" if abs(v) < 1e-9 else format(v, fmt))
            ax.text(x + (j + .5) * w, y - (i + .5) * h, txt, ha="center", va="center", fontsize=8.6, color=GREY if diag else INK)

def chips(x, y, S, edges, title):
    ax.text(x + 6, y + 4.6, title, ha="center", va="center", fontsize=8.8, fontweight="bold", color=INK)
    order = sorted(PAIRS, key=lambda p: -S[p])
    for k, (i, j) in enumerate(order):
        yy = y - 0.3 - k * 3.6
        true = (i, j) in edges
        ax.add_patch(FancyBboxPatch((x, yy - 2.6), 12, 2.6, boxstyle="round,pad=0.2,rounding_size=0.8",
                                    fc="#dbe8f5" if S[i, j] > 0 else "#fbe5d0", ec=INK if true else "#c5c9d0", lw=1.8 if true else 0.9))
        ax.text(x + 2.6, yy - 1.3, G[i], ha="center", va="center", fontsize=9.5, fontweight="bold", color=COL[G[i]])
        ax.text(x + 3.9, yy - 1.3, "–", ha="center", va="center", fontsize=9.5, color=INK)
        ax.text(x + 5.2, yy - 1.3, G[j], ha="center", va="center", fontsize=9.5, fontweight="bold", color=COL[G[j]])
        ax.text(x + 9.2, yy - 1.3, f"{S[i, j]:+.2f}", ha="center", va="center", fontsize=9.3, color=INK)

ax.plot([2, 173], [-1.0, -1.0], color=LIGHT, lw=1.5)
ax.text(2, -4.5, "C  Read-out: from P⁹ to one score per pair", fontsize=13, fontweight="bold", color=INK, va="center")
ax.text(2, -8.4, "Each row of log P⁹ is turned into z scores (how high is this entry for this gene?), then the two directions are added: (z_ij + z_ji) / √2."
        "\nSymmetrised-log averages log P⁹_ij and log P⁹_ji first.  Negative values are kept.", fontsize=9, color=INK, va="center")
ax.text(40, -12.6, "Route 1: sign-kept read-out  (unit-width co-primary)", fontsize=10, fontweight="bold", color="#a15c00", va="center")
ax.text(108, -12.6, "Route 2: symmetrised-log read-out  (shown on the same P⁹)", fontsize=10, fontweight="bold", color="#a15c00", va="center")
ax.plot([103.5, 103.5], [-12, -54], color="#c5c9d0", lw=1, ls="--")

RO = {}
for k, (net, key, edges) in enumerate([(NETS[0], "chain", {(0, 1), (1, 2)}), (NETS[1], "conv", {(0, 2), (1, 2)})]):
    y = -22.0 - k * 21.0
    P9 = res[key]["P9"]; r = readouts(P9); RO[key] = r
    ax.text(2, y - 3.0, ["A  Chain", "B  Convergent"][k], fontsize=11, fontweight="bold", color=INK, va="center")
    ax.text(2, y - 6.4, ["true wiring: a–b, b–c", "true wiring: a–c, b–c"][k], fontsize=8.8, color=GREY, va="center")
    matrix(23, y, P9, "P⁹", ".3f", tint=False)
    matrix(45, y, r["Z"], "row z of log P⁹", "+.2f")
    chips(64.5, y, r["S"], edges, "pair score")
    matrix(114, y, r["a"], "mean log, both ways", ".2f", tint=False)
    matrix(136, y, r["Zs"], "row z of that", "+.2f")
    chips(157, y, r["Ss"], edges, "pair score")
    for x_from, x_to in [(37.4, 42.2), (59.4, 63.6), (128.4, 133.2), (150.4, 156)]:
        arrow((x_from, y - 5.0), (x_to, y - 5.0), color=GREY, lw=1.2)
    arrow((80, y - 5.0), (80, y - 5.0), color="white", lw=0)
ax.text(2, -56.5, "Bold outline = a true edge of the toy. In both toys both routes score the two true edges +0.50 and the missing edge −1.00.\n"
        "Caveat: with three genes a row has only two other entries, so its z can only be +0.71, −0.71 or 0 (an exact tie, set to 0 here);\nthe toy shows the mechanics, not how strong a score gets.",
        fontsize=8.8, color="#a15c00", va="center", style="italic")

ax.plot([2, 173], [50.0, 50.0], color=LIGHT, lw=1.5)
ax.text(2, -64.5, "Toy numbers: z values are illustrative; the softmax and the ½ stay probability are the method's own rules. "
        "In real data each gene has up to 50 positive partners, and the registered 'local' variant\nsets each gene's attention width so it listens to about 10 effective partners; "
        "with only two candidates per gene that rule is undefined, so the trees and panel C use τ = 1.",
        fontsize=8.3, color=GREY, va="bottom", linespacing=1.35)
fig.savefig(OUT + ".png", dpi=150, bbox_inches="tight", facecolor="white")
fig.savefig(OUT + ".pdf", bbox_inches="tight", facecolor="white")

# verification of the numbers shown
with open(OUT + "_P9.txt", "w") as f:
    for name, r in res.items():
        np.savetxt(f, r["P9"], fmt="%.17g")
with open(OUT + "_verification.txt", "w") as f:
    for lab, w, eff, P9r in TEMP_ROWS:
        f.write(f"tau={lab}: a attention to b,c = {np.round(w,4)}; effective partners {eff:.3f}; P^9 row a {np.round(P9r,4)}\n")
    f.write("\n")
    for name, r in RO.items():
        f.write(f"{name} read-out\nsign-kept pair scores ab, ac, bc: {[round(float(r['S'][q]), 4) for q in PAIRS]}\nsymmetrised-log pair scores ab, ac, bc: {[round(float(r['Ss'][q]), 4) for q in PAIRS]}\n\n")
    for name, r in res.items():
        f.write(f"{name}\nA=\n{np.round(r['A'],4)}\nP row a: {np.round(r['P'][0],4)}\n")
        f.write(f"P^2 row a: {np.round(r['P2'][0],4)}  (sum {r['P2'][0].sum():.6f})\n")
        f.write(f"P^9 row a: {np.round(r['P9'][0],4)}  (sum {r['P9'][0].sum():.6f})\n\n")
        # brute-force tree sum for t=2
        P = r["P"]; s = np.zeros(3)
        for k in range(3):
            for m in range(3): s[m] += P[0, k] * P[k, m]
        f.write(f"tree sum t=2: {np.round(s,4)}  max diff vs P^2: {np.abs(s - r['P2'][0]).max():.2e}\n\n")
print(open(OUT + "_verification.txt").read())
