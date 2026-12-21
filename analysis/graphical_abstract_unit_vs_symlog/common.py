"""Shared helpers for the two-page graphical abstract (unit temperature versus symmetrised-log); copied from analysis/graphical_abstract_unit_temp/common.py and extended: page geometry in inches, colour key, text wrapping that measures the real rendered width."""
import textwrap
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

W, H = 11.0, 8.5                      # landscape letter, inches
MARGIN = 0.3
plt.rcParams.update({"font.family": "Liberation Sans", "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic",
                     "mathtext.bf": "Liberation Sans:bold", "mathtext.default": "regular", "pdf.fonttype": 42, "axes.linewidth": 0.5})

# colour key of analysis/plot_theme.R (blue = mutual information, orange = CLR, violet = softmax, magenta = walk, aqua = this work's final score, grey = neutral)
PAL = dict(blue="#2a78d6", orange="#eb6834", aqua="#1baf7a", yellow="#eda100", magenta="#e87ba4", violet="#6250d6", red="#e34948")
INK = dict(primary="#0b0b0b", secondary="#52514e", muted="#8a8984", grid="#e7e6e2", surface="#fcfcfb")
def ramp(dark, mid):  # white -> mid -> dark, monotone in luminance (survives greyscale)
    return LinearSegmentedColormap.from_list("r", ["#fcfcfb", mid, dark])
CM = dict(mi=LinearSegmentedColormap.from_list("mi", ["#fcfcfb", "#cde2fb", "#6da7ec", "#256abf", "#0d366b"]),
          clr=ramp("#6e2509", PAL["orange"]), att=ramp("#2c2380", PAL["violet"]), walk=ramp("#7a1f4a", PAL["magenta"]), fin=ramp("#0b4f37", PAL["aqua"]),
          expr=LinearSegmentedColormap.from_list("ex", ["#222222", "#8a8984", "#f2f2f0"]))

# identity of the two candidates (markers and lane lines only; component colours above keep their meaning from the earlier graphical abstract)
UNIT = PAL["aqua"]; SYMLOG = "#8c5a2b"; LOCAL = PAL["violet"]; CLRC = PAL["orange"]; GREY = "#6b6a66"

def set_height(h):
    global H
    H = h

def new_page(h=None):
    global H
    if h is not None: H = h
    fig = plt.figure(figsize=(W, H), dpi=100); fig.patch.set_facecolor("white")
    ov = fig.add_axes([0, 0, 1, 1]); ov.set_xlim(0, W); ov.set_ylim(H, 0); ov.axis("off")   # overlay in inches, y downward
    return fig, ov

def ax_in(fig, x, y, w, h, **kw):
    """axes with its top-left corner at (x, y) inches from the top-left of the page"""
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H], **kw)

def _width(fig, ov, s, fs, weight="normal", style="normal"):
    t = ov.text(0, 0, s, fontsize=fs, fontweight=weight, fontstyle=style)
    bb = t.get_window_extent(fig.canvas.get_renderer()); t.remove(); return bb.width / fig.dpi

def wrap(fig, ov, text, w_in, fs, weight="normal", style="normal"):
    lines, cur = [], ""
    for word in text.split():
        trial = (cur + " " + word).strip()
        if cur and _width(fig, ov, trial, fs, weight, style) > w_in: lines.append(cur); cur = word
        else: cur = trial
    if cur: lines.append(cur)
    return lines

def lead_para(fig, ov, x, y, w, term, text, fs=7, lh=1.22, color=INK["primary"], dry=False):
    """bold lead-in term followed by wrapped text, top-left at (x, y); returns the y below it"""
    tw = _width(fig, ov, term + " ", fs, "bold"); lines, cur, first = [], "", True
    for wd in text.split():
        trial = (cur + " " + wd).strip(); lim = w - (tw if first else 0)
        if cur and _width(fig, ov, trial, fs) > lim: lines.append(cur); cur = wd; first = False
        else: cur = trial
    lines.append(cur); step = fs * lh / 72
    if not dry:
        ov.text(x, y, term, fontsize=fs, fontweight="bold", va="top", color=color)
        for k, ln in enumerate(lines): ov.text(x + (tw if k == 0 else 0), y + k * step, ln, fontsize=fs, va="top", color=color)
    return y + len(lines) * step

def para(fig, ov, x, y, w, text, fs=7, color=INK["primary"], weight="normal", style="normal", lh=1.28, ha="left"):
    """wrapped paragraph, top-left at (x, y) inches; returns the y below it"""
    lines = wrap(fig, ov, text, w, fs, weight, style); step = fs * lh / 72
    for k, ln in enumerate(lines):
        ov.text(x if ha == "left" else x + w / 2, y + k * step, ln, fontsize=fs, color=color, fontweight=weight, fontstyle=style, ha=ha, va="top")
    return y + len(lines) * step

def panel_letter(ov, x, y, letter, title, w, fs=8.5):
    ov.text(x, y, letter, fontsize=11, fontweight="bold", va="top", ha="left", color=INK["primary"])
    para_fig = None
    return letter

def card(ov, x, y, w, h, fc="#f4f3f0", ec="#cfcdc8", lw=0.6, r=0.05):
    from matplotlib.patches import FancyBboxPatch
    ov.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw, zorder=0))

def clean(ax, keep=()):
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_visible(s in keep)
