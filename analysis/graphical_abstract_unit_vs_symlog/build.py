#!/usr/bin/env python3
"""Build the two-page graphical abstract (unit temperature versus symmetrised-log). Run from the repository root:
     nice -n 19 Rscript analysis/graphical_abstract_unit_vs_symlog/toy_compute.R
     nice -n 19 python3 analysis/graphical_abstract_unit_vs_symlog/facts_check.py
     nice -n 19 python3 analysis/graphical_abstract_unit_vs_symlog/build.py
Reads the real-data numbers from results/ (see data.py); if results/symlog_unit_cell/points.csv exists, the fourth combination is drawn with real numbers, otherwise as a marked placeholder.
Writes docs/whitepapers/figures/graphical_abstract_unit_vs_symlog.pdf (2 pages, same width) and _p1.png / _p2.png (300 dpi)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt
import page1, page2
OUT = "docs/whitepapers/figures/graphical_abstract_unit_vs_symlog"
f1, b1 = page1.build(); f2, b2 = page2.build(); plt.close("all")
H1, H2 = round(b1 + 0.2, 2), round(b2 + 0.2, 2)          # same width; each page is as tall as its content
f1, _ = page1.build(H1); f2, _ = page2.build(H2)
print("page heights", H1, H2)
f1.savefig(OUT + "_p1.png", dpi=300); f2.savefig(OUT + "_p2.png", dpi=300)
with PdfPages(OUT + ".pdf") as pdf: pdf.savefig(f1); pdf.savefig(f2)
print("wrote", OUT)
