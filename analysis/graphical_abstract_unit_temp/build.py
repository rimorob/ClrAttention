#!/usr/bin/env python3
"""Build the two-page graphical abstract (unit temperature). Run from the repository root after toy_compute.R:
     nice -n 19 Rscript analysis/graphical_abstract_unit_temp/toy_compute.R
     nice -n 19 python3 analysis/graphical_abstract_unit_temp/build.py
Writes docs/whitepapers/figures/graphical_abstract_unit_temperature.pdf (2 pages) and ..._p1.png / ..._p2.png (300 dpi)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from matplotlib.backends.backend_pdf import PdfPages
import page1, page2
OUT = "docs/whitepapers/figures/graphical_abstract_unit_temperature"
f1, f2 = page1.build(), page2.build()
f1.savefig(OUT + "_p1.png", dpi=300); f2.savefig(OUT + "_p2.png", dpi=300)
with PdfPages(OUT + ".pdf") as pdf: pdf.savefig(f1); pdf.savefig(f2)
print("wrote", OUT)
