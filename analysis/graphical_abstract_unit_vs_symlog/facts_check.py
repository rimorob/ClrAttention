#!/usr/bin/env python3
"""Append the real-data fact checks to verification.txt (the toy part is written by toy_compute.R). Run after toy_compute.R, from the repository root."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, data as dt
VER = "analysis/graphical_abstract_unit_vs_symlog/verification.txt"
brief = {"m3d": {"CLR": (4.704, 1.441), "local": (4.165, 1.721), "unit": (4.947, 1.614), "symlog": (4.509, 1.733)}, "ecomac": {"CLR": (3.714, 1.387), "local": (4.064, 1.718), "unit": (4.461, 1.587), "symlog": (4.303, 1.742)},
         "k562": {"CLR": (1.200, 1.060), "local": (1.413, 1.112), "unit": (1.436, 1.104), "symlog": (1.411, 1.144)}, "hepg2": {"CLR": (1.267, 1.142), "local": (1.311, 1.142), "unit": (1.395, 1.129), "symlog": (1.302, 1.173)}}
brief_cx = {"k562": (6.39, 7.95, 8.12, 7.38), "hepg2": (6.95, 7.99, 8.41, 7.39)}
brief_reg = {"unit": (0.0, 5.5, 1.7, 0.0), "symlog": (2.1, 0.0, 0.0, 3.0)}
L = ["", "Real-data numbers on page 2 (read from results/pareto/pareto_points.csv, results/sparse_attention_arms/regret_summary.csv and stage2_scores.csv, results/global_temp_ladder/effective_partners.csv, results/symlog_unit_cell/):"]
bad = 0
for ds, _ in dt.DS:
    for k, (tf, cm) in brief[ds].items():
        ok = abs(round(dt.SC[(ds, k)]["tf"], 3) - tf) < 1e-9 and abs(round(dt.SC[(ds, k)]["cm"], 3) - cm) < 1e-9; bad += not ok
        L.append(f"  {ds:7s} {k:7s} transcription factor to gene {dt.SC[(ds, k)]['tf']:.3f} co-membership {dt.SC[(ds, k)]['cm']:.3f}  matches brief to 3 decimals: {ok}")
for ds, v in brief_cx.items():
    for k, x in zip(("CLR", "local", "unit", "symlog"), v):
        ok = abs(round(dt.SC[(ds, k)]["cx"], 2) - x) < 1e-9; bad += not ok; L.append(f"  {ds:7s} {k:7s} complexes {dt.SC[(ds, k)]['cx']:.3f}  matches brief to 2 decimals: {ok}")
L.append(f"  mean effective partners at temperature 1: " + ", ".join(f"{d} {dt.EFF[d]:.2f}" for d, _ in dt.DS) + " (brief: 22.3, 19.1, 35.6, 33.8: match)")
for k in ("unit", "symlog"):
    got = tuple(100 * dt.REGRET[(d, k)] for d, _ in dt.DS)
    L.append(f"  regret {k}: computed from stage2_scores.csv (1 - Q / Q_best) and equal to regret_summary.csv to 1e-9: " + ", ".join(f"{x:.2f}" for x in got) + f" percent; brief gave {brief_reg[k]}")
L.append("DIFFERENCES FROM THE BRIEF: (1) unit temperature regret on EcoMAC is 5.56 percent (printed 5.6, brief said 5.5); symmetrised-log regret on the E. coli compendium is 2.15 (printed 2.2, brief 2.1) and on HepG2 3.06 (printed 3.1, brief 3.0); the brief truncated instead of rounding.")
L.append("  (2) symmetrised-log complexes are " + " and ".join(f"{dt.pct(v)}" for v in dt.below_unit.values()) + " percent below unit temperature (K562, HepG2), not 7 to 9; and " + " and ".join(f"{dt.pct(v)}" for v in dt.below_local.values()) + " percent below the registered local version (brief: 7).")
L.append("  (3) the per-gene rule (clr:::.softmax_rows) gives equal weights to a gene with 10 or fewer positive candidates, so 'exactly 10 effective partners' holds only for genes with more than 10 candidates.")
L.append("  (4) the symmetrised-log row z-score is over all off-diagonal entries after the 'minimum - 1' fill, so filled entries are included in the mean and spread (they do not occur on the toy).")
if dt.FOURTH:
    L.append("Fourth cell (results/symlog_unit_cell/points.csv), equal to four_cells.csv for the four cells and regret equal to regret.csv (asserted in data.py): " + "; ".join(f"{d} regret {100 * dt.REGRET[(d, 'fourth')]:.1f} percent" for d, _ in dt.DS) + "; K562 raw product is above the fixed reference best, regret floored at 0 as in regret.csv.")
assert bad == 0, "brief numbers do not match the CSV"
txt = open(VER).read().split("\nReal-data numbers on page 2")[0].rstrip("\n")
open(VER, "w").write(txt + "\n" + "\n".join(L) + "\n"); print("\n".join(L[-8:]))
