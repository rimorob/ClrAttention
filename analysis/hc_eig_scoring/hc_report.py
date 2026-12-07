#!/usr/bin/env python
"""Assemble the tables of the hc_eig_scoring study from results/hc_eig_scoring/*.csv into report_tables.md (descriptive; no test).
Run from the repo root:  ~/venvs/scfm/bin/python analysis/hc_eig_scoring/hc_report.py"""
import pandas as pd, numpy as np, io
R = "results/hc_eig_scoring/"
ARMS = ["LOCAL", "V2", "FLAT50", "HCU", "HCL", "EIG"]
DS = ["m3d", "ecomac"]
out = io.StringIO()
def p(s=""): out.write(s + "\n")
def md(df, fmt="{:.3f}"):
    df = df.copy()
    for c in df.columns:
        if df[c].dtype.kind == "f": df[c] = df[c].map(lambda x: "" if pd.isna(x) else fmt.format(x))
    p("| " + " | ".join(map(str, df.columns)) + " |"); p("|" + "---|" * len(df.columns))
    for _, r in df.iterrows(): p("| " + " | ".join(map(str, r.values)) + " |")
    p()
cells = pd.concat([pd.read_csv(R + f"cells_{d}.csv") for d in DS]); cells = cells[cells.scope == "raw"]
def met(truth, metric):
    x = cells[(cells.truth == truth) & (cells.metric == metric)].pivot(index="dataset", columns="arm", values="value")[ARMS]
    return x.reset_index()
MET = {}
p("# hc_eig_scoring: report tables (descriptive; EXPLORATORY; E. coli M3D and EcoMAC, spent truths)\n")
p("Units: AUPR/base = average precision divided by the positive rate (1 = chance). Pooled co-membership: same-operon pairs dropped. TF-to-gene edge: undirected, known regulator x every other gene. Arms: LOCAL registered per-gene softmax (10 effective partners); V2 one global temperature; FLAT50 uniform over top-50 positive candidates; HCU uniform over top min(k*,50) higher-criticism partners; HCL same sets weighted 1 - lfdr; EIG LOCAL rule plus eigengene nodes.\n")
for title, truth, metric in [("Pooled co-membership AUPR/base, SC truth", "SC", "pooled_aupr_over_base"), ("Pooled co-membership AUPR/base, all-evidence truth", "all", "pooled_aupr_over_base"),
                             ("Pooled co-membership AUPR/base, complexes truth", "complexes", "pooled_aupr_over_base"), ("TF-to-gene edge AUPR/base, SC truth", "SC", "tf_aupr_ratio"),
                             ("TF-to-gene edge AUPR/base, all-evidence truth", "all", "tf_aupr_ratio"), ("Per-TF median AUROC, SC truth", "SC", "tf_auroc_median"), ("Per-TF median AUROC, all-evidence truth", "all", "tf_auroc_median")]:
    p(f"## {title}"); x = met(truth, metric); MET[(truth, metric)] = x.set_index("dataset"); md(x)
# effective partners
p("## Effective partners per gene (exp of the entropy of the partner weights of the gene's attention row, self weight excluded; genes with no partner (abstaining or self-attending) excluded and counted)")
ef = pd.concat([pd.read_csv(R + f"effective_partners_{d}.csv") for d in DS]); md(ef[["dataset", "arm", "n_genes_with_partners", "n_self_only", "mean", "median", "q10", "q90"]], "{:.2f}")
# eigengene screen
p("## Eigengene screen (40 eigengenes; drop if single-gene R2 >= 0.8 or 3-gene R2 >= 0.9 on the recomputed matched eigengene)")
for d in DS:
    e = pd.read_csv(R + f"eig_screen_{d}.csv"); dr = e[e.dropped]
    p(f"- {d}: {len(dr)} of 40 dropped; " + ("; ".join(f"eigengene {int(r.eigengene)} (best gene {r.gene1}, R2 1/3 genes recomputed {r.R2_1_recomputed:.3f}/{r.R2_3_recomputed:.3f})" for _, r in dr.iterrows()) if len(dr) else "none") + f"; max recomputed R2 among kept: single {e[~e.dropped].R2_1_recomputed.max():.3f}, three {e[~e.dropped].R2_3_recomputed.max():.3f}; min match correlation {min(e.match_corr_1.min(), e.match_corr_3.min()):.3f}")
p("(full 40-row tables: eig_screen_<ds>.csv)\n")
# per-regulon
p("## Per-regulon AP (SC regulons, size = member genes; paired ratio = AP of the arm / AP of LOCAL on the same regulon; wins = ratio above 1)")
for lv in ["SC", "all"]:
    pr = pd.concat([pd.read_csv(R + f"regulon_paired_vs_LOCAL_{d}.csv") for d in DS]); pr = pr[pr.level == lv]
    p(f"### evidence level {lv}")
    for d in DS:
        x = pr[pr.dataset == d]; t = x.pivot(index="size_bin", columns="arm", values="median_ratio_vs_LOCAL")
        w = x.pivot(index="size_bin", columns="arm", values="wins").astype(int).astype(str) + "/" + x.pivot(index="size_bin", columns="arm", values="losses").astype(int).astype(str)
        n = x[x.arm == "V2"].set_index("size_bin").n_regulons
        order = ["5-9", "10-29", "30-99", "100+", "30 or more", "all"]; cols = [a for a in ARMS if a != "LOCAL"]
        tt = t.loc[order, cols].copy(); tt.insert(0, "n_regulons", n.loc[order].values)
        for a in cols: tt[a] = [f"{t.loc[b, a]:.3f} ({w.loc[b, a]})" for b in order]
        p(f"{d}: median paired ratio vs LOCAL (wins/losses)"); md(tt.reset_index())
# FliZ
p("## FliZ (b1921) share of the top 100 TF-edge pairs, and number of distinct TFs in the top 100")
fz = pd.concat([pd.read_csv(R + f"tf_fliz_share_{d}.csv") for d in DS])
t = fz.pivot_table(index=["dataset", "truth"], columns="arm", values="fliz_share_top100")[ARMS]; md(t.reset_index(), "{:.2f}")
t = fz.pivot_table(index=["dataset", "truth"], columns="arm", values="n_distinct_tfs_top100")[ARMS]; md(t.reset_index(), "{:.0f}")
ra = pd.concat([pd.read_csv(R + f"regulon_ap_long_{d}.csv").assign(dataset=d) for d in DS]); fr = ra[ra.regulon == "TF:FliZ"]
p("FliZ regulon AP/base (own regulon rows):"); md(fr.pivot_table(index=["dataset", "level"], columns="arm", values="ap_over_base")[ARMS].reset_index())
# TF influence
p("## TF influence (all TFs treated alike). Leave-one-TF-out distribution of TF-to-gene AUPR/base (min / median / max over TFs removed)")
lo = pd.concat([pd.read_csv(R + f"tf_loto_{d}.csv") for d in DS]); lo["loto"] = lo.apply(lambda r: f"{r.loto_min:.2f} / {r.loto_median:.2f} / {r.loto_max:.2f}", axis=1)
md(lo.pivot_table(index=["dataset", "truth"], columns="arm", values="loto", aggfunc="first")[ARMS].reset_index())
p("Arm / LOCAL ratio: full data, and leave-one-TF-out range (min..max); TF-block bootstrap (1000 resamples, seed 1) median and share of resamples with ratio above 1")
lr = pd.concat([pd.read_csv(R + f"tf_loto_ratio_{d}.csv") for d in DS]); bs = pd.concat([pd.read_csv(R + f"tf_bootstrap_{d}.csv") for d in DS])
m = lr.merge(bs, on=["dataset", "truth", "arm"]); m["loto_range"] = m.apply(lambda r: f"{r.ratio_loto_min:.2f}..{r.ratio_loto_max:.2f}", axis=1)
md(m[["dataset", "truth", "arm", "ratio_full", "loto_range", "ratio_boot_median", "share_ratio_gt_1"]])
p("Per-TF paired AP against LOCAL (TFs with at least 5 targets): median AP ratio, wins/losses")
pt = pd.concat([pd.read_csv(R + f"tf_per_tf_paired_{d}.csv") for d in DS]); pt["x"] = pt.apply(lambda r: f"{r.median_ap_ratio_vs_LOCAL:.2f} ({r.wins}/{r.losses})", axis=1)
md(pt.pivot_table(index=["dataset", "truth"], columns="arm", values="x", aggfunc="first")[[a for a in ARMS if a != "LOCAL"]].reset_index())
p("## TF-to-gene AUPR/base by tertile of the TF row's V2 effective partners (tertile 1 = fewest)")
te = pd.concat([pd.read_csv(R + f"tf_tertiles_{d}.csv") for d in DS])
for tr in ["SC", "all"]:
    x = te[te.truth == tr]; t = x.pivot_table(index=["dataset", "tertile"], columns="arm", values="aupr_over_base")[ARMS].reset_index()
    cut = x[x.arm == "LOCAL"].set_index(["dataset", "tertile"]); t.insert(2, "V2_eff_range", [f"{cut.loc[(a, b), 'v2_eff_lo']:.1f}-{cut.loc[(a, b), 'v2_eff_hi']:.1f}" for a, b in zip(t.dataset, t.tertile)])
    p(f"truth {tr}"); md(t)
p("## Pooled co-membership AUPR/base split by whether the pair involves a TF (any known regulator)")
ps = pd.concat([pd.read_csv(R + f"pooled_split_tf_{d}.csv") for d in DS])
md(ps.pivot_table(index=["dataset", "truth", "group"], columns="arm", values="aupr_over_base")[ARMS].reset_index())

# ---- predictions
p("## Predictions (stated in the plan before any number)")
def g(truth, metric, d, a): return MET[(truth, metric)].loc[d, a]
res = {}
# 1
rows = []
for (tr, mt) in [("SC", "pooled_aupr_over_base"), ("all", "pooled_aupr_over_base"), ("complexes", "pooled_aupr_over_base"), ("SC", "tf_aupr_ratio"), ("all", "tf_aupr_ratio")]:
    for d in DS: rows.append((tr, mt, d, g(tr, mt, d, "HCU") / g(tr, mt, d, "FLAT50") - 1))
mx = max(abs(r[3]) for r in rows); res[1] = (mx <= 0.10, f"max |HCU/FLAT50 - 1| = {mx:.3f} over pooled (SC, all, complexes) and TF-edge (SC, all) on both datasets; TF-edge " + ", ".join(f"{r[2]} {r[0]} {r[3]:+.3f}" for r in rows if r[1] == 'tf_aupr_ratio'))
# 2
rows = []
for (tr, mt) in [("SC", "pooled_aupr_over_base"), ("all", "pooled_aupr_over_base"), ("complexes", "pooled_aupr_over_base"), ("SC", "tf_aupr_ratio"), ("all", "tf_aupr_ratio")]:
    for d in DS: rows.append((tr, mt, d, g(tr, mt, d, "HCL") / g(tr, mt, d, "HCU") - 1))
mx = max(abs(r[3]) for r in rows); res[2] = (mx <= 0.05, f"max |HCL/HCU - 1| = {mx:.3f}; TF-edge " + ", ".join(f"{r[2]} {r[0]} {r[3]:+.3f}" for r in rows if r[1] == 'tf_aupr_ratio'))
# 3
fzm = fz[(fz.dataset == "m3d")].pivot_table(index="truth", columns="arm", values="fliz_share_top100")
cutok = all(fzm.loc["SC", a] < 0.30 for a in ["FLAT50", "HCU", "HCL"])
raise_ok = all(g(tr, "tf_aupr_ratio", d, a) > g(tr, "tf_aupr_ratio", d, "LOCAL") for tr in ["SC", "all"] for d in DS for a in ["FLAT50", "HCU", "HCL"])
res[3] = (cutok and raise_ok, "FliZ share top-100 on M3D (SC truth): LOCAL %.2f, FLAT50 %.2f, HCU %.2f, HCL %.2f; TF-edge SC AUPR/base vs LOCAL: M3D %.2f -> FLAT50 %.2f, HCU %.2f, HCL %.2f; EcoMAC %.2f -> %.2f, %.2f, %.2f. Share cut below 0.30: %s; TF AUPR raised over LOCAL on both compendia (SC and all truths): %s" % (
    fzm.loc["SC", "LOCAL"], fzm.loc["SC", "FLAT50"], fzm.loc["SC", "HCU"], fzm.loc["SC", "HCL"], g("SC", "tf_aupr_ratio", "m3d", "LOCAL"), g("SC", "tf_aupr_ratio", "m3d", "FLAT50"), g("SC", "tf_aupr_ratio", "m3d", "HCU"), g("SC", "tf_aupr_ratio", "m3d", "HCL"),
    g("SC", "tf_aupr_ratio", "ecomac", "LOCAL"), g("SC", "tf_aupr_ratio", "ecomac", "FLAT50"), g("SC", "tf_aupr_ratio", "ecomac", "HCU"), g("SC", "tf_aupr_ratio", "ecomac", "HCL"), cutok, raise_ok))
# 4
rr = [(tr, d, g(tr, "pooled_aupr_over_base", d, "FLAT50") / g(tr, "pooled_aupr_over_base", d, "LOCAL")) for tr in ["SC", "all", "complexes"] for d in DS]
res[4] = (min(r[2] for r in rr) >= 0.9, "FLAT50/LOCAL pooled: " + ", ".join(f"{d} {tr} {x:.3f}" for tr, d, x in rr))
# 5
pr = pd.concat([pd.read_csv(R + f"regulon_paired_vs_LOCAL_{d}.csv") for d in DS]); pr = pr[(pr.arm == "FLAT50")]
s = []; ok5 = True
for lv in ["SC", "all"]:
    for d in DS:
        a = pr[(pr.level == lv) & (pr.dataset == d)].set_index("size_bin")
        small, big = a.loc["5-9", "median_ratio_vs_LOCAL"], a.loc["30 or more", "median_ratio_vs_LOCAL"]; ok5 &= (small < 1) and (big >= 1)
        s.append(f"{d} {lv}: 5-9 genes {small:.3f} (n={int(a.loc['5-9','n_regulons'])}), 30+ genes {big:.3f} (n={int(a.loc['30 or more','n_regulons'])})")
res[5] = (ok5, "FLAT50 vs LOCAL median paired ratio; " + "; ".join(s))
# 6
nd = {d: int(pd.read_csv(R + f"eig_screen_{d}.csv").dropped.sum()) for d in DS}
ee = [(tr, d, g(tr, "pooled_aupr_over_base", d, "EIG") / g(tr, "pooled_aupr_over_base", d, "LOCAL")) for tr in ["SC", "all", "complexes"] for d in DS]
res[6] = (max(nd.values()) <= 3 and all(abs(x - 1) <= 0.05 for *_, x in ee), f"eigengenes dropped M3D {nd['m3d']}, EcoMAC {nd['ecomac']}; EIG/LOCAL pooled: " + ", ".join(f"{d} {tr} {x:.3f}" for tr, d, x in ee))
for k in range(1, 7): p(f"{k}. {'HELD' if res[k][0] else 'FAILED'}: {res[k][1]}")
p()
# carry rule
p("## Carry rule (section 6, read not tuned): arm >= 0.95 x better of LOCAL and V2 on pooled and on TF-to-gene AUPR/base on both compendia, and beats FLAT50 on at least one of the two on both")
for tr in ["SC", "all"]:
    for a in ["HCU", "HCL", "EIG"]:
        ok = True; det = []
        for d in DS:
            c = []
            for mt in ["pooled_aupr_over_base", "tf_aupr_ratio"]:
                best = max(g(tr, mt, d, "LOCAL"), g(tr, mt, d, "V2")); v = g(tr, mt, d, a); c.append((v / best >= 0.95, v > g(tr, mt, d, "FLAT50"), v / best))
            ok &= all(x[0] for x in c) and any(x[1] for x in c); det.append(f"{d} pooled {c[0][2]:.2f}x / TF {c[1][2]:.2f}x of best(LOCAL, V2)")
        p(f"- truth {tr}, {a}: {'PASSES' if ok else 'does not pass'} ({'; '.join(det)})")
open(R + "report_tables.md", "w").write(out.getvalue()); print(out.getvalue()[-5000:])
