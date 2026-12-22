"""Arabidopsis DAP-seq truth: count every candidate peak-to-gene rule (truth structure only).

Criteria and grid were fixed in docs/plans/arabidopsis_truth_rule.md, section 1, before this ran.
No expression value and no method output is read here. B. subtilis is not touched.

Usage: python3 -I at_truth_grid.py <data/arabidopsis> <results/arabidopsis_truth>
"""
import gzip, os, re, sys, glob, itertools
import numpy as np
import pandas as pd

DATA, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
DAP = os.path.join(DATA, "dapseq_raw", "dap_data_v4")

# ---------------- genes: protein-coding transcription starts (Ensembl Plants TAIR10 assembly, Araport11 models) ----------------
rows = []
with gzip.open(os.path.join(DATA, "annotation_raw", "Arabidopsis_thaliana.TAIR10.63.gff3.gz"), "rt") as fh:
    for ln in fh:
        if ln.startswith("#"):
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "gene" or f[0] not in "12345" or "biotype=protein_coding" not in f[8]:
            continue
        gid = re.search(r"gene_id=([^;]+)", f[8]).group(1).upper()
        tss = int(f[3]) if f[6] == "+" else int(f[4])
        rows.append((f[0], gid, tss, 1 if f[6] == "+" else -1))
genes = pd.DataFrame(rows, columns=["chr", "gene", "tss", "strand"]).sort_values(["chr", "tss"]).reset_index(drop=True)

# ---------------- ATH1 probe sets: genes measured by at least one probe set that maps to exactly one gene ----------------
gpl = []
with open(os.path.join(DATA, "annotation_raw", "GPL198_platform.txt")) as fh:
    inside = False
    for ln in fh:
        if ln.startswith("!platform_table_begin"):
            inside = True; hdr = None; continue
        if ln.startswith("!platform_table_end"):
            break
        if inside:
            f = ln.rstrip("\n").split("\t")
            if hdr is None:
                hdr = f; ia = hdr.index("AGI"); continue
            gpl.append((f[0], f[ia] if ia < len(f) else ""))
gpl = pd.DataFrame(gpl, columns=["probeset", "agi"])
gpl["n_agi"] = gpl.agi.apply(lambda s: 0 if s.strip() == "" else len(s.split("///")))
uniq = gpl[(gpl.n_agi == 1) & ~gpl.probeset.str.startswith("AFFX")].copy()
uniq["agi"] = uniq.agi.str.strip().str.upper()
ps_per_gene = uniq.groupby("agi").size()
measured = set(uniq.agi)
pd.DataFrame([
    ("probe sets on ATH1 (GPL198)", len(gpl)),
    ("control probe sets (AFFX)", int(gpl.probeset.str.startswith("AFFX").sum())),
    ("probe sets with no gene", int(((gpl.n_agi == 0) & ~gpl.probeset.str.startswith("AFFX")).sum())),
    ("probe sets mapping to more than one gene (dropped)", int((gpl.n_agi > 1).sum())),
    ("probe sets mapping to exactly one gene", len(uniq)),
    ("genes measured (at least one unique probe set)", len(measured)),
    ("genes with two or more unique probe sets", int((ps_per_gene > 1).sum())),
    ("measured genes that are nuclear protein-coding in the annotation", len(measured & set(genes.gene))),
], columns=["item", "count"]).to_csv(os.path.join(OUT, "ath1_probeset_mapping.csv"), index=False)

# ---------------- experiments and the one-experiment-per-factor rule ----------------
exps = []
for d in sorted(glob.glob(os.path.join(DAP, "peaks", "*", "*"))):
    fam, name = d.split(os.sep)[-2], d.split(os.sep)[-1]
    pk = glob.glob(os.path.join(d, "chr1-5", "*.narrowPeak"))[0]
    gf = glob.glob(os.path.join(DAP, "genes", fam, name, "chr1-5", "*.txt"))[0]
    g = pd.read_csv(gf, sep="\t")
    agi = g["tf.at_id"].iloc[0].upper() if len(g) else None
    npk = sum(1 for _ in open(pk))
    exps.append(dict(family=fam.replace("_tnt", ""), experiment=name, agi=agi, amplified="colamp" in name,
                     n_peaks=npk, n_published_targets=len(g), peak_file=pk, gene_file=gf))
exps = pd.DataFrame(exps)
assert exps.agi.notna().all()
exps = exps.sort_values(["agi", "amplified", "n_peaks"], ascending=[True, True, False])
exps["chosen"] = ~exps.duplicated("agi")
exps.drop(columns=["peak_file", "gene_file"]).to_csv(os.path.join(OUT, "experiments.csv"), index=False)
chosen = exps[exps.chosen].reset_index(drop=True)
print("experiments", len(exps), "factors", len(chosen), "native chosen", int((~chosen.amplified).sum()))

# ---------------- peaks of the chosen experiments ----------------
P = []
for _, e in chosen.iterrows():
    p = pd.read_csv(e.peak_file, sep="\t", header=None, usecols=[0, 1, 6, 9], names=["chr", "start", "signal", "off"])
    p["chr"] = p.chr.str.replace("chr", "", regex=False)
    p["summit"] = p.start + p.off
    p = p.sort_values("signal", ascending=False).reset_index(drop=True)
    p["rank"] = np.arange(1, len(p) + 1)
    p["agi"] = e.agi
    P.append(p[["agi", "chr", "summit", "signal", "rank"]])
P = pd.concat(P, ignore_index=True)
P = P[P.chr.isin(list("12345"))].reset_index(drop=True)

# non-specific regions: number of factors with a summit within 200 bp (adjacent 200-bp bins)
P["bin"] = P.summit // 200
fb = P[["agi", "chr", "bin"]].drop_duplicates()
# factors near the summit: union over the summit's bin and its two neighbours
binmap = {}
for (c, b), g in fb.groupby(["chr", "bin"]).agi:
    binmap[(c, b)] = set(g)
ufac = np.array([len(binmap.get((c, b - 1), set()) | binmap.get((c, b), set()) | binmap.get((c, b + 1), set())) for c, b in zip(P.chr, P["bin"])])
P["n_factors_near"] = ufac
NF = len(chosen)
P["shared_frac"] = P.n_factors_near / NF
shared = pd.DataFrame([(t, float((P.shared_frac > t).mean()), int(((P.shared_frac > t) & (P["rank"] <= 1000)).sum()))
                       for t in (0.05, 0.10, 0.25, 0.50)], columns=["share_of_factors_above", "fraction_of_all_peaks", "peaks_among_top_1000"])
shared.to_csv(os.path.join(OUT, "nonspecific_regions.csv"), index=False)

# ---------------- peak -> gene under a window ----------------
G = {c: g.reset_index(drop=True) for c, g in genes.groupby("chr")}

def assign(pk, lo, hi, nearest):
    """Genes whose start lies such that (summit - tss) * strand is in [lo, hi]."""
    out = []
    for c, pp in pk.groupby("chr"):
        g = G[c]; t = g.tss.values; s = g.strand.values; names = g.gene.values
        a = np.searchsorted(t, pp.summit.values - max(abs(lo), abs(hi)) - 1)
        b = np.searchsorted(t, pp.summit.values + max(abs(lo), abs(hi)) + 1)
        for k, (sm, ag) in enumerate(zip(pp.summit.values, pp.agi.values)):
            idx = np.arange(a[k], b[k])
            if idx.size == 0:
                continue
            rel = (sm - t[idx]) * s[idx]
            ok = (rel >= lo) & (rel <= hi)
            if not ok.any():
                continue
            idx, rel = idx[ok], rel[ok]
            if nearest:
                j = np.argmin(np.abs(rel)); out.append((ag, names[idx[j]]))
            else:
                out.extend((ag, names[i]) for i in idx)
    return pd.DataFrame(out, columns=["regulator", "target"]).drop_duplicates()

def structure(E, label):
    """Project rules: measured regulators and targets, no self-edges, universe = regulators x known genes, unordered pairs."""
    E = E[E.regulator.isin(measured) & E.target.isin(measured) & (E.regulator != E.target)].drop_duplicates()
    regs = sorted(set(E.regulator)); R = len(regs)
    known = set(E.regulator) | set(E.target); Gk = len(known)
    und = set(tuple(sorted(x)) for x in zip(E.regulator, E.target))
    n_pairs = R * Gk - R - R * (R - 1) // 2
    tpr = E.groupby("regulator").size()
    reg_sizes = tpr.reindex(regs).values
    com = reg_sizes[(reg_sizes >= 5) & (reg_sizes <= 500)]
    fam = chosen.set_index("agi").family
    return dict(rule=label, regulators=R, known_genes=Gk, positives=len(und), pairs=n_pairs, base_rate=len(und) / n_pairs if n_pairs else np.nan,
                targets_median=float(np.median(reg_sizes)), targets_q25=float(np.percentile(reg_sizes, 25)), targets_q75=float(np.percentile(reg_sizes, 75)),
                regs_ge5=int((reg_sizes >= 5).sum()), regs_ge10=int((reg_sizes >= 10).sum()), regs_ge20=int((reg_sizes >= 20).sum()),
                comembership_groups=len(com), comembership_median_size=float(np.median(com)) if len(com) else np.nan,
                comembership_families=int(fam.reindex([r for r, n in zip(regs, reg_sizes) if 5 <= n <= 500]).nunique())), E

# published lists (reference row)
pub = []
for _, e in chosen.iterrows():
    g = pd.read_csv(e.gene_file, sep="\t"); pub.append(pd.DataFrame({"regulator": e.agi, "target": g["target.at_id"].str.upper()}))
pub = pd.concat(pub)

res = []; keep = {}
r, _ = structure(pub, "published target-gene lists"); r.update(peaks="published", window="published", assignment="published", nonspecific_removed=False); res.append(r)
for K, (lo, hi, wname), nearest, filt in itertools.product([500, 1000, 2000, None], [(-1000, 0, "-1000 to 0"), (-2000, 500, "-2000 to +500"), (-500, 100, "-500 to +100")], [False, True], [False, True]):
    pk = P if K is None else P[P["rank"] <= K]
    if filt:
        pk = pk[pk.shared_frac <= 0.25]
    lab = f"top {K if K else 'all'} | {wname} | {'nearest gene' if nearest else 'any gene'} | {'shared regions removed' if filt else 'none removed'}"
    E = assign(pk, lo, hi, nearest)
    r, Ef = structure(E, lab)
    r.update(peaks=K if K else "all", window=wname, assignment="nearest gene" if nearest else "any gene", nonspecific_removed=filt)
    res.append(r)
    if (K, lo, hi, nearest, filt) in [(1000, -1000, 0, False, False), (500, -1000, 0, True, False)]:
        keep[lab] = Ef
    print(lab, r["regulators"], round(r["base_rate"], 4), r["targets_median"], r["regs_ge10"], r["comembership_groups"], flush=True)
res = pd.DataFrame(res)
cols = ["rule", "peaks", "window", "assignment", "nonspecific_removed", "regulators", "known_genes", "positives", "pairs", "base_rate",
        "targets_median", "targets_q25", "targets_q75", "regs_ge5", "regs_ge10", "regs_ge20", "comembership_groups", "comembership_median_size", "comembership_families"]
res = res[cols]
res["meets_hard"] = (res.base_rate <= 0.10) & (res.regulators >= 50) & (res.comembership_groups >= 20)
res["meets_target"] = res.meets_hard & (res.regs_ge10 >= 100) & (res.base_rate >= 0.010) & (res.base_rate <= 0.053) & (res.targets_median <= 500)
res.to_csv(os.path.join(OUT, "candidate_rules.csv"), index=False)

# per-regulator targets and edge lists for the primary and sensitivity rules (small, for freeze hashing)
for lab, Ef in keep.items():
    tag = "primary_top1000_m1000to0_any" if "any gene" in lab else "sensitivity_top500_m1000to0_nearest"
    Ef.sort_values(["regulator", "target"]).to_csv(os.path.join(OUT, f"edges_{tag}.csv.gz"), index=False, compression="gzip")

# near-duplicate regulons under the primary rule (Jaccard at least 0.5): family redundancy, descriptive
Ef = keep[[k for k in keep if "any gene" in k][0]]
sets = {r: set(g) for r, g in Ef.groupby("regulator").target}
sz = {r: len(s) for r, s in sets.items()}
com = [r for r in sets if 5 <= sz[r] <= 500]
fam = chosen.set_index("agi").family
pairs = []
for a, b in itertools.combinations(com, 2):
    j = len(sets[a] & sets[b]) / len(sets[a] | sets[b])
    if j >= 0.5:
        pairs.append((a, b, j, fam[a] == fam[b]))
pd.DataFrame(pairs, columns=["regulator_a", "regulator_b", "jaccard", "same_family"]).to_csv(os.path.join(OUT, "primary_near_duplicate_regulons.csv"), index=False)

# summit distance to nearest start for the top 1000 peaks (structure)
pk = P[P["rank"] <= 1000]
d = []
for c, pp in pk.groupby("chr"):
    g = G[c]; t = g.tss.values; s = g.strand.values
    i = np.clip(np.searchsorted(t, pp.summit.values), 1, len(t) - 1)
    for k, sm in enumerate(pp.summit.values):
        cand = [i[k] - 1, i[k]]
        j = min(cand, key=lambda q: abs(sm - t[q])); d.append((sm - t[j]) * s[j])
d = np.array(d)
bins = [-np.inf, -5000, -2000, -1000, -500, 0, 100, 500, 1000, 2000, np.inf]
pd.DataFrame({"summit_minus_nearest_start_bp": pd.cut(d, bins).astype(str)}).value_counts().sort_index().rename("peaks").to_csv(os.path.join(OUT, "top1000_summit_distance.csv"))

ps = chosen.n_peaks.describe(percentiles=[.25, .5, .75])
pd.DataFrame({"statistic": ps.index, "peaks_per_chosen_experiment": ps.values}).to_csv(os.path.join(OUT, "peaks_per_factor.csv"), index=False)
print(res[["rule", "regulators", "base_rate", "targets_median", "regs_ge10", "comembership_groups", "meets_hard", "meets_target"]].to_string())
