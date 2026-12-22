"""AtGenExpress ATH1 set: platform, duplicate arrays across series, series structure (label-free; no truth, no method output).

Reads the GEO series-matrix files (MAS5 signal as deposited) only to detect arrays deposited twice.
Usage: python3 -I at_expression_check.py <data/arabidopsis> <results/arabidopsis_truth>
"""
import gzip, glob, json, os, sys
import numpy as np
import pandas as pd

DATA, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
summ = json.load(open(os.path.join(DATA, "geo_meta", "esummary.json")))["result"]
series = {summ[u]["accession"]: summ[u] for u in summ["uids"]}

cols, meta, plat = {}, [], {}
for f in sorted(glob.glob(os.path.join(DATA, "geo_series_matrix", "*_series_matrix.txt.gz"))):
    gse = os.path.basename(f).split("_")[0]
    hdr = {}
    with gzip.open(f, "rt", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("!series_matrix_table_begin"):
                break
            if ln.startswith("!Sample_") or ln.startswith("!Series_platform_id"):
                k, *v = ln.rstrip("\n").split("\t"); hdr.setdefault(k, []).append([x.strip('"') for x in v])
        tab = pd.read_csv(fh, sep="\t", index_col=0, comment="!", low_memory=False)
    tab = tab.apply(pd.to_numeric, errors="coerce")
    plat[gse] = hdr["!Series_platform_id"][0][0]
    src = hdr.get("!Sample_source_name_ch1", [[""] * tab.shape[1]])[0]
    titles = hdr["!Sample_title"][0]
    for j, gsm in enumerate(tab.columns):
        cols[gsm] = tab[gsm]
        meta.append(dict(series=gse, gsm=gsm, title=titles[j], source=src[j], series_title=series[gse]["title"]))
meta = pd.DataFrame(meta)
X = pd.DataFrame(cols)
X = X.loc[~X.index.str.startswith("AFFX")]
mx = X.max().max()
corrupt = [c for c in X.columns if (X[c] > 1e6).any() or (X[c] < 0).any()]  # deposited table damaged; the CEL file is what is used
L = np.log2(X.drop(columns=corrupt).clip(lower=1.0))  # deposited values are MAS5 signal (linear)
L = L.dropna()
C = np.corrcoef(L.values.T)
np.fill_diagonal(C, np.nan)
iu = np.triu_indices_from(C, 1)
pairs = pd.DataFrame({"a": L.columns[iu[0]], "b": L.columns[iu[1]], "r": C[iu]})
top = pairs.sort_values("r", ascending=False).head(50)
top = top.merge(meta[["gsm", "series", "title"]].rename(columns=lambda c: c + "_a" if c != "gsm" else "a"), on="a")
top = top.merge(meta[["gsm", "series", "title"]].rename(columns=lambda c: c + "_b" if c != "gsm" else "b"), on="b")
top.to_csv(os.path.join(OUT, "expression_most_similar_array_pairs.csv"), index=False)
# exact duplicate value columns
h = X.round(3).apply(lambda s: hash(tuple(s.fillna(-1).values)))
dup = h[h.duplicated(keep=False)]

def kind(t):
    t = t.lower()
    if "developmental" in t: return "development / tissue atlas"
    if "stress" in t or "light" in t or "sulfate" in t or "temperature" in t: return "abiotic stress and light"
    if "pathogen" in t or "elicitor" in t or "phytophthora" in t: return "pathogen and elicitor"
    return "hormone, chemical and genotype"
meta["group"] = meta.series_title.map(kind)
by = meta.groupby(["group"]).agg(series=("series", "nunique"), arrays=("gsm", "size")).reset_index()
per = meta.groupby(["series", "series_title", "group"]).size().rename("arrays").reset_index()
per["platform"] = per.series.map(plat)
per.to_csv(os.path.join(OUT, "expression_series.csv"), index=False)
by.to_csv(os.path.join(OUT, "expression_groups.csv"), index=False)
n_cel = 0
for f in glob.glob(os.path.join(DATA, "geo_meta", "*.gsm.txt")):
    cur = None; has = {}
    for ln in open(f):
        if ln.startswith("^SAMPLE"): cur = ln.split("=")[1].strip(); has[cur] = False
        elif ln.startswith("!Sample_supplementary_file") and ".cel" in ln.lower(): has[cur] = True
    n_cel += sum(has.values())
summary = pd.DataFrame([
    ("series", meta.series.nunique()), ("arrays (GEO samples)", len(meta)), ("distinct GEO samples", meta.gsm.nunique()),
    ("platforms", ",".join(sorted(set(plat.values())))), ("probe sets in the matrix files (non-control)", X.shape[0]),
    ("arrays whose deposited table has values above 1e6 or below 0 (left out of the correlation check)", ";".join(corrupt)),
    ("arrays with a CEL file on GEO", n_cel),
    ("array pairs with identical deposited values", int(len(dup) // 2) if len(dup) else 0),
    ("array pairs with correlation of log2 signal above 0.999", int((pairs.r > 0.999).sum())),
    ("array pairs with correlation of log2 signal above 0.995", int((pairs.r > 0.995).sum())),
    ("highest correlation between two arrays", round(float(pairs.r.max()), 5)),
], columns=["item", "value"])
summary.to_csv(os.path.join(OUT, "expression_summary.csv"), index=False)
print(summary.to_string()); print(by.to_string()); print(top.head(15).to_string())
