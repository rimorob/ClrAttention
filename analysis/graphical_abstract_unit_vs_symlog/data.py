"""Real-data numbers for page 2, all read from files (nothing typed in): results/pareto/pareto_points.csv (scores), results/sparse_attention_arms/regret_summary.csv and
stage2_scores.csv (regret and its reference product), results/global_temp_ladder/effective_partners.csv (mean effective partners at unit temperature) and, once it exists,
results/symlog_unit_cell/points.csv (the fourth cell: global temperature 1 with the symmetrised-log read-out). Every statement printed on the page is asserted here first."""
import os, numpy as np, pandas as pd

TF, CM_, CX = "tf_gene_aupr_over_base", "comembership_aupr_over_base", "complexes_aupr_over_base"
DS = [("m3d", "E. coli expression compendium"), ("ecomac", "E. coli EcoMAC compendium"), ("k562", "K562 human cell line"), ("hepg2", "HepG2 human cell line")]
METH = [("CLR", "CLR"), ("local", "local"), ("unit", "G_T+0.00"), ("symlog", "symlog")]          # (key, method_id in pareto_points.csv)
D = pd.read_csv("results/pareto/pareto_points.csv", keep_default_na=False)
for c in (TF, CM_, CX): D[c] = pd.to_numeric(D[c], errors="coerce")
REG = pd.read_csv("results/sparse_attention_arms/regret_summary.csv").set_index("id")
S2 = pd.read_csv("results/sparse_attention_arms/stage2_scores.csv")
EP = pd.read_csv("results/global_temp_ladder/effective_partners.csv")
FOURTH_FILE = os.environ.get("FOURTH_CELL_POINTS", "results/symlog_unit_cell/points.csv")   # environment override only for layout tests
HUMAN = ("k562", "hepg2")

def _row(ds, mid):
    r = D[(D.dataset == ds) & (D.method_id == mid) & (D.ladder == "")] if mid != "G_T+0.00" else D[(D.dataset == ds) & (D.method_id == mid)]
    assert len(r) == 1, (ds, mid); return r.iloc[0]

SC = {}      # SC[(ds, key)] = dict(tf, cm, cx)
for ds, _ in DS:
    for key, mid in METH:
        r = _row(ds, mid); SC[(ds, key)] = dict(tf=float(r[TF]), cm=float(r[CM_]), cx=float(r[CX]) if ds in HUMAN else np.nan)
# ---- the fourth cell, if the other worker's file exists -----------------------------------------------------------------------------
FOURTH = None
if os.path.exists(FOURTH_FILE):
    F4 = pd.read_csv(FOURTH_FILE)
    FOURTH = {}
    for ds, _ in DS:
        r = F4[F4.dataset == ds]; assert len(r) == 1, ("fourth cell file: expected one row per dataset", ds, len(r)); r = r.iloc[0]
        FOURTH[ds] = dict(tf=float(r[TF]), cm=float(r[CM_]), cx=float(r[CX]) if ds in HUMAN else np.nan)
        SC[(ds, "fourth")] = FOURTH[ds]
KEYS = [k for k, _ in METH] + (["fourth"] if FOURTH else [])

# ---- regret: 1 - (product of the two scores) / (best product among the fixed references and scored arms); reproduced from stage2_scores.csv and checked against regret_summary.csv
QBEST = {ds: float(S2[S2.dataset == ds].Q_best_in_reference_set_and_arms.iloc[0]) for ds, _ in DS}
REGRET = {}
for ds, _ in DS:
    for key, mid in METH:
        q = SC[(ds, key)]["tf"] * SC[(ds, key)]["cm"]; rg = 1 - q / QBEST[ds]; REGRET[(ds, key)] = rg
        csvv = REG.loc[{"CLR": "CLR", "local": "local", "unit": "G_T+0.00", "symlog": "symlog"}[key], f"regret_{ds}"]
        assert abs(rg - csvv) < 1e-9, (ds, key, rg, csvv)
    if FOURTH:       # same definition as results/symlog_unit_cell/regret.csv: the reference product is the best of the fixed set and the new cell, so regret is floored at 0
        raw = 1 - SC[(ds, "fourth")]["tf"] * SC[(ds, "fourth")]["cm"] / QBEST[ds]; REGRET[(ds, "fourth")] = max(0.0, raw); RAW4 = globals().setdefault("RAW4", {}); RAW4[ds] = raw
if FOURTH:
    RC = pd.read_csv("results/symlog_unit_cell/regret.csv").set_index("dataset"); FC = pd.read_csv("results/symlog_unit_cell/four_cells.csv")
    for ds, _ in DS:
        assert abs(REGRET[(ds, "fourth")] - RC.loc[ds, "regret"]) < 1e-9, (ds, REGRET[(ds, "fourth")], RC.loc[ds, "regret"])
        for key, mid in METH + [("fourth", "G_T+0.00_symlog")]:                      # the four cells of the grid, as scored by the other worker, equal the numbers used here
            r = FC[(FC.dataset == ds) & (FC.method_id == mid)]
            if key in ("CLR",): continue
            assert len(r) == 1 and abs(r.iloc[0][TF] - SC[(ds, key)]["tf"]) < 1e-9 and abs(r.iloc[0][CM_] - SC[(ds, key)]["cm"]) < 1e-9, (ds, key)
EFF = {r.dataset: r.eff_mean for r in EP[EP.op == "T+0.00"].itertuples()}

# ---- the fourth-cell sentence (asserted)
if FOURTH:
    for ds in HUMAN:
        assert SC[(ds, "fourth")]["cm"] > SC[(ds, "unit")]["cm"] and abs(SC[(ds, "fourth")]["cx"] / SC[(ds, "unit")]["cx"] - 1) < 0.02      # raises co-membership, keeps complexes (within 2 percent)
    for ds in ("m3d", "ecomac"): assert SC[(ds, "fourth")]["cm"] < 0.9 * SC[(ds, "unit")]["cm"]                                              # lowers co-membership well below unit temperature (by more than 10 percent)
    assert all(SC[(ds, "fourth")]["tf"] < SC[(ds, "unit")]["tf"] for ds, _ in DS)                                                             # costs transcription factor to gene on all four
    assert all(SC[(ds, "symlog")]["cm"] > SC[(ds, "local")]["cm"] for ds, _ in DS)                                                            # with per-gene attention the same read-out raises co-membership on all four
# ---- the statements of the plain-words box (asserted) --------------------------------------------------------------------------------------
def best(metric, ds, keys=("CLR", "local", "unit", "symlog")): return max(keys, key=lambda k: SC[(ds, k)][metric])
assert all(best("cm", ds) == "symlog" for ds, _ in DS)                                  # symmetrised-log: highest co-membership of the four on every dataset
assert all(best("tf", ds) == "unit" for ds, _ in DS)                                    # unit temperature: highest transcription-factor-to-gene score on every dataset
assert all(best("cx", ds) == "unit" for ds in HUMAN)                                    # ... and highest complexes score on both human datasets
assert all(SC[(ds, "symlog")]["tf"] < SC[(ds, "unit")]["tf"] for ds, _ in DS)
below_unit = {ds: 1 - SC[(ds, "symlog")]["cx"] / SC[(ds, "unit")]["cx"] for ds in HUMAN}
below_local = {ds: 1 - SC[(ds, "symlog")]["cx"] / SC[(ds, "local")]["cx"] for ds in HUMAN}
assert all(v > 0 for v in below_unit.values()) and all(v > 0 for v in below_local.values())
assert all(SC[(ds, "unit")]["cm"] < SC[(ds, "local")]["cm"] for ds, _ in DS)             # (unit temperature gives up some co-membership relative to registered local)
assert all(SC[(ds, "unit")]["tf"] > SC[(ds, "CLR")]["tf"] for ds, _ in DS)
def count_higher(a, b, metric):
    """number of datasets (with the metric available) where version a scores higher than version b, and the number of datasets compared"""
    ds_ = [ds for ds, _ in DS if not np.isnan(SC[(ds, a)][metric])]
    return sum(SC[(ds, a)][metric] > SC[(ds, b)][metric] for ds in ds_), len(ds_)
pct = lambda v: f"{abs(100 * v) if abs(100 * v) < 0.05 else 100 * v:.1f}"
if __name__ == "__main__":
    for ds, _ in DS:
        print(ds, {k: {m: round(v, 3) for m, v in SC[(ds, k)].items()} for k in KEYS}, {k: pct(REGRET[(ds, k)]) for k in KEYS})
    print("symlog complexes below unit:", {k: pct(v) for k, v in below_unit.items()}, "below local:", {k: pct(v) for k, v in below_local.items()})
    print("fourth cell file present:", FOURTH is not None)
