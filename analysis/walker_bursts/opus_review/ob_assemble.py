"""Tables for the follow-ups: real vs pipeline-matched null vs planted controls, over widths. No truth is used
(the planted module labels are the simulation's own). Writes results/walker_bursts/opus_review/summary.json and prints.
    python ob_assemble.py SCRATCH"""
import json, sys, os
import numpy as np
OUT = "results/walker_bursts/opus_review"; scratch = sys.argv[1]
KINDS = ["real", "null", "planted0.1", "planted0.2"]
summ = {}
for ds in ("m3d", "yeast"):
    J = {k: json.load(open(f"{OUT}/curves_{ds}_{k}.json")) for k in KINDS if os.path.exists(f"{OUT}/curves_{ds}_{k}.json")}
    A = {k: np.load(f"{OUT}/genes_{ds}_{k}.npz") for k in J}
    mod = np.loadtxt(f"{scratch}/modules_{ds}.txt", dtype=int) if os.path.exists(f"{scratch}/modules_{ds}.txt") else None
    for w in J["null"]["widths"]:
        for op in ("dir", "rev"):
            thr = float(np.quantile(A["null"][f"{op}_w{w}_prom"], 0.99))
            row = {"null_q99": round(thr, 3)}
            for k in J:
                key = f"{op}_w{w}_prom"
                if key not in A[k]: continue
                pr = A[k][key]; row[f"{k}_share_above_null_q99"] = round(float(np.mean(pr > thr)), 3)
                r = J[k]["widths"][w]["directed" if op == "dir" else "reversible"]
                row[f"{k}_ratio"] = round(r.get("timescale_ratio_max", float("nan")), 2)
                row[f"{k}_half_mass"] = r["stationary_genes_half_mass"]; row[f"{k}_late_slope"] = round(r["median_late_slope"], 2)
                row[f"{k}_tstar_med"] = r["tstar_q10_50_90"][1]; row[f"{k}_Dstar_med"] = r["Dstar_q10_50_90"][1]
                if k.startswith("planted") and mod is not None:
                    D = A[k][f"{op}_w{w}_Dstar"]; sz = np.bincount(mod)[mod]
                    row[f"{k}_corr_logDstar_logmodsize"] = round(float(np.corrcoef(np.log(D), np.log(sz))[0, 1]), 2)
            summ[f"{ds}/w{w}/{op}"] = row
            print(ds, "width", w, op, json.dumps(row))
        for k in J:
            r = J[k]["widths"].get(w)
            if r is None: continue
            t = {x: r[x] for x in ("effective_partners_q10_50_90", "top_partner_reciprocity", "walker_genes_in_128_q25_50_75_95",
                                   "walker_share_windows_under_10", "walker_genes_half_time")}
            summ[f"{ds}/w{w}/traps/{k}"] = t
            print("   traps", ds, "width", w, k, json.dumps(t))
json.dump(summ, open(f"{OUT}/summary.json", "w"), indent=1)
