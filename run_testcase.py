"""Headless end-to-end test-case run of the full pipeline (Stages 1-2, 6-12)
against one real organism, using live UniProt/AlphaFold network calls. Saves
testcase_*.csv / testcase_*.png outputs and prints a short pass/fail summary
per stage so failure modes are visible without the GUI.

Usage: python run_testcase.py "Klebsiella pneumoniae" "Homo sapiens"
"""
import sys
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import antigen_triage as at
import surface_zoning as sz
import design_score as ds
import verify as vf

ORGANISM = sys.argv[1] if len(sys.argv) > 1 else "Klebsiella pneumoniae"
COMPARATOR = sys.argv[2] if len(sys.argv) > 2 else "Homo sapiens"
SEED = 7

log = {}


def step(name):
    print(f"\n=== {name} ===")


# ---- Stage 1-2: antigen triage --------------------------------------------
step("Stage 1-2: antigen triage")
triage_df, raw = at.run_triage(ORGANISM, COMPARATOR, max_candidates=20, max_strains=3,
                                 comparator_proteins=100, progress_cb=print)
assert not triage_df.empty, "No antigens returned -- check organism name / UniProt surface annotations"
triage_df.drop(columns=["sequence"]).to_csv("testcase_triage.csv", index=False)
print(f"PASS: {len(triage_df)} antigens triaged, "
      f"{(triage_df['verdict']=='GO').sum()} GO / "
      f"{(triage_df['verdict']=='CONDITIONAL').sum()} CONDITIONAL / "
      f"{(triage_df['verdict']=='NO-GO').sum()} NO-GO")

fig, ax = plt.subplots(figsize=(4.5, 3.5))
counts = triage_df["verdict"].value_counts().reindex(["GO", "CONDITIONAL", "NO-GO"]).fillna(0)
ax.bar(counts.index, counts.values, color=["#2a9d8f", "#e9c46a", "#e76f51"])
for i, v in enumerate(counts.values):
    ax.text(i, v + 0.05, str(int(v)), ha="center")
ax.set_ylabel("Antigens"); ax.set_title(f"Triage funnel: {ORGANISM}")
fig.tight_layout(); fig.savefig("testcase_triage_funnel.png", dpi=150); plt.close(fig)

term_matrix = triage_df.set_index("name")[["S1_structure", "S2_conservation", "S3_specificity",
                                              "S4_epitope_supply", "S5_tractability"]]
sens = at.weight_sensitivity(term_matrix, n=300, seed=0)
sens.to_csv("testcase_triage_weight_sensitivity.csv", index=False)

# ---- Stage 5-7: structural surface & epitope zoning -----------------------
step("Stage 5-7: surface exposure & epitope zoning")
chosen = None
surf_df = coord_map = zone_result = None
for _, cand in triage_df.iterrows():
    acc = cand["accession"]
    print(f"Trying {acc} ({cand['name']}) ...")
    import requests
    r = requests.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=30)
    entry = r.json()
    tm_ranges = [(f["location"]["start"]["value"], f["location"]["end"]["value"])
                 for f in entry.get("features", []) if f.get("type") == "Transmembrane"]
    seq = entry["sequence"]["value"]
    sdf, extra = sz.compute_surface(acc, seq, tm_ranges)
    if sdf is None:
        print(f"  no AlphaFold model for {acc} -- skipping (documented failure mode)")
        continue
    viable = sdf[sdf["viable"]].copy()
    result, grid_df, frac_pass = sz.two_zone_selection(viable, extra["coord_map"])
    if result is None:
        print(f"  no zone pair cleared the {sz.SEP_GATE_A} A gate for {acc} -- trying next antigen")
        continue
    chosen, surf_df, coord_map, zone_result = acc, sdf, extra["coord_map"], result
    grid_df.to_csv("testcase_zone_robustness_grid.csv", index=False)
    print(f"PASS: zoned {acc}, sep={result['sep_3D_centroid_A']:.1f} A, "
          f"grid pass fraction={frac_pass:.2f}")
    break
assert chosen is not None, "No triaged antigen produced a valid AlphaFold structure + zone pair"
surf_df.to_csv("testcase_surface.csv", index=False)

fig, ax = plt.subplots(figsize=(6, 4))
colors = {"extracellular": "#2a9d8f", "membrane": "#6c757d", "periplasmic": "#e76f51"}
for topo, sub in surf_df.groupby("topology"):
    ax.scatter(sub["uniprot_pos"], sub["rsasa"], s=10, alpha=0.6, label=topo, color=colors.get(topo))
ax.axhline(sz.EXPOSURE_CUTOFF, color="black", ls="--", lw=1, label="exposure cutoff")
ax.set_xlabel("UniProt position"); ax.set_ylabel("relative SASA"); ax.set_title(f"Surface exposure — {chosen}")
ax.legend(fontsize=8); fig.tight_layout(); fig.savefig("testcase_surface_exposure.png", dpi=150); plt.close(fig)

cap_pos, det_pos = zone_result["capture_positions"], zone_result["detection_positions"]
aa_map = dict(zip(surf_df["uniprot_pos"], surf_df["aa"]))
fig, ax = plt.subplots(figsize=(6, 4))
viable = surf_df[surf_df["viable"]]
coords = np.array([coord_map[p] for p in viable["uniprot_pos"]])
ax.scatter(coords[:, 0], coords[:, 1], s=15, color="lightgray", label="viable surface")
cc = np.array([coord_map[p] for p in cap_pos]); dc = np.array([coord_map[p] for p in det_pos])
ax.scatter(cc[:, 0], cc[:, 1], s=60, color="#2a9d8f", label="capture zone")
ax.scatter(dc[:, 0], dc[:, 1], s=60, color="#e76f51", label="detection zone")
ax.set_title(f"Zone separation = {zone_result['sep_3D_centroid_A']:.1f} A")
ax.legend(fontsize=8); fig.tight_layout(); fig.savefig("testcase_zones.png", dpi=150); plt.close(fig)

# ---- Stage 10-11: candidate generation & scoring ---------------------------
step("Stage 10-11: candidate generation & composite scoring")
cap_lib = ds.generate_candidates("capture", cap_pos, aa_map, coord_map, n_candidates=15, seed=SEED)
det_lib = ds.generate_candidates("detection", det_pos, aa_map, coord_map, n_candidates=15, seed=SEED + 1)
library = pd.concat([cap_lib, det_lib], ignore_index=True)
scored = ds.score_library(library)
scored.to_csv("testcase_scored_library.csv", index=False)
diag = ds.scoring_diagnostics(scored)
diag.to_csv("testcase_scoring_diagnostics.csv", index=False)
print(f"PASS: {len(scored)} candidates scored, top score={scored['score'].max():.3f}, "
      f"bottom score={scored['score'].min():.3f}")

fig, ax = plt.subplots(figsize=(7, 3.5))
ax.barh(diag["term"], diag["spearman_vs_score"], color="#457b9d")
ax.axvline(0, color="black", lw=0.8); ax.set_xlabel("Spearman vs composite score")
fig.tight_layout(); fig.savefig("testcase_scoring_diagnostics.png", dpi=150); plt.close(fig)

# ---- Stage 12: verification battery ----------------------------------------
step("Stage 12: verification battery")
epitope_positions_by_zone = {"capture": cap_pos, "detection": det_pos}
top = scored.head(10)
null_df = vf.run_null_battery(top, epitope_positions_by_zone, aa_map, coord_map, n_reps=150, seed=SEED)
cross_df, mat = vf.cross_specificity(top, epitope_positions_by_zone, aa_map, coord_map)
homo_df = vf.homodimer_proxy(top)
merged = null_df.merge(cross_df, on="candidate_id").merge(homo_df, on="candidate_id")
merged.to_csv("testcase_verification_report.csv", index=False)
print(f"PASS: {len(merged)} candidates verified. "
      f"Median p_permutation={merged['p_permutation'].median():.3f}, "
      f"self-assoc flagged={merged['self_assoc_flag'].sum()}/{len(merged)}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].boxplot([merged["p_permutation"], merged["p_background"], merged["p_epitope_composition"]],
                 tick_labels=["permutation", "background", "epitope-comp."])
axes[0].axhline(0.05, color="red", ls="--", lw=1, label="p=0.05")
axes[0].set_ylabel("empirical p-value"); axes[0].set_title("Null-model comparison"); axes[0].legend(fontsize=8)
axes[1].scatter(merged["margin"], merged["homodimer_score"],
                 c=merged["self_assoc_flag"].map({True: "#e76f51", False: "#2a9d8f"}))
axes[1].axvline(0, color="black", lw=0.8)
axes[1].set_xlabel("cross-specificity margin"); axes[1].set_ylabel("homodimer proxy score")
axes[1].set_title("Specificity margin vs. self-association")
fig.tight_layout(); fig.savefig("testcase_verification.png", dpi=150); plt.close(fig)

print("\n=== ALL STAGES PASSED ===")
print(json.dumps(dict(organism=ORGANISM, comparator=COMPARATOR, chosen_antigen=chosen,
                       n_triaged=len(triage_df), n_candidates=len(scored),
                       zone_separation_A=round(zone_result["sep_3D_centroid_A"], 1)), indent=2))
