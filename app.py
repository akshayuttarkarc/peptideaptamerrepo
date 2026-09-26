"""Genome-agnostic peptide-aptamer design tool.

Streamlit GUI over the four pipeline modules (antigen_triage, surface_zoning,
design_score, verify), which re-implement Stages 1-2 and 6-12 of the original
peptide-aptamer-design SOP generically -- any organism name in, a triaged
antigen list, epitope zones, a scored candidate library and a verification
battery out. See README.md for the stage-by-stage scope map (what's
implemented, approximated, or out of scope).

Run with:  streamlit run app.py
"""
import io
import numpy as np
import pandas as pd
import streamlit as st
import matplotlib.pyplot as plt
import requests

import antigen_triage as at
import surface_zoning as sz
import design_score as ds
import verify as vf

st.set_page_config(page_title="Peptide-Aptamer Design Tool", layout="wide")

# ---------------------------------------------------------------- caching --
@st.cache_data(show_spinner=False, ttl=3600)
def cached_run_triage(organism, comparator, max_candidates, max_strains, comparator_proteins,
                        weights_tuple, go_thresh, cond_thresh):
    weights = dict(weights_tuple)
    df, raw = at.run_triage(organism, comparator, max_candidates=max_candidates,
                              max_strains=max_strains, comparator_proteins=comparator_proteins,
                              weights=weights, go_thresh=go_thresh, cond_thresh=cond_thresh)
    return df, raw


@st.cache_data(show_spinner=False, ttl=3600)
def cached_fetch_uniprot_features(accession):
    r = requests.get(f"https://rest.uniprot.org/uniprotkb/{accession}.json", timeout=30)
    r.raise_for_status()
    entry = r.json()
    tm_ranges = [(f["location"]["start"]["value"], f["location"]["end"]["value"])
                 for f in entry.get("features", []) if f.get("type") == "Transmembrane"]
    seq = entry["sequence"]["value"]
    return seq, tm_ranges


@st.cache_data(show_spinner=False, ttl=3600)
def cached_compute_surface(accession, sequence, tm_ranges, exposure_cutoff, plddt_thresh):
    surf_df, extra = sz.compute_surface(accession, sequence, tm_ranges,
                                          exposure_cutoff=exposure_cutoff, plddt_thresh=plddt_thresh)
    if surf_df is None:
        return None, None, None
    coord_map = extra["coord_map"]
    meta = extra["meta"]
    return surf_df, coord_map, meta


@st.cache_data(show_spinner=False, ttl=3600)
def cached_generate(cap_pos, det_pos, aa_map, _coord_map_hash, coord_map, n_each, seed):
    cap_lib = ds.generate_candidates("capture", cap_pos, aa_map, coord_map, n_candidates=n_each, seed=seed)
    det_lib = ds.generate_candidates("detection", det_pos, aa_map, coord_map, n_candidates=n_each, seed=seed + 1)
    return pd.concat([cap_lib, det_lib], ignore_index=True)


# ------------------------------------------------------------------ state --
ss = st.session_state
for k, v in dict(triage_df=None, raw_cands=None, chosen_accession=None, surf_df=None,
                  coord_map=None, af_meta=None, zone_result=None, grid_df=None,
                  library=None, scored=None, aa_map=None, verify_result=None).items():
    ss.setdefault(k, v)

st.title("Peptide-Aptamer Design Tool")
st.caption("Generalized, genome-agnostic re-implementation of a peptide-aptamer design SOP "
           "(antigen triage -> structural surface zoning -> scaffold generation & scoring -> "
           "lightweight verification). Works on ANY organism you name, using live UniProt / "
           "AlphaFold DB queries.")

with st.sidebar:
    st.header("Target")
    organism = st.text_input("Organism (target pathogen/species)", value="Klebsiella pneumoniae")
    comparator = st.text_input("Comparator organism (must-not-bind / specificity screen)",
                                 value="Homo sapiens")
    st.header("Stage 1-2: Antigen triage")
    max_candidates = st.slider("Max candidate antigens to pull", 5, 60, 20, step=5)
    max_strains = st.slider("Strains sampled for conservation proxy", 1, 10, 3)
    comparator_proteins = st.slider("Comparator proteins sampled", 20, 300, 100, step=20)
    st.subheader("Triage weights")
    w_struct = st.slider("Structure", 0.0, 1.0, 0.25, 0.05)
    w_cons = st.slider("Conservation", 0.0, 1.0, 0.20, 0.05)
    w_spec = st.slider("Specificity", 0.0, 1.0, 0.20, 0.05)
    w_epi = st.slider("Epitope supply", 0.0, 1.0, 0.20, 0.05)
    w_trac = st.slider("Tractability", 0.0, 1.0, 0.15, 0.05)
    w_sum = w_struct + w_cons + w_spec + w_epi + w_trac
    weights = {"structure": w_struct / w_sum, "conservation": w_cons / w_sum,
               "specificity": w_spec / w_sum, "epitope_supply": w_epi / w_sum,
               "tractability": w_trac / w_sum}
    go_thresh = st.slider("GO threshold", 0.3, 0.9, at.GO_THRESH, 0.05)
    cond_thresh = st.slider("CONDITIONAL threshold", 0.1, go_thresh, at.COND_THRESH, 0.05)

    st.header("Stage 5-7: Surface & zoning")
    exposure_cutoff = st.slider("Exposure cutoff (rSASA)", 0.05, 0.6, sz.EXPOSURE_CUTOFF, 0.05)
    plddt_thresh = st.slider("pLDDT confidence cutoff", 40, 90, int(sz.PLDDT_CONFIDENT), 5)
    sep_gate = st.slider("Zone separation gate (A)", 10, 40, int(sz.SEP_GATE_A), 1)

    st.header("Stage 10-11: Candidate library")
    n_each = st.slider("Candidates per zone", 5, 40, 15, step=5)
    seed = st.number_input("RNG seed", value=1, step=1)

    run_clicked = st.button("Run pipeline", type="primary", width='stretch')

tab_triage, tab_zone, tab_lib, tab_verify = st.tabs(
    ["1. Antigen Triage", "2. Surface & Epitope Zoning", "3. Candidate Library", "4. Verification"])

# --------------------------------------------------------------- pipeline --
if run_clicked:
    with st.spinner(f"Querying UniProt for surface antigens of {organism} ..."):
        try:
            df, raw = cached_run_triage(organism, comparator, max_candidates, max_strains,
                                          comparator_proteins, tuple(weights.items()),
                                          go_thresh, cond_thresh)
        except requests.RequestException as e:
            st.error(f"UniProt query failed: {e}")
            df, raw = pd.DataFrame(), pd.DataFrame()
    ss.triage_df, ss.raw_cands = df, raw
    ss.chosen_accession = df.iloc[0]["accession"] if len(df) else None
    ss.surf_df = ss.coord_map = ss.zone_result = ss.library = ss.scored = None

with tab_triage:
    st.subheader("Stage 1-2: genome-wide antigen triage")
    if ss.triage_df is None:
        st.info("Set an organism/comparator in the sidebar and click **Run pipeline**.")
    elif ss.triage_df.empty:
        st.warning("No surface-annotated antigens were returned for this organism/query.")
    else:
        df = ss.triage_df
        c1, c2 = st.columns([2, 1])
        with c1:
            show_cols = ["accession", "name", "length", "S1_structure", "S2_conservation",
                          "S3_specificity", "S4_epitope_supply", "S5_tractability",
                          "triage_score", "verdict"]
            st.dataframe(df[show_cols], width='stretch', height=420)
        with c2:
            counts = df["verdict"].value_counts().reindex(["GO", "CONDITIONAL", "NO-GO"]).fillna(0)
            fig, ax = plt.subplots(figsize=(4, 3.2))
            ax.bar(counts.index, counts.values, color=["#2a9d8f", "#e9c46a", "#e76f51"])
            ax.set_ylabel("Antigens")
            ax.set_title(f"Triage funnel: {organism}")
            for i, v in enumerate(counts.values):
                ax.text(i, v + 0.05, str(int(v)), ha="center")
            fig.tight_layout()
            st.pyplot(fig)

        go_df = df[df["verdict"] == "GO"]
        options = (go_df["accession"] + " — " + go_df["name"]).tolist() or \
                  (df["accession"] + " — " + df["name"]).tolist()
        picked = st.selectbox("Antigen to carry forward to structural zoning", options)
        ss.chosen_accession = picked.split(" — ")[0]

        st.subheader("Weight-perturbation sensitivity")
        term_matrix = df.set_index("name")[["S1_structure", "S2_conservation", "S3_specificity",
                                               "S4_epitope_supply", "S5_tractability"]]
        sens = at.weight_sensitivity(term_matrix, weights=weights, n=300, seed=0)
        st.dataframe(sens, width='stretch')

with tab_zone:
    st.subheader("Stage 5-7: structural surface exposure & epitope-zone selection")
    if ss.chosen_accession is None:
        st.info("Run the triage stage first.")
    else:
        if st.button(f"Fetch structure & zone {ss.chosen_accession}"):
            with st.spinner("Fetching UniProt features & AlphaFold model ..."):
                try:
                    seq, tm_ranges = cached_fetch_uniprot_features(ss.chosen_accession)
                    surf_df, coord_map, meta = cached_compute_surface(
                        ss.chosen_accession, seq, tuple(tm_ranges), exposure_cutoff, plddt_thresh)
                except requests.RequestException as e:
                    st.error(f"Fetch failed: {e}")
                    surf_df = None
            if surf_df is None:
                st.warning(f"No AlphaFold model is available for {ss.chosen_accession}. "
                           "Pick a different antigen in the Triage tab.")
            else:
                ss.surf_df, ss.coord_map, ss.af_meta = surf_df, coord_map, meta
                ss.aa_map = dict(zip(surf_df["uniprot_pos"], surf_df["aa"]))
                viable = surf_df[surf_df["viable"]].copy()
                result, grid_df, frac_pass = sz.two_zone_selection(
                    viable, coord_map, sep_gate=sep_gate)
                ss.zone_result, ss.grid_df = result, grid_df
                ss.library = ss.scored = None

        if ss.surf_df is not None:
            surf_df = ss.surf_df
            c1, c2 = st.columns(2)
            with c1:
                fig, ax = plt.subplots(figsize=(6, 4))
                colors = {"extracellular": "#2a9d8f", "membrane": "#6c757d", "periplasmic": "#e76f51"}
                for topo, sub in surf_df.groupby("topology"):
                    ax.scatter(sub["uniprot_pos"], sub["rsasa"], s=10, alpha=0.6,
                               label=topo, color=colors.get(topo, "black"))
                ax.axhline(exposure_cutoff, color="black", ls="--", lw=1, label="exposure cutoff")
                ax.set_xlabel("UniProt position")
                ax.set_ylabel("relative SASA")
                ax.set_title(f"Surface exposure — {ss.chosen_accession}")
                ax.legend(fontsize=8)
                fig.tight_layout()
                st.pyplot(fig)
            with c2:
                if ss.zone_result is None:
                    st.warning(f"No pair of exposed clusters cleared the {sep_gate} A separation "
                               "gate at any tested clustering distance for this antigen.")
                else:
                    cap = ss.zone_result["capture_positions"]
                    det = ss.zone_result["detection_positions"]
                    coord_map = ss.coord_map
                    fig, ax = plt.subplots(figsize=(6, 4))
                    viable = surf_df[surf_df["viable"]]
                    coords = np.array([coord_map[p] for p in viable["uniprot_pos"]])
                    ax.scatter(coords[:, 0], coords[:, 1], s=15, color="lightgray", label="viable surface")
                    cc = np.array([coord_map[p] for p in cap])
                    dc = np.array([coord_map[p] for p in det])
                    ax.scatter(cc[:, 0], cc[:, 1], s=60, color="#2a9d8f", label="capture zone")
                    ax.scatter(dc[:, 0], dc[:, 1], s=60, color="#e76f51", label="detection zone")
                    ax.set_title(f"Zone separation = {ss.zone_result['sep_3D_centroid_A']:.1f} A")
                    ax.set_xlabel("x (A)"); ax.set_ylabel("y (A)")
                    ax.legend(fontsize=8)
                    fig.tight_layout()
                    st.pyplot(fig)
                    st.caption(f"Capture zone residues: {cap}  |  Detection zone residues: {det}")

            st.subheader("Robustness grid (clustering-distance sweep)")
            st.dataframe(ss.grid_df, width='stretch')

with tab_lib:
    st.subheader("Stage 10-11: cyclic-peptide scaffold generation & composite scoring")
    if ss.zone_result is None:
        st.info("Select two epitope zones in the Surface & Zoning tab first.")
    else:
        st.caption("Interface pair-potential: Miyazawa-Jernigan contact potential, column-centered "
                   "(documented substitute for a per-genome PPI-derived potential — see README).")
        if st.button("Generate candidate library"):
            cap_pos = tuple(ss.zone_result["capture_positions"])
            det_pos = tuple(ss.zone_result["detection_positions"])
            aa_map_items = tuple(sorted(ss.aa_map.items()))
            coord_hash = hash(tuple(sorted(ss.coord_map.keys())))
            lib = cached_generate(cap_pos, det_pos, dict(aa_map_items), coord_hash, ss.coord_map,
                                    n_each, int(seed))
            ss.library = lib

        if ss.library is not None:
            st.subheader("Composite score weights (live re-ranking)")
            cw1, cw2, cw3, cw4, cw5, cw6 = st.columns(6)
            wc = cw1.slider("Complementarity", 0.0, 1.0, 0.35, 0.05, key="wc1")
            wq = cw2.slider("Charge comp.", 0.0, 1.0, 0.15, 0.05, key="wc2")
            wg = cw3.slider("GRAVY", 0.0, 1.0, 0.15, 0.05, key="wc3")
            wa = cw4.slider("Aggregation", 0.0, 1.0, 0.15, 0.05, key="wc4")
            wp = cw5.slider("pI margin", 0.0, 1.0, 0.10, 0.05, key="wc5")
            wl = cw6.slider("Liabilities", 0.0, 1.0, 0.10, 0.05, key="wc6")
            wsum = wc + wq + wg + wa + wp + wl
            cweights = {"t_complementarity": wc / wsum, "t_charge_comp": wq / wsum,
                        "t_gravy": wg / wsum, "t_aggregation": wa / wsum,
                        "t_pI_margin": wp / wsum, "t_liabilities": wl / wsum}
            scored = ds.score_library(ss.library, weights=cweights)
            ss.scored = scored

            zone_filter = st.multiselect("Zone", ["capture", "detection"], default=["capture", "detection"])
            shown = scored[scored["zone_role"].isin(zone_filter)]
            st.dataframe(shown[["candidate_id", "zone_role", "sequence", "loop_len", "mw_Da", "pI",
                                  "gravy", "net_charge_pH74", "n_liabilities", "complementarity", "score"]],
                          width='stretch', height=420)

            st.subheader("Per-term scoring diagnostics")
            diag = ds.scoring_diagnostics(scored)
            st.dataframe(diag, width='stretch')
            fig, ax = plt.subplots(figsize=(7, 3.5))
            ax.barh(diag["term"], diag["spearman_vs_score"], color="#457b9d")
            ax.set_xlabel("Spearman correlation with composite score")
            ax.axvline(0, color="black", lw=0.8)
            fig.tight_layout()
            st.pyplot(fig)

            st.download_button("Download shortlist CSV", shown.to_csv(index=False),
                                file_name=f"{organism.replace(' ', '_')}_candidate_shortlist.csv")

with tab_verify:
    st.subheader("Stage 12: lightweight computational verification battery")
    st.warning("Structure-based validation (docking / molecular dynamics, SOP Stage 14) and "
               "wet-lab binding assays are OUT OF SCOPE for this computational tool and are not "
               "run here. Everything below is a sequence/composition-level check only.")
    if ss.scored is None:
        st.info("Generate and score a candidate library first.")
    else:
        scored = ss.scored
        epitope_positions_by_zone = {"capture": ss.zone_result["capture_positions"],
                                       "detection": ss.zone_result["detection_positions"]}
        n_top = st.slider("Candidates to verify (top-N by score)", 5, min(30, len(scored)), 10)
        top = scored.head(n_top)

        if st.button("Run verification battery"):
            with st.spinner("Running null models, cross-specificity and homodimer checks ..."):
                null_df = vf.run_null_battery(top, epitope_positions_by_zone, ss.aa_map, ss.coord_map,
                                                n_reps=150, seed=int(seed))
                cross_df, mat = vf.cross_specificity(top, epitope_positions_by_zone, ss.aa_map, ss.coord_map)
                homo_df = vf.homodimer_proxy(top)
            merged = null_df.merge(cross_df, on="candidate_id").merge(
                homo_df, on="candidate_id")
            ss.verify_result = merged

        if "verify_result" in ss and ss.verify_result is not None:
            merged = ss.verify_result
            st.dataframe(merged, width='stretch')

            fig, axes = plt.subplots(1, 2, figsize=(11, 4))
            axes[0].boxplot([merged["p_permutation"], merged["p_background"],
                              merged["p_epitope_composition"]],
                             tick_labels=["permutation", "background", "epitope-comp."])
            axes[0].axhline(0.05, color="red", ls="--", lw=1, label="p=0.05")
            axes[0].set_ylabel("empirical p-value")
            axes[0].set_title("Null-model comparison")
            axes[0].legend(fontsize=8)

            axes[1].scatter(merged["margin"], merged["homodimer_score"], c=merged["self_assoc_flag"]
                             .map({True: "#e76f51", False: "#2a9d8f"}))
            axes[1].axvline(0, color="black", lw=0.8)
            axes[1].set_xlabel("cross-specificity margin (cognate - best non-cognate)")
            axes[1].set_ylabel("homodimer proxy score")
            axes[1].set_title("Specificity margin vs. self-association\n(red = self-assoc flagged)")
            fig.tight_layout()
            st.pyplot(fig)

            st.download_button("Download verification report CSV", merged.to_csv(index=False),
                                file_name=f"{organism.replace(' ', '_')}_verification_report.csv")
