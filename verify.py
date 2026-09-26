"""Stage 12 of the peptide-aptamer SOP (verification battery), made
genome-agnostic and scoped to what a computational-only tool can check.

Implemented here: composition-matched null models with empirical p-values,
cross-specificity scoring against every generated zone, and a homodimer
self-association proxy. NOT implemented (and reported as such in the GUI):
docking / molecular-dynamics structural validation and wet-lab binding
assays (SOP Stage 14/15) -- those require experimental or heavy structural-
modelling infrastructure outside this tool's scope.
"""
import numpy as np
import pandas as pd

import design_score as ds


def _complementarity_for_loop(loop, partners, epitope_seq_map, potential):
    return ds.complementarity(loop, partners, epitope_seq_map, potential)


def null_model_pvalues(candidate_row, epitope_positions, aa_map, coord_map,
                         potential=None, n_reps=200, seed=0):
    """Stage 12.2: three composition-matched nulls for one candidate's loop.
    Returns dict of p-values (fraction of null draws with complementarity >=
    the observed value -- a low p-value means the design beats the null)."""
    potential = potential if potential is not None else ds.POTENTIAL
    rng = np.random.default_rng(seed)
    loop = candidate_row["loop"]
    order = ds.epitope_order(epitope_positions, coord_map)
    partners = ds.assign_partners(len(loop), order)
    epitope_seq_map = {p: aa_map.get(p, "A") for p in epitope_positions}
    observed = _complementarity_for_loop(loop, partners, epitope_seq_map, potential)

    # null 1: permute the observed loop (exact composition, destroy registration)
    perm_vals = []
    chars = list(loop)
    for _ in range(n_reps):
        rng.shuffle(chars)
        perm_vals.append(_complementarity_for_loop("".join(chars), partners, epitope_seq_map, potential))

    # null 2: draw from library-wide residue frequency (approximated here by the
    # candidate library passed in via `bg_freqs`, falling back to uniform over AAs)
    bg_freqs = candidate_row.get("_bg_freqs")
    if bg_freqs is None:
        bg_freqs = {a: 1.0 / len(ds.AAs) for a in ds.AAs}
    bg_p = np.array([bg_freqs.get(a, 0.0) for a in ds.AAs])
    bg_p = bg_p / bg_p.sum()
    bg_vals = [_complementarity_for_loop("".join(rng.choice(ds.AAs, size=len(loop), p=bg_p)),
                                          partners, epitope_seq_map, potential) for _ in range(n_reps)]

    # null 3: draw from the target epitope's own residue composition
    epi_res = [epitope_seq_map[p] for p in epitope_positions]
    epi_counts = pd.Series(epi_res).value_counts()
    epi_p = np.array([epi_counts.get(a, 0) for a in ds.AAs], dtype=float)
    epi_p = epi_p / epi_p.sum() if epi_p.sum() > 0 else np.full(len(ds.AAs), 1.0 / len(ds.AAs))
    epi_vals = [_complementarity_for_loop("".join(rng.choice(ds.AAs, size=len(loop), p=epi_p)),
                                           partners, epitope_seq_map, potential) for _ in range(n_reps)]

    return dict(observed=round(observed, 4),
                p_permutation=float(np.mean(np.array(perm_vals) >= observed)),
                p_background=float(np.mean(np.array(bg_vals) >= observed)),
                p_epitope_composition=float(np.mean(np.array(epi_vals) >= observed)))


def run_null_battery(scored_df, epitope_positions_by_zone, aa_map, coord_map,
                       potential=None, n_reps=200, seed=0):
    """Runs null_model_pvalues for every candidate. EPITOPE_POSITIONS_BY_ZONE
    maps zone_role -> list of epitope positions for that candidate's cognate zone."""
    bg_freqs = pd.Series(list("".join(scored_df["loop"]))).value_counts(normalize=True).to_dict()
    rows = []
    for i, r in scored_df.iterrows():
        rr = dict(r)
        rr["_bg_freqs"] = bg_freqs
        epi_pos = epitope_positions_by_zone.get(r["zone_role"], [])
        pv = null_model_pvalues(rr, epi_pos, aa_map, coord_map, potential, n_reps, seed=seed + i)
        pv["candidate_id"] = r["candidate_id"]
        rows.append(pv)
    return pd.DataFrame(rows)


def cross_specificity(scored_df, epitope_positions_by_zone, aa_map, coord_map, potential=None):
    """Stage 12.4: score every candidate's loop against every zone's epitope;
    report cognate rank and margin over the best non-cognate zone."""
    potential = potential if potential is not None else ds.POTENTIAL
    zones = list(epitope_positions_by_zone.keys())
    orders = {z: ds.epitope_order(epitope_positions_by_zone[z], coord_map) for z in zones}
    seq_maps = {z: {p: aa_map.get(p, "A") for p in epitope_positions_by_zone[z]} for z in zones}

    mat = pd.DataFrame(index=scored_df["candidate_id"], columns=zones, dtype=float)
    for _, r in scored_df.iterrows():
        loop = r["loop"]
        for z in zones:
            partners = ds.assign_partners(len(loop), orders[z])
            mat.loc[r["candidate_id"], z] = _complementarity_for_loop(loop, partners, seq_maps[z], potential)

    out = []
    for cid, row in mat.iterrows():
        zone_role = scored_df.loc[scored_df["candidate_id"] == cid, "zone_role"].iloc[0]
        cognate = row[zone_role]
        others = row.drop(zone_role)
        best_other = others.max() if len(others) else np.nan
        cognate_rank = int((row > cognate).sum() + 1)
        out.append(dict(candidate_id=cid, cognate_zone=zone_role, cognate_score=round(cognate, 4),
                         best_noncognate_score=round(best_other, 4) if not np.isnan(best_other) else None,
                         margin=round(cognate - best_other, 4) if not np.isnan(best_other) else None,
                         cognate_rank=cognate_rank))
    return pd.DataFrame(out), mat


def homodimer_proxy(scored_df, potential=None):
    """Stage 12.6: score each loop against its own reverse register."""
    potential = potential if potential is not None else ds.POTENTIAL
    vals = []
    for _, r in scored_df.iterrows():
        loop = r["loop"]
        rev = loop[::-1]
        v = np.mean([potential.loc[a, b] for a, b in zip(loop, rev)
                      if a in potential.index and b in potential.columns])
        vals.append(round(float(v), 4))
    out = scored_df[["candidate_id"]].copy()
    out["homodimer_score"] = vals
    out["self_assoc_flag"] = out["homodimer_score"] > scored_df["complementarity"].values
    return out
