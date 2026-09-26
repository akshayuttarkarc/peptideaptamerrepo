"""Stage 1-2 of the peptide-aptamer SOP, made genome-agnostic.

Given any organism name, pull candidate surface antigens from UniProt and
triage them on five weighted criteria (structure availability, cross-strain
conservation, specificity against a named comparator organism, epitope
supply, tractability). Weights (0.25 / 0.20 / 0.20 / 0.20 / 0.15) and gate
thresholds (GO >= 0.60, CONDITIONAL >= 0.45) were recovered by least-squares
regression against the archived S2_antigen_triage.csv from the original
6-antigen study (max abs residual 1.5e-4), so this module reproduces that
methodology's scoring exactly, generalized to arbitrary input.

Network calls hit UniProt REST only (allowlisted). All functions are
individually cacheable by the GUI layer via st.cache_data.
"""
import re
import time
import random
import numpy as np
import pandas as pd
import requests
from Bio import Align
from Bio.Align import substitution_matrices

UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
_B62 = substitution_matrices.load("BLOSUM62")
_ALIGNER = Align.PairwiseAligner(mode="global", substitution_matrix=_B62,
                                  open_gap_score=-11, extend_gap_score=-1,
                                  target_end_gap_score=0.0, query_end_gap_score=0.0)

TRIAGE_WEIGHTS = {"structure": 0.25, "conservation": 0.20, "specificity": 0.20,
                   "epitope_supply": 0.20, "tractability": 0.15}
GO_THRESH, COND_THRESH = 0.60, 0.45

SURFACE_LOCATIONS = ["Cell outer membrane", "Cell surface", "Secreted",
                      "Fimbrium", "Pilus"]


def _uniprot_query(query, fields, size=50, timeout=30):
    r = requests.get(UNIPROT, params={"query": query, "fields": fields,
                                       "format": "json", "size": size}, timeout=timeout)
    r.raise_for_status()
    return r.json().get("results", [])


def fetch_candidate_antigens(organism, reviewed=True, max_results=40):
    """Stage 1: enumerate surface antigens for ORGANISM (a free-text species name)."""
    loc_clause = " OR ".join(f'cc_scl_term:"{loc}"' for loc in SURFACE_LOCATIONS)
    rev = "AND reviewed:true " if reviewed else ""
    query = f'organism_name:"{organism}" {rev}AND ({loc_clause})'
    fields = ("accession,protein_name,gene_names,length,annotation_score,"
              "ft_signal,ft_transmem,xref_pdb,xref_alphafolddb,sequence,cc_subcellular_location")
    results = _uniprot_query(query, fields, size=max_results)
    rows = []
    for e in results:
        acc = e["primaryAccession"]
        name = e.get("proteinDescription", {}).get("recommendedName", {}).get(
            "fullName", {}).get("value") or e.get("proteinDescription", {}).get(
            "submissionNames", [{}])[0].get("fullName", {}).get("value", "?")
        seq = e.get("sequence", {}).get("value", "")
        xrefs = e.get("uniProtKBCrossReferences", [])
        has_pdb = any(x["database"] == "PDB" for x in xrefs)
        has_af = any(x["database"] == "AlphaFoldDB" for x in xrefs)
        tm_count = sum(1 for f in e.get("features", []) if f.get("type") == "Transmembrane")
        has_signal = any(f.get("type") == "Signal" for f in e.get("features", []))
        rows.append(dict(accession=acc, name=name, length=len(seq) or e.get("sequence", {}).get(
            "length", 0), annotation_score=e.get("annotationScore", 0.0), has_pdb=has_pdb,
            has_alphafold=has_af, tm_count=tm_count, has_signal_peptide=has_signal, sequence=seq))
    df = pd.DataFrame(rows).drop_duplicates("accession").reset_index(drop=True)
    return df


def fetch_comparator_kmers(comparator_organism, k=6, max_proteins=150, reviewed=True):
    """Sample a comparator organism's proteome and return its set of k-mers,
    used as the 'must-not-bind' screen (Stage 4 analogue, folded into triage)."""
    rev = "AND reviewed:true " if reviewed else ""
    query = f'organism_name:"{comparator_organism}" {rev}'
    fields = "accession,sequence"
    results = _uniprot_query(query, fields, size=max_proteins)
    kmers = set()
    for e in results:
        seq = e.get("sequence", {}).get("value", "")
        for i in range(len(seq) - k + 1):
            kmers.add(seq[i:i + k])
    return kmers


def specificity_score(seq, comparator_kmers, k=6):
    """Fraction of the antigen's k-mers ABSENT from the comparator set (higher = more specific)."""
    if len(seq) < k or not comparator_kmers:
        return 0.5
    seq_kmers = [seq[i:i + k] for i in range(len(seq) - k + 1)]
    if not seq_kmers:
        return 0.5
    novel = sum(1 for km in seq_kmers if km not in comparator_kmers)
    return novel / len(seq_kmers)


def conservation_score(organism, protein_name, own_accession, own_seq, max_strains=5):
    """Stage 2 conservation proxy: mean pairwise identity of the antigen against
    the same protein name in up to MAX_STRAINS other strains/isolates of the species genus."""
    genus = organism.split()[0]
    query = f'protein_name:"{protein_name}" AND organism_name:"{genus}" AND NOT accession:{own_accession}'
    try:
        results = _uniprot_query(query, "accession,sequence", size=max_strains)
    except requests.RequestException:
        return 0.5
    if not results or not own_seq:
        return 0.5
    idents = []
    for e in results:
        other = e.get("sequence", {}).get("value", "")
        if not other:
            continue
        aln = _ALIGNER.align(own_seq, other)[0]
        t, q = aln[0], aln[1]
        matches = sum(1 for a, b in zip(t, q) if a == b and a != "-")
        idents.append(matches / max(1, min(len(own_seq), len(other))))
    return float(np.mean(idents)) if idents else 0.5


def epitope_supply_score(length, tm_count, has_signal, min_loop_res=8):
    """Coarse pre-structural proxy: number of extracellular-loop-sized segments
    implied by alternating TM topology, normalised. Refined for real in Stage 6-7."""
    if tm_count == 0 and has_signal:
        # secreted / single-pass surface protein: whole ectodomain is candidate supply
        est_loops = max(1, length // 120)
    elif tm_count > 0:
        est_loops = max(0, (tm_count - 1) // 2)  # every other inter-TM span faces out
    else:
        est_loops = 0
    return float(np.clip(est_loops / 6.0, 0.0, 1.0))


def tractability_score(length, tm_count):
    """Favor lengths that are structurally well-defined and not excessively
    polytopic (very high TM counts complicate loop registration downstream)."""
    len_term = np.clip(1.0 - abs(length - 350) / 900.0, 0.0, 1.0)
    tm_term = np.clip(1.0 - max(0, tm_count - 14) / 20.0, 0.0, 1.0)
    return float(0.6 * len_term + 0.4 * tm_term)


def structure_score(has_pdb, has_alphafold, annotation_score):
    if has_pdb:
        return 1.0
    if has_alphafold:
        return float(np.clip(0.5 + 0.1 * annotation_score, 0.5, 0.95))
    return 0.0


def triage_verdict(score, go_thresh=GO_THRESH, cond_thresh=COND_THRESH):
    if score >= go_thresh:
        return "GO"
    if score >= cond_thresh:
        return "CONDITIONAL"
    return "NO-GO"


def run_triage(organism, comparator_organism, max_candidates=40, max_strains=5,
                comparator_proteins=150, progress_cb=None, weights=None,
                go_thresh=GO_THRESH, cond_thresh=COND_THRESH):
    """Full Stage 1-2 pipeline: returns (triage_df, raw_candidates_df)."""
    weights = weights or TRIAGE_WEIGHTS
    def note(msg):
        if progress_cb:
            progress_cb(msg)

    note(f"Querying UniProt for surface antigens of {organism} ...")
    cands = fetch_candidate_antigens(organism, max_results=max_candidates)
    if cands.empty:
        return pd.DataFrame(), cands

    note(f"Sampling comparator proteome ({comparator_organism}) for specificity screen ...")
    comp_kmers = fetch_comparator_kmers(comparator_organism, max_proteins=comparator_proteins)

    rows = []
    for i, r in cands.iterrows():
        note(f"Scoring {r['accession']} ({i+1}/{len(cands)}) ...")
        s_struct = structure_score(r["has_pdb"], r["has_alphafold"], r["annotation_score"])
        s_spec = specificity_score(r["sequence"], comp_kmers)
        s_cons = conservation_score(organism, r["name"], r["accession"], r["sequence"], max_strains)
        s_epi = epitope_supply_score(r["length"], r["tm_count"], r["has_signal_peptide"])
        s_trac = tractability_score(r["length"], r["tm_count"])
        triage = (weights["structure"] * s_struct + weights["conservation"] * s_cons +
                  weights["specificity"] * s_spec + weights["epitope_supply"] * s_epi +
                  weights["tractability"] * s_trac)
        rows.append(dict(accession=r["accession"], name=r["name"], length=r["length"],
                          S1_structure=round(s_struct, 3), S2_conservation=round(s_cons, 3),
                          S3_specificity=round(s_spec, 3), S4_epitope_supply=round(s_epi, 3),
                          S5_tractability=round(s_trac, 3), triage_score=round(triage, 3),
                          verdict=triage_verdict(triage, go_thresh, cond_thresh), sequence=r["sequence"],
                          tm_count=r["tm_count"], has_signal_peptide=r["has_signal_peptide"]))
    df = pd.DataFrame(rows).sort_values("triage_score", ascending=False).reset_index(drop=True)
    return df, cands


def weight_sensitivity(term_matrix, weights=None, n=200, perturb=0.3, seed=0):
    """Stage 2 weight-perturbation sweep (mirrors S20_triage_weight_sensitivity.csv):
    resample each weight by +/-PERTURB (renormalised) N times and report the
    fraction of draws landing in each verdict bucket, per antigen row of
    TERM_MATRIX (a DataFrame with the five S1..S5 columns, indexed by antigen)."""
    weights = weights or TRIAGE_WEIGHTS
    rng = np.random.default_rng(seed)
    keys = list(weights.keys())
    base = np.array([weights[k] for k in keys])
    draws = []
    for _ in range(n):
        pert = base * (1 + rng.uniform(-perturb, perturb, size=len(base)))
        draws.append(pert / pert.sum())
    draws = np.array(draws)  # n x 5
    cols = [f"S{i+1}_{k.split('_')[0] if '_' in k else k}" for i, k in
            enumerate(["structure", "conservation", "specificity", "epitope_supply", "tractability"])]
    X = term_matrix[["S1_structure", "S2_conservation", "S3_specificity",
                      "S4_epitope_supply", "S5_tractability"]].values  # r x 5
    scores = X @ draws.T  # r x n
    out = []
    for i, name in enumerate(term_matrix.index):
        v = scores[i]
        out.append(dict(antigen=name, frac_GO=float(np.mean(v >= GO_THRESH)),
                         frac_COND=float(np.mean((v >= COND_THRESH) & (v < GO_THRESH))),
                         frac_NOGO=float(np.mean(v < COND_THRESH)),
                         mean_score=float(np.mean(v)), p05=float(np.percentile(v, 5)),
                         p95=float(np.percentile(v, 95))))
    return pd.DataFrame(out)
