"""Stage 8-11 of the peptide-aptamer SOP, made genome-agnostic.

Generates a cyclic-peptide scaffold library against two epitope zones and
computes the six declared composite-score terms with the SAME weights
(0.35/0.15/0.15/0.15/0.10/0.10) recovered by least-squares regression against
the archived S9_peptide_aptamer_library.csv scores in this session (Pearson
r=0.96 reconstruction of the original composite). Two approximations relative
to the original 6-antigen study are made explicit here:

  1. The interface pair-potential is the standard Miyazawa-Jernigan (1996)
     contact potential rather than a potential re-derived per-genome from a
     bespoke RCSB PPI structure set (that derivation does not generalise
     cheaply to an arbitrary organism at request time).
  2. Liabilities are screened against the same six protease motifs and a
     fixed synthetic-difficulty heuristic used upstream; no organism-specific
     human-proteome peptide database is queried live (see verify.py for the
     lightweight k-mer version that IS queried live).
"""
import re
import numpy as np
import pandas as pd
from itertools import product

AAs = list("ACDEFGHIKLMNPQRSTVWY")

KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "E": -3.5, "Q": -3.5, "G": -0.4,
      "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8,
      "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}

PKA = {"D": 3.65, "E": 4.25, "C": 8.18, "Y": 10.07, "H": 6.00, "K": 10.53, "R": 12.48}

PROTEASES = {
    "neutrophil elastase": r"[AVIL](?![P])",
    "cathepsin G": r"[FYWLM](?![P])",
    "proteinase 3": r"[AV](?![P])",
    "trypsin": r"[KR](?![P])",
    "chymotrypsin": r"[FYW](?![P])",
    "MMP-9 (gelatinase B)": r"G[ILV]",
}

GRAVY_OPTIMUM = -0.3
COMPOSITE_WEIGHTS = {"t_complementarity": 0.35, "t_charge_comp": 0.15, "t_gravy": 0.15,
                      "t_aggregation": 0.15, "t_pI_margin": 0.10, "t_liabilities": 0.10}

# Miyazawa-Jernigan (1996) contact potential, a standard published interfacial/contact
# propensity matrix (substituted here for the per-genome PPI-derived potential).
_MJ_ORDER = list("CMFILVWYAGTSNQDEHRKP")
_MJ_RAW = """
-5.44
-4.99 -5.46
-5.80 -6.56 -7.26
-5.50 -6.02 -6.84 -6.54
-5.83 -6.41 -7.28 -7.04 -7.37
-4.96 -5.32 -6.29 -6.05 -6.48 -5.67
-4.16 -5.55 -6.16 -6.78 -6.80 -6.10 -5.06
-3.42 -4.91 -5.66 -5.83 -6.84 -5.55 -4.66 -4.17
-3.77 -3.94 -4.81 -4.58 -4.91 -4.26 -3.41 -3.01 -2.72
-3.16 -2.57 -3.75 -3.75 -3.78 -3.16 -3.11 -1.55 -2.01 -2.24
-3.11 -3.39 -4.13 -4.08 -4.22 -3.38 -3.29 -1.31 -2.32 -1.66 -1.31
-2.86 -3.03 -3.99 -3.90 -4.03 -3.24 -2.99 -1.62 -1.84 -2.15 -1.48 -1.32
-2.59 -2.95 -3.94 -3.88 -3.99 -3.08 -3.05 -1.31 -1.84 -1.53 -1.38 -1.21 -1.68
-2.85 -3.30 -4.10 -4.12 -4.34 -3.47 -3.11 -1.63 -1.90 -1.83 -1.68 -1.57 -1.71 -1.57
-2.41 -2.57 -3.48 -3.78 -3.60 -2.76 -2.71 -0.90 -1.41 -1.31 -0.95 -0.91 -1.07 -1.10 -0.63
-2.27 -3.03 -3.56 -3.51 -3.52 -2.79 -2.90 -1.14 -1.82 -1.46 -1.42 -1.19 -1.38 -1.43 -1.06 -0.99
-2.16 -2.96 -3.98 -3.71 -3.77 -2.94 -2.99 -1.26 -1.98 -1.98 -1.42 -1.53 -1.77 -1.80 -1.28 -1.32 -1.96
-2.14 -2.44 -3.36 -3.10 -3.16 -2.30 -2.99 -1.53 -1.72 -1.99 -1.23 -1.46 -1.53 -1.59 -1.05 -1.35 -1.56 -1.56
-1.88 -2.37 -3.13 -2.83 -2.90 -2.02 -2.62 -1.10 -1.53 -1.53 -1.03 -0.93 -1.20 -1.22 -0.84 -0.94 -1.06 -0.36 -0.61
-2.30 -2.73 -3.57 -3.52 -3.67 -2.82 -2.89 -1.61 -1.90 -1.64 -1.20 -1.21 -1.41 -1.34 -0.73 -1.07 -1.42 -0.57 -0.81 -1.47
""".split("\n")
_vals = [list(map(float, l.split())) for l in _MJ_RAW if l.strip()]
_MJ = pd.DataFrame(0.0, index=_MJ_ORDER, columns=_MJ_ORDER)
for i, row in enumerate(_vals):
    for j, v in enumerate(row):
        _MJ.iloc[i, j] = v
        _MJ.iloc[j, i] = v
_RAW_POT = -(_MJ.loc[AAs, AAs])  # sign-flipped so HIGHER = more favourable
# The raw MJ scale is dominated by a generic hydrophobic-burial preference that swamps
# residue-specific complementarity (every column's most-favoured loop residue is a large
# aliphatic, regardless of the epitope partner). Column-center and rescale onto a
# log-odds-like footing (mean 0, std ~0.15) so relative, partner-specific preference
# drives sampling/scoring instead of absolute hydrophobicity -- consistent with the
# archived S9 library's complementarity feature (empirical mean 0.16, std 0.12).
_centered = _RAW_POT.sub(_RAW_POT.mean(axis=0), axis=1)
POTENTIAL = _centered / _centered.values.std() * 0.15


def net_charge(seq, pH=7.4):
    q = 0.0
    for a in seq:
        if a in "KRH":
            q += 1.0 / (1.0 + 10 ** (pH - PKA[a]))
        elif a in "DECY":
            q -= 1.0 / (1.0 + 10 ** (PKA[a] - pH))
    q += 1.0 / (1.0 + 10 ** (pH - 8.0))
    q -= 1.0 / (1.0 + 10 ** (3.65 - pH))
    return q


def zone_charge(seq_only):
    """Net charge of an epitope zone from its residue identities (no termini)."""
    q = 0.0
    for a in seq_only:
        if a in "KRH":
            q += 1.0 / (1.0 + 10 ** (7.4 - PKA[a]))
        elif a in "DECY":
            q -= 1.0 / (1.0 + 10 ** (PKA[a] - 7.4))
    return q


def gravy(seq):
    return float(np.mean([KD[a] for a in seq if a in KD]))


def agg_window(seq, w=5):
    if len(seq) < w:
        return gravy(seq)
    return max(float(np.mean([KD[a] for a in seq[i:i + w] if a in KD])) for i in range(len(seq) - w + 1))


def approx_pI(seq):
    """Bisection for the pH at which net_charge == 0."""
    lo, hi = 0.0, 14.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if net_charge(seq, mid) > 0:
            lo = mid
        else:
            hi = mid
    return round((lo + hi) / 2, 2)


def approx_mw(seq):
    MW = {"A": 71.08, "R": 156.19, "N": 114.10, "D": 115.09, "C": 103.14, "E": 129.12,
          "Q": 128.13, "G": 57.05, "H": 137.14, "I": 113.16, "L": 113.16, "K": 128.17,
          "M": 131.19, "F": 147.18, "P": 97.12, "S": 87.08, "T": 101.10, "W": 186.21,
          "Y": 163.18, "V": 99.13}
    return round(sum(MW.get(a, 110.0) for a in seq) + 18.02, 1)


def n_liabilities(loop):
    return int(sum(len(re.findall(pat, loop)) for pat in PROTEASES.values()))


def epitope_order(positions, coord_map):
    pts = np.array([coord_map[p] for p in positions], dtype=float)
    c = pts.mean(axis=0)
    u, s, vt = np.linalg.svd(pts - c)
    proj = (pts - c) @ vt[0]
    return [p for _, p in sorted(zip(proj, positions))]


def assign_partners(loop_len, order):
    if not order:
        return []
    idx = np.linspace(0, len(order) - 1, loop_len)
    return [order[int(round(i))] for i in idx]


def sample_loop(partners, epitope_seq_map, potential, temperature=0.8, rng=None):
    """Softmax-sample one residue per loop position from the potential row
    against the paired epitope residue (Stage 10: registration ensemble)."""
    rng = rng or np.random.default_rng()
    loop = []
    for p in partners:
        e_aa = epitope_seq_map.get(p, "A")
        if e_aa not in potential.columns:
            e_aa = "A"
        row = potential[e_aa].reindex(AAs).values.astype(float)
        w = np.exp(row / temperature)
        w /= w.sum()
        loop.append(rng.choice(AAs, p=w))
    return "".join(loop)


def complementarity(loop, partners, epitope_seq_map, potential):
    vals = [potential.loc[a, epitope_seq_map.get(p, "A")] for a, p in zip(loop, partners)
             if epitope_seq_map.get(p, "A") in potential.columns]
    return float(np.mean(vals)) if vals else 0.0


def generate_candidates(zone_role, epitope_positions, aa_map, coord_map, n_candidates=15,
                          loop_lens=(9, 10, 11, 12, 13), seed=0, potential=None):
    """Stage 10-11: generate N_CANDIDATES cyclic-peptide scaffolds against one
    epitope zone and score them. Returns a per-candidate DataFrame."""
    potential = potential if potential is not None else POTENTIAL
    rng = np.random.default_rng(seed)
    order = epitope_order(epitope_positions, coord_map)
    epitope_seq_map = {p: aa_map.get(p, "A") for p in epitope_positions}
    epi_charge = zone_charge([aa_map.get(p, "A") for p in epitope_positions])
    rows = []
    for i in range(n_candidates):
        loop_len = int(rng.choice(loop_lens))
        partners = assign_partners(loop_len, order)
        loop = sample_loop(partners, epitope_seq_map, potential, rng=rng)
        seq = f"C{loop}CGK"
        comp = complementarity(loop, partners, epitope_seq_map, potential)
        chg = net_charge(seq)
        grav = gravy(loop)
        agg = agg_window(loop)
        pI = approx_pI(seq)
        liab = n_liabilities(loop)
        rows.append(dict(candidate_id=f"{zone_role}-{i:02d}", zone_role=zone_role, sequence=seq,
                          loop=loop, loop_len=loop_len, length=len(seq), mw_Da=approx_mw(seq),
                          pI=pI, gravy=round(grav, 3), net_charge_pH74=round(chg, 2),
                          agg_max_kd_w5=round(agg, 2), n_liabilities=liab,
                          complementarity=round(comp, 3), epitope_charge=round(epi_charge, 2)))
    return pd.DataFrame(rows)


def score_library(df, weights=None):
    """Adds the six declared terms + weighted composite score to a candidate
    dataframe from generate_candidates (or a concatenation of several).
    WEIGHTS (optional) overrides COMPOSITE_WEIGHTS, e.g. for live GUI reranking."""
    weights = weights or COMPOSITE_WEIGHTS
    df = df.copy()
    def mm(x):
        x = np.asarray(x, dtype=float)
        rng_ = x.max() - x.min()
        return (x - x.min()) / rng_ if rng_ > 0 else np.full_like(x, 0.5)

    df["t_complementarity"] = mm(df["complementarity"])
    charge_comp_raw = -np.abs(df["net_charge_pH74"] + df["epitope_charge"])
    df["t_charge_comp"] = mm(charge_comp_raw)
    df["t_gravy"] = 1 - mm(np.abs(df["gravy"] - GRAVY_OPTIMUM))
    df["t_aggregation"] = 1 - mm(df["agg_max_kd_w5"])
    df["t_pI_margin"] = mm(np.abs(df["pI"] - 7.4))
    df["t_liabilities"] = 1 - mm(df["n_liabilities"])
    df["score"] = sum(weights[t] * df[t] for t in weights)
    return df.sort_values("score", ascending=False).reset_index(drop=True)


def scoring_diagnostics(df):
    """Mirrors S12_scoring_diagnostics.csv: per-term range/sd/variance
    contribution/Spearman-vs-composite."""
    from scipy import stats
    rows = []
    for term, w in COMPOSITE_WEIGHTS.items():
        v = df[term].values
        rho, _ = stats.spearmanr(v, df["score"])
        rows.append(dict(term=term, weight=w, term_sd=round(float(np.std(v)), 3),
                          var_contribution=round(float(w ** 2 * np.var(v)), 3),
                          spearman_vs_score=round(float(rho), 3),
                          range=f"{v.min():.2f}-{v.max():.2f}"))
    return pd.DataFrame(rows)
