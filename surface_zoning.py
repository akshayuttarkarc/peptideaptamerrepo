"""Stage 5-7 of the peptide-aptamer SOP, made genome-agnostic.

Fetches an AlphaFold model for a chosen antigen, computes per-residue relative
SASA (Shrake-Rupley) and a Kyte-Doolittle-based membrane-topology call, filters
to the viable extracellular surface, then selects two spatially separated
epitope zones (capture / detection) by hierarchical clustering with a >=20 A
3D-centroid-separation gate, checked for robustness across a small parameter
grid (mirrors S7_gate_G1_zones.csv / fig3_zones.png).
"""
import io
import warnings
import numpy as np
import pandas as pd
import requests
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist, squareform
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1

warnings.filterwarnings("ignore")

ALPHAFOLD_API = "https://alphafold.ebi.ac.uk/api/prediction/{}"

KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "E": -3.5, "Q": -3.5, "G": -0.4,
      "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8,
      "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
TIEN_MAX = {"A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0, "E": 223.0, "Q": 225.0,
            "G": 104.0, "H": 224.0, "I": 197.0, "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0,
            "P": 159.0, "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0}

EXPOSURE_CUTOFF = 0.25
PLDDT_CONFIDENT = 70.0
SEP_GATE_A = 20.0


def three_to_one(res):
    return protein_letters_3to1.get(res.get_resname().strip().upper(), "X")


def fetch_alphafold_model(accession, timeout=30):
    """Returns (pdb_text, meta_dict) for the latest AlphaFold model of ACCESSION, or (None, None)."""
    r = requests.get(ALPHAFOLD_API.format(accession), timeout=timeout)
    if r.status_code != 200 or not r.json():
        return None, None
    meta = r.json()[0]
    pdb_url = meta.get("pdbUrl")
    if not pdb_url:
        return None, meta
    pr = requests.get(pdb_url, timeout=timeout)
    if pr.status_code != 200:
        return None, meta
    return pr.text, meta


def load_structure(pdb_text):
    st = PDBParser(QUIET=True).get_structure("x", io.StringIO(pdb_text))
    model = st[0]
    chain = list(model)[0]
    residues = [r for r in chain if r.id[0] == " " and "CA" in r]
    return residues, model


def kd_topology(seq, tm_ranges, window=19):
    """Classify each position as 'membrane' (inside a UniProt TM annotation, or
    a strong hydrophobic KD window if no TM annotation exists) or, for the
    remainder, alternate 'extracellular'/'periplasmic' by TM-segment parity
    (the standard beta-barrel assumption: odd inter-TM spans face out)."""
    n = len(seq)
    labels = ["extracellular"] * n
    if tm_ranges:
        segs = sorted(tm_ranges)
        for (s, e) in segs:
            for i in range(max(0, s - 1), min(n, e)):
                labels[i] = "membrane"
        # assign parity to inter-segment spans
        boundaries = [0] + [x for seg in segs for x in seg] + [n]
        side = "extracellular"
        prev_end = 0
        for (s, e) in segs:
            for i in range(prev_end, max(0, s - 1)):
                labels[i] = side
            side = "periplasmic" if side == "extracellular" else "extracellular"
            prev_end = e
        for i in range(prev_end, n):
            labels[i] = side
    else:
        # no TM annotation: use a hydropathy sliding window: hydrophobic run -> membrane,
        # otherwise treat as extracellular (this branch is used for secreted/surface proteins).
        half = window // 2
        for i in range(n):
            lo, hi = max(0, i - half), min(n, i + half + 1)
            seg = [KD.get(a, 0) for a in seq[lo:hi]]
            if np.mean(seg) > 1.6:
                labels[i] = "membrane"
    return labels


def compute_surface(accession, sequence, tm_ranges, exposure_cutoff=EXPOSURE_CUTOFF,
                      plddt_thresh=PLDDT_CONFIDENT):
    """Stage 5-6: fetch structure, compute rSASA + topology + pLDDT, return a
    per-residue dataframe indexed like S4_surface_patches.csv."""
    pdb_text, meta = fetch_alphafold_model(accession)
    if pdb_text is None:
        return None, meta
    residues, model = load_structure(pdb_text)
    ShrakeRupley(n_points=960).compute(model, level="R")
    topo = kd_topology(sequence, tm_ranges)
    rows = []
    coord_map = {}
    for r in residues:
        pos = r.id[1]
        aa = three_to_one(r)
        mx = TIEN_MAX.get(aa)
        rsasa = round(r.sasa / mx, 3) if mx else np.nan
        plddt = float(r["CA"].get_bfactor())
        top = topo[pos - 1] if 0 <= pos - 1 < len(topo) else "extracellular"
        exposed = rsasa is not None and not np.isnan(rsasa) and rsasa >= exposure_cutoff
        conf_ok = plddt >= plddt_thresh
        viable = exposed and (top == "extracellular") and conf_ok
        rows.append(dict(uniprot_pos=pos, aa=aa, sasa_A2=round(r.sasa, 1), rsasa=rsasa,
                          topology=top, plddt=round(plddt, 1), model_conf_ok=conf_ok,
                          exposed=exposed, viable=viable))
        cb = r["CB"] if "CB" in r else r["CA"]
        coord_map[pos] = cb.coord
    df = pd.DataFrame(rows)
    return df, dict(meta=meta, coord_map=coord_map)


def cluster_patches(viable_df, coord_map, dist_thresh=12.0, min_size=6):
    """Ward-link the viable exposed residues in 3D and return cluster labels."""
    positions = viable_df["uniprot_pos"].tolist()
    if len(positions) < 2 * min_size:
        return {}
    coords = np.array([coord_map[p] for p in positions])
    Z = linkage(coords, method="ward")
    labels = fcluster(Z, t=dist_thresh, criterion="distance")
    clusters = {}
    for p, lab in zip(positions, labels):
        clusters.setdefault(lab, []).append(p)
    return {k: v for k, v in clusters.items() if len(v) >= min_size}


def pick_two_zones(clusters, coord_map):
    """Select the pair of clusters with the largest 3D centroid separation."""
    if len(clusters) < 2:
        return None
    centroids = {k: np.mean([coord_map[p] for p in v], axis=0) for k, v in clusters.items()}
    keys = list(centroids.keys())
    best = None
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            d = float(np.linalg.norm(centroids[keys[i]] - centroids[keys[j]]))
            if best is None or d > best[0]:
                best = (d, keys[i], keys[j])
    return best


def two_zone_selection(viable_df, coord_map, dist_grid=(8, 10, 12, 14, 16, 20), min_size=5,
                         sep_gate=SEP_GATE_A):
    """Stage 7: robustness grid over the clustering distance threshold. Returns
    (best_result, grid_summary_df). best_result is None if the gate never passes."""
    grid_rows = []
    passing = []
    for dt in dist_grid:
        clusters = cluster_patches(viable_df, coord_map, dist_thresh=dt, min_size=min_size)
        pick = pick_two_zones(clusters, coord_map)
        ok = bool(pick and pick[0] >= sep_gate)
        grid_rows.append(dict(dist_thresh=dt, n_clusters=len(clusters),
                               sep_3D_centroid_A=round(pick[0], 1) if pick else None, passes_gate=ok))
        if ok:
            passing.append((dt, clusters, pick))
    grid_df = pd.DataFrame(grid_rows)
    frac_pass = grid_df["passes_gate"].mean()
    if not passing:
        return None, grid_df, frac_pass
    # choose the passing setting whose separation is closest to the median passing separation (stable pick)
    seps = [p[2][0] for p in passing]
    med = np.median(seps)
    dt, clusters, pick = min(passing, key=lambda p: abs(p[2][0] - med))
    zone_a, zone_b = clusters[pick[1]], clusters[pick[2]]
    result = dict(dist_thresh=dt, capture_positions=sorted(zone_a), detection_positions=sorted(zone_b),
                  sep_3D_centroid_A=pick[0])
    return result, grid_df, frac_pass
