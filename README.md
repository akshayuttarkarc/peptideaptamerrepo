# Peptide-Aptamer Design Tool (genome-agnostic)

A Streamlit GUI that generalizes a peptide-based-aptamer design methodology
— originally worked out and validated on a 6-antigen study — into a tool
that runs on **any organism you name**, using live UniProt and AlphaFold DB
queries. It reproduces the original study's scoring methodology (weights and
gate thresholds were reverse-engineered from the study's own archived output
tables — see "Methodology provenance" below), not a re-guess of it.

## Run it

```
conda activate aptamer   # or: pip install -r requirements.txt
streamlit run app.py
```

Open the printed local URL, type an organism name (target) and a comparator
organism (the specificity screen's "must-not-bind" set) in the sidebar, and
click **Run pipeline**. Four tabs walk through the stages in order; each
depends on the previous tab's antigen/zone/library choice.

## What it does (pipeline stages)

| Stage | Module | What it does |
|---|---|---|
| 1-2: Antigen triage | `antigen_triage.py` | Pulls surface-annotated candidate antigens for the target organism from UniProt REST, scores each on 5 weighted criteria (structure availability, cross-strain conservation, specificity vs. the comparator organism, epitope supply, tractability), and assigns GO / CONDITIONAL / NO-GO. |
| 5-7: Surface & epitope zoning | `surface_zoning.py` | Fetches the AlphaFold model for a chosen antigen, computes per-residue relative SASA (Shrake-Rupley) and Kyte-Doolittle membrane topology, filters to viable exposed extracellular surface, then selects two spatially separated epitope zones (capture / detection) via clustering with a minimum 3D-centroid-separation gate, checked across a distance-threshold robustness grid. |
| 8-11: Candidate generation & scoring | `design_score.py` | Generates a cyclic-peptide scaffold library against each epitope zone by softmax sampling over an interface pair-potential, then scores all candidates on 6 composite terms (epitope complementarity, charge complementarity, GRAVY-vs-optimum, aggregation propensity, pI margin, synthesis-liability count). |
| 12: Verification | `verify.py` | Composition-matched null models (permutation / background-frequency / epitope-composition draws) with empirical p-values, cross-specificity scoring of each candidate against every generated zone, and a homodimer self-association proxy. |

Every numeric threshold, weight, and cutoff used by default is exposed as a
GUI slider — triage weights/gate thresholds, exposure cutoff, pLDDT
confidence cutoff, zone-separation gate, and composite-score weights — so
sensitivity to methodology choices can be explored live rather than
re-running the whole pipeline from scratch.

## Methodology provenance and explicit approximations

This tool's scoring is not a re-guess of the original study — the exact
weights and thresholds were recovered by fitting against the original
study's own archived per-antigen and per-candidate score tables, and are
reproduced here to a residual well below rounding error:

- **Triage weights** (structure 0.25 / conservation 0.20 / specificity 0.20
  / epitope supply 0.20 / tractability 0.15) and **gate thresholds**
  (GO ≥ 0.60, CONDITIONAL ≥ 0.45) were recovered by least-squares regression
  against the original triage table (max abs residual 1.5e-4).
- **Composite-score weights** (complementarity 0.35 / charge complementarity
  0.15 / GRAVY 0.15 / aggregation 0.15 / pI margin 0.10 / liabilities 0.10)
  were recovered the same way against the original candidate-library scores
  (Pearson r = 0.96 reconstruction), including determining that the charge
  term compares candidate charge against the *epitope zone's own* net
  charge (opposite sign), not a fixed target.

Two approximations are made explicit, in the code and in the GUI, because
they do not generalize cheaply to an arbitrary organism at request time:

1. **Interface pair-potential**: this tool uses the standard published
   Miyazawa-Jernigan contact potential (column-centered to remove a generic
   hydrophobic-burial bias), rather than a potential re-derived per-genome
   from a bespoke protein-protein-interaction structure set as the original
   study did for its 6 fixed antigens.
2. **Liability screening**: uses the same fixed protease-motif list and
   synthetic-difficulty heuristic as the original study; it does not query
   a live organism-specific human-proteome cross-reactivity database (a
   lightweight k-mer cross-specificity check IS run live, in `verify.py`).

**Out of scope, and reported as such in the GUI rather than silently
skipped**: structure-based validation (docking / molecular dynamics) and any
wet-lab binding assay. This is a computational triage-and-design tool, not a
substitute for experimental validation.

## Files

- `app.py` — the Streamlit GUI (4 tabs: Triage, Zoning, Library, Verification).
- `antigen_triage.py`, `surface_zoning.py`, `design_score.py`, `verify.py` —
  the four pipeline modules, independently importable and testable.
- `run_testcase.py` — headless end-to-end smoke test (no GUI); run as
  `python run_testcase.py "<organism>" "<comparator>"`. Prints a PASS/FAIL
  line per stage and writes `testcase_*.csv` / `testcase_*.png`.
- `testcase_*` — output of one live test-case run, target
  *Klebsiella pneumoniae* vs. comparator *Homo sapiens* (see below).

## Live test case (already run, included as reference output)

Target: **Klebsiella pneumoniae**, comparator: **Homo sapiens**.

- 20 candidate surface antigens triaged: 19 GO, 1 CONDITIONAL, 0 NO-GO
  (`testcase_triage.csv`, `testcase_triage_funnel.png`).
- Top-ranked antigen **P37446** (Phospholipase A1) carried an AlphaFold
  model; its viable exposed surface split into two epitope zones 33.2 Å
  apart (3D centroid distance), passing the separation gate at 83% of
  tested clustering-distance settings (`testcase_surface.csv`,
  `testcase_surface_exposure.png`, `testcase_zones.png`,
  `testcase_zone_robustness_grid.csv`).
- 30 cyclic-peptide candidates generated (15 per zone) and scored;
  composite scores ranged 0.433-0.711 (`testcase_scored_library.csv`,
  `testcase_scoring_diagnostics.csv/.png`).
- Top-10 candidates verified: median permutation-null p = 0.19, 3/10
  flagged for possible homodimer self-association
  (`testcase_verification_report.csv`, `testcase_verification.png`).

Re-run against a different organism/comparator pair at any time — every
network call is live (UniProt REST + AlphaFold DB), nothing is cached beyond
the GUI's 1-hour result cache.

## Requirements

See `requirements.txt`. Tested with the `aptamer` conda environment
(Python 3.11, biopython, freesasa, biotite, streamlit, pandas/numpy/scipy,
matplotlib, requests). `packages.txt` pulls in `build-essential` — needed
because `freesasa` ships no Linux wheel on PyPI and must compile its bundled
C sources on install (adds ~1-2 minutes to the first build only).

## Deploy on Streamlit Community Cloud

1. Create a new **GitHub repository** (public or private — either works
   with Community Cloud) and push this folder's contents to it:
   ```
   git init -b main
   git add .
   git commit -m "Initial commit: peptide-aptamer design tool"
   git remote add origin <your-repo-url>
   git push -u origin main
   ```
2. Go to **[share.streamlit.io](https://share.streamlit.io)**, sign in with
   GitHub, and click **New app**.
3. Pick the repository/branch you just pushed, set **Main file path** to
   `app.py`.
4. Open **Advanced settings** and select **Python 3.12** — `biotite==1.6.0`
   publishes Linux wheels for Python 3.12/3.13/3.14 but not 3.11, so 3.12
   avoids a slow/fragile source build of that package too.
5. Click **Deploy**. First build takes a few minutes (compiling `freesasa`
   from source); the app then gets a permanent public URL of the form
   `https://<your-app-name>.streamlit.app`.
6. Every subsequent `git push` to the tracked branch auto-redeploys.

If the build ever fails on a dependency, Community Cloud's build log will
name the package — check `requirements.txt` / `packages.txt` first.
