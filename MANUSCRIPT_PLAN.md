# Manuscript Plan — Peptide-Aptamer Design Tool (computation-only)

A plan to publish the tool in this repository as a peer-reviewed paper with
**no wet-lab work**: all validation is in silico. Written to survive peer
review, so it leads with the honest scope and the evidence needed to defend it.

---

## 0. The one decision that governs everything: what are you claiming?

You cannot claim the tool "finds binders" or "designs working aptamers" —
you have no binding data, and you have said you will generate none. Any
reviewer will reject that claim in one line. So fix the claim *down* to what
the data can support, and build the paper around it:

> **Defensible central claim.** "We present a transparent, genome-agnostic,
> fully-reproducible re-implementation of a published peptide-aptamer
> triage-and-design methodology. It (a) reproduces the source study's scoring
> to within rounding error, (b) generalizes it to arbitrary organisms using
> only public data, and (c) produces candidate rankings that are *concordant
> with independent in-silico predictors*, *discriminate real epitopes from
> decoys*, and are *robust to methodological parameter choices*."

That is a **methods / software paper with an in-silico benchmark**, not a
discovery paper. Everything below serves that claim. The three italicized
items are the work you still have to do — without them this is only a
software description (fine for JOSS, thin for a "research paper").

### The circularity trap — read this before writing a word
The README's headline evidence (`Pearson r = 0.96`, triage residual `1.5e-4`)
is a **reconstruction**: the weights were fit by least-squares *against the
very tables they then reproduce*. That is in-sample fit, not validation. It
demonstrates **fidelity to the source method** (a legitimate and worth-stating
point), but it says nothing about whether the method is *correct*. In the
manuscript:
- Call it **"fidelity to the source methodology,"** never "validation" or
  "accuracy."
- Report it in Methods (provenance), not in Results as a performance metric.
- Never put r = 0.96 in the abstract as if it were predictive performance.

Getting this framing right is the difference between "accept with minor
revisions" and "the central claim is circular — reject."

---

## 1. Target venue (pick one, don't survey)

| Option | Fit | Claim it supports |
|---|---|---|
| **Bioinformatics (OUP) — Application Note** (recommended) | Best fit: a tool + public-data pipeline + a compact benchmark. 2-page limit forces honest scope. | Software + reproducibility + light benchmark |
| **BMC Bioinformatics / PeerJ (Software article)** | More room for the full in-silico benchmark and sensitivity analyses. | Software + fuller benchmark |
| **JOSS** | Only if you drop the research framing entirely. Reviews code/docs, not scientific validity. No benchmark required — but it is explicitly *not* a research paper. | Software existence only |
| **F1000Research** | Open post-publication review; tolerant of methods/negative framing. Good fallback. | Software + benchmark, transparent limitations |

**Recommendation:** draft for **Bioinformatics Application Note** first; if the
benchmark grows past two pages, redirect to **BMC Bioinformatics / PeerJ**
without rewriting the science. Avoid high-impact "discovery" journals — they
will (correctly) ask for wet-lab binders.

---

## 2. Working title

> **PepAptamer: a genome-agnostic, reproducible pipeline for peptide-aptamer
> antigen triage and candidate design from public sequence and structure data**

Avoid "accurate," "optimal," "de novo binder design," or anything implying
experimental success.

---

## 3. Abstract skeleton (structured, ~200 words)

- **Motivation.** Peptide-aptamer design methodologies are often bespoke,
  manually curated, and tied to a fixed antigen panel, which makes them hard
  to reproduce or re-apply to a new organism.
- **Results.** We re-implement a published 6-antigen triage-and-design SOP as
  an open, parameter-exposed pipeline driven entirely by live UniProt and
  AlphaFold-DB queries. The scoring reproduces the source method to within
  rounding error (provenance check). On an independent in-silico benchmark the
  rankings are concordant with orthogonal predictors (docking/aggregation/
  cross-reactivity), separate annotated epitopes from matched decoys
  (report AUROC), and are stable across the methodological parameter grid.
- **Availability.** Streamlit app + CLI, open source, one-command reproduction.
- **Limitations (one sentence, in the abstract).** The pipeline performs
  computational triage and design only; it does not predict binding affinity
  and is not a substitute for experimental validation.

Putting the limitation in the abstract is a credibility signal, not a weakness.

---

## 4. Section-by-section outline

### 4.1 Introduction
- Peptide aptamers as affinity reagents; why a reproducible, organism-agnostic
  pipeline matters.
- The reproducibility gap: bespoke per-study scoring, manual antigen panels,
  weights/thresholds not published in machine-usable form.
- State the contribution precisely: *re-implementation + generalization +
  in-silico benchmarking of an existing methodology*, not a new design
  algorithm and not experimental validation.
- End with the explicit scope sentence (no binding prediction, no wet lab).

### 4.2 Methods
Four subsections mirroring the modules — describe each as a *method*, with
every heuristic's provenance and every approximation named:

1. **Antigen triage** (`antigen_triage.py`). Five weighted criteria; UniProt
   REST source; the weight/threshold *recovery* procedure (least-squares vs.
   the archived source table) described honestly as reconstruction of the
   source method, with the residual reported as a fidelity figure.
2. **Surface & epitope zoning** (`surface_zoning.py`). AlphaFold model →
   per-residue relative SASA (Shrake-Rupley), Kyte-Doolittle topology,
   exposure filtering, two-zone clustering with the 3D centroid-separation
   gate and the distance-threshold robustness grid.
3. **Candidate generation & scoring** (`design_score.py`). Softmax sampling
   over the **Miyazawa-Jernigan** contact potential (state plainly this
   *substitutes* for the source study's per-genome PPI-derived potential — an
   approximation, not an equivalence); six composite terms with recovered
   weights.
4. **Verification battery** (`verify.py`). Composition-matched null models
   (permutation / background-frequency / epitope-composition) with empirical
   p-values; k-mer cross-specificity; homodimer self-association proxy.

Then a **"Scope and approximations"** paragraph consolidating: MJ-potential
substitution, fixed protease/liability list, no live human-proteome
cross-reactivity DB, no docking/MD. (This already exists in the code comments
and README — lift it verbatim; it is one of the paper's strengths.)

### 4.3 In-silico benchmark design (the new work — see §5)
A short, pre-specified evaluation protocol. Pre-register the metrics and
decoy construction *before* running, and say so.

### 4.4 Results
- **Fidelity to the source method** (provenance, not performance).
- **Benchmark 1 — orthogonal-predictor concordance.**
- **Benchmark 2 — epitope vs. decoy discrimination (AUROC).**
- **Benchmark 3 — retrospective recovery** (if any literature positives exist).
- **Robustness / sensitivity** across the parameter grids the GUI exposes.
- **Scalability** across N organisms (runtime, GO/CONDITIONAL/NO-GO rates).
- The *Klebsiella pneumoniae* vs. *Homo sapiens* run as a worked example /
  case study (illustrative, labelled as such — not evidence of correctness).

### 4.5 Discussion
- What the concordance/decoy results do and do not license you to say.
- Where the MJ substitution and fixed liability list most limit transfer.
- Honest statement that experimental validation is the necessary next step,
  and what a minimal validation experiment would look like (so a wet-lab group
  could pick it up).

### 4.6 Availability & reproducibility
Repo URL, licence, Zenodo DOI for the archived release, one-command
reproduction (`run_testcase.py`), pinned environment, and the exact UniProt/
AlphaFold access dates (live endpoints drift — see §7).

---

## 5. The in-silico validation you still need to do

Without wet lab, **construct validity** comes from agreement with *independent*
computational references and from discrimination tests. Do these three; each
is runnable with the tool plus free tools, no new chemistry.

**Benchmark 1 — Orthogonal-predictor concordance (construct validity).**
Show the tool's internal heuristics agree with established *independent*
predictors it does not itself use:
- Aggregation term vs. **CamSol / TANGO / AGGRESCAN**.
- Complementarity/interface score vs. an external docking score
  (**HADDOCK**, **Rosetta FlexPepDock**, or **AlphaFold-Multimer / AF3** ipTM)
  for a sample of top vs. bottom candidates.
- Cross-specificity k-mer flag vs. a proper human-proteome BLAST/MMseqs2 search.
- Report Spearman ρ per term with CIs. Pre-specify which terms you expect to
  correlate and which you don't (negative controls matter).

**Benchmark 2 — Epitope-vs-decoy discrimination (the key quantitative result).**
Construct matched decoys and show the pipeline separates real from fake:
- *Positive set:* surface/exposed, annotated-epitope or experimentally-known
  surface regions (from IEDB, UniProt topology, or the source study).
- *Decoy set:* buried regions, scrambled-sequence epitopes, and
  composition-matched random surface patches.
- Metric: **AUROC / precision-recall** for zone selection and for candidate
  ranking. This is the single most persuasive simulation-only number you can
  report, because it needs no binding data — only a labelled contrast.

**Benchmark 3 — Retrospective recovery (strongest if available).**
If the source 6-antigen study (or IEDB/literature) reports *known* good
epitopes or peptide binders, run the pipeline blind and ask: does it rank the
known-good ones above background? Report enrichment (e.g. fraction of known
positives in the top decile vs. expected). If no literature positives exist,
say so and lean on Benchmarks 1–2.

**Supporting analyses (mostly already in the code):**
- **Sensitivity.** Use the built-in weight-perturbation sweep and
  zone-robustness grid to show conclusions don't hinge on one threshold.
- **Scalability.** Run across ~20–50 organisms; report runtime and verdict
  distributions — demonstrates "genome-agnostic" is real, not asserted.
- **Null calibration.** Confirm the empirical p-values are calibrated (scramble
  a true-null input and check the p-value distribution is ~uniform).

---

## 6. Figures and tables (target: 4 figures, 2 tables)

- **Fig 1.** Pipeline schematic (4 stages, data sources, parameter entry points).
- **Fig 2.** Benchmark 2 — ROC/PR curves for epitope-vs-decoy discrimination.
- **Fig 3.** Benchmark 1 — concordance scatter/heatmap (internal terms vs.
  orthogonal predictors), with ρ and CIs.
- **Fig 4.** Robustness: sensitivity sweep + zone-separation robustness grid.
- **Table 1.** Scoring provenance — recovered weights/thresholds and residuals
  (the fidelity check, clearly labelled as reconstruction).
- **Table 2.** Scalability — per-organism runtime and triage-verdict counts.
- **Supplementary.** The *K. pneumoniae* worked example in full; decoy
  construction details; environment/version pins; access dates.

---

## 7. Reproducibility threats to close before submission

These are specific to *this* tool and reviewers of a computational paper will
probe them:

- **Live endpoints are non-deterministic.** UniProt/AlphaFold content changes
  over time, and the GUI caches results for 1 h. A paper's results must be
  frozen: archive the exact query responses used for every reported number
  (cache them to disk, deposit with the Zenodo release), and report access
  dates. Otherwise the paper is not reproducible by definition.
- **Seed control.** The softmax sampling and null models use RNG. Fix and
  report all seeds; show at least one result's stability across seeds.
- **Stochastic candidate library.** Report whether rankings are seed-stable;
  if not, report over multiple seeds with dispersion.
- **Dependency pinning.** `freesasa`/`biotite` build quirks (noted in README)
  must be pinned; ship a lockfile and ideally a container for the archived
  release.
- **No test of the fitted weights out-of-sample.** You fit weights to one
  study's tables. State clearly you have *not* shown they transfer to a second
  independent study's scores (you have none) — do not imply generalization of
  the *weights*, only of the *pipeline*.

---

## 8. Limitations section — write it in full, don't hedge it away

A strong, explicit limitations section is what lets a reviewer accept a
simulation-only paper. Cover, plainly:
1. No binding-affinity prediction and no experimental validation; outputs are
   triage/design hypotheses.
2. Fidelity ≠ correctness: reproducing the source scores does not establish the
   source method is right.
3. MJ-potential substitution and fixed liability list are approximations that
   may not transfer across organisms.
4. k-mer cross-reactivity is a lightweight proxy, not a full human-proteome
   off-target screen.
5. Benchmark decoys are a proxy for true negatives; concordance with other
   predictors is not ground truth (predictors can be jointly wrong).
6. Dependence on AlphaFold model quality (pLDDT) and on annotation
   completeness in UniProt, which varies by organism.

---

## 9. Suggested timeline / task order

1. **Freeze inputs** — cache and archive all UniProt/AlphaFold responses; pin
   env; set seeds. (Reproducibility foundation — do first.)
2. **Build decoy sets and run Benchmark 2** (highest-value number).
3. **Run Benchmark 1** against 1–2 orthogonal predictors you can install
   freely (CamSol/AGGRESCAN + one docking score).
4. **Benchmark 3** only if literature positives exist; otherwise skip and say so.
5. **Scalability + sensitivity** runs (mostly existing code).
6. Draft Methods from code/README (already most-written), then Results, then
   Introduction/Discussion.
7. Deposit release on Zenodo; fill Availability with the DOI.

---

## 10. Bottom line

The tool is publishable **computation-only** — but as a *reproducible-methods /
software paper with an in-silico benchmark*, under a claim scoped to triage,
design, concordance, and robustness. The work that turns the current repo
(software + one case study) into a *research paper* is Benchmarks 1–2
(and 3 if possible) plus input-freezing for reproducibility. Report the
r = 0.96 as fidelity to the source method, never as accuracy, and the central
claim holds up.
