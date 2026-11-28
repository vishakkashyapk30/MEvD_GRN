# Plan: can MeVD-GRN be made to use ATAC? (sparse autoencoders, modality-specific unlearning) — 28 Nov 2026

Literature and full experiment protocols: `docs/reference/lit_survey/atac_utilisation_2026-11-28.md` (every citation
checked against a primary source; four items marked UNVERIFIED there).

## 1. The question, split in two
Every test so far shows no ATAC contribution (table below). Two explanations predict this, and they need different
work:

| Hypothesis | Meaning | What helps |
|---|---|---|
| **H-use** | ATAC carries label signal beyond RNA, but the model does not learn it (modality imbalance, an RNA/Geneformer/hub shortcut wins) | balancing, shortcut unlearning, SAE-guided feature ablation |
| **H-signal** | ATAC carries no extra signal for these labels under hub control (ChIP/KO links, within-TF ranking) | nothing in training; a different evaluation stratum or claim |

Sparse autoencoders and modality-specific unlearning only help under H-use. The plan therefore runs cheap tests that
separate the two first (phase 0), and spends GPU time on new training methods only if H-use survives.

## 2. Evidence so far

| Test | Full | ATAC removed | ATAC shuffled |
|---|---|---|---|
| MeVD-GRN, BEAR-GRN ChIP, caliper AUROC (9 datasets, seeds 42-44) | 0.523 | 0.521 | 0.522 |
| MeVD-GRN, scMultiomeGRN benchmark, AUPR | 0.935 | 0.935 | 0.935 |
| scMultiomeGRN (official code), its own 12 cell types, AUPR | 0.919 | 0.916 (RNA-only variant) | 0.918 |
| LINGER re-run, caliper AUROC (4 runs, 3 datasets) | 0.520 | 0.522 (randomised) | 0.522 (peaks) |

- **Field agrees:** BEAR-GRN (Nat Commun 2026) concludes current methods are "predominantly RNA-driven, with
  chromatin accessibility contributing limited independent signal"; geneRNIB and GRETA (preprints) report the same.
- **Where ATAC can carry its own signal in MeVD-GRN:** most ATAC inputs (regulatory potential, promoter openness) are
  target-level, so they shift a gene's score equally for every TF and largely cancel in within-TF, hub-matched ranking
  (openness tracks target degree). Only the motif-in-accessible-peak pair features are TF-specific.

## 3. The advisor's point: does scMultiomeGRN use ATAC well?
Read from the paper itself (Xu et al., NAR 2025, doi:10.1093/nar/gkaf138):
- Its ablation compares the full model with "two independent graph-based models", one per modality. Removing a branch
  also removes half the encoder and leaves the cross-modal attention with nothing to combine, so the comparison does
  not isolate ATAC information. Numbers in the text are KL divergences only (0.7410 and 0.8572 single-omics vs 1.7182
  combined); AUROC/AUPR are bars in Fig. 3, for lymphoid cells.
- ATAC is never fully removed: the message-passing graph and the ground truth are both built from FIMO motif hits in
  ATAC peaks, in every variant. RNA is never fully removed either: RNA co-expression histograms enter every modality's
  messages as edge features (Eq. 3).
- Our controlled test runs on the paper's own data (9 fetal-lung and 3 hematopoiesis cell types) with the official
  code and the architecture unchanged: shuffling its ATAC node features gives 0.918 vs 0.919 AUPR (paired difference
  -0.0003, p = 0.43 over the 12 cell types). Even the paper-style RNA-only variant is not significantly lower (0.916,
  -0.003, p = 0.24). The small RNA-only gap disappears when shuffled ATAC fills the branch, so what there is of it is
  an architecture effect, not ATAC information (docs/results/scmgrn/final/official_vs_scmultiomegrn.md).
- Fair summary for the advisor: scMultiomeGRN needs its ATAC branch to exist, but not the ATAC values in it; the only
  ATAC it demonstrably uses is the ATAC-derived graph, which is also its ground truth.

## 4. Phase 0 — separate H-use from H-signal (CPU, about 2 days)

**E1. Nested ATAC ablation in the simple models** (rank 1; minutes per dataset). Same folds, negatives and seeds
42-44 as the simple-model tables; new feature sets in `scripts/bear/25_bear_simple_models.py`:
`rna` (pearson, GRNBoost2, RNA summaries, Geneformer cosine; 9 features), `rna+atac` (= `data`, 19), `atac` (10),
`motif` (the 3 TF-specific motif features), and `rna+atac_shuffled` (ATAC columns permuted across genes).
- Success, fixed in advance: `rna+atac` beats `rna` by >= 0.005 caliper pair-win rate with the paired bootstrap 95%
  interval excluding 0 (scripts/bear/29), or `atac` alone reaches >= 0.52.
- If it fails: ATAC carries no learnable hub-controlled signal even for flexible models (gradient boosting, MLP);
  H-signal is the working conclusion and phases 1-2 are not run.

**E3. Score where ATAC should matter** (rank 2; no retraining). Rescore the existing MeVD-GRN full / removed /
shuffled networks on BEAR-GRN's cell-type-exclusive and core ground truths (already in the data for the human sets)
and, if peak coordinates can be attached, on distal (> 10 kb) links. Success: full minus shuffled >= 0.01 caliper,
interval excluding 0, >= 200 links per stratum.

## 5. Phase 1 — can MeVD-GRN use ATAC at all? (positive control; 2-6 GPU-hours)

**E2. Semi-synthetic injected ATAC signal.** Add to the labels a TF-specific, degree-independent signal readable only
from the motif-in-accessible-peak features (or simulate with scMultiSim, Nat Methods 2025, which has an adjustable
chromatin effect). Train MeVD-GRN full vs ATAC-shuffled. Success: full minus shuffled >= 0.05 on the injected part,
all 3 seeds.
- If MeVD-GRN fails here, the architecture cannot use ATAC: fix that first (early fusion of ATAC with the pair
  decoder; an ATAC-only auxiliary head) before any training trick.
- If it passes but phase 0 failed: the model can use ATAC, the data just do not reward it (clean H-signal result
  for the paper).

## 6. Phase 2 — make it use ATAC (only if E1 or E3 passes; 20-40 GPU-hours)
Each arm is also run with ATAC shuffled; a gain counts only if it disappears under the shuffle (otherwise it is a
regularisation effect, not ATAC use). Success: >= 0.01 caliper gain and a full-minus-shuffled gap >= 0.01.

1. **Modality balancing** (greedy-learning fixes): modality dropout (ModDrop) plus an ATAC-only auxiliary head; soft
   re-initialisation of the dominant RNA/Geneformer encoder; gradient modulation (OGM-GE / AGM), which needs
   per-modality heads.
2. **Shortcut unlearning** (the workable form of "modality-specific unlearning"; the literature's "multimodal
   unlearning" means deleting data for privacy, MultiDelete ECCV 2024, MANU ACL 2025): product-of-experts / RUBi
   with a frozen RNA + hub expert, so the main model is trained on what that expert cannot explain; concept erasure
   (LEACE) of the RNA/hub direction from the hidden state, then last-layer retraining on hub-matched pairs (DFR).
   Caveat: if openness correlates with degree, erasing degree also erases ATAC's usable part.
3. **SAE-guided shortcut ablation:** train a TopK sparse autoencoder on MeVD-GRN's pair representations, find
   features that track hub degree or Geneformer gene identity, ablate them and retrain the head (the SHIFT recipe of
   Sparse Feature Circuits, ICLR 2025). No paper has yet used an SAE to fix modality under-use; this would be new.

## 7. Diagnostics, run alongside (1-3 GPU-hours)
**E5.** Linear probes on MeVD-GRN's hidden states: can ATAC inputs (openness, motif scores) be decoded from them, and
does the decoded part predict links beyond RNA? Separates "never learned" from "learned but unused". An SAE adds
interpretable features but does not reliably beat linear probes (Kantamneni et al., ICML 2025; AxBench, ICML 2025),
so the probe comes first and the SAE is optional.

## 8. Decision tree and timeline

| Week | Work | Gate |
|---|---|---|
| 1 | E1 (CPU) + E3 (rescoring) + E5 probes | E1 or E3 passes -> H-use alive |
| 1-2 | E2 positive control | passes -> architecture can use ATAC |
| 2-4 | Phase 2 arms, 3 seeds, 9 datasets, each with an ATAC-shuffled twin | gain that vanishes under shuffle |
| any | If phase 0 fails: write the H-signal result (no hub-controlled ATAC signal; positive control shows the model could use it) | — |

Either outcome gives a paper contribution: a method that makes ATAC count under hub control, or a controlled
demonstration that, on current benchmarks, ATAC adds no signal beyond RNA once hubs are controlled.

## 9. Risks
- Small effects: ATAC differences so far are <= 0.003; every comparison uses the paired TF bootstrap
  (scripts/bear/29) and its pre-set threshold.
- Hub leakage through ATAC: openness tracks degree, so any "ATAC gain" must survive the caliper and covariate-adjusted
  tests, not only plain AUROC.
- Circular ground truths: the scMultiomeGRN benchmark's labels are built from ATAC motifs; ATAC claims rest on
  BEAR-GRN.
