# Plan to review: make MeVD-GRN use cell-type-specific ATAC (pair-specific features, cross-cell-type test) — draft 28 Nov 2026

Status: draft for discussion. Nothing here starts until the running work is scored (LINGER K562 full/randomised,
the 27 per-TF ranking-loss units, simple models on seeds 42-44, the TF-level bootstrap). All compute on Ada (batch
jobs, ada-gw2), zero test→train leakage, same folds / negatives / seeds 42-44 as the current tables.

Related: `docs/plans/atac_utilisation_plan_2026-11-28.md` (H-use vs H-signal, unlearning / SAE arms),
`docs/reference/lit_survey/atac_utilisation_2026-11-28.md`.

---

## 1. Why this plan

**What BEAR-GRN found (Nat Commun 2026, read from the paper):**
- Methods are "predominantly RNA-driven"; mismatched ATAC from another cell type barely changes accuracy for most
  methods. Only LINGER is clearly sensitive, and that sensitivity does not translate into higher accuracy.
- The best methods use motifs *continuously inside training* (LINGER: motif-derived manifold regulariser; TRIPOD:
  chromVAR-style activity), not as a binary pre-filter or post-hoc annotation.
- Recommendation: "improving the independent integration of cell type-specific chromatin accessibility information
  represents a critical direction for future method development."

**What MeVD-GRN currently does with ATAC (read from the code):**

| Input | Where computed | Cell-type specific? | TF-specific? |
|---|---|---|---|
| Gene activity mean / var / detection (3) | `preprocess_scatac`: cells × peaks @ RP-weighted incidence | yes | **no** (target-level) |
| Regulatory-potential shape (4) | `_regulatory_potential_descriptor` | only through which peaks were called | **no** |
| Motif pair features (3): best PWM score, #hit peaks, has-motif | `bear_motif.pair_features` over the gene's top-5 peaks | **almost no**: top-5 peaks are ranked by TSS distance only (`exp(-|d|/10 kb)`); accessibility level never enters | yes |

- Pair features enter the model only as `+ Linear(pair_feats[tf, g])` on the final logit (`src/benchmarks/bear_model.py`,
  `src/models/decoder.py:123`). That is one linear readout of three numbers, with no interaction with the RNA or
  embedding pathway.
- The BEAR prior graph has no motif edges (`motif_edges.pt` is empty), so ATAC does not shape message passing.
- Consequence: under within-TF, hub-matched ranking, target-level ATAC cancels, and the only TF-specific ATAC input is
  near cell-type-blind. A null ATAC ablation is the expected outcome of this design, not evidence that ATAC carries no
  signal.

**The plan, in one line:** first measure where ATAC should matter (cheap, no new model); then build a TF–gene-pair,
cell-type-specific ATAC signal and use it inside training; then check the gain is due to accessibility itself.

---

## 2. Part A — evaluation first (no new model; about 2-3 days, mostly CPU)

### A1. Cell-type-exclusive and core ground truths
- BEAR-GRN's `CELL.TYPE.SPECIFIC.GROUND.TRUTH` and `CORE_GROUND_TRUTH` (K562, Macrophage_S1, Macrophage_S2, iPS) are
  already local and registered in `configs/bear/datasets.yaml` (`Core`, `CellTypeExclusive`).
- Rescore what exists: MeVD-GRN full / ATAC removed / ATAC shuffled (seeds 42-44), same-TF and ranking-loss variants,
  LINGER re-runs, simple models, in-degree baseline.
- Statistics: caliper pair win rate and covariate-adjusted AUROC with the TF-level paired bootstrap
  (`scripts/bear/29_bear_bootstrap.py --gts Core CellTypeExclusive`); BEAR-metric AUROC / AUPRC for comparison with the
  paper's Supplementary Fig. 12.
- First check: number of TFs and links per dataset in each set after the TF-disjoint folds (stratum needs >= 200
  links and >= 10 TFs to be reported).
- Hypothesis: if ATAC carries cell-type information the model uses, full minus shuffled is larger on exclusive than on
  core links. Expectation for the current model: no difference (the pair features are cell-type-blind).

### A2. Cross-cell-type ATAC substitution (BEAR's test, applied to MeVD-GRN)
Design (as in the paper):

| Condition | RNA from | ATAC from | Scored on |
|---|---|---|---|
| Matched (reference) | K562 | K562 | K562 ChIP / KO |
| ATAC mismatch | K562 | Macrophage_S1 | K562 ChIP / KO (RNA-matched) |
| Matched (reference) | Macrophage_S1 | Macrophage_S1 | Macrophage ChIP |
| ATAC mismatch | Macrophage_S1 | K562 | Macrophage ChIP (RNA-matched); K562 ChIP (ATAC-matched) |

- Two variants:
  - **A2a, test-time swap (hours):** keep the trained full model, rebuild only the ATAC inputs from the other cell
    type's ATAC with this dataset's gene universe, and rescore. Measures whether the trained model reacts to ATAC.
  - **A2b, retrain (what the paper did, about one 12-unit GPU batch):** register new datasets such as `K562__atacMac1`
    (K562 RNA + Macrophage_S1 ATAC) in `datasets.yaml`, rerun `21_bear_prepare.py` (features and motif pair features
    from the swapped peaks), then train with the same folds (the TFs and ground truth are the RNA dataset's, so the folds
    are identical).
- Also run the simple models and LINGER on the swapped inputs: LINGER is the paper's positive reference (its drop
  should reproduce Supplementary Fig. 15).
- Readouts:
  - sensitivity = matched minus mismatched, on the RNA-matched ground truth (caliper, adjusted; paired bootstrap);
  - network change = Jaccard of the top 10k edges and the Spearman correlation of the scores, matched vs mismatched;
  - ATAC-matched gain = Macrophage RNA + K562 ATAC scored on K562 ChIP, minus Macrophage RNA + Macrophage ATAC scored
    on K562 ChIP. Positive means ATAC moved the network toward the ATAC donor cell type: the strongest evidence of use.
  - Report gene-universe coverage of the swapped peaks, so a drop due to missing peaks is not read as ATAC use.
- Mouse: the paper used mouse hippocampus (mHiPP, its ref. 46), which is not on disk. Options: (i) download mHiPP;
  (ii) swap Naive_mESC ↔ mESC_E8.5 (weaker cell-type contrast, worth reporting only as a secondary check). Default:
  human only first, mouse after a decision.
- Expectation for the current model: insensitive, like most methods in the paper. This becomes the baseline the new
  features must move.

### A3. Gate on signal: nested ATAC ablation in the simple models (E1 of the earlier plan)
- Feature sets in `scripts/bear/25_bear_simple_models.py`: `rna` (9), `rna+atac` (19), `atac` (10), `motif` (3),
  `rna+atac_shuffled`; logistic regression, LDA, gradient boosting, MLP; seeds 42-44; paired bootstrap.
- Pre-set success: `rna+atac` beats `rna` by >= 0.005 caliper win rate with the 95% interval excluding 0, or `atac`
  alone >= 0.52.
- A3 tests the *current* ATAC features; B2 repeats it with the new pair features. If both fail, Part B stops at B2.

---

## 3. Part B — TF–gene-pair, cell-type-specific ATAC (the method; about 2-3 weeks)

### B1. Feature construction (label-free; one Ada GPU job per dataset for the motif scan, then CPU)
For TF *t*, target *g*, and peaks *p* within ±W of g's TSS (W = 100 kb as now; a 250 kb variant for distal enhancers):

  `S(t, g) = Σ_p  m(t, p) · a(p) · w(d_pg) · c(p, g)`

| Term | Definition | Source |
|---|---|---|
| m(t, p) | best relative PWM score of t in peak p (or hit indicator at >= 0.8 × max) | JASPAR 2024, existing `scan_best` GPU scan, now over **all** peaks, not top-5 |
| a(p) | accessibility of p **in this cell type**: pseudobulk log CPM, or the fraction of cells with a fragment | the dataset's own ATAC |
| w(d) | TSS-distance kernel, `exp(-|d| / 10 kb)` | as in `_peak_gene_weighted_incidence` |
| c(p, g) | peak–gene link strength: max(0, correlation across metacells of p's accessibility with g's expression), optionally co-accessibility with g's promoter (Cicero-like) | RNA + ATAC, no labels |

Implemented as sparse products: `M (TF × peaks) · diag(a) · (W ∘ C) (peaks × genes)`, so no dense TF × gene × peak
tensor.

Per-pair feature vector (about 8, float16, `pair_atac_feats.npz`):
1. `S_prox`: peaks within 2 kb of the TSS;
2. `S_distal`: peaks at 2-100 kb;
3. `S_link`: with c(p, g) (enhancer–gene linked);
4. max single-peak `m·a·w`;
5. number of accessible hit peaks;
6. TRIPOD-style triplet term: correlation across metacells of (TF expression × accessibility of t's hit peaks near g)
   with g's expression (cell-state-specific, pair-specific);
7. the existing three motif features, kept for comparison.

Controls built alongside, to separate "motif sequence" from "accessibility":
- **seq-only:** the same S with a(p) = 1 over a cell-type-agnostic region set (ENCODE SCREEN cCREs, hg38 / mm10).
  This uses no ATAC at all.
- **accessibility-shuffled:** a(p) permuted across peaks within the dataset (peak set and motifs unchanged).
- **cross-cell-type:** a(p) and c(p, g) from the other cell type (feeds A2).

Leakage and hub checks:
- No labels enter; metacells come from all cells (as LINGER and SCENIC+ do), which is label-free.
- Before any training, report each feature's Spearman correlation with target in-degree, and its within-TF correlation
  with in-degree. A feature that mostly tracks degree will not survive the matched tests.

Code: `src/benchmarks/bear_pair_atac.py` (features), `scripts/bear/30_bear_pair_atac.py` (build, all three controls),
a flag `--pair_atac` in `21_bear_prepare.py`. Storage: about 0.25 GB per dataset for the peak × TF score matrix
(float16); check `df -h ~` on Ada first (51 GB quota).

### B2. Cheap test in the simple models (CPU, minutes per dataset)
- New feature sets: `rna+pair_atac`, `rna+pair_seqonly`, `rna+pair_atac_shuffled`, `pair_atac`.
- Pre-set success: `rna+pair_atac` − `rna+pair_seqonly` >= 0.005 caliper win rate (95% interval excludes 0) on ChIP,
  and the gain disappears for `rna+pair_atac_shuffled`. Same on KO (no circularity there, see risks).
- Fail: accessibility adds nothing beyond motif sequence even for flexible models. Write that up as the H-signal result
  with the stronger features; do not spend GPU time on B3.

### B3. Inside MeVD-GRN (only if B2 passes; Ada GPU)
Three ways in, from cheapest to most invasive:

| Arm | Change | Code entry point |
|---|---|---|
| P1 input fusion | pair features go through a small MLP and interact with the TF / gene embeddings (`h_t ⊙ h_g` concatenated with `pair_atac[t, g]`), instead of the current single linear term | `bear_model.py`, `decoder.py` (`pair_lin` → pair MLP) |
| P2 graph | cell-type-specific TF → gene edges weighted by S_link (top-k per TF), added to the message-passing graph (fills the empty `motif_edges.pt`) | `graph_builder.build_prior_graph`, `bear_data.py` |
| P3 regulariser (LINGER-style) | continuous motif constraint in the loss: (a) Laplacian smoothness of TF embeddings over the TF–TF similarity of their accessible-motif target profiles; (b) an auxiliary within-TF ranking term on **unlabelled** pairs only: pairs with strong accessible motif support should not rank below pairs with none, weight λ annealed. Check against LINGER's Methods before implementing (term and placement of its manifold regulariser) | `trainer.py` (beside `_train_epoch_bpr_tf`) |

- Run order: P1 first (cheapest, most likely), then P1+P2, then P1+P2+P3.
- Every arm has two twins: accessibility-shuffled and seq-only. A gain counts as ATAC use only if it shrinks under
  both twins.
- Units: an arm = 9 datasets × 3 seeds = 27 units. Twins only for the best arm (54 more units). Total about 4-5 batches
  of 27, each the size of the same-TF / ranking-loss batches.
- Base config: whichever of `hubmotif_sametf` / `hubmotif_sametf_bpr` wins after the current runs.

### Pre-set success criteria (fixed before running)

| Claim | Criterion |
|---|---|
| Accuracy | ChIP caliper win rate >= base + 0.01, 95% interval excluding 0 (TF bootstrap); KO not worse than base − 0.005 |
| Uses accessibility | full − accessibility-shuffled >= 0.01 and full − seq-only >= 0.01, both with intervals excluding 0 |
| Cell-type sensitive (A2 with the new model) | matched − mismatched >= 0.01 in both human orientations, and ATAC-matched gain > 0 |
| Where it helps | gain on CellTypeExclusive >= gain on Core |

- The paper-level result is the combination: sensitive to ATAC cell type **and** accurate. In BEAR, LINGER only has
  the first.

---

## 4. Part C — where unlearning and SAEs come back in
- Only if B2 passes (accessibility carries signal) but B3 fails (MeVD-GRN does not pick it up): the RNA / Geneformer /
  hub pathway is winning, which is the modality-imbalance case. Then run the phase-2 arms of the earlier plan on top
  of P1: modality dropout plus an ATAC-only auxiliary head, product-of-experts / RUBi with a frozen RNA + hub expert,
  and SAE-guided ablation of hub / gene-identity features (SHIFT recipe), each with an accessibility-shuffled twin.
- Probes first (E5 of the earlier plan): if accessibility features can be decoded linearly from the hidden state but do
  not predict links, it is "learned but unused" and unlearning is justified; if they cannot be decoded, fix the
  architecture (P1 / P2), not the training objective.
- If B2 fails, unlearning and SAEs are not run: there is nothing for them to recover.

---

## 5. Timeline (after the current runs are scored)

| Week | Work | Compute | Gate |
|---|---|---|---|
| 1 | A1 rescoring; A3 nested ablation; A2a test-time swap; B1 feature build (human first, then mouse) | Ada CPU; 1 GPU job per dataset for the scan | — |
| 1-2 | B2 simple models with pair features; A2b retrained swaps | Ada CPU; about 12 GPU units | B2 passes → B3 |
| 2-3 | B3 P1, then P1+P2; twins for the best arm | 3-4 batches of 27 units | accuracy + use criteria |
| 3-4 | P3 regulariser if P1/P2 are short of the criteria; A2 with the new model; exclusive / core rescoring | 1-2 batches | sensitivity criterion |
| any | Part C only if B2 passes and B3 fails | — | — |

Deliverables for the paper: a cross-cell-type sensitivity table (MeVD-GRN old / new, LINGER, simple models, paper
numbers); an exclusive vs core table; the accessibility-vs-sequence decomposition (full, seq-only, shuffled). Each
table has bootstrap intervals.

---

## 6. Risks and how they are handled
- **ChIP circularity:** ChIP binding happens in open chromatin, so accessibility × motif near the TSS can recover ChIP
  links partly by construction. Every claim is also checked on KO, which is not binding-based. The seq-only twin shows
  how much is sequence alone.
- **ChIP target assignment is proximal:** if BEAR assigns ChIP peaks to genes by promoter proximity, distal features
  are penalised. Report `S_prox` and `S_distal` separately; look up BEAR's assignment rule before interpreting distal
  results.
- **Hub leakage through accessibility:** openness tracks target degree. Only caliper and covariate-adjusted numbers
  count, never plain AUROC.
- **Swapped peaks cover fewer genes:** report coverage. Restrict the A2 comparison to genes with peaks in both cell
  types as a sensitivity check.
- **iPS sparsity:** in BEAR, all methods are near random on iPS exclusive links. Report it but do not let it decide.
- **Small effects:** ATAC differences so far are <= 0.003, so every comparison uses the paired TF bootstrap with the
  thresholds above. No post-hoc threshold changes.
- **Mouse cross-cell-type data:** mHiPP needs downloading. Decide before week 2 whether mouse A2 is in scope.
- **Ada quota:** the peak × TF matrices for the five mouse sets total a few GB; clear caches and check `df -h ~` before
  B1.

## 7. Decisions needed from review
1. Is the order right: evaluation (A) and the B2 gate before any GPU training?
2. Mouse in A2: download mHiPP, use the weaker mESC swap, or human only?
3. Base config for B3: same-TF, or same-TF + ranking loss (decide after the current runs)?
4. Are the thresholds (0.01 caliper, 0.005 for the simple-model gate) acceptable to the advisor?
