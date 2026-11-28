# Degree-controlled evaluation, ATAC value, simple models and non-GNN models

Advisor meeting, follow-up on the feedback of 19 November 2026.

## 1. Summary

- **Citations (item 1).** Degree-matched test negatives are published (Aiyappa et al., ICML 2025; Cappelletti et al.,
  Bioinformatics Advances 2024; BioGraphBench-PPI, Frontiers in Bioinformatics 2026). The caliper test is the
  covariate-adjusted ROC of biostatistics (Janes & Pepe, Biometrika 2009) with degree as the covariate. No
  link-prediction paper uses a caliper on degree; the statistical method is established.
- **BEAR-GRN under degree control (item 2).** On ChIP, the best caliper-matched AUROC of any method is
  0.560 (logistic regression, cell data only (20 parameters)); the best covariate-adjusted AUROC is 0.569 (logistic regression, all 20 features (21 parameters)). MeVD-GRN:
  0.524 caliper-matched,
  0.537 covariate-adjusted, level with the in-degree rule. On
  KO, the in-degree counted over knockout labels alone scores
  0.693 caliper-matched; with it as the covariate MeVD-GRN
  falls to 0.501.
- **ATAC value (item 3):** no model gains from ATAC. MeVD-GRN on BEAR-GRN ChIP, caliper-matched AUROC: full
  0.523, ATAC removed
  0.521, ATAC shuffled
  0.522 (9 datasets, 3 seeds). LINGER re-run
  (Macrophage_S1, Macrophage_S2, K562, iPS; mean of 5 runs): full 0.520, peaks shuffled
  0.522, fully randomised 0.521. MeVD-GRN and scMultiomeGRN are also unchanged on
  the scMultiomeGRN benchmark.
- **Simple models (item 4):** on BEAR-GRN ChIP a 20-parameter logistic regression on cell data reaches
  0.560 caliper-matched AUROC (MeVD-GRN
  0.524); on scMultiomeGRN the beta-model matches MeVD-GRN on the
  official test. Slides 8, 9 and 11.
- **Label-free, non-GNN models (item 5):** DeepSEM, RegDiffusion and a ridge Gaussian graphical model score at the
  level of the released methods. Slide 12.

## 2. Sources for the degree-controlled tests (item 1)

| Test | Closest published method | Published, or own |
|---|---|---|
| Degree-matched test (each test link paired with a non-link of similar endpoint degrees) | Degree-corrected negatives, Aiyappa et al., ICML 2025; degree-aware evaluation negatives, Cappelletti et al., Bioinformatics Advances 2024; "degree-matched" negatives preserving the endpoint log-degree-bin distribution, BioGraphBench-PPI, Frontiers in Bioinformatics 2026 | Published; ours matches each pair instead of the distribution |
| Caliper-matched test (non-link within 0.1 log-degree on both endpoints, else the link is dropped) | Matched case-control accuracy studies and the covariate-adjusted ROC (Janes & Pepe, Biometrics 2008, Biometrika 2009; Pepe, Fan & Seymour, Academic Radiology 2013); caliper matching (Rosenbaum & Rubin 1985; Austin 2011); dropped units (Stuart 2010) | Published statistical method, applied with degree as the covariate |
| AUROC within in-degree groups (BEAR-GRN) | Covariate-adjusted AUC = AUROC within covariate strata weighted by positives (Janes & Pepe 2009; Pepe et al. 2013); popularity-percentile evaluation (Bellogin et al., Information Retrieval Journal 2017) | Published statistical method |
| Degree-corrected test on BEAR-GRN (new) | Aiyappa et al., ICML 2025, directly | Published |

- No paper was found that applies a caliper on node degree to link-prediction negatives; the honest claim is the
  transfer of standard matching methods to a covariate (degree) that recent work shows confounds the evaluation.
- Full survey (33 sources, verification log): `docs/reference/lit_survey/degree_controlled_evaluation.md`.

## 3. BEAR-GRN under degree control: ChIP-seq ground truth (item 2)

- Covariate = target in-degree among the training TFs of the fold that holds the scored TF out (never the scored TF's
  own labels). Every method is scored on identical pairs; non-output pairs score 0.
- Degree-matched and caliper-matched pair each link (t, g) with a non-link (t, g') of the same TF, so the TF's own
  number of targets cannot help either. Covariate-adjusted = AUROC within (TF, in-degree group) cells, weighted by
  links. Degree-corrected = non-links drawn with the links' endpoint-degree distributions (Aiyappa et al.).
- The in-degree baseline is the covariate, so it scores about 0.5 on the caliper-matched and covariate-adjusted tests.

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| LINGER | 9 | 0.520 | 0.519 | 0.515 | 0.507 | 0.511 | 0.507 |
| TRIPOD | 9 | 0.532 | 0.508 | 0.509 | 0.509 | 0.510 | 0.507 |
| CellOracle | 9 | 0.519 | 0.512 | 0.510 | 0.510 | 0.510 | 0.509 |
| SCENIC+ | 9 | 0.501 | 0.500 | 0.501 | 0.501 | 0.501 | 0.502 |
| FigR | 9 | 0.503 | 0.504 | 0.500 | 0.502 | 0.502 | 0.500 |
| GRaNIE | 9 | 0.510 | 0.506 | 0.506 | 0.504 | 0.505 | 0.503 |
| Pando-GLM | 9 | 0.502 | 0.501 | 0.503 | 0.501 | 0.502 | 0.502 |
| Pando-XGB | 9 | 0.502 | 0.501 | 0.502 | 0.501 | 0.501 | 0.502 |
| In-degree (training TFs' links) | 9 | **0.610** | **0.717** | *0.516* | **0.525** | *0.532* | **0.580** |
| Pearson | 9 | 0.505 | 0.505 | 0.509 | 0.503 | 0.503 | 0.505 |
| GRNBoost2 | 9 | 0.508 | 0.501 | 0.504 | 0.504 | 0.505 | 0.513 |
| All measured pairs | 9 | 0.500 | 0.500 | 0.500 | 0.500 | 0.500 | 0.500 |
| MeVD-GRN | 9 | *0.576* | *0.662* | **0.523** | *0.524* | **0.537** | *0.553* |
| MeVD-GRN, L2 (no cell-type labels) | 9 | 0.508 | 0.516 | 0.512 | 0.497 | 0.497 | 0.492 |

## 4. BEAR-GRN under degree control: knockout ground truth (item 2)

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| LINGER | 5 | 0.514 | 0.459 | 0.512 | 0.489 | 0.483 | *0.522* |
| TRIPOD | 5 | **0.598** | 0.515 | 0.527 | 0.520 | 0.529 | **0.545** |
| CellOracle | 5 | 0.476 | 0.503 | 0.506 | 0.504 | 0.505 | 0.496 |
| SCENIC+ | 5 | 0.501 | 0.502 | 0.502 | 0.502 | 0.502 | 0.500 |
| FigR | 5 | 0.532 | 0.522 | 0.516 | 0.518 | 0.518 | 0.512 |
| GRaNIE | 5 | 0.490 | 0.490 | 0.498 | 0.498 | 0.498 | 0.502 |
| Pando-GLM | 5 | 0.511 | 0.512 | 0.512 | 0.510 | 0.510 | 0.505 |
| Pando-XGB | 5 | 0.510 | 0.511 | 0.510 | 0.509 | 0.510 | 0.505 |
| In-degree (training TFs' links) | 5 | 0.446 | 0.425 | 0.498 | 0.496 | 0.501 | 0.479 |
| Pearson | 5 | *0.540* | **0.559** | **0.558** | *0.545* | *0.547* | 0.511 |
| GRNBoost2 | 5 | 0.501 | 0.512 | 0.511 | 0.511 | 0.510 | 0.501 |
| All measured pairs | 5 | 0.500 | 0.500 | 0.500 | 0.500 | 0.500 | 0.500 |
| MeVD-GRN | 5 | 0.531 | 0.524 | *0.544* | **0.546** | **0.580** | 0.510 |
| MeVD-GRN, L2 (no cell-type labels) | 5 | 0.537 | *0.535* | 0.525 | 0.525 | 0.528 | 0.518 |

## 5. How much ATAC adds on BEAR-GRN (item 3)

- MeVD-GRN uses ATAC in four places: the ATAC features, promoter openness, the peak-derived motif features and the
  accessibility filter of the TF-candidate graph. "Removed" cuts all four; "shuffled" gives every gene another gene's
  ATAC values (same distribution, broken gene mapping). All three rows: the same seeds 42-44 on all 9 datasets.

MeVD-GRN, ChIP-seq ground truth:

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| MeVD-GRN, full data | 9 | **0.578** | *0.663* | **0.521** | **0.523** | **0.536** | **0.554** |
| MeVD-GRN, ATAC removed (all four routes) | 9 | 0.571 | *0.663* | **0.521** | 0.521 | *0.535* | 0.547 |
| MeVD-GRN, ATAC shuffled across genes | 9 | *0.574* | **0.664** | **0.521** | *0.522* | *0.535* | *0.551* |

MeVD-GRN, knockout ground truth:

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| MeVD-GRN, full data | 5 | **0.537** | *0.525* | *0.545* | **0.548** | **0.583** | **0.513** |
| MeVD-GRN, ATAC removed (all four routes) | 5 | 0.528 | **0.528** | **0.548** | *0.547* | **0.583** | *0.511* |
| MeVD-GRN, ATAC shuffled across genes | 5 | *0.530* | 0.523 | 0.544 | **0.548** | *0.580* | **0.513** |

## 6. LINGER re-run under the ATAC conditions (item 3)

- LINGER (LingerGRN 1.110) re-run on BEAR-GRN's own input matrices with LINGER's bulk reference: full data, ATAC
  peaks shuffled (each peak takes another peak's cell profile: genomic location broken, cell structure kept) and ATAC
  fully randomised (every value permuted across peaks and cells: no ATAC information left).
- Datasets: Macrophage_S1, Macrophage_S2, K562, iPS (5 runs); LINGER's bulk reference is human only. Two input fixes: K562 peaks are
  already named chr:start-end and include unplaced hg38 contigs (KI270xxx, dropped; LINGER's reference covers only
  standard chromosomes), and iPS hit a LINGER bug (a loop variable left unset for chromosomes with fewer than 50 genes;
  patched in a private copy, results unchanged elsewhere).
- Pseudo-labels: LINGER builds floor(sqrt(N)) + 1 metacells per cell label and its training needs >= 50. iPS: a fixed
  random 2,500 of its 5,711 cells give 51 metacells from one population, so LINGER runs there as published. Macrophage
  and K562 are one population of 411-528 cells (21-23 metacells), so their cells are split by k-means on RNA PCA (no
  labels used) into 60-62 metacells. The LINGER paper builds metacells per annotated cell type and reports no
  significant change with SEACells metacells (Yuan & Duren, Nat Biotechnol 2025).
- Seeds: LINGER fixes its training seed at 42. Seed s > 0 changes the k-means split, the metacell draw, the ATAC
  permutation and LINGER's training seed (42 + s).

Caliper-matched AUROC, ChIP-seq ground truth:

| Dataset | Seed | Pseudo-labels | Released (BEAR-GRN) | Re-run, full data | Re-run, ATAC peaks shuffled | Re-run, ATAC fully randomised |
|---|---|---|---|---|---|---|
| Macrophage_S1 | 0 | 474 cells, k-means k = 9, 62 metacells | 0.519 | 0.525 | 0.529 | 0.529 |
| Macrophage_S1 | 1 | 474 cells, k-means k = 7, 60 metacells | 0.519 | 0.529 | 0.531 | 0.527 |
| Macrophage_S2 | 0 | 528 cells, k-means k = 8, 61 metacells | 0.521 | 0.526 | 0.529 | 0.527 |
| K562 | 0 | 411 cells, k-means k = 8, 61 metacells | 0.524 | 0.517 | 0.518 | 0.519 |
| iPS | 0 | 2500 cells, one population, 51 metacells | 0.502 | 0.501 | 0.502 | 0.503 |
| **Mean over the 5 runs** | | | 0.517 | 0.520 | 0.522 | 0.521 |

AUROC (no hub control), ChIP-seq ground truth:

| Dataset | Seed | Pseudo-labels | Released (BEAR-GRN) | Re-run, full data | Re-run, ATAC peaks shuffled | Re-run, ATAC fully randomised |
|---|---|---|---|---|---|---|
| Macrophage_S1 | 0 | 474 cells, k-means k = 9, 62 metacells | 0.510 | 0.487 | 0.491 | 0.488 |
| Macrophage_S1 | 1 | 474 cells, k-means k = 7, 60 metacells | 0.510 | 0.503 | 0.494 | 0.495 |
| Macrophage_S2 | 0 | 528 cells, k-means k = 8, 61 metacells | 0.508 | 0.510 | 0.504 | 0.497 |
| K562 | 0 | 411 cells, k-means k = 8, 61 metacells | 0.560 | 0.567 | 0.570 | 0.565 |
| iPS | 0 | 2500 cells, one population, 51 metacells | 0.503 | 0.502 | 0.503 | 0.504 |
| **Mean over the 5 runs** | | | 0.518 | 0.514 | 0.512 | 0.510 |

Covariate-adjusted AUROC, ChIP-seq ground truth:

| Dataset | Seed | Pseudo-labels | Released (BEAR-GRN) | Re-run, full data | Re-run, ATAC peaks shuffled | Re-run, ATAC fully randomised |
|---|---|---|---|---|---|---|
| Macrophage_S1 | 0 | 474 cells, k-means k = 9, 62 metacells | 0.523 | 0.537 | 0.544 | 0.545 |
| Macrophage_S1 | 1 | 474 cells, k-means k = 7, 60 metacells | 0.523 | 0.544 | 0.546 | 0.542 |
| Macrophage_S2 | 0 | 528 cells, k-means k = 8, 61 metacells | 0.524 | 0.538 | 0.540 | 0.540 |
| K562 | 0 | 411 cells, k-means k = 8, 61 metacells | 0.538 | 0.527 | 0.529 | 0.530 |
| iPS | 0 | 2500 cells, one population, 51 metacells | 0.505 | 0.502 | 0.503 | 0.508 |
| **Mean over the 5 runs** | | | 0.523 | 0.530 | 0.532 | 0.533 |

BEAR-GRN's own metric (AUROC over the edges a method outputs that fall in the ground-truth universe; no hub control),
ChIP-seq ground truth. Our metric port reproduces the paper's released-network numbers to within 0.005. The paper has no
ATAC-only shuffle: its "ATAC-gene shuffle" permutes both the expression rows and the ATAC data (a near-null baseline),
and those runs are scored on about 10% as many edges. Its ATAC-only test is cross-cell-type substitution (ATAC from
another cell type), where only LINGER is sensitive:

| Dataset | Seed | Paper: LINGER | Paper: RNA and ATAC both shuffled (its near-null baseline) | Released, our scoring | Re-run, full data | Re-run, ATAC peaks shuffled | Re-run, ATAC fully randomised |
|---|---|---|---|---|---|---|---|
| Macrophage_S1 | 0 | 0.596 | 0.466 | 0.597 | 0.523 | 0.538 | 0.529 |
| Macrophage_S1 | 1 | 0.596 | 0.466 | 0.597 | 0.573 | 0.543 | 0.549 |
| Macrophage_S2 | 0 | 0.547 | 0.551 | 0.546 | 0.557 | 0.538 | 0.513 |
| K562 | 0 | 0.536 | 0.513 | 0.536 | 0.555 | 0.563 | 0.551 |
| iPS | 0 | 0.501 | 0.495 | 0.496 | 0.483 | 0.492 | 0.508 |

## 7. How much ATAC adds on the scMultiomeGRN benchmark (item 3)

- The ground-truth network of this benchmark is itself built from the ATAC peaks (motif in an open promoter), so ATAC
  could only look more useful here than it is; BEAR-GRN (previous slide) is the clean test.

| Method | AUPR | AUROC | AUROC, degree-matched | AUROC, caliper-matched |
|---|---|---|---|---|
| MeVD-GRN, full data | **0.935** | **0.924** | **0.708** | *0.560* |
| MeVD-GRN, every ATAC input removed | **0.935** | **0.924** | *0.707* | *0.560* |
| MeVD-GRN, every ATAC input shuffled across genes | **0.935** | *0.923* | *0.707* | **0.565** |
| scMultiomeGRN, full data | *0.919* | 0.913 | 0.651 | 0.524 |
| scMultiomeGRN, ATAC removed (RNA only) | 0.916 | 0.910 | 0.650 | 0.511 |
| scMultiomeGRN, ATAC shuffled across TFs | 0.918 | 0.912 | 0.651 | 0.524 |

## 8. Simple and Gaussian models on BEAR-GRN, ChIP (item 4)

- Same TF-held-out folds as MeVD-GRN (seed 42), so no label of a scored TF is used. 20 interpretable features per
  (TF, gene) pair: target in-degree among training TFs (left out for the pair's own link), Pearson correlation,
  GRNBoost2 importance, RNA statistics of TF and gene, the gene's ATAC and promoter-openness summaries, 3 motif scores,
  Geneformer cosine. Training negatives are non-links of the same TF, so the models rank genes within a TF.
- Their scores are not calibrated across held-out TFs, so the per-TF and matched columns are the fair comparison.

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| In-degree | 9 | **0.610** | **0.717** | 0.516 | 0.525 | 0.532 | **0.580** |
| MeVD-GRN | 9 | 0.576 | 0.662 | 0.523 | 0.524 | 0.537 | 0.553 |
| logistic regression, all 20 features (21 parameters) | 9 | 0.573 | *0.715* | 0.531 | 0.537 | **0.569** | 0.573 |
| logistic regression, cell data only (20 parameters) | 9 | 0.520 | 0.584 | **0.579** | **0.560** | 0.561 | 0.545 |
| LDA, all 20 features (250 parameters) | 9 | 0.554 | 0.682 | 0.547 | 0.543 | 0.556 | 0.560 |
| LDA, cell data only (228 parameters) | 9 | 0.519 | 0.584 | *0.574* | 0.556 | 0.557 | 0.543 |
| QDA, all 20 features (460 parameters) | 9 | 0.554 | 0.630 | 0.559 | 0.547 | 0.557 | 0.563 |
| QDA, cell data only (418 parameters) | 9 | 0.526 | 0.568 | 0.567 | 0.550 | 0.554 | 0.553 |
| Gaussian naive Bayes, all 20 features (80 parameters) | 9 | 0.550 | 0.614 | 0.563 | 0.541 | 0.551 | 0.556 |
| Gaussian naive Bayes, cell data only (76 parameters) | 9 | 0.522 | 0.563 | 0.567 | 0.545 | 0.548 | 0.549 |
| Gaussian mixture classifier, all 20 features (1848 parameters) | 9 | 0.466 | 0.484 | 0.512 | 0.512 | 0.516 | 0.494 |
| Gaussian mixture classifier, cell data only (1680 parameters) | 9 | 0.487 | 0.509 | 0.500 | 0.504 | 0.507 | 0.491 |
| Gaussian-kernel logistic regression, all 20 features (301 parameters) | 9 | 0.562 | 0.683 | 0.534 | 0.538 | 0.551 | 0.569 |
| Gaussian-kernel logistic regression, cell data only (301 parameters) | 9 | 0.520 | 0.577 | 0.569 | *0.557* | 0.555 | 0.546 |
| MLP (32 units), all 20 features (705 parameters) | 9 | 0.568 | 0.699 | 0.529 | 0.534 | 0.551 | 0.563 |
| MLP (32 units), cell data only (673 parameters) | 9 | 0.528 | 0.578 | 0.567 | 0.553 | 0.552 | 0.539 |
| gradient boosting, all 20 features (200 trees) | 9 | *0.577* | 0.700 | 0.530 | 0.533 | 0.561 | *0.575* |
| gradient boosting, cell data only (200 trees) | 9 | 0.542 | 0.636 | 0.571 | 0.553 | *0.564* | 0.555 |

## 9. Simple and Gaussian models on BEAR-GRN, knockout ground truth (item 4)

- Training labels as for MeVD-GRN: binding (ChIP-derived) and knockout labels pooled. Binding labels dominate, and
  the models then rank knockout targets below chance within a TF. The second block trains the same models on the
  knockout labels only (6 datasets with knockout labels; same folds).

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| In-degree | 5 | 0.446 | 0.425 | 0.498 | 0.496 | 0.501 | 0.479 |
| Pearson | 5 | **0.540** | **0.559** | **0.558** | *0.545* | *0.547* | *0.511* |
| MeVD-GRN | 5 | 0.531 | 0.524 | *0.544* | **0.546** | **0.580** | 0.510 |
| logistic regression, all 20 features (21 parameters) | 5 | 0.423 | 0.406 | 0.488 | 0.480 | 0.437 | 0.475 |
| logistic regression, cell data only (20 parameters) | 5 | 0.379 | 0.328 | 0.428 | 0.405 | 0.389 | 0.468 |
| LDA, all 20 features (250 parameters) | 5 | 0.393 | 0.366 | 0.448 | 0.438 | 0.406 | 0.468 |
| LDA, cell data only (228 parameters) | 5 | 0.384 | 0.334 | 0.439 | 0.411 | 0.396 | 0.470 |
| QDA, all 20 features (460 parameters) | 5 | 0.391 | 0.372 | 0.465 | 0.452 | 0.441 | 0.469 |
| QDA, cell data only (418 parameters) | 5 | 0.389 | 0.366 | 0.459 | 0.440 | 0.428 | 0.470 |
| Gaussian naive Bayes, all 20 features (80 parameters) | 5 | 0.392 | 0.376 | 0.485 | 0.462 | 0.458 | 0.467 |
| Gaussian naive Bayes, cell data only (76 parameters) | 5 | 0.388 | 0.384 | 0.482 | 0.456 | 0.449 | 0.465 |
| Gaussian mixture classifier, all 20 features (1848 parameters) | 5 | 0.513 | 0.520 | 0.511 | 0.503 | 0.497 | 0.507 |
| Gaussian mixture classifier, cell data only (1680 parameters) | 5 | *0.534* | *0.533* | 0.515 | 0.512 | 0.519 | **0.514** |
| Gaussian-kernel logistic regression, all 20 features (301 parameters) | 5 | 0.417 | 0.419 | 0.506 | 0.490 | 0.494 | 0.476 |
| Gaussian-kernel logistic regression, cell data only (301 parameters) | 5 | 0.397 | 0.374 | 0.471 | 0.442 | 0.437 | 0.476 |
| MLP (32 units), all 20 features (705 parameters) | 5 | 0.426 | 0.434 | 0.514 | 0.503 | 0.514 | 0.478 |
| MLP (32 units), cell data only (673 parameters) | 5 | 0.392 | 0.369 | 0.466 | 0.440 | 0.430 | 0.476 |
| gradient boosting, all 20 features (200 trees) | 5 | 0.480 | 0.447 | 0.515 | 0.506 | 0.515 | 0.497 |
| gradient boosting, cell data only (200 trees) | 5 | 0.449 | 0.394 | 0.497 | 0.467 | 0.453 | 0.495 |

Trained on knockout labels only:

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| MeVD-GRN | 5 | 0.531 | 0.524 | 0.544 | 0.546 | 0.580 | 0.510 |
| In-degree rule, knockout labels only (no fit) | 5 | 0.682 | 0.773 | 0.687 | *0.693* | 0.706 | 0.500 |
| logistic regression, cell data only, trained on knockout labels only | 5 | 0.615 | 0.676 | 0.627 | 0.615 | 0.630 | 0.539 |
| logistic regression, all 20 features, trained on knockout labels only | 5 | **0.693** | *0.776* | **0.692** | **0.694** | *0.710* | 0.510 |
| LDA, cell data only, trained on knockout labels only | 5 | 0.620 | 0.684 | 0.630 | 0.618 | 0.635 | **0.542** |
| LDA, all 20 features, trained on knockout labels only | 5 | *0.684* | **0.777** | *0.689* | 0.692 | **0.711** | 0.511 |
| Gaussian naive Bayes, cell data only, trained on knockout labels only | 5 | 0.567 | 0.592 | 0.590 | 0.570 | 0.585 | 0.530 |
| Gaussian naive Bayes, all 20 features, trained on knockout labels only | 5 | 0.643 | 0.707 | 0.661 | 0.656 | 0.672 | 0.516 |
| gradient boosting, cell data only, trained on knockout labels only | 5 | 0.663 | 0.736 | 0.670 | 0.657 | 0.673 | *0.541* |
| gradient boosting, all 20 features, trained on knockout labels only | 5 | 0.679 | 0.761 | 0.681 | 0.679 | 0.697 | 0.511 |

- The matched tests control the in-degree counted over all label files. Trained on knockout labels only, the models
  pick up "genes that many knockouts affect", a hub of the knockout network that this covariate does not control;
  the in-degree rule on knockout labels alone measures how much of the gain that is.

Same knockout ground truth, matched tests re-drawn with the covariate = target in-degree over the knockout labels
of the training TFs (5 datasets):

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| In-degree rule, knockout labels only (= covariate) | 5 | 0.682 | 0.773 | 0.500 | 0.500 | 0.514 | 0.500 |
| In-degree, all labels | 5 | 0.446 | 0.425 | **0.618** | 0.477 | 0.476 | 0.479 |
| Pearson | 5 | 0.540 | 0.559 | 0.544 | 0.516 | 0.517 | 0.511 |
| MeVD-GRN | 5 | 0.531 | 0.524 | *0.608* | 0.501 | 0.503 | 0.510 |
| Logistic regression, cell data only, all labels | 5 | 0.373 | 0.328 | 0.526 | 0.469 | 0.463 | 0.465 |
| LDA, cell data only, all labels | 5 | 0.377 | 0.334 | 0.534 | 0.471 | 0.465 | 0.467 |
| logistic regression, cell data only, trained on knockout labels only | 5 | 0.615 | 0.676 | 0.587 | *0.538* | 0.548 | 0.539 |
| logistic regression, all 20 features, trained on knockout labels only | 5 | **0.693** | *0.776* | 0.520 | 0.508 | 0.548 | 0.510 |
| LDA, cell data only, trained on knockout labels only | 5 | 0.620 | 0.684 | 0.580 | **0.539** | *0.550* | **0.542** |
| LDA, all 20 features, trained on knockout labels only | 5 | *0.684* | **0.777** | 0.518 | 0.509 | **0.552** | 0.511 |
| Gaussian naive Bayes, cell data only, trained on knockout labels only | 5 | 0.567 | 0.592 | 0.593 | 0.527 | 0.534 | 0.530 |
| Gaussian naive Bayes, all 20 features, trained on knockout labels only | 5 | 0.643 | 0.707 | 0.551 | 0.517 | 0.536 | 0.516 |
| gradient boosting, cell data only, trained on knockout labels only | 5 | 0.663 | 0.736 | 0.580 | 0.530 | 0.549 | *0.541* |
| gradient boosting, all 20 features, trained on knockout labels only | 5 | 0.679 | 0.761 | 0.537 | 0.511 | 0.534 | 0.511 |

## 10. MeVD-GRN retrained with the simple models' negatives, then with a within-TF ranking loss

- Same-TF negatives (only the training negatives change). Headline MeVD-GRN: a negative's TF is drawn by out-degree
  and its target by in-degree, independently, so a TF's negatives match its links only on average and targets follow
  the in-degree. Same-TF: every TF gets non-links in proportion to its links, targets drawn uniformly among its
  non-links (the rule of the simple models on slides 8-9). On dense datasets a hub TF has few non-links and gets all
  of them.
- Within-TF ranking loss (on top of same-TF negatives): each training link (t, g) is paired with 2 non-links (t, g')
  of the same TF from the training pool; loss = softplus(-(s(t, g) - s(t, g'))), i.e. the model is trained on the
  ranking the caliper test scores (a link above its own TF's non-links), instead of on absolute link probability.
  Validation and early stopping unchanged.
- Same 9 datasets, TF-held-out folds, model and seeds 42-44 as the headline rows shown.
- Confidence intervals: TFs resampled within each dataset (2,000 resamples, the same resamples for every method, so
  differences are paired); seeds averaged inside each TF first.
- Result, ChIP (caliper pair win rate, difference [95% CI], p): same-TF negatives +0.020 [+0.014, +0.027], p < 0.001; the
  ranking loss adds +0.013 [+0.007, +0.018], p < 0.001. With both, MeVD-GRN is ahead of the logistic regression on the pair win
  rate (LR minus MeVD-GRN -0.011 [-0.021, -0.002], p = 0.022) and on the covariate-adjusted AUROC
  (0.567 vs 0.561; LR minus MeVD-GRN
  -0.006 [-0.015, +0.004], p = 0.198, not significant). On the caliper-matched AUROC the logistic
  regression stays ahead (0.560 vs
  0.552): that AUROC pools all matched pairs, so it also compares a link of one TF with
  a non-link of another TF, which the ranking loss never trains.
- Caveat on the pair win rate: the +-0.1 caliper leaves a small degree difference inside each pair, and in-degree
  alone scores 0.578 [0.572, 0.584] on it, level with MeVD-GRN
  (-0.000 [-0.009, +0.007], p = 0.872). The covariate-adjusted AUROC compares links and non-links inside one
  TF x in-degree cell, where in-degree carries nothing (0.532);
  there MeVD-GRN leads in-degree by +0.035 [+0.027, +0.042], p < 0.001.
- Result, KO: same-TF negatives cost -0.019 [-0.028, -0.010], p < 0.001; the ranking loss adds -0.009 [-0.019, +0.001], p = 0.082 (not
  significant). With the knockout-label covariate every version stays at chance (0.501
  / 0.500 / 0.497 caliper-matched).

ChIP-seq ground truth:

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| In-degree (training TFs' links) | 9 | **0.610** | **0.717** | 0.516 | 0.525 | 0.532 | **0.580** |
| MeVD-GRN, degree-matched negatives (headline) | 9 | 0.578 | 0.663 | 0.521 | 0.523 | 0.536 | 0.554 |
| MeVD-GRN, same-TF negatives | 9 | *0.596* | 0.679 | 0.542 | 0.542 | 0.554 | 0.562 |
| MeVD-GRN, same-TF negatives + within-TF ranking loss | 9 | 0.593 | *0.686* | 0.553 | 0.552 | **0.567** | *0.564* |
| Logistic regression, cell data only (20 parameters; same-TF negatives) | 9 | 0.520 | 0.584 | **0.579** | **0.560** | *0.561* | 0.545 |
| LDA, cell data only (same-TF negatives) | 9 | 0.519 | 0.584 | *0.574* | *0.556* | 0.557 | 0.543 |

Knockout ground truth:

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| In-degree (training TFs' links) | 5 | 0.446 | 0.425 | 0.498 | 0.496 | 0.501 | 0.479 |
| MeVD-GRN, degree-matched negatives (headline) | 5 | **0.537** | **0.525** | *0.545* | **0.548** | **0.583** | 0.513 |
| MeVD-GRN, same-TF negatives | 5 | *0.527* | *0.496* | **0.547** | *0.541* | *0.565* | **0.516** |
| MeVD-GRN, same-TF negatives + within-TF ranking loss | 5 | 0.516 | 0.487 | 0.542 | 0.534 | 0.556 | *0.514* |
| Logistic regression, cell data only (20 parameters; same-TF negatives) | 5 | 0.379 | 0.328 | 0.428 | 0.405 | 0.389 | 0.468 |
| LDA, cell data only (same-TF negatives) | 5 | 0.384 | 0.334 | 0.439 | 0.411 | 0.396 | 0.470 |

Knockout ground truth, covariate = target in-degree over the knockout labels of the training TFs (5 datasets):

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| MeVD-GRN, degree-matched negatives (headline) | 5 | *0.537* | *0.525* | 0.607 | *0.501* | *0.504* | 0.513 |
| MeVD-GRN, same-TF negatives | 5 | 0.527 | 0.496 | *0.639* | 0.500 | 0.502 | *0.516* |
| MeVD-GRN, same-TF negatives + within-TF ranking loss | 5 | 0.516 | 0.487 | **0.642** | 0.497 | 0.499 | 0.514 |
| LDA, cell data only, all labels | 5 | 0.377 | 0.334 | 0.534 | 0.471 | 0.465 | 0.467 |
| LDA, cell data only, knockout labels only | 5 | **0.620** | **0.684** | 0.580 | **0.539** | **0.550** | **0.542** |

Paired differences, ChIP-seq (TF bootstrap; every MeVD-GRN version and the simple models on seeds 42-44):

| A | B | Caliper pair win rate, A - B [95% CI], p | Covariate-adjusted AUROC, A - B [95% CI], p |
|---|---|---|---|
| Same-TF negatives | Headline | +0.020 [+0.014, +0.027], p < 0.001 | +0.019 [+0.012, +0.025], p < 0.001 |
| + ranking loss | Same-TF negatives | +0.013 [+0.007, +0.018], p < 0.001 | +0.013 [+0.007, +0.018], p < 0.001 |
| + ranking loss | Headline | +0.033 [+0.026, +0.040], p < 0.001 | +0.031 [+0.024, +0.038], p < 0.001 |
| Logistic regression | + ranking loss | -0.011 [-0.021, -0.002], p = 0.022 | -0.006 [-0.015, +0.004], p = 0.198 |
| + ranking loss | In-degree | -0.000 [-0.009, +0.007], p = 0.872 | +0.035 [+0.027, +0.042], p < 0.001 |
| + ranking loss | LINGER (released) | +0.066 [+0.056, +0.076], p < 0.001 | +0.056 [+0.046, +0.065], p < 0.001 |

Paired differences, knockout:

| A | B | Caliper pair win rate, A - B [95% CI], p | Covariate-adjusted AUROC, A - B [95% CI], p |
|---|---|---|---|
| Same-TF negatives | Headline | -0.019 [-0.028, -0.010], p < 0.001 | -0.018 [-0.027, -0.009], p < 0.001 |
| + ranking loss | Same-TF negatives | -0.009 [-0.019, +0.001], p = 0.082 | -0.008 [-0.018, +0.001], p = 0.091 |
| + ranking loss | In-degree | +0.064 [+0.048, +0.081], p < 0.001 | +0.055 [+0.039, +0.072], p < 0.001 |
| Headline | In-degree | +0.092 [+0.075, +0.111], p < 0.001 | +0.082 [+0.065, +0.101], p < 0.001 |

## 11. Parameter ladder on the scMultiomeGRN benchmark (item 4)

- Network models fitted on the training links only: the beta-model (one parameter per TF; Chatterjee, Diaconis & Sly
  2011), the latent-space model (Hoff, Raftery & Handcock 2002) and its degree-corrected form (Krivitsky et al. 2009).
  Gaussian classifiers use MAESTRO and GRNBoost2 pair features only (32 numbers, no training-graph input).

Official split:

| Method | AUPR | AUROC | AUROC, degree-matched | AUROC, caliper-matched |
|---|---|---|---|---|
| MeVD-GRN | **0.935** | **0.924** | **0.708** | 0.560 |
| Logistic regression on the two link counts (4 parameters) | 0.931 | 0.919 | 0.671 | 0.507 |
| beta-model (one parameter per TF) | *0.934* | *0.920* | 0.695 | 0.541 |
| Latent-space model, 2 dimensions | 0.571 | 0.628 | 0.590 | 0.548 |
| Latent-space model, 4 dimensions | 0.614 | 0.679 | 0.625 | **0.566** |
| Latent-space model, 8 dimensions | 0.672 | 0.734 | 0.656 | *0.565* |
| Degree-corrected latent-space model, 2 dimensions | 0.927 | 0.911 | 0.690 | 0.540 |
| Degree-corrected latent-space model, 8 dimensions | 0.918 | 0.902 | *0.701* | 0.561 |
| LDA on cell-data pair features (Gaussian) | 0.646 | 0.628 | 0.518 | 0.503 |
| QDA on cell-data pair features | 0.655 | 0.633 | 0.504 | 0.481 |
| Gaussian naive Bayes on cell-data pair features | 0.615 | 0.601 | 0.504 | 0.485 |
| Gaussian mixture classifier on cell-data pair features | 0.610 | 0.602 | 0.516 | 0.468 |

Held-out-TF split:

| Method | AUROC, pairs with one unseen TF | AUROC, pairs of two unseen TFs | AUROC, pairs with one unseen TF, caliper-matched |
|---|---|---|---|
| MeVD-GRN | 0.753 | *0.529* | 0.487 |
| Logistic regression on the two link counts (4 parameters) | **0.779** | 0.500 | 0.509 |
| beta-model (one parameter per TF) | **0.779** | 0.500 | 0.508 |
| Latent-space model, 2 dimensions | 0.772 | 0.500 | *0.527* |
| Latent-space model, 4 dimensions | 0.776 | 0.500 | **0.528** |
| Latent-space model, 8 dimensions | 0.777 | 0.500 | 0.522 |
| Degree-corrected latent-space model, 2 dimensions | 0.776 | 0.500 | 0.515 |
| Degree-corrected latent-space model, 8 dimensions | *0.778* | 0.500 | 0.514 |
| LDA on cell-data pair features (Gaussian) | 0.574 | 0.493 | 0.494 |
| QDA on cell-data pair features | 0.583 | 0.528 | 0.481 |
| Gaussian naive Bayes on cell-data pair features | 0.558 | 0.493 | 0.481 |
| Gaussian mixture classifier on cell-data pair features | 0.562 | **0.545** | 0.493 |

## 12. Label-free, non-GNN models on BEAR-GRN (item 5)

- No labels at all, one model per dataset scores every TF, as the released BEAR-GRN methods do.

ChIP-seq ground truth:

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| Gaussian graphical model (ridge neighbourhood regression) | 9 | 0.502 | 0.501 | 0.506 | 0.505 | *0.505* | 0.502 |
| RegDiffusion (diffusion model with a learned gene x gene adjacency) | 9 | 0.505 | 0.510 | *0.520* | **0.511** | **0.511** | *0.507* |
| DeepSEM (sparse structural-equation VAE) | 9 | *0.514* | **0.526** | **0.531** | **0.511** | **0.511** | **0.513** |
| Pearson | 9 | 0.505 | 0.505 | 0.509 | 0.503 | 0.503 | 0.505 |
| GRNBoost2 | 9 | 0.508 | 0.501 | 0.504 | 0.504 | *0.505* | **0.513** |
| SCENIC+ (released) | 9 | 0.501 | 0.500 | 0.501 | 0.501 | 0.501 | 0.502 |
| LINGER (released) | 9 | **0.520** | *0.519* | 0.515 | *0.507* | **0.511** | *0.507* |

Knockout ground truth:

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| Gaussian graphical model (ridge neighbourhood regression) | 5 | *0.523* | *0.534* | 0.528 | *0.527* | *0.526* | 0.508 |
| RegDiffusion (diffusion model with a learned gene x gene adjacency) | 5 | 0.489 | 0.487 | 0.502 | 0.493 | 0.493 | 0.497 |
| DeepSEM (sparse structural-equation VAE) | 5 | 0.506 | 0.505 | *0.540* | 0.507 | 0.508 | 0.503 |
| Pearson | 5 | **0.540** | **0.559** | **0.558** | **0.545** | **0.547** | *0.511* |
| GRNBoost2 | 5 | 0.501 | 0.512 | 0.511 | 0.511 | 0.510 | 0.501 |
| SCENIC+ (released) | 5 | 0.501 | 0.502 | 0.502 | 0.502 | 0.502 | 0.500 |
| LINGER (released) | 5 | 0.514 | 0.459 | 0.512 | 0.489 | 0.483 | **0.522** |

## 13. Conclusions and next steps

**Hub-controlled evaluation (items 1-2)**
- Every hub-controlled test has a published counterpart: covariate-adjusted AUROC (Janes & Pepe 2009), matched
  estimation of it (caliper; Austin 2011), degree-corrected negatives (Aiyappa et al., ICML 2025). Only the 0.1 caliper
  width on log-degree is a new choice.
- BEAR-GRN ChIP: no released method exceeds 0.510 caliper-matched AUROC (CellOracle). MeVD-GRN reaches
  0.524 caliper-matched and 0.537 covariate-adjusted,
  level with the in-degree rule (0.525,
  0.532).
- BEAR-GRN KO: the in-degree rule counted over knockout labels alone scores
  0.693 caliper-matched, above every method. With that
  in-degree as the covariate, MeVD-GRN falls to 0.501; the degree-corrected test
  gives the same picture (0.510).

**Simple models (item 4)**
- BEAR-GRN ChIP: logistic regression on 19 cell-data features (20 parameters) reaches
  0.560 caliper-matched and
  0.561 covariate-adjusted, above the headline MeVD-GRN. Tested: retraining MeVD-GRN with negatives drawn from the same TF as each link raises ChIP
  caliper-matched AUROC from 0.523 to 0.542
  (9 datasets, seeds 42-44); adding a within-TF ranking loss raises it to
  0.552 and the covariate-adjusted AUROC to
  0.567. MeVD-GRN is then ahead of the logistic
  regression on the caliper pair win rate (LR minus MeVD-GRN
  -0.011 [-0.021, -0.002], p = 0.022), level on the covariate-adjusted AUROC, and
  still behind on the pooled caliper-matched AUROC (0.560). On KO
  same-TF negatives cost -0.019 [-0.028, -0.010], p < 0.001; at chance for every
  version with the knockout-label covariate.
- BEAR-GRN KO, knockout-label covariate: knockout-trained cell-data LDA keeps
  0.539 caliper-matched, the largest signal left
  beyond hubness on KO (Pearson 0.516).
- scMultiomeGRN: the beta-model (one parameter per TF) matches MeVD-GRN on the official test
  (0.934 vs 0.935 AUPR); a 4-dimensional latent-space model gives the best
  caliper-matched AUROC (0.566 vs 0.560). On pairs
  with one unseen TF every network model scores 0.772-0.779
  vs MeVD-GRN 0.753.

**ATAC (item 3)**
- MeVD-GRN gains nothing from ATAC on either benchmark: BEAR-GRN ChIP caliper-matched
  0.523 full, 0.521 removed,
  0.522 shuffled (caliper pair win rate, full minus removed
  +0.000 [-0.004, +0.004], p = 0.939; full minus shuffled +0.000 [-0.004, +0.004], p = 0.993); scMultiomeGRN AUPR 0.935 /
  0.935 / 0.935.
- scMultiomeGRN (official code) is unchanged with its ATAC features shuffled (0.919 vs
  0.918 AUPR), although that benchmark's ground truth is built from
  ATAC peaks.
- LINGER re-run (Macrophage_S1, Macrophage_S2, K562, iPS, slide 6),
  caliper-matched AUROC, mean over the 5 runs: full 0.520,
  peaks shuffled 0.522, fully randomised
  0.521: no loss without ATAC under hub control. On BEAR-GRN's own metric
  (no hub control) the differences go both ways (full ahead on Macrophage_S2, behind on K562), within run-to-run noise.

**Label-free, non-GNN models (item 5)**
- DeepSEM, RegDiffusion and the ridge Gaussian graphical model score
  0.505-0.511
  caliper-matched on ChIP, the level of the released BEAR-GRN methods.

**Next steps (for discussion)**
- Adopt same-TF negatives + within-TF ranking loss for ChIP-style evaluation; understand the small KO cost.
- Report BEAR-GRN with the covariate-adjusted and degree-corrected AUROC next to the standard metrics, and KO with the
  knockout-label covariate.
- Decide the role of ATAC in MeVD-GRN: no test shows a contribution.
