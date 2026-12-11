# Degree-controlled evaluation, ATAC value, simple models, non-GNN models and PBMC10k

Advisor meeting, follow-up on the feedback of 19 November 2026. Covers the work from 15 November to 4 December 2026
(the meetings of 22 and 29 November did not take place). In every table **bold** marks the best value in a column and
*italics* the second best.

---

## Slide 1. Summary

- **Metric sources, Part 1 (slides 2-4).** Degree-matched test negatives are published (Aiyappa et al., ICML 2025; Cappelletti
  et al., Bioinformatics Advances 2024; BioGraphBench-PPI, Frontiers in Bioinformatics 2026). The caliper test is the
  covariate-adjusted ROC of biostatistics (Janes & Pepe, Biometrika 2009) with degree as the covariate. No
  link-prediction paper uses a caliper on degree; the statistical method is established.
- **Hub control on BEAR-GRN, Part 2 (slides 5-9).** On ChIP, no released method exceeds
  0.510 caliper-matched AUROC (CellOracle). MeVD-GRN:
  0.524 caliper-matched, 0.537 covariate-adjusted,
  level with the in-degree rule. The covariate counts ChIP and knockout labels together; on K562, in-degree over ChIP
  labels alone still scores 0.610 caliper-matched under it, so the ChIP matched numbers are upper
  bounds until re-scored on all 9 datasets.
- **ATAC on BEAR-GRN, Part 3 (slides 10-15):** no model gains from ATAC. MeVD-GRN, ChIP caliper-matched AUROC: full
  0.523, ATAC removed 0.521, ATAC shuffled
  0.522 (9 datasets, 3 seeds). LINGER re-run (Macrophage_S1, Macrophage_S2, K562, iPS; mean of
  5 runs): full 0.520, peaks shuffled
  0.522, fully randomised 0.521.
- **The scMultiomeGRN benchmark, Part 4 (slides 16-21):** MeVD-GRN and scMultiomeGRN are unchanged without ATAC; scMultiomeGRN's
  input graph is 90% of the ATAC-derived answer key and explains its score. The beta-model (one parameter per TF)
  matches MeVD-GRN on the official test (0.934 vs 0.935 AUPR).
- **Simple models, Part 5 (slides 22-27):** on BEAR-GRN ChIP a 20-parameter logistic regression on cell data reaches
  0.560 caliper-matched AUROC (MeVD-GRN
  0.524). On KO, the in-degree counted over knockout labels alone scores
  0.693 caliper-matched; with it as the covariate MeVD-GRN
  falls to 0.501. DeepSEM, RegDiffusion and a ridge Gaussian graphical model score at
  the level of the released methods.
- **MeVD-GRN retrained, Part 6 (slides 28-32):** same-TF negatives plus a within-TF ranking loss raise its ChIP caliper-matched
  AUROC from 0.523 to 0.552 and the covariate-adjusted
  AUROC to 0.567. It is then ahead of the logistic regression on the caliper pair win
  rate and level on the covariate-adjusted AUROC. KO stays at chance with the knockout-label covariate.
- **PBMC10k, Part 7 (slides 33-36):** LINGER re-run on the same cells reproduces its published score
  (0.709 vs 0.714 AUROC) and is ahead of MeVD-GRN like-for-like
  (0.709 vs 0.588); the earlier "MeVD-GRN 0.734 vs LINGER
  0.714" compared different gene sets and is withdrawn. Both methods' scores are TF-agnostic (another TF's row
  scores as well as the TF's own) and below a ranker on the target's ATAC activity alone.

---

## Slide 2. Part 1: Metric sources

Where each metric comes from, and which are own.

---

## Slide 3. Where each metric in this deck comes from (item 1)

| Metric | Slides | Defined in | Published, or own |
|---|---|---|---|
| AUROC and AUPR, official split of the scMultiomeGRN benchmark | 17, 18, 19 | [scMultiomeGRN, NAR 2025](https://doi.org/10.1093/nar/gkaf138) | Published (the benchmark's own metrics) |
| BEAR-GRN's own AUROC: edges a method outputs, kept if TF and target are in the ground truth, equal positives and negatives | 14, 15 | [BEAR-GRN, Nat. Commun. 2026](https://doi.org/10.1038/s41467-026-77838-w) | Published (the benchmark's own metric) |
| Cistrome AUROC and AUPR ratio, PBMC10k | 34 | [LINGER, Nat. Biotechnol. 2024](https://doi.org/10.1038/s41587-024-02182-7) | Published (the benchmark's own metrics) |
| Degree-corrected AUROC (non-links drawn with the links' endpoint-degree distributions) | 6, 7, 11, 23, 24, 25, 26, 29, 30 | [Aiyappa et al., ICML 2025](https://arxiv.org/abs/2405.14985) | Published, used as defined |
| Covariate-adjusted AUROC (AUROC within covariate strata, weighted by positives) | 6, 7, 8, 11, 13, 23, 24, 25, 26, 29, 30, 31 | [Janes & Pepe, Biometrika 2009](https://doi.org/10.1093/biomet/asp002); [Pepe, Fan & Seymour, Acad. Radiol. 2013](https://doi.org/10.1016/j.acra.2013.03.004); popularity strata in recommender evaluation: [Bellogin et al., Inf. Retr. J. 2017](https://doi.org/10.1007/s10791-017-9312-z) | Published method; the strata (TF x 20 in-degree groups) are own |
| Caliper-matched AUROC (non-link within 0.1 log-degree, else the link is dropped) | 6, 7, 8, 11, 12, 17, 18, 19, 20, 23, 24, 25, 26, 29, 30 | Caliper matching: [Rosenbaum & Rubin, Am. Stat. 1985](https://doi.org/10.1080/00031305.1985.10479383); [Austin, Pharm. Stat. 2011](https://doi.org/10.1002/pst.433); dropped units: [Stuart, Stat. Sci. 2010](https://doi.org/10.1214/09-STS313); matched case-control ROC: [Janes & Pepe, Biometrics 2008](https://doi.org/10.1111/j.1541-0420.2007.00823.x) | Published method; applying it to node degree and the pooled estimator are own |
| Degree-matched AUROC (each link paired with a non-link of similar endpoint degrees) | 6, 7, 11, 17, 18, 19, 23, 24, 25, 26, 29, 30 | Closest: [BioGraphBench-PPI, Front. Bioinform. 2026](https://doi.org/10.3389/fbinf.2026.1966469) and [Cappelletti et al., Bioinform. Adv. 2024](https://doi.org/10.1093/bioadv/vbae036) (degree-aware negatives) | Own: the published versions match the degree distribution, not each pair |
| Caliper pair win rate (share of matched pairs in which the link outscores its non-link) | 8, 29, 31 | none | Own |
| AUROC on all measured pairs, non-output pairs scored 0; AUROC per TF (mean over TFs) | 6, 7, 11, 13, 23, 24, 25, 26, 29, 30 | none (variant of BEAR-GRN's AUROC on one fixed pair set) | Own |
| Covariate choice: in-degree over the training TFs' labels; knockout-label and ChIP-label versions | 6, 7, 8, 11, 23, 24, 25, 26, 29, 30 | none | Own |
| AUROC on pairs with one or two unseen TFs (held-out-TF split) | 20 | Pair classes C2 and C3 of [Park & Marcotte, Nat. Methods 2012](https://doi.org/10.1038/nmeth.2259) | Published idea; the split is own |
| TF-specificity checks: own TF's row vs another TF's row, mean row, TF-agnostic ATAC ranker | 35 | none | Own |
| Paired TF-level bootstrap of differences | 31 | standard percentile bootstrap, resampling TFs | Standard method, own application |

- Screenshots of the defining passages and of the tables or figures where each published metric is used: slides 2a-2e.
- No paper was found that applies a caliper on node degree to link-prediction negatives; the claim is the transfer of
  standard matching methods to a covariate (degree) that recent work shows confounds the evaluation.
- Full survey (33 sources, verification log): `docs/reference/lit_survey/degree_controlled_evaluation.md`.

---

## Slide 3a. Sources: degree-corrected and degree-matched negatives

Degree-corrected test, definition ([Aiyappa et al., ICML 2025](https://arxiv.org/abs/2405.14985), arXiv version p. 5):

![Aiyappa et al., definition of the degree-corrected benchmark](figures/metric_sources/aiyappa_degree_corrected.png)

Where it is used: method ranks change between the original and the degree-corrected benchmark (p. 6, Fig. 2):

![Aiyappa et al., Fig. 2](figures/metric_sources/aiyappa_fig2.png)

Degree-matched negatives, definition ([BioGraphBench-PPI, Front. Bioinform. 2026](https://doi.org/10.3389/fbinf.2026.1966469), p. 3) and use (p. 6, Table 3):

![BioGraphBench-PPI, degree-matched contract](figures/metric_sources/biographbench_degree_matched.png)

![BioGraphBench-PPI, Table 3](figures/metric_sources/biographbench_table3.png)

Degree-aware evaluation negatives ([Cappelletti et al., Bioinform. Adv. 2024](https://doi.org/10.1093/bioadv/vbae036); quoted from the full text, the PDF could not be downloaded):

- "we randomly sample two edges e1=(s1,d1), e2=(s2,d2) from U{1,|E|}, and build a new negative edge by connecting the
  source node of e1 and the destination node of e2"
- "a different sampling mechanism that assigns a number of negative edges to each node proportional to its node degree
  ... (DANS)"

---

## Slide 3b. Sources: caliper matching and the covariate-adjusted AUROC

Caliper, definition ([Stuart, Stat. Sci. 2010](https://doi.org/10.1214/09-STS313), arXiv version p. 8):

![Stuart 2010, caliper](figures/metric_sources/stuart_caliper.png)

Caliper width ([Austin, Pharm. Stat. 2011](https://doi.org/10.1002/pst.433); quoted from the full text, the PDF could not be downloaded):

- "pairs of treated and untreated subjects are formed whose propensity scores differ by at most a pre-specified amount
  (the caliper width)"
- "we recommend that researchers match on the logit of the propensity score using calipers of width equal to 0.2 of the
  standard deviation of the logit of the propensity score"

Matched case-control ROC and covariate-adjusted AUC ([Pepe, Fan & Seymour, Acad. Radiol. 2013](https://doi.org/10.1016/j.acra.2013.03.004); quoted from the full text):

- "For each case with disease one ascertains for the study a set of controls with the same covariate values as the
  case. This practice is called matching."
- "Matching eliminates the potential for covariates to make the diagnostic test appear more accurate than it is."
- "the [A]AUC is a weighted average of the X-category specific AUCs"

Covariate-adjusted ROC ([Janes & Pepe, Biometrika 2009](https://doi.org/10.1093/biomet/asp002); quoted from the abstract): "we propose the covariate-adjusted receiver operating
characteristic curve, a measure of covariate-adjusted classification accuracy."

- These are statistics papers on diagnostic tests and causal inference; they have no link-prediction result tables.
  [Rosenbaum & Rubin, Am. Stat. 1985](https://doi.org/10.1080/00031305.1985.10479383) and [Janes & Pepe, Biometrics 2008](https://doi.org/10.1111/j.1541-0420.2007.00823.x) are cited for the method only (no screenshot).

---

## Slide 3c. Sources: BEAR-GRN's own metric

Edges kept for scoring ([BEAR-GRN, Nat. Commun. 2026](https://doi.org/10.1038/s41467-026-77838-w), Methods, p. 17):

![BEAR-GRN, edge filter](figures/metric_sources/bear_filter.png)

AUROC with equal positives and negatives (p. 17):

![BEAR-GRN, AUROC](figures/metric_sources/bear_auroc.png)

Where it is used: AUROC per method and dataset, ChIP-seq and knockout ground truth (p. 4, Fig. 2c-d):

![BEAR-GRN, Fig. 2c-d](figures/metric_sources/bear_fig2cd.png)

---

## Slide 3d. Sources: scMultiomeGRN's metrics and split

Ground-truth graph ([scMultiomeGRN, NAR 2025](https://doi.org/10.1093/nar/gkaf138), p. 3) and the tenfold split (p. 4):

![scMultiomeGRN, ground truth](figures/metric_sources/scmgrn_groundtruth.png)

![scMultiomeGRN, split](figures/metric_sources/scmgrn_split_b.png)

Metrics (p. 5):

![scMultiomeGRN, metrics](figures/metric_sources/scmgrn_metrics.png)

Where they are used: comparison with baselines on lung (p. 7, Fig. 2B) and the ATAC-only / scRNA-only ablation
(p. 8, Fig. 3A-B):

![scMultiomeGRN, Fig. 2B](figures/metric_sources/scmgrn_fig2b.png)

![scMultiomeGRN, Fig. 3A-B](figures/metric_sources/scmgrn_fig3ab.png)

---

## Slide 3e. Sources: LINGER's PBMC10k metrics

AUPR ratio, definition ([LINGER, Nat. Biotechnol. 2024](https://doi.org/10.1038/s41587-024-02182-7), Methods, p. 14):

![LINGER, AUPR ratio](figures/metric_sources/linger_auprratio.png)

Where it is used: STAT1 ChIP-seq ROC and PR curves and AUC over the Cistrome datasets (p. 6, Fig. 4a-c):

![LINGER, Fig. 4a-c](figures/metric_sources/linger_fig4.png)

---

## Slide 4. Conclusions, Part 1: metric sources

- **Published, used as defined:** the AUROC / AUPR of scMultiomeGRN, BEAR-GRN's own AUROC, LINGER's AUPR ratio, and
  degree-corrected negatives (Aiyappa et al., ICML 2025).
- **Published method, own settings:** the covariate-adjusted AUROC (Janes & Pepe 2009) and caliper matching
  (Rosenbaum & Rubin 1985; Austin 2011). In-degree as the covariate, the 0.1 caliper width on log-degree, the in-degree
  groups and the pooled caliper AUROC are own choices.
- **Own:** the pair-level degree-matched AUROC, the caliper pair win rate, the AUROC over all measured pairs and per
  TF, and the PBMC10k TF-specificity controls.

---

## Slide 5. Part 2: Hub control

BEAR-GRN methods against the in-degree rule.

---

## Slide 6. BEAR-GRN under degree control: ChIP-seq ground truth (item 2)

- Covariate = target in-degree among the training TFs of the fold that holds the scored TF out (never the scored TF's
  own labels). Every method is scored on identical pairs; non-output pairs score 0.
- Degree-matched and caliper-matched pair each link (t, g) with a non-link (t, g') of the same TF, so the TF's own
  number of targets cannot help either. Covariate-adjusted = AUROC within (TF, in-degree group) cells, weighted by
  links. Degree-corrected = non-links drawn with the links' endpoint-degree distributions (Aiyappa et al.).
- The in-degree baseline is the covariate, so it scores about 0.5 on the caliper-matched and covariate-adjusted tests.
- The in-degree counts all label files of the training TFs (ChIP and knockout). For the ChIP ground truth that is
  too weak a control on the datasets with knockout labels (slide 8).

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

---

## Slide 7. BEAR-GRN under degree control: knockout ground truth (item 2)

- Same tests and covariate as slide 6; 5 datasets have knockout ground truth.
- With the knockout-label covariate MeVD-GRN falls to chance (slide 25).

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

---

## Slide 8. Check of the ChIP matched tests: covariate counted over ChIP labels only (K562)

- Parts 2, 3, 5 and 6 use one covariate for every ground truth: target in-degree over all label files of the
  training TFs (ChIP and knockout). For KO this was already shown to be too weak and replaced by the knockout-label
  in-degree (slides 25 and 30). The same check for ChIP was run on K562 (seed-42 folds,
  all ChIP-scored TFs).
- Same matched tests and pairs as before; only the covariate changes to the in-degree over the training TFs' ChIP
  labels. The two covariates differ only on the 6 datasets that have knockout labels.

| Score | Covariate over all labels: caliper-matched | caliper pair win rate | covariate-adjusted | Covariate over ChIP labels: caliper-matched | caliper pair win rate | covariate-adjusted |
|---|---|---|---|---|---|---|
| In-degree over the ChIP labels of the training TFs (the new covariate) | **0.610** | **0.687** | **0.667** | 0.526 | **0.633** | 0.529 |
| In-degree over all labels of the training TFs (the covariate of Parts 2, 3, 5 and 6) | 0.520 | 0.604 | 0.522 | 0.521 | 0.561 | 0.511 |
| MeVD-GRN, same-TF negatives + within-TF ranking loss | 0.564 | *0.617* | *0.601* | *0.535* | *0.578* | **0.549** |
| Logistic regression, cell data only (20 parameters) | *0.580* | 0.588 | 0.584 | **0.539** | 0.544 | *0.535* |

- **The covariate of Parts 2, 3, 5 and 6 does not control ChIP hubness on K562:** the ChIP-label in-degree scores
  0.610 caliper-matched and 0.667 covariate-adjusted under it, above every method.
- **With the ChIP-label covariate,** MeVD-GRN (ranking loss) falls from 0.564 to
  0.535 caliper-matched and from 0.601 to 0.549
  covariate-adjusted; the logistic regression falls to 0.539 / 0.535. Both stay
  above the covariate itself (0.526 / 0.529), so a smaller TF-specific signal
  remains.
- The caliper pair win rate still favours in-degree (0.633 vs MeVD-GRN 0.578): the
  +-0.1 caliper leaves a degree difference inside each pair (slide 31). The covariate-adjusted AUROC is
  the statistic to use.
- One dataset, one seed. Pending: re-score every method on all 9 datasets with the ChIP-label covariate, as done
  for KO; until then the ChIP matched numbers of Parts 2, 3, 5 and 6 are upper bounds.

---

## Slide 9. Conclusions, Part 2: hub control on BEAR-GRN

- **ChIP:** no released method exceeds 0.510 caliper-matched AUROC (CellOracle). MeVD-GRN reaches
  0.524 caliper-matched and 0.537 covariate-adjusted,
  level with the in-degree rule (0.525,
  0.532).
- **KO:** MeVD-GRN leads caliper-matched (0.546), but the in-degree over knockout labels
  alone scores 0.693; with it as the covariate MeVD-GRN falls to
  0.501 (slide 25).
- **Covariate source:** on K562 the ChIP-label in-degree scores 0.610 caliper-matched under the
  all-label covariate; with the ChIP-label covariate retrained MeVD-GRN keeps 0.549
  covariate-adjusted (in-degree 0.529).
- **Consequence:** the covariate must count the ground truth's own label source; the ChIP matched numbers of
  Parts 2, 3, 5 and 6 are upper bounds until re-scored on all 9 datasets.

---

## Slide 10. Part 3: ATAC on BEAR-GRN

MeVD-GRN and a LINGER re-run without ATAC.

---

## Slide 11. How much ATAC adds on BEAR-GRN: MeVD-GRN (item 3)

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

---

## Slide 12. LINGER re-run under the ATAC conditions: setup and caliper-matched AUROC (item 3)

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

---

## Slide 13. LINGER re-run under the ATAC conditions: AUROC and covariate-adjusted AUROC (item 3)

- Same runs as slide 12. Without hub control, and within in-degree groups, the three ATAC conditions
  stay within run-to-run noise.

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

---

## Slide 14. LINGER re-run on BEAR-GRN's own metric, next to the paper's numbers (item 3)

- BEAR-GRN's own metric: AUROC over the edges a method outputs that fall in the ground-truth universe; no hub control.
  ChIP-seq ground truth. Our metric port reproduces the paper's released-network numbers to within 0.005.
- The paper has no ATAC-only shuffle: its "ATAC-gene shuffle" permutes both the expression rows and the ATAC data (a
  near-null baseline), and those runs are scored on about 10% as many edges. Its ATAC-only test is cross-cell-type
  substitution (ATAC from another cell type), where only LINGER is sensitive.

| Dataset | Seed | Paper: LINGER | Paper: RNA and ATAC both shuffled (its near-null baseline) | Released, our scoring | Re-run, full data | Re-run, ATAC peaks shuffled | Re-run, ATAC fully randomised |
|---|---|---|---|---|---|---|---|
| Macrophage_S1 | 0 | 0.596 | 0.466 | 0.597 | 0.523 | 0.538 | 0.529 |
| Macrophage_S1 | 1 | 0.596 | 0.466 | 0.597 | 0.573 | 0.543 | 0.549 |
| Macrophage_S2 | 0 | 0.547 | 0.551 | 0.546 | 0.557 | 0.538 | 0.513 |
| K562 | 0 | 0.536 | 0.513 | 0.536 | 0.555 | 0.563 | 0.551 |
| iPS | 0 | 0.501 | 0.495 | 0.496 | 0.483 | 0.492 | 0.508 |

- The differences between the conditions go both ways (full ahead on Macrophage_S2, behind on K562), within
  run-to-run noise (compare the two Macrophage_S1 seeds).

---

## Slide 15. Conclusions, Part 3: ATAC on BEAR-GRN

- **MeVD-GRN:** no gain from ATAC. ChIP caliper-matched 0.523 full,
  0.521 removed, 0.522
  shuffled (caliper pair win rate, full minus removed +0.000 [-0.004, +0.004], p = 0.939).
- **LINGER re-run:** caliper-matched 0.520 /
  0.522 / 0.521 (full /
  peaks shuffled / fully randomised, mean of 5 runs): no loss without ATAC under hub control.
- **BEAR-GRN's own metric:** without hub control the differences go both ways (full ahead on Macrophage_S2, behind
  on K562), within run-to-run noise.
- **The paper's shuffle:** its "ATAC-gene shuffle" permutes RNA and ATAC together, so it does not test ATAC alone.

---

## Slide 16. Part 4: scMultiomeGRN

ATAC, the input graph and the parameter ladder.

---

## Slide 17. How much ATAC adds on the scMultiomeGRN benchmark (item 3)

- The ground-truth network of this benchmark is itself built from the ATAC peaks (motif in an open promoter), so ATAC
  could only look more useful here than it is; BEAR-GRN (slides 11-14) is the clean test.

| Method | AUPR | AUROC | AUROC, degree-matched | AUROC, caliper-matched |
|---|---|---|---|---|
| MeVD-GRN, full data | **0.935** | **0.924** | **0.708** | *0.560* |
| MeVD-GRN, every ATAC input removed | **0.935** | **0.924** | *0.707* | *0.560* |
| MeVD-GRN, every ATAC input shuffled across genes | **0.935** | *0.923* | *0.707* | **0.565** |
| scMultiomeGRN, full data | *0.919* | 0.913 | 0.651 | 0.524 |
| scMultiomeGRN, ATAC removed (RNA only) | 0.916 | 0.910 | 0.650 | 0.511 |
| scMultiomeGRN, ATAC shuffled across TFs | 0.918 | 0.912 | 0.651 | 0.524 |

---

## Slide 18. Does scMultiomeGRN use ATAC? Its ablations, and how its graph is built (item 3)

- How the benchmark is built (scMultiomeGRN paper, "Construction of initial adjacency matrix" and "Dataset split";
  same in the official code): the ground-truth TF-TF network comes from scATAC-seq and motifs only. Peaks open in at
  least 10% of cells are scanned with FIMO (p <= 1e-6); TF A is linked to TF B if a binding site of B lies in A's
  promoter (TSS +- 2 kb). Its positive links are split tenfold: 9 tenths form the graph the model receives as input
  (the "known-links graph"), the remaining tenth is the test set.
- So the input graph is ATAC-derived, but it enters the model as labels (90% of the answer key), not as ATAC data.
  The ATAC data the model reads is the MAESTRO accessibility of each TF in each cell (node features).

Official split, 12 cell types x 10 folds:

| Method | AUPR | AUROC | AUROC, degree-matched | AUROC, caliper-matched |
|---|---|---|---|---|
| scMultiomeGRN, full model (ATAC + RNA) | 0.919 | 0.913 | 0.651 | *0.524* |
| RNA only (ATAC removed) | 0.916 | 0.910 | 0.650 | 0.511 |
| ATAC shuffled across TFs | 0.918 | 0.912 | 0.651 | *0.524* |
| ATAC only (RNA removed) | 0.916 | 0.912 | 0.649 | 0.522 |
| Without the pair histograms | 0.920 | 0.914 | 0.651 | 0.523 |
| Without the known-links graph | 0.826 | 0.815 | 0.600 | 0.501 |
| STRING network instead of the known links | 0.781 | 0.770 | 0.580 | 0.496 |
| Beta-model on the training links (no cell data) | **0.934** | **0.920** | **0.695** | **0.541** |
| Logistic regression on the two link counts (no cell data) | *0.931* | *0.919* | *0.671* | 0.507 |
| Degree product of the training links (no fit, no cell data) | 0.924 | 0.912 | 0.653 | 0.506 |
| Correlation of MAESTRO accessibility (no labels, no graph) | 0.528 | 0.520 | 0.519 | 0.511 |
| Logistic regression on MAESTRO accessibility only (no graph) | 0.699 | 0.674 | 0.545 | 0.487 |

Per dataset:

| scMultiomeGRN variant | Lung (9 cell types): AUPR | p vs full | Blood (3 cell types): AUPR | p vs full |
|---|---|---|---|---|
| Full model (ATAC + RNA) | 0.917 | – | 0.919 | – |
| RNA only (ATAC removed) | 0.914 | 0.49 | 0.919 | 0.29 |
| ATAC only (RNA removed) | 0.917 | 0.74 | 0.912 | < 0.001 |
| Without the known-links graph | 0.906 | < 0.001 | 0.585 | < 0.001 |

- **Neither modality matters:** ATAC removed 0.916
  (p = 0.242), ATAC shuffled
  0.918
  (p = 0.426), RNA removed
  0.916
  (p = 0.227), against
  0.919 for the full model.
- **Only the known-links graph matters:** without it AUPR falls to
  0.826 (blood 0.585).
  Rules that only count the training links score as high or higher with no cell data
  (0.924-0.934). The
  0.916 with ATAC only is what the training graph gives on
  its own, not evidence that ATAC is used.
- **Under hub control every variant is near chance** (caliper-matched AUROC
  0.496-0.524):
  what carries over from the 9 training tenths to the test tenth is which TFs have many links (open, motif-rich
  promoters), not which pairs are linked.
- **Lung has no real RNA:** its "scRNA" matrix is gene-body accessibility from the same sci-ATAC experiment (GEO
  GSE149683), so on 9 of 12 cell types "RNA only" is not ATAC-free. Blood (real scRNA, separate experiment) is the
  clean test: RNA only equals the full model there.
- **The paper's Fig. 3A is not reproduced:** it reports (lymphoid, AUROC / AUPR) ATAC only 0.79 / 0.66, scRNA only
  0.38 / 0.44, fused 0.93 / 0.86. Our switch turns off one modality in the official code and keeps the rest of the
  model; the paper's single-modality runs are separate model variants, not re-run here.
- **Conclusion:** the benchmark's labels come from ATAC, but scMultiomeGRN does not use the ATAC data; its score comes
  from the ATAC-derived answer key it is given as the training graph. A model that used the ATAC data fully could
  re-derive the ground truth with the same motif scan (AUPR 1.0 by construction).

---

## Slide 19. Parameter ladder on the scMultiomeGRN benchmark: official split (item 4)

- Network models fitted on the training links only: the beta-model (one parameter per TF; Chatterjee, Diaconis & Sly
  2011), the latent-space model (Hoff, Raftery & Handcock 2002) and its degree-corrected form (Krivitsky et al. 2009).
  Gaussian classifiers use MAESTRO and GRNBoost2 pair features only (32 numbers, no training-graph input).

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

- The beta-model (one parameter per TF) matches MeVD-GRN (0.934 vs
  0.935 AUPR); a 4-dimensional latent-space model gives the best caliper-matched AUROC.

---

## Slide 20. Parameter ladder on the scMultiomeGRN benchmark: held-out-TF split (item 4)

- Same models; the test TFs never appear in training.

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

- On pairs with one unseen TF every network model scores 0.772-0.779
  vs MeVD-GRN 0.753; under the caliper every model is near chance.

---

## Slide 21. Conclusions, Part 4: the scMultiomeGRN benchmark

- **Ground truth:** built from ATAC peaks and motifs; 90% of the answer key is the model's own input graph.
- **ATAC:** removing or shuffling it leaves MeVD-GRN at 0.935 AUPR; scMultiomeGRN is unchanged with
  its ATAC shuffled (0.919 vs 0.918).
- **The graph is the signal:** link-count rules with no cell data match the deep models on AUPR; under hub control
  every scMultiomeGRN variant is near chance.
- **Parameter ladder:** the beta-model (one parameter per TF) matches MeVD-GRN (0.934 vs
  0.935 AUPR); a 4-dimensional latent-space model has the best caliper-matched AUROC
  (0.566 vs 0.560).
- **Unseen TFs:** on pairs with one unseen TF every network model scores 0.772-0.779
  vs MeVD-GRN 0.753; under the caliper every model is near chance.

---

## Slide 22. Part 5: Simple models

Supervised and label-free models on BEAR-GRN.

---

## Slide 23. Simple and Gaussian models on BEAR-GRN, ChIP (item 4)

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

---

## Slide 24. Simple and Gaussian models on BEAR-GRN, knockout ground truth (item 4)

- Training labels as for MeVD-GRN: binding (ChIP-derived) and knockout labels pooled. Binding labels dominate, and
  the models then rank knockout targets below chance within a TF. Slide 25 trains the same models on
  the knockout labels only.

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

---

## Slide 25. Knockout labels only, and the knockout-label covariate (item 4)

- Same models trained on the knockout labels only (6 datasets with knockout labels; same folds).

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

- The matched tests above control the in-degree counted over all label files. Trained on knockout labels only, the
  models pick up "genes that many knockouts affect", a hub of the knockout network that this covariate does not
  control; the in-degree rule on knockout labels alone measures how much of the gain that is.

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

- With this covariate MeVD-GRN is at chance (0.501 caliper-matched); knockout-trained
  cell-data LDA keeps 0.539.

---

## Slide 26. Label-free, non-GNN models on BEAR-GRN (item 5)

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

---

## Slide 27. Conclusions, Part 5: simple models

- **ChIP:** logistic regression on 19 cell-data features (20 parameters) reaches
  0.560 caliper-matched and
  0.561 covariate-adjusted, above MeVD-GRN
  (0.524 / 0.537).
- **KO, knockout-label covariate:** knockout-trained cell-data LDA keeps
  0.539 caliper-matched, the largest signal left beyond
  hubness (Pearson 0.516); MeVD-GRN is at chance
  (0.501).
- **Label-free:** DeepSEM, RegDiffusion and the ridge Gaussian graphical model score
  0.505-0.511 caliper-matched on ChIP,
  the level of the released BEAR-GRN methods.

---

## Slide 28. Part 6: MeVD-GRN retrained

Same-TF negatives and a within-TF ranking loss.

---

## Slide 29. MeVD-GRN retrained with same-TF negatives and a within-TF ranking loss: ChIP

- Same-TF negatives (only the training negatives change). Headline MeVD-GRN: a negative's TF is drawn by out-degree
  and its target by in-degree, independently, so a TF's negatives match its links only on average and targets follow
  the in-degree. Same-TF: every TF gets non-links in proportion to its links, targets drawn uniformly among its
  non-links (the rule of the simple models on slides 23-24). On dense datasets a hub TF has
  few non-links and gets all of them.
- Within-TF ranking loss (on top of same-TF negatives): each training link (t, g) is paired with 2 non-links (t, g')
  of the same TF from the training pool; loss = softplus(-(s(t, g) - s(t, g'))), i.e. the model is trained on the
  ranking the caliper test scores (a link above its own TF's non-links), instead of on absolute link probability.
  Validation and early stopping unchanged.
- Same 9 datasets, TF-held-out folds, model and seeds 42-44 as the headline rows shown.
- Result (caliper pair win rate, difference [95% CI], p; slide 31): same-TF negatives
  +0.020 [+0.014, +0.027], p < 0.001; the ranking loss adds +0.013 [+0.007, +0.018], p < 0.001. With both, MeVD-GRN is ahead of the
  logistic regression on the pair win rate (LR minus MeVD-GRN -0.011 [-0.021, -0.002], p = 0.022) and level on the
  covariate-adjusted AUROC (0.567 vs 0.561;
  -0.006 [-0.015, +0.004], p = 0.198). On the caliper-matched AUROC the logistic regression stays
  ahead (0.560 vs 0.552): that AUROC pools
  all matched pairs, so it also compares a link of one TF with a non-link of another TF, which the ranking loss never
  trains.

ChIP-seq ground truth:

| Method | Datasets | AUROC | AUROC per TF | degree-matched | caliper-matched | covariate-adjusted | degree-corrected |
|---|---|---|---|---|---|---|---|
| In-degree (training TFs' links) | 9 | **0.610** | **0.717** | 0.516 | 0.525 | 0.532 | **0.580** |
| MeVD-GRN, degree-matched negatives (headline) | 9 | 0.578 | 0.663 | 0.521 | 0.523 | 0.536 | 0.554 |
| MeVD-GRN, same-TF negatives | 9 | *0.596* | 0.679 | 0.542 | 0.542 | 0.554 | 0.562 |
| MeVD-GRN, same-TF negatives + within-TF ranking loss | 9 | 0.593 | *0.686* | 0.553 | 0.552 | **0.567** | *0.564* |
| Logistic regression, cell data only (20 parameters; same-TF negatives) | 9 | 0.520 | 0.584 | **0.579** | **0.560** | *0.561* | 0.545 |
| LDA, cell data only (same-TF negatives) | 9 | 0.519 | 0.584 | *0.574* | *0.556* | 0.557 | 0.543 |

---

## Slide 30. MeVD-GRN retrained: knockout ground truth

- Same-TF negatives cost -0.019 [-0.028, -0.010], p < 0.001; the ranking loss adds -0.009 [-0.019, +0.001], p = 0.082 (not significant).
- With the knockout-label covariate every version stays at chance (0.501 /
  0.500 / 0.497 caliper-matched).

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

---

## Slide 31. MeVD-GRN retrained: paired TF-bootstrap differences

- TFs resampled within each dataset (2,000 resamples, the same resamples for every method, so differences are
  paired); seeds averaged inside each TF first. Every MeVD-GRN version and the simple models on seeds 42-44.
- Caveat on the pair win rate: the +-0.1 caliper leaves a small degree difference inside each pair, and in-degree
  alone scores 0.578 [0.572, 0.584] on it, level with MeVD-GRN
  (-0.000 [-0.009, +0.007], p = 0.872). The covariate-adjusted AUROC compares links and non-links inside one
  TF x in-degree cell, where in-degree carries nothing (0.532);
  there MeVD-GRN leads in-degree by +0.035 [+0.027, +0.042], p < 0.001.

ChIP-seq:

| A | B | Caliper pair win rate, A - B [95% CI], p | Covariate-adjusted AUROC, A - B [95% CI], p |
|---|---|---|---|
| Same-TF negatives | Headline | +0.020 [+0.014, +0.027], p < 0.001 | +0.019 [+0.012, +0.025], p < 0.001 |
| + ranking loss | Same-TF negatives | +0.013 [+0.007, +0.018], p < 0.001 | +0.013 [+0.007, +0.018], p < 0.001 |
| + ranking loss | Headline | +0.033 [+0.026, +0.040], p < 0.001 | +0.031 [+0.024, +0.038], p < 0.001 |
| Logistic regression | + ranking loss | -0.011 [-0.021, -0.002], p = 0.022 | -0.006 [-0.015, +0.004], p = 0.198 |
| + ranking loss | In-degree | -0.000 [-0.009, +0.007], p = 0.872 | +0.035 [+0.027, +0.042], p < 0.001 |
| + ranking loss | LINGER (released) | +0.066 [+0.056, +0.076], p < 0.001 | +0.056 [+0.046, +0.065], p < 0.001 |

Knockout:

| A | B | Caliper pair win rate, A - B [95% CI], p | Covariate-adjusted AUROC, A - B [95% CI], p |
|---|---|---|---|
| Same-TF negatives | Headline | -0.019 [-0.028, -0.010], p < 0.001 | -0.018 [-0.027, -0.009], p < 0.001 |
| + ranking loss | Same-TF negatives | -0.009 [-0.019, +0.001], p = 0.082 | -0.008 [-0.018, +0.001], p = 0.091 |
| + ranking loss | In-degree | +0.064 [+0.048, +0.081], p < 0.001 | +0.055 [+0.039, +0.072], p < 0.001 |
| Headline | In-degree | +0.092 [+0.075, +0.111], p < 0.001 | +0.082 [+0.065, +0.101], p < 0.001 |

---

## Slide 32. Conclusions, Part 6: MeVD-GRN retrained

- **ChIP:** same-TF negatives raise caliper-matched AUROC from 0.523 to
  0.542; the within-TF ranking loss raises it to 0.552
  and the covariate-adjusted AUROC to 0.567.
- **Against the logistic regression:** ahead on the caliper pair win rate (LR minus MeVD-GRN
  -0.011 [-0.021, -0.002], p = 0.022), level on the covariate-adjusted AUROC, behind on the pooled caliper AUROC.
- **Against in-degree:** level on the caliper pair win rate; ahead on the covariate-adjusted AUROC by
  +0.035 [+0.027, +0.042], p < 0.001.
- **KO:** same-TF negatives cost -0.019 [-0.028, -0.010], p < 0.001; every version stays at chance with the knockout-label
  covariate.

---

## Slide 33. Part 7: PBMC10k

LINGER's own benchmark, compared like-for-like.

---

## Slide 34. MeVD-GRN and LINGER on PBMC10k, LINGER's own benchmark

- Data: 10x PBMC10k Multiome, 9,543 labelled cells; classical monocytes, naive CD4 T, naive B and myeloid DC.
- Ground truth and metric: LINGER's code (`Benchmk.bm_trans`). For each of 19 Cistrome ChIP-seq datasets, the
  AUROC and AUPR ratio of the ChIP TF's row in the cell type's network; positives = the top-1000 genes by ChIP
  regulatory potential. LINGER's published numbers (Table S7) score only its own target genes.
- MeVD-GRN: trained on CollecTRI labels with every evaluation TF removed as a regulator. `tf` holds out TFs
  (headline); `target_all` holds out target genes, and its training negatives also cover never-labelled genes.
- LINGER (LingerGRN 1.110) re-run on Ada on the same cells, peaks and genes (29 Nov; same loop-variable patch as on
  BEAR-GRN). It outputs 14,862 target genes x 451 TFs per cell type; these genes are "LINGER's target genes" below. In
  "all expressed genes" (25,477), genes outside LINGER's set get its lowest score.

Mean over the 19 datasets:

| Method | All expressed genes: AUROC | AUPR ratio | LINGER's target genes: AUROC | AUPR ratio |
|---|---|---|---|---|
| LINGER, re-run on the same cells | *0.792* | *3.249* | 0.709 | 2.133 |
| MeVD-GRN, TF-held-out (`tf`), 5 seeds (October run) | 0.734 | 2.135 | – | – |
| MeVD-GRN, TF-held-out (`tf`), seed 42 | 0.690 | 2.049 | 0.573 | 1.370 |
| MeVD-GRN, target-held-out (`target_all`), seed 42 | 0.745 | 2.278 | 0.588 | 1.432 |
| ATAC gene activity of the target (same for every TF) | **0.814** | **3.679** | **0.728** | **2.522** |
| RNA mean of the target (same for every TF) | 0.740 | – | 0.648 | – |
| LINGER, published (Table S7; its own target genes) | – | – | *0.714* | *2.253* |
| SCENIC+, published (Table S7) | – | – | 0.548 | 1.290 |

- **Reproduction:** 0.709 / 2.133 vs the published
  0.714 / 2.253; per dataset r = 0.66 over the 19 datasets (one run, no seed control).
- **Like-for-like, LINGER is ahead of MeVD-GRN in both gene sets:** by
  +0.121 AUROC on LINGER's target genes and by
  +0.058 over the 5-seed MeVD-GRN on all expressed genes. The October
  comparison (MeVD-GRN 0.734 vs LINGER 0.714) used different gene sets and is withdrawn.
- The 5-seed MeVD-GRN score matrices of October are no longer on /share1, so its LINGER-gene-set number needs
  retraining; seed 42 is 0.044 below the 5-seed mean on all expressed genes, far less than the
  0.12 gap.
- **Neither method beats the target's ATAC gene activity**, a ranker that gives every TF the same row
  (0.728 on LINGER's target genes); it beats the LINGER re-run on 13 of 19 datasets.

---

## Slide 35. PBMC10k: is the signal TF-specific?

- Same 19 datasets. "Another TF's row" = mean AUROC of the other evaluation TFs' rows against this dataset's ChIP
  labels; "own row minus mean row" = AUROC of the z-scored residual; ATAC strata = 20 quantile groups of the target's
  ATAC activity.

| Genes scored | Method | own TF's row | another TF's row | mean of all TF rows | own row minus mean row | own row within ATAC strata |
|---|---|---|---|---|---|---|
| LINGER's target genes | LINGER | 0.709 | 0.705 | 0.705 | 0.528 | 0.593 |
| LINGER's target genes | MeVD-GRN `tf` | 0.573 | 0.559 | 0.569 | 0.496 | 0.559 |
| LINGER's target genes | MeVD-GRN `target_all` | 0.588 | 0.587 | 0.587 | 0.538 | 0.572 |
| All expressed genes | LINGER | 0.792 | 0.790 | 0.790 | 0.407 | 0.736 |
| All expressed genes | MeVD-GRN `tf` | 0.690 | 0.685 | 0.714 | 0.445 | 0.599 |
| All expressed genes | MeVD-GRN `target_all` | 0.745 | 0.744 | 0.744 | 0.545 | 0.699 |

- **Both methods' rows are TF-agnostic:** another TF's row scores a dataset almost as well as the TF's own row
  (LINGER 0.709 vs 0.705), and the TF-specific
  residual is near or below chance. LINGER's lead over MeVD-GRN comes from its shared per-gene ranking, not from TF
  specificity.
- **Consequence:** the PBMC Cistrome AUROC ranks per-gene priors (accessibility, expression), not regulation; it
  cannot carry a MeVD-GRN claim. If reported, then with the ATAC ranker and the own-vs-another-TF control next to it.

---

## Slide 36. Conclusions, Part 7: PBMC10k

- **Reproduction:** LINGER re-run 0.709 /
  2.133 vs the published 0.714 / 2.253 (AUROC / AUPR ratio).
- **Like-for-like:** LINGER leads MeVD-GRN by
  +0.121 AUROC on its target genes; the October claim
  compared different gene sets and is withdrawn.
- **ATAC ranker:** the target's ATAC gene activity alone (0.728) beats both, and beats
  LINGER on 13 of 19 datasets.
- **TF-specificity:** another TF's row scores almost as well as the TF's own (LINGER
  0.709 vs 0.705): the metric ranks per-gene priors,
  not regulation.

---

## Slide 37. Next steps (for discussion)

- Re-score every method on all 9 BEAR-GRN datasets with the ChIP-label covariate (CPU only, Ada), and report ChIP and
  KO each with the in-degree of its own label source; then update Parts 2, 3, 5 and 6.
- Adopt same-TF negatives + within-TF ranking loss for ChIP-style evaluation; understand the small KO cost.
- Report BEAR-GRN with the covariate-adjusted and degree-corrected AUROC next to the standard metrics.
- Decide the role of ATAC in MeVD-GRN: no test shows a contribution.
- PBMC10k: report the Cistrome AUROC only with the ATAC ranker and the own-vs-another-TF control.
