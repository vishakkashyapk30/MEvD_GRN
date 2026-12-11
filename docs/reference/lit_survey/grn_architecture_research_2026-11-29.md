# Research digest: TF-specific, hub-controlled GRN inference on BEAR-GRN (synthesis, 2026-11-29)

This digest combines the 8 area reports and the adversarial verifier's report. Where they disagreed, I went with the verifier unless a primary source said otherwise. I added no new searches. I made one local read, `/home/vishak/research/mevd_grn/docs/benchmarks/bear_grn.md` (baseline table near lines 720-736), to confirm our own baseline numbers. Every number below is either our own (labelled "ours") or a figure from an abstract that the verifier confirmed. Numbers that were not confirmed are marked.

---

## 1. Executive summary

1. **Nothing published reports results on BEAR's 9 datasets or with hub-controlled tests.** Semantic Scholar lists 2 papers citing BEAR-GRN; the verifier confirmed this. One is a virtual-KO audit and the other is an RNA-plus-lineage method. Every comparison we make, we have to run ourselves.

2. **No benchmark from 2024-2026 shows a multiome method clearly winning.** geneRNIB says expression-based methods beat multimodal ones. GRETA says multimodal GRNs are fragile across seeds and pipeline steps, and that they struggle with perturbation ground truths. The claim in GRETA's thesis version that they are "on par or worse than RNA-only" is unverified. Our own BEAR numbers fit this picture (ours, `bear_grn.md`): ChIP AUROC is 0.506 for |Pearson| and 0.496 for GRNBoost2, against 0.652 for the in-degree ranker. **There is no stronger multiome bar than LINGER plus the hub rankers.**

3. **Strongest TF-specific source, with medium-strong evidence: a sequence prior built the way the label is built.** This means motif scores on each gene's nearest-TSS ATAC peaks, combined by noisy-OR. Our K562 probe gives 0.583 caliper / 0.612 adjusted on 97 TFs with motifs (ours). GLM-Prior (bioRxiv 2025, verified abstract) independently reports that "prior quality largely constrains achievable GRN inference performance", and that sequence priors beat accessibility priors in 4 of 5 mammalian cell lines. The probe is the untrained special case of a noisy-OR multiple-instance (MIL) model whose functional form matches how BEAR builds the ChIP label.

4. **That probe result has not passed a fair hub test yet.** It was almost certainly scored with the ChIP+KO in-degree covariate we already know is wrong. A noisy-OR over the nearest-TSS peaks rises mechanically with a gene's peak count n_g and territory length L_g, and both track ChIP in-degree. **Gate 0, which takes minutes:** re-score with (a) ChIP-only in-degree, (b) n_g and L_g added as covariates, (c) an own-motif vs swapped-motif control, and (d) in-vitro-only motifs. If the gain does not survive, the backbone plan changes.

5. **Motif databases are a small but real leakage channel, and the in-vitro-only run must be mandatory.** Some JASPAR CORE profiles and HOCOMOCO v12 (built from GTRD ChIP) come from ENCODE ChIP, K562 included. A PWM summarises binding in a few dimensions, so the leakage of specific locations is small, but reviewers will ask about it.

6. **Second source, medium evidence: similarity-weighted transfer from look-alike training TFs.** Our probe found signal. In the literature, DNA-binding domain (DBD) similarity predicts motif similarity (Lambert 2019), while paralogs diverge in vivo through cofactors. Two conditions apply. Residualise the labels on in-degree before transferring, or hub targets come back in. And report a TF-family- or complex-disjoint split, because pairs like MYC/MAX, JUN/FOS and GATA1/TAL1 share peaks.

7. **Third source, medium evidence: late fusion by rank ensemble.** The untuned rank average of the GNN and the motif feature gives 0.620 / 0.638 on K562 (ours). "Fusion or Confusion?" (2025 preprint) finds that complex multimodal fusion does not reliably beat simple or late fusion. Fit any ensemble weights inside inner TF-disjoint folds, or use equal weights.

8. **HOT loci are the main confounder, not a TF-specific signal.** HOT loci hold 51% of all TF ChIP binding events across HepG2, K562 and H1 (Hudaiberdiev & Ovcharenko, eLife 2024). The often-quoted "about 5% of loci" is not in the abstract. That share is TF-agnostic signal that drives the in-degree ranker, so model it as a nuisance term. Only own-vs-swap gaps and matched-test gains count as TF-specific. On PBMC, LINGER's own vs swapped Cistrome scores (0.709 vs 0.705, ours) show how small the TF-specific part can be.

9. **Better training objectives are a second-order lever, with small expected gains.** Conditional logistic regression over caliper-matched same-TF sets is the exact training analogue of the matched metric. A PDA-style hub head used only at training time (removed for scoring) is legitimate orthogonalisation. Both are cheap, but the existing within-TF BPR already captures much of the benefit. Their main value is making the evaluation story airtight.

10. **Swapping the learner is a second-order lever.** TabPFN-2.5 and TabICLv2 lead the i.i.d. tabular benchmarks. Our setting is a TF-group shift with 10^5-10^6 rows on 11 GB GPUs. For GBDT ranking, a pairwise objective (CatBoost PairLogit, XGBoost rank:pairwise) fits our metrics better than NDCG-based LambdaMART (verifier correction).

11. **Weak-to-negative evidence for foundation models as edge scorers.** Kendiukhov (BMC Genomics 2026; arXiv 2602.17532 is the same study, not a second audit) finds attention adds nothing beyond gene-level features. Cui 2026 finds virtual-KO displacement tracks out-degree (R² = 0.825). Cupaioli & Merelli 2026 find FM gene vectors predict knockdown effect size, which is a TF-level property. Keep Geneformer and scPRINT for gene features and TF similarity only.

12. **Footprinting (ChromBPNet, TOBIAS, PRINT, Dictys) is blocked by inputs, not by leakage.** BEAR ships only post-QC count matrices, with no fragments or BAMs. Re-deriving fragments from GEO would cost fidelity to the benchmark, and K562 has only 411 cells. Vierstra 2020 suggests occupancy within accessible sites varies little across contexts. Treat this route as conditional.

13. **KO: expect chance for every method.** Cusanovich 2014 shows only a small subset of bound genes respond to knockdown. Systema (Nat Biotechnol 2025) shows perturbation responses are dominated by systematic variation shared across perturbations. Mouse KO labels (RN112) appear to come from ESC contexts that do not match E7.5/E8.5 (inferred from local docs). The macrophage datasets have no KO ground truth. Action: use a KO-only, fold-internal "shared responder" propensity covariate, and report KO as a diagnostic or negative result.

14. **Leakage traps are common among new methods.** Released GLM-Prior weights, ChromBERT (pretrained on ChIP for about 1,000 regulators), maxATAC, Virtual ChIP-seq, Enformer, Borzoi, AlphaGenome, Sei, TransBind weights, Epiregulon's default binding sites, EpiAwareNet's bulk-GRN prior, the knowledge graphs in KEGNI, scGRIP and SPARK, and text embeddings (GenePT, GRNITE, GRNPT, InfoSEM) all encode ChIP or literature TF-target knowledge. Use them only in labelled leaky tables.

15. **Reviewers will raise the "benchmark gaming" objection to building the label rule into the model.** Pre-empt it with two controls. First, a GRETA p2g swap that gives released methods (CellOracle, GRaNIE, Pando) nearest-TSS linking. Second, a robustness ground truth that does not use the rule, such as promoter-only ChIP within ±1 kb rebuilt from the raw peaks.

---

## 2. Current RNA+ATAC GRN state of the art

"Expected under hub control" is my own expectation, not reported evidence. Our measured numbers are labelled "ours".

| Method | Year / venue | Key idea | Priors / training data | Leakage vs BEAR | Paper protocol | Reported result | Code | Runnable on BEAR, compute | Expected under hub control |
|---|---|---|---|---|---|---|---|---|---|
| LINGER | Nat Biotechnol, online 2024 (issue 2025) | Pretrain on ENCODE bulk RNA+ATAC, fine-tune on multiome, motif regulariser | ENCODE bulk (includes K562 cell type), motifs | Medium: outside data on the same cell type, not TF labels | Own ChIP / eQTL references | Best median ChIP / Union AUROC in BEAR (driven by mouse embryo) | Durenlab/LINGER | Already re-run (ours: K562 caliper about 0.517) | About 0.50-0.52 (ours) |
| CellOracle, FigR, GRaNIE, Pando, SCENIC+, TRIPOD, DIRECT-NET | 2020-2023 | Motif + peak-gene correlation / regression | Motif DBs | Low | Various, no hub control | BEAR medians about 0.47-0.58 ChIP AUROC (ours, from released outputs) | BEAR Zenodo | Released outputs on hand | About 0.50-0.51 (ours, 9-dataset mean) |
| GRNBoost2, Pearson | – | Expression only | None | None | – | ChIP AUROC 0.496 / 0.506 (ours) | arboreto | Done; re-score with the corrected covariate | About 0.50 |
| Dictys | Nat Methods 2023 (citation not verified this round) | Footprint-based TF binding + dynamic network | Motifs + ATAC footprints | Low | Own references | Not checked | GRETA wrapper | Needs fragments (not in BEAR); heavy CPU | Unknown; likely motif-like |
| scDoRI, HuMMuS, CREMA, Inferelator | 2023-2025 (citations not verified) | Topic encoder-decoder / multilayer network / etc. | Motif / distance (scDoRI priors need checking) | Low (to confirm) | GRETA | Not checked | GRETA wrappers | scDoRI under 1 GPU-h per dataset; HuMMuS on CPU | Unknown |
| scTFBridge | Nat Commun 2025 | Disentangled multiome VAE aligned to a TF-motif prior | JASPAR motifs | Low if motif-only; check whether references were used for model selection | Own cis/trans references, no hub control | "Consistently beats baselines" (no numbers in abstract) | FengAoWang/scTFBridge | Paired datasets; under 1 GPU-h each (estimate) | Probably motif-driven; a useful partner for ablations |
| scMagnify | Nat Commun 2026 | ATAC-constrained nonlinear Granger along pseudotime | Motif / ATAC | Low | Simulations, known regulators | Not quantified | – | Trajectory datasets only (embryo, iPS) | Low priority |
| Epiregulon | Nat Commun 2025 | TF expression × peak accessibility co-occurrence weights | Default: compiled ChIP binding sites (unverified, treat as leaky) | High by default; none in motif mode | knockTF, 7 TFs | – | Bioconductor epiregulon | Motif mode only; CPU, under 1 h | Unknown; co-occurrence weighting is worth testing as a feature |
| GET | Nature 2025 | Transformer over motif × accessibility peak features predicting expression | 213 cell types, accessibility + sequence; full data list (ENCODE K562?) unverified | Low for labels; disclose any outside data on scored cell types | Expression prediction, lentiMPRA; no TF-edge benchmark | Beats Enformer on lentiMPRA | GET-Foundation/get_model | Human only; fit on 11 GB untested; about 1 GPU-day per dataset (estimate) | Likely close to the motif noisy-OR, since it is a learned version of it |
| scPRINT / scPRINT-2 | Nat Commun 2025 / bioRxiv 2025 | RNA FM, network read from attention | Unlabelled cellxgene | Low if only the unsupervised head is used | BenGRN (own), no hub control | "Superior to SOTA" (own benchmark) | cantinilab/scPRINT | All 9 datasets; 1-2 GPU-h each (estimate) | Expected to be hub-like (audits) |
| GLM-Prior | bioRxiv 2025 (v3 2026) | DNA LM fine-tuned on TF-gene labels → prior for PMF-GRN | Reference TF-target labels (source not stated; likely ChIP) | High with released weights | 6 contexts; transfer near chance in yeast | Best prior in 4/5 mammalian cell lines | – | Only if retrained TF-disjoint; costly on 2080 Ti | Conceptually strong; the MIL lever is the cheaper version of the same idea |
| EpiAwareNet | arXiv 2026 / KDD AI4Sci | Gene-peak cross-attention + bulk-GRN prior as positives | Bulk GRN prior | High | Not described | Gains claimed, no numbers | announced | Not fair as released | – |
| scGRIP, SPARK, KEGNI, GRNITE | 2025-2026 | Knowledge graph / LLM-text priors | Curated or literature edges | High / disqualifying | Mostly no TF-target ground truth | – | – | Do not run | – |
| Decima / Borzoi ISM | Nat Methods 2026 | Sequence-to-expression, motif ablation | ENCODE (incl. K562); TF ChIP tracks likely | High | No GRN benchmark | – | genentech/decima | Leaky table only; days of ISM | Unknown; acts as a "with ENCODE knowledge" reference point |
| ChromBERT | Cell Genomics 2026 | Pretrained on ChIP of about 1,000 regulators | TF ChIP | Disqualifying | – | – | TongjiZhanglab | Leaky ceiling only | – |
| UGRN, InfoSEM, GRNPT | ICML 2026 / ICML 2025 / Adv Sci 2025 | Unseen-gene/regulator transfer via scFM features or text embeddings | STRING / BEELINE labels; GenePT text | Medium to high | Random or balanced negatives, no degree baseline | GRNPT AUROC >0.8 (inflated setting) | UGRN on GitHub | Related work; GRNPT-style only as a leaky audit | Expected to collapse under matched tests |

---

## 3. Baselines to run on BEAR under our protocol (priority order)

Shared protocol for every row:
- TF-disjoint 5-fold cross-fitting, with all labels of scored TFs removed.
- Score with BEAR AUROC/AUPRC, the same-TF caliper on **ChIP-only in-degree** (for ChIP) or **KO-only propensity** (for KO), Janes-Pepe adjusted AUROC, pair win rate, and Aiyappa negatives.
- Add n_g and L_g as extra covariates, and add a prognostic-score caliper that is pre-registered before model selection.
- Report TF-level paired bootstrap intervals.

1. **Floor rankers. Scoring only, CPU, minutes.**
   - ChIP-only in-degree.
   - Territory ranker: rank by L_g × n_g.
   - TF-agnostic peak noisy-OR: accessibility + CpG + motif-family count, with no TF identity.
   - These define the HOT and structural ceiling that any TF-specific claim has to beat.

2. **Label-rule motif noisy-OR, frozen recipe, on all 9 datasets.** Run JASPAR, HOCOMOCO v12 and in-vitro-only motif variants, plus a swapped-motif control.
   - Steps: FIMO or MOODS scan at p<1e-4 on each dataset's BEAR peaks; assign peaks to the nearest GENCODE TSS (the edgeR nearestTSS rule); noisy-OR of sigmoid(PWM) × normalised accessibility.
   - Use mouse JASPAR/HOCOMOCO orthologs for the mouse datasets. Naive mESC is unpaired, so use its ATAC alone.
   - CPU, under 1 h per dataset.

3. **Pair-feature learners on the same folds.**
   - Logistic regression (existing).
   - LightGBM binary.
   - **CatBoost PairLogit / XGBoost rank:pairwise with group = TF.** LambdaRank/YetiRank only as a secondary arm.
   - Input: the 20 pair features plus the motif noisy-OR, rank-normalised within each TF.
   - Small fixed grid; inner TF-disjoint early stopping. CPU, minutes.

4. **GRETA p2g swap.** Give CellOracle, GRaNIE and Pando nearest-TSS peak-to-gene linking, keeping their TF-binding and modelling steps. This is the key reviewer control against "the gain only comes from copying the label rule". CPU, a few hours per method.

5. **RNA-only re-scoring.** Re-score the existing Pearson and GRNBoost2 outputs with the corrected covariates. ppcor and PORTIA via the geneRNIB wrappers are optional. This is not a new contribution (`bear_grn.md` §6.7 already covers it), but it completes the table.

6. **scTFBridge** with JASPAR only and default hyperparameters, on the paired datasets. Under 1 GPU-h per dataset.

7. **scPRINT zero-shot**, unsupervised head only, on all 9 datasets. This is the FM-vs-hub control.

8. **Epiregulon, motif mode** (JASPAR via motifmatchr). Collapse TF-peak-gene weights to TF-gene by max. CPU.

9. **scDoRI and HuMMuS via GRETA.** First confirm scDoRI's priors are motif- and distance-only. Answers the reviewer question "did you compare against current methods?".

10. **Conditional runs:**
    - GET on the four human datasets, with its data list disclosed.
    - TOBIAS, only if fragments can be recovered.
    - Look-alike kNN transfer baselines: same-DBD-family kNN (the floor any TF representation must beat), Tomtom-motif kNN, and ESM-2 DBD kNN.

11. **Labelled leaky table.** Already have LINGER. Add maxATAC, Borzoi/Decima motif ablation, ChromBERT (optional), and GenePT-augmented logistic regression as an exposure audit.

---

## 4. Ranked levers for the new architecture

**Gate 0 (prerequisite, not itself a lever).** Freeze the evaluation before any model selection:
- Covariate matched to the ground truth (ChIP-only in-degree; KO-only propensity).
- n_g and L_g as covariates.
- Prognostic-score caliper (Hansen 2008), fit on training TFs only.
- Own-vs-swap gap.
- In-vitro-only motif run.
- TF-family/complex-disjoint fold as a sensitivity check.

Then re-score the K562 probe, the GNN, logistic regression and LINGER. This takes minutes and decides whether Levers 1-3 are worth building.

| # | Lever | Mechanism | Evidence | Leakage | Compute / effort | Cheapest falsification |
|---|---|---|---|---|---|---|
| 1 | **TF-conditioned noisy-OR MIL over nearest-TSS peaks** | Gene score = noisy-OR over P(g) of q_tp = σ(h(x_p) + f(z_t, x_p, m_tp)). Includes a leak term ε_tg = σ(b0 + b1 log L_g + b2 log(1+n_g)) and a TF-agnostic head h that absorbs HOT signal. Loss: same-TF BCE, plus within-TF pairwise loss on negatives caliper-matched for ChIP-only in-degree and L_g, plus an own-vs-swap term. Peak features: PWM max, hit count, summit distance, accessibility, log TSS distance, width, CpG. z_t = PWM embedding (+ ESM-2 DBD embedding). Stable log-space form is in the Area 4 notes. | Probe 0.583/0.612 (ours, untrained special case); GLM-Prior's prior-dominance result; label-generation semantics. No published gene-as-bag-of-peaks MIL for TF targets (open niche). | None beyond motif DBs (run the in-vitro sensitivity) | CPU or 1 GPU, hours; about 1 week | Logistic peak scorer (5-6 features) plus differentiable noisy-OR, TF-disjoint on K562's 97 TFs. Must beat the untrained feature on the **corrected** covariates and keep a positive own-vs-swap gap. Then run the frozen recipe on the other 8 datasets. |
| 2 | **Learned TF-TF similarity kernel → residualised label transfer** | Fit a low-capacity metric over channels (Tomtom on in-vitro motifs, ESM-2/ESM C DBD cosine, DBD family, dataset motif-hit profile, expression co-profile, Geneformer) to predict in-degree-residualised target-set similarity among training TFs. Score an unseen TF as the kernel-weighted mean of residualised labels. ALDI/DropoutNet-style distillation is the parametric version. | Probe signal (ours); Lambert 2019; paralog divergence (COUGER; citation not checked) | Low; paralog/complex sharing inflates results, so a family-disjoint split is required | CPU + 10 min ESM-2 embedding; days | Mantel/Spearman test of each channel's similarity against residualised target-set similarity on K562 training TFs (no training). Then 1-NN/k-NN per channel against the same-family kNN floor, under family-disjoint folds. |
| 3 | **Nested late fusion** | Per-TF rank average, or a pairwise-GBDT stacker, over GNN + MIL + transfer + logistic regression. Weights equal or fit on inner TF folds only. | 0.620/0.638 untuned on K562 (ours); "Fusion or Confusion?"; DREAM5 wisdom of crowds (citation not verified) | None if all components share the outer folds | Negligible | Equal weights vs inner-fold weights on all 9 datasets, with TF paired bootstrap against the best single model. |
| 4 | **Per-peak binding refinement and coverage** | Choose the motif variant per TF using training TFs only (JASPAR ∪ HOCOMOCO v12, with archetype fallback). Add partner and "zinger" motifs (partners chosen by co-expression or ESM similarity, never STRING text-mining). Add summit distance. Possibly add cell-resolved TF expression × peak accessibility co-occurrence (Epiregulon-style). Footprints/ChromBPNet only if fragments are available. | Worsley Hunt 2014: zinger-only peaks up to 45% (the "61% have the motif" figure is unverified); HOCOMOCO coverage of 949 human TFs | Low; motif provenance is the channel, bounded by the in-vitro run | CPU; days | Count BEAR ground-truth TFs newly covered by each motif source **first**. Many non-motif K562 "TFs" are probably chromatin factors (inference; check the list). Then a K562 ablation of the co-occurrence weight vs the static accessibility weight. |
| 5 | **Metric-aligned objective and hub orthogonalisation (applied to GNN and MIL)** | Conditional-logistic softmax over (positive + k caliper-matched same-TF negatives). A PDA/DICE hub head (training in-degree, n_g, L_g, accessibility, expression) used at training time and removed for scoring. maxadjAUC as a linear sanity check. | Exact likelihood of the matched design (Breslow & Day); PDA, DICE (verified) | None if covariates are fold-internal and of the same ground-truth type | 1 GPU-h per dataset | Swap the loss in the existing GNN (seeds 42-44) on K562 + 2 datasets. Gain must appear on the prognostic-score caliper **and** the own-vs-swap gap, not only on the adjusted AUROC. |

KO is handled separately and gets no modelling lever: a KO-only propensity covariate, plus one cheap test of activity covariation (chromVAR/ULM over our own motif regulon) on K562 and naive mESC. Escalate only if KO caliper exceeds about 0.53 under the KO-only covariate.

---

## 5. Leakage register

| Resource | What labels it saw | Status |
|---|---|---|
| Dataset's own RNA/ATAC, genome sequence, GENCODE TSS | None | Allowed |
| Other datasets' unlabelled multiome / scATAC / cellxgene | None (may include K562-like cells) | Allowed; disclose |
| JASPAR CORE, HOCOMOCO v12, CIS-BP, Vierstra archetypes | Some PWMs derived from ChIP (GTRD/ENCODE, incl. K562) | Allowed, with a **mandatory** in-vitro-only (HT-SELEX/PBM) sensitivity run |
| Codebook motifs | HEK293 GHT-SELEX/ChIP | Allowed (low overlap with BEAR TFs expected) |
| ESM-2 / ESM C protein embeddings | UniRef sequence only | Allowed |
| ESM-DBP | DNA-binding protein annotations | Allowed (low) |
| Sequence-only DNA LMs (NT, HyenaDNA, Caduceus) | None | Allowed (low expected value: DART-Eval, Tang et al.) |
| Geneformer, scPRINT (unsupervised head) | Unlabelled expression | Allowed; scPRINT head selection against references is forbidden |
| TabPFN-2.5 / TabICLv2 / TabM | Synthetic / public tables | Allowed; context must exclude all rows of scored TFs |
| GET | Accessibility + sequence; ENCODE K562 use unverified | Allowed with disclosure |
| LINGER external bulk | ENCODE bulk incl. K562 cell type (no TF labels) | Allowed with exclusion note (labelled comparison) |
| ChromBPNet pretrained Tn5 bias model | Background Tn5 cuts | Allowed |
| PRINT/seq2PRINT TF-binding classifier | ENCODE ChIP (likely incl. K562; from prior knowledge) | Forbidden as shipped; raw footprints allowed |
| ABC (power-law, own ATAC) | None | Allowed (robustness ground truth only) |
| ENCODE-rE2G / scE2G | K562 CRISPRi element-gene pairs | Allowed with exclusion: not in the main K562 result |
| Replogle K562 Perturb-seq | Perturbations in the same cell line, may overlap KnockTF/ENCODE KO sources | Conditional: training TFs only, after a source-overlap audit; labelled |
| GLM-Prior released weights | Reference TF-target labels | Forbidden; retraining TF-disjoint is allowed |
| TransBind / Aksu-Vingron weights, maxATAC, Virtual ChIP-seq | ENCODE/ENCODE-DREAM/Cistrome ChIP of the same TFs and K562 | Forbidden (leaky table only) |
| Enformer, Borzoi, Decima, AlphaGenome, Sei | ENCODE tracks incl. K562 and TF ChIP | Forbidden (leaky table only) |
| ChromBERT | ChIP of about 1,000 regulators | Forbidden |
| ENCODE HOT annotations, ChIP co-binding counts | K562/HepG2/H1 ChIP of the scored TFs | Forbidden; a sequence + own-ATAC HOT proxy is allowed |
| Epiregulon default binding sites | ChIP-Atlas/ENCODE (unverified; assume leaky) | Forbidden; motif mode allowed |
| CollecTRI, DoRothEA, ChEA3 regulons | Literature, ChIP and KnockTF edges | Forbidden (including for TF-activity estimation) |
| KnockTF 2.0 / ESCAPE profiles | These are the KO labels | Forbidden |
| Knowledge graphs (KEGNI, scGRIP, SPARK), STRING text-mining channel | Literature TF-target edges | Forbidden |
| GenePT / LLM gene text, NCBI/UniProt summaries | Literature (GO circularity shown by Wu 2026) | Forbidden except as a labelled exposure audit |
| Training-fold in-degree, propensity, prognostic score | Training TFs' labels of the same ground-truth type | Allowed; computing them from held-out TFs or from mixed ChIP+KO is forbidden |

---

## 6. Dead ends and refuted ideas

- **"BEAR lacks an RNA-only baseline, so adding one is our contribution."** Mostly already done in-house (Pearson 0.506, GRNBoost2 0.496, ours). Only re-scoring remains.
- **Chasing the GRETA or geneRNIB "winner" as the multiome SOTA.** Neither benchmark has a multimodal winner.
- **Using CausalBench winners or interventional causal discovery (DCD-FG, inspre, Bicycle).** BEAR inputs are observational, and CausalBench found that interventional methods do not beat observational ones on real data.
- **GEARS / scGPT / Geneformer / CellOracle in-silico KO as KO features.**
  - Ahlmann-Eltze 2025: none beat linear baselines.
  - Cui 2026: virtual-KO displacement tracks out-degree. The planted-gene AUROC of 0.538/0.528 applies to scTenifoldKnk only.
  - Do not cite Wu S 2026 (CellOracle direction mismatch; snippet only) and Cupaioli 2026 (zero-shot directions right for up to 76% of K562 perturbations) as agreeing with each other.
- **FM attention as edge scores; FM gene vectors as KO-magnitude features.** The audits show attention adds nothing within-TF, and knockdown magnitude is a TF-level property that cancels in same-TF tests.
- **chromVAR deviations as a target-ranking feature.** They are constant within a TF.
- **Replacing nearest-TSS aggregation with ENCODE-rE2G, scE2G or SCARlink/ABC soft membership.** This moves peaks away from the gene the label assigns them to, so BEAR ChIP should drop. The two E2G models are also K562-trained. Use these for a robustness ground truth only.
- **"Mini-GET" per-gene expression regression.** Expression covariation carries about no ChIP signal here, so the method reduces to the motif term. Pooling across datasets would also need a consensus peak set.
- **Heavy PU or noisy-label machinery for ChIP.** Ranking metrics do not depend on the class prior, and matched within-TF pairwise losses already cover the problem. Labels are not truly complete (they depend on peak-calling thresholds), but that does not change this conclusion.
- **Large attention-MIL or cross-attention transformers, family-gated MoE.** About 100-300 TFs per dataset is too few. The fusion re-evaluations show no gain, and the MoE evidence covers 6 held-out TFs with leaky weights.
- **Running TabPFN/TabICL on the full pair table, or relying on retrieval-ICL.** Over the row and memory limits, and the small-context support comes from one single-author workshop paper. Keep at most one K562 run.
- **Global (cross-TF) AUC or listwise losses; adding the hub term back at test time.** Both reward hubness. Any matched-metric "gain" under a mismatched covariate is residual confounding.
- **Codebook / DeepPBS / ProBound for motif coverage.** Likely near-zero overlap with BEAR TFs, or they need data or structures we do not have.
- **Retraining GLM-Prior in 5 weeks.** It competes with Lever 1, which captures the same idea more cheaply.
- **Comparing against published "unseen regulator" numbers (GRNPT >0.8, UGRN AUPRC 0.77).** Random negatives, STRING/BEELINE labels and no degree control make them incomparable.
- **Raw target-set Jaccard as the TF-similarity target.** Shared hubs dominate it.
- **Investing modelling effort in KO.** Every source predicts chance.

---

## 7. Open questions needing experiments

1. Does the label-rule motif feature keep caliper/adjusted AUROC above about 0.55 under ChIP-only in-degree + n_g + L_g, with a positive own-vs-swap gap, on in-vitro-only motifs? (Gate 0)
2. Does the frozen K562 recipe transfer unchanged to Macrophage S1/S2, iPS and the mouse datasets, including unpaired naive mESC?
3. What fraction of BEAR ChIP-assigned peaks lie more than 10 kb from their TSS in each dataset? How much ChIP signal sits outside called ATAC peaks? This sizes the leak term.
4. Which TF representation best predicts residualised target-set similarity (motif, ESM-2 DBD, family, expression, Geneformer)? Does any beat the same-family kNN floor under family-disjoint folds?
5. Of K562 ChIP "TFs" without motifs, how many are non-sequence-specific chromatin factors? Can transfer or a TF-agnostic head say anything TF-specific about them?
6. Do released methods given nearest-TSS linking (GRETA p2g swap) close the gap to our feature?
7. Does the gain survive a ground truth that does not use the rule (promoter ±1 kb ChIP rebuilt from raw peaks; ABC-assigned ChIP)? Are the raw peak files in the Zenodo bundle?
8. Does a training-time hub head or clogit loss improve the own-vs-swap gap, beyond metric alignment?
9. KO: under a KO-only fold-internal propensity covariate, is any signal above about 0.53 in context-matched datasets (K562, naive mESC)? Does activity covariation beat TF-mRNA covariation?
10. Can fragments be recovered for any dataset from the GEO originals, with barcode/peak matching, so that TOBIAS or ChromBPNet can be tested cheaply?
11. Does GET's pretraining or fine-tuning include ENCODE K562? Does it fit on an 11 GB card?
12. How many caliper-matched pairs remain once several covariates are used? Is a prognostic-score caliper needed to keep sample sizes usable?

---

## 8. References

Verified means the verifier checked title, first author, year and venue/DOI via Crossref, arXiv or Europe PMC (metadata or abstract only, no full texts). Corrections from the verifier are applied.

**Benchmarks and audits**
- Karamveer K, et al. BEAR-GRN: Systematic assessment of single-cell multi-omics-based gene regulatory network inference methods. Nat Commun 2026. doi:10.1038/s41467-026-77838-w. Verified.
- Badia-i-Mompel P, et al. Comparison and evaluation of methods to infer gene regulatory networks from multimodal single-cell data (GRETA). bioRxiv 2024. doi:10.1101/2024.12.20.629764. Verified; thesis claim unverified.
- Nourisa J, et al. geneRNIB: a living benchmark for gene regulatory network inference. bioRxiv 2025. doi:10.1101/2025.02.25.640181. Verified.
- Chevalley M, et al. A large-scale benchmark for network inference from single-cell perturbation data (CausalBench). Commun Biol 2025. doi:10.1038/s42003-025-07764-y. Verified.
- Chevalley M, et al. The CausalBench challenge. arXiv:2308.15395. Verified (PMLR venue not checked).
- Cui J, et al. Zero-shot virtual knock-out rankings do not recover causal genes from observational single-cell data. bioRxiv 2026. doi:10.64898/2026.11.21.768293. Verified.
- Kendiukhov I. Systematic evaluation of single-cell foundation model interpretability... BMC Genomics 2026. doi:10.1186/s12864-026-12965-8, plus arXiv:2602.17532 (same study). Verified; arXiv AUROC figures not re-read.
- Cupaioli FA, Merelli I. Where single-cell foundation models help... bioRxiv 2026. doi:10.64898/2026.11.03.763968. Verified.
- Wu S, et al. Method Choice, Not Biology, Determines In Silico Perturbation Results: A Systematic Evaluation of Eight Methods Across Four Datasets. bioRxiv 2026. doi:10.64898/2026.08.11.744106. Verified; the CellOracle claim is from a snippet only.
- Ahlmann-Eltze C, Huber W, Anders S. Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. Nat Methods 2025. doi:10.1038/s41592-025-02772-6. Verified.
- Viñas Torné R, et al. Systema... Nat Biotechnol 2025. doi:10.1038/s41587-025-02777-8. Verified.
- Kernfeld E, et al. A comparison of computational methods for expression forecasting. Genome Biol 2025. doi:10.1186/s13059-025-03840-y. Verified.
- Patel A, et al. DART-Eval. NeurIPS 2024 D&B, arXiv:2412.05430. Verified.
- Tang Z, et al. Evaluating the representational power of pre-trained DNA language models for regulatory genomics. Genome Biol 2025. Verified as listed (journal DOI not given).
- Zhong J, et al. Benchmarking gene embeddings from sequence, expression, network, and text models... bioRxiv 2025. doi:10.1101/2025.01.29.635607. Verified.
- Wu J, et al. When gene summaries reveal the answers: GO circularity in gene embedding benchmarks. arXiv:2611.11118 (2026). Verified (preprint).
- Rheude T, Eils R, Wild B. Fusion or Confusion? Multimodal Complexity Is Not All You Need. arXiv:2512.22991. Verified (preprint).
- Erickson N, et al. TabArena. arXiv:2506.16791 (NeurIPS 2025 D&B). Verified.

**GRN and multiome methods**
- Yuan Q, Duren Z. Inferring gene regulatory networks from single-cell multiome data using atlas-scale external data (LINGER). Nat Biotechnol, online 2024 (issue 2025). doi:10.1038/s41587-024-02182-7. Verified.
- Gibbs CS, Chen A, Bonneau R, Cho K. GLM-Prior. bioRxiv 2025. doi:10.1101/2025.06.29.662198. Verified.
- Włodarczyk T, et al. Epiregulon. Nat Commun 16:7118 (2025). doi:10.1038/s41467-025-62252-5. Verified; default-ChIP claim unverified.
- Fu X, et al. A foundation model of transcription across human cell types (GET). Nature 2025. doi:10.1038/s41586-024-08391-z. Verified; data list unverified.
- Kalfon J, Samaran J, Peyré G, Cantini L. scPRINT. Nat Commun 2025. doi:10.1038/s41467-025-58699-1. Verified. scPRINT-2: bioRxiv 2025, doi:10.64898/2025.12.11.693702. Verified.
- Wang F-A, et al. scTFBridge. Nat Commun 2025. doi:10.1038/s41467-025-64227-y. Verified.
- Chen X, et al. scMagnify. Nat Commun 2026. doi:10.1038/s41467-026-78441-9. Verified.
- Xu T, et al. Prior-Guided Multi-Omic Transformers for Single-Cell GRN Inference (EpiAwareNet). arXiv:2606.00685. Verified.
- Dong W, et al. scGRIP. bioRxiv 2025. doi:10.1101/2025.01.24.634773. Verified.
- Li P, et al. KEGNI. Genome Biol 2025. doi:10.1186/s13059-025-03780-7. Verified.
- Masaki N, et al. SPARK. bioRxiv 2026. doi:10.64898/2026.10.22.761021. Listed; not individually re-checked.
- Azizpour A, et al. GRNITE. bioRxiv 2025. doi:10.1101/2025.11.25.690454. Listed; not individually re-checked.
- Weng G, et al. Integrating Prior Knowledge Using Transformer for GRN Inference (GRNPT). Adv Sci 12(3), 2025 (online 2024). doi:10.1002/advs.202409990. Verified. scGREAT: unverified.
- Qi J, et al. Towards Universal GRN Inference... (UGRN). ICML 2026, arXiv:2605.08128. Verified.
- Cui T, et al. InfoSEM. ICML 2025, arXiv:2503.04483. Verified.
- Jung WJ, et al. METANet: A supervised ensemble learning framework for reconstructing direct and functional tissue-specific TF networks. bioRxiv 2025. doi:10.1101/2025.10.10.681634. Verified (title corrected).
- Lal A, et al. Decima. Nat Methods 2026. doi:10.1038/s41592-026-03102-0. Verified.
- Yu Z, et al. ChromBERT. Cell Genomics 2026. doi:10.1016/j.xgen.2025.101130. Verified.
- Dictys, scDoRI, HuMMuS, CREMA: repository wrappers only (saezlab/greta). Citations unverified.
- Marbach D, et al. Wisdom of crowds for robust gene network inference. Nat Methods 2012. doi:10.1038/nmeth.2016. Title and year verified; no author field in Crossref.

**Binding, motifs, footprints, label geometry**
- Pampari A, Shcherbina A, Kvon EZ, ..., Kundaje A. ChromBPNet. bioRxiv 2024. doi:10.1101/2024.12.25.630221. Verified (first author corrected).
- Hu Y, ..., Buenrostro JD. Multiscale footprints reveal the organization of cis-regulatory elements (PRINT). Nature 638:779-786 (2025). doi:10.1038/s41586-024-08443-4. Verified by area report; ChIP-trained classifier claim from prior knowledge.
- Bentsen M, et al. TOBIAS. Nat Commun 11:4267 (2020). doi:10.1038/s41467-020-18035-1. Verified (area report).
- Li Z, et al. HINT-ATAC. Genome Biol 20:45 (2019). doi:10.1186/s13059-019-1642-2. Verified (area report).
- Vorontsov IE, et al. HOCOMOCO in 2024. NAR 52(D1) (online 2023). doi:10.1093/nar/gkad1077. Verified.
- Vierstra J, et al. Global reference mapping of human TF footprints. Nature 583:729-736 (2020). doi:10.1038/s41586-020-2528-x. Verified (area report).
- Hudaiberdiev S, Ovcharenko I. Functional characteristics and computational model of abundant hyperactive loci in the human genome. eLife 2024. doi:10.7554/eLife.95170. Verified. Cite "51% of all TF ChIP-seq binding events (HepG2, K562, H1)"; the "about 5% of loci" figure is unverified.
- Worsley Hunt R, Wasserman WW. Non-targeted TF motifs are a systemic component of ChIP-seq datasets. Genome Biol 15:412 (2014). doi:10.1186/s13059-014-0412-4. Verified. Worsley Hunt R, et al. BMC Genomics 15:472 (2014). Verified. The "61% contain motif" figure is unverified.
- Cazares TA, et al. maxATAC. PLoS Comput Biol 19:e1010863 (2023). doi:10.1371/journal.pcbi.1010863. Verified (area report).
- Karimzadeh M, Hoffman MM. Virtual ChIP-seq. Genome Biol 23:126 (2022). doi:10.1186/s13059-022-02690-2. Verified (area report).
- Aksu ED, Vingron M. Transfer learning and DNA language models enhance TF binding predictions. bioRxiv 2024. doi:10.1101/2024.11.08.622635. Verified (AUPR 0.51 / 0.36 confirmed).
- Basnet S, Cheng J. TransBind. NAR Genom Bioinform 2026. doi:10.1093/nargab/lqag047. Metadata verified; AUROC 0.950 / AUPR 0.371 unverified.
- Lambert SA, et al. Similarity regression predicts evolution of TF sequence specificity. Nat Genet 51:981-989 (2019). doi:10.1038/s41588-019-0411-1. Verified.
- Munteanu A, Ohler U, Gordân R. COUGER. NAR 42(W1):W461 (2014). Unverified details.
- Codebook Consortium preprints (doi:10.1101/2024.11.11.622097) and the Vorontsov Commun Biol 2025 title. Unverified.
- Kempynck N, et al. CREsted. Nat Methods 2026. doi:10.1038/s41592-026-03057-2. Verified (first author corrected).
- McLean CY, et al. GREAT. Nat Biotechnol 2010. doi:10.1038/nbt.1630. Verified.
- Fulco CP, et al. Activity-by-contact model... Nat Genet 2019. doi:10.1038/s41588-019-0538-0. Nasser J, et al. Nature 2021. doi:10.1038/s41586-021-03446-x. Verified (area report).
- Gschwind AR, et al. An encyclopedia of enhancer-gene regulatory interactions (ENCODE-rE2G). bioRxiv 2023. doi:10.1101/2023.11.09.563812. Verified; Nature version unverified.
- Sheth MU, et al. Mapping enhancer-gene regulatory interactions from single-cell data (scE2G). Nat Genet 2026. doi:10.1038/s41588-026-02695-8. Verified.
- Mitra S, et al. SCARlink. Nat Genet 56:627-636 (2024). doi:10.1038/s41588-024-01689-8. Verified.
- Gao Z, et al. A structure-based Multiple-Instance Learning approach to predicting in vitro TF-DNA interaction. BMC Genomics 16(S4):S3 (2015). doi:10.1186/1471-2164-16-S4-S3. Verified (in vitro, not ChIP).
- Tripathi A, et al. Explainable AI in Genomics: TFBS Prediction with Mixture of Experts. arXiv:2507.09754. Verified; OOD AUC 0.821 unverified.
- AlphaGenome. Nature 649 (2026). doi:10.1038/s41586-025-10014-0. Listed by area report; not re-checked by the verifier.
- tSFM model card (Hugging Face). Not a paper; unverified.

**KO and perturbation**
- Cusanovich DA, et al. The functional consequences of variation in TF binding. PLoS Genet 10:e1004226 (2014). doi:10.1371/journal.pgen.1004226. Verified.
- Feng C, et al. KnockTF 2.0. NAR 52(D1) (2024). doi:10.1093/nar/gkad1016. Verified.
- Müller-Dott S, et al. CollecTRI. NAR 51:10934 (2023). doi:10.1093/nar/gkad841. Verified.
- Brown BC, et al. Large-scale causal discovery using interventional data... K562 (inspre). Nat Commun 2025. doi:10.1038/s41467-025-64353-7. Verified.
- Rohbeck M, et al. Bicycle. CLeaR 2024, PMLR 236. Verified.
- Wang W, et al. RegVelo. bioRxiv 2024. doi:10.1101/2024.12.11.627935. Cell 2026 version unverified.

**Ranking, debiasing, cold start, statistics, tabular**
- Breslow NE, Day NE. Statistical Methods in Cancer Research Vol I, IARC 1980 (clogit). Textbook.
- Meisner A, Parikh CR, Kerr KF. Stat Med 2020. doi:10.1002/sim.8673 (maxadjAUC). Verified.
- Hansen BB. The prognostic analogue of the propensity score. Biometrika 95:481 (2008). doi:10.1093/biomet/asn004. Verified.
- Zhang Y, et al. PDA. SIGIR 2021, arXiv:2105.06067. Zheng Y, et al. DICE. WWW 2021, arXiv:2006.11011. Wei T, et al. MACR. KDD 2021, arXiv:2010.15363. Menon AK, et al. Logit adjustment. ICLR 2021, arXiv:2007.07314. Yi X, et al. RecSys 2019, doi:10.1145/3298689.3346996. Schnabel T, et al. ICML 2016, arXiv:1602.05352. All verified.
- Huang F, et al. ALDI. SIGIR 2023. doi:10.1145/3539618.3591732. Verified. Zhu Z, et al. Heater. SIGIR 2020. doi:10.1145/3397271.3401178. Verified. Volkovs M, et al. DropoutNet. NeurIPS 2017. Unverified.
- Lee H, et al. MeLU. KDD 2019, arXiv:1908.00413. Verified.
- Yuan Z, et al. LibAUC. KDD 2023, arXiv:2306.03065. Verified.
- Ilse M, Tomczak JM, Welling M. Attention-based Deep MIL. ICML 2018, arXiv:1802.04712. Wang Y, Li J, Metze F. arXiv:1804.01146. Kiryo R, et al. nnPU. NeurIPS 2017, arXiv:1703.00593. Bekker J, et al. SAR-PU. ECML-PKDD 2019, arXiv:1809.03207. All verified.
- Cerulo L, Elkan C, Ceccarelli M. BMC Bioinformatics 11:228 (2010). doi:10.1186/1471-2105-11-228. Verified (pair-split evaluation; leaky by our standard).
- Grinsztajn L, et al. TabPFN-2.5. arXiv:2511.08667. Hollmann N, et al. Nature 637:319 (2025), doi:10.1038/s41586-024-08328-6. Qu J, et al. TabICLv2. ICML 2026, arXiv:2602.11139. TabICL. ICML 2025, arXiv:2502.05564. Gorishniy Y, et al. TabM. ICLR 2025, arXiv:2410.24210. All verified.
- Guta BB. Localized TabICLv2. arXiv:2608.16429 (ICML 2026 FMSD workshop). Verified; workshop only.
- Zhang Q, et al. TabPFN: One Model to Rule Them All? arXiv:2505.20003. Listed; not re-checked.
- PerturbPFN (arXiv:2607.23447): the GS-F1 numbers are unverified; do not cite them.

**Local sources used**
- /home/vishak/research/mevd_grn/docs/benchmarks/bear_grn.md (baseline table near lines 720-736; ground-truth table near lines 73-75)
- /home/vishak/.cache/bear/paper/MOESM2_ESM.txt (STREAM and scGLUE exclusion, line 103)
