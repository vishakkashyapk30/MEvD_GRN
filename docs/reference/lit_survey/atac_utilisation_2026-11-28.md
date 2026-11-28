# Getting a GRN link predictor to use ATAC: literature survey and experiment plan

Written 2026-11-28 for MeVD-GRN (ICML 2027 submission). Every citation below was checked against a primary page:
arXiv, the publisher or proceedings page, PubMed/PMC, or the bioRxiv API. Preprints are labelled **[preprint]**.
Anything I could not check is marked **UNVERIFIED**.

---

## 0. Summary

1. **The advisor's reading of scMultiomeGRN does not survive a close read of the paper.** Its only omics ablation
   (Fig. 3, one cell type, lymphoid cells of the fetal-lung data) compares the full model against *two separately
   built single-branch models*. Removing a branch also removes half the encoder and turns the cross-modal attention
   into a no-op. The ATAC-derived TF–TF graph stays in place: it is the message-passing graph and also the label
   matrix. The RNA-derived edge features stay too, in every branch. So the ablation mixes "less capacity / no
   two-view ensemble" with "no ATAC information", and the "RNA-only" model still sees ATAC through the graph. The
   only numbers in the text are KL divergences (0.7410 and 0.8572 for the two single-omics models, which the text
   does not tell apart, against 1.7182 combined). AUROC/AUPR/accuracy appear only as bars in Fig. 3A–B. Our
   same-architecture control (official code, MAESTRO features shuffled across TFs) gives 0.918 against 0.919 AUPR,
   and 0.524 against 0.524 caliper AUROC. The small gap between full and RNA-only (0.919 against 0.916; caliper
   0.524 against 0.511) closes completely when shuffled ATAC fills the branch. So that gap comes from the
   architecture, not from ATAC information (Section 1).
2. **The field agrees with our null result.** BEAR-GRN (Nat Commun 2026): "current methods are predominantly
   RNA-driven, with chromatin accessibility contributing limited independent signal." geneRNIB [preprint]:
   expression-only methods beat multimodal ones. GRETA [preprint]: multimodal GRNs "struggled to capture causal
   relationships from perturbation assays".
3. **Two explanations remain, and the next experiments must separate them.** (a) *Optimisation failure:* the model
   ignores a weak but informative modality. This is "modality competition", "greedy learning" or "gradient
   starvation", and it has well-studied fixes. (b) *No extra signal:* given RNA, Geneformer and degree, ATAC
   carries little extra information about ChIP/KO labels under within-TF, hub-controlled ranking. Then no training
   trick can help. A structural point favours (b) for most of our ATAC inputs. The per-gene ATAC summaries
   (`atac_in_dim=3`) and promoter openness are *target-level* features: they shift a gene's score by the same
   amount for every TF. Within-TF matched ranking cancels exactly that kind of signal, because openness correlates
   with target degree. Only the TF-specific route, motif-in-accessible-peak pair features, can carry TF-specific
   ATAC information.
4. **SAEs and unlearning: useful as framing, low expected value as primary tools.** SAEs give no reliable advantage
   over linear probes for detecting or steering concepts (Kantamneni et al. ICML 2025; AxBench ICML 2025). Our
   hidden state is small (128-d) and the ATAC inputs are low-dimensional, so a linear probe plus ablation answers
   the diagnostic question more cheaply. "Modality-specific unlearning" exists in the literature only for
   *forgetting data* in multimodal LLMs (MultiDelete ECCV 2024; MANU ACL 2025). It does not exist as a way to make
   a model rely on a weak modality. The working version of the user's idea is **shortcut debiasing**: product of
   experts or RUBi with a frozen RNA/degree "bias-only" model, concept erasure (LEACE) of the dominant signal,
   last-layer retraining (DFR), and modality-balancing objectives (UMT, MMPareto, OGM-GE, re-initialisation).
5. **Recommended order (details in the final section):** (E1) nested feature ablation in the simple models,
   which already beat MeVD-GRN under hub control. This takes minutes on CPU and tells us whether ATAC carries any
   learnable signal. (E2) A semi-synthetic positive control with an injected ATAC-only signal, to test whether
   MeVD-GRN *can* use ATAC at all. (E3) An evaluation stratum where ATAC should matter: distal or cell-type-exclusive
   ChIP links. (E4) Shortcut-debiasing and modality-balancing training, with a shuffled-ATAC control fixed in
   advance. (E5) Probing, optionally followed by an SAE.

---

## 1. scMultiomeGRN: exactly what its ablation shows

**Paper.** Xu J., ..., Zeng X. et al. "Deep learning-based cell-specific gene regulatory networks inferred from
single-cell multiome data." *Nucleic Acids Research* 53, gkaf138 (2025). DOI
[10.1093/nar/gkaf138](https://doi.org/10.1093/nar/gkaf138); PMID 40037709; full text
[PMC11879466](https://pmc.ncbi.nlm.nih.gov/articles/PMC11879466). The paper names its method scMultiomeGRN, but its
title differs from the one in the task brief. First and last authors (Junlin Xu, Xiangxiang Zeng) are taken from the
publisher listing. I did not transcribe the full author list.

**Setup (Methods, from the PMC full text).**
- Nodes are TFs. **The ground truth and the initial adjacency are one object.** Peaks present in ≥10% of cells are
  scanned with FIMO (p < 1e-6). TF A → TF B counts as a link if A's motif lies in a peak within TSS ± 2 kb of B.
  This matrix is the GCN's input graph *and* the source of positive and negative labels.
- Node features. ATAC: MAESTRO regulatory-potential scores. RNA: GRNBoost2 TF–gene importances.
- Edge features. A 16×16 joint histogram of the two TFs' log expression, which is **RNA-derived**. Eq. 3 adds the
  edge term `W_e^k e_uv` inside *each* modality-specific aggregator k, so the ATAC branch also receives RNA edge
  features.
- Architecture. One edge-aware attention aggregator per modality (K = 2), then cross-modal attention
  `β_u^k = softmax_k(a_m^T W_m z_u^k + b_m)` and `h = Σ_k β_u^k z_u^k`, then an inner-product decoder.
- Split. Ten folds over positives. Each test fold holds 1/10 of the positives plus an equal number of random zeros.
  These random negatives have the degree-shortcut property described by Stock et al. (below). The paper does not
  say whether test positives are removed from the input adjacency.

**Ablation (Results, "Ablation analysis of omics features on the scMultiomeGRN"; Fig. 3; Supp. Figs S2–S9).**
- Quote: "We constructed two independent graph-based models: (i) one utilizing epigenomic features derived from
  scATAC-seq data, and (ii) the second only utilizing genomic features from scRNA-seq data. We found that a unique
  integration of scATAC-seq and scRNA-seq achieved higher accuracy compared to scATAC-seq or scRNA-seq alone
  (Fig. 3A and B and Supplementary Figs S2–S9)."
- Data: **lymphoid cells of the human fetal-lung dataset** in the main figure. Other cell types are in the
  supplement, which I did not open.
- Metrics: AUROC, AUPR and accuracy are shown only as bars in Fig. 3A–B. **No numbers appear in the text**, and I
  did not read values off the figure, so treat any number attributed to Fig. 3A–B as UNVERIFIED until someone reads
  the figure or supplement. The only numbers in the text are KL divergences between positive and negative score
  distributions: "increased significantly from 0.7410 and 0.8572 in the single-omics model to 1.7182 in the
  combination model". The text does not say which single-omics model has which value.
- Fig. 3D is a Venn diagram showing that RNA-only and ATAC-only predictions differ. The authors read this as
  complementarity.

**Does the comparison isolate ATAC? No, for four reasons.**
1. *Capacity and ensembling confound.* The single-omics models are separate one-branch models, so the combined
   model has about twice the encoder and averages two views. That alone can raise AUROC and KL even when the second
   view carries no information about the labels. The fair control keeps the architecture fixed and destroys only
   the ATAC information, by shuffling. We ran it: 0.918 shuffled against 0.919 full AUPR.
2. *ATAC never leaves the model.* The "RNA-only" model still passes messages over the FIMO-on-peaks graph. Removing
   MAESTRO features removes one ATAC route out of two.
3. *RNA never leaves the "ATAC-only" model,* because the edge features are RNA histograms (Eq. 3).
4. *Circular labels.* Positives are "motif in an accessible promoter peak". An ATAC-derived node feature such as
   MAESTRO regulatory potential, which sums peak signal near the gene, is close to a function of the label-building
   process. ATAC can only *look* more useful on this benchmark than it is. (Our deck already says this.)

**Our controlled numbers on this benchmark** (deck §7, official code): full 0.919 AUPR / 0.524 caliper AUROC;
RNA-only 0.916 / 0.511; ATAC shuffled across TFs 0.918 / 0.524. The full-minus-RNA-only gap is 0.003 AUPR and 0.013
caliper. All of it is recovered with *shuffled* ATAC in the branch, which is what an architecture or capacity effect
looks like, not an information effect.

**Fair verdict.** The advisor is right that the paper *reports* a drop for the RNA-only variant. The drop is not
evidence that scMultiomeGRN *uses ATAC information*:
- the comparison is confounded by architecture;
- ATAC still enters through the graph;
- the labels are ATAC-derived;
- our same-architecture shuffle shows no information effect.

What the paper does show is weaker: a two-branch model beats a one-branch model on that dataset. Caveat in the
advisor's favour: we have not rerun the shuffle control on *their* fetal-lung lymphoid data. If that data is in
their Zenodo release (the wrapper cites 10.5281/zenodo.14848389), one CPU-hour run would close the argument on
their own ground.

---

## 2. Modality imbalance, modality laziness and greedy multimodal learning

**Mechanism papers.**
- **Wang, Tran, Feiszli. "What Makes Training Multi-Modal Classification Networks Hard?"** CVPR 2020.
  [arXiv:1905.12681](https://arxiv.org/abs/1905.12681).
  - Finding: the best unimodal net often beats the jointly trained multimodal one, because modalities overfit and
    generalise at different rates.
  - Fix: Gradient Blending, which weights per-modality auxiliary losses using an overfitting-to-generalisation
    ratio.
  - For us: the per-modality auxiliary heads are directly portable.
- **Huang, Lin, Zhou, Yang, Huang. "Modality Competition: What Makes Joint Training of Multi-modal Network Fail in
  Deep Learning? (Provably)."** ICML 2022, PMLR 162:9226–9259.
  [proceedings](https://proceedings.mlr.press/v162/huang22e.html).
  - Finding: in late-fusion nets, the encoders learn only a subset of modalities, and which one wins depends on
    initialisation.
  - For us: this is theory for "model fails to use ATAC", but it assumes ATAC *is* label-informative.
- **Wu, Jastrzębski, Cho, Geras. "Characterizing and Overcoming the Greedy Nature of Learning in Multi-modal Deep
  Neural Networks."** ICML 2022, PMLR 162:24043–24055. [proceedings](https://proceedings.mlr.press/v162/wu22d.html).
  - Defines the *conditional utilisation rate*, i.e. the gain from adding modality m given the others. Its
    training-time proxy is "conditional learning speed". The paper balances the learning speeds.
  - For us: conditional utilisation is the right quantity to report for ATAC. Our removed/shuffled numbers already
    estimate it at about 0.
- **Zhang, Latham, Saxe. "Understanding Unimodal Bias in Multimodal Deep Linear Networks."** ICML 2024, PMLR
  235:59100–59125. [arXiv:2312.00935](https://arxiv.org/abs/2312.00935).
  - Finding: late and intermediate fusion produce long unimodal phases and can produce permanent unimodal bias;
    early fusion does not.
  - For us: MeVD-GRN fuses per-gene encodings late (gated/concat or role-aware decoder). An **early-fusion
    ablation** (concatenate raw RNA, ATAC and Geneformer inputs before the first layer) is a cheap test of this
    mechanism.
- **Pezeshki, Kaba, Bengio, Courville, Precup, Lajoie. "Gradient Starvation: A Learning Proclivity in Neural
  Networks."** NeurIPS 2021. [arXiv:2011.09468](https://arxiv.org/abs/2011.09468).
  - Finding: once one feature is fitted, cross-entropy gradients from the examples carrying it vanish, which starves
    the other predictive features.
  - Fix: Spectral Decoupling, an L2 penalty on logits. It is a one-line change.
- **Geirhos et al. "Shortcut learning in deep neural networks."** *Nat. Mach. Intell.* 2, 665–673 (2020). DOI
  [10.1038/s42256-020-00257-z](https://doi.org/10.1038/s42256-020-00257-z).
  - The general framing. In our setting, degree/hub, Geneformer gene identity and RNA co-expression are candidate
    shortcuts.

**Balancing methods.**
- **OGM-GE.** Peng, Wei, Deng, Wang, Hu. "Balanced Multimodal Learning via On-the-fly Gradient Modulation." CVPR
  2022. [arXiv:2203.15332](https://arxiv.org/abs/2203.15332).
  - Scales down the dominant encoder's gradients according to the per-modality confidence ratio, and adds Gaussian
    noise for generalisation.
  - It needs per-modality logits, so MeVD-GRN would need a per-modality decoder head.
- **PMR.** Fan, Xu, Wang, Wang, Guo. "PMR: Prototypical Modal Rebalance for Multimodal Learning." CVPR 2023.
  [arXiv:2211.07089](https://arxiv.org/abs/2211.07089).
  - Uses class prototypes per modality. A prototypical CE loss speeds up the slow modality, and an entropy
    regulariser slows the dominant one.
  - It depends only on representations, so it is architecture-agnostic.
- **AGM.** Li, Li, Hu, Lei, Li, Zhou. "Boosting Multi-modal Model Performance with Adaptive Gradient Modulation."
  ICCV 2023. [arXiv:2308.07686](https://arxiv.org/abs/2308.07686).
  - Uses Shapley-style mono-modal attributions, so it works for *any fusion*, including our non-late fusion. It also
    defines a competition-strength metric.
- **UMT/UME.** Du et al. "On Uni-Modal Feature Learning in Supervised Multi-Modal Learning." ICML 2023, PMLR
  202:8632–8656. [arXiv:2305.01233](https://arxiv.org/abs/2305.01233).
  - Joint training under-learns unimodal features. Uni-Modal Teacher distils from unimodal models; Uni-Modal
    Ensemble simply averages unimodal models.
  - For us: **an ensemble of an ATAC-only model and an RNA model is the simplest "forced use" baseline.**
- **MMPareto.** Wei, Hu. "MMPareto: Boosting Multimodal Learning with Innocent Unimodal Assistance." ICML 2024, PMLR
  235:52559–52572. [arXiv:2405.17730](https://arxiv.org/abs/2405.17730).
  - Unimodal auxiliary losses can conflict with the joint loss. Pareto gradient integration fixes this.
- **Diagnosing and Re-learning.** Wei, Li, Feng, Hu. ECCV 2024. [arXiv:2407.09705](https://arxiv.org/abs/2407.09705).
  - Estimates each modality's learning state from the separability of its representations, then *softly
    re-initialises* the encoders of well-learnt modalities.
  - This is the closest published analogue to "unlearning the dominant modality to make room for the weak one".
- **ModDrop.** Neverova, Wolf, Taylor, Nebout. "ModDrop: adaptive multi-modal gesture recognition." *IEEE TPAMI*
  (2016). [arXiv:1501.00102](https://arxiv.org/abs/1501.00102).
  - Randomly drops whole modalities during training.
  - For us: dropping RNA and Geneformer (not ATAC) with probability p forces the decoder to make predictions from
    ATAC alone on some steps.
- **On graphs specifically.** Yan et al. "Beyond the Aggregation Dilemma: Prior-Retaining Decoupled Learning for
  Multimodal Graphs." **[preprint]** [arXiv:2605.24684](https://arxiv.org/abs/2605.24684) (2026).
  - Reports that OGM-GE gives little benefit on multimodal graphs.
  - Proposes per-modality MLPs, a light shared GNN and deep supervision against gradient starvation.
  - Peer review is pending, but it warns that methods from the vision literature may not transfer to graph link
    prediction.

**Diagnostics for whether a modality is used.**
- **Gat, Schwartz, Schwing. "Perceptual Score: What Data Modalities Does Your Model Perceive?"** NeurIPS 2021.
  [arXiv:2110.14375](https://arxiv.org/abs/2110.14375).
  - A permutation-based reliance score. Our "shuffled" condition is exactly this, so we can cite it as the standard.
- **Hessel, Lee. "Does my multimodal model learn cross-modal interactions? It's harder to tell than you might
  think!"** EMNLP 2020. [ACL Anthology](https://aclanthology.org/2020.emnlp-main.62); arXiv:2010.06572.
  - EMAP projects a model onto its additive (no-interaction) part. Removing interactions often costs nothing.
  - For us: test whether any RNA×ATAC interaction matters.
- **Liang et al. "Quantifying & Modeling Multimodal Interactions: An Information Decomposition Framework."**
  NeurIPS 2023. [arXiv:2302.12247](https://arxiv.org/abs/2302.12247).
  - Partial information decomposition (PID) splits task information into redundancy, uniqueness and synergy, with
    scalable estimators.
  - For us: **this is the formal tool for "ATAC has no unique information about the labels"**, as opposed to "the
    model ignores ATAC".

**Which methods apply to a GNN link predictor with tabular per-gene features?** Everything that needs only
per-modality representations and an auxiliary per-modality score:
- auxiliary heads (Gradient Blending, UMT, MMPareto)
- PMR prototypes, with 2 classes (link vs non-link)
- AGM, Shapley-based, so it works with any fusion
- ModDrop
- soft re-initialisation

OGM-GE assumes late-fusion logits; we can provide them by adding a per-modality bilinear decoder. One caveat holds
for all of them: they help only if the weak modality carries **unique** label information (PID uniqueness > 0).
None of these papers creates signal that is absent.

---

## 3. Sparse autoencoders

**Foundations.**
- Bricken, Templeton, et al. "Towards Monosemanticity: Decomposing Language Models With Dictionary Learning."
  *Transformer Circuits Thread*, Oct 2023. [link](https://transformer-circuits.pub/2023/monosemantic-features). The
  URL and venue are verified via Anthropic's research page; I did not check the full author list.
- Templeton, Conerly, et al. "Scaling Monosemanticity: Extracting Interpretable Features from Claude 3 Sonnet."
  *Transformer Circuits Thread*, May 2024. [link](https://transformer-circuits.pub/2024/scaling-monosemanticity/).
- Cunningham, Ewart, Riggs, Huben, Sharkey. "Sparse Autoencoders Find Highly Interpretable Features in Language
  Models." ICLR 2024. [arXiv:2309.08600](https://arxiv.org/abs/2309.08600).
- Gao et al. (OpenAI). "Scaling and evaluating sparse autoencoders." ICLR 2025.
  [arXiv:2406.04093](https://arxiv.org/abs/2406.04093). Introduces TopK SAEs, which need no L1 tuning. This is the
  practical default.

**SAEs used to edit or remove a signal (the closest thing to "steering modality use").**
- **Marks et al. "Sparse Feature Circuits: Discovering and Editing Interpretable Causal Graphs in Language Models."**
  ICLR 2025 (oral). [arXiv:2403.19647](https://arxiv.org/abs/2403.19647).
  - SHIFT ablates the SAE features judged spurious, e.g. gender in a profession classifier, which changes the
    classifier's generalisation without disambiguating data.
  - This is the published template for "use an SAE to remove a shortcut". With 128-d hidden states and a known
    shortcut (degree, gene identity), LEACE does the same job in closed form.

**Sceptical evaluations (important for expected value).**
- **Kantamneni, Engels, Rajamanoharan, Tegmark, Nanda. "Are Sparse Autoencoders Useful? A Case Study in Sparse
  Probing."** ICML 2025. [arXiv:2502.16681](https://arxiv.org/abs/2502.16681).
  - SAEs do not consistently beat baselines for probing, including spurious-correlation detection.
- **Wu et al. "AxBench: Steering LLMs? Even Simple Baselines Outperform Sparse Autoencoders."** ICML 2025.
  [PMLR](https://proceedings.mlr.press/v267/wu25a.html); arXiv:2501.17148.
  - Difference-in-means beats SAEs for detecting concepts, and prompting beats SAEs for steering.
  - A 2026 rebuttal [preprint] (arXiv:2605.31183) reports better SAE steering with improved labelling, still below
    prompting. I did not check the authors beyond the search snippet: UNVERIFIED.

**SAEs on biological models.**
- **Simon, Zou. "InterPLM: discovering interpretable features in protein language models via sparse
  autoencoders."** *Nature Methods* 22, 2107–2117 (2025). DOI
  [10.1038/s41592-025-02836-7](https://doi.org/10.1038/s41592-025-02836-7) (PubMed 41023434).
  - Finds thousands of interpretable features in ESM-2: binding sites, motifs, domains. Concepts are stored in
    superposition.
- **Pedrocchi, Barkmann, Joudaki, Boeva. "Sparse Autoencoders Reveal Interpretable Features in Single-Cell
  Foundation Models."** **[preprint]** bioRxiv
  [10.1101/2025.10.22.681631](https://doi.org/10.1101/2025.10.22.681631) (2025).
  - Trains SAEs on scGPT, scFoundation and Geneformer.
  - Suppressing batch features improves integration, and activating drug features steers cells.
  - For us: SAE feature suppression in a biological model works for *removing* a nuisance signal.
- **Kendiukhov. "Sparse autoencoders reveal organized biological knowledge but minimal regulatory logic in
  single-cell foundation models: a comparative atlas of Geneformer and scGPT."** **[preprint]**
  [arXiv:2603.02952](https://arxiv.org/abs/2603.02952) (2026).
  - Only 3 of 48 TFs (about 6%) had features responding specifically to their CRISPRi targets.
  - For us: **Geneformer embeddings probably carry pathway and co-membership knowledge, not TF→target logic.**
    That fits "Geneformer as a gene-identity or hub shortcut".

**SAEs on multimodal models.**
- **Papadimitriou, Su, Fel, Kakade, Gil. "Interpreting the linear structure of vision-language model embedding
  spaces."** COLM 2025. [arXiv:2504.11695](https://arxiv.org/abs/2504.11695).
  - SAE concepts in CLIP-like spaces mostly fire for one modality, yet many lie nearly orthogonal to the modality
    direction. A "Bridge Score" finds cross-modal concept pairs.
  - The closest published analogue of "find modality-specific vs shared features with an SAE".
- I found **no paper that uses an SAE to diagnose and then fix under-use of a modality in a supervised multimodal
  model.** The closest are SHIFT (removing a shortcut) and the scFM batch suppression above.

**Could an SAE on MeVD-GRN's hidden states show whether ATAC features exist and are used?** In principle yes. Train
a TopK SAE on the fused gene embeddings or the decoder edge embeddings. Label each latent by its correlation with
the ATAC inputs vs RNA/Geneformer inputs. Then ablate the ATAC-correlated latents and measure the change in caliper
AUROC. But:
1. The question "is ATAC information linearly present in h?" is answered more cheaply and more reliably by a linear
   probe or ridge regression from h to the ATAC inputs (Kantamneni et al.).
2. "Is it used?" is already answered at the input level: shuffling ATAC changes nothing.
3. An SAE adds value only for a qualitative figure showing *which* ATAC-like features exist and get no decoder
   weight.

Verdict: optional, low priority (E5).

---

## 4. Unlearning, concept erasure and shortcut removal

**Concept erasure (linear, closed-form or iterative).**
- **INLP.** Ravfogel, Elazar, Gonen, Twiton, Goldberg. "Null It Out: Guarding Protected Attributes by Iterative
  Nullspace Projection." ACL 2020. [ACL Anthology](https://aclanthology.org/2020.acl-main.647); arXiv:2004.07667.
- **R-LACE.** Ravfogel, Twiton, Goldberg, Cotterell. "Linear Adversarial Concept Erasure." ICML 2022, PMLR
  162:18400–18421. [proceedings](https://proceedings.mlr.press/v162/ravfogel22a.html).
- **LEACE.** Belrose, Schneider-Joseph, Ravfogel, Cotterell, Raff, Biderman. "LEACE: Perfect linear concept erasure
  in closed form." NeurIPS 2023. [arXiv:2306.03819](https://arxiv.org/abs/2306.03819).
  - The smallest edit that makes a concept linearly unpredictable. Code: EleutherAI `concept-erasure`.
  - For us: erase "target degree", "TF degree" and/or the "Geneformer identity" subspace from the edge embedding,
    then retrain the decoder. **Watch out:** if ATAC openness correlates with degree, erasure also removes ATAC's
    usable part. Report the probe accuracy of ATAC from h before and after erasure.

**Debiasing by modelling the shortcut explicitly (the closest working form of "unlearn the dominant modality").**
- **RUBi.** Cadene, Dancette, Ben-younes, Cord, Parikh. "RUBi: Reducing Unimodal Biases for Visual Question
  Answering." NeurIPS 2019. [arXiv:1906.10169](https://arxiv.org/abs/1906.10169).
  - A question-only branch masks the main model's logits during training, so examples that the unimodal shortcut
    already solves contribute less gradient. The branch is discarded at test time.
  - **This is the exact pattern for us:** the bias branch is RNA + Geneformer + degree, the main model is the full
    model.
- **Product of experts.** Clark, Yatskar, Zettlemoyer. "Don't Take the Easy Way Out: Ensemble Based Methods for
  Avoiding Known Dataset Biases." EMNLP-IJCNLP 2019. [ACL Anthology](https://aclanthology.org/D19-1418);
  arXiv:1909.03683.
  - Train a frozen bias-only model, then train the main model in a PoE with it, and use only the main model at test
    time.
- **JTT.** Liu et al. "Just Train Twice: Improving Group Robustness without Training Group Information." ICML 2021,
  PMLR 139:6781–6792. [proceedings](https://proceedings.mlr.press/v139/liu21f.html).
  - Upweights the examples an ERM model gets wrong. For us: upweight links the RNA model misranks.
- **DFR.** Kirichenko, Izmailov, Wilson. "Last Layer Re-Training is Sufficient for Robustness to Spurious
  Correlations." ICLR 2023. [arXiv:2204.02937](https://arxiv.org/abs/2204.02937).
  - Core features are often *learned but not used*. Retraining only the last layer on bias-balanced data recovers
    them.
  - For us: retrain the decoder on degree-matched or caliper-matched pairs. This is cheap, and it directly tests
    "ATAC information is in h but the head ignores it".
- **Post-hoc single-weight unlearning of spurious features.** Hakemi, Akhtar, Hassan, Mian. "Single-weight Model
  Editing for Post-hoc Spurious Correlation Neutralization." **[preprint]**
  [arXiv:2501.14182](https://arxiv.org/abs/2501.14182) (2025).
  - Frames shortcut removal as unlearning a fictitious sub-class.

**Machine unlearning in multimodal models (the literal "modality-specific unlearning").**
- **MultiDelete.** Cheng, Amiri. "MultiDelete for Multimodal Machine Unlearning." ECCV 2024.
  [arXiv:2311.12047](https://arxiv.org/abs/2311.12047). Deletes training samples while decoupling cross-modal
  associations. Includes graph–text data.
- **MANU.** Liu, Dou, Yuan, Zhang, Tan, Jiang. "Modality-Aware Neuron Pruning for Unlearning in Multimodal Large
  Language Models." ACL 2025, pp. 5913–5933. [ACL Anthology](https://aclanthology.org/2025.acl-long.295/).
  - Gradient-based unlearning is itself modality-imbalanced; MANU prunes neurons per modality.
- **Assessment.** These papers are about *forgetting data* for privacy and safety. None of them claims to increase
  reliance on a weaker modality. A search for "unlearn the dominant modality to rebalance training" found nothing
  beyond the re-initialisation idea of Wei et al. (ECCV 2024). If we frame our method as "modality-specific
  unlearning", we should cite RUBi, PoE, LEACE and Diagnosing & Re-learning as the actual ancestors, and say
  plainly that the method is shortcut debiasing.

---

## 5. Single-cell multiome: does ATAC add GRN signal beyond RNA?

**Benchmarks that ask the question directly.**
- **BEAR-GRN.** Karamveer, Moeller, Valensi, Manful, Uzun. "BEAR-GRN: Systematic assessment of single-cell
  multi-omics-based gene regulatory network inference methods." *Nat. Commun.* 17 (2026). DOI
  [10.1038/s41467-026-77838-w](https://doi.org/10.1038/s41467-026-77838-w) (PMID 42901905).
  - Abstract: "Modality perturbation experiments reveal that current methods are predominantly RNA-driven, with
    chromatin accessibility contributing limited independent signal."
  - Includes the ATAC_Gene_Shuffle condition. I could not read the full text: Nature's page blocks fetching. Exact
    shuffle numbers are as recorded in our deck (§6), not re-checked here.
- **geneRNIB.** Nourisa, Passemiers, Stock, ..., Luecken. "geneRNIB: a living benchmark for gene regulatory network
  inference." **[preprint]** bioRxiv [10.1101/2025.02.25.640181](https://doi.org/10.1101/2025.02.25.640181).
  - 12 methods, 11 datasets. "gene expression-based algorithms yielded better results than more advanced multimodal
    approaches."
- **GRETA.** Badia-i-Mompel, Casals-Franch, Wessels, Müller-Dott, Trimbour, Yang, Ramirez Flores, Saez-Rodriguez.
  "Comparison and evaluation of methods to infer gene regulatory networks from multimodal single-cell data."
  **[preprint]** bioRxiv [10.1101/2024.12.20.629764](https://doi.org/10.1101/2024.12.20.629764).
  - GRNs are highly sensitive to seeds and pipeline choices, and "struggled to capture causal relationships from
    perturbation assays".
  - Badia-i-Mompel's PhD thesis (Heidelberg, 2025) adds that multimodal methods perform on par with or worse than
    literature or transcriptomics-only GRNs. That source is only partly checked, through a search snippet.
- **Stock, Ratajczak, Bertin, Hoermanseder, Bengio, Hartford, Falter-Braun, Heinig, Tong, Scialdone. "Hidden
  sampling biases inflate performance in gene regulatory network inference."** **[preprint]** bioRxiv
  [10.64898/2025.12.19.695616](https://doi.org/10.64898/2025.12.19.695616) (Dec 2025).
  - Degree-only heuristics match or beat published GNN/GAE models under common negative sampling. Proposes
    degree-aware sampling.
  - This is the reason for our caliper metric.
- **InfoSEM.** Cui, Xu, Moskalev, Li, Mansi, Prakash, Liao. ICML 2025, PMLR 267:11604–11619.
  [arXiv:2503.04483](https://arxiv.org/abs/2503.04483).
  - Supervised GRN models can learn gene-specific class imbalance rather than regulation. Uses text-embedding gene
    priors.
- **BEELINE.** Pratapa, Jalihal, Law, Bharadwaj, Murali. "Benchmarking algorithms for gene regulatory network
  inference from single-cell transcriptomic data." *Nat. Methods* 17, 147–154 (2020). DOI
  [10.1038/s41592-019-0690-6](https://doi.org/10.1038/s41592-019-0690-6).
- **PEREGGRN/GGRN.** Kernfeld et al. "A systematic comparison of computational methods for expression forecasting."
  [bioRxiv 10.1101/2023.07.28.551039](https://doi.org/10.1101/2023.07.28.551039) (PubMed 37577640).
  - Journal version: *Genome Biology* 2025, DOI 10.1186/s13059-025-03840-y. Only the supplement was seen, so the
    journal title and authors are UNVERIFIED.
  - Motif/ATAC-derived prior networks did not reliably improve forecasting of perturbation effects.

**Methods.**
- **LINGER.** Yuan, Duren. *Nat. Biotechnol.* 43, 247–257 (2025; online 2024). DOI
  [10.1038/s41587-024-02182-7](https://doi.org/10.1038/s41587-024-02182-7).
  - Uses external bulk data plus a motif manifold regulariser. Our re-runs show no ATAC effect under hub control.
- **SCENIC+.** Bravo González-Blas et al. *Nat. Methods* 20, 1355–1367 (2023). DOI
  [10.1038/s41592-023-01938-4](https://doi.org/10.1038/s41592-023-01938-4).
  - Builds enhancer-driven GRNs. Its ENCODE cell-line benchmark uses pseudo-paired data.
- **Dictys.** Wang et al. *Nat. Methods* 20, 1368–1378 (2023). DOI
  [10.1038/s41592-023-01971-3](https://doi.org/10.1038/s41592-023-01971-3).
  - Uses TF footprinting plus a stochastic process model.
- **FigR.** Kartha et al. *Cell Genomics* 2, 100166 (2022). DOI
  [10.1016/j.xgen.2022.100166](https://doi.org/10.1016/j.xgen.2022.100166).
  - Peak–gene links into DORCs, then a TF→DORC GRN.
- **CellOracle.** Kamimoto et al. *Nature* 614, 742–751 (2023). DOI
  [10.1038/s41586-022-05688-9](https://doi.org/10.1038/s41586-022-05688-9).
  - Uses ATAC only to build the *base* (candidate) GRN, then RNA regression. This mirrors our TF-candidate
    accessibility filter.
- **DeepTFni.** Li et al. "Inferring transcription factor regulatory networks from single-cell ATAC-seq data based
  on graph neural networks." *Nat. Mach. Intell.* 4, 389–400 (2022). DOI
  [10.1038/s42256-022-00469-5](https://doi.org/10.1038/s42256-022-00469-5).
  - An ATAC-only VGAE with motif-in-peak ground truth. scMultiomeGRN inherits this label construction.

**Multiome representation learners and the "is ATAC redundant?" question.**
- **MultiVI.** Ashuach et al. *Nat. Methods* 20, 1222–1231 (2023). DOI
  [10.1038/s41592-023-01909-9](https://doi.org/10.1038/s41592-023-01909-9).
- **GLUE.** Cao, Gao. *Nat. Biotechnol.* 40, 1458–1466 (2022). DOI
  [10.1038/s41587-022-01284-4](https://doi.org/10.1038/s41587-022-01284-4).
- **MIRA.** Lynch et al. *Nat. Methods* 19, 1097–1108 (2022). DOI
  [10.1038/s41592-022-01595-z](https://doi.org/10.1038/s41592-022-01595-z).
  - Its local-accessibility models find that early developmental genes are tightly coupled to local chromatin,
    while terminal-fate genes are "titrated without requiring extensive chromatin remodeling".
  - **This is evidence that ATAC carries information beyond RNA for some genes**, namely developmental and
    lineage-priming genes, and not for others.
- **SHARE-seq.** Ma et al. "Chromatin Potential Identified by Shared Single-Cell Profiling of RNA and Chromatin."
  *Cell* 183, 1103–1116 (2020). DOI [10.1016/j.cell.2020.09.056](https://doi.org/10.1016/j.cell.2020.09.056).
  - Accessibility at DORCs *precedes* expression, so ATAC is predictive of *future* RNA state. In a static snapshot
    with cell-type-averaged features, that lead-time information mostly collapses into RNA.
- I found **no paper that directly shows "ATAC is redundant with RNA at the cell-state level"** as a general claim.
  The integration literature (MultiVI, GLUE) shows that the modalities share most cell-state structure, and
  MIRA/SHARE-seq show gene-specific, time-specific non-redundancy. For our labels the relevant evidence is BEAR-GRN,
  geneRNIB and GRETA, and they point to little independent ATAC signal.
- **scMultiSim.** Li, Zhang, Squires, Chen, Zhang. "scMultiSim: simulation of single-cell multi-omics and spatial
  data guided by gene regulatory networks and cell-cell interactions." *Nat. Methods* 22, 982–993 (2025). DOI
  [10.1038/s41592-025-02651-0](https://doi.org/10.1038/s41592-025-02651-0).
  - Simulates RNA + ATAC from a known GRN, with tunable chromatin effects. This makes it a ready-made **positive
    control** where the strength of ATAC's unique information is set by us.
- Context reviews:
  - Badia-i-Mompel, Wessels et al. "Gene regulatory network inference in the era of single-cell multi-omics." *Nat.
    Rev. Genet.* (2023), PMID 37365273. I checked it via the PubMed listing only; the DOI is not re-checked
    (UNVERIFIED).
  - Uzun. "Approaches for benchmarking single-cell GRN inference methods." [arXiv:2307.08463](https://arxiv.org/abs/2307.08463).

---

## 6. "Model fails to use ATAC" vs "ATAC has no extra signal": how to tell them apart

| Observation | Model fails to use ATAC (optimisation) | ATAC has no extra signal (data/labels) |
|---|---|---|
| ATAC-only model, within-TF caliper AUROC | clearly > 0.5 | ≈ 0.5, or only what degree explains |
| Nested gain ΔAUROC(RNA+GF+deg → +ATAC) in a *simple* model (LR/GBM, same-TF negatives) | > 0 | ≈ 0 |
| PID uniqueness of ATAC w.r.t. labels given RNA (Liang et al.) | > 0 | ≈ 0 |
| Linear probe h → ATAC inputs in MeVD-GRN | ATAC is decodable (learned, not used: DFR case) or not decodable (never learned: competition case) | uninformative either way |
| Semi-synthetic labels with an injected ATAC-only component | MeVD-GRN misses it | MeVD-GRN picks it up, so the architecture is fine |
| Balancing/debiasing tricks (E4) | gain, which disappears when ATAC is shuffled | no gain, or a gain that survives shuffling (= regularisation, not ATAC) |

Our deck already has one strong hint. On BEAR-GRN ChIP, a 20-feature logistic regression on cell data only gets
caliper AUROC 0.561 against MeVD-GRN's 0.523 (deck §8). So there *is* hub-controlled signal that MeVD-GRN misses.
Whether any of it is ATAC is a 5-minute question (E1).

---

## Recommended experiments (ranked by expected value / cost)

Shared protocol for every experiment:
- BEAR-GRN ChIP (9 datasets) and KO (5 datasets); TF-held-out folds; seeds 42–44.
- Primary metric: caliper-matched AUROC. Secondary: per-TF AUROC and covariate-adjusted AUROC.
- Uncertainty: paired bootstrap over TFs (1,000 resamples), pooled across datasets.
- Zero test→train leakage, as in the headline runs.
- "Significant" means the 95% bootstrap CI of the paired difference excludes 0 *and* the sign agrees in at least 6
  of the 9 ChIP datasets.

### E1. Nested ATAC ablation in the simple models: does ATAC carry learnable, hub-controlled signal? (rank 1)
- **Hypothesis.** The simple models' advantage under hub control (caliper 0.561 against 0.523) comes from RNA
  features, not from the ATAC, openness or motif features.
- **Run.**
  - Refit LR, GBM and MLP (deck §8, same folds and same-TF negatives) on four feature sets:
    1. cell data minus all ATAC-derived features (ATAC summaries, promoter openness, 3 motif scores);
    2. cell data;
    3. ATAC-derived features only;
    4. cell data with ATAC-derived features shuffled across genes.
  - Add an "ATAC-only + degree" vs "degree-only" pair.
  - Optionally estimate PID uniqueness of the ATAC block with Liang et al.'s CVX estimator on discretised features.
- **Confirms "no extra signal":** (2) − (1) ≈ 0 and (3) ≈ 0.5 under caliper.
- **Refutes it:** (2) − (1) is significant and positive, or (3) is significantly > 0.5. Then the problem is
  MeVD-GRN's optimisation, and E4 is worth running.
- **Cost.** Small: CPU minutes, no GPU.
- **Success criterion (fixed in advance).** ATAC counts as "carrying signal" if caliper ΔAUROC[(2) − (1)] ≥ 0.005
  with the CI excluding 0, or the ATAC-only caliper AUROC is ≥ 0.52 with the CI excluding 0.5. Otherwise we report
  "no learnable ATAC signal under hub control" as a finding and drop E4.

### E2. Semi-synthetic positive control: *can* MeVD-GRN use ATAC when ATAC is informative? (rank 2)
- **Hypothesis.** The architecture can exploit ATAC when the labels depend on it. If so, the null in the real data is
  about the data, not the model.
- **Run.** Either option:
  - (a) Keep the real inputs and labels, but add synthetic positives and negatives defined by an ATAC-only rule that
    is independent of degree. Example: TF motif in a peak whose accessibility correlates with the target across
    metacells, sampled with degree matching.
  - (b) Use scMultiSim (Nat Methods 2025) with its chromatin effect switched on vs off.

  Train MeVD-GRN under full, removed and shuffled ATAC.
- **Confirms "model can use ATAC":** full − shuffled ≥ 0.05 caliper AUROC on the injected component.
- **Refutes it:** no gap, which means the model architecturally fails to use ATAC (likely through late fusion or
  per-gene summarisation). Then add an early-fusion variant (Zhang et al. ICML 2024) and repeat.
- **Cost.** Small to medium: about 2–6 GPU-hours on a 2080 Ti for 3 seeds × 3 conditions, plus about a day to
  build the generator.
- **Success criterion.** A gap ≥ 0.05 with the CI excluding 0 on the injected component, for all 3 seeds.

### E3. An evaluation stratum where ATAC should matter (rank 3)
- **Hypothesis.** ATAC's value is concentrated in links that RNA cannot see. Two candidates:
  - links mediated by distal enhancers, where the ChIP peak is > 10 kb from the TSS;
  - links that are cell-type-exclusive, where the target's ChIP peak is accessible in this cell type and closed in
    another BEAR-GRN cell type, while RNA levels are similar.

  Pooled metrics hide these strata.
- **Run.** No retraining. Rescore the existing full, removed and shuffled MeVD-GRN and LINGER predictions on these
  strata, using SC-MO-GRN-DB/ChIP-Atlas peak coordinates for the distal/proximal split.
  - The rescoring needs peak-level ground-truth coordinates. If BEAR-GRN's GT files carry only TF→gene pairs,
    rebuild them from ChIP-Atlas.
  - MIRA (Nat Methods 2022) suggests a third stratum: developmental genes vs terminal-fate genes.
- **Expected.** If even here full ≈ shuffled, the "ATAC has no extra signal for these labels" claim gets much
  stronger. If full > shuffled only here, we have a positive, publishable result about where ATAC helps.
- **Cost.** Small: CPU only, plus about a day to build the stratum ground truth.
- **Success criterion.** Full − shuffled caliper ΔAUROC ≥ 0.01 with the CI excluding 0 in the distal or exclusive
  stratum, with at least 200 links per stratum pooled over datasets.

### E4. Shortcut debiasing and modality balancing ("unlearn the RNA/hub shortcut") (rank 4; run only if E1 or E3 is positive)
- **Hypothesis.** The model ignores informative ATAC because RNA, Geneformer and degree are fitted first (gradient
  starvation / modality competition). Removing or down-weighting that shortcut during training makes it use ATAC.
- **Run (four arms, all with the identical architecture).**
  1. **PoE/RUBi.** Freeze a bias-only model (RNA + Geneformer + degree; LR is enough). Train MeVD-GRN in a product
     of experts with it, and score only MeVD-GRN at test time (Clark et al. 2019; Cadene et al. 2019).
  2. **Modality dropout + auxiliary ATAC head.** Drop RNA and Geneformer with p = 0.3–0.5 (ModDrop). Add an
     ATAC-only decoder head with an auxiliary loss, combined MMPareto-style (Wei & Hu 2024) or as UMT.
  3. **LEACE + DFR.** Erase degree and Geneformer-identity directions from the edge embedding (Belrose et al. 2023).
     Retrain the decoder on caliper-matched training pairs (Kirichenko et al. 2023).
  4. **Spectral decoupling.** Add a logit L2 penalty (Pezeshki et al. 2021) as the cheapest anti-starvation baseline.

  **Critical control:** rerun each arm with ATAC shuffled across genes. A gain counts only if it disappears under
  the shuffle; otherwise it is generic regularisation.
- **Confirms:** caliper AUROC rises *and* the full − shuffled gap opens within the same arm.
- **Refutes:** no gain, or a gain that survives the shuffle.
- **Cost.** Medium: about 4 arms × 2 conditions × 3 seeds × 9 datasets, roughly 20–40 GPU-hours on 2080 Tis via
  sbatch.
- **Success criterion.** For at least one arm, caliper AUROC ≥ headline + 0.01, and full − shuffled ≥ 0.01 within
  that arm, both with CIs excluding 0. Per-TF AUROC must not drop by more than 0.01. If no arm passes, we report
  the negative result together with E1/E3 as evidence for "no extra signal".

### E5. Representation diagnostics: linear probe first, SAE optional (rank 5)
- **Hypothesis.** MeVD-GRN's hidden states either do not encode ATAC (never learned, which fits competition) or do
  encode it while the head ignores it (learned, not used, which fits DFR).
- **Run.**
  - Ridge or logistic probes from the fused gene embedding and the decoder edge embedding to: the ATAC inputs,
    promoter openness, the motif pair features, and (for comparison) RNA and degree.
  - Compare against the same probes on a randomly initialised network as a floor.
  - Optionally train a TopK SAE (Gao et al. 2025) with dictionary size 4–8× hidden on the edge embeddings. Tag
    latents by their correlation with ATAC vs RNA inputs, ablate the ATAC-tagged latents, and record the change in
    caliper AUROC (SHIFT-style; Marks et al. 2025).
- **Expected.** Given the shuffle results, the most likely outcome is that ATAC is weakly decodable and that
  ablating it has no effect. Value: it explains the mechanism in the paper.
- **Cost.** Small: under 1 GPU-hour for the probes, about 2 GPU-hours for the SAE.
- **Success criterion.** "ATAC encoded" if probe R² (or AUROC) exceeds the random-network floor by ≥ 0.1. "ATAC
  used" if ablating the ATAC-tagged SAE latents lowers caliper AUROC by ≥ 0.005 with the CI excluding 0. We do not
  expect "used" given the input shuffles; if it is found, it contradicts them and points to a bug.

### Also worth one CPU-hour: close the scMultiomeGRN argument on its own data
Rerun the official scMultiomeGRN code on the paper's fetal-lung lymphoid data (if it is in the Zenodo release)
under three conditions: full, MAESTRO shuffled across TFs, and the paper's RNA-only. Report AUROC, AUPR, KL and
degree-matched AUROC.

Prediction: shuffled ≈ full > RNA-only, which reproduces the paper's drop and attributes it to architecture.

Success criterion: |full − shuffled| ≤ 0.005 AUPR, and a full − RNA-only gap that keeps the paper's sign.

> **Note added when filing (28 Nov 2026):** the scMultiomeGRN benchmark used throughout this project *is* the paper's
> own data (its 9 fetal-lung and 3 hematopoiesis cell types), run with the official code. The controlled test
> proposed above is therefore already done on the paper's ground, for all 12 cell types: full 0.919, ATAC node
> features shuffled across TFs 0.918, RNA-only variant 0.916 AUPR (docs/results/scmgrn/final/). The plan that uses
> this survey is docs/plans/atac_utilisation_plan_2026-11-28.md.
