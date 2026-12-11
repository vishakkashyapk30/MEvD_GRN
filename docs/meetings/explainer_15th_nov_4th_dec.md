# Explainer for the 15 Nov – 4 Dec 2026 deck

Companion to [presentation_15th_nov_4th_dec.md](presentation_15th_nov_4th_dec.md). Every metric, test, model and
statistic used in the deck is explained here in plain words, with its formula, the reason it is used, and a small
worked example whose numbers can be checked by hand. Slide numbers refer to the markdown deck.

How each section is laid out:

- **In one line:** what the thing is.
- **Formula:** the exact definition used in the code.
- **Toy example:** small numbers, worked out.
- **Why it is used** and **watch out:** what it tells you and where it can mislead.

All toy numbers were computed with a script and checked; numbers quoted from the deck are the deck's values.

---

<a id="index"></a>
## Index

**Part A. The setting**
- [A1. The task: links, non-links and scores](#a1)
- [A2. The three benchmarks](#a2)
- [A3. ChIP-seq versus knockout ground truth](#a3)
- [A4. Degree, in-degree and hubs: the main problem in this deck](#a4)
- [A5. Folds, held-out TFs and leakage](#a5)

**Part B. Metrics**
- [B1. AUROC](#b1)
- [B2. AUPR, AP and the AUPR ratio](#b2)
- [B3. AUROC per TF](#b3)
- [B4. AUROC on all measured pairs, and BEAR-GRN's own AUROC](#b4)
- [B5. Degree-corrected AUROC (Aiyappa et al.)](#b5)
- [B6. Degree-matched AUROC](#b6)
- [B7. Caliper-matched AUROC](#b7)
- [B8. Caliper pair win rate](#b8)
- [B9. Covariate-adjusted AUROC and the in-degree strata](#b9)
- [B10. Which in-degree to use as the covariate](#b10)
- [B11. Held-out-TF split: pairs with one or two unseen TFs](#b11)
- [B12. Why 0.1 and 20? The reasoning behind the settings](#b12)
- [B13. Which column to trust: a summary](#b13)

**Part C. Statistics in the tables**
- [C1. Averages over datasets, seeds and folds](#c1)
- [C2. Paired bootstrap over TFs: confidence intervals and p-values](#c2)
- [C3. Wilcoxon signed-rank test](#c3)

**Part D. Models**
- [D1. Rules with no fitting: in-degree, degree product, all measured pairs, Pearson, GRNBoost2](#d1)
- [D2. Logistic regression](#d2)
- [D3. Gaussian classifiers: LDA, QDA, Gaussian naive Bayes, Gaussian mixture](#d3)
- [D4. Kernel logistic regression, MLP, gradient boosting](#d4)
- [D5. Where the parameter counts come from](#d5)
- [D6. Label-free models: ridge Gaussian graphical model, RegDiffusion, DeepSEM](#d6)
- [D7. The parameter ladder (Part 4)](#d7)
- [D8. MeVD-GRN retrained: same-TF negatives and the within-TF ranking loss (Part 6)](#d8)

**Part E. ATAC tests**
- [E1. Removed, shuffled, fully randomised](#e1)
- [E2. Why the scMultiomeGRN benchmark cannot test ATAC fairly](#e2)
- [E3. LINGER re-run: metacells and pseudo-labels](#e3)

**Part F. PBMC10k**
- [F1. Cistrome ground truth, AUROC and AUPR ratio](#f1)
- [F2. Why the gene set changes the score](#f2)
- [F3. TF-specificity checks](#f3)

**Part G.** [Glossary](#g) · **Part H.** [References](#h)

---

<a id="a"></a>
# Part A. The setting

<a id="a1"></a>
## A1. The task: links, non-links and scores

- A **gene regulatory network (GRN)** says which transcription factor (TF) controls which gene.
- A **link** is a pair that the ground truth calls real (label $y = 1$). A **non-link** is a pair it does not
  ($y = 0$).
- A method gives every pair a **score** $s$. Higher means "more likely a link".
- Evaluation asks one question: **do links get higher scores than non-links?** Every metric in Part B is a way of
  answering it, each with a different idea of which non-links are fair to compare against.

<a id="a2"></a>
## A2. The three benchmarks

| Benchmark | Pairs | Ground truth | Used in |
|---|---|---|---|
| **BEAR-GRN** (Nat. Commun. 2026) | TF $\to$ target gene, directed | ChIP-seq (9 datasets) and knockout (5 datasets scored) | Parts 2, 3, 5, 6 |
| **scMultiomeGRN benchmark** (NAR 2025) | TF – TF, undirected | motif scan in open chromatin from the same scATAC data | Part 4 |
| **PBMC10k** (LINGER's benchmark, Nat. Biotechnol. 2025) | TF $\to$ gene, one row per ChIP TF | top-1000 genes of 19 Cistrome ChIP-seq datasets | Part 7 |

The methods compared:

- **MeVD-GRN** (own model): a graph neural network that scores a TF–gene pair from RNA, ATAC, motif features and
  Geneformer embeddings. On BEAR-GRN it learns from the labels of *other* TFs in the same cell type (see [A5](#a5)).
- **LINGER**: a neural network that learns from large external bulk data plus the single-cell data; it needs no labels
  from the benchmark.
- **scMultiomeGRN**: a graph neural network that reads a TF–TF graph of known links plus per-cell RNA and ATAC
  features of each TF.
- **Released BEAR-GRN methods** (CellOracle, FigR, GRaNIE, Pando, SCENIC+, TRIPOD, LINGER): their published networks,
  re-scored.

<a id="a3"></a>
## A3. ChIP-seq versus knockout ground truth

- **ChIP-seq:** finds where a TF **binds** DNA. A gene near a binding site is called a target. Binding is direct but
  is not always functional (the TF may sit there and do nothing).
- **Knockout (KO):** remove the TF and see which genes **change expression**. The effect is functional but can be
  indirect (TF $\to$ gene A $\to$ gene B).
- The two label sets overlap only partly, so a method can do well on one and not the other. The deck reports them
  separately.

<a id="a4"></a>
## A4. Degree, in-degree and hubs: the main problem in this deck

- **Degree** of a node = its number of links. On BEAR-GRN the important one is the **in-degree** of a gene: how many
  TFs regulate it in the training labels.
- A **hub** is a node with many links. Some genes are targets of many TFs (open, active promoters); some TFs bind
  thousands of genes.
- **The hub shortcut:** a true link usually involves a hub gene, a random non-link usually does not. So the rule
  "score = how many TFs regulate this gene" already beats chance, **without knowing anything about the TF being
  scored**.

**Toy.** Training TFs T2, T3, T4 target $\{g_1, g_2\}$, $\{g_1\}$, $\{g_1, g_3\}$. In-degrees: $g_1 = 3$, $g_2 = 1$,
$g_3 = 1$, $g_4 = 0$. For a new TF T1, the in-degree rule ranks $g_1$ first. If T1 really targets $g_1$, the rule
"wins" although it has never seen T1.

**Why this matters.** In the deck the in-degree rule scores 0.610 AUROC on BEAR-GRN ChIP (slide 6), above every
released method. Any model trained on labels can learn the same shortcut. So the deck asks, for every method:
**is there anything left once the hub shortcut is taken away?** Parts B5–B10 are different ways of taking it away.

<a id="a5"></a>
## A5. Folds, held-out TFs and leakage

- **Leakage** = the test answer is visible during training. Every run in the deck has zero test $\to$ train leakage.
- **TF-disjoint cross-fitting (BEAR-GRN):** the ground-truth TFs are split into 5 groups. A model trains on the labels
  of 4 groups and scores the TFs of the 5th group; this rotates 5 times. A scored TF is never seen in training.
- **The covariate** used for hub control (the in-degree) is counted from the **training TFs of the same fold**, so it
  never uses the scored TF's own labels either.
- **MeVD-GRN regimes:** "L1" (headline) trains on other TFs' labels of the same cell type; "L2" uses no label from the
  cell type at all (only a generic ChIP compendium, with every ground-truth TF removed). The L2 row is labelled "no
  cell-type labels" on slide 6.

---

<a id="b"></a>
# Part B. Metrics

<a id="b1"></a>
## B1. AUROC (area under the ROC curve)

**In one line:** pick one link and one non-link at random; AUROC is the chance that the link gets the higher score.

**Formula** (ties count one half):

$$
\text{AUROC} = \frac{1}{n_+ \, n_-} \sum_{i \in \text{links}} \sum_{j \in \text{non-links}}
\Big( \mathbb{1}[s_i > s_j] + \tfrac{1}{2}\,\mathbb{1}[s_i = s_j] \Big)
$$

$n_+$ = number of links, $n_-$ = number of non-links. 0.5 = random, 1.0 = perfect, below 0.5 = worse than random
(the ranking is upside down).

**Toy.** Links score $0.9, 0.8, 0.4, 0.3$; non-links score $0.7, 0.35, 0.2, 0.1$.

| Link | Non-links it beats | Wins |
|---|---|---|
| 0.9 | all 4 | 4 |
| 0.8 | all 4 | 4 |
| 0.4 | 0.35, 0.2, 0.1 | 3 |
| 0.3 | 0.2, 0.1 | 2 |

$4 \times 4 = 16$ comparisons, 13 wins: AUROC $= 13/16 = \mathbf{0.8125}$.

**Why it is used:** it does not depend on how many links there are compared with non-links, so values from
different test sets can be compared. It is the same number as the Mann–Whitney U statistic divided by
$n_+ n_-$.

**Watch out:** AUROC only says the *order* is right. **Which non-links** are in the comparison decides what the
number means. All of B5–B9 keep this formula and change only the non-links.

<a id="b2"></a>
## B2. AUPR, AP and the AUPR ratio

**In one line:** walk down the ranking from the top; at each cut-off, ask what share of the pairs above it are links
(precision) and what share of all links you have found (recall). AUPR is the area under precision plotted against
recall.

**Formulas.** At cut-off $t$:

$$
\text{precision}(t) = \frac{\#\{\text{links with } s \ge t\}}{\#\{\text{pairs with } s \ge t\}}, \qquad
\text{recall}(t) = \frac{\#\{\text{links with } s \ge t\}}{\#\{\text{links}\}}
$$

- **AUPR with straight lines (trapezoids)**, as the scMultiomeGRN code computes it:
  $\text{AUPR}_{\text{trap}} = \sum_k (r_{k+1} - r_k)\,\tfrac{p_k + p_{k+1}}{2}$.
- **AP (average precision)**, step-wise: $\text{AP} = \sum_k (r_k - r_{k-1})\, p_k$.

**Random level:** the share of links $\pi$. On a balanced test, $\pi = 0.5$.

**Toy.** The 8 scores of B1 give $\text{AUPR}_{\text{trap}} = 0.835$ and $\text{AP} = 0.854$.

**The tie trap.** Give all 8 pairs the same score. AUROC $= 0.5$ and AP $= 0.5$, as they should be. But the
trapezoid joins the two points $(0, 1)$ and $(1, \pi)$ with a straight line:

$$
\text{AUPR}_{\text{trap}} = \frac{1 + \pi}{2} = 0.75 \quad \text{for a method that knows nothing.}
$$

That is why every hub-controlled column in the deck uses AUROC, not AUPR.

**AUPR ratio (LINGER, PBMC10k):** AUPR divided by the random AUPR,

$$
\text{AUPR ratio} = \frac{\text{AUPR}}{\pi} = \text{AUPR} \times \frac{\#\text{pairs}}{\#\text{links}} .
$$

**Toy:** 10,000 genes, 1,000 positives, so $\pi = 0.1$. A method with AUPR 0.25 has AUPR ratio
$0.25 / 0.1 = \mathbf{2.5}$: 2.5 times better than random. 1.0 = random.

<a id="b3"></a>
## B3. AUROC per TF

**In one line:** compute AUROC separately inside each TF (only that TF's genes), then average over TFs.

**Formula:** $\text{AUROC}_{\text{perTF}} = \frac{1}{|T|} \sum_{t \in T} \text{AUROC}_t$, over TFs with at least 10
links and 10 non-links.

**Why it is used:** the plain AUROC mixes TFs. A model can raise it just by giving **all** pairs of a link-rich TF a
higher score, without ranking that TF's genes at all.

**Toy.** TF A has 2 links and 1 non-link; TF B has 1 link and 2 non-links. The model scores all of A's pairs high and
all of B's pairs low, but inside each TF the order is a coin flip.

| TF | Link scores | Non-link scores | AUROC inside the TF |
|---|---|---|---|
| A | 0.9, 0.7 | 0.8 | 1 win of 2 = 0.5 |
| B | 0.2 | 0.3, 0.1 | 1 win of 2 = 0.5 |

- Per-TF AUROC $= 0.5$: nothing is learned about genes.
- Pooled AUROC: links $\{0.9, 0.7, 0.2\}$ vs non-links $\{0.8, 0.3, 0.1\}$, 6 wins of 9 $= \mathbf{0.667}$.

**Watch out:** per-TF AUROC removes the TF-level offset but **not** the gene-hub shortcut of [A4](#a4): inside one
TF, hub genes are still more often links. That is why the in-degree rule scores 0.717 per TF (slide 6), its highest
value.

<a id="b4"></a>
## B4. AUROC on all measured pairs, and BEAR-GRN's own AUROC

Two different "plain" AUROCs appear on BEAR-GRN.

- **"AUROC" column of the hub-control tables (own):** every (ground-truth TF, ground-truth target) pair is scored
  (the "in-space" pairs). A pair a method does not output gets score 0. Every method is scored on **the same pairs**,
  so the columns compare like with like.
- **BEAR-GRN's own AUROC (published, slides 14 and 3c):** only the edges a method **outputs** that fall inside the
  ground-truth universe; the larger class is down-sampled so links and non-links are 1:1; the mean over random
  down-samplings is reported.

**Toy (why the two differ).** A method outputs only 2 confident edges, both links, out of 12 possible pairs. On
BEAR-GRN's own AUROC it is judged only on those 2 edges (and the down-sampling). On "all measured pairs" the other 10
pairs get score 0, and the 0-scored links count as misses.

**"All measured pairs" baseline:** every pair with a measured gene scores 1. All ties, so AUROC $= 0.5$ exactly. It
is the zero line of the tables.

<a id="b5"></a>
## B5. Degree-corrected AUROC (Aiyappa et al., ICML 2025)

**In one line:** build the non-links so that hub TFs and hub genes appear among them **as often as among the
links**.

**Formula.** For each negative: take the TF of a random link and the gene of another random link; keep the pair if it
is not a link. Draw as many negatives as links:

$$
t' \sim \text{TF of a random link}, \qquad g' \sim \text{gene of a random link}, \qquad (t', g') \notin \text{links}.
$$

**Toy.** Links $(A, g_1), (A, g_2), (B, g_3)$. TFs are drawn from $\{A, A, B\}$, genes from $\{g_1, g_2, g_3\}$.
Possible negatives: $(B, g_1)$, $(B, g_2)$, $(A, g_3)$. TF A appears in two thirds of the negatives, as in the links.

**Why it is used:** with random negatives, the paper shows a "null" method that only uses node degree can be nearly
optimal. This test removes that advantage **on average**.

**Watch out:** it matches the degree **distributions**, not each pair. A degree rule can still win inside individual
comparisons. The in-degree rule still scores 0.580 here (slide 6).

<a id="b6"></a>
## B6. Degree-matched AUROC (own)

**In one line:** pair each link with a non-link of the **same TF** whose gene has a **similar in-degree**.

**Formula (BEAR-GRN).** Let $c_g$ be gene $g$'s in-degree (the covariate) and $\ell_g = \log(1 + c_g)$. For a link
$(t, g)$, look at TF $t$'s non-links, take the **3 closest** in $\ell$, and draw one at random. Then compute the AUROC
of B1 over all links and their partners.

**Toy.** Link $(t, g)$ with $c_g = 9$, so $\ell_g = \log 10 = 2.303$. TF $t$'s non-links:

| Non-link gene in-degree | $\ell = \log(1 + c)$ | distance to 2.303 |
|---|---|---|
| 0 | 0.000 | 2.303 |
| 2 | 1.099 | 1.204 |
| 8 | 2.197 | **0.105** |
| 10 | 2.398 | **0.095** |
| 11 | 2.485 | **0.182** |
| 30 | 3.434 | 1.131 |

The 3 closest are in-degree 10, 8, 11; one is drawn as the partner.

**Why "same TF":** the TF's own number of targets is then identical for the link and its partner, so the TF side
cannot help either.

**Watch out:** "closest 3" can still be far if no close non-link exists (dense graphs, hub genes). The caliper test
(B7) fixes this by refusing such matches.

On scMultiomeGRN (TF–TF, undirected) the same idea matches **both** TFs: with $\text{lo} = \min(\ell_u, \ell_v)$ and
$\text{hi} = \max(\ell_u, \ell_v)$, distance $= |\text{lo}' - \text{lo}| + |\text{hi}' - \text{hi}|$.

<a id="b7"></a>
## B7. Caliper-matched AUROC

**In one line:** like B6, but the partner must be **within 0.1 on the log scale**; a link with no such partner is
**dropped**.

**Formula (BEAR-GRN):** for a link $(t, g)$, the candidates are non-links $(t, g')$ of the same TF with

$$
\big| \log(1 + c_{g'}) - \log(1 + c_g) \big| \le 0.1 ,
$$

one is drawn at random. On scMultiomeGRN both $|\text{lo}' - \text{lo}| \le 0.1$ and $|\text{hi}' - \text{hi}| \le 0.1$
must hold. Then the AUROC of B1 is computed over all kept links and their partners (the **pooled** caliper AUROC).

**Toy (same as B6).** Only in-degree 10 (distance 0.095) is inside the caliper; in-degree 8 (0.105) is just outside.
The partner is the in-degree-10 gene. If it did not exist, the link would be dropped.

**What 0.1 means in degrees.** $e^{0.1} = 1.105$, so $(1 + c)$ may differ by about 10%. Allowed partner in-degrees:

| Link gene in-degree | Allowed partner in-degrees |
|---|---|
| 0, 1, 2, 5 | exactly the same |
| 9 | 9 or 10 |
| 20 | 19 to 22 |
| 60 | 55 to 66 |
| 118 | 107 to 130 |

Small degrees must match exactly; large degrees may differ by a few. Working on the log scale makes the tolerance
**relative**, which suits skewed counts: 3 versus 5 is a big difference, 100 versus 102 is not. The $+1$ keeps
in-degree 0 defined.

**Why it is used:** every kept link has a partner with (almost) the same in-degree and the same TF, so **a rule that
only looks at degree scores about 0.5 by construction**. Anything above 0.5 is ranking information beyond hubness.
This is a matched estimator of the covariate-adjusted AUROC (B9) with degree as the covariate.

**Watch out:**
- **Dropped links:** hub genes may have no matched non-link and are then not scored. The result describes the links
  that could be matched.
- **"About" 0.5:** inside $\pm 0.1$ there is still a small degree difference. A degree rule can exploit it in the
  pair win rate (B8).
- **Pooled:** the pooled AUROC also compares a link of TF $t_1$ with the partner of a link of TF $t_2$. A model whose
  scores are not on one scale across TFs is penalised for that, even if it ranks well inside every TF. This is why
  the logistic regression stays ahead on the pooled caliper AUROC on slide 29 while MeVD-GRN with the ranking loss
  leads on the pair win rate.

<a id="b8"></a>
## B8. Caliper pair win rate (own)

**In one line:** the share of caliper pairs in which the link scores above **its own** partner.

**Formula:** with $(i, j(i))$ the kept link and its partner,

$$
\text{win rate} = \frac{1}{n_{\text{pairs}}} \sum_i \Big( \mathbb{1}[s_i > s_{j(i)}] + \tfrac12 \mathbb{1}[s_i = s_{j(i)}] \Big).
$$

It only compares inside one TF, so differences in score scale between TFs do not matter.

**Toy: why the in-degree rule still wins pairs.** Four caliper pairs, (link gene in-degree, partner in-degree):
$(10, 9)$, $(21, 20)$, $(5, 5)$, $(60, 58)$. The in-degree rule wins 3 and ties 1: win rate
$(3 + 0.5)/4 = \mathbf{0.875}$.

Why partners tend to be slightly lower: low-degree genes are much more common, so inside a $\pm 0.1$ window there are
more candidates on the low side. The partner is then a little less hub-like than the link, on average.

**In the deck:** the in-degree rule scores 0.578 on the pair win rate, level with MeVD-GRN, but only 0.525 on the
pooled caliper AUROC (slide 31). In the pooled comparison the small within-pair shift is tiny next to the spread of
in-degrees across all pairs, so it barely helps. **Conclusion of the deck:** the covariate-adjusted AUROC (B9), where
the in-degree is constant inside each comparison cell, is the statistic to use.

<a id="b9"></a>
## B9. Covariate-adjusted AUROC and the in-degree strata

**In one line:** cut the pairs into cells where the covariate is (nearly) constant, compute AUROC inside each cell,
and average the cells, weighted by their number of links.

**Formula (Janes & Pepe, Biometrika 2009):**

$$
\text{AUROC}_{\text{adj}} = \sum_k \frac{n_k^+}{n^+} \, \text{AUROC}_k ,
$$

$k$ = cells, $n_k^+$ = links in cell $k$, $n^+ = \sum_k n_k^+$. Cells without both a link and a non-link are skipped.

**Cells used in the deck:** (scored TF) $\times$ (in-degree group). The in-degree groups are:
- group 0 = genes with in-degree 0 (no training TF regulates them);
- the other genes cut into **20 quantile bins** of their in-degree (equal numbers of genes per bin).

**Toy 1: the adjusted AUROC.** One TF, two in-degree groups.

| Group | Link scores | Non-link scores | AUROC in group |
|---|---|---|---|
| Hub genes | 0.9, 0.6 | 0.8, 0.7 | 2 wins of 4 = 0.50 |
| Other genes | 0.5 | 0.2, 0.3, 0.6 | 2 wins of 3 = 0.67 |

- Pooled AUROC $= 9.5/15 = 0.633$.
- The in-degree rule (hub = 1, other = 0) also scores $9.5/15 = 0.633$: links are more often hub genes.
- Adjusted: $\tfrac{2}{3} \cdot 0.50 + \tfrac{1}{3} \cdot 0.67 = \mathbf{0.556}$. The in-degree rule gets exactly 0.5
  (it is constant inside each group). The model keeps 0.556: real ranking inside groups.

**Toy 2: how the groups are built.** In-degrees $\{0, 0, 1, 1, 1, 2, 3, 5, 8, 13\}$, asking for 4 bins (20 in the
code; 4 keeps the toy small).
- The two 0s form group 0.
- The cut points are the 25%, 50% and 75% quantiles of the non-zero values $\{1, 1, 1, 2, 3, 5, 8, 13\}$: 1, 2.5, 5.75.
- Result: genes with in-degree 1 and 2 share one group, 3 and 5 the next, 8 and 13 the last. The bin below the first
  cut point is empty, so only 3 of the 4 requested bins are used.

**Watch out:** when in-degrees are small whole numbers, many genes share the same value, cut points repeat, and bins
merge. On Macrophage and iPS (in-degrees up to about 16) the code ends up with 9–11 groups instead of 21. Inside a
group the in-degree can still differ a little (e.g. 1 versus 2), so the in-degree rule scores 0.532 here, not exactly
0.5 (slide 31).

**Same idea elsewhere in the deck:** "own row within ATAC strata" on PBMC10k (slide 35) is this statistic with the
target's ATAC activity as the covariate (20 quantile groups).

<a id="b10"></a>
## B10. Which in-degree to use as the covariate

**In one line:** hub control only removes the hubness you measure. If the covariate counts the wrong labels, a
different kind of hub slips through.

**What the deck uses (Parts 2, 3, 5, 6):** the target's in-degree over **all** label files of the training TFs (ChIP
and knockout together).

**Toy: why this fails for knockout.** Gene X is affected by many knockouts but bound by few TFs; gene Y the opposite.

| Gene | ChIP in-degree | KO in-degree | All-label in-degree |
|---|---|---|---|
| X | 2 | 8 | 10 |
| Y | 9 | 1 | 10 |

Matching on the all-label in-degree treats X and Y as equals. But the rule "KO in-degree" ranks X far above Y. On the
knockout ground truth, KO hubs like X are the likely links, so that rule wins nearly every matched pair. That is what
slide 25 shows: the KO-label in-degree alone scores 0.693 caliper-matched under the all-label covariate.

**The fix:** use the in-degree of the **same label source** as the ground truth. With the KO-label covariate,
MeVD-GRN falls to 0.501 on KO (slide 25). The same check on K562 for ChIP (slide 8) shows the ChIP-label in-degree
scores 0.610 under the all-label covariate. So the ChIP matched numbers in Parts 2, 3, 5 and 6 are **upper bounds**
until re-scored with the ChIP-label covariate.

<a id="b11"></a>
## B11. Held-out-TF split: pairs with one or two unseen TFs

**In one line:** hide whole TFs, not just some of their links, so a model cannot count a test TF's known links.

**Classes (Park & Marcotte, Nat. Methods 2012):**
- **C1:** both TFs seen in training (the official split of scMultiomeGRN is of this kind).
- **C2:** one TF unseen (a test TF) and one seen.
- **C3:** both TFs unseen.

**Toy.** TFs A–F, test TFs $\{E, F\}$. Pair $(A, B)$ is C1, $(A, E)$ is C2, $(E, F)$ is C3.

**Why it is used:** in C1 a model can learn "TF A has many links" from training. In C2 the test TF has no training
links, so the only degree information left is the **seen** partner's degree. In C3 there is none.

**C2 with a caliper (own):** for a C2 link $(t, r)$ ($t$ unseen, $r$ seen), the partner is a non-link $(t, w)$ of the
same unseen TF with $|\log(1 + d_w) - \log(1 + d_r)| \le 0.1$. This removes the seen partner's degree too.

<a id="b12"></a>
## B12. Why 0.1 and 20? The reasoning behind the settings

These two numbers were **fixed in the code before any method was scored**; they were not tuned on results. They
follow conventions from statistics:

**Caliper width 0.1 (on $\log(1 + \text{in-degree})$):**
- Caliper matching comes from causal inference (Rosenbaum & Rubin 1985). Austin (2011) recommends a caliper of
  **0.2 standard deviations** of the matching variable. Rosenbaum & Rubin suggest 0.25 SD (as summarised by Stuart
  2010).
- Computed on the BEAR-GRN covariate files (seed 42, all genes), $0.2 \times \text{SD}$ of $\log(1 + \text{in-degree})$
  is:

| Dataset | SD of $\log(1 + c)$ | $0.2 \times$ SD |
|---|---|---|
| K562 | 1.08 | 0.216 |
| mESC (4 datasets), Naive_mESC | 0.69–0.86 | 0.139–0.173 |
| Macrophage_S1, Macrophage_S2, iPS | 0.60 | 0.119–0.120 |

- So 0.1 is **stricter than Austin's rule on every dataset**: better degree control, at the cost of more dropped
  links and noisier estimates. Austin frames the width as this bias–variance trade-off.

**20 in-degree bins:**
- Cochran (1968) showed that **5 groups already remove at least 90% of the bias** due to a continuous covariate
  (as summarised by Stuart 2010); the usual convention is 5–10 groups. 20 is well past that, so little degree effect
  is left inside a group.
- More bins mean fewer pairs per cell and more cells skipped (no link or no non-link), so very fine bins add noise.

**Open item:** no sensitivity check has been run yet (caliper 0.05 / 0.2; 10 / 40 bins). It is cheap (re-scoring
saved outputs, CPU only) and would show whether any conclusion depends on these two numbers.

<a id="b13"></a>
## B13. Which column to trust: a summary

| Column | What it removes | What it leaves | In-degree rule scores (BEAR ChIP, slide 6) |
|---|---|---|---|
| AUROC | nothing | TF offsets, gene hubs | 0.610 |
| AUROC per TF | TF-level offsets | gene hubs | 0.717 |
| degree-corrected | hub frequency on average | hub advantage in single comparisons | 0.580 |
| degree-matched | most of the gene-hub effect | some, when no close partner exists | 0.516 |
| caliper-matched | gene hubs (to $\pm 0.1$) and the TF side | a small within-pair degree gap; cross-TF score scale | 0.525 |
| covariate-adjusted | gene hubs inside (TF, in-degree group) cells | small spread inside a group | 0.532 |

The covariate-adjusted AUROC is the deck's preferred hub-controlled number; the caliper-matched AUROC and pair win
rate are reported next to it.

---

<a id="c"></a>
# Part C. Statistics in the tables

<a id="c1"></a>
## C1. Averages over datasets, seeds and folds

- **BEAR-GRN tables:** each number is the mean over datasets (9 for ChIP, 5 for KO) of the per-dataset value; for
  MeVD-GRN the per-dataset value is first averaged over seeds 42–44.
- **scMultiomeGRN tables:** mean over 10 folds per cell type, then mean over the 12 cell types.
- **Bold** = best value in a column, *italics* = second best.

<a id="c2"></a>
## C2. Paired bootstrap over TFs: confidence intervals and p-values

**In one line:** to see how much a number could change with a different set of TFs, redraw the TFs many times and
recompute it.

**Why TFs are the unit:** the folds hold out TFs, and the links of one TF are not independent of each other.
Resampling single links would make the intervals too narrow.

**Procedure (slide 31):**
1. The two statistics split into per-TF sums: pair win rate $= \sum_t W_t / \sum_t N_t$ ($W_t$ = wins of TF $t$,
   $N_t$ = its matched pairs); covariate-adjusted AUROC likewise.
2. Within each dataset, draw its TFs **with replacement** (same number of TFs), $B = 2{,}000$ times. Recompute the
   statistic per dataset, then average over datasets.
3. Every method uses the **same** resamples, so the difference $A - B$ is computed on each resample ("paired").
4. 95% CI = the 2.5th and 97.5th percentiles of the 2,000 differences.
5. Two-sided $p = 2 \min\{P(\Delta \le 0),\, P(\Delta \ge 0)\}$ over the resamples.

**Toy.** 4 TFs; wins $W$ out of pairs $N$:

| TF | $N$ | $W$, method A | $W$, method B |
|---|---|---|---|
| 1 | 10 | 6 | 5 |
| 2 | 5 | 3 | 3 |
| 3 | 10 | 8 | 6 |
| 4 | 5 | 2 | 2 |

- Original: A $= 19/30 = 0.633$, B $= 16/30 = 0.533$, difference $+0.100$.
- Resample (TF 1, TF 1, TF 3, TF 4): A $= 22/35 = 0.629$, B $= 18/35 = 0.514$, difference $+0.114$.
- Resample (TF 2, TF 2, TF 4, TF 4): both $10/20 = 0.5$, difference $0$.
- Over 2,000 resamples: 95% CI $[0.000, +0.171]$, $p = 0.134$. With only 4 TFs the difference is not significant even
  though A won on 2 TFs and tied on 2.

**How to read the deck's notation:** "$+0.020\ [+0.014, +0.027]$, $p < 0.001$" = A is 0.020 above B, the interval
does not include 0, and almost no resample had A at or below B.

<a id="c3"></a>
## C3. Wilcoxon signed-rank test

**In one line:** a test of whether paired differences lean positive or negative, using only their ranks (robust to
outliers). Used for the per-dataset p-values on slide 18 (differences per cell type and fold, same test pairs for
both variants).

**Procedure:** rank the absolute differences $|\Delta|$ from smallest to largest; add up the ranks of the positive
differences ($W^+$) and of the negative ones ($W^-$); if one side is much larger than chance allows, $p$ is small.

**Toy.** Differences $+0.02, -0.01, +0.03, +0.005, -0.002$.

| $\lvert\Delta\rvert$ | 0.002 | 0.005 | 0.01 | 0.02 | 0.03 |
|---|---|---|---|---|---|
| Rank | 1 | 2 | 3 | 4 | 5 |
| Sign | − | + | − | + | + |

$W^+ = 2 + 4 + 5 = 11$, $W^- = 1 + 3 = 4$. With only 5 pairs, $p = 0.44$: no evidence of a difference.

---

<a id="d"></a>
# Part D. Models

<a id="d1"></a>
## D1. Rules with no fitting

| Rule | Score of pair $(t, g)$ | Uses labels? | Uses cell data? |
|---|---|---|---|
| **In-degree** (BEAR-GRN) | number of training TFs that regulate $g$ | yes (other TFs) | no |
| **Degree product** (scMultiomeGRN) | $(d_u + 1)(d_v + 1)$ over the training graph | yes | no |
| **All measured pairs** | 1 for every pair with a measured gene | no | no |
| **Pearson** | $\lvert \text{corr}(x_t, x_g) \rvert$ of expression across cells | no | yes |
| **GRNBoost2** | importance of TF $t$ in gradient-boosted trees predicting $g$'s expression from all TFs | no | yes |

**Why the in-degree rule matters:** it uses exactly the labels MeVD-GRN trains on and no cell data. A supervised
model that does not beat it has shown nothing beyond the hub shortcut.

<a id="d2"></a>
## D2. Logistic regression

**In one line:** a weighted sum of the features, squashed to a probability.

**Formula:**

$$
P(y = 1 \mid x) = \sigma(w^\top x + b), \qquad \sigma(z) = \frac{1}{1 + e^{-z}} .
$$

One weight per feature plus an intercept: 20 features give 21 parameters.

**Toy.** Two features $x = (0.8, 0.4)$, weights $w = (1.2, -0.5)$, $b = -0.3$:
$z = 1.2 \cdot 0.8 - 0.5 \cdot 0.4 - 0.3 = 0.46$, $P = \sigma(0.46) = 0.613$.

**Features on BEAR-GRN (slide 23), 20 per pair:** gene in-degree (left out for a training pair's own link), Pearson,
GRNBoost2, 3 RNA statistics of the TF and 3 of the gene, the gene's 3 ATAC and 4 promoter-openness numbers, 3 motif
scores, Geneformer cosine. "Cell data only" = the 19 without in-degree.

**Training negatives:** non-links of the **same TF** (5 per link), so the model learns to rank genes within a TF.

<a id="d3"></a>
## D3. Gaussian classifiers: LDA, QDA, Gaussian naive Bayes, Gaussian mixture

**Shared idea:** model what the features look like for links (class 1) and for non-links (class 0) as bell-shaped
(Gaussian) clouds, then score a pair by how much more likely it is under the link cloud:

$$
s(x) = \log \frac{p(x \mid y = 1)}{p(x \mid y = 0)} .
$$

| Model | Shape of each class cloud | Decision boundary |
|---|---|---|
| **LDA** | Gaussian, **same** covariance $\Sigma$ for both classes | linear: $s(x) = (\mu_1 - \mu_0)^\top \Sigma^{-1} x + \text{const}$ |
| **QDA** | Gaussian, **own** covariance per class (regularised $0.9\,\Sigma_c + 0.1\,I$) | quadratic |
| **Gaussian naive Bayes** | Gaussian, features independent (diagonal covariance) | sum of one-feature terms |
| **Gaussian mixture** | each class a mix of 4 Gaussians | flexible |

**Toy (one feature).** Links: mean 2; non-links: mean 0; both variance 1 (LDA):
$s(x) = 2x - 2$. At $x = 1.5$: $s = 1.0$, probability (equal priors) $\sigma(1.0) = 0.731$.

Now let the link cloud be wider, variance 4 (QDA):

| $x$ | LDA score | QDA score |
|---|---|---|
| −3 | −8.0 | +0.68 |
| 0 | −2.0 | −1.19 |
| 1.5 | +1.0 | +0.40 |
| 4 | +6.0 | +6.81 |

QDA calls $x = -3$ link-like: far values on **either** side are more likely under the wider cloud. LDA can only draw
one straight cut.

**Why these models:** the advisor asked for simple models with few, interpretable parameters. They show how much of
the benchmark a textbook classifier on 19–20 features can do (slides 23–25).

<a id="d4"></a>
## D4. Kernel logistic regression, MLP, gradient boosting

- **Gaussian-kernel logistic regression:** logistic regression on 300 random-feature (Nyström) approximations of the
  similarity $k(x, x') = e^{-\lVert x - x' \rVert^2 / 20}$. It can draw curved boundaries; 301 parameters.
- **MLP:** one hidden layer of 32 units, a small neural network.
- **Gradient boosting:** 200 decision trees added one after another, each fixing the errors of the previous ones. A
  strong non-neural reference.

<a id="d5"></a>
## D5. Where the parameter counts come from

With $f$ features (20, or 19 for "cell data only"):

| Model | Count | $f = 20$ | $f = 19$ |
|---|---|---|---|
| Logistic regression | $f + 1$ | 21 | 20 |
| Gaussian naive Bayes | 2 classes $\times$ $f$ features $\times$ (mean, variance) | 80 | 76 |
| LDA | 2 means of size $f$ + one shared covariance $f(f+1)/2$ | 250 | 228 |
| QDA | 2 means + 2 covariances | 460 | 418 |
| Gaussian mixture | 8 components $\times$ (mean $f$ + covariance $f(f+1)/2$ + weight) | 1,848 | 1,680 |
| MLP, 32 units | $32f + 32$ (hidden) $+ 32 + 1$ (output) | 705 | 673 |

<a id="d6"></a>
## D6. Label-free models (slide 26)

No label of any kind is used; one network per dataset scores every TF, like the released BEAR-GRN methods.

- **Ridge Gaussian graphical model:** regress each gene on all TFs with a ridge penalty; the score is the absolute
  coefficient, $s(t, g) = |\beta_{tg}|$, with $\beta_{\cdot g} = (X_T^\top X_T + \lambda I)^{-1} X_T^\top z_g$,
  $\lambda = 0.1 \times$ number of cells. A large coefficient means "$t$ still predicts $g$ after all other TFs are
  accounted for" (Meinshausen & Bühlmann 2006).
- **RegDiffusion:** add noise to expression in steps and train a denoiser whose core is a learnable gene $\times$ gene
  matrix $A$; $s(t, g) = |A_{tg}|$.
- **DeepSEM:** a variational autoencoder whose encoder and decoder are a linear structural equation model with
  adjacency $W$ (L1 penalty for sparsity); $s(t, g) = |W_{gt}|$.

**Result in one line:** all three score 0.505–0.511 caliper-matched on ChIP, the level of the released methods.

<a id="d7"></a>
## D7. The parameter ladder (Part 4, slides 19–20)

**In one line:** fit link models of increasing size on the scMultiomeGRN benchmark and find the **smallest** one that
matches MeVD-GRN. All are fitted on the fold's training links only (L2-regularised logistic likelihood). $N$ = number
of TFs (100–270), $\ell_u = \log(1 + d_u)$.

| Rung | Model | $\text{logit}\, P(u \sim v)$ | Parameters | What it can express |
|---|---|---|---|---|
| 1 | Logistic regression on link counts | $b + w_1(\ell_u + \ell_v) + w_2 \lvert \ell_u - \ell_v \rvert + w_3\, \ell_u \ell_v$ | 4 | "TFs with many links link" |
| 2 | $\beta$-model (Chatterjee, Diaconis & Sly 2011) | $b + \beta_u + \beta_v$ | $N + 1$ | one learned popularity per TF |
| 3 | Latent-space model (Hoff, Raftery & Handcock 2002), $k = 2, 4, 8$ | $a - \lVert z_u - z_v \rVert^2$, $z \in \mathbb{R}^k$ | $kN + 1$ | TFs close in a hidden map link |
| 4 | Degree-corrected latent-space model (Krivitsky et al. 2009) | $a + \beta_u + \beta_v - \lVert z_u - z_v \rVert^2$ | $(k + 1)N + 1$ | rungs 2 and 3 together |
| – | LDA, QDA, Gaussian naive Bayes, Gaussian mixture | as in [D3](#d3), on 32 cell-data numbers | 130–4,500 | cell data only, no graph |

The code uses the **squared** distance, a common variant; Hoff et al. use the plain distance. The ranking idea is the
same.

**Toy ($\beta$-model).** $b = -1$, $\beta_A = 1.5$ (hub), $\beta_B = 0.2$, $\beta_C = -1$ (few links):

| Pair | logit | $P$ |
|---|---|---|
| A–B | $-1 + 1.5 + 0.2 = 0.7$ | 0.668 |
| A–C | $-1 + 1.5 - 1 = -0.5$ | 0.378 |
| B–C | $-1 + 0.2 - 1 = -1.8$ | 0.142 |

Pairs with a hub score high: the $\beta$-model is the **learned** version of the degree rule.

**Toy (latent-space).** $a = 2$, $z_A = (0, 0)$, $z_B = (1, 0)$, $z_C = (3, 0)$: A–B has logit $2 - 1 = 1$
($P = 0.731$); A–C has logit $2 - 9 = -7$ ($P = 0.001$). Closeness, not popularity, drives the score.

**What the ladder showed:**
- **Official split (C1):** rung 1 with 4 parameters already reaches 0.931 AUPR, the $\beta$-model 0.934, MeVD-GRN 0.935.
  The benchmark is almost fully solved by knowing how many links each TF has.
- **Under the caliper:** the 4-dimensional latent-space model scores 0.566 vs MeVD-GRN 0.560. A tiny model of the
  network matches the deep model even after degree control.
- **Held-out TFs:** in C2, an unseen TF has no training links, so its $\beta$ stays at 0 and the score is
  $b + \beta_r$: a ranking by the **seen** partner's popularity. Against random non-links that gives 0.779 (MeVD-GRN
  0.753). With the caliper the partner's degree is matched, and every model drops to near 0.5. In C3 both TFs are
  unseen, every network model gives a constant score, and AUROC is exactly 0.500.

<a id="d8"></a>
## D8. MeVD-GRN retrained: same-TF negatives and the within-TF ranking loss (Part 6)

**Two changes, tested one at a time (slides 29–31).**

**1. Same-TF negatives (only the training negatives change).**

| Rule | How a training negative $(t, g')$ is drawn | What TF identity can teach the model |
|---|---|---|
| Headline ("degree-matched") | $t$ drawn by out-degree, $g'$ by in-degree, **independently** | a TF's negatives match its links only on average |
| Same-TF | each TF gets non-links in proportion to its links; $g'$ uniform among its non-links | nothing: every TF has the same link : non-link ratio |

**Toy.** 1,000 genes, a pool of 300 negatives. TF A has 100 links, TF B has 50. Same-TF: A gets exactly 200
negatives, uniform among its 900 non-links; B gets exactly 100. Headline: A gets about 200, varying from draw to draw,
with targets biased toward hub genes.

**2. Within-TF ranking loss (BPR restricted to one TF), on top of same-TF negatives.**

$$
\mathcal{L} = \frac{1}{k\,|\mathcal{P}|}\sum_{(t,g)\in\mathcal{P}} \sum_{j=1}^{k} \log\!\left(1 + e^{-(s(t,g) - s(t,g'_j))}\right),
\qquad k = 2,
$$

$s$ = the model's logit, $(t, g'_j)$ = non-links of the **same** TF. The usual loss (binary cross-entropy, BCE) asks
every link to score high in **absolute** terms, which a model can satisfy by learning hub genes. The ranking loss only
asks a link to beat **its own TF's** non-links, which is what the matched tests score.

**Toy.** TF A: link $g_1$ (logit 2.0), non-links $g_2$ (1.5) and $g_3$ (2.5).

| Comparison | Margin $s(g_1) - s(g')$ | Ranking loss |
|---|---|---|
| $g_1$ vs $g_2$ | +0.5 | $\log(1 + e^{-0.5}) = 0.474$ |
| $g_1$ vs $g_3$ | −0.5 | $\log(1 + e^{0.5}) = 0.974$ |

Add 5 to all three logits: the margins, and so the ranking loss, are unchanged. BCE changes completely: the link's
loss falls from 0.127 to 0.001, the non-links' losses rise from 1.70 / 2.58 to 6.50 / 7.50. BCE cares about the
absolute level; the ranking loss cares only about the order inside the TF.

**Result in one line:** on ChIP, caliper-matched 0.523 $\to$ 0.542 (same-TF) $\to$ 0.552 (ranking loss);
covariate-adjusted up to 0.567. On KO, same-TF negatives cost $-0.019$ and every version stays at chance with the
KO-label covariate.

---

<a id="e"></a>
# Part E. ATAC tests

<a id="e1"></a>
## E1. Removed, shuffled, fully randomised

**The question (advisor item 3):** does a model actually use the ATAC data?

**Three conditions:**
- **Removed:** set every ATAC input to 0 (MeVD-GRN: ATAC features, promoter openness, peak-derived motif features, and
  the accessibility filter of the TF-candidate graph).
- **Shuffled:** give every gene another gene's ATAC values (one fixed permutation). The values and their distribution
  are kept; only **which gene** they belong to is broken. For LINGER: every peak takes another peak's cell profile,
  so cell structure is kept but genome location is broken.
- **Fully randomised (LINGER):** permute every ATAC value across all peaks and cells; no ATAC information is left.

**Toy.** ATAC of 3 genes in 4 cells:

| | cell 1 | cell 2 | cell 3 | cell 4 |
|---|---|---|---|---|
| gene a | 5 | 4 | 0 | 1 |
| gene b | 0 | 1 | 6 | 5 |
| gene c | 2 | 2 | 2 | 3 |

- **Shuffled across genes:** rows swapped, e.g. gene a gets row b, b gets row c, c gets row a. Each row is still a
  real profile, but it is attached to the wrong gene.
- **Fully randomised:** the 12 numbers are scattered over the 12 cells at random; even the pattern across cells is
  gone.

**Why shuffling is the stronger control:** removing ATAC changes the input's size and scale, so a drop could come
from the change itself. A shuffle keeps everything except the gene–value link. If a model scores the same with
shuffled ATAC, it is not using what ATAC says about specific genes.

**Result:** no model gains from ATAC on BEAR-GRN (MeVD-GRN caliper 0.523 / 0.521 / 0.522; LINGER re-run 0.520 /
0.522 / 0.521; slides 11–15).

<a id="e2"></a>
## E2. Why the scMultiomeGRN benchmark cannot test ATAC fairly

- Its ground truth is built **from the same scATAC data**: TF A is linked to TF B if a motif of B lies in an open
  peak in A's promoter (FIMO, $p \le 10^{-6}$; peaks open in at least 10% of cells; TSS $\pm 2$ kb).
- Its links are split tenfold: **9 tenths are given to the model as its input graph**, the last tenth is the test.
  So the model receives 90% of the answer key as input.
- **Consequence:** rules that only count the training links score 0.924–0.934 AUPR with no cell data (slide 18). The
  "ATAC only" score of 0.916 is what the training graph gives on its own, not evidence that ATAC is used. Removing
  the graph drops scMultiomeGRN to 0.826 (blood 0.585).
- A model that used the ATAC data fully could re-run the same motif scan and reach AUPR 1.0 by construction. That is
  why BEAR-GRN (independent ChIP and KO labels) is the clean ATAC test.

<a id="e3"></a>
## E3. LINGER re-run: metacells and pseudo-labels

- LINGER averages cells into **metacells**: per cell label with $N$ cells it makes $\lfloor \sqrt{N} \rfloor + 1$
  metacells, and its training needs at least 50.
- **Toy:** iPS, 2,500 cells: $\lfloor \sqrt{2500} \rfloor + 1 = 51$ metacells, enough. Macrophage_S1, 474 cells, one
  population: $\lfloor \sqrt{474} \rfloor + 1 = 22$, too few.
- Fix for one-population datasets: split the cells by k-means on RNA principal components (no labels used) into $k$
  groups, each giving its own metacells; the smallest $k$ that gives at least 60 metacells is used (e.g. $k = 9$,
  62 metacells).
- Seeds: seed $s > 0$ changes the k-means split, the metacell draw, the ATAC permutation and LINGER's training seed,
  so the seed-to-seed spread covers every random step. The two Macrophage_S1 seeds show the run-to-run noise.

---

<a id="f"></a>
# Part F. PBMC10k (Part 7)

<a id="f1"></a>
## F1. Cistrome ground truth, AUROC and AUPR ratio

- 19 Cistrome ChIP-seq datasets, each for one TF in one cell type. **Positives** = the top-1000 genes by ChIP
  regulatory potential (a score of how much binding there is near the gene).
- The method's score for a dataset = **the ChIP TF's row** of the method's network for that cell type.
- Metrics: AUROC ([B1](#b1)) and AUPR ratio ([B2](#b2)), averaged over the 19 datasets. This is LINGER's code
  (`Benchmk.bm_trans`).

<a id="f2"></a>
## F2. Why the gene set changes the score

- LINGER outputs scores for 14,862 target genes ("LINGER's target genes"). Its published numbers score only those.
- "All expressed genes" (25,477): genes outside LINGER's set get its lowest score.
- Genes outside LINGER's set are mostly lowly expressed or closed, so they are rarely ChIP positives. Adding them adds
  **easy negatives** at the bottom of the ranking, and the AUROC rises for any method.

**Toy.** Within a small set: positives score 0.8, 0.4; negatives 0.6, 0.2: AUROC $= 3/4 = 0.75$. Add 4 easy negatives,
all at the lowest score: AUROC $= 11/12 = \mathbf{0.917}$. Same method, same ranking of the original genes.

**Consequence:** the October comparison (MeVD-GRN 0.734 on all expressed genes vs LINGER's published 0.714 on its own
target genes) compared different gene sets and is withdrawn. Like-for-like, LINGER is ahead on both sets (slide 34).

<a id="f3"></a>
## F3. TF-specificity checks (slide 35)

**The question:** does the score for STAT1 rank genes because of **STAT1**, or because some genes are always ranked
high (open, highly expressed) whatever the TF?

| Check | Definition | What a TF-specific method shows |
|---|---|---|
| own TF's row | the reported metric | high |
| another TF's row | mean AUROC of the other evaluation TFs' rows against this dataset's labels | clearly lower than own |
| mean of all TF rows | AUROC of the average row (rows z-scored first) | lower than own |
| own row minus mean row | AUROC of the z-scored own row minus the mean row | above 0.5 |
| own row within ATAC strata | covariate-adjusted AUROC ([B9](#b9)) with the target's ATAC activity as covariate, 20 groups | above 0.5 |
| TF-agnostic rankers | the target's ATAC gene activity or RNA mean, the same row for every TF | below the method |

**Toy.** 6 genes, STAT1 ChIP positives $g_1, g_2$. ATAC activity $0.9, 0.8, 0.7, 0.3, 0.2, 0.1$. A method whose STAT1
row and IRF1 row are both "ATAC plus a little noise":

- own row (STAT1): AUROC 1.0;
- another TF's row (IRF1): AUROC 1.0;
- ATAC ranker: AUROC 1.0;
- own row minus mean row: AUROC 0.5 (only the noise is left).

The high own-row score is real, but it is not about STAT1.

**In the deck:** LINGER's own row 0.709 vs another TF's row 0.705; the residual is near or below chance; the target's
ATAC activity alone scores 0.728. So this metric ranks per-gene priors (accessibility, expression), not regulation.

---

<a id="g"></a>
# Part G. Glossary

- **Covariate:** a variable that could explain the score by itself (here: the target's in-degree, or its ATAC
  activity). Hub control holds it fixed.
- **Caliper:** the maximum allowed difference between a case and its matched control.
- **Stratum / cell:** a group of pairs with (nearly) the same covariate value; the covariate-adjusted AUROC is computed
  inside these.
- **In-space pairs:** all (ground-truth TF, ground-truth target) pairs of a BEAR-GRN dataset.
- **Training graph / known-links graph:** the links of the training part of a fold, given to some models as input.
- **Seed:** the number that fixes the random choices of a run (splits, initialisation, permutations).
- **Metacell:** an average of several similar cells, used to reduce noise.
- **Released network:** the network published by a method's authors on BEAR-GRN, re-scored here.
- **Upper bound:** a number that can only go down once a known gap (here, the ChIP covariate) is fixed.

---

<a id="h"></a>
# Part H. References

Each DOI below was checked against its Crossref record (title, authors, journal, volume, pages, year); the ICML entry
against the PMLR proceedings.

- Xu J. et al. Deep learning-based cell-specific gene regulatory networks inferred from single-cell multiome data.
  *Nucleic Acids Res.* 53(5), gkaf138 (2025). <https://doi.org/10.1093/nar/gkaf138>
- Karamveer K. et al. BEAR-GRN: systematic assessment of single-cell multi-omics-based gene regulatory network
  inference methods. *Nat. Commun.* 17, 10971 (2026). <https://doi.org/10.1038/s41467-026-77838-w>
- Yuan Q., Duren Z. Inferring gene regulatory networks from single-cell multiome data using atlas-scale external data.
  *Nat. Biotechnol.* 43(2), 247–257 (2025; online 2024). <https://doi.org/10.1038/s41587-024-02182-7>
- Aiyappa R. et al. Implicit degree bias in the link prediction task. *ICML 2025*, PMLR 267:874–908.
  <https://arxiv.org/abs/2405.14985>
- Janes H., Pepe M. S. Adjusting for covariate effects on classification accuracy using the covariate-adjusted
  receiver operating characteristic curve. *Biometrika* 96(2), 371–382 (2009). <https://doi.org/10.1093/biomet/asp002>
- Janes H., Pepe M. S. Matching in studies of classification accuracy: implications for analysis, efficiency, and
  assessment of incremental value. *Biometrics* 64(1), 1–9 (2008). <https://doi.org/10.1111/j.1541-0420.2007.00823.x>
- Pepe M. S., Fan J., Seymour C. W. Estimating the receiver operating characteristic curve in studies that match
  controls to cases on covariates. *Acad. Radiol.* 20(7), 863–873 (2013). <https://doi.org/10.1016/j.acra.2013.03.004>
- Rosenbaum P. R., Rubin D. B. Constructing a control group using multivariate matched sampling methods that
  incorporate the propensity score. *Am. Stat.* 39(1), 33–38 (1985). <https://doi.org/10.1080/00031305.1985.10479383>
- Austin P. C. Optimal caliper widths for propensity-score matching when estimating differences in means and
  differences in proportions in observational studies. *Pharm. Stat.* 10(2), 150–161 (2011).
  <https://doi.org/10.1002/pst.433>
- Stuart E. A. Matching methods for causal inference: a review and a look forward. *Stat. Sci.* 25(1), 1–21 (2010).
  <https://doi.org/10.1214/09-STS313>
- Cochran W. G. The effectiveness of adjustment by subclassification in removing bias in observational studies.
  *Biometrics* 24(2), 295–313 (1968). <https://doi.org/10.2307/2528036>
- Bellogín A., Castells P., Cantador I. Statistical biases in Information Retrieval metrics for recommender systems.
  *Inf. Retr. J.* 20(6), 606–634 (2017). <https://doi.org/10.1007/s10791-017-9312-z>
- Cabrera-Andrade A. et al. BioGraphBench-PPI enables audit-first evaluation of negative-sampling contracts and
  structural baselines in protein interaction networks. *Front. Bioinform.* 6, 1966469 (2026).
  <https://doi.org/10.3389/fbinf.2026.1966469>
- Cappelletti L. et al. Node-degree aware edge sampling mitigates inflated classification performance in biomedical
  random walk-based graph representation learning. *Bioinform. Adv.* 4(1), vbae036 (2024).
  <https://doi.org/10.1093/bioadv/vbae036>
- Park Y., Marcotte E. M. Flaws in evaluation schemes for pair-input computational predictions. *Nat. Methods* 9(12),
  1134–1136 (2012). <https://doi.org/10.1038/nmeth.2259>
- Chatterjee S., Diaconis P., Sly A. Random graphs with a given degree sequence. *Ann. Appl. Probab.* 21(4),
  1400–1435 (2011). <https://doi.org/10.1214/10-AAP728>
- Hoff P. D., Raftery A. E., Handcock M. S. Latent space approaches to social network analysis. *J. Am. Stat. Assoc.*
  97(460), 1090–1098 (2002). <https://doi.org/10.1198/016214502388618906>
- Krivitsky P. N., Handcock M. S., Raftery A. E., Hoff P. D. Representing degree distributions, clustering, and
  homophily in social networks with latent cluster random effects models. *Soc. Networks* 31(3), 204–213 (2009).
  <https://doi.org/10.1016/j.socnet.2009.04.001>
- Rendle S., Freudenthaler C., Gantner Z., Schmidt-Thieme L. BPR: Bayesian personalized ranking from implicit
  feedback. *UAI 2009*. <https://arxiv.org/abs/1205.2618>
- Meinshausen N., Bühlmann P. High-dimensional graphs and variable selection with the lasso. *Ann. Stat.* 34(3),
  1436–1462 (2006). <https://doi.org/10.1214/009053606000000281>
