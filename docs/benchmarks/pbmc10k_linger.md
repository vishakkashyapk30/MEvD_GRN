# MeVD-GRN on PBMC10k Multiome, scored against LINGER-style Cistrome ChIP

Status: **design pre-registered (2026-10-01, before any result existed); code being built.**
**Update 2026-11-29:** LINGER re-run done and scored like-for-like (§13). LINGER beats MeVD-GRN in both candidate
spaces, but both methods' Cistrome scores are TF-agnostic and below a TF-agnostic ATAC ranker.
This is a living document. It is updated as the build progresses, so nothing is lost if a session is interrupted.

Why this benchmark: see [../reference/multiome_grn_benchmark_consensus.md](../reference/multiome_grn_benchmark_consensus.md).
10x `pbmc_granulocyte_sorted_10k` Multiome with LINGER's blood Cistrome ChIP-seq evaluation is the most-used
paired-multiome GRN benchmark. LINGER (Nat Biotechnol 2024), KEGNI (Genome Biol 2025), scTFBridge
(Nat Commun 2025) and regX reuse it head to head.

---

## 1. Sources

Local copies of the small reference files are in `~/.cache/pbmc/ref/` and `~/.cache/pbmc/raw/` (not in git).

| What | Where |
|---|---|
| 10x data | `https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5` (192,125,528 bytes; 11,898 barcodes; 36,601 genes + 143,887 peaks). LINGER's tutorial uses the same matrix, as the `.tar.gz` MatrixMarket version. |
| Cell labels | LINGER's `PBMC_label.txt`, Google Drive id `17PXkQJr8fk0h90dCkTi3RGPmFNtDqHO_` (362,958 bytes). 9,543 barcodes, 14 cell types. Counts: classical monocytes 1,848, naive CD4 T 1,373, naive B 282, myeloid DC 232. These are exactly KEGNI's counts. |
| ChIP ground truth | 20 Cistrome DB "gene score" files, `<CistromeID>_gene_score_5fold.txt` (BETA-style RP, decay 10 kb, hg38 refGene; 112k transcript rows each). Downloaded by the helper to `~/.cache/pbmc/ref/groundtruth/<ID>_<TF>_gene_score_5fold.txt`; source URLs in the download script. |
| Dataset list | LINGER Supplementary Table 1 (`LINGER_SuppTables_MOESM2.xlsx`, sheet T1) |
| LINGER per-dataset numbers | LINGER Supplementary Table 7 (trans-regulation, cell-type-specific): LINGER / GENIE3 / PCC / PIDC / SCENIC+ AUC and AUPR ratio for each ChIP dataset |
| LINGER evaluation code | `LingerGRN/Benchmk.py::bm_trans` (package `LingerGRN==1.110`, repo github.com/Durenlab/LINGER, docs/Benchmark.md). KEGNI's `benchmark_cistrome.ipynb` copies it verbatim. |
| LINGER general GRN (`data_bulk.tar.gz`) | Google Drive id `1jwRgRHPJrKABOk7wImKONTtUupV7yJ9b`, **20,812,483,490 bytes**. Needed only to re-run LINGER, so it goes to /share1 on Ada, never the laptop. |
| TSS annotation | GENCODE v38 `gencode.v38.annotation.gtf.gz` (46,556,621 bytes) |
| Training labels | CollecTRI via OmniPath `interactions?datasets=collectri&genesymbols=yes&organisms=9606` (64,515 rows); DoRothEA A/B via OmniPath `datasets=dorothea&dorothea_levels=A,B` (15,266 rows) |

**LINGER released no PBMC output networks.** Neither the repo tree nor the docs contain them. The
LINGER numbers in section 2 are therefore quoted from Table S7. The LINGER baseline on our identical cells
comes from re-running `LingerGRN==1.110` on Ada (section 8).

## 2. Numbers to beat

**LINGER Supplementary Table 7** (cell-type-specific trans-regulation, PBMC10k). 19 of the 20 datasets are
evaluable; FOXP3/44098 is N/A in the table. The means are computed by us from the table's rows:

| Method | mean AUC (19) | mean AUPR ratio (19) |
|---|---|---|
| **LINGER** | **0.7143** | **2.2526** |
| SCENIC+ | 0.5481 | 1.2905 |
| PCC | 0.5408 | 1.2287 |
| GENIE3 | 0.5387 | 1.1686 |
| PIDC | 0.5292 | 1.1717 |

- The 0.7143 matches the "0.714" in the consensus doc (KEGNI's number), and the AUPR ratio 2.2526 matches
  its "about 2.25". That was a figure-derived value; it is now exact.
- LINGER per cell type (mean AUC): classical monocytes 0.7111 (n=10), naive CD4 T 0.7071 (n=5, FOXP3
  excluded), naive B 0.7220 (n=3), myeloid DC 0.7583 (n=1).
- Per-dataset LINGER AUC values are in Table S7. Examples: STAT1/41287 0.7573, RUNX1/81223 0.5988 (the
  lowest), RUNX1/8481 0.7583 (the highest).
- KEGNI: mean AUROC 0.699 (KEGNI paper). Its notebook prints RUNX1/44097 in naive CD4 T: AUC 0.7138,
  AUPR ratio 2.5004.
- scTFBridge (published, STAT1 in CD14 monocytes): AUC 0.693 / AUPR ratio 2.221. It quotes LINGER at
  0.719 / 2.105, which differs from Table S7's four STAT1 datasets. It used its own 17-TF subset and gene
  intersection.

Secondary protocol (EpiAwareNet, KDD 2026): a different PBMC file, DoRothEA labels and a random 80/20 edge
split. AUROC 0.8218 (±5 kb). Not implemented (section 9).

## 3. Protocol pinned down from code (LINGER `Benchmk.bm_trans`, verbatim)

- **Datasets:** 20 ChIP-seq sets (Table S1). The cell type is the *PBMC cell type whose cell-type-specific
  GRN is scored*.

| CistromeID | TF | Cell type |
|---|---|---|
| 5967 | MYC | naive B cells |
| 8481 | RUNX1 | myeloid DC |
| 40215 | IRF4 | naive B cells |
| 41287, 41288, 41289, 41290 | STAT1 | classical monocytes |
| 41301, 41302, 41303 | IRF1 | classical monocytes |
| 44092, 44093, 44094 | ETS1 | naive CD4 T cells |
| 44097 | RUNX1 | naive CD4 T cells |
| 44098 | FOXP3 | naive CD4 T cells (N/A in LINGER Table S7) |
| 45178 | CTCF | naive B cells |
| 45444 | CTCF | classical monocytes |
| 47435 | REST | naive CD4 T cells |
| 81223 | RUNX1 | classical monocytes |
| 85986 | SPI1 | classical monocytes |

  That is **10 distinct TFs** (MYC, RUNX1, IRF4, STAT1, IRF1, ETS1, FOXP3, CTCF, REST, SPI1) in **4 cell
  types** (classical monocytes, naive CD4 T, naive B, myeloid DC).
- **Target definition:**
  - Read the Cistrome file (`skiprows=5`, tab-separated) and take the **max `score` per `symbol`** over
    RefSeq transcripts.
  - Sort in descending order and take the **top N = 1000 symbols** as positives. The code comment says
    "top 500", but the code uses 1000.
  - The top 1000 is chosen from the *whole* Cistrome gene list, before any intersection with the method's
    genes.
- **Candidate space:** the TG rows of the method's own trans matrix (`TGset = data2.index`). Every TG row is
  scored, and a row is labelled 1 if its symbol is in the top-1000 list. LINGER's cell-type-specific TG set
  is the set of genes with ≥1 cis link in `cell_type_specific_cis_regulatory_<ct>.txt`, which depends on
  `data_bulk`. KEGNI uses all genes in its embedding. **The candidate space is therefore method-dependent in
  the published tables.**
- **Metrics:**
  - AUC = `sklearn.metrics.roc_auc_score(d1, Score)`
  - AUPR ratio = `average_precision_score(d1, Score) * len(d1) / sum(d1)`, i.e. AP over the positive
    fraction
- **Cells (LINGER `preprocess.get_adata` + tutorial):**
  - barcodes in `PBMC_label.txt`
  - RNA `pct_counts_mt < 5`
  - `filter_cells(min_genes=200)` on RNA and on ATAC
  - `filter_genes(min_cells=3)` on both
  - the intersection of the surviving barcodes
  - Genes are symbols (`features[1]`) with `var_names_make_unique`.
- **Scored GRN:** the *cell-type-specific* trans-regulatory matrix of the dataset's cell type.

## 4. Pre-registered design (fixed 2026-10-01, before any PBMC result)

MeVD-GRN is supervised. LINGER and the other baselines are not trained on TF-target labels. The design
therefore has to guarantee that MeVD-GRN never sees the evaluation TFs' labels, and that its gain is not
something a trivial ranker would get too.

### 4.1 Labels
- **Primary training labels: CollecTRI** (literature-curated, not motif- or accessibility-derived).
  - Multi-member complexes (AP-1 / NF-kB heteromers) are dropped.
  - A single-member `COMPLEX:<uniprot>` maps to its gene.
- **Secondary: DoRothEA levels A-B only.** About 14% of these edges carry TFBS (motif) support among other
  evidence, which is one reason the motif relation is off everywhere (4.4).
- **TF-disjoint from the evaluation.** Every TF in the LINGER Cistrome evaluation set is removed as a
  *regulator* from the training labels, in every split regime. Such a TF may still appear as a *target* of
  another TF, as in InfoSEM's definition. The removed edge count is logged per build.
- The evaluation ChIP set is never used for training, model selection or early stopping.

### 4.2 Splits of the training label set (70 / 15 / 15, split seed 0)
| Regime | Unit | Role |
|---|---|---|
| `tf` | regulator | **headline**. Val/test TFs never appear as regulators in training, just like the Cistrome TFs. |
| `target` | target gene | train pairs, including negatives, only touch train targets |
| `random` | edge | comparability with EpiAwareNet-style numbers only |

In every regime the **headline metric is the LINGER-protocol Cistrome evaluation**, which is always
TF-held-out (4.1). The internal val/test parts are used for model selection (val) and as a
supplementary report (test).

### 4.3 Negatives
- **Train:** a degree-matched pool.
  - Each train positive (t, g) spawns 4 x `neg_ratio` negatives (t, g'). They keep the same TF, so TF
    out-degree is preserved.
  - g' is drawn with probability proportional to its in-degree among the train positives, mixed with 20%
    uniform draws, so genes with no known regulator are still seen as negatives.
  - The trainer resamples `neg_ratio` (5) x n_pos negatives from this pool every epoch.
- **Val:** uniform same-TF negatives (20:1, fixed). This mirrors the headline per-TF ranking over all genes.
- **Test (internal):** both uniform (20:1) and degree-matched 1:1 (Stock et al. 2025).
- **General rules:**
  - Negatives never include a known positive of the label source or a self pair.
  - `MEvDTrainer.restrict_negative_pool` stays on (`exclude_eval_negatives: true`).
  - `train_stage` refuses to run without it.

### 4.4 Graphs and features (label-free)
- **Node set:** one gene universe shared by all cell types, so indices are comparable (section 3 records the
  exact rule). Per-cell-type features come from that cell type's cells:
  - RNA: mean / var / detection and the co-expression signature
  - ATAC: RP-weighted gene activity plus the 4-dim locus descriptor, from GENCODE v38 TSS
  - FM: Geneformer V2-104M token embeddings, which are cell-type-invariant
- **The co-expression kNN and the TF-candidate graph are built label-free** (`exclude_positives=False`).
  They are never built from label sets. This avoids the `02_preprocess.py` leak documented in
  `scmultiomegrn_generalization.md` section 10.
- **The motif relation is off** (`use_motif: false`) for every variant.
  - DoRothEA A/B is partly TFBS-supported.
  - The ChIP evaluation measures binding, which a motif scan of the same peaks would partly encode.
- **No per-gene ID embeddings exist in MeVD-GRN.** An unseen TF is represented only by its features, the FM
  embedding and its graph neighbourhood.

### 4.5 Training and model selection
- One stage (single tier), all-at-once. Hard negatives are off, since they are undefined with one tier.
- `neg_ratio` 5, lr 1e-3, AdamW, eval every 5 epochs.
- Early stopping on **validation AUPR only** (MeVD-GRN's native rule), patience 20 checks, max 300 epochs.
- The best-val checkpoint is used. Test and Cistrome are touched once, after training.
- **5 model seeds (42-46).** The split seed is fixed at 0, so every seed sees identical splits.
- One model per evaluated cell type, trained on that cell type's features. The labels are not
  cell-type-specific; only the features are.

### 4.6 Variants
| Variant | What changes | Purpose |
|---|---|---|
| `fm_h384` | FM + hidden 384 / 2 GNN layers | **headline** (the project's recommended config) |
| `fm_h384_rnaonly` | the same, with ATAC features, locus descriptor and accessibility gate of the candidate graph all zeroed or removed | **key ablation: does ATAC add anything?** |
| `base` | h128, no FM | smaller model |
| `base_rnaonly` | base, RNA only | ablation at small size |
| `fm_h384_uniformneg` | uniform instead of degree-matched training negatives | negative-sampling sensitivity |

The full grid: headline + ablation x 3 regimes x 5 seeds, and the other variants on the `tf` regime x 5 seeds.
All of it runs on CollecTRI. DoRothEA A-B runs only the headline + ablation, `tf` regime.

### 4.7 Baselines (identical evaluation set, identical cells)
- **Mandatory trivial baselines:**
  - **degree-only:** score(t, g) = in-degree of g in the train labels. It ignores the TF, which is all
    any model can know about an unseen TF from labels alone.
  - **gene-ID-only (InfoSEM-style):** logistic regression on one-hot(TF) + one-hot(target), trained on the
    same train positives and negatives. For an unseen TF it reduces to a learned target bias.
  - **Pearson:** |r| and signed r between TF and target expression within the cell type.
  - **GRNBoost2:** arboreto's SGBM routine, per cell type, with regulators = label TFs ∪ evaluation TFs.
- **Real baselines:**
  - **LINGER:** its released cell-type-specific trans-regulatory outputs, if available. Otherwise a re-run
    on Ada.
  - **SCENIC+, scTFBridge:** re-run on the same cells and genes if their released outputs or code allow.
    Otherwise their published numbers are quoted, clearly labelled as such.
  - All baselines are scored by the same evaluation code (section 3), over the same candidate genes.

### 4.8 Reporting
- For each variant: the mean ± std over 5 seeds of the per-dataset AUROC and AUPR ratio. Also the mean over
  datasets, which is the number that goes in the LINGER / KEGNI table.
- The same metrics for every baseline.
- Internal test results per regime:
  - per-TF mean AUROC over all genes
  - pooled AUROC/AUPR vs uniform negatives
  - pooled AUROC/AUPR vs degree-matched 1:1 negatives
- Results are also stratified by evaluation-TF target count.
- **Win criterion (pre-registered):** the headline variant's mean AUROC over the Cistrome datasets (5-seed
  mean) exceeds LINGER's 0.714 under the same code, and exceeds the degree-only and gene-ID baselines.
  The ATAC ablation is reported whatever its sign.

## 4a. Amendments (dated; LINGER's code wins for the Cistrome evaluation)

- **2026-10-01, A1 (cells):** MeVD-GRN's per-cell-type features use exactly LINGER's post-QC cells. These
  are the label file, mt < 5%, ≥200 genes in RNA and ≥200 peaks in ATAC, and the intersection. It replaces
  the "that cell type's cells" of s4.4, which did not specify QC.
- **2026-10-01, A1b (no mitochondrial filter):**
  - `LingerGRN==1.110`'s `get_adata` drops cells with RNA `pct_counts_mt >= 5`. On this dataset the
    median mt fraction is 9.7%, so that filter keeps only **514 of 9,543** labelled cells (4 naive B,
    4 mDC).
  - KEGNI's cell counts (1,848 / 1,373 / 282 / 232), which come from LINGER's processed data, equal the
    *unfiltered* label-file counts. So the published LINGER/KEGNI numbers did not use that filter; it was
    added to the package later.
  - Decision: **no mt filter.** QC is the label file plus ≥200 genes (RNA) and ≥200 peaks (ATAC).
  - The LINGER re-run must use the same cells, i.e. without the mt filter.
- **2026-10-01, A2 (gene universe):**
  - The node set is every gene that passes LINGER's `filter_genes(min_cells=3)` on the post-QC labelled
    cells. It is a superset of every TG set LINGER can output, plus the 10 evaluation TFs.
  - This replaces the "shared gene universe, rule in section 3" placeholder.
- **2026-10-01, A3 (candidate space):**
  - LINGER scores each method over its own TG rows. To compare methods fairly, **every method, including
    MeVD-GRN, all baselines and the LINGER re-run, is scored over the same gene set.**
  - **Primary set: `linger_tg`**, the LINGER re-run's cell-type-specific TG set. It is closest to the
    published LINGER numbers.
  - **Secondary set: `expressed`**, the gene universe of A2, which is available before the LINGER re-run
    exists.
  - Both are reported. Scores for all genes are saved (`eval_scores.npz`), so the choice does not require
    retraining.
- **2026-10-01, A4 (dataset set):**
  - The headline mean is over the **19 datasets LINGER reports** (FOXP3/44098 excluded, as in Table S7).
    This keeps it comparable with 0.7143 / 2.2526.
  - A 20-dataset mean is reported alongside when FOXP3 is evaluable.
- **2026-10-01, A5 (no change):** the evaluation TFs of s4.1 are exactly the 10 TFs of section 3.
  The label/split/negative design of s4.1-4.3 does not interact with LINGER's code, which uses no training
  labels, so it stands unchanged.
- **2026-10-01, A6 (scheduling only, no protocol change):** work-stealing unit claims, and GRNBoost2 as a
  single job. See the build log.
- **2026-10-01, A7 (scores storage):** eval-TF scores are saved as float32, not float16. float16 created
  ties that shifted AP in the 3rd decimal.
- **2026-10-08, A8 (new supplementary regime `target_all`; the headline is unchanged):**
  - The headline (`tf` regime, LINGER-protocol Cistrome evaluation) and the existing `target` regime
    are untouched. `target.npz` and `tf.npz` are reproduced bit-for-bit by the amended code.
  - `target_all` is a second target-disjoint regime. Its labelled-target partition, and therefore every
    train/val/test positive, is exactly `target`'s. The ~20k genes that are a target in no part are also
    partitioned 70/15/15 (seed `split.seed + 2000`).
  - Train negatives may use any train-partition gene, including never-labelled ones, with the same
    degree-matched + 20% uniform rule as `tf`. Val/test negatives use their own partition's genes.
  - Why: in `target`, train negatives only ever use the 3,564 train targets, so 20,386 never-labelled
    genes are never shown to the model at all. §12 shows this, not the held-out targets, is what drives
    the below-random Cistrome AUROC.
  - The leak rules still hold, and `check_disjoint` asserts them: no val/test-partition gene is ever a
    train target, positive or negative.
  - Code: `src/benchmarks/pbmc_labels.py` (`REGIMES`, `unlabelled_gene_partition`),
    `pbmc_eval.internal_test_metrics`. Built locally by
    `~/.cache/local_runs/scripts/pbmc_build_target_all.py`; `scripts/pbmc/26 --steps splits` now also writes
    it.

## 5. Files

| File | Purpose |
|---|---|
| `src/benchmarks/pbmc_labels.py` | label parsing, eval-TF exclusion, the 3 split regimes, degree-matched / uniform negatives, leak assertions |
| `src/benchmarks/pbmc_data.py` | single-pass 10x h5 loader; per-cell-type processed dirs (label-free co-expression kNN and TF-candidate graphs, plus an RNA-only candidate graph) |
| `src/benchmarks/pbmc_eval.py` | LINGER `bm_trans` scoring (verbatim semantics), candidate spaces, the 19-dataset summary, internal test metrics |
| `src/benchmarks/pbmc_baselines.py` | degree, gene-ID LR, Pearson (abs and signed), GRNBoost2 |
| `scripts/pbmc/25_pbmc_download.sh` | `data` / `linger` / `fm` downloads on ada-gw1 into /share1 |
| `scripts/pbmc/26_pbmc_build.py` | steps `cells,processed,fm,splits` |
| `scripts/pbmc/27_pbmc_train_eval.py` | MeVD-GRN: one cell type x source x regime x seed x variant |
| `scripts/pbmc/28_pbmc_baselines.py` | baselines, scored by the same code |
| `scripts/pbmc/29_pbmc_compile.py` | re-scores every saved score file per candidate space, then summary tables |
| `configs/pbmc/benchmark.yaml` | dataset, QC, cell types, the 20 ChIP datasets, Table S7 targets |
| `configs/pbmc/mevd_base.yaml`, `mevd_fm_h384.yaml`, `mevd_fm_h384_uniformneg.yaml` | model configs (s4) |
| `src/benchmarks/pbmc_linger_run.py` | LINGER re-run driver, following LINGER's tutorial steps (`linger` env); exports `linger/tg_<ct>.txt` and eval-TF scores |
| `slurm/pbmc/pbmc_common.sh`, `pbmc_build.sh`, `pbmc_work.sh` (array 0-3, work stealing), `pbmc_grnboost2.sh` (1 job), `pbmc_linger.sh`, `pbmc_submit_all.sh` | Ada jobs |

## 6. Build log
- 2026-10-01, morning: Ada SSH to the old host timed out. 10x h5, GENCODE v38 GTF, CollecTRI and DoRothEA
  A/B were downloaded to `~/.cache/pbmc/`. The design (s4) was written before any result.
- 2026-10-01, protocol extracted from LINGER code and tables (s1-s3). Amendments A1-A5 and A1b recorded.
- 2026-10-01, afternoon: Ada is back with a new layout (`ada-gw1`, /home2, partition `u22`). Downloads
  started on the gateway into `/share1/$USER/mevd_grn/pbmc`.
  - GitHub raw (ground truth) was very slow from Ada. The 20 Cistrome files and the two OmniPath label
    files were pushed from the laptop instead; md5 sums match.
  - The OmniPath label snapshot used is the laptop's 2026-10-01 download: CollecTRI md5
    `d03a4672cfb1532d4912516849fe9b97`, DoRothEA A/B md5 `0669f25ccb8406928f5c67804951bf6f`.
- 2026-10-01 15:01 (Ada clock): submitted build **473**, work **474** (array 0-3) and GRNBoost2 **475**.
  - **Decision (A6):** another agent's `leakfix` array (467, 12 tasks, %2) shares the per-user QoS (4 GPUs,
    40 CPUs, 20 submitted jobs). The work array therefore uses **work stealing**: an atomic `mkdir` claim
    under `/share1/.../claims/<jobid>/`. Whatever number of tasks the QoS lets run, they take units in
    priority order. GRNBoost2 is one job (all 4 cell types), to save submit slots.
  - Build 473 finished in about 8 min. Cells, universe and splits are identical to the local smoke build.
    Trivial baselines are done for all 4 cell types x {CollecTRI, DoRothEA A-B} x {tf, target, random}, plus
    Pearson.
  - Work tasks 474_0 and 474_1 started at 15:09 on gnode046 (2080 Ti); 474_2-3 and 475 were pending
    (`QOSMaxCpuPerUserLimit`).
  - Training: about 5.4 s/epoch. Val AUPR peaks early (0.398 at epoch 10 for classical monocytes) and
    drifts down while the training loss keeps falling, i.e. it overfits the training TFs. Early stopping at
    epoch 110 is the pre-registered rule (best-val checkpoint restored). About 9.3 min per unit.
- 2026-10-01: LINGER re-run prepared.
  - `scripts/pbmc/25 linger-env` creates the conda env `linger` (LingerGRN==1.110, bedtools, pybedtools).
  - The driver is `src/benchmarks/pbmc_linger_run.py`; the job is `slurm/pbmc/pbmc_linger.sh`.
  - The gateway watcher `~/pbmc_linger_watch.sh` (log `~/logs/pbmc_linger_watch.log`) submits it
    automatically once the 20.8 GB `data_bulk.tar.gz` is complete and the env imports cleanly.

## 7. Local smoke test (2026-10-01, RTX 4060 laptop, `~/.cache/pbmc/root`)

The smoke-test numbers below come from short runs and **are not results**.

**Build: `26 --steps cells,processed,fm,splits --cell_types naive_b`, 35 s**
- Cells: 9,543 labelled, all pass QC. Per cell type: classical monocytes 1,848, naive CD4 T 1,373,
  naive B 282, mDC 232. These equal KEGNI's counts.
- Universe: 25,477 genes. All 10 eval TFs are present.
- Processed dir (naive B):
  - 939 regulators in the candidate graph
  - co-expression kNN 973,000 edges; TF-candidate graph 469,500 edges (the same count for the RNA-only
    version)
  - TSS for 18,908 genes; ATAC non-zero for 70.8% of genes
  - Geneformer matched 15,804 / 25,477 genes
- Labels:
  - CollecTRI: 31,022 edges / 903 TFs / 5,091 targets after removing 2,130 eval-TF edges.
    TF regime: train 21,309 / val 4,161 / test 5,552 positives.
  - DoRothEA A-B: 8,438 edges / 282 TFs.
  - All leak assertions pass. Val/test positives overlap train in 0 pairs. Val/test TFs (tf regime) and
    targets (target regime) are disjoint from train. No eval TF is a regulator in any part.

**MeVD-GRN `fm_h384`, CollecTRI / tf, 10 epochs**
- 8.7 s/epoch. val AUPR rose from 0.357 to 0.437.
- Internal per-TF AUROC 0.897; degree-matched AUROC 0.592.
- Cistrome naive B (3 datasets): mean AUROC 0.711, AUPR ratio 1.73.

**`fm_h384_rnaonly`, target regime, 5 epochs:** runs end to end.

**Trivial baselines (naive B, CollecTRI / tf)**

| Baseline | Cistrome AUROC | AUPR ratio | Internal per-TF AUROC |
|---|---|---|---|
| degree | 0.562 | 1.22 | **0.924** |
| gene-ID | 0.560 | 1.35 | 0.920 |
| abs Pearson | 0.622 | 1.38 | n/a |
| signed Pearson | 0.498 | 1.12 | n/a |

The internal per-TF metric is dominated by target hubness: degree-only gets 0.924 on it. **So the
internal test is not evidence of anything without the degree-matched column.** The Cistrome evaluation is
where degree-only is weak.

**`29` compile:** works. Scores are saved as float32 so the AP re-score is exact.

## 8. Runbook for Ada (post-upgrade layout; see docs/reference/ada.md top section)

```bash
# laptop -> Ada (work is uncommitted; same relative paths, no git)
rsync -aR src/benchmarks/pbmc_*.py scripts/2[5-9]_pbmc_* configs/pbmc/ slurm/pbmc_*.sh \
      docs/benchmarks/pbmc10k_linger.md vishakkashyap.k@ada-gw1:mevd_grn/
# gateway (ada-gw1), repo root ~/mevd_grn
bash scripts/pbmc/25_pbmc_download.sh data          # ~0.3 GB into /share1/$USER/mevd_grn/pbmc
bash scripts/pbmc/25_pbmc_download.sh fm            # Geneformer into ~/.cache/huggingface (home2 is visible on nodes)
GB2=1 bash slurm/pbmc/pbmc_submit_all.sh            # build -> work[0-3] (+ GRNBoost2): 6 submit slots
bash scripts/pbmc/25_pbmc_download.sh linger        # 20.8 GB LINGER data_bulk
bash scripts/pbmc/25_pbmc_download.sh linger-env    # conda env `linger`
sbatch slurm/pbmc/pbmc_linger.sh                    # LINGER re-run + export (or let ~/pbmc_linger_watch.sh do it)
# when results exist (gateway; reads /share1 directly)
python scripts/pbmc/29_pbmc_compile.py --root /share1/$USER/mevd_grn/pbmc   # -> <root>/summary/summary.{md,tsv}
# resubmitting the work array resumes: finished units are skipped
SKIP_BUILD=1 bash slurm/pbmc/pbmc_submit_all.sh
```

**Work grid** (`slurm/pbmc/pbmc_work.sh`; 220 units, priority order). Each line is one variant x the 4 cell
types x 5 seeds:
1. fm_h384 / tf (headline)
2. fm_h384_rnaonly / tf
3. the same two variants on the target regime, then on the random regime
4. base and base_rnaonly / tf
5. fm_h384_uniformneg / tf
6. fm_h384 and fm_h384_rnaonly on DoRothEA A-B / tf

At about 9 min per unit on 2 concurrent GPUs, tier 1 (40 units) takes about 3 h, and the full grid about
17 h.

**First completed units (fm_h384, CollecTRI / tf, seed 42, candidate space `expressed`). These are early,
single-seed numbers, not the headline.**
- Classical monocytes: Cistrome mean AUROC 0.7629, AUPR ratio 2.569, over 10 datasets. LINGER Table S7 on
  the same 10 datasets: 0.7111.
- Naive CD4 T: 0.7087 / 1.705 over 5 datasets. LINGER: 0.7071.
- Internal test: degree-matched AUROC 0.684 / 0.693, against degree-only 0.576 and gene-ID 0.591 on the
  same split.
- Comparability caveat: the candidate space differs from LINGER's own TG set. The `linger_tg` re-score
  arrives with the LINGER re-run.


## 9. Not done yet, and known deviations

- **SCENIC+ and scTFBridge** have not been re-run. Until they are, only their published numbers are
  quoted: SCENIC+ 0.5481 / 1.2905 (Table S7), and scTFBridge STAT1 0.693 / 2.221 (its paper). Both are
  labelled as published, not re-run.
- **The EpiAwareNet protocol** (its own PBMC file, DoRothEA, 80/20 edge split) is not implemented. Our
  `random` regime is the closest analogue, but it is not the same file or label set, so it is not directly
  comparable.
- ~~**The `linger_tg` candidate space** needs the LINGER re-run.~~ Done 2026-11-29 (§13): the LINGER re-run
  (job 106119) reproduces Table S7 (0.7089 vs 0.7143) and defines `linger_tg` (14,862 genes). MeVD-GRN on
  `linger_tg` exists only for local seed 42; the October Ada 5-seed score matrices are gone.
- **KnockTF and other supporting ground truths** (LINGER Table S8) are not built.

## 10. Interim results (2026-10-01 20:45 IST; job 474 at ~86/220 units)

**Status:** the headline grid (`fm_h384` and `fm_h384_rnaonly`, CollecTRI,
TF-disjoint, 4 cell types × 5 seeds) is complete. The candidate space here
is `expressed`, not LINGER's own target set: that set (`linger_tg`) comes
from the LINGER re-run, job 819, which is still queued.

**Treat these as provisional.** The published LINGER numbers were computed
on LINGER's own candidate genes, so the comparison becomes like-for-like
only after the `linger_tg` re-score. GRNBoost2 (job 475) hasn't run yet.

### Headline: MeVD-GRN fm_h384, CollecTRI labels, TF-disjoint, 5 seeds, LINGER's 19 datasets
- **AUROC 0.7343 ± 0.0046**, against LINGER's published 0.7143.
- **AUPR ratio 2.135**, against LINGER's published 2.2526. On this metric
  MeVD-GRN is lower.

### ATAC ablation (fm_h384_rnaonly)
- AUROC 0.7197 ± 0.0301, AUPR ratio 2.178.
- With ATAC, AUROC is +0.015 higher. That is within the RNA-only seed spread
  (std 0.030). AUPR ratio is slightly lower with ATAC.
- So far, then, ATAC's contribution is **not significant**. This matches the
  literature (see multiome_grn_benchmark_consensus.md §5).

### Trivial baselines
- All score AUROC 0.50–0.59: degree-only, gene-ID, and Pearson.
- MeVD-GRN's 0.734 is therefore well above what hub structure alone explains.

### Target-disjoint regime fails
- `fm_h384` AUROC 0.455; `fm_h384_rnaonly` 0.458. Both are below random.
- The model does not generalise to target genes it never saw as targets.
- A likely mechanism, not yet verified: the model learns per-gene
  "is a target" priors, so unseen targets get ranked low. This needs
  investigation before any claim about target-level generalisation.

### Random-split regime
- `fm_h384` scored 0.649 on 1 seed and 15 datasets so far. It is still
  running.

### Full auto-generated summary (scripts/pbmc/29)

Mean over LINGER Table S7's 19 datasets; mean +- std over seeds.

| space | method | source | regime | AUROC | AUPR ratio | datasets | seeds |
|---|---|---|---|---|---|---|---|
| expressed | fm_h384 | collectri | tf | 0.7343 +- 0.0046 | 2.135 | 19 | 5 |
| expressed | fm_h384_rnaonly | collectri | tf | 0.7197 +- 0.0301 | 2.178 | 19 | 5 |
| expressed | fm_h384 | collectri | random | 0.6487 +- 0.0000 | 1.984 | 15 | 1 |
| expressed | geneid | collectri | random | 0.5851 +- 0.0000 | 1.576 | 19 | 1 |
| expressed | pearson | unsupervised | none | 0.5839 +- 0.0000 | 1.392 | 19 | 1 |
| expressed | degree | collectri | random | 0.5816 +- 0.0000 | 1.405 | 19 | 1 |
| expressed | degree | collectri | tf | 0.5791 +- 0.0000 | 1.386 | 19 | 1 |
| expressed | geneid | collectri | tf | 0.5782 +- 0.0000 | 1.541 | 19 | 1 |
| expressed | degree | dorothea_ab | random | 0.5750 +- 0.0000 | 1.443 | 19 | 1 |
| expressed | degree | dorothea_ab | tf | 0.5749 +- 0.0000 | 1.440 | 19 | 1 |
| expressed | geneid | dorothea_ab | random | 0.5746 +- 0.0000 | 1.527 | 19 | 1 |
| expressed | geneid | dorothea_ab | tf | 0.5702 +- 0.0000 | 1.514 | 19 | 1 |
| expressed | degree | collectri | target | 0.5677 +- 0.0000 | 1.357 | 19 | 1 |
| expressed | degree | dorothea_ab | target | 0.5628 +- 0.0000 | 1.379 | 19 | 1 |
| expressed | pearson_signed | unsupervised | none | 0.5116 +- 0.0000 | 1.299 | 19 | 1 |
| expressed | geneid | dorothea_ab | target | 0.5026 +- 0.0000 | 1.166 | 19 | 1 |
| expressed | geneid | collectri | target | 0.5007 +- 0.0000 | 1.184 | 19 | 1 |
| expressed | fm_h384_rnaonly | collectri | target | 0.4575 +- 0.0501 | 1.263 | 19 | 5 |
| expressed | fm_h384 | collectri | target | 0.4546 +- 0.0332 | 1.233 | 19 | 5 |

Published (LINGER Table S7, its own candidate genes):
- LINGER: AUROC 0.7143, AUPR ratio 2.2526
- SCENIC+: AUROC 0.5481, AUPR ratio 1.2905
- PCC: AUROC 0.5408, AUPR ratio 1.2287
- GENIE3: AUROC 0.5387, AUPR ratio 1.1686
- PIDC: AUROC 0.5292, AUPR ratio 1.1717

## 11. Full-grid results (2026-10-02 04:00 IST; job 474 finished all 220 units)

**What finished and what didn't:**
- **Still `expressed`-space only.** The LINGER re-run (job 819) was
  OOM-killed at 30 GB. It was resubmitted as **2399** with `--mem=120000M`,
  which is close to the per-user QoS cap of 125 GB. That is why BEAR-GRN's
  work array (2400 → 2401) now waits for it.
- **GRNBoost2 (475)** had scored only 1 of 19 datasets at compile time.

**Headline (unchanged from §10):** fm_h384, CollecTRI, TF-disjoint, 5 seeds
gives **AUROC 0.7343 ± 0.0046** and AUPR ratio 2.135. LINGER published AUROC
0.7143 and AUPR ratio 2.2526.

**New findings from the full grid:**
- **ATAC matters much more without Geneformer.**
  - The base model (no FM) scores 0.6701 ± 0.0083, and only 0.5438 ± 0.0111
    as RNA-only: ATAC adds **+0.126 AUROC**.
  - With FM, ATAC adds only +0.015, within noise. The FM gene embeddings seem
    to carry much of what ATAC provides.
  - So the dual-modality claim holds for the base model, and is redundant
    with Geneformer.
- **Degree-matched training negatives are essential.** With uniform
  negatives (`fm_h384_uniformneg`) the score drops to 0.5973 ± 0.0136 from
  0.7343.
- **CollecTRI labels beat DoRothEA A–B:** 0.7343 vs 0.6578 ± 0.0175. Without
  ATAC, DoRothEA gives 0.6597.
- **The random edge split scores lower than the TF-disjoint split:**
  0.6686 ± 0.0147.
- **The target-disjoint split still fails** (0.455 / 0.458). This is open.
- **Trivial baselines all score 0.50–0.59,** so MeVD-GRN's signal is well
  beyond hub structure.

### Auto-generated summary (scripts/pbmc/29)

Mean over LINGER Table S7's 19 datasets; mean +- std over seeds.

| space | method | source | regime | AUROC | AUPR ratio | datasets | seeds |
|---|---|---|---|---|---|---|---|
| expressed | fm_h384 | collectri | tf | 0.7343 +- 0.0046 | 2.135 | 19 | 5 |
| expressed | fm_h384_rnaonly | collectri | tf | 0.7197 +- 0.0301 | 2.178 | 19 | 5 |
| expressed | base | collectri | tf | 0.6701 +- 0.0083 | 1.722 | 19 | 5 |
| expressed | fm_h384 | collectri | random | 0.6686 +- 0.0147 | 1.987 | 19 | 5 |
| expressed | fm_h384_rnaonly | dorothea_ab | tf | 0.6597 +- 0.0294 | 1.914 | 19 | 5 |
| expressed | fm_h384 | dorothea_ab | tf | 0.6578 +- 0.0175 | 1.933 | 19 | 5 |
| expressed | fm_h384_rnaonly | collectri | random | 0.6207 +- 0.0210 | 1.871 | 19 | 5 |
| expressed | fm_h384_uniformneg | collectri | tf | 0.5973 +- 0.0136 | 1.698 | 19 | 5 |
| expressed | geneid | collectri | random | 0.5851 +- 0.0000 | 1.576 | 19 | 1 |
| expressed | pearson | unsupervised | none | 0.5839 +- 0.0000 | 1.392 | 19 | 1 |
| expressed | degree | collectri | random | 0.5816 +- 0.0000 | 1.405 | 19 | 1 |
| expressed | degree | collectri | tf | 0.5791 +- 0.0000 | 1.386 | 19 | 1 |
| expressed | geneid | collectri | tf | 0.5782 +- 0.0000 | 1.541 | 19 | 1 |
| expressed | degree | dorothea_ab | random | 0.5750 +- 0.0000 | 1.443 | 19 | 1 |
| expressed | degree | dorothea_ab | tf | 0.5749 +- 0.0000 | 1.440 | 19 | 1 |
| expressed | geneid | dorothea_ab | random | 0.5746 +- 0.0000 | 1.527 | 19 | 1 |
| expressed | geneid | dorothea_ab | tf | 0.5702 +- 0.0000 | 1.514 | 19 | 1 |
| expressed | degree | collectri | target | 0.5677 +- 0.0000 | 1.357 | 19 | 1 |
| expressed | degree | dorothea_ab | target | 0.5628 +- 0.0000 | 1.379 | 19 | 1 |
| expressed | grnboost2 | unsupervised | none | 0.5508 +- 0.0000 | 1.113 | 1 | 1 |
| expressed | base_rnaonly | collectri | tf | 0.5438 +- 0.0111 | 1.337 | 19 | 5 |
| expressed | pearson_signed | unsupervised | none | 0.5116 +- 0.0000 | 1.299 | 19 | 1 |
| expressed | geneid | dorothea_ab | target | 0.5026 +- 0.0000 | 1.166 | 19 | 1 |
| expressed | geneid | collectri | target | 0.5007 +- 0.0000 | 1.184 | 19 | 1 |
| expressed | fm_h384_rnaonly | collectri | target | 0.4575 +- 0.0501 | 1.263 | 19 | 5 |
| expressed | fm_h384 | collectri | target | 0.4546 +- 0.0332 | 1.233 | 19 | 5 |

Published (LINGER Table S7, its own candidate genes):
- LINGER: AUROC 0.7143, AUPR ratio 2.2526
- SCENIC+: AUROC 0.5481, AUPR ratio 1.2905
- PCC: AUROC 0.5408, AUPR ratio 1.2287
- GENIE3: AUROC 0.5387, AUPR ratio 1.1686
- PIDC: AUROC 0.5292, AUPR ratio 1.1717


## 12. Why the target-disjoint regime fails, and what the Cistrome metric measures (2026-10-08, local RTX 4060 / CPU)

Ada is locked, so this is a local study. Scratch scripts are in `~/.cache/local_runs/scripts/`
(`pbmc_target_diag.py`, `pbmc_gene_prior.py`, `pbmc_expr_baselines.py`) and outputs in
`~/.cache/local_runs/pbmc_diag/`. Classical monocytes, naive CD4 T and mDC processed dirs were rebuilt
locally with `scripts/pbmc/26 --steps processed` (naive B from the 2026-10-01 smoke build). The
cell-type-invariant Geneformer matrix was copied after checking that `gene_index.json` is identical.

### 12.1 Trivial per-gene rankers beat both MeVD-GRN and LINGER on this metric (`expressed` space)

Each ranker gives **every TF the same ranking** of genes, by one feature of the cell type. Scored with
`pbmc_eval.evaluate_chip` over LINGER's 19 datasets, `expressed` space (25,477 genes):

| Ranker (TF-agnostic) | AUROC | AUPR ratio |
|---|---|---|
| ATAC RP gene activity (`atac_features_aligned[:,0]`) | **0.8141** | **3.680** |
| rank(RNA mean) + rank(ATAC activity) | 0.8064 | 3.459 |
| RNA detection rate | 0.7411 | 2.667 |
| RNA mean | 0.7402 | 2.644 |
| has a Geneformer token (0/1) | 0.6955 | 1.633 |
| max-RP openness | 0.6914 | 1.594 |
| *MeVD-GRN fm_h384, tf regime, 5 seeds (§11)* | *0.7343* | *2.135* |
| *LINGER, published (own candidate genes)* | *0.7143* | *2.2526* |

- ATAC gene activity alone ranks 0.75-0.86 per TF (STAT1 0.827, IRF1 0.795, CTCF 0.816, RUNX1 0.779,
  SPI1 0.750, ETS1 0.864, REST 0.791, MYC 0.850, IRF4 0.823).
- The reason is structural:
  - The ground truth is a Cistrome BETA regulatory-potential score of the ChIP peaks (10 kb decay), top
    1000 genes.
  - Our ATAC feature is a regulatory-potential score of the ATAC peaks (10 kb decay).
  - Most TF ChIP peaks sit in open chromatin, so a gene with many nearby open peaks scores high under both,
    whichever TF it is.
- **Consequence for the headline.**
  - In the `expressed` space, the LINGER-protocol AUROC mostly measures a per-target accessibility and
    expression prior.
  - MeVD-GRN's 0.734 is below a TF-agnostic ATAC ranker on the same genes. So the pre-registered win
    criterion ("exceeds the degree-only and gene-ID baselines") was too weak. Degree, gene-ID and Pearson
    do not encode accessibility.
  - "MeVD-GRN beats LINGER" cannot be claimed on this space.
  - The `linger_tg` space (genes with a LINGER cis link, so mostly accessible genes) should shrink this
    prior. Every ranker must be re-scored there once the LINGER re-run exists.
  - Proxy spaces (`pbmc_restricted_space.py`). Positives are the top-1000 genes inside the space, as
    in LINGER's code. Values are AUROC / AUPR ratio over the 19 datasets:

    | Candidate space (per cell type) | genes (CM / CD4 / B / mDC) | ATAC activity | RNA mean |
    |---|---|---|---|
    | `expressed` (all) | 25,477 | 0.8141 / 3.680 | 0.7402 / 2.644 |
    | proximal peak (max RP > 0.1) | 17,574 | 0.7333 / 2.568 | 0.6679 / 1.969 |
    | detected in ≥5% of cells | 7,886 / 7,099 / 6,679 / 9,922 | 0.6693 / 1.956 | 0.5748 / 1.406 |
    | detected ≥5% and proximal | 7,457 / 6,786 / 6,346 / 9,318 | 0.6534 / 1.871 | 0.5692 / 1.412 |
    | detected in ≥20% of cells | 3,382 / 2,066 / 1,938 / 5,233 | 0.6304 / 1.738 | 0.5627 / 1.300 |

    The accessibility prior shrinks when lowly detected genes are removed, but stays well above chance
    (0.63-0.73). MeVD-GRN must be compared with it inside the *same* space (§12.4).
  - Any future claim needs a TF-specificity control: the method's row against the TF-agnostic mean row,
    or AUROC within accessibility strata (§12.4).

### 12.2 Diagnosis of the target-disjoint failure

Gene groups come from the `target` split: **train targets** (3,564), **held-out targets** (val+test,
1,527), and **never-labelled** genes (20,386, a target of no kept CollecTRI edge). Columns give the mean
over the cell type's datasets. "pct" is the mean score percentile of the group within each TF's row.

| Model (smoke-length; see caveat) | Cistrome AUROC | AUROC within train / held-out / never | pct train / held-out / never | pct genes without / with a Geneformer token | Spearman(score, RNA mean) |
|---|---|---|---|---|---|
| fm_h384, `target`, classical monocytes, 2 epochs (CPU) | 0.430 | 0.598 / 0.606 / **0.383** | 0.406 / 0.402 / **0.524** | **0.691** / 0.383 | **-0.181** |
| fm_h384_rnaonly, `target`, naive B, 5 epochs | 0.433 | 0.464 / 0.477 / 0.425 | 0.477 / 0.487 / 0.505 | 0.559 / 0.464 | -0.479 |
| fm_h384, `tf`, naive B, 10 epochs (contrast) | 0.711 | 0.501 / 0.494 / 0.762 | 0.807 / 0.813 / 0.423 | 0.191 / 0.689 | +0.407 |

Cistrome positive rates per group (classical monocytes): train targets 7.5%, held-out targets 6.6%,
never-labelled 2.7%, no Geneformer token 0.1%.

1. **Held-out targets are not scored low.**
   - Their score percentile equals the train targets' (0.402 vs 0.406).
   - Within the held-out targets, AUROC is as good as within the train targets (0.606 vs 0.598).
   - So the model does not fail on unseen labelled targets.
2. **The failure is the never-labelled genes.** In the `target` regime they are never shown to the model,
   not even as negatives (`allowed["train"]` = train targets only). They end up ranked *above* the
   labelled genes (pct 0.524), although they are 2.7x less often ChIP targets.
   - Genes without a Geneformer token are the worst case. Their positive rate is 0.1%, but they are
     ranked highest (pct 0.69): their all-zero FM vector is out of distribution and is extrapolated
     upwards.
   - The score correlates negatively with expression.
   - So in the `target` regime the model learns an **inverted per-gene prior** for genes outside its
     training support. Because the metric is dominated by a per-gene prior (§12.1), the AUROC falls below
     0.5.
3. **The `tf` regime gets its AUROC from the same per-gene axis, with the right sign.**
   - Its 20% uniform negatives cover all 25,477 genes, so never-labelled, untokenised and unexpressed genes
     are learned as negatives (pct 0.42 and 0.19).
   - Within the CollecTRI-labelled targets this smoke model is at chance (0.50).
4. **Verdict:** a per-target prior, and an artifact of where negatives are sampled.
   - It is not a feature or graph difference for unseen targets: the graphs are label-free and identical
     across regimes.
   - It is an evaluation artifact only in the sense that the metric rewards a per-gene prior.

**Mechanism check with a gene-only prior** (`pbmc_gene_prior.py`, classical monocytes). A model that sees
**only the target gene's features** is fitted on each regime's training pairs (train positives + 5x
negatives from the regime's train pool) and scored on the 10 classical-monocyte Cistrome datasets:

| Regime the prior is fitted on | train-side target genes seen | logistic, expr+ATAC | logistic, expr+ATAC+FM | boosted trees, expr+ATAC | boosted trees, expr+ATAC+FM |
|---|---|---|---|---|---|
| `tf` | 17,904 | 0.784 | 0.793 | 0.774 | 0.772 |
| `random` | 18,042 | 0.777 | 0.795 | 0.776 | 0.780 |
| `target` | 3,564 | 0.721 | **0.460** | 0.602 | 0.643 |
| `target_all` (A8) | 13,004 | 0.783 | 0.799 | 0.784 | 0.784 |

(FM = 16 principal components of the Geneformer matrix + a has-token flag. Degree-only: 0.595 / 0.583 /
0.583 / 0.597 for tf / target / target_all / random.)

The same TF-blind prior reaches 0.77-0.80 under every regime except `target`, where it degrades or
inverts. With A8's whole-universe partition it recovers, although the positives are identical to
`target`'s.

**The same gene-only prior on all 19 datasets** (`pbmc_gene_prior_19.py`). It is a logistic regression
on the target gene's own features, one per cell type. It gives every TF the same ranking and uses
the same CollecTRI training pairs as MeVD-GRN:

| Regime the prior is fitted on | expr+ATAC: AUROC / AUPR ratio | expr+ATAC+FM: AUROC / AUPR ratio |
|---|---|---|
| `tf` | 0.7476 / 2.237 | **0.7610 / 2.495** |
| `target` | 0.6874 / 1.812 | **0.4091 / 0.971** |
| `target_all` (A8) | 0.7537 / 2.291 | 0.7704 / 2.601 |
| *MeVD-GRN fm_h384, `tf`, 5 seeds (§11)* | | *0.7343 / 2.135* |
| *MeVD-GRN fm_h384, `target`, 5 seeds (§11)* | | *0.4546 / 1.233* |

- **The TF-blind prior reproduces MeVD-GRN's target-regime failure** (0.409 vs 0.455). With the A8
  partition the failure goes away (0.770). The mechanism is a per-target prior that inverts under
  `target`'s negative design, especially through the Geneformer features.
- **The TF-blind prior fitted in the `tf` regime beats the MeVD-GRN headline** (0.761 / 2.495 vs
  0.734 / 2.135), and also LINGER's published 0.714 / 2.253. This prior uses no TF information at all.
  So on this metric and candidate space, MeVD-GRN's Cistrome AUROC can be explained without any
  TF-specific signal. §12.4 tests whether MeVD-GRN has TF-specific signal on top.

**Caveat:** the MeVD-GRN rows above come from 2-10-epoch models (the only locally available target-regime
scores; Ada runs ran ~110+ epochs). Trained-model confirmation is queued (§12.3).

### 12.3 Trained-model diagnosis and the `target_all` fix (A8; 2026-10-09, local RTX 4060, seed 42)

Models: `fm_h384`, CollecTRI, one seed (42), early stopping as pre-registered, all four cell types for
`tf` and `target_all`, classical monocytes only for `target`. All runs passed the zero-leak guard
(`leak_status.zero_leak = true` in every `metrics.json`). Mean over LINGER's 19 datasets (10 for the
monocyte-only `target` row), `expressed` space:

| Regime | datasets | Cistrome AUROC | AUPR ratio | classical monocytes only: AUROC / AUPR ratio |
|---|---|---|---|---|
| `tf` (headline regime; local rebuild, 1 seed) | 19 | 0.6904 | 2.049 | 0.6944 / 2.401 |
| `target` (existing regime) | 10 (CM only) | 0.4092 | 1.019 | 0.4092 / 1.019 |
| **`target_all` (A8)** | 19 | **0.7449** | **2.278** | **0.7703 / 2.713** |

- **The failure reproduces in a trained model and is fixed by A8.** Same positives, same graphs, same
  features; only the set of target genes allowed as negatives differs. AUROC goes 0.409 -> 0.770 on classical
  monocytes. A8 is also above the local `tf` run (0.690 -> 0.745), but that is one seed and a different split.
- **Group diagnosis of the trained models** (classical monocytes, groups from the `target` split;
  `pbmc_target_diag.py`; "pct" = mean within-row score percentile):

  | Model | AUROC | AUROC within train / held-out / never-labelled targets | pct train / held-out / never | pct genes without / with a Geneformer token | Spearman(score, RNA mean) |
  |---|---|---|---|---|---|
  | `target` | 0.409 | 0.578 / 0.568 / **0.355** | 0.372 / 0.396 / **0.530** | **0.733** / 0.358 | **-0.316** |
  | `target_all` | 0.770 | 0.626 / 0.646 / 0.795 | 0.787 / 0.771 / 0.429 | 0.191 / 0.689 | +0.422 |
  | `tf` | 0.694 | 0.603 / 0.608 / 0.685 | 0.712 / 0.704 / 0.448 | 0.349 / 0.593 | +0.257 |

  This is the same pattern as the 2-5-epoch smoke models of §12.2. Held-out targets score like train targets
  (0.396 vs 0.372 percentile) and rank within themselves as well as train targets do (0.568 vs 0.578). The
  never-labelled genes, which `target` never shows the model, are ranked highest (0.530), and genes with no
  Geneformer token most of all (0.733), although only 0.1% of them are ChIP targets. Under `target_all` and
  `tf` the sign is correct.
- **Verdict (unchanged from §12.2, now confirmed on trained models):** a per-target prior, produced by the
  `target` regime's negative design. It is not a feature or graph difference for unseen targets and not a
  property of unseen targets themselves. Because the Cistrome metric rewards a per-gene prior (§12.1), the
  inverted prior drives AUROC below 0.5.
- **Amendment status.** `target_all` is a supplementary regime. The headline protocol (`tf`, pre-registered
  s4) is unchanged, and `target` stays in the grid as the documented failure. Seeds 43-44 of `target_all` were
  queued but the first attempts hit CUDA OOM while BEAR jobs shared the GPU (2026-10-09 19:48-19:52,
  classical monocytes / naive CD4 T / naive B, seed 43). A retry pass with a 5.5 GB gate is appended to the
  local queue; if it completes, add the seeds here. Everything in §12.3-12.4 is seed 42 only.

**Reproduction caveat (open).** The local `tf` run scores below the Ada 5-seed headline of §11
(AUROC 0.690 vs 0.7343 +- 0.0046; classical monocytes 0.694 vs 0.763 for Ada's first seed-42 unit in §8).
Both are `fm_h384`, CollecTRI, `tf`, seed 42. The difference is far larger than the Ada seed std. I have not
found the cause. Candidates, none tested: the processed dirs were rebuilt locally (the SVD in
`coexpression_signatures` has no fixed start vector, so signatures and the co-expression and candidate graphs
differ slightly from Ada's); a different torch/CUDA build; one seed. Until it is resolved, the absolute
local numbers in §12 should not be mixed with §11's, and §11's headline is not confirmed by a local rerun.
All within-§12 comparisons use the same local build.

### 12.4 TF-specificity of MeVD-GRN's Cistrome signal (local seed-42 models; `pbmc_tf_specificity.py`)

For each Cistrome dataset: `own` = AUROC of the dataset TF's own row (the reported metric); `swap` = mean
AUROC of the *other* evaluation TFs' rows against this dataset's labels; `mean row` = the TF-agnostic mean of
all evaluation-TF rows; `resid` = own row minus mean row (z-scored); `in-ATAC strata` = own row's AUROC within
20 ATAC-activity quantile strata. 19 datasets, `expressed` space, except `target`, which is monocytes only.

| Model | own | swap | mean row | resid | within ATAC strata | TF-agnostic ATAC ranker |
|---|---|---|---|---|---|---|
| `tf`, 4 cell types | 0.6904 | 0.6849 | 0.7142 | 0.4450 | 0.5993 | 0.8141 |
| `target_all`, 4 cell types | 0.7449 | 0.7443 | 0.7444 | 0.5453 | 0.6989 | 0.8141 |
| `target`, monocytes | 0.4092 | 0.4009 | 0.3878 | 0.4997 | 0.4639 | 0.7912 |

Restricted candidate spaces (own row vs the TF-agnostic ATAC ranker in the same space):

| Model | proximal-peak space: own / ATAC | detected-in-5%-of-cells space: own / ATAC |
|---|---|---|
| `tf` | 0.5928 / 0.7333 | 0.5932 / 0.6693 |
| `target_all` | 0.6461 / 0.7333 | 0.6428 / 0.6693 |

- **A dataset's own TF row is no better than another TF's row for that dataset** (own 0.6904 vs swap 0.6849
  for `tf`; 0.7449 vs 0.7443 for `target_all`). The model's Cistrome AUROC is therefore almost entirely a
  TF-agnostic per-gene ranking: what is shared across the evaluation TFs, i.e. accessibility/expression/hub
  structure. The TF-specific part is about zero. For `tf`, the residual of the own row against the mean row is
  *below* chance (0.445).
- **The model is below the trivial TF-agnostic ATAC-activity ranker everywhere** (0.690 / 0.745 vs 0.814),
  and also in the restricted spaces (0.59-0.65 vs 0.67-0.73).
- Consequence for the headline: "MeVD-GRN beats LINGER on the Cistrome AUROC" is not supported by a
  TF-specific signal, and the pre-registered win criterion (beat degree-only and gene-ID baselines) was too
  weak (see §12.1). The same analysis must be applied to LINGER's own score matrix, which needs the LINGER
  re-run. If LINGER's rows are also TF-agnostic, the metric does not measure regulation for either method.
  **Done in §13.3: they are** (own 0.7089 vs swap 0.7050 in `linger_tg`).
- Scope: seed 42, local build, `tf` and `target_all` models for 4 cell types. Not a replacement for the Ada
  5-seed results.

## 13. LINGER re-run on the benchmark's cells, and the like-for-like comparison (2026-11-29, Ada job 106119)

### Run
- `LingerGRN==1.110` on the same cells and features as MeVD-GRN: 9,543 labelled cells, 25,485 genes,
  143,885 peaks. Uses LINGER's general GRN (`data_bulk`) and builds cell-type-specific networks for the 4 cell
  types. Code: `slurm/pbmc/pbmc_linger.sh`; export in `src/benchmarks/pbmc_linger_run.py`.
- `LL_net.TF_RE_LINGER_chr` is patched (`ii=ii+1` → `ii=times`, unset loop variable), as in the BEAR-GRN
  re-run. The patch goes into a copy of the package placed first on `PYTHONPATH`, and the job aborts if the
  buggy line is still present.
- Earlier attempts:
  - job 819: out of memory at 30 GB;
  - job 2399: `psutil` missing;
  - job 74378: held in the queue.
- Job 106119: completed in 2 h 11 min on gnode077, with 40 CPUs, 1 GPU and 120 GB requested (peak RSS 108 GiB).
- Output: 14,862 target genes × 451 TFs per cell type. The same 14,862 TGs appear in all 4 cell types, and
  they define the `linger_tg` space.
- In the `expressed` space, genes outside LINGER's TG set get the lowest score (row minimum − 1).

### 13.1 Reproduction of Table S7

| LINGER | candidate space | AUROC (19) | AUPR ratio (19) |
|---|---|---|---|
| Published, Table S7 | its own TGs | 0.7143 | 2.2526 |
| **Re-run** | `linger_tg` (14,862 genes) | **0.7089** | **2.133** |
| Re-run | `expressed` (25,477 genes) | 0.7919 | 3.249 |

- **Close reproduction:** −0.005 AUROC and −0.12 AUPR ratio against the published means.
- Per dataset: mean |difference| 0.039, Pearson r = 0.66 (p = 0.002) over the 19 datasets. The largest
  difference is RUNX1/81223 (0.485 vs 0.599), which is also the published table's weakest dataset.
- Per cell type, re-run vs published:
  - classical monocytes: 0.7007 vs 0.7111;
  - naive CD4 T: 0.7391 vs 0.7071;
  - naive B: 0.6831 vs 0.7220;
  - mDC: 0.7168 vs 0.7583.
- This is a single run with no seed control, so per-dataset differences of a few hundredths are expected.
- LINGER scores higher in `expressed` because genes outside its TG set, mostly genes without nearby accessible
  peaks, are ranked last. Membership in the TG set is therefore itself an accessibility prior (§12.1).

### 13.2 Like-for-like comparison (same cells, same candidate spaces)

| Method | `expressed` AUROC / AUPR ratio | `linger_tg` AUROC / AUPR ratio |
|---|---|---|
| **LINGER, re-run** | **0.7919 / 3.249** | **0.7089 / 2.133** |
| MeVD-GRN fm_h384, `tf`, Ada 5 seeds (§11) | 0.7343 / 2.135 | not available (see below) |
| MeVD-GRN fm_h384, `tf`, local seed 42 | 0.6904 / 2.049 | 0.5728 / 1.370 |
| MeVD-GRN fm_h384, `target_all`, local seed 42 | 0.7449 / 2.278 | 0.5877 / 1.432 |
| *ATAC RP gene activity (TF-agnostic)* | *0.8141 / 3.679* | *0.7284 / 2.522* |
| *RNA mean (TF-agnostic)* | *0.7401* | *0.6484* |
| *RNA detection rate (TF-agnostic)* | *0.7408* | *0.6493* |
| LINGER, published (Table S7) | — | 0.7143 / 2.2526 |
| SCENIC+, published (Table S7) | — | 0.5481 / 1.2905 |

- **LINGER is ahead of MeVD-GRN in both spaces.**
  - In `linger_tg` the gap is +0.12 over MeVD-GRN's best (`target_all`, 0.588).
  - In `expressed` it is +0.047 over `target_all` and +0.058 over the Ada 5-seed `tf` mean.
- **The §10 comparison is withdrawn.** §10's "MeVD-GRN 0.734 vs LINGER 0.714" compared different candidate
  spaces. On the same cells and spaces, LINGER wins.
- **Ada 5-seed scores on `linger_tg` cannot be computed.** The October Ada score matrices are no longer on
  /share1; only the summary TSVs survive. Rescoring `linger_tg` over 5 seeds would need retraining.
  - In `expressed`, local seed 42 (`tf`) is 0.044 below the Ada 5-seed mean.
  - Even shifted up by that amount, MeVD-GRN in `linger_tg` (about 0.62) stays far below LINGER (0.709).
  - The gap is about 25 times the Ada seed std (0.005).
- **Neither method beats the TF-agnostic ATAC-activity ranker.**
  - LINGER is 0.022 below it in `expressed` and 0.020 below in `linger_tg`.
  - The ATAC ranker beats the re-run on 13 of 19 datasets, and the published Table S7 LINGER on 10 of 19.
- **In `linger_tg`, MeVD-GRN is also below the RNA-mean ranker** (0.573-0.588 vs 0.648).

### 13.3 TF-specificity of LINGER's scores (the open question of §12.4)
Columns are as in §12.4. Positives are the Cistrome top-1000 genes inside the space, as in LINGER's code.

| Space | Model | own | swap | mean row | resid | within ATAC strata |
|---|---|---|---|---|---|---|
| `expressed` | LINGER | 0.7919 | 0.7898 | 0.7900 | 0.4070 | 0.7356 |
| `expressed` | MeVD-GRN `tf` | 0.6904 | 0.6849 | 0.7142 | 0.4450 | 0.5993 |
| `expressed` | MeVD-GRN `target_all` | 0.7449 | 0.7443 | 0.7444 | 0.5453 | 0.6989 |
| `linger_tg` | LINGER | 0.7089 | 0.7050 | 0.7055 | 0.5284 | 0.5931 |
| `linger_tg` | MeVD-GRN `tf` | 0.5728 | 0.5585 | 0.5693 | 0.4963 | 0.5588 |
| `linger_tg` | MeVD-GRN `target_all` | 0.5877 | 0.5868 | 0.5870 | 0.5378 | 0.5717 |

- **LINGER's rows are also TF-agnostic.**
  - Another evaluation TF's row scores a dataset almost as well as the dataset's own TF: 0.7050 vs 0.7089 in
    `linger_tg`, 0.7898 vs 0.7919 in `expressed`.
  - The TF-agnostic mean row matches the own row.
  - The TF-specific residual is near chance (0.528 in `linger_tg`) or below it (0.407 in `expressed`).
- **LINGER's lead over MeVD-GRN comes from the shared per-gene ranking, not from TF specificity.**
  - In `linger_tg`, LINGER's residual (0.528) is no higher than MeVD-GRN `target_all`'s (0.538).
  - Within ATAC strata LINGER keeps more: 0.593 vs 0.572 in `linger_tg`, and 0.736 vs 0.699 in `expressed`,
    where the second figure includes TG-set membership. So LINGER's shared ranking carries some per-gene
    information beyond ATAC activity.
- **Answer to §12.4.** The LINGER-protocol Cistrome AUROC does not measure TF-specific regulation for either
  method.
  - It ranks methods by how well a largely TF-agnostic per-gene score tracks ChIP regulatory potential.
  - ATAC gene activity alone does this better than both methods.
  - Other published PBMC numbers on this metric (KEGNI 0.699, scTFBridge) have not been tested here. They use
    the same metric, so the same caveat applies until an own-vs-swap control is run on them.

### 13.4 Consequences
- **PBMC Cistrome AUROC cannot carry a MeVD-GRN claim.** LINGER is better on it, and the metric is
  TF-agnostic for both methods.
- **If reported, report the controls with it:** the TF-agnostic ATAC ranker, the own-vs-swap comparison, and
  the residual. Then it becomes evidence on what the metric measures, not a method ranking.
- **A 5-seed MeVD-GRN `linger_tg` number** would need Ada retraining of fm_h384 `tf` (4 cell types × 5 seeds).
  A 0.12 gap would not close.

### Files
- `scripts/pbmc/30_pbmc_tf_specificity.py`: own / swap / mean row / residual / ATAC strata and the TF-agnostic
  rankers, in both spaces.
- `docs/results/pbmc/tf_specificity.csv`: per dataset, LINGER and both local MeVD-GRN models.
- `docs/results/pbmc/compile_summary.md`, `compile_per_dataset.tsv`: `scripts/pbmc/29` on the local root.
  - Its `target_all` row says "2 seeds", but it mixes seed 42 (4 cell types) with seed 43 (one cell type).
    Use the seed-42 numbers above.
- LINGER outputs:
  - Ada: `/share1/vishakkashyap.k/mevd_grn/pbmc/linger/` and `results/<ct>/unsupervised/none/linger/`;
  - local copy: `~/.cache/pbmc/root`.
