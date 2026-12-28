# Deviations from the BEAR-GRN paper setup

Every place where this reproduction differs from what the paper and the authors' repository describe, why, and what it
did to the numbers. The authors' inference scripts are otherwise run as published
(`run_method.sh` patches them with `sed` and asserts each substitution happened, so a changed upstream script fails
loudly instead of running on the wrong genome).

Summary of effect on the scores is in [README.md](README.md). "Forced" means the faithful option was not available.

## 1. Applied to every method

| change | reason | effect |
|---|---|---|
| Delete `setwd()`, `renv::`, `View()`, `install_github`, `BiocManager::install` lines | authors' HPC paths and interactive or install calls | none |
| Cap worker counts to the job's CPUs | the scripts assume a large node | none on results; trades wall time for memory |
| No downloads at run time | the cluster's outbound link is about 10 KB/s; compute nodes cannot reach the internet. Inputs and annotation come from files staged beforehand | see GRaNIE and the annotation notes below |
| UCSC `chromInfo` served from a local mirror (`offline_Rprofile.R`) | Signac's preamble downloads it | none |
| Seurat v3 assay objects for TRIPOD and DIRECT-NET | both read `slot(assay, "counts")`, which Seurat 5's default assay lacks | none |
| Networks stored gzipped | 50 GB home quota | none (the scorer reads `.gz`) |

For the five mouse datasets the K562 script's human identifiers are swapped for their mm10 equivalents. This is what
the authors did in their own per-dataset copies of the scripts.

## 2. GRaNIE (forced; the largest source of top-10k differences)

- **Binding-site scan.** The authors used GRaNIE's prebuilt PWMScan genome-wide scan of HOCOMOCO v12. That download is
  offline (404). Substitute: a `motifmatchr` scan of the union of each genome's dataset peaks with the same
  H12INVIVO motif collection (`build_refs.sh`). GRaNIE only uses sites inside peaks, so restricting the scan to peaks
  loses nothing.
- **Cutoff is a calibration, not the authors' value.** Their PWMScan cutoff is unknown. On K562, against the released
  network (818,216 edges, ChIP AUPRC 0.368): p < 1e-5 gave 654k edges and AUPRC 0.360; p < 2e-5 gave 871k edges and
  0.367. p < 2e-5 is used for both genomes. Mouse was only checked against released edge counts (301k E7.5_rep2 and
  582k Naive_mESC, against 195k and 537k at p < 1e-5), not calibrated on AUPRC.
- **TF naming.** Released human GRaNIE networks name TFs by HOCOMOCO mnemonic (for example `ZN148`, `LRRF1`); released
  mouse networks use gene symbols. The translation table follows that (343 of 343 K562 names equal the motif-ID
  prefixes). An earlier attempt with gene symbols for human could not match the ground truth and gave top-10k
  precision of 0.36–0.48 on Macrophage where the paper has 0.03–0.07.
- **Annotation.** GRaNIE fetches the newest EnsDb from AnnotationHub at run time. Replaced by an EnsDb built from the
  Ensembl GTF (human release 113, mouse GRCm38.102) and chromosome sizes from BSgenome. Same code path otherwise.
- **Result.** ChIP AUPRC within 0.0014 on human datasets and within 0.0051 on mouse. Top-10k precision differs by up to
  about 0.05 (Macrophage_S1 0.034 → 0.075).

## 3. Pando on mouse (forced; Pando-GLM and Pando-XGB)

- **Motif file.** The authors used a CIS-BP 2021 mouse PFM file that is not distributed (Pando ships only its human
  `motifs` object). Substitute: the mouse entries of HOCOMOCO v12 H12INVIVO (`cisBP_mouse_pfms_2021.rds`, built by
  `build_refs.sh`).
- **Tested alternative, rejected.** The union of H12 mouse motifs and chromVARmotifs `mouse_pwms_v2` raised edge-set
  Jaccard against the released network (0.67 → 0.78) on E7.5_rep2 Pando-GLM, but top-10k precision was no better
  (0.341 against 0.359 for H12 only; paper 0.418) and AUPRC was unchanged. H12 only was kept.
- **`Rik` genes.** RIKEN clone names such as `4932438A13Rik` start with a digit, which makes Pando's model formula
  invalid. The authors drop them in the XGB script; the released mouse GLM networks also contain none, so the GLM run
  is filtered the same way.
- **XGBoost.** xgboost 3.x rejects the `nthread = -1` that Pando's `fit_xgb` passes; patched to the job's CPU count.
- **Serial.** Pando runs one gene at a time (the authors' protocol). A parallel mode exists but is off: each forked
  worker costs about 2 GB.
- **Macrophage_S2** uses Pando's filtered network, as the paper did.
- **Result.** ChIP AUPRC within 0.003, but top-10k precision 0.03–0.08 below the paper on E7.5 and E8.5, and 0.04–0.06
  above it on Naive_mESC. Not fixable without the authors' file.

## 4. TRIPOD

- **Mouse recipe is inferred.** Only the human script is published. The released mouse networks contain 171 TFs, none
  of them among the 18 that mouse-only motifs give. They are what the human JASPAR2020 motifs give when scanned on
  mm10 with TRIPOD's own `convert = TRUE` (title-casing human symbols). The mouse runs use `species = 9606` with
  `convert = TRUE` for that reason. Human motifs title-cased give 179 candidate TFs on the E7.5_rep2 genes, which
  falls to 171 after TRIPOD's later filters, matching the released count.
- **Metacell clustering is not reproducible.** TRIPOD clusters with SLM seeded by `set.seed(123)`, but the result
  differs across package versions. Edge scores correlate with the released ones at only about 0.24 on human data,
  although AUPRC matches within 0.0015. Accepted as unfixable.
- **Workers capped at 6.** Each forked worker holds copies of the large matrices (three out-of-memory kills at 34 GB
  with about 12 workers on the smallest datasets).
- The script prints very large objects at top level (about 2.5 GB of `NA` matrices per run); the full output is kept on
  node scratch and only its tail is logged.
- **Result.** Human within 0.0012 AUPRC. Mouse 0.004–0.007 below the paper.

## 5. FigR

Workers capped at 12 (the script already says 12 for the cap, so the `sed` patch is a no-op and the "patch applied"
check is skipped when the cap is 12). FigR's memory is about 2 GB per forked worker, and about 38 workers ran
out of memory at 108 GB on iPS. The networks are essentially identical to the released ones (max AUPRC difference
0.0005).

## 6. CellOracle and DIRECT-NET

- **CellOracle.** The cicero model-fitting stage is hard-wired to one core (`mclapply(mc.cores = 1)`), which took
  28 hours on Macrophage_S1. `cicero_parallel.R` fits each chromosome's windows in its own worker and is otherwise the
  body of `run_cicero()` unchanged. An equivalence check against `run_cicero()` was done during development; the check
  script is not included in this branch. The cicero products are cached so a downstream failure does not repeat the
  step. CellOracle 0.18.0 as in the paper; `xxhash < 4` is required.
- **DIRECT-NET.** The Ensembl GTF download is replaced by the same file staged beforehand. The TSS table is built from
  that annotation (strand-aware gene starts; only the start column is used). It has no continuous score in the benchmark, so only
  top-10k precision is compared.

## 7. Environment and versions

R 4.3 as in the paper, but package versions are whatever resolves today. Known differences: Signac 1.14.0 against the
paper's 1.17.1, Seurat 5 (hence the v3-assay workaround above), xgboost 3.x. Any residual small differences (for
example CellOracle within 0.0006, Pando within 0.003) are consistent with this.

## 8. LINGER (authors' fork; scNN mode for mouse, LINGER mode for human)

The BEAR-GRN repository has no LINGER script. The authors' pipeline is their fork github.com/emoeller80281/LINGER
(`BASH_LINGER/Step_010`–`Step_060` plus a modified `linger_1_92` package; official LINGER is github.com/Durenlab/LINGER).
`linger_run.sh` runs it unmodified except for the following.

- **Imports.** Step_010 calls `pseudo_bulk(..., num_neighbors=)`, which only `linger_1_92` has, so it is imported from
  there. Hard-coded `/gpfs` paths are dropped.
- **HOMER genome (forced).** Step_040 is given a genome FASTA through `$HOMER_GENOME` instead of an installed HOMER
  genome package. HOMER accepts a FASTA as a custom genome. The genome packages are served over HTTP only, which the
  cluster cannot reach.
- **Reference data.** scNN mode does not use LINGER's bulk reference download (which returns 404). The TSS and motif
  tables are the `provide_data` folder shipped with the fork. The fork has no hg38 TSS table, so one is built from the
  Ensembl 113 GTF the same way the fork's `clean_tss.py` builds it from biomart (one row per transcript,
  strand-aware TSS, canonical chromosomes).
- **Output orientation.** The fork's Step_060 melts LINGER's target × TF matrix as if it were TF × target, so its
  `Source` column holds target genes. The released networks are inconsistent: the human ones are TF → target, and
  Naive_mESC is target → TF (and was scored that way in the paper). The scorer puts the re-run in whichever orientation
  shares more edges with its released network. Re-orienting by released Sources alone was tried first; it was wrong for
  Naive_mESC (edge Jaccard 0.015).
- **Memory and resume.** Step_050 needs 40–66 GB (Macrophage_S1 66 GB). The res directory is kept on node-local
  scratch after Step_040 (the 7 h HOMER scan) so that a later out-of-memory kill resumes there (`LINGER_RESUME`).
- **Mode (deviation from the paper's text, matching its released networks).** The paper says: "Since there was not a
  pretrained bulk model for the mouse genome, we applied scNN to the mouse datasets and, for consistency, to the human
  datasets as well", and the fork's `run_linger.sh` hard-codes `METHOD="scNN"`. The released human networks were
  nevertheless made in LINGER mode. Every released human target is in `data_bulk/bulk_gene_all.txt` (17,719 genes) and
  every released TF is in `data_bulk/TFName.txt` (638 TFs), on K562, iPS and Macrophage_S1 alike. An scNN re-run adds
  24–34 TFs and 389–995 targets, almost none of them in those lists, and released-only targets are old HGNC symbols
  from the bulk list (AARS, ADSS, ARNTL). Only LINGER mode filters genes through `bulk_gene_all.txt`
  (`linger.preprocess.gene_expression`). Human datasets were therefore re-run with `LINGER_METHOD=LINGER`:
  Step_010 (pseudo-bulk), then `linger_mode_steps.py` (`preprocess(..., "LINGER")`, `LINGER_tr.training_cpu`,
  population TF–RE binding / cis / trans networks from `linger.LL_net`), then the fork's Step_050 and Step_060
  in their LINGER branch. `data_bulk` comes from LINGER's bulk reference archive, staged onto node-local scratch by
  `stage_linger_bulk.sh`. LINGER mode needs no HOMER scan.
- **Result.** Mouse (scNN): identical edge set, AUPRC within 0.003 on every ground truth. Human (LINGER mode):
  released edge set (Jaccard 1.0 on K562, Macrophage_S1 and Macrophage_S2; 0.9993 on iPS), score Spearman 0.95–0.99
  on K562 and Macrophage (0.16 on iPS, where scores are re-ranked but AUPRC still matches), and AUPRC within 0.0035 of the paper
  on every ground truth (ChIP: K562 0.4297 → 0.4312, Macrophage_S1 0.3214 → 0.3250, Macrophage_S2 0.3243 → 0.3273,
  iPS 0.1083 → 0.1086; K562 KO 0.1390 → 0.1390). The earlier scNN human re-runs (ChIP 0.008–0.021 above the paper,
  about 76% shared edges) are kept in `docs/results/bear/rerun_compare/archive/LINGER_scNN_human_rerun.csv`.

## 9. SCENIC+ (authors' Snakemake pipeline)

The pipeline is the authors' fork github.com/emoeller80281/SCENIC_PLUS (Step01 RNA preprocessing, Step02 pycisTopic
with MALLET LDA, their config writer, their Snakemake workflow, Step07 formatting) with their `scenicplus_src` package.
`scenicplus_run.sh` makes only offline and resource changes.

- **Environment.** The authors' pinned `requirements.txt` is installed per job from a prebuilt wheelhouse.
  - `diptest==0.8.1` is added. pycisTopic imports it, and the pinned file predates that.
  - **Python 3.11.8** is used instead of 3.11.16. The pinned dask 2024.2.1 cannot import `dask.dataframe` on
    Python 3.11.9 or later; arboreto imports it in rule `region_to_gene`, which then fails with "descriptor '__call__'
    for 'type' objects doesn't apply to a 'property' object". Every package version is unchanged.
- **Databases (forced).** The SCREEN v10 cisTarget ranking and score databases (mm10, hg38) and the v10nr_clust motif
  annotations were staged from aertslab's servers and checked against their published sha1 sums. The genome annotation
  that rule `download_genome_annotations` would fetch is supplied as a file made with the authors' own function.
- **Parallelism of the motif rules.** Every cisTarget/DEM worker opens the database for its own region set (about 9 GB
  per worker on mm10, more on hg38). The authors' `n_cpu` workers ran out of memory at 56 GB with 20 workers and at
  72 GB with 8. Those rules use 2 workers on mouse and 1 on human (`SP_CTX_NCPU`). A `menr=1` Snakemake resource also
  stops cisTarget and DEM from running at the same time. These change scheduling only, not results.
- **Memory.** Human cisTarget peaks at about 103 GB even with one worker, so the human runs use 116 GB.
- **Result.** AUPRC within 0.0013 of the paper on every scored cell except Macrophage ChIP (S1 0.2845 → 0.2751,
  S2 0.2783 → 0.2748). Edge sets overlap only partly (Jaccard 0.14–0.45 on K562, iPS and mouse, 0.03–0.05 on
  Macrophage; score Spearman 0.44–0.81 on shared edges), which is expected from the stochastic topic model and
  gradient boosting. The Macrophage configuration was checked against the authors' config writer
  (`update_config_yaml.py`: seed 666, same parameters); the stale hand-written `macrophage_buffer1_config.yaml` in the
  fork differs only in `n_cpu` and capitalisation, so the Macrophage gap is attributed to these random steps.
  Naive_mESC gives a near-empty network (139 edges), as the released one does (118).

## 10. Not reproduced

- The paper's modality-shuffle, stability and scalability experiments (planned next).
- Top-10k precision on ground truths other than ChIP (the paper reports it for ChIP only).
- Any statistical comparison across seeds. Each network was run once.

## 11. Scoring

The released networks and ground truths come from the BEAR-GRN Zenodo record (10.5281/zenodo.20704929). Scoring uses a
port of BEAR's metric code (`src/benchmarks/bear_metrics.py`). It scores the released networks within 0.00055 AUPRC of
the numbers printed in the paper's Supplementary Data, which is why re-run versus paper and re-run versus released
agree. Edge-set Jaccard and rank correlation between each re-run and released network are in the per-dataset CSVs
(`jaccard_all`, `jaccard_top10k`, `spearman_shared`, as written by `31_bear_rerun_compare.py`).

The released Naive_mESC knockout ground truth (`GROUND.TRUTHS.KO/filtered_RN111_Naive_mESC.tsv`, identical to
`GROUND.TRUTHS/filtered_RN112_Naive_mESC.tsv`) has a trailing space after every target gene name, so no edge
matched. The scorer strips whitespace from ground-truth gene names, as the authors' R loader evidently does: with
that, the released networks reproduce the paper's Naive_mESC knockout AUPRC and evaluable-edge counts exactly for
all eight scored methods. No other ground-truth file has the problem, and no other score changed.
