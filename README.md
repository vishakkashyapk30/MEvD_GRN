# BEAR-GRN Full Reproduction

Re-run of the **published GRN-inference methods** from BEAR-GRN (Nat Commun 2026) on **all nine datasets**, using the
authors' own inference scripts, and a check of every re-run network against the paper's reported numbers.

- **Scope:** 9 datasets × 9 methods = **81 networks**, all produced and scored.
- **Methods:** Pando (GLM), Pando (XGBoost), FigR, GRaNIE, DIRECT-NET, TRIPOD, CellOracle, LINGER, SCENIC+.
- **Datasets:** K562, Macrophage_S1, Macrophage_S2, iPS, mESC_E7.5_rep1, mESC_E7.5_rep2, mESC_E8.5_rep1,
  mESC_E8.5_rep2, Naive_mESC.
- **LINGER and SCENIC+** are not in the authors' BEAR-GRN repository. They were run with the authors' own pipelines
  for them, published as separate forks: github.com/emoeller80281/LINGER (LINGER mode for human, scNN for mouse; see below) and
  github.com/emoeller80281/SCENIC_PLUS (Snakemake workflow). What was changed to run them offline is in
  [DEVIATIONS.md](DEVIATIONS.md), sections 8 and 9.
- **Compute:** run as Slurm jobs on a university cluster (Ada). Nothing here needs a GPU.

Every forced departure from the paper's setup is listed in [DEVIATIONS.md](DEVIATIONS.md). Read it before
interpreting a gap.

## Result

"Match" means the re-run network scores the same as the paper. The paper's numbers come from its Supplementary Data
and are shipped in [data/paper/](data/paper/). The released networks score within 0.00055 AUPRC of those numbers, so
the scoring port is faithful, and a re-run that equals the released network equals the paper.

Absolute AUPRC difference, re-run vs paper, over all scored ground truths (ChIP, KO, Union, Intersection; 27 cells per
method). Over all 216 cells the median is 0.0004, 95.8% are within 0.005, 99.5% within 0.01, and the largest is
0.0103.

| method | median \|Δ\| | max \|Δ\| | note |
|---|---|---|---|
| FigR | 0.0000 | 0.0005 | identical networks |
| CellOracle | 0.0003 | 0.0006 | |
| Pando-GLM | 0.0003 | 0.0022 | |
| Pando-XGB | 0.0003 | 0.0028 | |
| TRIPOD | 0.0035 | 0.0069 | mouse runs 0.004–0.007 low; human within 0.0012 |
| GRaNIE | 0.0019 | 0.0103 | largest: Naive_mESC, Intersection ground truth |
| SCENIC+ | 0.0002 | 0.0095 | same scores, different edges (edge Jaccard 0.03–0.45); largest: Macrophage_S1 ChIP (see below) |
| LINGER | 0.0004 | 0.0035 | identical edge sets on all nine datasets; human run in LINGER mode (see below) |

On the ChIP ground truth alone, every re-run is within 0.0095 AUPRC of the paper (the largest is SCENIC+ on
Macrophage_S1; all others are within 0.007).

The paper's method ranking is reproduced: Kendall τ between paper and re-run AUPRC over the eight scored methods has
median 0.93 (minimum 0.71) across the 27 dataset × ground-truth cells, and 1.00 or 0.93 on every ChIP cell. The
best method is the same in 23 of 27 cells. The four exceptions are near-ties in the paper itself (0.0006–0.0097
apart): K562 Intersection (GRaNIE → SCENIC+), Naive_mESC ChIP and Union (TRIPOD → GRaNIE), mESC_E8.5_rep1
Intersection (LINGER → TRIPOD).

DIRECT-NET has no continuous score in the benchmark, so only its top-10k precision exists. That is within 0.02 of
the paper on all nine datasets.

### Where the match is weaker

Top-10k precision on ChIP (re-run minus paper) is looser than AUPRC for three method groups:

| group | gap | cause |
|---|---|---|
| Mouse Pando-GLM and Pando-XGB | −0.03 to −0.08 on E7.5/E8.5; +0.04 to +0.06 on Naive_mESC | the authors' mouse motif file is not distributed |
| GRaNIE | up to about 0.05, both signs (Macrophage_S1 0.034 → 0.075; Naive_mESC +0.046; E8.5_rep2 −0.043) | the authors' prebuilt PWMScan binding-site scan is offline; a substitute scan was calibrated |
| TRIPOD | within 0.03 | metacell clustering is not reproducible across software versions |
| SCENIC+ | AUPRC within 0.0013 except Macrophage ChIP (S1 0.2845 → 0.2751, S2 0.2783 → 0.2748); top-10k precision within about 0.08 except Macrophage_S1 (0.882 → 0.693) | random steps (LDA topic model, gradient boosting); Macrophage edge sets overlap least (Jaccard 0.03–0.05) |

**LINGER.** The paper says scNN mode was used for all datasets, but the released human networks were made in LINGER
mode (bulk-pretrained on LINGER's `data_bulk` reference). Evidence: every released human target gene is in
`data_bulk/bulk_gene_all.txt` and every released TF is in `data_bulk/TFName.txt` (100% on K562, iPS and
Macrophage_S1), while an scNN re-run adds 24–34 TFs and about 400–1,000 targets outside those lists. Only LINGER mode
restricts genes this way. Re-run in LINGER mode, the human networks have the released edge set (Jaccard 1.0 on K562
and both Macrophage samples, 0.9993 on iPS) and ChIP AUPRC within 0.0035 of the paper (K562 0.4297 → 0.4312,
Macrophage_S1 0.3214 → 0.3250, Macrophage_S2 0.3243 → 0.3273, iPS 0.1083 → 0.1086). The earlier scNN re-runs scored
0.008–0.021 above the paper; they are kept in
[docs/results/bear/rerun_compare/archive/](docs/results/bear/rerun_compare/archive/). The five mouse re-runs (scNN,
since no mouse bulk model exists) contain exactly the released edge set (Jaccard 1.0, score Spearman 0.89–0.94), and
AUPRC is within 0.003 on every ground truth. The authors' fork writes LINGER's target × TF matrix as Source = target and
Target = TF. The released human networks are TF → target, and Naive_mESC is target → TF. The re-run is scored in
whichever orientation matches its released network (`31_bear_rerun_compare.py`).

Full per-cell numbers (`paper -> re-run`) are in
[docs/results/bear/rerun_compare/summary_all_metrics.md](docs/results/bear/rerun_compare/summary_all_metrics.md), and the
machine-readable table (AUROC, AUPRC, top-10k precision/recall/F1, edge counts; released, re-run and paper) is
[summary_all_metrics.csv](docs/results/bear/rerun_compare/summary_all_metrics.csv). Per-dataset score files are
`rerun_<dataset>.csv` in the same directory.

## Layout

```
slurm/bear/rerun/     Slurm jobs and helpers (deploy to ~/bear_rerun/scripts on the cluster)
  env_build_r.sh        conda env bear-r (R 4.3: Pando, FigR, TRIPOD, DIRECT-NET, GRaNIE, cicero)
  env_build_co.sh       conda env bear-co (CellOracle 0.18.0)
  env_install_pkgs.sh   GitHub-only / Bioconductor data packages from offline tarballs
  build_refs.sh         offline reference files per genome (GRaNIE binding sites, TSS tables, annotations)
  scan_tfbs.sh          standalone TFBS rescan at a chosen cutoff (used to calibrate GRaNIE)
  run_method.sh         one method on one dataset: patches the authors' script, runs it, publishes the network
  submit_all.sh         submits all runs with memory sizing and out-of-memory escalation
  compare_job.sh / compare_all_job.sh   score re-run vs released networks on the cluster
  build_granie_refs.sh  EnsDb and binding-site folder for GRaNIE
  env_install_paper_versions.sh, env_install_tripod_main.sh   opt-in libraries for the second-pass version checks
  keeper_v2.sh, finish_v2.sh, assemble_final.sh   second-pass queue top-up, final assembly (v2 network if present)
  stage_inputs.sh       stage one dataset's RNA/ATAC pair for LINGER and SCENIC+
  linger_run.sh         LINGER (authors' fork; LINGER_METHOD=scNN|LINGER) on one dataset, with node-local resume
  linger_mode_steps.py  LINGER-mode preprocess / bulk-pretrained training / population network (called by linger_run.sh)
  stage_linger_bulk.sh  extract LINGER's data_bulk reference onto node-local scratch for LINGER mode
  scenicplus_run.sh     SCENIC+ (authors' Snakemake workflow) on one dataset, Python env built offline per job
  scenicplus_build_wheels.sh, scenicplus_build_annoy.sh, scenicplus_verify.sh   SCENIC+ wheelhouse and input checks
  copy_hg38_db.sh       copy the hg38 cisTarget databases between node-local scratch directories, sha1-checked
  offline_Rprofile.R, cicero_parallel.R, pando_parallel_test.sh, env_probe.sh   supporting files
scripts/bear/
  24_bear_score.py            released-network parser and scorer
  31_bear_rerun_compare.py    score a re-run directory against the released networks, per dataset
  32_rerun_summary.py         one table across datasets, with the paper's numbers merged in
src/benchmarks/bear_metrics.py   port of BEAR's metrics (AUROC, AUPRC, top-k precision/recall/F1)
configs/bear/datasets.yaml       dataset, input and ground-truth file map
data/paper/                      paper numbers extracted from the Supplementary Data
docs/results/bear/rerun_compare/ final scores and summary tables
```

## Reproducing

Cluster-specific parts are the Slurm account/QoS in the `#SBATCH` lines and the input location `/share1/$USER/...` in
`run_method.sh`. Adjust those first.

1. Get the data: the BEAR-GRN Zenodo record (10.5281/zenodo.20704929) provides the inputs, ground truths and released
   networks. The authors' code is at github.com/UzunLab/BEAR-GRN; the scripts here target commit `033a2cd`, with its
   `inst/scripts/GRN.INFERENCE` unpacked to `~/bear_rerun/authors/GRN.INFERENCE`.
2. Copy `slurm/bear/rerun/*` to `~/bear_rerun/scripts/`, then build the environments:
   `sbatch env_build_r.sh`, `sbatch env_build_co.sh`, `sbatch env_install_pkgs.sh`.
3. Build references, once per genome: `sbatch --export=ALL,GENOME=hg38 build_refs.sh` and the same with `GENOME=mm10`.
4. Run: `bash submit_all.sh all`. It caps itself at 18 queued jobs; re-run it until nothing is left to submit. A
   network that already exists is skipped.
5. LINGER and SCENIC+: `sbatch --export=ALL,DS=<dataset> linger_run.sh` for mouse (scNN mode); for human, first
   `sbatch stage_linger_bulk.sh` on the target node (after copying LINGER's `data_bulk.tar.gz` to its scratch), then
   `sbatch --export=ALL,DS=<dataset>,LINGER_METHOD=LINGER --mem=58G linger_run.sh` (2.5–3 h, no HOMER scan). And
   `sbatch --export=ALL,DS=<dataset>,SP_CTX_NCPU=2 --mem=56G scenicplus_run.sh` (human: `SP_CTX_NCPU=1 --mem=116G`, with
   `SP_DB_DIR` pointing at node-local hg38 databases). Inputs and reference data are listed at the top of each script.
6. Score: `sbatch compare_all_job.sh`, which needs this repository checked out at `~/bear_rerun/score`. It writes one
   `rerun_<dataset>.csv` per dataset plus the summary tables.
7. Rebuild the tables locally from the CSVs: `python scripts/bear/32_rerun_summary.py docs/results/bear/rerun_compare`.
   This needs only `numpy pandas scipy scikit-learn pyyaml` (see `requirements.txt`) and regenerates the committed
   tables exactly.

Re-run networks themselves (100–200 MB each) are not stored here. They live on the cluster; the per-dataset score
files above are what they were scored into.

## Wall time and memory

The four large datasets (iPS, mESC_E7.5_rep1, mESC_E8.5_rep1, mESC_E8.5_rep2: 5–6.5k cells, ~2 GB ATAC) need about
three times the memory of the small ones. The cluster bills CPUs as `max(requested, memory / 2.86 GB)` under a 40-CPU
cap, so a 108 GB job runs alone. `submit_all.sh` doubles the request after each out-of-memory kill, up to that cap.
Cicero preprocessing for CellOracle dominates its run time (4 h on K562, more than 28 h on Macrophage_S1 before it was
parallelised).

LINGER (scNN mode) takes 7–8 h on mouse datasets. Most of that is the HOMER motif scan (Step_040, about 6.5 h).
Human LINGER mode takes 2.5–3 h with 58 GB and 20 CPUs (no HOMER scan; it uses the bulk reference). Step_050 needs 40–66 GB. SCENIC+ takes 1.5–6 h on mouse with 56 GB. On human data the cisTarget
step loads the hg38 database and peaks at about 103 GB, so those runs use 116 GB (all 40 CPUs) and run one at a time.
Neither method benefits from a GPU: HOMER, MALLET, pycistarget and scikit-learn are CPU-only.
