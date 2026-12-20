# BEAR-GRN Full Reproduction

Re-run of the **published GRN-inference methods** from BEAR-GRN (Nat Commun 2026) on **all nine datasets**, using the
authors' own inference scripts, and a check of every re-run network against the paper's reported numbers.

- **Scope:** 9 datasets × 7 methods = **63 networks**, all produced and scored.
- **Methods:** Pando (GLM), Pando (XGBoost), FigR, GRaNIE, DIRECT-NET, TRIPOD, CellOracle.
- **Datasets:** K562, Macrophage_S1, Macrophage_S2, iPS, mESC_E7.5_rep1, mESC_E7.5_rep2, mESC_E8.5_rep1,
  mESC_E8.5_rep2, Naive_mESC.
- **Not included:** LINGER and SCENIC+. The authors ship no inference scripts for them, and LINGER's data files are
  no longer downloadable (HTTP 404).
- **Compute:** run as Slurm jobs on a university cluster (Ada). Nothing here needs a GPU.

Every forced departure from the paper's setup is listed in [DEVIATIONS.md](DEVIATIONS.md). Read it before
interpreting a gap.

## Result

"Match" means the re-run network scores the same as the paper. The paper's numbers come from its Supplementary Data
and are shipped in [data/paper/](data/paper/). The released networks score within 0.00055 AUPRC of those numbers, so
the scoring port is faithful, and a re-run that equals the released network equals the paper.

Absolute AUPRC difference, re-run vs paper, over all scored ground truths (ChIP, KO, Union, Intersection; 26 cells per
method, 156 in total). The overall median is 0.0004 and 95% of cells are within 0.005.

| method | median \|Δ\| | max \|Δ\| | note |
|---|---|---|---|
| FigR | 0.0000 | 0.0005 | identical networks |
| CellOracle | 0.0003 | 0.0006 | |
| Pando-GLM | 0.0003 | 0.0022 | |
| Pando-XGB | 0.0003 | 0.0028 | |
| TRIPOD | 0.0036 | 0.0069 | mouse runs 0.004–0.007 low; human within 0.0012 |
| GRaNIE | 0.0019 | 0.0103 | largest: Naive_mESC, Intersection ground truth |

On the ChIP ground truth alone, every re-run is within 0.007 AUPRC of the paper.

DIRECT-NET has no continuous score in the benchmark, so only its top-10k precision exists. That is within 0.02 of
the paper on all nine datasets.

### Where the match is weaker

Top-10k precision on ChIP (re-run minus paper) is looser than AUPRC for three method groups:

| group | gap | cause |
|---|---|---|
| Mouse Pando-GLM and Pando-XGB | −0.03 to −0.08 on E7.5/E8.5; +0.04 to +0.06 on Naive_mESC | the authors' mouse motif file is not distributed |
| GRaNIE | up to about 0.05, both signs (Macrophage_S1 0.034 → 0.075; Naive_mESC +0.046; E8.5_rep2 −0.043) | the authors' prebuilt PWMScan binding-site scan is offline; a substitute scan was calibrated |
| TRIPOD | within 0.03 | metacell clustering is not reproducible across software versions |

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
5. Score: `sbatch compare_all_job.sh`, which needs this repository checked out at `~/bear_rerun/score`. It writes one
   `rerun_<dataset>.csv` per dataset plus the summary tables.
6. Rebuild the tables locally from the CSVs: `python scripts/bear/32_rerun_summary.py docs/results/bear/rerun_compare`.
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
