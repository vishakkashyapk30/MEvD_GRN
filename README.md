# MeVD-GRN

MeVD-GRN infers gene regulatory networks from paired single-cell RNA and ATAC data. It combines per-gene RNA and
ATAC summaries, a pretrained Geneformer gene embedding and label-free gene graphs in a two-tower graph network,
and scores regulator pairs with a symmetric or role-aware decoder. Every evaluation is zero-leak: held-out pairs never
enter training, the message-passing graph or negative sampling.

## Benchmarks

| Benchmark | Task | Ground truth | Doc |
|---|---|---|---|
| scMultiomeGRN (Xu et al., NAR 2025): 9 fetal-lung + 3 blood cell types | undirected TF-TF link prediction | motif in an open promoter | `docs/benchmarks/scmultiomegrn.md` |
| BEAR-GRN (Nat Commun 2026) | TF -> target | ChIP-seq, knockouts | `docs/benchmarks/bear_grn.md` |
| PBMC10k Multiome | TF -> target | Cistrome blood ChIP (LINGER style) | `docs/benchmarks/pbmc10k_linger.md` |
| SC-MO-GRN-DB (original pipeline) | TF -> target | tiered evidence | `docs/sc_mo_grn_db_pipeline.md` |

On scMultiomeGRN the repo also provides two evaluations beyond the official folds: a degree-matched test (negatives
matched to the positives' training degrees) and a held-out-TF split (whole TFs hidden; pairs classed C2/C3 as in
Park & Marcotte 2012), both in `src/benchmarks/scmgrn_protocol.py`.

## Branches

| Branch | Contents |
|---|---|
| `main` | Everything: the model (`src/`), data building and evaluation for every benchmark, MeVD-GRN training and evaluation, the official scMultiomeGRN reproduction (`scripts/scmgrn/18_scmgrn_official_repro.py`, worker kind `official`) and its switchable patched copy (`scripts/scmgrn/23_patch_official_ablation.py`), ablations (worker kind `offabl`, STRING prior, BEAR ATAC mode in `scripts/bear/22_bear_train_eval.py`), baselines (statistical, link-prediction heuristics, look-alike probe, DeepTFni, GENELink), the MDH experiment (`experiments/mdh/`), docs, paper, technical report |
| `archive/*` (branches and tags) | Superseded branch names, unchanged: the pre-restructure branches (tags `*-2026-11-12`) and `scmgrn-reproduction`, `ablations`, `baselines`, `mdh`, merged into `main` on 11 Dec 2026 (tags `*-2026-12-11`) |

## Layout

```
src/                 model, data processing, training, evaluation, benchmark protocols (scmgrn_*, bear_*, pbmc_*)
configs/             sc_mo_grn_db/ (original pipeline + sweeps), scmgrn/, bear/, pbmc/
scripts/             sc_mo_grn_db/ (00-13), scmgrn/ (14-32), bear/ (20-29), pbmc/ (25-30), common/
slurm/               Ada batch jobs per benchmark; slurm/scmgrn/kinds/ = unit kinds of the shared GPU work queue
tests/               unit tests (pytest)
docs/                benchmark records, compiled results, decks, plans, the M26 honors project report (docs/report/), references (index: docs/README.md)
paper/               LaTeX manuscript (September 2026 draft; its numbers predate the leak fixes)
experiments/         self-contained one-off experiments (mdh/: code, pre-registration, summary results)
archive/             superseded docs, meeting decks, weekly updates, old SC-MO-GRN-DB results
```

## Running

Environment: `pip install -r requirements.txt && pip install -e .` (Python 3.10+, PyTorch, PyTorch Geometric).
Everything heavy runs as Slurm batch jobs on Ada (`docs/reference/ada.md`). For the scMultiomeGRN benchmark:

```bash
sbatch slurm/scmgrn/scmgrn_setup.sh          # environments, official code, Geneformer cache
bash slurm/scmgrn/scmgrn_submit_all.sh       # raw data -> benchmark build -> GPU work queue
sbatch slurm/scmgrn/scmgrn_cpu_job.sh scripts/scmgrn/30_scmgrn_make_tfholdout_splits.py --root '$SHARE'
sbatch --export=ALL,PLAN=slurm/scmgrn/plans/<plan>.plan slurm/scmgrn/scmgrn_work_plan.sh   # 4 GPU workers
python scripts/scmgrn/25_scmgrn_baseline_table.py --root ~/scmgrn --ref mevd_fm_h384_obs_dm --out tables
```
