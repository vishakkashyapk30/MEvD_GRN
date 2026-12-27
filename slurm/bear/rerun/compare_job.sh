#!/bin/bash
# Score the re-run networks of one dataset against the released ones (scripts/bear/31_bear_rerun_compare.py) on Ada,
# so the 100-200 MB networks never have to cross the VPN. Small job: it is billed only ~3 CPUs.
#   sbatch --export=ALL,DS=K562 slurm/bear/rerun/compare_job.sh
#SBATCH --job-name=br-compare
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=bear_rerun/logs/compare_%x_%j.out
set -uo pipefail
DS="${DS:?set DS}"; MASTER=ada-gw2; SH=/share1/$USER/mevd_grn/bear
B=$HOME/bear_rerun
# inferred_dir in configs/bear/datasets.yaml: INFERRED.GRNS directory names drop the "mESC_" prefix.
INF="${DS#mESC_}"
W=/scratch/$USER/cmp_${DS}_${SLURM_JOB_ID:-local}; mkdir -p "$W/root/INFERRED.GRNS"; trap 'rm -rf "$W"' EXIT
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate mevd-grn
echo "[stage] $(date) ground truths + released networks for $DS"
rsync -a --exclude INPUT.DATA --exclude 'INFERRED.GRNS' --exclude CELL.TYPE.SPECIFIC.GROUND.TRUTH \
  "$MASTER:$SH/" "$W/root/" || { echo "stage failed"; exit 1; }
rsync -a "$MASTER:$SH/INFERRED.GRNS/$INF/" "$W/root/INFERRED.GRNS/$INF/" || { echo "stage failed"; exit 1; }
mkdir -p "$B/compare"
cd "$B/score" && python scripts/bear/31_bear_rerun_compare.py --root "$W/root" --dataset "$DS" \
  --rerun_dir "${RERUN_DIR:-$B/out/$DS}" --out "${OUTCSV:-$B/compare/rerun_$DS.csv}"
echo "[end] rc=$? $(date)"
