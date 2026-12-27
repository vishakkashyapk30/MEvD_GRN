#!/bin/bash
# Score every dataset that has re-run networks, then build the one-table summary. Runs entirely on Ada so it survives the
# laptop being off. The per-dataset scoring is compare_job.sh run inline (its #SBATCH lines are only comments here).
#   sbatch slurm/bear/rerun/compare_all_job.sh            # all datasets with networks
#   sbatch --export=ALL,DSS="K562 iPS" slurm/bear/rerun/compare_all_job.sh
#SBATCH --job-name=br-compare-all
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=10:00:00
#SBATCH --output=bear_rerun/logs/compare_all_%j.out
B=$HOME/bear_rerun
# OUT_ROOT / CMP_DIR: score a different network tree (e.g. out_final from assemble_final.sh) into a different results dir.
OUT_ROOT="${OUT_ROOT:-$B/out}"; CMP_DIR="${CMP_DIR:-$B/compare}"; mkdir -p "$CMP_DIR"
DSS="${DSS:-K562 Macrophage_S1 Macrophage_S2 mESC_E7.5_rep2 mESC_E7.5_rep1 mESC_E8.5_rep1 mESC_E8.5_rep2 Naive_mESC iPS}"
for DS in $DSS; do
  if find -L "$OUT_ROOT/$DS" -mindepth 2 -maxdepth 2 -type f 2>/dev/null | grep -q .; then
    echo "[$(date +%H:%M)] scoring $DS"; DS=$DS RERUN_DIR="$OUT_ROOT/$DS" OUTCSV="$CMP_DIR/rerun_$DS.csv" bash "$B/scripts/compare_job.sh" 2>&1 | tail -3
  else
    echo "[$(date +%H:%M)] $DS: no networks yet, skipped"
  fi
done
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate mevd-grn
cd "$B/score" && python scripts/bear/32_rerun_summary.py "$CMP_DIR" > "$CMP_DIR/summary_chip.txt" 2>&1
echo "[$(date +%H:%M)] summary written to $CMP_DIR/summary_chip.{csv,txt}"
