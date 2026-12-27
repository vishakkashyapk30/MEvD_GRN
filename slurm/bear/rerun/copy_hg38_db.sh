#!/bin/bash
#SBATCH --job-name=cp-hg38db
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --output=bear_rerun/logs/cp_hg38db_%j.out
# Copy the hg38 SCENIC+ cisTarget databases from gnode002's node-local scratch to this node's scratch (needs a running
# job of ours on gnode002 for pam_slurm_adopt), then verify the published sha1 sums. Submit from $HOME:
#   sbatch --nodelist=<target node> bear_rerun/scripts/copy_hg38_db.sh   (SRC_NODE=<node holding the copy>, default gnode002)
set -uo pipefail
SRC=${SRC_NODE:-gnode002}; D=/scratch/$USER/scplus_db/hg38; mkdir -p "$D"
R=hg38_screen_v10_clust.regions_vs_motifs.rankings.feather; S=hg38_screen_v10_clust.regions_vs_motifs.scores.feather
echo "[cp] $SRC -> $(hostname):$D $(date)"
for f in $S $R; do
  t0=$(date +%s)
  rsync -a --partial --inplace -e "ssh -o BatchMode=yes -o StrictHostKeyChecking=no" "$SRC:$D/$f" "$D/$f" || { echo "rsync $f failed"; exit 1; }
  echo "[cp] $f $(stat -c %s "$D/$f") bytes in $(( $(date +%s) - t0 )) s"
done
cd "$D" && printf '%s  %s\n' 1688a925f22d312769798258d990f13866bb4924 $R 07b5e527d2ed082e081e439e68dffa77b5f6129c $S | sha1sum -c - || { echo "[cp] sha1 MISMATCH"; exit 1; }
echo "[cp] done $(date)"
