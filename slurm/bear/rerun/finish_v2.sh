#!/bin/bash
# Unattended last step, run ON ada-gw2: when no second-pass job (v2-/sd*-/tm-/pv-) is queued or running for two checks in a
# row, assemble out_final (v2 networks where they exist, first-pass otherwise) and score all 9 datasets into compare_final/.
#   nohup bash finish_v2.sh > /dev/null 2>&1 &         DRY=1 bash finish_v2.sh   # prints what it would do, once
B=$HOME/bear_rerun; LOG=$B/logs/finish_v2.log; PAT='^(v2|sd[0-9]+|tm|pv)-'
log() { echo "[$(date +%d\ %H:%M)] $*" >> "$LOG"; }
log "start (DRY=${DRY:-0})"
idle=0
for i in $(seq 1 500); do
  n=$(squeue -u "$USER" -h -o %j | grep -cE "$PAT")
  if [ "$n" -eq 0 ]; then idle=$((idle + 1)); else idle=0; fi
  log "active second-pass jobs: $n (idle checks: $idle)"
  if [ "$idle" -ge 2 ] || [ -n "${DRY:-}" ]; then
    if [ -n "${DRY:-}" ]; then log "DRY: would run assemble_final.sh and sbatch compare_all_job.sh with OUT_ROOT=$B/out_final CMP_DIR=$B/compare_final"; exit 0; fi
    bash "$B/scripts/assemble_final.sh" >> "$LOG" 2>&1
    cd "$HOME" && j=$(sbatch --parsable --export=ALL,OUT_ROOT="$B/out_final",CMP_DIR="$B/compare_final" "$B/scripts/compare_all_job.sh")
    log "submitted final scoring job $j"; exit 0
  fi
  sleep 1200
done
log "gave up"
