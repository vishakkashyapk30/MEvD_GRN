#!/bin/bash
# Queue top-up loop for the second-pass runs, started ON ada-gw2 so it keeps going with the laptop off. No computation:
# it sleeps, asks sacct what failed, and calls submit_all.sh, which only submits what has no network yet.
# Gives up on a dataset/method after 5 genuine failures (CANCELLED is deliberate and OOM is answered by a bigger request).
#   OUT_ROOT=$HOME/bear_rerun/out_v2 JOBPFX=v2 METHODS="Pando Pando_xgb GRaNIE TRIPOD" PAPER_VERSIONS=1 \
#   GRANIE_STAGE_ROOT=/share1/$USER/mevd_grn/bear/granie_tfbs nohup bash keeper_v2.sh &
# Env passed through to the jobs: PAPER_VERSIONS (and anything submit_all.sh reads). TRIPOD only wants PAPER_VERSIONS.
PFX="${JOBPFX:-v2}"; OUTR="${OUT_ROOT:-$HOME/bear_rerun/out_v2}"; export OUT_ROOT="$OUTR" JOBPFX="$PFX"
exec >> "$HOME/bear_rerun/logs/keeper_$PFX.log" 2>&1
echo "[keeper] start $(date) pfx=$PFX out=$OUTR methods=${METHODS:-all}"
for i in $(seq 1 2000); do
  SKIP=""
  while read -r c nm; do
    [ "${c:-0}" -ge 5 ] || continue
    k=${nm#$PFX-}; SKIP="$SKIP ${k%-*}/${k##*-}"
  done <<< "$(sacct -S now-14days -X -n --format=JobID,JobName%40,State \
              | awk -v p="^$PFX-" '$2 ~ p && ($3=="FAILED" || $3=="TIMEOUT") {print $2}' | sort | uniq -c)"
  FREE=$(df -BG --output=avail "$HOME" | tail -1 | tr -dc 0-9)
  if [ "${FREE:-0}" -lt 2 ]; then echo "[$(date +%d\ %H:%M)] LOW DISK: ${FREE}G free - not submitting"; sleep 420; continue; fi
  out=$(SKIP="$SKIP" bash "$HOME/bear_rerun/scripts/submit_all.sh" all | grep -E '^\[(sub|giveup)\]' | sort -u)
  n=$(find "$OUTR" -mindepth 3 -maxdepth 3 -type f -not -path '*_extras/*' | wc -l)
  q=$(squeue -u "$USER" -h -o %j | grep -c "^$PFX-")
  echo "[$(date +%d\ %H:%M)] networks=$n queued=$q"
  [ -n "$out" ] && echo "$out"
  [ "${q:-0}" = 0 ] && [ -z "$out" ] && { echo "[keeper] nothing left to submit"; break; }
  sleep 420
done
echo "[keeper] end $(date)"
