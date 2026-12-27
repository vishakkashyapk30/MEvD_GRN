#!/bin/bash
# Submit the BEAR-GRN re-runs. Run this ON ada-gw2 (it only calls sbatch; the jobs do the work).
#   bash bear_rerun/scripts/submit_all.sh K562                    # 7 methods on one dataset
#   bash bear_rerun/scripts/submit_all.sh hg38                    # the 4 human datasets
#   bash bear_rerun/scripts/submit_all.sh mm10                    # the 5 mouse datasets
# Medium QoS allows 20 submitted jobs, so this caps itself and prints what it skipped; re-run it to submit the rest.
# A dataset/method whose network already exists under ~/bear_rerun/out/<DS>/<METHOD>/ is skipped, so re-running after
# a partial failure only resubmits what is missing.
set -uo pipefail
HUMAN="K562 Macrophage_S1 Macrophage_S2 iPS"
MOUSE="mESC_E7.5_rep1 mESC_E7.5_rep2 mESC_E8.5_rep1 mESC_E8.5_rep2 Naive_mESC"
case "${1:-K562}" in
  hg38) DSETS="$HUMAN";; mm10) DSETS="$MOUSE";;
  # Smallest inputs first: the four 2 GB / 5-6k-cell datasets (iPS, E7.5_rep1, E8.5_rep1/2) need ~3x the memory and
  # would otherwise occupy the whole 40-CPU cap while the small ones wait.
  all) DSETS="K562 Macrophage_S1 Macrophage_S2 mESC_E7.5_rep2 Naive_mESC iPS mESC_E7.5_rep1 mESC_E8.5_rep1 mESC_E8.5_rep2";;
  *) DSETS="$1";;
esac
METHODS="${METHODS:-Pando Pando_xgb FigR GRaNIE DIRECTNET TRIPOD CellOracle}"
# Second-pass runs (v2) go to their own output tree under their own job-name prefix, so they never mix with the first pass:
#   OUT_ROOT=$HOME/bear_rerun/out_v2 JOBPFX=v2 METHODS="GRaNIE TRIPOD" bash submit_all.sh all
# DSETS_ONLY="K562 iPS" restricts the dataset list. PAPER_VERSIONS=1 is passed through to the jobs (see run_method.sh).
# GRANIE_STAGE_ROOT=<dir on the gateway holding hg38.tar and mm10.tar> makes GRaNIE jobs use the authors' PWMScan binding sites.
OUTR="${OUT_ROOT:-$HOME/bear_rerun/out}"; PFX="${JOBPFX:-br}"
[ -n "${DSETS_ONLY:-}" ] && DSETS="$DSETS_ONLY"
LIMIT=${LIMIT:-18}
OOM_GEN=${OOM_GEN:-132347}
cd "$HOME" || exit 1
n=$(squeue -u "$USER" -h | wc -l)
for DS in $DSETS; do
  for M in $METHODS; do
    if compgen -G "$OUTR/$DS/$M/*" > /dev/null; then echo "[have] $DS/$M"; continue; fi
    # SKIP="K562/GRaNIE iPS/TRIPOD": combinations that have failed too often to keep resubmitting.
    case " ${SKIP:-} " in *" $DS/$M "*) echo "[giveup] $DS/$M"; continue;; esac
    if squeue -u "$USER" -h -o "%j" | grep -qx "$PFX-$DS-$M"; then echo "[queued] $DS/$M"; continue; fi
    if [ "$n" -ge "$LIMIT" ]; then echo "[defer] $DS/$M (queue full: $n)"; continue; fi
    # Ada bills CPUs as max(requested, mem / ~2.86 GB), and the medium QoS caps a user at 40 billed CPUs, so memory
    # requests are what limit concurrency. Base sizes (GB) are measured on the smallest datasets (K562, Macrophage
    # S1/S2: ATAC 143-367 MB, 411-528 cells): Pando peaked at 7.7 GB, FigR at 59-66 GB; the rest are first guesses.
    case "$M" in
      Pando|Pando_xgb) CPUS=8; BASE=22; TIME=2-00:00:00;;   # both measured ~7.7 GB peak
      # (a large dataset's 66 GB request is billed as 24 CPUs anyway; Pando_xgb is multi-threaded, so use them: see below)
      FigR)       CPUS=12; BASE=80; TIME=3-00:00:00;;
      CellOracle) CPUS=12; BASE=48; TIME=3-00:00:00;;
      TRIPOD)     CPUS=12; BASE=48; TIME=3-00:00:00;;   # K562 (smallest) already at 35.6 GB
      GRaNIE)     CPUS=8;  BASE=24; TIME=1-00:00:00;;   # ran in 40 GB on the medium datasets (15-28 min); first pass over-asked
      *)          CPUS=8;  BASE=34; TIME=2-00:00:00;;   # DIRECTNET
    esac
    # The inputs are read as dense data frames, so memory scales with cells x peaks: medium = 535-893 MB / 1.4-3.6k
    # cells, large = 1.9-2.4 GB / 5-6.5k cells (iPS 5.7k cells OOM-killed Pando at 22 GB within 5 minutes).
    case "$DS" in
      K562|Macrophage_S1|Macrophage_S2)            MULT=1;;
      mESC_E7.5_rep2|Naive_mESC)                   MULT=2;;
      *)                                           MULT=3;;
    esac
    # Each earlier OUT_OF_MEMORY of this dataset/method doubles the request. Capped at 108 GB: Ada bills ~2.86 GB per
    # CPU, so anything above ~114 GB would be billed over the 40-CPU cap and could never start.
    # An OOM-killed request tells us the size was too small, so go to twice the largest request that was killed (rather
    # than doubling the base, which can overshoot), but never below the size the tier would pick anyway.
    # Only OOMs of the current script generation (job id >= OOM_GEN) count: FigR was capped to 12 workers at id 132347, so
    # its earlier OOM-kills at 108 GB say nothing about whether it fits now.
    LASTOOM=$(sacct -S now-14days -X -n -P --format=JobID,JobName%40,State,ReqMem 2>/dev/null \
      | awk -F'|' -v n="$PFX-$DS-$M" -v g="${OOM_GEN:-0}" '{gsub(/ /,"",$2)} $1+0>=g && $2==n && $3 ~ /^OUT_OF_ME/ {v=$4; u=substr(v,length(v)); x=v+0; if (u=="M") x=x/1024; if (x>m) m=x} END {printf "%d", m}')
    # Already OOM-killed at the 108 GB cap: nothing larger can be requested under the 40-CPU limit, so resubmitting the
    # same request would only burn another hour or two and die again. Report it instead (and never resubmit).
    if [ "${LASTOOM:-0}" -ge 108 ]; then echo "[infeasible] $DS/$M OOM-killed at the 108 GB cap"; continue; fi
    # GRaNIE measured: runs in 34 GB (small), 40 GB (medium) and ~72 GB (large) - not in proportion to dataset size.
    [ "$M" = GRaNIE ] && case "$MULT" in 1) BASE=34;; 2) BASE=20;; *) BASE=24;; esac
    GB=$(( BASE * MULT )); [ $(( 2 * ${LASTOOM:-0} )) -gt "$GB" ] && GB=$(( 2 * LASTOOM )); [ "$GB" -gt 108 ] && GB=108
    MEM=${GB}G
    case "$DS" in K562|Macrophage_S1|Macrophage_S2|iPS) GEN=hg38;; *) GEN=mm10;; esac
    STAGE=""; [ "$M" = GRaNIE ] && [ -n "${GRANIE_STAGE_ROOT:-}" ] && STAGE="$GRANIE_STAGE_ROOT/$GEN.tar"
    [ "$M" = Pando_xgb ] && [ "$CPUS" -lt $(( (GB + 2) / 3 )) ] && CPUS=$(( (GB + 2) / 3 ))   # same billing, ~3x more XGBoost threads
    j=$(sbatch --parsable --job-name="$PFX-$DS-$M" --cpus-per-task=$CPUS --mem=$MEM --time=$TIME \
        --export=ALL,METHOD="$M",DS="$DS",OUT_ROOT="$OUTR",GRANIE_TFBS_STAGE="$STAGE" bear_rerun/scripts/run_method.sh) \
      && { echo "[sub] $DS/$M job $j cpus=$CPUS mem=$MEM"; n=$((n + 1)); } \
      || echo "[FAIL to submit] $DS/$M"
  done
done
echo "[queue] $(squeue -u "$USER" -h | wc -l) jobs"
