#!/bin/bash
# Verify the staged SCENIC+ inputs on /share1: cisTarget databases against aertslab's published sha1 sums, and the
# offline bundle against the sha1 computed when it was built.   sbatch --export=ALL,G=mm10 scenicplus_verify.sh
#SBATCH --job-name=sp-verify
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=bear_rerun/logs/scenicplus_verify_%j.out
SP=/share1/$USER/mevd_grn/bear/scenicplus; G=${G:-mm10}; ok=1
while read -r sum name; do
  # hash on THIS compute node (never on the login node): read in place if /share1 is mounted, else copy to scratch
  if [ -r "$SP/$name" ]; then f="$SP/$name"; else f=/scratch/$USER/verify_$$/$(basename "$name"); mkdir -p "$(dirname "$f")"
    rsync -a "ada-gw2:$SP/$name" "$f"; fi
  got=$(sha1sum "$f" | cut -d" " -f1); case "$f" in /scratch/*) rm -f "$f";; esac
  [ "$got" = "$sum" ] && echo "[ok] $name" || { echo "[BAD] $name got $got want $sum"; ok=0; }
done < <(ssh ada-gw2 "cat $SP/expected_${G}.sha1")
[ $ok = 1 ] && echo "[verify] all good" || { echo "[verify] FAILED"; exit 1; }
