#!/bin/bash
# Build ~/bear_rerun/out_final: for every dataset/method, the second-pass (v2) network if one exists, else the first-pass
# one. Symlinks only, so it costs no disk. PROVENANCE.tsv records which pass each network came from.
#   bash slurm/bear/rerun/assemble_final.sh            (run on ada-gw2; light)
set -uo pipefail
B=$HOME/bear_rerun; F=$B/out_final
rm -rf "$F"; mkdir -p "$F"; printf 'dataset\tmethod\tsource\n' > "$F/PROVENANCE.tsv"
for d in "$B"/out/*/; do
  ds=$(basename "$d"); case "$ds" in *_extras) continue;; esac
  for m in "$d"*/; do
    mn=$(basename "$m"); src="$B/out_v2/$ds/$mn"; tag=v2
    [ -n "$(ls -A "$src" 2>/dev/null)" ] || { src="$B/out/$ds/$mn"; tag=first_pass; }
    mkdir -p "$F/$ds/$mn"
    for f in "$src"/*; do [ -f "$f" ] && ln -s "$f" "$F/$ds/$mn/$(basename "$f")"; done
    printf '%s\t%s\t%s\n' "$ds" "$mn" "$tag" >> "$F/PROVENANCE.tsv"
  done
done
echo "[assemble] $(tail -n +2 "$F/PROVENANCE.tsv" | wc -l) networks; v2: $(grep -c 'v2$' "$F/PROVENANCE.tsv")"
