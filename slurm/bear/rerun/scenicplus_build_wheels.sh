#!/bin/bash
# Build the sdist-only SCENIC+ dependencies into wheels once (offline, node scratch), store them on /share1 as
# scenicplus_built_wheels.tar so scenicplus_run.sh can install them without compiling. Logs each build separately.
#SBATCH --job-name=sp-wheels
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=03:00:00
#SBATCH --output=bear_rerun/logs/scenicplus_wheels_%j.out
MASTER=ada-gw2; SP=/share1/$USER/mevd_grn/bear/scenicplus
SCR=/scratch/$USER/spw_${SLURM_JOB_ID:-local}; mkdir -p "$SCR"; trap 'rm -rf "$SCR"' EXIT
BD=$SCR/b; mkdir -p "$BD" "$SCR/out" "$SCR/logs"
rsync -a "$MASTER:$SP/scenicplus_bundle.tar" "$SCR/" && tar xf "$SCR/scenicplus_bundle.tar" -C "$BD" && rm -f "$SCR/scenicplus_bundle.tar" || exit 1
PY=$HOME/miniforge3/envs/mevd-grn/bin/python3.11
"$PY" -m venv "$SCR/venv" && source "$SCR/venv/bin/activate" || exit 1
export PIP_NO_INDEX=1 PIP_FIND_LINKS="$BD/wheels" PIP_DISABLE_PIP_VERSION_CHECK=1 TMPDIR=$SCR/tmp; mkdir -p "$TMPDIR"
pip install -q pip==24.0 setuptools==69.5.1 wheel==0.43.0 setuptools-scm==8.1.0 poetry-core==1.9.0 Cython==0.29.37 numpy==1.26.4 || exit 1
echo "[env] gcc: $(command -v gcc) $(gcc --version 2>&1 | head -1)"
for f in "$BD"/wheels/*.tar.gz; do
  n=$(basename "$f" .tar.gz)
  if pip wheel --no-deps --no-build-isolation -w "$SCR/out" "$f" > "$SCR/logs/$n.log" 2>&1; then echo "[ok]   $n"
  else echo "[FAIL] $n"; tail -25 "$SCR/logs/$n.log" | sed 's/^/    /'; fi
done
ls "$SCR/out"
tar cf - -C "$SCR/out" . | ssh "$MASTER" "cat > $SP/scenicplus_built_wheels.tar.tmp && mv $SP/scenicplus_built_wheels.tar.tmp $SP/scenicplus_built_wheels.tar"
echo "[done] $(date)"
