#!/bin/bash
# annoy 1.17.3's setup.py declares setup_requires=['nose>=1.0'] (a test runner, unused by the build), which setuptools tries
# to fetch and fails offline. Build it with that line removed and add the wheel to scenicplus_built_wheels.tar.
#SBATCH --job-name=sp-annoy
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --output=bear_rerun/logs/scenicplus_annoy_%j.out
MASTER=ada-gw2; SP=/share1/$USER/mevd_grn/bear/scenicplus
SCR=/scratch/$USER/spa_${SLURM_JOB_ID:-local}; mkdir -p "$SCR/out" "$SCR/src"; trap 'rm -rf "$SCR"' EXIT; cd "$SCR"
ssh "$MASTER" "cat $SP/scenicplus_bundle.tar" | tar xf - -C "$SCR" ./wheels/annoy-1.17.3.tar.gz || exit 1
tar xzf wheels/annoy-1.17.3.tar.gz -C src && sed -i "/setup_requires=\['nose>=1.0'\],/d" src/annoy-1.17.3/setup.py
grep -q nose src/annoy-1.17.3/setup.py && { echo "patch failed"; exit 1; }
"$HOME/miniforge3/envs/mevd-grn/bin/python3.11" -m venv venv && source venv/bin/activate
export PIP_NO_INDEX=1 PIP_DISABLE_PIP_VERSION_CHECK=1
pip wheel --no-deps --no-build-isolation -w out src/annoy-1.17.3 || exit 1
ls out
ssh "$MASTER" "cat $SP/scenicplus_built_wheels.tar" | tar xf - -C out && ls out | wc -l
tar cf - -C out . | ssh "$MASTER" "cat > $SP/scenicplus_built_wheels.tar.tmp && mv $SP/scenicplus_built_wheels.tar.tmp $SP/scenicplus_built_wheels.tar"
echo "[done]"
