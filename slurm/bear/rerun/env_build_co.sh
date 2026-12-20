#!/bin/bash
# Build the conda env `bear-co` for CellOracle 0.18.0 (the version in the BEAR-GRN paper) with bedtools.
#SBATCH --job-name=bear-envco
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --output=bear_rerun/logs/envbuild_co_%j.out
set -uo pipefail
source "$HOME/miniforge3/etc/profile.d/conda.sh"
echo "[start] $(date) host=$(hostname)"
# Private package cache (the shared ~/miniforge3/pkgs cache got corrupted by two parallel builds).
export CONDA_PKGS_DIRS="/scratch/$USER/conda_pkgs_$SLURM_JOB_ID"; mkdir -p "$CONDA_PKGS_DIRS"
# SKIP_CREATE=1 reuses an existing env and only (re)runs the CellOracle install.
if [ "${SKIP_CREATE:-0}" != 1 ]; then
  conda env remove -n bear-co -y >/dev/null 2>&1
  conda create -n bear-co -y -c conda-forge -c bioconda python=3.10 bedtools pip numpy=1.26 pandas=1.5 \
    scanpy anndata louvain python-igraph pybedtools pyarrow h5py numba cython gcc gxx make
fi
conda activate bear-co
# velocyto (a CellOracle dependency) fails to build under pip's build isolation (no numpy there), so take
# the bioconda build and install CellOracle without build isolation.
conda install -y -c conda-forge -c bioconda velocyto.py setuptools wheel
# gimmemotifs 0.17's C extension trips gcc>=14's default errors (incompatible-pointer-types), relax them.
export CFLAGS="-std=gnu17 -fpermissive -Wno-error=incompatible-pointer-types -Wno-error=int-conversion -Wno-error=implicit-function-declaration"
gcc --version | head -1
pip install --no-cache-dir --no-build-isolation "celloracle==0.18.0" 2>&1 | grep -vE "warning:|note:|^ +[0-9]* \||^ +\|" | tail -60
# gimmemotifs 0.17 imports pkg_resources, which setuptools>=81 no longer ships.
pip install -q "setuptools<81"
# gimmemotifs 0.17 hashes a str with xxhash.xxh64(); xxhash 4.x rejects str ("Strings must be encoded before hashing").
pip install -q "xxhash<4"
python -c "import celloracle as co, gimmemotifs, genomepy; print('celloracle', co.__version__, 'gimmemotifs', gimmemotifs.__version__, 'genomepy', genomepy.__version__)"
du -sh "$CONDA_PREFIX"; rm -rf "$CONDA_PKGS_DIRS"; echo "[done] $(date) home=$(df -h ~ | tail -1)"
