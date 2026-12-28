#!/bin/bash
# Stage LINGER's official hg38 reference bundle (data_bulk, Durenlab, Sep 2023; 21 GB tar.gz, 80 GB extracted) on a
# compute node's /scratch for LINGER-mode runs (linger_run.sh with LINGER_METHOD=LINGER). /share1 is visible only from the
# gateway, so this job waits for the gateway to rsync the tarball into $DST (pam_slurm_adopt allows ssh to the node while
# this job runs) and to touch $DST/data_bulk.tar.gz.done, then extracts it and test-loads one pretrained bulk model.
#   sbatch --nodelist=gnodeXXX bear_rerun/scripts/stage_linger_bulk.sh
#   (gateway) rsync /share1/$USER/mevd_grn/pbmc/linger/data_bulk.tar.gz gnodeXXX:/scratch/$USER/linger_bulk/ && \
#             ssh gnodeXXX touch /scratch/$USER/linger_bulk/data_bulk.tar.gz.done
#SBATCH --job-name=lg-stage
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=03:00:00
#SBATCH --output=bear_rerun/logs/lg_stage_%j.out
set -uo pipefail
DST=/scratch/$USER/linger_bulk; mkdir -p "$DST"; cd "$DST" || exit 1
echo "[stage] $(hostname) $(date) waiting for $DST/data_bulk.tar.gz.done"
for i in $(seq 1 240); do [ -e data_bulk.tar.gz.done ] && break; sleep 30; done
[ -e data_bulk.tar.gz.done ] || { echo "tarball never arrived"; exit 1; }
if [ ! -e data_bulk/.extracted ]; then
  tar -xzf data_bulk.tar.gz || { echo "extract failed"; exit 1; }
  touch data_bulk/.extracted
fi
n=$(ls data_bulk | wc -l); echo "[stage] extracted $n files, $(du -sh data_bulk | cut -f1)"
[ "$n" -ge 340 ] || { echo "too few files"; exit 1; }
rm -f data_bulk.tar.gz data_bulk.tar.gz.done
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate linger
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1
python - <<'PY'
import torch, pickletools, zipfile, re, io
p = "data_bulk/all_models_chr21.pt"
try:
    m = torch.load(p, map_location="cpu")
    k = list(m)[:3] if hasattr(m, "keys") else None
    print("[stage] torch.load ok:", type(m).__name__, "n =", len(m) if hasattr(m, "__len__") else "?", "first keys", k,
          "value type", type(m[k[0]]).__name__ if k else "?")
except Exception as e:
    print("[stage] torch.load FAILED:", repr(e)[:400])
    z = zipfile.ZipFile(p); pk = [n for n in z.namelist() if n.endswith("data.pkl")][0]
    mods = set(re.findall(rb"([A-Za-z_][\w.]*)\n([A-Za-z_]\w*)\n", z.read(pk)))
    print("[stage] globals in pickle:", sorted(m.decode() + "." + c.decode() for m, c in mods)[:20])
PY
echo "[stage] done $(date)"
