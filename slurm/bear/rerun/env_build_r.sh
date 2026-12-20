#!/bin/bash
# Build the conda env `bear-r` for re-running BEAR-GRN's R methods (Pando GLM/XGB, FigR, TRIPOD, DIRECT-NET,
# GRaNIE, CellOracle's cicero step). R 4.3 as in the paper. GitHub-only and Bioconductor data packages are
# installed afterwards from tarballs streamed to ~/bear_rerun/pkgs (env_install_pkgs.sh).
#SBATCH --job-name=bear-envr
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=06:00:00
#SBATCH --output=bear_rerun/logs/envbuild_r_%j.out
set -uo pipefail
source "$HOME/miniforge3/etc/profile.d/conda.sh"
echo "[start] $(date) host=$(hostname) home=$(df -h ~ | tail -1)"
conda env remove -n bear-r -y >/dev/null 2>&1
# Private package cache on node scratch: a shared ~/miniforge3/pkgs cache raced with a parallel build and
# corrupted packages (CondaVerificationError); this also keeps tarballs off the home quota.
export CONDA_PKGS_DIRS="/scratch/$USER/conda_pkgs_$SLURM_JOB_ID"; mkdir -p "$CONDA_PKGS_DIRS"
# Bioconductor data packages (GenomeInfoDbData) download from bioconductor.org in a post-link script, which times
# out at Ada's ~10 KB/s; bioconda's installer honours BIOCONDUCTOR_MIRROR, so point it at a local file:// mirror
# holding the tarball (streamed beforehand, md5 still checked by the installer).
export BIOCONDUCTOR_MIRROR="file://$HOME/bear_rerun/biocmirror"
ls -la "$HOME/bear_rerun/biocmirror/packages/3.18/data/annotation/src/contrib/" || { echo "mirror missing"; exit 1; }
conda create -n bear-r -y -c conda-forge -c bioconda --strict-channel-priority \
  r-base=4.3 r-seurat=5 r-seuratobject r-signac r-matrix r-remotes r-devtools r-fnn r-doparallel r-foreach \
  r-dplyr r-readr r-data.table r-xgboost r-glmnet r-glmnetutils r-bayestestr r-ggpointdensity r-pals r-pbapply \
  r-uwot r-patchwork r-igraph r-tidygraph r-ggraph r-dendextend r-desctools r-irlba r-pbmcapply r-ggrastr \
  r-ggrepel r-networkd3 r-hdf5r r-optparse r-leidenbase r-terra r-sf r-speedglm r-rhpcblasctl \
  bioconductor-genomicranges bioconductor-summarizedexperiment bioconductor-biovizbase bioconductor-chromvar \
  bioconductor-motifmatchr bioconductor-tfbstools bioconductor-biocparallel bioconductor-rtracklayer \
  bioconductor-biomart bioconductor-granie bioconductor-genomeinfodb bioconductor-ensembldb bioconductor-bsgenome \
  bioconductor-biostrings bioconductor-sparsematrixstats bioconductor-matrixgenerics bioconductor-complexheatmap \
  bioconductor-limma bioconductor-delayedarray bioconductor-delayedmatrixstats bioconductor-batchelor \
  bioconductor-singlecellexperiment bioconductor-monocle bioconductor-cicero bioconductor-gviz \
  bioconductor-annotationfilter bioconductor-variantannotation
rc=$?
echo "[conda] rc=$rc $(date)"
conda activate bear-r && Rscript -e 'for (p in c("Seurat","Signac","GRaNIE","chromVAR","motifmatchr","TFBSTools","cicero")) cat(p, as.character(packageVersion(p)), "\n")'
du -sh "${CONDA_PREFIX:-none}"; rm -rf "$CONDA_PKGS_DIRS"; echo "[done] home=$(df -h ~ | tail -1)"
