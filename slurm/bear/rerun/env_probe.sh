#!/bin/bash
# Probe which R / Bioconductor packages for the BEAR-GRN method re-runs resolve from Ada's conda mirror (dry run).
#SBATCH --job-name=bear-envprobe
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --output=bear_rerun/logs/envprobe_%j.out
source "$HOME/miniforge3/etc/profile.d/conda.sh"
PK="r-base=4.3 r-seurat=5 r-signac r-matrix r-remotes r-devtools r-fnn r-doparallel r-foreach r-dplyr r-readr r-data.table
 r-xgboost r-glmnet r-tidygraph r-ggraph r-dendextend r-desctools r-irlba r-pbmcapply r-ggrastr r-seuratobject
 bioconductor-genomicranges bioconductor-summarizedexperiment bioconductor-biovizbase bioconductor-chromvar
 bioconductor-motifmatchr bioconductor-tfbstools bioconductor-biocparallel bioconductor-rtracklayer bioconductor-biomart
 bioconductor-granie bioconductor-genomeinfodb bioconductor-ensembldb bioconductor-bsgenome bioconductor-monocle
 bioconductor-cicero bioconductor-limma bioconductor-delayedarray bioconductor-batchelor r-leidenbase r-terra r-sf"
for p in $PK; do
  if conda create -n probe_tmp --dry-run -c conda-forge -c bioconda "$p" >/dev/null 2>&1; then echo "OK   $p"; else echo "FAIL $p"; fi
done
echo "--- joint solve"
conda create -n probe_tmp --dry-run -c conda-forge -c bioconda $PK 2>&1 | tail -15
