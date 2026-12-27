#!/bin/bash
# Install a period-consistent Seurat stack into a SEPARATE library, ~/bear_rerun/rlib_paper, so the shared `bear-r` env
# is untouched. Jobs opt in with PAPER_VERSIONS=1 (run_method.sh puts the library first on R's search path).
# The paper's Methods list R 4.3.2, Seurat 5.0.0 and "Signac 1.17.1". Signac 1.17.1 (Apr 2026) REMOVED RunChromVAR()
# (chromVAR left Bioconductor 3.23), which the authors' TRIPOD script calls, so their runs cannot have used it. Seurat
# 5.0.0 and R 4.3.2 date from Oct 2023, so the matching Signac is the Nov 2023 release: 1.12.0 (still has RunChromVAR).
# Installed: Seurat 5.0.0, SeuratObject 5.0.1 (Nov 2023), Signac 1.12.0, and leiden (imported by Seurat 5.0.0 only).
# Tarballs from CRAN / CRAN archive, streamed to ~/bear_rerun/pkgs.
#   sbatch slurm/bear/rerun/env_install_paper_versions.sh
#SBATCH --job-name=bear-paperver
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=bear_rerun/logs/paperver_%j.out
set -uo pipefail
B=$HOME/bear_rerun; L=$B/rlib_paper; mkdir -p "$L"
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate bear-r
for t in leiden_0.4.3.1 SeuratObject_5.0.1 Seurat_5.0.0 Signac_1.12.0; do
  R CMD INSTALL --no-docs --no-multiarch -l "$L" "$B/pkgs/$t.tar.gz" 2>&1 | tail -4
done
R_LIBS="$L" Rscript -e 'suppressMessages({library(Seurat); library(Signac)}); for (p in c("Seurat","SeuratObject","Signac","leiden")) cat(sprintf("%-14s %s\n", p, as.character(packageVersion(p))))'
