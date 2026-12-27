#!/bin/bash
# Install TRIPOD from the GitHub `main` snapshot (DESCRIPTION Version: 1.0.0) into its own library
# ~/bear_rerun/rlib_tripod_main. The paper cites "TRIPOD (v1.0.0)", but the repository's v1.0.0 TAG carries
# DESCRIPTION Version 0.0.1 and different code in R/core.R, core2.R and influence.R; only `main` reports 1.0.0.
# Jobs opt in with TRIPOD_MAIN=1 (run_method.sh).
#   sbatch slurm/bear/rerun/env_install_tripod_main.sh        (needs ~/bear_rerun/pkgs/TRIPOD.tar.gz = main snapshot)
#SBATCH --job-name=bear-tripmain
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=bear_rerun/logs/tripmain_%j.out
set -uo pipefail
B=$HOME/bear_rerun; L=$B/rlib_tripod_main; mkdir -p "$L"; S=/scratch/$USER/tripmain_$$; mkdir -p "$S"; trap 'rm -rf "$S"' EXIT
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate bear-r
tar xzf "$B/pkgs/TRIPOD.tar.gz" -C "$S"
d=$(dirname "$(find "$S" -name DESCRIPTION -not -path '*/tests/*' | awk '{print length, $0}' | sort -n | head -1 | cut -d' ' -f2)")
grep ^Version "$d/DESCRIPTION"
R CMD INSTALL --no-docs --no-multiarch -l "$L" "$d" 2>&1 | tail -3
R_LIBS="$L" Rscript -e 'cat("TRIPOD", as.character(packageVersion("TRIPOD")), "from", find.package("TRIPOD"), "\n")'
