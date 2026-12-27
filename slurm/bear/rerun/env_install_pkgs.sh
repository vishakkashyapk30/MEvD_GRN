#!/bin/bash
# Second stage of the `bear-r` env: install the GitHub-only and Bioconductor data packages from the tarballs that
# were streamed to ~/bear_rerun/pkgs (Ada's outbound internet is ~10 KB/s, bioconductor.org data packages time out),
# then build the reference files the authors' scripts expect but do not ship:
#   ref/hg38/hg38.fa(.fai) + hg38.fa.sizes  (cicero chromosome sizes; genomepy genome for CellOracle's motif scan)
#   ref/hg38.TSS.regions.txt               (DIRECT-NET; columns Chrom Starts Ends genes; only Starts=TSS is used)
# The GRaNIE binding-site folder is built by build_granie_tfbs.R (separate job, needs the HOCOMOCO v12 files).
#   sbatch slurm/bear/rerun/env_install_pkgs.sh
#SBATCH --job-name=bear-inst
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=bear_rerun/logs/install_%j.out
set -uo pipefail
P=$HOME/bear_rerun/pkgs; R=$HOME/bear_rerun/ref; mkdir -p "$R/hg38"
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate bear-r
export CONDA_PKGS_DIRS="/scratch/$USER/conda_pkgs_$SLURM_JOB_ID"; mkdir -p "$CONDA_PKGS_DIRS"
export BIOCONDUCTOR_MIRROR="file://$HOME/bear_rerun/biocmirror"   # see env_build_r.sh
SRC=/scratch/$USER/bear_src_$SLURM_JOB_ID; mkdir -p "$SRC"; trap 'rm -rf "$SRC" "$CONDA_PKGS_DIRS"' EXIT
echo "[start] $(date) host=$(hostname)"

# GitHub packages, in dependency order. Paper versions where a tag exists (Pando 1.1.1, TRIPOD 1.0.0, DIRECT-NET 1.0.0);
# monocle3 is pinned to v1.3.1: it is the release contemporaneous with the paper's R 4.3.2 stack, and unlike
# monocle3 main it does not Import BPCells, which is GitHub-only and so cannot come from conda.
# FigR master is 0.1.0 = paper. Tag tarballs are preferred when present.
pick() { for f in "$@"; do [ -s "$P/$f" ] && { echo "$P/$f"; return; }; done; }
declare -a GH=(
  "BuenColors:$(pick BuenColors.tar.gz)"
  "monocle3:$(pick monocle3_v1.3.1.tar.gz monocle3.tar.gz)"
  "cicero:$(pick cicero_monocle3.tar.gz)"
  "Pando:$(pick Pando_v1.1.1.tar.gz Pando.tar.gz)"
  "FigR:$(pick FigR.tar.gz)"
  "TRIPOD:$(pick TRIPOD_v1.0.0.tar.gz TRIPOD.tar.gz)"
  "DIRECTNET:$(pick DIRECTNET.tar.gz)"
  "SeuratDisk:$(pick SeuratDisk.tar.gz)"
)
for e in "${GH[@]}"; do
  n=${e%%:*}; t=${e#*:}; [ -n "$t" ] || { echo "missing tarball for $n"; exit 1; }
  mkdir -p "$SRC/$n"; tar xzf "$t" -C "$SRC/$n"
  d=$(dirname "$(find "$SRC/$n" -name DESCRIPTION -not -path "*/tests/*" | awk '{print length, $0}' | sort -n | head -1 | cut -d' ' -f2)")
  echo "$n $d $(grep ^Version "$d/DESCRIPTION")"; echo "$d" > "$SRC/$n.dir"
done

# Dependencies of the GitHub packages that the conda env lacks -> conda (r-* on conda-forge, else bioconductor-*).
Rscript - "$SRC" <<'EOF' > "$SRC/missing.txt"
src <- commandArgs(TRUE)[1]
own <- c("BuenColors","monocle3","cicero","Pando","FigR","TRIPOD","DIRECTNET","SeuratDisk")
base <- rownames(installed.packages(priority = "base"))
need <- character()
for (n in own) {
  d <- readLines(file.path(src, paste0(n, ".dir")))
  x <- read.dcf(file.path(d, "DESCRIPTION"), fields = c("Depends", "Imports", "LinkingTo"))
  x <- unlist(strsplit(paste(x[!is.na(x)], collapse = ","), ","))   # not na.omit(): x is a matrix
  x <- trimws(gsub("\\(.*\\)", "", x)); need <- c(need, x[nzchar(x)])
}
need <- setdiff(unique(need), c("R", base, own, rownames(installed.packages())))
cat(need, sep = "\n")
EOF
echo "[deps] missing: $(tr '\n' ' ' < "$SRC/missing.txt")"
CP=(); CRANT=()
while read -r p; do
  [ -n "$p" ] || continue; l=$(echo "$p" | tr 'A-Z' 'a-z')
  if conda search -q -c conda-forge "r-$l" >/dev/null 2>&1; then CP+=("r-$l")
  elif conda search -q -c bioconda "bioconductor-$l" >/dev/null 2>&1; then CP+=("bioconductor-$l")
  else
    # Not packaged for conda (nbpMatching, a TRIPOD dependency): use a CRAN source tarball streamed into pkgs/.
    c=$(ls "$P/${p}_"*.tar.gz 2>/dev/null | head -1)
    if [ -n "$c" ]; then CRANT+=("$c"); echo "[deps] from CRAN tarball: $(basename "$c")"
    else echo "[deps] not on conda and no tarball: $p"; fi
  fi
done < "$SRC/missing.txt"
# Extra packages the authors' scripts load directly (not package deps).
CP+=(r-dosnow r-rmpfr r-optmatch r-cowplot r-reshape2 r-ggplot2 r-hdf5r r-r.utils r-jsonlite)
# conda pins the python minor version already installed in the env. bear-r came up with python 3.15, which
# nlopt has no build for, so r-nloptr -> r-lme4 (a monocle3 dependency) made the whole solve unsatisfiable.
# python is incidental in this env (pulled in by reticulate/HDF5 tooling), so pin it down in the same transaction.
CP+=(python=3.12)
echo "[deps] conda install: ${CP[*]}"
conda install -y -c conda-forge -c bioconda --strict-channel-priority "${CP[@]}" || echo "[deps] conda install rc=$?"
python -V 2>&1 | sed "s/^/[deps] /"
for c in ${CRANT[@]+"${CRANT[@]}"}; do
  R CMD INSTALL "$c" > "$SRC/inst_cran.log" 2>&1 && echo "[ok] $(basename "$c")" \
    || { echo "[FAIL] $(basename "$c")"; tail -15 "$SRC/inst_cran.log"; }
done

# Data packages (Bioconductor 3.18 versions) then GitHub packages. The mouse pair is needed only for the 5 mm10
# datasets; it is installed as soon as the tarballs arrive, and skipped (with a note) until then.
for t in JASPAR2020_0.99.10 JASPAR2016_1.30.0 EnsDb.Hsapiens.v86_2.99.0 BSgenome.Hsapiens.UCSC.hg38_1.4.5 \
         EnsDb.Mmusculus.v79_2.99.0 BSgenome.Mmusculus.UCSC.mm10_1.4.3; do
  case "$t" in *Mmusculus*) [ -s "$P/$t.tar.gz" ] || { echo "[skip] $t not streamed yet (mouse datasets only)"; continue; };; esac
  [ -s "$P/$t.tar.gz" ] || { echo "missing $t"; exit 1; }
  pk=${t%_*}; vv=${t##*_}
  if [ "$(Rscript -e 'cat(tryCatch(as.character(packageVersion(commandArgs(TRUE)[1])), error=function(e) ""))' "$pk" 2>/dev/null)" = "$vv" ]; then
    echo "[have] $t"; continue
  fi
  R CMD INSTALL --no-test-load "$P/$t.tar.gz" > "$SRC/inst_$t.log" 2>&1 && echo "[ok] $t" || { echo "[FAIL] $t"; tail -20 "$SRC/inst_$t.log"; }
done
# The paper used GRaNIE 1.10.0, but Bioconductor 3.18 (the release paired with R 4.3) ships 1.6.1, which conda
# installed. 1.10.0 declares R (>= 4.2.0), so install it from source over the conda build to match the paper.
if [ "$(Rscript -e 'cat(tryCatch(as.character(packageVersion("GRaNIE")), error=function(e) ""))' 2>/dev/null)" = "1.10.0" ]; then
  echo "[have] GRaNIE 1.10.0"
elif [ -s "$P/GRaNIE_1.10.0.tar.gz" ]; then
  R CMD INSTALL --no-test-load "$P/GRaNIE_1.10.0.tar.gz" > "$SRC/inst_granie.log" 2>&1 \
    && echo "[ok] GRaNIE 1.10.0 (over conda 1.6.1)" || { echo "[FAIL] GRaNIE 1.10.0 - keeping conda build"; tail -25 "$SRC/inst_granie.log"; }
else
  echo "[skip] GRaNIE 1.10.0 tarball not streamed; the conda 1.6.1 build stays (deviation from the paper)"
fi
for e in "${GH[@]}"; do
  n=${e%%:*}; d=$(cat "$SRC/$n.dir")
  v=$(grep -m1 ^Version "$d/DESCRIPTION" | awk '{print $2}')
  # FORCE_GH="DIRECTNET Pando" reinstalls those regardless of version (two DIRECT-NET branches both say 0.0.1).
  case " ${FORCE_GH:-} " in *" $n "*) v=__force__;; esac
  if [ "$(Rscript -e 'cat(tryCatch(as.character(packageVersion(commandArgs(TRUE)[1])), error=function(e) ""))' "$n" 2>/dev/null)" = "$v" ]; then
    echo "[have] $n $v"; continue
  fi
  R CMD INSTALL --no-test-load "$d" > "$SRC/inst_$n.log" 2>&1 && echo "[ok] $n" || { echo "[FAIL] $n"; tail -30 "$SRC/inst_$n.log"; }
done
Rscript -e 'for (p in c("Seurat","Signac","Pando","FigR","TRIPOD","DIRECTNET","cicero","monocle3","GRaNIE","SeuratDisk","BuenColors","JASPAR2020","EnsDb.Hsapiens.v86","BSgenome.Hsapiens.UCSC.hg38","EnsDb.Mmusculus.v79","BSgenome.Mmusculus.UCSC.mm10")) cat(sprintf("%-28s %s\n", p, tryCatch(as.character(packageVersion(p)), error = function(e) "MISSING")))'

# Reference files are built by build_refs.sh (per genome), so that hg38 and mm10 use the same code path and the
# same TSS source (the Ensembl GTF that DIRECT-NET's own script downloads).
echo "[refs] see build_refs.sh"
du -sh "${CONDA_PREFIX:-none}" 2>/dev/null; echo "[done] $(date) home=$(df -h ~ | tail -1)"
