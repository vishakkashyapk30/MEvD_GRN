#!/bin/bash
# Stage one dataset's RNA/ATAC CSV pair into DEST for linger_run.sh / scenicplus_run.sh, with the same optional input
# modes as run_method.sh (whose inline copy of this logic was tested on the 7 scripted methods; keep the two in sync):
#   STAB_IDX=1..10      stability subsample i of the authors' INPUT.DATA.STABILITY lists (K562, Macrophage_S1/S2 only)
#   PERTURB=<mode>      gene_shuffle | atac_gene_shuffle | cell_shuffle, one fixed permutation per PERTURB_SEED (default 1)
# usage: stage_inputs.sh <DS> <RNA file name> <ATAC file name> <DEST dir> <scratch dir>
set -uo pipefail
DS=$1; RNA=$2; ATAC=$3; DEST=$4; TMP=$5
MASTER=ada-gw2; SH=/share1/$USER/mevd_grn/bear
RS="$HOME/miniforge3/envs/bear-r/bin/Rscript"
mkdir -p "$DEST" "$TMP"
if [ -n "${STAB_IDX:-}" ]; then
  case "$DS" in
    K562)          SR=K562_multiomics_70_subsampled_stability_RNA_list.rds; SA=K562_multiomics_70_subsampled_stability_ATAC_list.rds;;
    Macrophage_S1) SR=subsampled_70_RNA_Macrophase_buffer1_stability.rds; SA=subsampled_70_ATAC_Macrophase_buffer1_stability.rds;;
    Macrophage_S2) SR=subsampled_70_RNA_Macrophase_buffer2_stability.rds; SA=subsampled_70_ATAC_Macrophase_buffer2_stability.rds;;
    *) echo "no stability subsamples for $DS"; exit 1;;
  esac
  rsync -a "$MASTER:$SH/INPUT.DATA.STABILITY/$DS/$SR" "$MASTER:$SH/INPUT.DATA.STABILITY/$DS/$SA" "$TMP/" || { echo "stability stage failed"; exit 1; }
  "$RS" - "$TMP/$SR" "$DEST/$RNA" "$TMP/$SA" "$DEST/$ATAC" "$STAB_IDX" <<'RS' || { echo "stability convert failed"; exit 1; }
a <- commandArgs(TRUE); i <- as.integer(a[5])
for (k in c(1, 3)) {
  x <- readRDS(a[k])[[i]]
  if (!is.numeric(x[[1]])) { rownames(x) <- as.character(x[[1]]); x <- x[, -1, drop = FALSE] }
  colnames(x) <- sub("\\.(\\d+)$", "-\\1", colnames(x))   # R's make.names turned "-1" barcodes into ".1"
  write.csv(x, a[k + 1], quote = TRUE)
  cat(sprintf("[stab] subsample %d: %s %d features x %d cells\n", i, basename(a[k + 1]), nrow(x), ncol(x)))
}
RS
  rm -f "$TMP/$SR" "$TMP/$SA"
else
  rsync -a "$MASTER:$SH/INPUT.DATA/$DS/$RNA" "$MASTER:$SH/INPUT.DATA/$DS/$ATAC" "$DEST/" || { echo "input stage failed"; exit 1; }
fi
if [ -n "${PERTURB:-}" ]; then
  "$RS" - "$DEST/$RNA" "$DEST/$ATAC" "$PERTURB" "${PERTURB_SEED:-1}" <<'RS' || { echo "perturbation failed"; exit 1; }
suppressMessages(library(data.table))
a <- commandArgs(TRUE); mode <- a[3]; set.seed(as.integer(a[4]))
rd <- function(f) { x <- fread(f, header = TRUE); setnames(x, 1, "V1"); x }
wr <- function(x, f) { setnames(x, 1, ""); fwrite(x, f, quote = TRUE) }
permrows <- function(x) { v <- x[, -1]; x2 <- cbind(x[, 1], v[sample(nrow(v))]); setnames(x2, names(x)); x2 }
if (mode %in% c("gene_shuffle", "atac_gene_shuffle")) { r <- rd(a[1]); wr(permrows(r), a[1]); cat("[perturb] RNA rows permuted\n") }
if (mode == "atac_gene_shuffle") { p <- rd(a[2]); wr(permrows(p), a[2]); cat("[perturb] ATAC rows permuted\n") }
if (mode == "cell_shuffle") {
  p <- rd(a[2]); cells <- names(p)[-1]; o <- sample(length(cells))
  v <- p[, -1][, o, with = FALSE]; setnames(v, cells); p2 <- cbind(p[, 1], v); setnames(p2, 1, "V1"); wr(p2, a[2])
  cat("[perturb] ATAC cell labels permuted\n")
}
if (!mode %in% c("gene_shuffle", "atac_gene_shuffle", "cell_shuffle")) stop("unknown PERTURB ", mode)
RS
fi
exit 0
