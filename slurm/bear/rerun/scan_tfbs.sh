#!/bin/bash
# Experiment: rescan one human dataset's peaks with the H12INVIVO motifs at a chosen motifmatchr p cutoff, into
# ref/granie_tfbs_H12INVIVO_hg38_p<CUT>/ (name column = HOCOMOCO mnemonic, as in the released human GRaNIE networks).
# The authors' PWMScan cutoff is unknown; the released K562 network has 818k edges vs 654k at p<1e-5, so a looser
# cutoff is calibrated against that edge count.
#   sbatch --export=ALL,DSS="K562 Macrophage_S1 Macrophage_S2 iPS",CUTS="2e-5" slurm/bear/rerun/scan_tfbs.sh
#SBATCH --job-name=bear-scan
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=bear_rerun/logs/scan_%j.out
set -uo pipefail
DSS="${DSS:-K562}"; CUTS="${CUTS:-5e-5}"; B=$HOME/bear_rerun; R=$B/ref; SH=/share1/$USER/mevd_grn/bear
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate bear-r
SCR=/scratch/$USER/scan_${SLURM_JOB_ID:-local}; mkdir -p "$SCR"; trap 'rm -rf "$SCR"' EXIT
for DS in $DSS; do
  case "$DS" in K562) A=subsampled_ATAC_K562_human_filtered.csv;; Macrophage_S1) A=subsampled_ATAC_Macrophase_buffer1_filtered.csv;;
    Macrophage_S2) A=subsampled_ATAC_Macrophase_buffer2_filtered.csv;; iPS) A=filtered_multiomics_common_ATAC_iPS_cell_L2.csv;; esac
  ssh -n ada-gw2 "cut -d, -f1 $SH/INPUT.DATA/$DS/$A" | tail -n +2 | tr -d '"' >> "$SCR/peaks_all.txt"
done
sort -u "$SCR/peaks_all.txt" > "$SCR/peaks.txt"
echo "[peaks] $(wc -l < "$SCR/peaks.txt")"
Rscript - "$B/pkgs" "$R" "$SCR/peaks.txt" "$CUTS" <<'RS'
suppressMessages({library(GenomicRanges); library(motifmatchr); library(TFBSTools); library(jsonlite); library(BSgenome.Hsapiens.UCSC.hg38)})
a <- commandArgs(TRUE); P <- a[1]; R <- a[2]; pk <- readLines(a[3]); cuts <- strsplit(a[4], " ")[[1]]
bsg <- BSgenome.Hsapiens.UCSC.hg38
recs <- lapply(readLines(file.path(P, "H12INVIVO_annotation.jsonl")), fromJSON, simplifyVector = TRUE)
ids <- vapply(recs, `[[`, "", "name")
sym <- vapply(recs, function(r) { h <- r$masterlist_info$species[["HUMAN"]]; if (is.null(h)) NA_character_ else h$gene_symbol }, "")
keep <- !is.na(sym)
pfms <- do.call(PFMatrixList, setNames(lapply(which(keep), function(i) {
  m <- t(as.matrix(recs[[i]]$pcm)); rownames(m) <- c("A", "C", "G", "T")
  PFMatrix(ID = ids[i], name = sym[i], profileMatrix = round(m)) }), ids[keep]))
ok <- grepl("^chr[0-9XY]+[:-]\\d+-\\d+$", pk)
gr <- GRanges(sub("[:-]\\d+-\\d+$", "", pk[ok]), IRanges(as.integer(sub(".*[:-](\\d+)-\\d+$", "\\1", pk[ok])), as.integer(sub(".*-", "", pk[ok]))))
gr <- gr[as.character(seqnames(gr)) %in% paste0("chr", c(1:22, "X", "Y"))]
tt0 <- read.table(file.path(R, "granie_tfbs_H12INVIVO_hg38", "translationTable.csv"), header = TRUE, sep = " ")
for (cut in cuts) {
  out <- file.path(R, paste0("granie_tfbs_H12INVIVO_hg38_p", cut)); dir.create(out, showWarnings = FALSE); written <- character()
  for (ch in split(seq_along(pfms), ceiling(seq_along(pfms) / 100))) {
    pos <- matchMotifs(pfms[ch], gr, genome = bsg, out = "positions", p.cutoff = as.numeric(cut))
    for (j in seq_along(ch)) { id <- names(pfms)[ch[j]]; x <- pos[[j]]; if (length(x) == 0) next
      written <- c(written, id)
      bed <- data.frame(as.character(seqnames(x)), start(x) - 1L, end(x), id, round(x$score, 3), as.character(strand(x)))
      con <- gzfile(file.path(out, paste0(id, "_TFBS.bed.gz")), "w"); write.table(bed, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE); close(con) }
    cat("[scan]", cut, max(ch), "/", length(pfms), format(Sys.time()), "\n") }
  write.table(tt0[tt0$ID %in% written, ], file.path(out, "translationTable.csv"), sep = " ", quote = FALSE, row.names = FALSE)
  cat("[done]", cut, length(written), "motifs\n") }
RS
