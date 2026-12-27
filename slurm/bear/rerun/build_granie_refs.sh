#!/bin/bash
# Offline reference files for the GRaNIE re-run (run_method.sh METHOD=GRaNIE):
#  1. ref/EnsDb.Hsapiens.v113.sqlite  EnsDb built from the Ensembl 113 GTF; stands in for the "newest EnsDb" GRaNIE's
#     addData would fetch from AnnotationHub (~100 MB, not downloadable at Ada's ~10 KB/s).
#  2. ref/granie_tfbs_H12INVIVO/      one <ID>_TFBS.bed.gz per HOCOMOCO v12 H12INVIVO motif + translationTable.csv
#     (ID SYMBOL ENSEMBL, space-separated). The authors used GRaNIE's prebuilt PWMScan genome-wide scan of the same
#     motif collection, whose download is offline (404). Substitute: motifmatchr scan of the dataset's peaks with the
#     H12INVIVO count matrices at p < 1e-5 (PWMScan's default cut-off in GRaNIE/diffTF). Only sites inside peaks matter
#     to GRaNIE (overlapPeaksAndTFBS), so scanning the peaks rather than the genome loses nothing.
#   sbatch --export=ALL,DS=K562 slurm/bear/rerun/build_granie_refs.sh
#SBATCH --job-name=bear-granieref
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=bear_rerun/logs/granieref_%j.out
set -uo pipefail
DS="${DS:-K562}"; MASTER=ada-gw2; SH=/share1/$USER/mevd_grn/bear
P=$HOME/bear_rerun/pkgs; R=$HOME/bear_rerun/ref; mkdir -p "$R"
SCR=/scratch/$USER/granieref_${SLURM_JOB_ID:-local}; mkdir -p "$SCR"; trap 'rm -rf "$SCR"' EXIT
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate bear-r
case "$DS" in K562) ATAC=subsampled_ATAC_K562_human_filtered.csv;; *) echo "add $DS"; exit 1;; esac
rsync -a "$MASTER:$SH/INPUT.DATA/$DS/$ATAC" "$SCR/" || { echo "stage failed"; exit 1; }
cut -d, -f1 "$SCR/$ATAC" | tail -n +2 | tr -d '"' > "$SCR/peaks.txt"
echo "[start] $(date) peaks=$(wc -l < "$SCR/peaks.txt")"
Rscript - "$P" "$R" "$SCR/peaks.txt" "${SLURM_CPUS_PER_TASK:-8}" <<'EOF'
suppressMessages({library(ensembldb); library(GenomicRanges); library(motifmatchr); library(TFBSTools)
                  library(BSgenome.Hsapiens.UCSC.hg38); library(jsonlite)})
a <- commandArgs(TRUE); P <- a[1]; R <- a[2]; peaks_file <- a[3]; nc <- as.integer(a[4])
ensdb <- file.path(R, "EnsDb.Hsapiens.v113.sqlite")
if (!file.exists(ensdb)) {
  f <- ensDbFromGtf(file.path(P, "Homo_sapiens.GRCh38.113.gtf.gz"), outfile = ensdb,
                    organism = "Homo_sapiens", genomeVersion = "GRCh38", version = 113)
  cat("[ensdb]", f, "\n")
}
edb <- EnsDb(ensdb); g <- genes(edb, columns = c("gene_id", "gene_name"))
sym2ens <- tapply(g$gene_id, g$gene_name, function(x) sort(x)[1])
cat("[ensdb] genes", length(g), "\n")

recs <- lapply(readLines(file.path(P, "H12INVIVO_annotation.jsonl")), fromJSON, simplifyVector = TRUE)
ids <- vapply(recs, `[[`, "", "name")
sym <- vapply(recs, function(r) { h <- r$masterlist_info$species$HUMAN; if (is.null(h)) NA_character_ else h$gene_symbol }, "")
keep <- !is.na(sym)
cat("[motifs]", length(recs), "total,", sum(keep), "with a human gene symbol\n")
pfms <- do.call(PFMatrixList, setNames(lapply(which(keep), function(i) {
  m <- t(as.matrix(recs[[i]]$pcm)); rownames(m) <- c("A", "C", "G", "T")
  PFMatrix(ID = ids[i], name = sym[i], profileMatrix = round(m))
}), ids[keep]))

out <- file.path(R, "granie_tfbs_H12INVIVO"); dir.create(out, showWarnings = FALSE)
pk <- readLines(peaks_file)
gr <- GRanges(sub(":.*", "", pk), IRanges(as.integer(sub(".*:(\\d+)-.*", "\\1", pk)), as.integer(sub(".*-", "", pk))))
gr <- gr[as.character(seqnames(gr)) %in% paste0("chr", c(1:22, "X", "Y"))]
cat("[peaks]", length(gr), "on standard chromosomes\n")
chunks <- split(seq_along(pfms), ceiling(seq_along(pfms) / 100))
written <- character()
for (ch in chunks) {
  pos <- matchMotifs(pfms[ch], gr, genome = BSgenome.Hsapiens.UCSC.hg38, out = "positions", p.cutoff = 1e-5)
  for (j in seq_along(ch)) {
    id <- names(pfms)[ch[j]]; x <- pos[[j]]
    if (length(x) == 0) next
    written <- c(written, id)
    bed <- data.frame(as.character(seqnames(x)), start(x) - 1L, end(x), id, round(x$score, 3), as.character(strand(x)))
    con <- gzfile(file.path(out, paste0(id, "_TFBS.bed.gz")), "w")
    write.table(bed, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE); close(con)
  }
  cat("[scan]", max(ch), "/", length(pfms), format(Sys.time()), "\n")
}
tt <- data.frame(ID = names(pfms), SYMBOL = sym[keep], ENSEMBL = unname(sym2ens[sym[keep]]))
cat("[translation] motifs without an Ensembl ID:", sum(is.na(tt$ENSEMBL)), "\n")
cat("[translation] motifs with no site in any peak:", sum(!tt$ID %in% written), "\n")
tt <- tt[!is.na(tt$ENSEMBL) & tt$ID %in% written, ]
write.table(tt, file.path(out, "translationTable.csv"), sep = " ", quote = FALSE, row.names = FALSE)
cat("[done]", nrow(tt), "motifs in the translation table\n")
EOF
echo "[end] $(date) $(du -sh "$R/granie_tfbs_H12INVIVO" | cut -f1)"
