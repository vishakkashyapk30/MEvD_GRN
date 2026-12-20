#!/bin/bash
# Build every offline reference file the authors' scripts need for one genome. Ada's outbound link is ~10 KB/s, so
# nothing here may download at run time; all inputs come from ~/bear_rerun/pkgs (streamed from the laptop).
#   ref/<genome>/<genome>.fa(.sizes)        cicero chromosome sizes; genomepy genome for CellOracle's motif scan
#   ref/<genome>.TSS.regions.txt            DIRECT-NET (columns Chrom Starts Ends genes; only Starts=TSS is used)
#   ref/EnsDb.<...>.sqlite                  GRaNIE genome annotation (stands in for its AnnotationHub download)
#   ref/granie_tfbs_H12INVIVO_<genome>/     one <ID>_TFBS.bed.gz per HOCOMOCO v12 H12INVIVO motif + translationTable
#   ref/EnsDb.<...>_UCSC_<genome>.rds       Pando-XGB mouse annotation (mm10 only)
#   ref/cisBP_mouse_pfms_2021.rds           Pando-XGB mouse motifs (mm10 only; substitute, see below)
# Deviations from the paper, both forced and both flagged in the write-up:
#  * The authors used GRaNIE's prebuilt PWMScan genome-wide scan of HOCOMOCO v12; that download is offline (404).
#    Substitute: motifmatchr scan of the union of this genome's dataset peaks with the same H12INVIVO collection at
#    p < 2e-5 (cutoff calibrated on K562, see step 6). GRaNIE only uses sites inside peaks (overlapPeaksAndTFBS), so
#    restricting the scan loses nothing. Human TF names are HOCOMOCO mnemonics (as in the released networks), mouse
#    names are gene symbols.
#  * The authors' CIS-BP 2021 mouse PFM file is not distributed. Substitute: the mouse entries of H12INVIVO.
#   sbatch --export=ALL,GENOME=hg38 slurm/bear/rerun/build_refs.sh
#SBATCH --job-name=bear-refs
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=bear_rerun/logs/refs_%j.out
set -uo pipefail
GENOME="${GENOME:-hg38}"; MASTER=ada-gw2; SH=/share1/$USER/mevd_grn/bear
P=$HOME/bear_rerun/pkgs; R=$HOME/bear_rerun/ref; mkdir -p "$R/$GENOME"
SCR=/scratch/$USER/refs_${SLURM_JOB_ID:-local}; mkdir -p "$SCR"; trap 'rm -rf "$SCR"' EXIT
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate bear-r
export R_PROFILE_USER=$HOME/bear_rerun/scripts/offline_Rprofile.R   # offline UCSC chromInfo; see that file
case "$GENOME" in
  hg38) DSETS="K562 Macrophage_S1 Macrophage_S2 iPS"
        ATACS="subsampled_ATAC_K562_human_filtered.csv subsampled_ATAC_Macrophase_buffer1_filtered.csv subsampled_ATAC_Macrophase_buffer2_filtered.csv filtered_multiomics_common_ATAC_iPS_cell_L2.csv";;
  mm10) DSETS="mESC_E7.5_rep1 mESC_E7.5_rep2 mESC_E8.5_rep1 mESC_E8.5_rep2 Naive_mESC"
        ATACS="subsampled_ATAC_all_cells_E7.5_rep1.csv subsampled_ATAC_all_cells_E7.5_rep2.csv subsampled_ATAC_all_cells_E8.5_rep1.csv subsampled_ATAC_all_cells_E8.5_rep2.csv subsampled_ATAC_Unpaired_Naive_mESC.csv";;
  *) echo "unknown GENOME $GENOME"; exit 1;;
esac
echo "[start] $(date) host=$(hostname) GENOME=$GENOME"
# Peak names only (first CSV column), unioned over this genome's datasets.
set -- $ATACS
for d in $DSETS; do
  a=$1; shift
  ssh -n "$MASTER" "cut -d, -f1 $SH/INPUT.DATA/$d/$a" | tail -n +2 | tr -d '"' >> "$SCR/peaks_all.txt" \
    || { echo "peak stage failed for $d"; exit 1; }
  echo "[peaks] $d cumulative=$(wc -l < "$SCR/peaks_all.txt")"
done
sort -u "$SCR/peaks_all.txt" > "$SCR/peaks.txt"
echo "[peaks] union=$(wc -l < "$SCR/peaks.txt")"

Rscript - "$P" "$R" "$SCR/peaks.txt" "$GENOME" <<'EOF'
suppressMessages({library(ensembldb); library(GenomicRanges); library(motifmatchr); library(TFBSTools); library(jsonlite)})
a <- commandArgs(TRUE); P <- a[1]; R <- a[2]; peaks_file <- a[3]; G <- a[4]
if (G == "hg38") {
  suppressMessages(library(BSgenome.Hsapiens.UCSC.hg38)); bsg <- BSgenome.Hsapiens.UCSC.hg38
  gtf <- "Homo_sapiens.GRCh38.113.gtf.gz"; ensdb <- file.path(R, "EnsDb.Hsapiens.v113.sqlite")
  org <- "Homo_sapiens"; gv <- "GRCh38"; ver <- 113L; chr <- paste0("chr", c(1:22, "X", "Y", "M")); sp <- "HUMAN"
} else {
  suppressMessages(library(BSgenome.Mmusculus.UCSC.mm10)); bsg <- BSgenome.Mmusculus.UCSC.mm10
  gtf <- "Mus_musculus.GRCm38.102.gtf.gz"; ensdb <- file.path(R, "EnsDb.Mmusculus.GRCm38.102.sqlite")
  org <- "Mus_musculus"; gv <- "GRCm38"; ver <- 102L; chr <- paste0("chr", c(1:19, "X", "Y", "M")); sp <- "MOUSE"
}
main <- sub("chrM$", "", chr); main <- main[nzchar(main)]

## 1. EnsDb from the Ensembl GTF (GRaNIE annotation; also the TSS source).
if (!file.exists(ensdb)) {
  ensDbFromGtf(file.path(P, gtf), outfile = ensdb, organism = org, genomeVersion = gv, version = ver)
  cat("[ensdb] built", ensdb, "\n")
}
edb <- EnsDb(ensdb)

## 2. Genome FASTA + chromosome sizes (cicero, genomepy).
fa <- file.path(R, G, paste0(G, ".fa"))
if (!file.exists(fa)) {
  suppressMessages(library(Biostrings))
  s <- DNAStringSet(lapply(chr, function(x) bsg[[x]])); names(s) <- chr
  writeXStringSet(s, fa, width = 60); cat("[fa] written\n")
}
sz <- GenomeInfoDb::seqlengths(bsg)[chr]
write.table(data.frame(chr, sz), file.path(R, G, paste0(G, ".fa.sizes")), sep = "\t",
            quote = FALSE, row.names = FALSE, col.names = FALSE)

## 3. DIRECT-NET TSS table (strand-aware gene starts).
g <- genes(edb, filter = AnnotationFilter::SeqNameFilter(sub("^chr", "", setdiff(chr, "chrM"))))
tss <- ifelse(as.character(strand(g)) == "-", end(g), start(g))
d <- data.frame(Chrom = paste0("chr", as.character(seqnames(g))), Starts = tss, Ends = tss + 1L, genes = g$gene_name)
d <- d[nzchar(d$genes), ]
write.table(d, file.path(R, paste0(G, ".TSS.regions.txt")), sep = "\t", quote = FALSE, row.names = FALSE)
cat("[tss] rows", nrow(d), "\n")

## 4. HOCOMOCO v12 H12INVIVO motifs -> PFMatrixList for this species.
recs <- lapply(readLines(file.path(P, "H12INVIVO_annotation.jsonl")), fromJSON, simplifyVector = TRUE)
ids <- vapply(recs, `[[`, "", "name")
sym <- vapply(recs, function(r) { h <- r$masterlist_info$species[[sp]]; if (is.null(h)) NA_character_ else h$gene_symbol }, "")
keep <- !is.na(sym)
cat("[motifs]", length(recs), "total,", sum(keep), "with a", sp, "gene symbol\n")
pfms <- do.call(PFMatrixList, setNames(lapply(which(keep), function(i) {
  m <- t(as.matrix(recs[[i]]$pcm)); rownames(m) <- c("A", "C", "G", "T")
  PFMatrix(ID = ids[i], name = sym[i], profileMatrix = round(m))
}), ids[keep]))

## 5. Pando-XGB mouse inputs (the authors' CIS-BP file is not distributed; H12INVIVO mouse motifs stand in).
if (G == "mm10") {
  saveRDS(pfms, file.path(R, "cisBP_mouse_pfms_2021.rds"))
  # Exactly the object the authors' commented-out line saved: GetGRangesFromEnsDb(EnsDb.Mmusculus.v79), UCSC style.
  suppressMessages({library(Signac); library(EnsDb.Mmusculus.v79); library(biovizBase)})
  annot <- Signac::GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
  GenomeInfoDb::seqlevelsStyle(annot) <- "UCSC"; GenomeInfoDb::genome(annot) <- "mm10"
  saveRDS(annot, file.path(R, "EnsDb.Mmusculus.v79_UCSC_mm10.rds"))
  cat("[pando-mouse] PFMs", length(pfms), "annotation", length(annot), "\n")
}

## 6. GRaNIE binding sites: scan the union of peaks.
# The authors' PWMScan cutoff is unknown. Calibrated on K562 against the released network (818,216 edges): p<1e-5 gives
# 654k edges / ChIP AUPRC 0.360, p<2e-5 gives 871k / 0.367 (released 0.368), so 2e-5 is used for both genomes (mouse released edge counts: 301k E7.5_rep2, 582k Naive vs 195k, 537k at 1e-5).
pcut <- 2e-5
out <- file.path(R, paste0("granie_tfbs_H12INVIVO_", G)); dir.create(out, showWarnings = FALSE)
pk <- readLines(peaks_file)
ok <- grepl("^chr[0-9XY]+[:-]\\d+-\\d+$", pk)
gr <- GRanges(sub("[:-]\\d+-\\d+$", "", pk[ok]),
              IRanges(as.integer(sub(".*[:-](\\d+)-\\d+$", "\\1", pk[ok])), as.integer(sub(".*-", "", pk[ok]))))
gr <- gr[as.character(seqnames(gr)) %in% main]
cat("[peaks]", length(gr), "usable of", length(pk), "\n")
written <- character()
chunks <- split(seq_along(pfms), ceiling(seq_along(pfms) / 100))
for (ch in chunks) {
  pos <- matchMotifs(pfms[ch], gr, genome = bsg, out = "positions", p.cutoff = pcut)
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
gmap <- genes(edb, columns = c("gene_id", "gene_name"))
sym2ens <- tapply(gmap$gene_id, gmap$gene_name, function(x) sort(x)[1])
# The released HUMAN GRaNIE networks name TFs by HOCOMOCO mnemonic (ZN148, LRRF1, AP2C: 343/343 K562 names are the
# prefixes of the motif IDs), not by gene symbol, so the human table's name column is the mnemonic. The released
# MOUSE networks use gene symbols (174/185 E7.5_rep1 names match), so mouse keeps symbols.
tfname <- if (sp == "HUMAN") sub("\\..*$", "", names(pfms)) else sym[keep]
tt <- data.frame(ID = names(pfms), SYMBOL = tfname, ENSEMBL = unname(sym2ens[sym[keep]]))
cat("[translation] no Ensembl ID:", sum(is.na(tt$ENSEMBL)), " no site in any peak:", sum(!tt$ID %in% written), "\n")
tt <- tt[!is.na(tt$ENSEMBL) & tt$ID %in% written, ]
write.table(tt, file.path(out, "translationTable.csv"), sep = " ", quote = FALSE, row.names = FALSE)
cat("[done]", nrow(tt), "motifs in the translation table\n")
EOF
rc=$?
echo "[end] rc=$rc $(date)"; ls -la "$R" "$R/$GENOME" | head -30
du -sh "$R/granie_tfbs_H12INVIVO_$GENOME" 2>/dev/null
exit $rc
