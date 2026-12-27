#!/bin/bash
# Re-run one BEAR-GRN method on one dataset with the AUTHORS' OWN inference script (BEAR-GRN repo, inst/scripts/
# GRN.INFERENCE), patched only where it cannot run outside their HPC: hard-coded setwd()/renv/install lines and View()
# calls are deleted, worker counts are capped to the job's CPUs, missing reference files are pointed at local copies,
# and (for the 5 mouse datasets) the K562 script's human identifiers are swapped for their mm10 equivalents, which is
# what the authors did in their own per-dataset copies. Output:
#   ~/bear_rerun/out/<DS>/<Method>/<network file>   (only the network; the comparison reads the first file there)
#   ~/bear_rerun/out/<DS>_extras/<Method>/          (everything else the script wrote)
#   sbatch --cpus-per-task=12 --export=ALL,METHOD=FigR,DS=K562 slurm/bear/rerun/run_method.sh
# METHOD: Pando | Pando_xgb | FigR | GRaNIE | DIRECTNET | TRIPOD | CellOracle
# DS: K562 | Macrophage_S1 | Macrophage_S2 | iPS | mESC_E7.5_rep1 | mESC_E7.5_rep2 | mESC_E8.5_rep1 | mESC_E8.5_rep2
#     | Naive_mESC
#SBATCH --job-name=bear-rerun
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=60G
#SBATCH --time=2-00:00:00
#SBATCH --output=bear_rerun/logs/run_%x_%j.out
set -uo pipefail
METHOD="${METHOD:?set METHOD}"; DS="${DS:-K562}"
NC="${SLURM_CPUS_PER_TASK:-4}"
MASTER=ada-gw2; SH=/share1/$USER/mevd_grn/bear
B=$HOME/bear_rerun; REF=$B/ref; AUTH=$B/authors/GRN.INFERENCE
SCR=/scratch/$USER/bear_rerun_${SLURM_JOB_ID:-local}; W=$SCR/work
trap 'rm -rf "$SCR"' EXIT
mkdir -p "$W"
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate bear-r
export R_PROFILE_USER=$B/scripts/offline_Rprofile.R
# PAPER_VERSIONS=1: use the Seurat/Signac versions the paper reports (library built by env_install_paper_versions.sh).
[ "${PAPER_VERSIONS:-0}" = 1 ] && export R_LIBS="$B/rlib_paper${R_LIBS:+:$R_LIBS}"
# TRIPOD_MAIN=1: TRIPOD from GitHub main (Version 1.0.0) instead of the v1.0.0 tag (Version 0.0.1); see env_install_tripod_main.sh.
[ "${TRIPOD_MAIN:-0}" = 1 ] && export R_LIBS="$B/rlib_tripod_main${R_LIBS:+:$R_LIBS}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MC_CORES="$NC" BIOCPARALLEL_WORKER_NUMBER="$NC"
echo "[env] host=$(hostname) job=${SLURM_JOB_ID:-} METHOD=$METHOD DS=$DS cpus=$NC $(date)"

# Dataset table: input file names (as on /share1), short tag, genome.
case "$DS" in
  K562)           RNA=subsampled_RNA_K562_human_filtered.csv;        ATAC=subsampled_ATAC_K562_human_filtered.csv;        TAG=K562;  GENOME=hg38;;
  Macrophage_S1)  RNA=subsampled_RNA_Macrophase_buffer1_filtered.csv; ATAC=subsampled_ATAC_Macrophase_buffer1_filtered.csv; TAG=Macrophage_S1; GENOME=hg38;;
  Macrophage_S2)  RNA=subsampled_RNA_Macrophase_buffer2_filtered.csv; ATAC=subsampled_ATAC_Macrophase_buffer2_filtered.csv; TAG=Macrophage_S2; GENOME=hg38;;
  iPS)            RNA=filtered_multiomics_common_RNA_iPS_cell_L2.csv; ATAC=filtered_multiomics_common_ATAC_iPS_cell_L2.csv; TAG=iPS; GENOME=hg38;;
  mESC_E7.5_rep1) RNA=subsampled_RNA_all_cells_E7.5_rep1.csv; ATAC=subsampled_ATAC_all_cells_E7.5_rep1.csv; TAG=E7.5_rep1; GENOME=mm10;;
  mESC_E7.5_rep2) RNA=subsampled_RNA_all_cells_E7.5_rep2.csv; ATAC=subsampled_ATAC_all_cells_E7.5_rep2.csv; TAG=E7.5_rep2; GENOME=mm10;;
  mESC_E8.5_rep1) RNA=subsampled_RNA_all_cells_E8.5_rep1.csv; ATAC=subsampled_ATAC_all_cells_E8.5_rep1.csv; TAG=E8.5_rep1; GENOME=mm10;;
  mESC_E8.5_rep2) RNA=subsampled_RNA_all_cells_E8.5_rep2.csv; ATAC=subsampled_ATAC_all_cells_E8.5_rep2.csv; TAG=E8.5_rep2; GENOME=mm10;;
  Naive_mESC)     RNA=subsampled_RNA_Unpaired_Naive_mESC.csv; ATAC=subsampled_ATAC_Unpaired_Naive_mESC.csv; TAG=Naive_mESC; GENOME=mm10;;
  *) echo "unknown DS $DS"; exit 1;;
esac
if [ "$GENOME" = hg38 ]; then
  ENSDB_PKG=EnsDb.Hsapiens.v86; BSG_PKG=BSgenome.Hsapiens.UCSC.hg38; SPECIES="Homo sapiens"; TAXID=9606; NCHR=22
  GRANIE_ENSDB=$REF/EnsDb.Hsapiens.v113.sqlite; GRANIE_TFBS=$REF/granie_tfbs_H12INVIVO_hg38
  GTF=$REF/Homo_sapiens.GRCh38.113.gtf.gz; MTPAT='^MT-'
else
  ENSDB_PKG=EnsDb.Mmusculus.v79; BSG_PKG=BSgenome.Mmusculus.UCSC.mm10; SPECIES="Mus musculus"; TAXID=10090; NCHR=19
  GRANIE_ENSDB=$REF/EnsDb.Mmusculus.GRCm38.102.sqlite; GRANIE_TFBS=$REF/granie_tfbs_H12INVIVO_mm10
  GTF=$REF/Mus_musculus.GRCm38.102.gtf.gz; MTPAT='^mt-'
fi
# Experiments only: GRANIE_TFBS_OVERRIDE swaps the binding-site folder, OUT_ROOT redirects published networks.
GRANIE_TFBS=${GRANIE_TFBS_OVERRIDE:-$GRANIE_TFBS}
# GRANIE_TFBS_STAGE=<.tar or dir on the gateway>: the authors' own PWMScan binding sites (genome-wide, 1.5-2.5 GB; from the
# BEAR-GRN Zenodo record, GENOME_AND_ANNOTATION.zip). Too large for the home quota, so they live on /share1 and are
# copied to node scratch for the job.
if [ -n "${GRANIE_TFBS_STAGE:-}" ]; then
  # A .tar (the /share1 file-count quota is 3200, a folder of 1.4k motif files does not fit) or a plain folder.
  mkdir -p "$SCR/tfbs"
  case "$GRANIE_TFBS_STAGE" in
    # <name>.tar is stored as <name>.tar.part00, .part01, ... (uploads of one big file crawl over the VPN; parts go in parallel)
    *.tar) rsync -a "$MASTER:${GRANIE_TFBS_STAGE}.part*" "$SCR/" && cat "$SCR"/*.tar.part* | tar xf - -C "$SCR/tfbs" && rm -f "$SCR"/*.tar.part*;;
    *)     rsync -a "$MASTER:$GRANIE_TFBS_STAGE/" "$SCR/tfbs/";;
  esac || { echo "tfbs stage failed"; exit 1; }
  GRANIE_TFBS=$SCR/tfbs
fi
# Fail in seconds, not hours: several of these are first read at the very end of a method's run (DIRECT-NET opens the
# GTF only after ~1.5 h of computing; file.copy() of a missing file just returns FALSE). Dereference symlinks too.
[ "$METHOD" = GRaNIE ] || { GRANIE_ENSDB=$GTF; GRANIE_TFBS=$GTF; }   # GRaNIE-only references
for f in "$GRANIE_ENSDB" "$GRANIE_TFBS" "$GTF" "$REF/$GENOME/$GENOME.fa.sizes" "$REF/$GENOME.TSS.regions.txt" \
         "$REF/$GENOME/$GENOME.fa" "$REF/ucsc/$GENOME/database/chromInfo.txt.gz"; do
  [ -e "$f" ] || { echo "missing reference file: $f"; exit 1; }
done
[ "$GENOME" = mm10 ] && for f in "$REF/cisBP_mouse_pfms_2021.rds" "$REF"/EnsDb.Mmusculus.v79_UCSC_mm10.rds; do
  [ -e "$f" ] || { echo "missing reference file: $f"; exit 1; }
done
if [ -n "${STAB_IDX:-}" ]; then
  # Stability experiment (paper: 10 subsamplings of 70% of the cells, Jaccard of the top 10% edges). The authors' subsamples
  # (Zenodo INPUT.DATA.STABILITY) are R lists of 10 data frames; subsample STAB_IDX is written back as the dataset's usual
  # CSV pair under the usual file names, so every method runs with exactly the patches it gets for the full data.
  case "$DS" in
    K562)          SR=K562_multiomics_70_subsampled_stability_RNA_list.rds; SA=K562_multiomics_70_subsampled_stability_ATAC_list.rds;;
    Macrophage_S1) SR=subsampled_70_RNA_Macrophase_buffer1_stability.rds; SA=subsampled_70_ATAC_Macrophase_buffer1_stability.rds;;
    Macrophage_S2) SR=subsampled_70_RNA_Macrophase_buffer2_stability.rds; SA=subsampled_70_ATAC_Macrophase_buffer2_stability.rds;;
    *) echo "no stability subsamples for $DS"; exit 1;;
  esac
  rsync -a "$MASTER:$SH/INPUT.DATA.STABILITY/$DS/$SR" "$MASTER:$SH/INPUT.DATA.STABILITY/$DS/$SA" "$SCR/" || { echo "stability stage failed"; exit 1; }
  Rscript - "$SCR/$SR" "$W/$RNA" "$SCR/$SA" "$W/$ATAC" "$STAB_IDX" <<'RS' || { echo "stability convert failed"; exit 1; }
a <- commandArgs(TRUE); i <- as.integer(a[5])
for (k in c(1, 3)) {
  x <- readRDS(a[k])[[i]]
  if (!is.numeric(x[[1]])) { rownames(x) <- as.character(x[[1]]); x <- x[, -1, drop = FALSE] }
  colnames(x) <- sub("\\.(\\d+)$", "-\\1", colnames(x))   # R's make.names turned "-1" barcodes into ".1"
  write.csv(x, a[k + 1], quote = TRUE)
  cat(sprintf("[stab] subsample %d: %s %d features x %d cells\n", i, basename(a[k + 1]), nrow(x), ncol(x)))
}
RS
else
rsync -a "$MASTER:$SH/INPUT.DATA/$DS/$RNA" "$MASTER:$SH/INPUT.DATA/$DS/$ATAC" "$W/" || { echo "input stage failed"; exit 1; }
fi
if [ -n "${PERTURB:-}" ]; then
  # Modality perturbation (paper, "Modality contribution analysis"; Supplementary Data 7), one fixed permutation per seed:
  #   cell_shuffle       RNA and ATAC intact, ATAC cell labels permuted (breaks within-cell RNA-ATAC pairing)
  #   gene_shuffle       RNA gene rows permuted (values move to other genes), ATAC unchanged
  #   atac_gene_shuffle  RNA rows and ATAC rows permuted independently, cell pairing kept (near-null baseline)
  Rscript - "$W/$RNA" "$W/$ATAC" "$PERTURB" "${PERTURB_SEED:-1}" <<'RS' || { echo "perturbation failed"; exit 1; }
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
cd "$W"

# Drop the authors' environment lines (their HPC paths, renv, package installs, interactive View()).
clean() {
  sed -E '/^[[:space:]]*setwd\(/d; /^[[:space:]]*renv::/d; /^[[:space:]]*View\(/d;
          /^[[:space:]]*(remotes|devtools)::install_github/d; /^[[:space:]]*BiocManager::install/d' "$1" > "$2"
}
# Point the script at this dataset's files and, for mouse, at the mm10 annotation packages. Every substitution that
# must happen is asserted, so a script the authors change later fails loudly instead of running on the wrong genome.
need() {  # need <file> <pattern> <min-count> <label>
  n=$(grep -cE "$2" "$1"); [ "$n" -ge "$3" ] || { echo "localize: expected >=$3 '$4', found $n in $1"; exit 1; }
}
gone() { ! grep -qE "$2" "$1" || { echo "localize: '$3' still present in $1"; exit 1; }; }
localize() {  # localize <script>
  local f=$1
  # Experiments only: CLUSTER_SEED=<n> sets FindClusters' random.seed (GRaNIE, TRIPOD) to measure run-to-run variation.
  if [ -n "${CLUSTER_SEED:-}" ]; then
    sed -i -E "s/(FindClusters\([^)]*)\)/\1, random.seed = $CLUSTER_SEED)/" "$f"
    grep -q "random.seed = $CLUSTER_SEED" "$f" || { echo "CLUSTER_SEED patch failed in $f"; exit 1; }
  fi
  need "$f" 'subsampled_(RNA|ATAC)_K562_human_filtered\.csv' 2 "K562 input names"
  sed -i "s/subsampled_RNA_K562_human_filtered\.csv/$RNA/g; s/subsampled_ATAC_K562_human_filtered\.csv/$ATAC/g" "$f"
  need "$f" "$(printf '%s' "$RNA" | sed 's/\./\\./g')" 1 "$RNA"
  need "$f" "$(printf '%s' "$ATAC" | sed 's/\./\\./g')" 1 "$ATAC"
  # Only assert the old names are gone for the other datasets: on K562 the substitution is a no-op by construction.
  [ "$DS" = K562 ] || gone "$f" 'K562_human_filtered\.csv' "K562 input name"
  [ "$GENOME" = hg38 ] && return 0
  sed -i "s/EnsDb\.Hsapiens\.v86/$ENSDB_PKG/g; s/BSgenome\.Hsapiens\.UCSC\.hg38/$BSG_PKG/g;
          s/hsapiens_gene_ensembl/mmusculus_gene_ensembl/g;
          s/genome *= *[\"']hg38[\"']/genome = 'mm10'/g; s/genome(annotations) *<- *\"hg38\"/genome(annotations) <- \"mm10\"/g;
          s/\"hg38\"/\"mm10\"/g; s/'hg38'/'mm10'/g;
          s/species *= *9606/species = $TAXID/g; s/species *= *\"Homo sapiens\"/species = \"$SPECIES\"/g;
          s/pattern = \"\\^MT-\"/pattern = \"$MTPAT\"/g;
          s/paste0(\"chr\", 1:22)/paste0(\"chr\", 1:$NCHR)/g" "$f"
  # Assert on code only: the authors' comments mention hg38, and hg38.TSS.regions.txt is renamed by the DIRECTNET
  # branch below (its quote does not abut "hg38", so the substitutions above deliberately leave it alone).
  local left
  left=$(sed 's/#.*//' "$f" | sed 's/hg38\.TSS\.regions\.txt//' | grep -nE 'Hsapiens|hg38|9606|Homo sapiens' | head -3)
  [ -z "$left" ] || { echo "localize: human identifier left in $f: $left"; exit 1; }
  echo "[localize] $f -> $GENOME"
}

# OFF BY DEFAULT (enable with PANDO_PAR=1). Fits genes in parallel via foreach. Tried on K562 Pando-GLM: it needs
# library(foreach) attached (Pando's map_par() uses %dopar% without importing it) and then each forked worker costs
# ~2 GB, so 8 workers were OOM-killed at 22 GB where the serial run peaks at 7.5 GB. Serial is also the authors' protocol.
#   pando_parallel <script> <xgb|glm>
pando_parallel() {
  local f=$1 kind=$2
  need "$f" '^seurat_object <- infer_grn\(' 1 "infer_grn call"
  # Pando's map_par() calls foreach(...) %dopar% ... without importing the operator, so foreach must be attached
  # ("could not find function %dopar%" otherwise) as well as a backend registered.
  sed -i 's/^seurat_object <- infer_grn(/library(foreach)\ndoParallel::registerDoParallel(cores = '"$NC"')\n&/' "$f"
  if [ "$kind" = glm ]; then
    need "$f" '^  method = "glm"$' 1 "glm method argument"
    sed -i 's/^  method = "glm"$/  method = "glm",\n  parallel = TRUE/' "$f"
  else
    need "$f" '^  method *= "xgb",$' 1 "xgb method argument"
    sed -i 's/^  method *= "xgb",$/  method              = "xgb",\n  parallel            = TRUE,/' "$f"
  fi
  need "$f" 'parallel *= *TRUE' 1 "parallel argument"
  need "$f" 'registerDoParallel' 1 "doParallel backend"
  need "$f" '^library\(foreach\)' 1 "foreach attached"
}

# TRIPOD and DIRECT-NET read slot(assay, "counts"), which exists only on Seurat's v3 Assay class. Seurat 5 builds an
# Assay5 by default, and options(Seurat.object.assay.version = "v3") is NOT enough on its own: both scripts read the
# counts as a dense data.frame, and CreateSeuratObject() silently ignores the option for non-sparse input
# ("Counts matrix provided is not sparse; creating v5 assay"). So also pass it a sparse matrix. (Checked on Ada:
# dense -> RNA=Assay5, slot(counts) fails; sparse -> RNA=Assay, works. The ChromatinAssay is fine either way.)
v3rna() {  # v3rna <script>
  local f=$1
  need "$f" '^pbmc <- CreateSeuratObject\(counts = rna_counts\)' 1 "CreateSeuratObject call"
  sed -i '1i options(Seurat.object.assay.version = "v3")' "$f"
  sed -i 's/^pbmc <- CreateSeuratObject(counts = rna_counts)/rna_counts <- methods::as(as.matrix(rna_counts), "CsparseMatrix")\n&/' "$f"
  need "$f" 'CsparseMatrix' 1 "sparse RNA counts"
}
check_gone() { ! grep -nE "$1" "$2" || { echo "patch failed: $1 still in $2"; exit 1; }; }

case "$METHOD" in
  Pando)       # Pando.R, method glm; genes fitted in parallel (pando_parallel).
    clean "$AUTH/Pando_glm/Pando.R" run.R; localize run.R
    if [ "$GENOME" = mm10 ]; then
      # Pando ships only its human `motifs` object; the authors used a CIS-BP mouse PFM file that is not distributed.
      [ -s "$REF/cisBP_mouse_pfms_2021.rds" ] || { echo "mouse PFMs missing: $REF/cisBP_mouse_pfms_2021.rds"; exit 1; }
      python3 - run.R "$REF/cisBP_mouse_pfms_2021.rds" <<'PY'
import re, sys
p, rds = sys.argv[1:]
s = open(p).read()
assert "data(motifs)" in s
s = s.replace("data(motifs)", f'motifs <- readRDS("{rds}")\nmotif_2_tf <- data.frame(motif = names(motifs@listData),'
              ' tf = sapply(motifs@listData, function(x) x@name), origin = "CisBP")')
s = re.sub(r'(find_motifs\(\s*seurat_object,\s*)pfm = motifs,', r'\1pfm = motifs,\n  motif_tfs = motif_2_tf,', s)
open(p, 'w').write(s)
PY
      [ $? -eq 0 ] || exit 1
      # Mouse Rik genes (RIKEN clones, e.g. 4932438A13Rik) start with a digit, which makes Pando's model formula
      # `<target> ~ ...` invalid ("unexpected numeric constant"). The authors drop them for mouse in run_Pando_xgb.R
      # (genes[!grepl("Rik", genes)]), and the released mouse Pando-GLM and Pando-XGB networks contain no Rik rows
      # while every other method's do (E7.5_rep2: 0 vs 1.5k-10k), so the GLM run was evidently filtered the same way.
      need run.R '^genes <- row.names\(scRNA_data\)$' 1 "genes definition"
      sed -i 's/^genes <- row.names(scRNA_data)$/genes <- row.names(scRNA_data)\ngenes <- genes[!grepl("Rik", genes)]/' run.R
      need run.R 'grepl\("Rik", genes\)' 1 "Rik filter"
    fi
    [ "${PANDO_PAR:-0}" = 1 ] && pando_parallel run.R glm   # off by default, see pando_parallel
    OUT=K562_raw_network.csv; EXTRA_OUT=K562_filtered_network.csv; Rscript run.R;;
  Pando_xgb)   # Already parameterised by the authors (genome switch is theirs).
    OUT=${TAG}_unique_network.csv
    [ "$GENOME" = mm10 ] && cp "$REF"/EnsDb.*_UCSC_*.rds "$REF"/cisBP_mouse_pfms_2021.rds "$W/"
    cp "$AUTH/Pando_xgb/run_Pando_xgb.R" run.R
    need run.R 'method *= *"xgb"' 1 "infer_grn xgb call"
    # xgboost 3.x rejects the default nthread = -1 that Pando's fit_xgb passes ("Passed invalid 'nthreads': -1").
    XT=$NC; [ "${PANDO_PAR:-0}" = 1 ] && XT=1
    sed -i 's/  method              = "xgb"/  method              = "xgb",\n  nthread             = '"$XT"'/' run.R
    need run.R "nthread *= *$XT" 1 "nthread override"
    [ "${PANDO_PAR:-0}" = 1 ] && pando_parallel run.R xgb
    Rscript run.R "$W/$RNA" "$W/$ATAC" "$W" "$TAG" "$GENOME" "$W";;
  FigR)        # FigR.R uses nCores = 12 throughout; scaled to the job's CPUs.
    clean "$AUTH/FigR/FigR.R" run.R; localize run.R
    # FigR forks one worker per core, and its memory is ~2 GB per worker rather than per dataset (59-68 GB on K562,
    # Macrophage S1 and S2 alike with 28 workers). Ada bills ~2.86 GB per CPU, so a big memory request means ~38
    # workers, which OOM-killed iPS even at the 108 GB cap. Cap the workers; trades wall time for fitting in memory.
    FW=$(( NC > 12 ? 12 : NC ))
    sed -i -E "s/nCores *= *12/nCores = $FW/g; s/nCores *<- *12/nCores <- $FW/" run.R
    # When the cap is 12 the patch is a no-op (the script already says 12), so "gone" only holds for FW != 12.
    [ "$FW" = 12 ] || check_gone "nCores *(=|<-) *12" run.R
    OUT=K562_filtered_network.csv; Rscript run.R;;
  GRaNIE)      # Binding sites: the authors' prebuilt HOCOMOCO v12 H12INVIVO TFBS archive is offline (404), so the
               # folder is our motifmatchr scan of this dataset's peaks with the H12INVIVO motifs
               # (build_granie_refs.sh). Genome annotation and chromosome sizes come from local files because
               # AnnotationHub/UCSC are not reachable at Ada's ~10 KB/s; biomaRt is tried first, as written.
    clean "$AUTH/GRaNIE/GRaNIE_singleCell.R" run.R; localize run.R
    need run.R 'RunUMAP\(pbmc, nn\.name = "weighted\.nn", dims = 1:50\)' 1 "GRaNIE RunUMAP call"
    sed -i 's/RunUMAP(pbmc, nn.name = "weighted.nn", dims = 1:50)/RunUMAP(pbmc, nn.name = "weighted.nn")/' run.R
    gone run.R 'nn\.name = "weighted\.nn", dims' "RunUMAP dims+nn.name"
    python3 - run.R "$GRANIE_TFBS/" "$NC" "$GRANIE_ENSDB" "$ENSDB_PKG" "$BSG_PKG" <<'EOF'
import re, sys
p, tf, nc, ensdb, ensdb_pkg, bsg_pkg = sys.argv[1:]
s = open(p).read()
s = re.sub(r'tfbs_folder *= *"[^"]*"', f'tfbs_folder = "{tf}"', s)
s = re.sub(r'nCores *= *12', f'nCores = {nc}', s)
old = re.search(r'ensembl_mart <- useMart\([^\n]*\n(?:[^\n]*\n){0,4}?gene_mapping <- getBM\((?:.|\n)*?mart = ensembl_mart\n\)', s)
assert old, "biomaRt block not found"
new = '''gene_mapping <- tryCatch(R.utils::withTimeout({
  getBM(attributes = c("ensembl_gene_id", "external_gene_name"), filters = "external_gene_name",
        values = countsRNA.df$ENSEMBL, mart = ensembl_mart)
}, timeout = 600, onTimeout = "error"), error = function(e) {
  message("[patch] biomaRt unreachable (", conditionMessage(e), "); mapping symbols with ENSDB_PKG")
  g <- ensembldb::genes(ENSDB_PKG, columns = c("gene_id", "gene_name"))
  data.frame(ensembl_gene_id = g$gene_id, external_gene_name = g$gene_name)
})'''.replace("ENSDB_PKG", ensdb_pkg)
s = s[:old.start()] + new + s[old.end():]
# Offline genome annotation: GRaNIE's addData fetches the newest EnsDb from AnnotationHub (~100 MB) and the chromosome
# sizes from UCSC. Both are replaced by local equivalents (EnsDb built from the Ensembl GTF; BSgenome seqlengths, which
# are UCSC's chromInfo). Otherwise the same code path as GRaNIE's own AnnotationHub branch.
ov = '''library(GRaNIE)
.ens_local <- ensembldb::EnsDb("ENSDB_SQLITE")
assignInNamespace(".retrieveAnnotationData", function(genomeAssembly, EnsemblVersion = NULL, source = "AnnotationHub") {
  futile.logger::flog.info("[patch] genome annotation from local EnsDb instead of AnnotationHub")
  as.data.frame(suppressWarnings(ensembldb::genes(.ens_local))) %>%
    tibble::as_tibble() %>%
    dplyr::mutate(gene.chr = paste0("chr", .data$seqnames)) %>%
    dplyr::select(-"seqnames") %>%
    dplyr::rename(gene.ENSEMBL = "gene_id", gene.start = "start", gene.end = "end",
                  gene.strand = "strand", gene.name = "gene_name", gene.type = "gene_biotype") %>%
    dplyr::select("gene.chr", "gene.start", "gene.end", "gene.strand", "gene.ENSEMBL", "gene.type", "gene.name") %>%
    tidyr::replace_na(list(gene.type = "unknown")) %>%
    dplyr::mutate_if(is.character, as.factor) %>%
    dplyr::mutate(gene.type = dplyr::recode_factor(.data$gene.type, lncRNA = "lincRNA"))
}, ns = "GRaNIE")
assignInNamespace(".getChrLengths", function(genomeAssembly)
  GenomeInfoDb::seqlengths(BSG_PKG::BSG_PKG), ns = "GRaNIE")
library(dplyr)
'''.replace("ENSDB_SQLITE", ensdb).replace("BSG_PKG", bsg_pkg)
assert s.count("library(GRaNIE)\n") == 1
s = s.replace("library(GRaNIE)\n", ov, 1)
# Output columns by name (= the released file's header) instead of by position, which shifts with annotation columns.
old_sel = "selected_col_GRN <- GRN_connections.all[,c(2,16,25,26)]"
assert old_sel in s
s = s.replace(old_sel, 'selected_col_GRN <- GRN_connections.all[, c("TF.name", "gene.name", "TF_gene.r", "TF_gene.p_raw")]')
open(p, 'w').write(s)
EOF
    [ $? -eq 0 ] || exit 1
    # EnsDb.Hsapiens.v86 attaches ensembldb above dplyr, and the script's second library(dplyr) is a no-op (already
    # attached), so its bare filter() resolves to ensembldb::filter, which rejects data frames. Qualify the call.
    need run.R '^[[:space:]]*filter\(TF_gene\.p_raw' 1 "bare filter() call"
    sed -i -E 's/^([[:space:]]*)filter\(TF_gene\.p_raw/\1dplyr::filter(TF_gene.p_raw/' run.R
    need run.R 'dplyr::filter\(TF_gene\.p_raw' 1 "qualified filter()"
    OUT=GRN_connections_filtered_sorted_scK562_uniq.csv; Rscript run.R;;
  DIRECTNET)   # <genome>.TSS.regions.txt is not distributed; rebuilt from EnsDb gene TSSs (only Starts is used).
               # The Ensembl GTF download is replaced by the same file staged beforehand.
    clean "$AUTH/DIRECTNET/New.R" run.R; localize run.R
    v3rna run.R   # Run_DIRECT_NET() needs the v3 Assay class (see v3rna above)
    cp "$REF/$GENOME.TSS.regions.txt" "./$GENOME.TSS.regions.txt"
    sed -i -E "s/hg38\.TSS\.regions\.txt/$GENOME.TSS.regions.txt/" run.R
    sed -i -E "s#download.file\(\"https://ftp.ensembl.org[^\"]*\", *temp\)#stopifnot(file.copy(\"$GTF\", temp))#" run.R
    check_gone "download.file" run.R
    OUT=Network_links.csv; Rscript run.R;;
  TRIPOD)      # Seurat 5 creates Assay5 objects; TRIPOD's getMetacellMatrix() uses slot(x, "counts"), which
               # only exists on the v3 Assay class. Seurat's own switch restores that representation.
               # MulticoreParam() / bpparam() would take every core of the node; capped to the job's CPUs.
    clean "$AUTH/TRIPOD/TRIPOD_Final.R" run.R; localize run.R
    if [ "$GENOME" = mm10 ]; then
      # Only the human script is published (JASPAR2020 species = 9606). The released mouse networks have 171 TFs in mouse
      # case (Atf2, Arnt2, ...), none of them among the 18 that mouse-only motifs (species = 10090) give: they come
      # from the HUMAN motifs scanned on mm10 with TRIPOD's own convert = TRUE ("the mouse has gene symbol as Brca1 vs
      # BRCA1 in human", prep.R). Checked: human motifs title-cased give 179 candidate TFs on the E7.5_rep2 RNA genes
      # (released: 171 after TRIPOD's later filters); mouse motifs give 29 (ours: 18).
      need run.R 'species = 10090' 1 "mouse JASPAR species"
      sed -i 's/species = 10090/species = 9606/' run.R
      need run.R 'getObjectsForModelFit\(object = pbmc, chr = paste0\("chr", 1:19\)\)' 1 "getObjectsForModelFit call"
      sed -i 's/getObjectsForModelFit(object = pbmc, chr = paste0("chr", 1:19))/getObjectsForModelFit(object = pbmc, chr = paste0("chr", 1:19), convert = TRUE)/' run.R
      need run.R 'convert = TRUE' 1 "TRIPOD convert flag"
    fi
    v3rna run.R
    # Memory grows with the number of forked workers (each holds copies of the large matrices): three OOM kills at
    # 34 GB with ~12 workers, on the smallest datasets. Cap the workers; trades wall time for not losing runs.
    TW=$(( NC > 6 ? 6 : NC ))
    sed -i -E "s/register\(MulticoreParam\(\)\)/register(MulticoreParam(workers = $TW))/" run.R
    need run.R "MulticoreParam\(workers = $TW\)" 1 "TRIPOD worker cap"
    # TRIPOD's script prints huge objects at top level (a 2.5 GB dump of NA matrices per run), which fills the 50 GB
    # home quota through the Slurm log. Keep the full output on node scratch and print only its tail.
    Rscript run.R > "$W/run_stdout.log" 2>&1; trc=$?
    echo "[TRIPOD] run.R rc=$trc; full output stays on node scratch, last 300 lines:"; tail -n 300 "$W/run_stdout.log"
    [ "$trc" -eq 0 ] && Rscript "$AUTH/TRIPOD/make_uniq_grn.R"
    OUT=gene_TF_highest_abs_coef.csv;;
  CellOracle)  # run_ATAC_RNA.sh's four steps; cicero step in bear-r, CellOracle steps in bear-co (0.18.0).
    S=$AUTH/CellOracle/SCRIPT.CELLORACLE
    # Step 1 (cicero) is the long one (4 h on K562, >28 h on Macrophage S1) and its work directory is on node scratch,
    # so a failure in a later step used to throw it away. Cache its two products and reuse them on any retry.
    CACHE=$B/cache/$DS/CellOracle; mkdir -p "$CACHE"
    if [ -s "$CACHE/${TAG}_ATAC_cicero_connections.csv.gz" ] && [ -s "$CACHE/${TAG}_ATAC_all_peaks.csv.gz" ]; then
      echo "[cache] reusing step 1 (cicero) from $CACHE"
      gunzip -c "$CACHE/${TAG}_ATAC_cicero_connections.csv.gz" > "${TAG}_ATAC_cicero_connections.csv"
      gunzip -c "$CACHE/${TAG}_ATAC_all_peaks.csv.gz" > "${TAG}_ATAC_all_peaks.csv"
    else
      clean "$S/step1_preprocess.R" step1.R
      cp "$REF/$GENOME/$GENOME.fa.sizes" .
      sed -i -E "s/hg38\.fa\.sizes/$GENOME.fa.sizes/" step1.R
      # cicero's model-fitting stage is hard-wired to one core (mclapply(mc.cores = 1)); cicero_parallel.R fits each
      # chromosome's windows in its own worker (verified to reproduce run_cicero(), see cicero_equiv.sh).
      cp "$B/scripts/cicero_parallel.R" .
      need step1.R '^conns <- run_cicero\(cicero_cds, chromosome_length\)' 1 "run_cicero call"
      sed -i "s|^conns <- run_cicero(cicero_cds, chromosome_length)|source('cicero_parallel.R'); conns <- run_cicero_par(cicero_cds, chromosome_length, cores = $NC)|" step1.R
      need step1.R 'run_cicero_par' 1 "parallel cicero"
      Rscript step1.R "$ATAC" "${TAG}_ATAC" || exit 1
      gzip -c "${TAG}_ATAC_all_peaks.csv" > "$CACHE/${TAG}_ATAC_all_peaks.csv.gz.tmp" \
        && gzip -c "${TAG}_ATAC_cicero_connections.csv" > "$CACHE/${TAG}_ATAC_cicero_connections.csv.gz.tmp" \
        && mv "$CACHE/${TAG}_ATAC_all_peaks.csv.gz.tmp" "$CACHE/${TAG}_ATAC_all_peaks.csv.gz" \
        && mv "$CACHE/${TAG}_ATAC_cicero_connections.csv.gz.tmp" "$CACHE/${TAG}_ATAC_cicero_connections.csv.gz" \
        && echo "[cache] saved step 1 to $CACHE"
    fi
    conda activate bear-co
    sed -E "s/ref_genome *= *\"hg38\"/ref_genome = \"$GENOME\"/g; s/ref_genome=\"hg38\"/ref_genome=\"$GENOME\"/g" \
      "$S/step3_TSS_annot.py" > step3.py
    grep -q "\"$GENOME\"" step3.py || { echo "CellOracle genome patch failed"; exit 1; }
    python step3.py "${TAG}_ATAC_all_peaks.csv" "${TAG}_ATAC_cicero_connections.csv" || exit 1
    python "$S/steps_all_RNA.py" "$RNA" "${TAG}_RNA" || exit 1
    python "$S/step7_final_integration.py" "${TAG}_RNA_processed.h5ad" \
      "${TAG}_ATAC_all_peaks.csv_base_GRN.parquet" "${TAG}_out" || exit 1
    cp output_GRN/${TAG}_out_E7.5_rep1_final_GRN.csv .
    OUT=${TAG}_out_E7.5_rep1_final_GRN.csv;;
  *) echo "unknown METHOD $METHOD"; exit 1;;
esac
rc=$?
echo "[run] rc=$rc $(date)"
OR=${OUT_ROOT:-$B/out}; D=$OR/$DS/$METHOD; X=$OR/${DS}_extras/$METHOD; mkdir -p "$D" "$X"
# Home is a 50 GB quota shared with everything else, and networks are 100-200 MB of CSV each, so store them gzipped
# (the scoring code reads .gz transparently) and keep only small by-products.
if [ -s "$W/$OUT" ]; then
  gzip -c "$W/$OUT" > "$D/$OUT.gz.tmp" && mv "$D/$OUT.gz.tmp" "$D/$OUT.gz" \
    && echo "[publish] $D/$OUT.gz $(wc -l < "$W/$OUT") lines, $(du -h "$D/$OUT.gz" | cut -f1) gzipped"
  # The step-1 cache only exists to survive a downstream failure; once the network is published it is dead weight.
  [ "$METHOD" = CellOracle ] && rm -rf "$B/cache/$DS/CellOracle"
  # Extra outputs of the same run (Pando also writes the filtered network, which the paper used for Macrophage_S2).
  for X2 in ${EXTRA_OUT:-}; do
    [ -s "$W/$X2" ] && gzip -c "$W/$X2" > "$D/$X2.gz.tmp" && mv "$D/$X2.gz.tmp" "$D/$X2.gz" && echo "[publish] $D/$X2.gz"
  done
else
  echo "[publish] no $OUT"; rc=1
fi
find "$W" -maxdepth 2 -type f -size -2M ! -name "$RNA" ! -name "$ATAC" ! -name "*.fa" -exec cp {} "$X/" \; 2>/dev/null
exit $rc
