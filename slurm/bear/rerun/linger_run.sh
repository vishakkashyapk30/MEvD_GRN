#!/bin/bash
# Re-run LINGER (scNN mode, as in the authors' pipeline) on one BEAR-GRN dataset with the AUTHORS' OWN code: their fork
# github.com/emoeller80281/LINGER (BASH_LINGER/Step_010..060 + the modified linger_1_92 package), unmodified except:
#   * Step_010 imports pseudo_bulk from linger_1_92 instead of linger (it calls pseudo_bulk(..., num_neighbors=), which
#     only linger_1_92 has; its get_adata still comes from linger.preprocess, as written),
#   * hard-coded /gpfs paths are dropped, and Step_010's remove_bad_cells_and_values() guard is made an identity (see below),
#   * Step_040 gets a genome FASTA path from $HOMER_GENOME instead of an installed HOMER genome name (HOMER accepts a
#     FASTA as a custom genome; Ada cannot reach homer.ucsd.edu, and its genome packages are HTTP-only).
# Inputs: BEAR-GRN INPUT.DATA (RNA genes x cells, ATAC peaks x cells), every cell given the same label (one population),
# exactly what run_linger.sh in the fork does per sample. Output: <OUT_ROOT>/<DS>/LINGER/linger_<DS>_<DS>.tsv.gz
# (Source, Target, Score, the format of the released networks) and the intermediate files under ..._extras.
#   sbatch --export=ALL,DS=K562 slurm/bear/rerun/linger_run.sh
#SBATCH --job-name=lg-run
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=2-00:00:00
#SBATCH --output=bear_rerun/logs/linger_%x_%j.out
set -uo pipefail
DS="${DS:?set DS}"; MASTER=ada-gw2; SH=/share1/$USER/mevd_grn/bear
B=$HOME/bear_rerun; REF=$B/ref; L=$B/linger
OUT_ROOT="${OUT_ROOT:-$B/out_v2}"
NC="${SLURM_CPUS_PER_TASK:-8}"
SCR=/scratch/$USER/linger_${DS}_${SLURM_JOB_ID:-local}; mkdir -p "$SCR"; trap 'rm -rf "$SCR"' EXIT
case "$DS" in
  K562)           RNA=subsampled_RNA_K562_human_filtered.csv;        ATAC=subsampled_ATAC_K562_human_filtered.csv;        GENOME=hg38; SPECIES=human;;
  Macrophage_S1)  RNA=subsampled_RNA_Macrophase_buffer1_filtered.csv; ATAC=subsampled_ATAC_Macrophase_buffer1_filtered.csv; GENOME=hg38; SPECIES=human;;
  Macrophage_S2)  RNA=subsampled_RNA_Macrophase_buffer2_filtered.csv; ATAC=subsampled_ATAC_Macrophase_buffer2_filtered.csv; GENOME=hg38; SPECIES=human;;
  iPS)            RNA=filtered_multiomics_common_RNA_iPS_cell_L2.csv; ATAC=filtered_multiomics_common_ATAC_iPS_cell_L2.csv; GENOME=hg38; SPECIES=human;;
  mESC_E7.5_rep1) RNA=subsampled_RNA_all_cells_E7.5_rep1.csv; ATAC=subsampled_ATAC_all_cells_E7.5_rep1.csv; GENOME=mm10; SPECIES=mouse;;
  mESC_E7.5_rep2) RNA=subsampled_RNA_all_cells_E7.5_rep2.csv; ATAC=subsampled_ATAC_all_cells_E7.5_rep2.csv; GENOME=mm10; SPECIES=mouse;;
  mESC_E8.5_rep1) RNA=subsampled_RNA_all_cells_E8.5_rep1.csv; ATAC=subsampled_ATAC_all_cells_E8.5_rep1.csv; GENOME=mm10; SPECIES=mouse;;
  mESC_E8.5_rep2) RNA=subsampled_RNA_all_cells_E8.5_rep2.csv; ATAC=subsampled_ATAC_all_cells_E8.5_rep2.csv; GENOME=mm10; SPECIES=mouse;;
  Naive_mESC)     RNA=subsampled_RNA_Unpaired_Naive_mESC.csv; ATAC=subsampled_ATAC_Unpaired_Naive_mESC.csv; GENOME=mm10; SPECIES=mouse;;
  *) echo "unknown DS $DS"; exit 1;;
esac
METHOD="${LINGER_METHOD:-scNN}"; ACTIVEF=ReLU; CELL_TYPE="$DS"
case "$METHOD" in scNN|LINGER) ;; *) echo "LINGER_METHOD must be scNN or LINGER"; exit 1;; esac
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate linger
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# torch >= 2.6 defaults torch.load to weights_only=True; the fork pickles whole Net objects that it wrote itself one step earlier.
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1
echo "[env] host=$(hostname) job=${SLURM_JOB_ID:-} DS=$DS genome=$GENOME cpus=$NC $(date)"

# --- code: the authors' fork, steps copied next to the packages (the steps locate linger_1_92 via their own directory)
W=$SCR/work; mkdir -p "$W/in" "$W/res" "$W/code"
cp -r "$L/fork/linger" "$L/fork/linger_1_92" "$W/code/"; cp "$L/fork/BASH_LINGER/"*.py "$W/code/"
sed -i "s/from linger\.pseudo_bulk import/from linger_1_92.pseudo_bulk import/; /sys.path.insert(0, '\/gpfs/d" "$W/code/Step_010.Linger_Load_Data.py"
sed -i "/sys.path.insert(0, '\/gpfs/d" "$W/code/Step_020.Linger_Training.py"
# Step_010's remove_bad_cells_and_values() guard (a later addition to the fork) raises on negative values and drops cells
# whose row sum is <= 0, but it is applied to the already SCALED RNA/ATAC matrices (negative by construction), so it would
# abort or drop arbitrary cells. Cells were already filtered (min_genes=200) and pseudo_bulk() reads the unscaled .raw
# matrices, so the guard is turned into an identity.
python - "$W/code/Step_010.Linger_Load_Data.py" <<'PY'
import sys
p = sys.argv[1]; s = open(p).read()
marker = "# Define command-line arguments"
assert marker in s, "marker not found"
s = s.replace(marker, "remove_bad_cells_and_values = lambda adata: adata   # patched, see run script\n" + marker, 1)
# The fork snapshot rebinds adata_RNA/adata_ATAC to the HVG-subset, SCALED matrices and then saves those (and Peaks.txt)
# for Step_030/040/050. Downstream code indexes adata.X by every target gene / TF / peak (LL_net.cell_type_specific_*:
# TG.loc[TGs] -> KeyError for ~7.3k of 9.1k K562 target genes; log of negative means), so the snapshot cannot run as is.
# Upstream LINGER (and the fork's own .raw) saves the full filtered, log-normalised objects; keep those for saving.
a = "adata_RNA.raw=adata_RNA\nadata_ATAC.raw=adata_ATAC\n"
assert s.count(a) == 1, "raw marker"
s = s.replace(a, a + "adata_RNA_full, adata_ATAC_full = adata_RNA, adata_ATAC   # patched, see run script\n", 1)
for old, new in (("adata_ATAC.write_h5ad(", "adata_ATAC_full.write_h5ad("), ("adata_RNA.write_h5ad(", "adata_RNA_full.write_h5ad("),
                 ("pd.DataFrame(adata_ATAC.var['gene_ids']).to_csv(", "pd.DataFrame(adata_ATAC_full.var['gene_ids']).to_csv(")):
    assert s.count(old) == 1, old; s = s.replace(old, new)
open(p, "w").write(s)
PY
[ $? -eq 0 ] || { echo "Step_010 save patch failed"; exit 1; }
# The fork's Step_030/Step_050 call linger_1_92.LL_net with a trailing num_cpu argument that only the newer `linger` package
# has (TypeError: ... unexpected keyword argument 'num_cpu'). linger_1_92 is the version whose scNN path the steps import, so
# the call signatures are adapted to it by dropping num_cpu; worker pools follow SLURM_CPUS_PER_TASK.
python - "$W/code" <<'PY'
import re, sys
d = sys.argv[1]
for f, pat in (("Step_030.Create_Cell_Population_GRN.py", r",\s*num_cpu\s*=\s*args\.num_cpu\s*\)"),
               ("Step_050.Create_Cell_Type_GRN.py", r",\s*args\.num_cpu\s*\)")):
    s = open(f"{d}/{f}").read(); s2, n = re.subn(pat, ")", s); assert n >= 3, (f, n); open(f"{d}/{f}", "w").write(s2)
    print("[patch]", f, "removed num_cpu from", n, "calls")
PY
[ $? -eq 0 ] || exit 1
grep -q "from linger_1_92.pseudo_bulk import" "$W/code/Step_010.Linger_Load_Data.py" || { echo "Step_010 patch failed"; exit 1; }
python - "$W/code/Step_040.Homer_Motif_Finding.py" <<'PY'
import sys
p = sys.argv[1]; s = open(p).read()
a = 'findMotifsGenome.pl {os.path.join(args.sample_data_dir, "region.txt")} {args.genome} {output_dir}'
assert a in s, "Step_040 command not found"
s = s.replace(a, 'findMotifsGenome.pl {os.path.join(args.sample_data_dir, "region.txt")} {os.environ.get("HOMER_GENOME", args.genome)} {output_dir}')
s = s.replace("homer_bin = shutil.which", "homer_bin = shutil.which")
open(p, "w").write(s)
PY
[ $? -eq 0 ] || exit 1

run() { local n=$1; shift; echo "[step] $n $(date +%H:%M)"; python -u "$@" || { echo "[FAIL] $n"; return 1; }; }

# --- LINGER mode (bulk-pretrained; hg38 only), added 28 Dec 2026. The released human LINGER networks are restricted to
# LINGER's bulk gene list (every released target gene is in data_bulk/bulk_gene_all.txt; ~1k of the scNN re-run's are
# not), which only method='LINGER' does (linger.preprocess.gene_expression). The paper says it evaluated both the scNN
# and LINGER models on the human datasets. GRN dir = LINGER's official hg38 data_bulk (staged on this node's /scratch by
# stage_linger_bulk.sh), plus the fork's provide_data files it lacks. No HOMER: LINGER mode uses the bulk motif tables.
# Work dir is node-local and kept ($K); each stage leaves a marker so LINGER_RESUME=1 (same node) continues after a failure.
if [ "$METHOD" = LINGER ]; then
  [ "$GENOME" = hg38 ] || { echo "LINGER mode needs hg38 (no pretrained bulk model for $GENOME)"; exit 1; }
  BULK=/scratch/$USER/linger_bulk/data_bulk
  [ -e "$BULK/.extracted" ] || { echo "no $BULK on $(hostname): run stage_linger_bulk.sh on this node first"; exit 1; }
  GRN=$W/grn/; mkdir -p "$GRN"; ln -s "$BULK"/* "$GRN"
  for f in "$L/data/provide_data/"*; do [ -e "$GRN/$(basename "$f")" ] || ln -s "$f" "$GRN/"; done
  rm -f "$GRN/genome_map_homer.txt"; cp "$L/data/provide_data/genome_map_homer.txt" "$GRN/"
  grep -Eq '^hg38([[:space:]]|$)' "$GRN/genome_map_homer.txt" || printf 'hg38\thuman\tHomo_sapiens\tGRCh38\t102\tMammal\n' >> "$GRN/genome_map_homer.txt"
  cp "$B/scripts/linger_mode_steps.py" "$W/code/" || exit 1
  bash "$B/scripts/stage_inputs.sh" "$DS" "$RNA" "$ATAC" "$W/in" "$SCR/stage" || exit 1
  K=/scratch/$USER/linger_keep/${DS}_LINGER; D=$K/res
  if [ -z "${LINGER_RESUME:-}" ]; then rm -rf "$K"; fi
  mkdir -p "$D"; echo "[keep] $K on $(hostname); done so far: $(cd "$D" && ls -A | grep '^\.done_' | tr '\n' ' ')"
  isdone() { [ -e "$D/.done_$1" ]; }; mark() { touch "$D/.done_$1"; }
  cd "$W/code"
  isdone 010 || { run Step_010 Step_010.Linger_Load_Data.py --rna_data_path "$W/in/$RNA" --atac_data_path "$W/in/$ATAC" \
      --data_dir "$W" --sample_data_dir "$D" --organism "$SPECIES" --cell_type "$CELL_TYPE" --genome "$GENOME" \
      --method "$METHOD" || exit 1; mark 010; }
  for st in preprocess train population; do
    isdone "$st" || { run "LINGER_$st" linger_mode_steps.py "$st" "$GRN" "$D/" "$SPECIES" "$GENOME" "$ACTIVEF" || exit 1; mark "$st"; }
  done
  isdone 050 || { run Step_050 Step_050.Create_Cell_Type_GRN.py --tss_motif_info_path "$GRN" --genome "$GENOME" \
      --method "$METHOD" --sample_data_dir "$D" --cell_type "$CELL_TYPE" --organism "$SPECIES" --num_cpu "$NC" || exit 1; mark 050; }
  GRNF="$D/cell_type_specific_trans_regulatory_${CELL_TYPE}.txt"; mkdir -p "$W/formatted"
  run Step_060 Step_060.Format_Inferred_Grn.py --output_dir "$W/formatted" --inferred_grn_file "$GRNF" \
      --cell_type "$CELL_TYPE" --sample_name "$DS" || exit 1
  OUT_ROOT="${OUT_ROOT_LM:-$B/out_lingermode}"; OUTD=$OUT_ROOT/$DS/LINGER; X=$OUT_ROOT/${DS}_extras/LINGER; mkdir -p "$OUTD" "$X"
  F=$(ls "$W/formatted/"*.tsv | head -1)
  [ -s "$F" ] && gzip -c "$F" > "$OUTD/$(basename "$F").gz.tmp" && mv "$OUTD/$(basename "$F").gz.tmp" "$OUTD/$(basename "$F").gz" \
    && echo "[publish] $OUTD/$(basename "$F").gz $(wc -l < "$F") lines" || { echo "[publish] no network"; exit 1; }
  cp "$D"/Symbol.txt "$D"/TFName.txt "$X/" 2>/dev/null
  echo "[done] $(date)"; exit 0
fi

# --- data: provide_data (TSS + TF motif tables) with hg38 added the way the fork's run_linger.sh does it
GRN=$W/provide_data/; cp -r "$L/data/provide_data" "$W/"
if [ "$GENOME" = hg38 ] && [ ! -s "$GRN/TSS_hg38.txt" ]; then
  # One row per transcript: chrom, strand-aware TSS, upper-case gene symbol, strand; canonical chromosomes only
  # (what the fork's clean_tss.py produces from Ensembl biomart's "Transcription start site" table).
  python - "$REF/Homo_sapiens.GRCh38.113.gtf.gz" "$GRN/TSS_hg38.txt" <<'PY'
import gzip, re, sys
rows = set()
for ln in gzip.open(sys.argv[1], "rt"):
    if ln[0] == "#": continue
    f = ln.rstrip("\n").split("\t")
    if f[2] != "transcript": continue
    c = f[0]
    if not re.fullmatch(r"(?:[1-9]|1\d|2[0-2]|X|Y)", c): continue
    m = re.search(r'gene_name "([^"]+)"', f[8])
    if not m: continue
    tss = int(f[3]) if f[6] == "+" else int(f[4])
    rows.add(("chr" + c, tss, m.group(1).upper(), f[6]))
key = lambda r: ({"X": 101, "Y": 102}.get(r[0][3:], int(r[0][3:]) if r[0][3:].isdigit() else 999), r[1], r[2])
with open(sys.argv[2], "w") as o:
    for r in sorted(rows, key=key): o.write("%s\t%d\t%s\t%s\n" % r)
print("[tss] hg38 rows:", len(rows))
PY
fi
grep -Eq '^hg38([[:space:]]|$)' "$GRN/genome_map_homer.txt" || printf 'hg38\thuman\tHomo_sapiens\tGRCh38\t102\tMammal\n' >> "$GRN/genome_map_homer.txt"

# --- HOMER (bioconda build, checksum-verified) + genome FASTA used as a custom genome
export PATH="$B/tools/homer_pkg/share/homer/bin:$PATH"
# The bioconda build hard-codes its build prefix in `use lib`; the package was unpacked by hand, so point Perl at its bin/.
export PERL5LIB="$B/tools/homer_pkg/share/homer/bin${PERL5LIB:+:$PERL5LIB}"
command -v findMotifsGenome.pl >/dev/null || { echo "HOMER not found"; exit 1; }
cp "$REF/$GENOME/$GENOME.fa" "$W/genome.fa"; export HOMER_GENOME="$W/genome.fa"

# inputs (STAB_IDX / PERTURB modes as in run_method.sh)
bash "$B/scripts/stage_inputs.sh" "$DS" "$RNA" "$ATAC" "$W/in" "$SCR/stage" || exit 1
cd "$W/code"
D=$W/res
# Steps 010-030 (pseudo-bulk, single-cell training, TF-RE binding) are the slow part and do not depend on later steps;
# optionally cached on the gateway as a tar after 030, so a failure in a later step does not repeat them. OPT-IN with
# LINGER_CACHE=1 (debugging only): one dataset's cache is ~5 GB (K562) to tens of GB, against a 100 GB /share1 quota.
# An existing cache is reused only when LINGER_CACHE=1.
C2=$SH/linger_cache/$DS.tar; C3=$SH/linger_cache/$DS.s030.tar; STAGE=0; mkdir -p "$D"
restore() { echo "[cache] restoring $1"; ssh "$MASTER" "cat $1" | tar xf - -C "$D" || { echo "cache restore failed"; exit 1; }; }
save() { [ -n "${LINGER_CACHE:-}" ] || return 0
  ssh "$MASTER" "mkdir -p $SH/linger_cache" && tar cf - -C "$D" . | ssh "$MASTER" "cat > $1.tmp && mv $1.tmp $1" \
    && echo "[cache] saved $1" || { ssh "$MASTER" "rm -f $1.tmp"; echo "[cache] save failed (ignored)"; }; }
# Node-local keep: after Step_040 the whole sample dir (~22 GB) is copied to /scratch/$USER/linger_keep/$DS on the
# compute node (outside $SCR, so the EXIT trap does not delete it). LINGER_RESUME=1 restores it and starts at Step_050;
# the job must then be pinned to the same node (sbatch --nodelist). Added 22 Dec after Step_050 ran out of memory at 32 GB.
K=/scratch/$USER/linger_keep/$DS
if [ "${LINGER_RESUME:-}" = "040" ] && [ -s "$K/res/cell_population_trans_regulatory.txt" ]; then
  # Step_030 outputs kept but MotifTarget.bed unusable (K562, 23 Dec: keep copy cut off mid-file): redo Step_040 onwards
  echo "[keep] resuming at Step_040 from $K on $(hostname)"; cp -a "$K/res/." "$D/" || { echo "keep restore failed"; exit 1; }
  rm -f "$D/MotifTarget.bed"; STAGE=3
elif [ -n "${LINGER_RESUME:-}" ] && [ "${LINGER_RESUME:-}" != "040" ] && [ -s "$K/res/MotifTarget.bed" ]; then
  echo "[keep] resuming from $K on $(hostname)"; cp -a "$K/res/." "$D/" || { echo "keep restore failed"; exit 1; }; STAGE=4
elif [ -n "${LINGER_RESUME:-}" ]; then echo "LINGER_RESUME set but no $K/res/MotifTarget.bed on $(hostname)"; exit 1
elif [ -n "${LINGER_CACHE:-}" ] && ssh "$MASTER" "test -s $C3"; then restore "$C3"; STAGE=3
elif [ -n "${LINGER_CACHE:-}" ] && ssh "$MASTER" "test -s $C2"; then restore "$C2"; STAGE=2; fi
if [ "$STAGE" -lt 4 ]; then
if [ "$STAGE" -lt 2 ]; then
run Step_010 Step_010.Linger_Load_Data.py --rna_data_path "$W/in/$RNA" --atac_data_path "$W/in/$ATAC" --data_dir "$W" \
    --sample_data_dir "$D" --organism "$SPECIES" --cell_type "$CELL_TYPE" --genome "$GENOME" --method "$METHOD" || exit 1
run Step_020 Step_020.Linger_Training.py --tss_motif_info_path "$GRN" --genome "$GENOME" --method "$METHOD" \
    --sample_data_dir "$D" --activef "$ACTIVEF" --organism "$SPECIES" || exit 1
fi
if [ "$STAGE" -lt 3 ]; then
run Step_030 Step_030.Create_Cell_Population_GRN.py --tss_motif_info_path "$GRN" --genome "$GENOME" --method "$METHOD" \
    --sample_data_dir "$D" --activef "$ACTIVEF" --organism "$SPECIES" --num_cpu "$NC" || exit 1
save "$C3"
fi
run Step_040 Step_040.Homer_Motif_Finding.py --tss_motif_info_path "$GRN" --sample_data_dir "$D" --genome "$GENOME" --num_cpu "$NC" || exit 1
[ "$(wc -l < "$D/MotifTarget.bed" 2>/dev/null || echo 0)" -gt 1 ] || { echo "HOMER produced no motif matches (Step_040 swallows its errors)"; exit 1; }
rm -rf "$K"; mkdir -p "$K" && cp -a "$D" "$K/res" && echo "[keep] $K on $(hostname)" || echo "[keep] copy failed (ignored)"
fi
run Step_050 Step_050.Create_Cell_Type_GRN.py --tss_motif_info_path "$GRN" --genome "$GENOME" --method "$METHOD" \
    --sample_data_dir "$D" --cell_type "$CELL_TYPE" --organism "$SPECIES" --num_cpu "$NC" || exit 1
GRNF="$D/cell_type_specific_trans_regulatory_${CELL_TYPE}.txt"
mkdir -p "$W/formatted"
run Step_060 Step_060.Format_Inferred_Grn.py --output_dir "$W/formatted" --inferred_grn_file "$GRNF" --cell_type "$CELL_TYPE" \
    --sample_name "$DS" || exit 1

# --- publish: the network (gzipped), small by-products to _extras
OUTD=$OUT_ROOT/$DS/LINGER; X=$OUT_ROOT/${DS}_extras/LINGER; mkdir -p "$OUTD" "$X"
F=$(ls "$W/formatted/"*.tsv | head -1)
[ -s "$F" ] && gzip -c "$F" > "$OUTD/$(basename "$F").gz.tmp" && mv "$OUTD/$(basename "$F").gz.tmp" "$OUTD/$(basename "$F").gz" \
  && echo "[publish] $OUTD/$(basename "$F").gz $(wc -l < "$F") lines" || { echo "[publish] no network"; exit 1; }
# MotifTarget.bed (~1.4 GB gzipped) is NOT published: two of them filled the 51 GB home quota on 23 Dec and the next
# jobs could not open their logs. The full res dir stays in the node-local keep dir ($K) until it is cleared.
cp "$D"/TG_pseudobulk.tsv "$D"/Peaks.txt "$X/" 2>/dev/null
echo "[done] $(date)"
