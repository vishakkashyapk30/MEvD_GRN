#!/bin/bash
# Re-run SCENIC+ on one BEAR-GRN dataset with the BEAR authors' own pipeline (github.com/emoeller80281/SCENIC_PLUS +
# scenicplus_src fork): Step01 RNA preprocessing, Step02 pycisTopic (MALLET LDA), config via their update_config_yaml.py,
# their Snakemake workflow, Step07 formatting. Offline substitutions only (Ada has no internet):
#   * Python 3.11 env built per job in node scratch from a wheelhouse of the authors' pinned requirements.txt
#     (+ pycisTopic 787ce42, pycistarget v1.1 03e886e, pySCENIC 06bafba, LoomXpy 61995ff); Temurin JRE 17 + MALLET 202108.
#   * genome_annotation.tsv / chromsizes.tsv: produced beforehand by the authors' download function (run on a machine
#     with internet, ~/.cache/bear/scenicplus/make_genome_annotation.py), placed where the Snakemake rule writes them.
#   * precomputed SCREEN v10 cisTarget databases and v10nr_clust motif annotations staged from /share1.
#   * BEAR INPUT.DATA peak names chr-start-end are rewritten to chr:start-end (Step02 parses only that form).
#   * Step02's hard-coded MALLET path / 200G memory / 64 CPUs are set to this job's values.
#   sbatch --export=ALL,DS=mESC_E7.5_rep2 slurm/bear/rerun/scenicplus_run.sh
#SBATCH --job-name=sp-run
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=100G
#SBATCH --time=4-00:00:00
#SBATCH --output=bear_rerun/logs/scenicplus_%x_%j.out
set -uo pipefail
DS="${DS:?set DS}"; MASTER=ada-gw2; SH=/share1/$USER/mevd_grn/bear; SP=$SH/scenicplus
B=$HOME/bear_rerun; REF=$B/ref; OUT_ROOT="${OUT_ROOT:-$B/out_v2}"
NC="${SLURM_CPUS_PER_TASK:-12}"; MEMG=$(( ${SLURM_MEM_PER_NODE:-102400} / 1024 ))
SCR=/scratch/$USER/scplus_${DS}_${SLURM_JOB_ID:-local}; mkdir -p "$SCR"; trap 'rm -rf "$SCR"' EXIT
case "$DS" in
  K562)           RNA=subsampled_RNA_K562_human_filtered.csv;        ATAC=subsampled_ATAC_K562_human_filtered.csv;        SPECIES=human;;
  Macrophage_S1)  RNA=subsampled_RNA_Macrophase_buffer1_filtered.csv; ATAC=subsampled_ATAC_Macrophase_buffer1_filtered.csv; SPECIES=human;;
  Macrophage_S2)  RNA=subsampled_RNA_Macrophase_buffer2_filtered.csv; ATAC=subsampled_ATAC_Macrophase_buffer2_filtered.csv; SPECIES=human;;
  iPS)            RNA=filtered_multiomics_common_RNA_iPS_cell_L2.csv; ATAC=filtered_multiomics_common_ATAC_iPS_cell_L2.csv; SPECIES=human;;
  mESC_E7.5_rep1) RNA=subsampled_RNA_all_cells_E7.5_rep1.csv; ATAC=subsampled_ATAC_all_cells_E7.5_rep1.csv; SPECIES=mouse;;
  mESC_E7.5_rep2) RNA=subsampled_RNA_all_cells_E7.5_rep2.csv; ATAC=subsampled_ATAC_all_cells_E7.5_rep2.csv; SPECIES=mouse;;
  mESC_E8.5_rep1) RNA=subsampled_RNA_all_cells_E8.5_rep1.csv; ATAC=subsampled_ATAC_all_cells_E8.5_rep1.csv; SPECIES=mouse;;
  mESC_E8.5_rep2) RNA=subsampled_RNA_all_cells_E8.5_rep2.csv; ATAC=subsampled_ATAC_all_cells_E8.5_rep2.csv; SPECIES=mouse;;
  Naive_mESC)     RNA=subsampled_RNA_Unpaired_Naive_mESC.csv; ATAC=subsampled_ATAC_Unpaired_Naive_mESC.csv; SPECIES=mouse;;
  *) echo "unknown DS $DS"; exit 1;;
esac
if [ "$SPECIES" = human ]; then   # values from the authors' run_scenic_plus.sh
  G=hg38; ENS=hsapiens; MOTSP=homo_sapiens; TBL=motifs-v10-nr.hgnc-m0.00001-o0.0.tbl
else
  G=mm10; ENS=mmusculus; MOTSP=mus_musculus; TBL=motifs-v10-nr.mgi-m0.00001-o0.0.tbl
fi
RANK=${G}_screen_v10_clust.regions_vs_motifs.rankings.feather; SCORE=${G}_screen_v10_clust.regions_vs_motifs.scores.feather
CELL_TYPE=$DS; SAMPLE=$DS
echo "[env] host=$(hostname) job=${SLURM_JOB_ID:-} DS=$DS species=$SPECIES cpus=$NC mem=${MEMG}G $(date)"

# --- bundle (wheels, sources, JRE, MALLET, motif tables, annotations)
BD=$SCR/b; mkdir -p "$BD"
rsync -a "$MASTER:$SP/scenicplus_bundle.tar" "$SCR/" && tar xf "$SCR/scenicplus_bundle.tar" -C "$BD" && rm -f "$SCR/scenicplus_bundle.tar" \
  || { echo "bundle stage failed"; exit 1; }
tar xzf "$BD"/OpenJDK17U-jre_*.tar.gz -C "$SCR" && export JAVA_HOME=$(ls -d "$SCR"/jdk-*-jre | head -1) && export PATH="$JAVA_HOME/bin:$PATH"
tar xzf "$BD/Mallet-202108-bin.tar.gz" -C "$SCR"; MALLET=$(ls -d "$SCR"/Mallet-202108*/bin/mallet | head -1)
java -version 2>&1 | head -1; [ -x "$MALLET" ] || { echo "MALLET missing"; exit 1; }

# --- Python 3.11 environment (authors' pins), built offline in node scratch
# Python 3.11.8 (python-build-standalone), not the conda 3.11.16: the authors' pinned dask 2024.2.1 cannot import
# dask.dataframe on Python >= 3.11.9 (inspect change -> "TypeError: descriptor '__call__' for 'type' objects doesn't
# apply to a 'property' object"), which killed rule region_to_gene via arboreto (142620, 24 Dec). Reproduced locally
# with the same pins on 3.11.14; 3.11.8 runs them. The patch version changes no package or result.
PY=${SP_PY:-$HOME/bear_rerun/py3118/bin/python3.11}
"$PY" -m venv "$SCR/venv" && source "$SCR/venv/bin/activate" || { echo "venv failed"; exit 1; }
# wheels compiled once from the bundle's sdists by scenicplus_build_wheels.sh (so no package is compiled here)
mkdir -p "$BD/built"; ssh "$MASTER" "cat $SP/scenicplus_built_wheels.tar" | tar xf - -C "$BD/built" || { echo "built wheels missing"; exit 1; }
export PIP_NO_INDEX=1 PIP_FIND_LINKS="$BD/built $BD/wheels" PIP_DISABLE_PIP_VERSION_CHECK=1 TMPDIR=$SCR/tmp; mkdir -p "$TMPDIR"
pip install -q pip==24.0 setuptools==69.5.1 wheel==0.43.0 setuptools-scm==8.1.0 poetry-core==1.9.0 Cython==0.29.37 numpy==1.26.4 || exit 1
# typing==3.7.4.3 (py2-only wheel) is dropped: on Python 3 the stdlib typing shadows it, so it is a no-op in the authors'
# env too. pybiomart 0.2.0 ships only a py2-tagged (pure-Python) wheel; a py2.py3 retag is in the built-wheels tar.
grep -vE "@ git\+|^\s*#|^\s*$|^typing==" "$BD/SCENIC_PLUS/requirements.txt" | sed 's/[[:space:]]*#.*//' > "$SCR/req.txt"
pip install --no-build-isolation -r "$SCR/req.txt" > "$SCR/pip_req.log" 2>&1 || { echo "requirements install failed"; tail -40 "$SCR/pip_req.log"; exit 1; }
for p in pycisTopic pycistarget pySCENIC; do
  SETUPTOOLS_SCM_PRETEND_VERSION=2.0.0 pip install -q --no-deps --no-build-isolation "$BD/git/$p" || { echo "install $p failed"; exit 1; }
done
SITE=$(python -c "import site; print(site.getsitepackages()[0])")
cp -r "$(dirname "$(find "$BD/git/LoomXpy" -name __init__.py -path '*loomxpy/__init__.py' | head -1)")" "$SITE/"   # poetry-built: vendored
# the fork declares python <=3.11.8; Ada has 3.11.16 (paper: 3.11.6) -- a patch-level difference, so the pin is overridden
SETUPTOOLS_SCM_PRETEND_VERSION=1.0a2 pip install -q --no-deps --no-build-isolation --ignore-requires-python "$BD/SCENIC_PLUS" || { echo "install scenicplus failed"; exit 1; }
# pySCENIC master (bundled) imports diptest at module level (pyscenic.binarization, pulled in by pycisTopic Step02);
# the authors' pip-compiled requirements.txt predates that, and the --no-deps install above skips it. Added 22 Dec.
pip install -q --no-deps diptest==0.8.1 || { echo "install diptest failed"; exit 1; }
pip check > "$SCR/pip_check.log" 2>&1; echo "[env] pip check: $(wc -l < "$SCR/pip_check.log") line(s)"; head -20 "$SCR/pip_check.log"
python -c "import scenicplus, pycisTopic, pycistarget, pyscenic, loomxpy, pycisTopic.topic_binarization, pyscenic.binarization; print('[env] imports ok')" || exit 1
# Fail fast on what the snakemake rules import later (region_to_gene / tf_to_gene use arboreto, which imports dask).
python -c "import dask.dataframe, distributed, arboreto.core, scenicplus.enhancer_to_gene, scenicplus.TF_to_gene, scenicplus.triplet_score, scenicplus.eregulon_enrichment, scenicplus.cli.commands; print('[env] rule imports ok')" || exit 1
command -v scenicplus >/dev/null && command -v snakemake >/dev/null || { echo "CLI missing"; exit 1; }
[ -n "${SP_ENV_ONLY:-}" ] && { echo "[env] SP_ENV_ONLY: environment ok, stopping"; pip freeze > "$HOME/bear_rerun/logs/scenicplus_pip_freeze.txt"; exit 0; }

# --- databases (read in place if /share1 is mounted here, else copy to scratch)
# SP_DB_DIR: node-local copy (hg38, 49 GB, does not fit the /share1 quota): /scratch/$USER/scplus_db/<genome> on the
# node the job is pinned to (sbatch --nodelist). Added 23 Dec.
if [ -n "${SP_DB_DIR:-}" ]; then DBD=$SP_DB_DIR; [ -s "$DBD/$RANK" ] && [ -s "$DBD/$SCORE" ] || { echo "no $RANK/$SCORE in $DBD on $(hostname)"; exit 1; }
elif [ -r "$SP/db/$RANK" ]; then DBD=$SP/db; else DBD=$SCR/db; mkdir -p "$DBD"
  rsync -a "$MASTER:$SP/db/$RANK" "$MASTER:$SP/db/$SCORE" "$DBD/" || { echo "db stage failed"; exit 1; }; fi
echo "[db] $DBD"

# --- inputs; peak names to chr:start-end
IN=$SCR/in; OUT=$SCR/out; mkdir -p "$IN" "$OUT" "$SCR/tmp"
# inputs (STAB_IDX / PERTURB modes as in run_method.sh)
bash "$B/scripts/stage_inputs.sh" "$DS" "$RNA" "$ATAC" "$IN" "$SCR/stage" || exit 1
python - "$IN/$ATAC" <<'PY' || exit 1
import re, sys
p = sys.argv[1]; lines = open(p).read().split("\n"); n = 0
for i in range(1, len(lines)):
    m = re.match(r'^("?)(chr[^:\-",]+)-(\d+)-(\d+)("?)(,.*)$', lines[i])
    if m: lines[i] = f'{m.group(1)}{m.group(2)}:{m.group(3)}-{m.group(4)}{m.group(5)}{m.group(6)}'; n += 1
open(p, "w").write("\n".join(lines)); print(f"[peaks] renamed {n} peak names to chr:start-end")
PY

# --- the authors' scripts, with this job's MALLET / memory / CPU
cd "$BD/SCENIC_PLUS"
sed -i "s#^mallet_path=.*#mallet_path=\"$MALLET\"#; s#os.environ\['MALLET_MEMORY'\] = '200G'#os.environ['MALLET_MEMORY'] = '$(( MEMG - 12 ))G'#; s#n_cpu=64#n_cpu=$NC#" Step02.ATAC_preprocessing.py
grep -q "mallet_path=\"$MALLET\"" Step02.ATAC_preprocessing.py && grep -q "n_cpu=$NC" Step02.ATAC_preprocessing.py || { echo "Step02 patch failed"; exit 1; }
CHROMSIZES=$REF/$G/$G.fa.sizes; BLACKLIST=$BD/git/pycisTopic/blacklist/$G-blacklist.v2.bed
echo "[step] 01 $(date +%H:%M)"; python Step01.RNA_preprocessing.py --input_dir "$IN" --output_dir "$OUT" --rna_file_name "$RNA" || exit 1
echo "[step] 02 $(date +%H:%M)"; python Step02.ATAC_preprocessing.py --input_dir "$IN" --output_dir "$OUT" --tmp_dir "$SCR/tmp" \
  --atac_file_name "$ATAC" --blacklist "$BLACKLIST" --chromsize_file_path "$CHROMSIZES" || exit 1
CFG=$BD/SCENIC_PLUS/scplus_pipeline/Snakemake/config/${CELL_TYPE}_${SAMPLE}_config.yaml
python update_config_yaml.py --cisTopic_obj_fname "$OUT/cistopic_obj.pkl" --GEX_anndata_fname "$OUT/adata_final.h5ad" \
  --region_set_folder "$OUT/region_sets" --ctx_db_fname "$DBD/$RANK" --dem_db_fname "$DBD/$SCORE" \
  --path_to_motif_annotations "$BD/motifs/$TBL" --combined_GEX_ACC_mudata "$OUT/ACC_GEX.h5mu" \
  --dem_result_fname "$OUT/dem_results.hdf5" --ctx_result_fname "$OUT/ctx_results.hdf5" \
  --output_fname_dem_html "$OUT/dem_results.html" --output_fname_ctx_html "$OUT/ctx_results.html" \
  --cistromes_direct "$OUT/cistromes_direct.h5ad" --cistromes_extended "$OUT/cistromes_extended.h5ad" \
  --tf_names "$OUT/tf_names.txt" --genome_annotation "$OUT/genome_annotation.tsv" --chromsizes "$OUT/chromsizes.tsv" \
  --search_space "$OUT/search_space.tsv" --tf_to_gene_adjacencies "$OUT/tf_to_gene_adj.tsv" \
  --region_to_gene_adjacencies "$OUT/region_to_gene_adj.tsv" --eRegulons_direct "$OUT/eRegulons_direct.tsv" \
  --eRegulons_extended "$OUT/eRegulons_extended.tsv" --AUCell_direct "$OUT/AUCell_direct.h5mu" \
  --AUCell_extended "$OUT/AUCell_extended.h5mu" --scplus_mdata "$OUT/scplusmdata.h5mu" --temp_dir "$SCR/tmp/sm" \
  --n_cpu "$NC" --seed 666 --ensembl_species "$ENS" --motif_enrichment_species "$MOTSP" \
  --annotation_version v10nr_clust --output_config_path "$CFG" || exit 1
# Offline: the outputs of rule download_genome_annotations, from the authors' function (see header).
cp "$BD/annot/genome_annotation_$ENS.tsv" "$OUT/genome_annotation.tsv"; cp "$BD/annot/chromsizes_$ENS.tsv" "$OUT/chromsizes.tsv"
echo "[step] 06 snakemake $(date +%H:%M)"
cd "$BD/SCENIC_PLUS/scplus_pipeline/Snakemake"
# Motif enrichment (cisTarget, DEM): every worker opens the ranking/score database for its own region set (~9 GB each
# on mm10, more on hg38), so the authors' n_cpu workers ran out of memory at 56 GB/20 and 72 GB/8 (23 Dec). Only the
# worker count of those two rules is lowered (SP_CTX_NCPU); it sets parallelism, not results.
# Snakemake also ran cisTarget and DEM side by side (each holding its own database), which killed sp-K562 at 56 GB on
# hg38 (146873, 25 Dec); a menr=1 resource makes them run one after the other. Scheduling only, results unchanged.
CTXN=${SP_CTX_NCPU:-2}
python - "$CTXN" <<'PY' || { echo "Snakefile patch failed"; exit 1; }
import re, sys
p = "workflow/Snakefile"; s = open(p).read(); n = sys.argv[1]; k = 0
parts = re.split(r'(?m)^(\s*rule \w+:)', s)
for i in range(1, len(parts), 2):
    if "motif_enrichment" in parts[i]:
        parts[i + 1], c = re.subn(r'(?m)^([ \t]*)threads: config\["params_general"\]\["n_cpu"\]',
                                  lambda m: f"{m.group(1)}threads: {n}\n{m.group(1)}resources: menr=1", parts[i + 1]); k += c
assert k >= 2, k
open(p, "w").write("".join(parts)); print(f"[patch] motif enrichment rules: threads={n}, resources menr=1 ({k} rules)")
PY
snakemake --nolock --cores "$NC" --resources menr=1 --snakefile workflow/Snakefile --latency-wait 600 --configfile "$CFG" 2>&1 | tail -40
[ -s "$OUT/scplusmdata.h5mu" ] || { echo "[FAIL] snakemake produced no scplusmdata.h5mu"; exit 1; }
echo "[step] 07 $(date +%H:%M)"; mkdir -p "$SCR/fmt"
python "$BD/SCENIC_PLUS/Step07.format_inferred_grn.py" --output_dir "$SCR/fmt" --inferred_grn_file "$OUT/scplusmdata.h5mu" \
  --cell_type "$CELL_TYPE" --sample_name "$SAMPLE" || exit 1
D=$OUT_ROOT/$DS/SCENIC+; X=$OUT_ROOT/${DS}_extras/SCENIC+; mkdir -p "$D" "$X"
F=$(ls "$SCR/fmt/"*.tsv | head -1); gzip -c "$F" > "$D/$(basename "$F").gz" && echo "[publish] $D/$(basename "$F").gz $(wc -l < "$F") lines"
cp "$CFG" "$OUT"/eRegulons_direct.tsv "$X/" 2>/dev/null; echo "[done] $(date)"
