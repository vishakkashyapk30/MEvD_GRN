#!/usr/bin/env python
"""Build the 5-22 Dec 2026 update deck (BEAR-GRN full reproduction): slide text as JSON and every table as a PNG
in the style of the 4 Dec deck (dark table, alternating rows, bold header, legend strip under the table).

Inputs:
  docs/results/bear/rerun_compare/final/rerun_*.csv    scripts/bear/31_bear_rerun_compare.py on Ada (compare_final)
  ~/.cache/bear/paper/bear_grn_auroc_auprc_tidy.csv    Supplementary Data 2-5 of the BEAR-GRN paper, tidied
Outputs: docs/meetings/figures/2026-12-22/*.png and docs/meetings/deck_12_22.json
Run: python docs/meetings/build_deck_12_22.py
"""
from __future__ import annotations

import glob
import json
from pathlib import Path

import pandas as pd
from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).parent
REPO = HERE.parents[1]
FIG = HERE / "figures" / "2026-12-22"
FIG.mkdir(parents=True, exist_ok=True)
PAPER = Path.home() / ".cache/bear/paper/bear_grn_auroc_auprc_tidy.csv"

# ---------------------------------------------------------------- table renderer (4 Dec deck style)
BG, ALT, HEAD_LINE, TXT, HEAD_TXT, DIM = (40, 42, 54), (53, 55, 70), (90, 93, 112), (226, 228, 236), (255, 255, 255), (170, 174, 190)
GOOD, BAD = (120, 210, 140), (245, 150, 120)
FD = "/usr/share/fonts/truetype/noto/"
S = 2  # supersampling
F_REG = ImageFont.truetype(FD + "NotoSans-Regular.ttf", 17 * S)
F_BOLD = ImageFont.truetype(FD + "NotoSans-Bold.ttf", 17 * S)
F_LEG = ImageFont.truetype(FD + "NotoSans-Italic.ttf", 15 * S)
F_LEGB = ImageFont.truetype(FD + "NotoSans-Bold.ttf", 15 * S)


SAFE = str.maketrans({"\u2212": "-", "\u2248": "~", "\u2192": "->", "\u2264": "<=", "\u2265": ">="})


def _w(t, f):
    return f.getlength(t)


def _wrap(text, font, width):
    words, lines, cur = text.split(), [], ""
    for w in words:
        t = (cur + " " + w).strip()
        if _w(t, font) <= width or not cur:
            cur = t
        else:
            lines.append(cur); cur = w
    lines.append(cur)
    return lines


def table_png(name, header, rows, legend=None, caption=None, colw=None, align=None, max_width=1700):
    """rows: list of lists of str; a cell may be ("text", {"bold":1,"color":(r,g,b)}). colw: max px per column (1x)."""
    pad, rh_min = 14 * S, 40 * S
    n = len(header)
    cells = [[(c[0].translate(SAFE), c[1]) if isinstance(c, tuple) else (str(c).translate(SAFE), {}) for c in r] for r in rows]
    header = [h.translate(SAFE) for h in header]
    legend = [tuple(x.translate(SAFE) for x in it) if isinstance(it, tuple) else it.translate(SAFE) for it in (legend or [])]
    # natural widths, capped by colw
    nat = []
    for j in range(n):
        ws = [_w(header[j], F_BOLD)] + [_w(r[j][0], F_BOLD if r[j][1].get("bold") else F_REG) for r in cells]
        cap = (colw[j] if colw and colw[j] else 520) * S
        nat.append(min(max(ws), cap) + 2 * pad)
    total = sum(nat)
    if total > max_width * S:  # shrink the widest columns proportionally
        f = max_width * S / total
        nat = [w * f for w in nat]
        total = sum(nat)
    W = int(total)

    def lay(text, font, cw):
        return _wrap(text, font, cw - 2 * pad)

    lh = int(24 * S)
    head_lines = [lay(h, F_BOLD, nat[j]) for j, h in enumerate(header)]
    hh = max(rh_min, max(len(l) for l in head_lines) * lh + 2 * pad - 6 * S)
    body = []
    for r in cells:
        ls = [lay(t, F_BOLD if o.get("bold") else F_REG, nat[j]) for j, (t, o) in enumerate(r)]
        body.append((ls, max(rh_min, max(len(l) for l in ls) * lh + 2 * pad - 10 * S)))
    cap_lines = _wrap(caption, F_BOLD, W - 2 * pad) if caption else []
    cap_h = (len(cap_lines) * lh + pad) if caption else 0
    leg_lines = []
    for item in (legend or []):
        lead, txt = item if isinstance(item, tuple) else ("", item)
        leg_lines.append((lead, _wrap((lead + " " + txt).strip(), F_LEG, W - 2 * pad)))
    leg_h = (sum(len(l) for _, l in leg_lines) * int(22 * S) + pad + 6 * S) if legend else 0
    H = int(cap_h + hh + sum(h for _, h in body) + leg_h + 4 * S)
    im = Image.new("RGB", (W, H), BG)
    d = ImageDraw.Draw(im)
    y = 0
    if caption:
        for i, l in enumerate(cap_lines):
            d.text((pad, pad // 2 + i * lh), l, font=F_BOLD, fill=DIM)
        y = cap_h
    x = 0
    al = align or (["l"] + ["c"] * (n - 1))
    def put(lines, font, col, x0, cw, y0, h, color):
        th = len(lines) * lh
        yy = y0 + (h - th) / 2 - 2 * S
        for k, l in enumerate(lines):
            tw = _w(l, font)
            xx = x0 + pad if al[col] == "l" else (x0 + (cw - tw) / 2 if al[col] == "c" else x0 + cw - pad - tw)
            d.text((xx, yy + k * lh), l, font=font, fill=color)
    for j in range(n):
        put(head_lines[j], F_BOLD, j, x, nat[j], y, hh, HEAD_TXT); x += nat[j]
    y += hh
    d.line([(0, y), (W, y)], fill=HEAD_LINE, width=2 * S)
    for i, (ls, h) in enumerate(body):
        if i % 2 == 1:
            d.rectangle([0, y, W, y + h], fill=ALT)
        x = 0
        for j in range(n):
            t, o = cells[i][j]
            put(ls[j], F_BOLD if o.get("bold") else F_REG, j, x, nat[j], y, h, o.get("color", TXT)); x += nat[j]
        y += h
    if legend:
        d.line([(0, y + 2 * S), (W, y + 2 * S)], fill=HEAD_LINE, width=S)
        yy = y + pad
        for lead, lines in leg_lines:
            for k, l in enumerate(lines):
                if k == 0 and lead and l.startswith(lead):
                    d.text((pad, yy), lead, font=F_LEGB, fill=DIM)
                    d.text((pad + _w(lead + " ", F_LEGB), yy), l[len(lead):].strip(), font=F_LEG, fill=DIM)
                else:
                    d.text((pad, yy), l, font=F_LEG, fill=DIM)
                yy += int(22 * S)
    im.save(FIG / f"{name}.png", optimize=True)
    return f"{name}.png", im.size


def f3(x):
    return "—" if x != x else f"{x:.3f}"


def sd(x):
    return "—" if x != x else f"{x:+.4f}"


# ---------------------------------------------------------------- data
P = pd.read_csv(PAPER)
P["dataset"] = P["dataset"].replace({d: "mESC_" + d for d in ["E7.5_rep1", "E7.5_rep2", "E8.5_rep1", "E8.5_rep2"]})
F = pd.concat([pd.read_csv(f) for f in glob.glob(str(REPO / "docs/results/bear/rerun_compare/final/rerun_*.csv"))])
REL = F[F["kind"] == "released"][["dataset", "method", "gt", "AUPRC", "top10k_Precision"]]
RER = F[F["kind"] == "rerun"][["dataset", "method", "gt", "AUPRC", "top10k_Precision"]]
AGR = F[F["kind"] == "agreement"][["dataset", "method", "jaccard_all", "jaccard_top10k", "spearman_shared"]]
M = (P.merge(REL, on=["dataset", "method", "gt"], suffixes=("_paper", "_rel"))
      .merge(RER.rename(columns={"AUPRC": "AUPRC_rer", "top10k_Precision": "P10k_rer"}), on=["dataset", "method", "gt"], how="left"))
M["d_rel"] = M["AUPRC_rel"] - M["AUPRC_paper"]
M["d_rer"] = M["AUPRC_rer"] - M["AUPRC_paper"]
METHODS = ["CellOracle", "Pando-GLM", "Pando-XGB", "FigR", "GRaNIE", "TRIPOD"]
HUMAN = [("K562", "K562"), ("Macrophage_S1", "Mac-S1"), ("Macrophage_S2", "Mac-S2"), ("iPS", "iPSC")]
MOUSE = [("mESC_E7.5_rep1", "E7.5-R1"), ("mESC_E7.5_rep2", "E7.5-R2"), ("mESC_E8.5_rep1", "E8.5-R1"),
         ("mESC_E8.5_rep2", "E8.5-R2"), ("Naive_mESC", "Naive mESC")]
ok = M.dropna(subset=["AUPRC_rer"])
N_CMP = len(ok)
N_WITHIN = int((ok["d_rer"].abs() <= 0.007).sum())

imgs = {}

# T1 scorer check
rows = []
for m in METHODS:
    s = M[M["method"] == m].dropna(subset=["AUPRC_rel"])
    rows.append([m, str(len(s)), f"{s['d_rel'].abs().max():.4f}", f"{s['d_rel'].abs().mean():.5f}"])
imgs["scorer"] = table_png(
    "t1_scorer", ["Method", "Dataset × ground-truth cells", "Max |our score − paper|", "Mean |our score − paper|"], rows,
    legend=[("Our score:", "our Python port of BEAR-GRN's R metric code applied to the networks the authors released on Zenodo."),
            ("Paper:", "AUPRC printed in Supplementary Data 2-5. Ground truths: ChIP, KO, Union, Intersection; 4 human + 5 mouse datasets."),
            ("Missing:", "Naive mESC knockout (6 cells): our scorer finds 0 evaluable edges where the paper has 6-58k; open item.")],
    colw=[200, 260, 260, 260])

# T2/T3 ChIP AUPRC paper vs re-run
def chip_table(name, dsets, title):
    rows = []
    for m in METHODS:
        r = [m]
        for ds, _ in dsets:
            x = M[(M["method"] == m) & (M["dataset"] == ds) & (M["gt"] == "ChIP")]
            if x.empty:
                r.append("—"); continue
            x = x.iloc[0]
            dd = x["d_rer"]
            col = BAD if abs(dd) > 0.005 else TXT
            r.append((f"{x['AUPRC_paper']:.4f} / {x['AUPRC_rer']:.4f}", {"color": col, "bold": abs(dd) > 0.005}))
        rows.append(r)
    dn = [d for d in RER[(RER["method"] == "DIRECT-NET") & (RER["gt"] == "ChIP")].itertuples()]
    r = ["DIRECT-NET (top-10k precision)"]
    for ds, _ in dsets:
        a = REL[(REL["method"] == "DIRECT-NET") & (REL["dataset"] == ds) & (REL["gt"] == "ChIP")]["top10k_Precision"]
        b = RER[(RER["method"] == "DIRECT-NET") & (RER["dataset"] == ds) & (RER["gt"] == "ChIP")]["top10k_Precision"]
        r.append(f"{a.iloc[0]:.3f} / {b.iloc[0]:.3f}" if len(a) and len(b) else "—")
    rows.append(r)
    return table_png(name, ["Method"] + [lab for _, lab in dsets], rows,
                     legend=[("Cells:", "paper / re-run ChIP AUPRC (same scorer for both)."),
                             ("Orange bold:", "|re-run − paper| > 0.005; every other cell is within 0.005."),
                             ("DIRECT-NET:", "no continuous edge score, so BEAR-GRN reports only top-10k precision for it: released / re-run.")],
                     colw=[260] + [190] * len(dsets))

imgs["chip_h"] = chip_table("t2_chip_human", HUMAN, "Human")
imgs["chip_m"] = chip_table("t3_chip_mouse", MOUSE, "Mouse")

# T4 all ground truths
rows = []
for m in METHODS:
    r = [m]
    for g in ["ChIP", "KO", "Union", "Intersection"]:
        s = ok[(ok["method"] == m) & (ok["gt"] == g)]["d_rer"]
        r.append(f"{s.abs().mean():.4f} / {s.abs().max():.4f}" if len(s) else "—")
    s = ok[ok["method"] == m]["d_rer"]
    r.append((f"{len(s)}", {}))
    rows.append(r)
imgs["allgt"] = table_png(
    "t4_all_gt", ["Method", "ChIP", "Knockout", "Union", "Intersection", "Cells"], rows,
    legend=[("Cells:", "mean / max |re-run AUPRC − paper AUPRC| over the datasets the paper reports for that ground truth."),
            ("Coverage:", "ChIP on 9 datasets; KO, Union and Intersection on K562 + 4 mouse (Naive mESC KO pending, see slide 8)."),
            ("Largest gap:", "GRaNIE iPSC ChIP, +0.0156 (re-run above paper); TRIPOD mouse ChIP/Union, −0.004 to −0.007.")],
    colw=[200, 200, 200, 200, 200, 90])

# T5 edge agreement
rows = []
for m in METHODS + ["DIRECT-NET"]:
    s = AGR[AGR["method"] == m]
    rows.append([m, f"{s['jaccard_all'].mean():.3f} ({s['jaccard_all'].min():.3f})",
                 "—" if s["jaccard_top10k"].isna().all() else f"{s['jaccard_top10k'].mean():.3f} ({s['jaccard_top10k'].min():.3f})",
                 "—" if s["spearman_shared"].isna().all() else f"{s['spearman_shared'].mean():.3f} ({s['spearman_shared'].min():.3f})"])
imgs["agree"] = table_png(
    "t5_agreement", ["Method", "Edge-set Jaccard, all edges", "Jaccard, top-10k edges", "Spearman of scores, shared edges"], rows,
    legend=[("Cells:", "mean over the 9 datasets (minimum in brackets), re-run network vs the authors' released network."),
            ("Reading:", "1.000 = identical network. AUPRC can match while scores differ: TRIPOD has edge Jaccard 0.86 but score Spearman 0.40."),
            ("Noise floor:", "GRaNIE re-run against itself with 3 clustering seeds gives edge Jaccard 0.563; vs released 0.491 (K562).")],
    colw=[180, 300, 260, 300])

# static tables
imgs["phases"] = table_png(
    "t6_phases", ["Phase", "What the paper does", "Scope", "Status (22 Dec)"],
    [["A  Accuracy", "AUROC / AUPRC / top-10k precision vs 4 ground truths", "9 methods × 9 datasets", ("7 of 9 methods done; LINGER and SCENIC+ running", {"bold": 1})],
     ["B  Stability", "10 subsamples of 70% of cells; Jaccard of top-10% edges", "K562, Mac-S1, Mac-S2", "Inputs + run mode ready (all 9 methods)"],
     ["C  Scalability", "1k-5k cell subsamples; runtime and memory, 48 h cap", "mESC", "Not started"],
     ["D  Modality tests", "gene-, cell- and ATAC+gene-shuffle; ATAC/RNA swapped across cell types", "8 datasets × 8 methods", "Shuffle modes ready (all 9 methods)"],
     ["E  Replicates", "Edge Jaccard between replicate networks", "E7.5 / E8.5 rep1 vs rep2", "Needs only Phase A networks"]],
    legend=[("Order:", "finish Phase A first, then build the new model while B-E run in parallel (decision of 21 Dec)."),
            ("Ready:", "subsample (STAB_IDX) and shuffle (PERTURB) input modes implemented and tested on the cluster.")],
    colw=[170, 430, 240, 330], align=["l", "l", "l", "l"])

imgs["rules"] = table_png(
    "t7_sources", ["Method", "Code we run", "Version (paper)", "Settings taken from"],
    [["CellOracle", "Authors' BEAR-GRN R/Python scripts", "0.18.0", "BEAR scripts"],
     ["Pando (GLM, XGB)", "Authors' scripts + their mouse cisBP 2021 motif file", "1.1.1", "BEAR scripts, Zenodo files"],
     ["FigR", "Authors' scripts", "0.1.0", "BEAR scripts"],
     ["GRaNIE", "Authors' scripts + their HOCOMOCO v12 TFBS scans", "1.10.0", "BEAR scripts, Zenodo files"],
     ["TRIPOD", "Authors' human script (mouse recipe inferred)", "1.0.0", "BEAR scripts, released networks"],
     ["DIRECT-NET", "Authors' scripts", "1.0.0", "BEAR scripts"],
     ["LINGER", "Authors' fork (BASH_LINGER Step_010-060), scNN mode", "1.0.0", "Fork, BEAR paper, LINGER paper"],
     ["SCENIC+", "Authors' fork (Snakemake pipeline + scenicplus_src)", "1.0a2", "Fork, BEAR paper, SCENIC+ paper"]],
    legend=[("Precedence:", "BEAR-GRN paper > BEAR authors' scripts and forks > each method's own paper."),
            ("Environment:", "R 4.3.2, Seurat 5.0.0, Signac 1.12.0 (1.17.1 dropped RunChromVAR), Python 3.11.")],
    colw=[180, 520, 170, 330], align=["l", "l", "c", "l"])

imgs["fixes"] = table_png(
    "t8_fixes", ["Gap in the first pass", "Fix", "Effect"],
    [["Mouse Pando motif file not public", "Authors' cisBP_mouse_pfms_2021.rds from their Zenodo genome archive", ("Edge Jaccard 1.000 vs released (was 0.67)", {"color": GOOD})],
     ["GRaNIE binding-site scan offline (404)", "Authors' own H12INVIVO PWMScan files from the same archive", ("K562 AUPRC 0.3666 vs 0.3680", {"color": GOOD})],
     ["GRaNIE edges differ (Jaccard ≈ 0.5)", "Seed test: 3 clustering seeds", "Own-vs-own 0.563 ≈ vs released 0.491: noise floor"],
     ["Package versions resolved to 2026", "Paper-era Seurat 5.0.0 / Signac 1.12.0", "TRIPOD and GRaNIE outputs bit-identical: not the cause"],
     ["TRIPOD scores correlate only 0.24", "Current TRIPOD main + clustering seed 1", "Bit-identical output: not version or seed; AUPRC matches anyway"]],
    legend=[("Source:", "Zenodo 20704929 (GENOME_AND_ANNOTATION.zip, Deflate64) holds the authors' reference files the paper used."),
            ("Status:", "remaining differences are within run-to-run noise; the only ChIP AUPRC gap above 0.007 is GRaNIE iPSC (+0.016).")],
    colw=[330, 520, 470], align=["l", "l", "l"])

imgs["linger_steps"] = table_png(
    "t9_linger", ["Step", "What it does", "Our change (why)"],
    [["010", "Load RNA + ATAC, filter, metacells (pseudo-bulk)", ("Save the full log-normalised matrices, not the HVG-subset scaled ones (Step_050 crash)", {"bold": 1})],
     ["020", "Train one scNN per chromosome", "None"],
     ["030", "Cell-population GRN: TF-RE, RE-TG, TF-TG", "Drop a num_cpu argument the bundled package version lacks"],
     ["040", "HOMER motif scan of every peak", "Genome given as FASTA (no internet on nodes)"],
     ["050", "Cell-type-specific GRN", "Drop num_cpu (as 030)"],
     ["060", "Format TF-TG network for BEAR", "None"]],
    legend=[("Mode:", "scNN on all 9 datasets, as the paper reports; bulk 'LINGER' mode was also run on the 4 human datasets in the paper."),
            ("Data:", "LINGER provide_data (Zenodo 23399091), HOMER 4.11 (checksum-verified build), hg38 / mm10 FASTA.")],
    colw=[80, 520, 640], align=["c", "l", "l"])

imgs["linger_bug"] = table_png(
    "t10_linger_bug", ["Object (K562)", "Genes", "Values"],
    [["adata_RNA saved by the fork's Step_010", "2,029 (highly variable only)", "Scaled: min −3.58, max 10"],
     ["Target genes Step_050 looks up", "9,074", "—"],
     [("Target genes missing from the saved matrix", {"bold": 1}), ("7,347 (81%) → KeyError", {"bold": 1, "color": BAD}), "log of negative means → NaN"],
     ["Pseudo-bulk used for training (010-030)", "10,012 (all genes)", "Log-normalised"],
     [("Fixed Step_010 (upstream LINGER behaviour)", {"bold": 1}), ("all genes and all peaks", {"color": GOOD}), ("Log-normalised, non-negative", {"color": GOOD})]],
    legend=[("Cause:", "the fork rebinds adata_RNA / adata_ATAC to the HVG-subset, scaled objects and then writes those; Step_030/050 index them by every gene, TF and peak."),
            ("Cost:", "Step_030 is ~3× slower (all genes), HOMER scans all peaks: ~9-11 h per dataset instead of ~3 h.")],
    colw=[420, 360, 360], align=["l", "l", "l"])

imgs["scenic"] = table_png(
    "t11_scenic", ["Problem on the offline cluster", "Fix", "Check"],
    [["No internet on compute nodes", "228 pinned wheels + sources bundled (0.95 GB)", "sha1 verified on the node"],
     ["cisTarget databases (mm10 26 GB)", "SCREEN v10 clust rankings + scores streamed to /share1", "sha1 matches aertslab"],
     ["21 source-only packages need compiling", "Built once into wheels (annoy: drop test-only setup_requires)", "21 / 21 built"],
     ["pybiomart wheel tagged Python 2 only", "Re-tagged py2.py3 (pure Python)", "Imports"],
     ["SCENIC+ pins Python ≤ 3.11.8; cluster has 3.11.16", "Install with --ignore-requires-python", "Env test passed"],
     ["BioMart call at run time", "Authors' annotation function run once offline", "GRCm39: 45,315 genes"]],
    legend=[("Pipeline:", "authors' Step01 RNA → Step02 pycisTopic (MALLET LDA, 2-50 topics, model 40) → Snakemake → TF-gene triplets."),
            ("Settings:", "search space 1-5 kb, 10 cells per metacell, seed 666, v10nr_clust motif collection (authors' config script).")],
    colw=[430, 520, 260], align=["l", "l", "l"])

imgs["status"] = table_png(
    "t12_status", ["Method", "Datasets done", "Matches paper?", "Next"],
    [["CellOracle, Pando-GLM, Pando-XGB, FigR", "9 / 9", ("Yes: AUPRC within 0.001", {"color": GOOD}), "—"],
     ["GRaNIE", "9 / 9", ("Yes, except iPSC +0.016", {"color": GOOD}), "—"],
     ["TRIPOD", "9 / 9", ("Human yes; mouse −0.004 to −0.007", {"color": GOOD}), "—"],
     ["DIRECT-NET", "9 / 9", ("Top-10k precision within 0.02", {"color": GOOD}), "—"],
     ["LINGER (scNN)", "0 / 9 (3 running)", "—", "Mac-S1/S2 reach Step_050 tonight; K562 ~10 pm"],
     ["SCENIC+", "0 / 9", "—", "mESC E7.5-R2 first; human needs 49 GB hg38 database staged"]],
    legend=[("Cluster limit:", "40 CPUs and 125 GB per user on Ada, so about 3 LINGER jobs or 2 LINGER + 1 SCENIC+ run at a time."),
            ("Estimate:", "LINGER all 9 ≈ 1.5 days; SCENIC+ mouse ≈ 2-3 days after the first run succeeds; then human.")],
    colw=[380, 220, 380, 460], align=["l", "c", "l", "l"])

imgs["beeline"] = table_png(
    "t13_beeline", ["", "BEELINE (Nat. Methods 2020)", "BEAR-GRN (Nat. Commun. 2026)"],
    [["Input", "scRNA-seq only", "Paired scRNA-seq + scATAC-seq"],
     ["Methods", "12 expression-only (GENIE3, GRNBoost2, PIDC, SCODE …)", "9 multi-omic (SCENIC+, LINGER, CellOracle, Pando, FigR …)"],
     ["Ground truth", "Synthetic, curated models, ChIP / STRING networks", "ChIP, knockout, union, intersection, core"],
     ["Beyond accuracy", "Stability", "Stability, scalability, modality shuffles, replicates"],
     ["Used as a leaderboard?", "Yes (GENELink, GNNLink, scGREAT …)", ("Not yet: no method paper found using it", {"bold": 1})]],
    legend=[("Search:", "web, arXiv and bioRxiv on 22 Dec 2026; the paper appeared on 18 Sep 2026. Google Scholar 'cited by' not checked."),
            ("Paper's finding:", "current multi-omic methods are mostly RNA-driven; ATAC adds little independent signal.")],
    colw=[220, 520, 560], align=["l", "l", "l"])

# ---------------------------------------------------------------- slide text
SLIDES = {
    "summary": [
        ("Goal", "Reproduce every BEAR-GRN experiment (9 methods, 9 datasets, phases A-E), then build a model that beats all 9 and uses ATAC."),
        ("Phase A, 7 methods", f"CellOracle, Pando-GLM/XGB, FigR, GRaNIE, TRIPOD, DIRECT-NET are re-run on all 9 datasets; {N_WITHIN} of {N_CMP} AUPRC values are within 0.007 of the paper."),
        ("Gaps closed", "The authors' own motif file (mouse Pando) and binding-site scans (GRaNIE) were found in their Zenodo archive; mouse Pando is now identical to the released networks."),
        ("LINGER", "The authors' fork crashes at Step_050 because Step_010 saves only 2,029 highly variable genes; fixed, all 9 datasets re-running."),
        ("SCENIC+", "Authors' pipeline now installs offline on the cluster; the first mouse run is queued."),
        ("Field", "BEAR-GRN is the multi-omic analogue of BEELINE; no method paper has used it as a benchmark yet."),
    ],
}
json.dump({"imgs": {k: {"file": v[0], "size": v[1]} for k, v in imgs.items()}, "slides": SLIDES,
           "n_cmp": N_CMP, "n_within": N_WITHIN}, open(HERE / "deck_12_22.json", "w"), indent=1)
for k, v in imgs.items():
    print(k, v)
print("within 0.007:", N_WITHIN, "/", N_CMP)
