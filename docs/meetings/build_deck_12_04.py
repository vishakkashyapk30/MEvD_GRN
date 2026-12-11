#!/usr/bin/env python
"""Build docs/meetings/presentation_15th_nov_4th_dec.md, slide by slide (advisor feedback of 19 Nov 2026; work from
15 Nov to 4 Dec 2026), from compiled results:
  docs/results/bear/matched.csv (+ _per_dataset.csv)        scripts/bear/27_bear_matched_table.py
  docs/results/scmgrn/final/*.json                           scripts/scmgrn/25_scmgrn_baseline_table.py
  docs/results/pbmc/tf_specificity.csv                       scripts/pbmc/30_pbmc_tf_specificity.py
Rows with missing results print "pending". Run: python docs/meetings/build_deck_12_04.py
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
REPO = HERE.parents[1]
OUT = HERE / "presentation_15th_nov_4th_dec.md"
_s = importlib.util.spec_from_file_location("d14", HERE / "build_deck_11_14.py")
d14 = importlib.util.module_from_spec(_s)
_s.loader.exec_module(d14)
_t = importlib.util.spec_from_file_location("t27", REPO / "scripts/bear/27_bear_matched_table.py")
t27 = importlib.util.module_from_spec(_t)
_t.loader.exec_module(t27)

BM = REPO / "docs/results/bear/matched.csv"
B = pd.read_csv(BM) if BM.exists() else pd.DataFrame(columns=["gt", "method", "kind"])
BKM = REPO / "docs/results/bear/matched_kocov.csv"
BK = pd.read_csv(BKM) if BKM.exists() else pd.DataFrame(columns=["gt", "method", "kind"])
BPD = REPO / "docs/results/bear/matched_per_dataset.csv"
MS1 = (pd.read_csv(BPD).query("dataset == 'Macrophage_S1'").assign(n_datasets=1) if BPD.exists()
       else pd.DataFrame(columns=["gt", "method", "kind"]))
BLS = REPO / "docs/results/bear/matched_linger_per_seed.csv"
LPS = pd.read_csv(BLS) if BLS.exists() else pd.DataFrame(columns=["gt", "method", "dataset", "seed"])
LMETA = (pd.read_csv(REPO / "docs/results/bear/linger_rerun_meta.csv")
         if (REPO / "docs/results/bear/linger_rerun_meta.csv").exists() else pd.DataFrame())
LBM = (pd.read_csv(REPO / "docs/results/bear/linger_rerun_bear_metric.csv")
       if (REPO / "docs/results/bear/linger_rerun_bear_metric.csv").exists() else pd.DataFrame())
PAPER_SHUF = pd.read_csv(REPO / "configs/bear/paper_numbers/bear_grn_modality_shuffle_tidy.csv")
_bp = REPO / "docs/results/bear/bootstrap_pairs.csv"
_bpk = REPO / "docs/results/bear/bootstrap_kocov_pairs.csv"
BOOT = pd.read_csv(_bp) if _bp.exists() else pd.DataFrame(columns=["gt", "A", "B", "statistic"])
BOOTK = pd.read_csv(_bpk) if _bpk.exists() else pd.DataFrame(columns=["gt", "A", "B", "statistic"])
_be = REPO / "docs/results/bear/bootstrap.csv"
BOOTE = pd.read_csv(_be) if _be.exists() else pd.DataFrame(columns=["gt", "method", "statistic"])
_pt = REPO / "docs/results/pbmc/tf_specificity.csv"
PTS = pd.read_csv(_pt) if _pt.exists() else pd.DataFrame(columns=["model", "space"])
PBMC_LINGER, PBMC_TF, PBMC_TA = ("unsupervised/none/linger", "collectri/tf/fm_h384/seed42",
                                 "collectri/target_all/fm_h384/seed42")
# K562 ChIP, seed-42 folds, all ChIP-scored TFs: matched tests with the covariate counted over all label files (as in
# the earlier slides) vs over the ChIP labels of the training TFs only. Scratch check of 29 Nov 2026 (bear_matched.py with the
# covariate swapped, not yet a repo script); columns: caliper AUROC, caliper pair win rate, covariate-adjusted AUROC.
K562_CHIPCOV = [
    ("In-degree over the ChIP labels of the training TFs (the new covariate)", (0.610, 0.687, 0.667), (0.526, 0.633, 0.529)),
    ("In-degree over all labels of the training TFs (the covariate of {scope})", (0.520, 0.604, 0.522), (0.521, 0.561, 0.511)),
    ("MeVD-GRN, same-TF negatives + within-TF ranking loss", (0.564, 0.617, 0.601), (0.535, 0.578, 0.549)),
    ("Logistic regression, cell data only (20 parameters)", (0.580, 0.588, 0.584), (0.539, 0.544, 0.535)),
]
BCOLS = [("AUROC_inspace", "AUROC"), ("AUROC_perTF", "AUROC per TF"), ("AUROC_degmatched", "degree-matched"),
         ("AUROC_caliper", "caliper-matched"), ("AUROC_adjusted", "covariate-adjusted"),
         ("AUROC_aiyappa", "degree-corrected")]


def f3(x):
    return "pending" if x is None or x != x else f"{x:.3f}"


def bdiff(gt, A, B, stat="caliper_pairwin", D=None):
    """paired TF-bootstrap difference A - B: '+0.010 [+0.004, +0.016], p = 0.002'."""
    D = BOOT if D is None else D
    r = D[(D["gt"] == gt) & (D["A"] == A) & (D["B"] == B) & (D["statistic"] == stat)]
    if r.empty:
        return "pending"
    r = r.iloc[0]
    p = "p < 0.001" if r.p_two_sided < 0.001 else f"p = {r.p_two_sided:.3f}"
    return f"{r['diff']:+.3f} [{r.ci_low:+.3f}, {r.ci_high:+.3f}], {p}"


def bci(gt, m, stat="caliper_pairwin"):
    r = BOOTE[(BOOTE["gt"] == gt) & (BOOTE["method"] == m) & (BOOTE["statistic"] == stat)]
    return "pending" if r.empty else f"{r.iloc[0].estimate:.3f} [{r.iloc[0].ci_low:.3f}, {r.iloc[0].ci_high:.3f}]"


def boot_table(gt, pairs, D=None):
    lines = ["| A | B | Caliper pair win rate, A - B [95% CI], p | Covariate-adjusted AUROC, A - B [95% CI], p |",
             "|---|---|---|---|"]
    for a, b, la, lb in pairs:
        lines.append(f"| {la} | {lb} | {bdiff(gt, a, b, 'caliper_pairwin', D)} | {bdiff(gt, a, b, 'adjusted_auroc', D)} |")
    return "\n".join(lines)


def bget(gt, m, col, D=None):
    D = B if D is None else D
    r = D[(D["gt"] == gt) & (D["method"] == m)]
    return float(r[col].iloc[0]) if len(r) and col in r else None


def bn(gt, m, D=None):
    D = B if D is None else D
    r = D[(D["gt"] == gt) & (D["method"] == m)]
    return int(r["n_datasets"].iloc[0]) if len(r) else 0


def btable(gt, items, cols=BCOLS, D=None):
    """items: [(method, label)]; bold = best, italics = second best per column among the shown rows."""
    vals = {m: [bget(gt, m, c, D) for c, _ in cols] for m, _ in items}
    best = []
    for j in range(len(cols)):
        col = sorted({round(v[j], 3) for v in vals.values() if v[j] is not None and v[j] == v[j]}, reverse=True)
        best.append(col[:2])
    out = ["| Method | Datasets | " + " | ".join(h for _, h in cols) + " |", "|---|---|" + "---|" * len(cols)]
    for m, lab in items:
        cells = []
        for j, x in enumerate(vals[m]):
            t = f3(x)
            if x is not None and x == x and best[j]:
                if round(x, 3) == best[j][0]:
                    t = f"**{t}**"
                elif len(best[j]) > 1 and round(x, 3) == best[j][1]:
                    t = f"*{t}*"
            cells.append(t)
        out.append(f"| {lab} | {bn(gt, m, D) or '–'} | " + " | ".join(cells) + " |")
    return "\n".join(out)


RELEASED = [("LINGER", "LINGER"), ("TRIPOD", "TRIPOD"), ("CellOracle", "CellOracle"), ("SCENIC+", "SCENIC+"),
            ("FigR", "FigR"), ("GRaNIE", "GRaNIE"), ("Pando-GLM", "Pando-GLM"), ("Pando-XGB", "Pando-XGB")]
BASE = [("baseline_indegree", "In-degree (training TFs' links)"), ("baseline_pearson", "Pearson"),
        ("baseline_grnboost2", "GRNBoost2"), ("baseline_coverage", "All measured pairs")]
MEVD = [("mevd_fm_h384_hubmotif", "MeVD-GRN"), ("mevd_fm_h384_hubmotif_L2", "MeVD-GRN, L2 (no cell-type labels)")]
ATAC_BEAR = [("mevd_fm_h384_hubmotif_seeds42to44", "MeVD-GRN, full data"),
             ("mevd_fm_h384_hubmotif_atacnone", "MeVD-GRN, ATAC removed (all four routes)"),
             ("mevd_fm_h384_hubmotif_atacshuffle", "MeVD-GRN, ATAC shuffled across genes")]
LINGER_COND = [("LINGER", "Released (BEAR-GRN)"), ("linger_rerun_full", "Re-run, full data"),
               ("linger_rerun_peakshuffle", "Re-run, ATAC peaks shuffled"),
               ("linger_rerun_random", "Re-run, ATAC fully randomised")]
LINGER_DS = ["Macrophage_S1", "Macrophage_S2", "K562", "iPS"]
NEG = [("baseline_indegree", "In-degree (training TFs' links)"),
       ("mevd_fm_h384_hubmotif_seeds42to44", "MeVD-GRN, degree-matched negatives (headline)"),
       ("mevd_fm_h384_hubmotif_sametf", "MeVD-GRN, same-TF negatives"),
       ("mevd_fm_h384_hubmotif_sametf_bpr", "MeVD-GRN, same-TF negatives + within-TF ranking loss"),
       ("simple_lr_data", "Logistic regression, cell data only (20 parameters; same-TF negatives)"),
       ("simple_lda_data", "LDA, cell data only (same-TF negatives)")]


def linger_rows(gt="ChIP"):
    """(dataset, seed) pairs that have every re-run condition, in LINGER_DS order."""
    L = LPS[(LPS["gt"] == gt) & LPS["method"].str.startswith("linger_rerun_")]
    out = []
    for ds in LINGER_DS:
        x = L[L["dataset"] == ds]
        for sd in sorted(x["seed"].unique()):
            if set(x[x["seed"] == sd]["method"]) >= {m for m, _ in LINGER_COND[1:]}:
                out.append((ds, int(sd)))
    return out


def lget(ds, seed, m, col, gt="ChIP"):
    L = LPS[(LPS["gt"] == gt) & (LPS["method"] == m) & (LPS["dataset"] == ds)]
    if m != "LINGER":
        L = L[L["seed"] == seed]
    return float(L[col].mean()) if len(L) else None


def lmeta(ds, seed):
    if LMETA.empty:
        return "–"
    x = LMETA[(LMETA["dataset"] == ds) & (LMETA["seed"] == seed)]
    if not len(x):
        return "–"
    k, mc, c = int(x["k_pseudo_labels"].iloc[0]), int(x["metacells"].iloc[0]), int(x["cells"].iloc[0])
    return f"{c} cells, one population, {mc} metacells" if k == 1 else f"{c} cells, k-means k = {k}, {mc} metacells"


def linger_table(col, gt="ChIP"):
    rows = linger_rows(gt)
    head = "| Dataset | Seed | Pseudo-labels | " + " | ".join(l for _, l in LINGER_COND) + " |"
    out = [head, "|" + "---|" * (3 + len(LINGER_COND))]
    acc = {m: [] for m, _ in LINGER_COND}
    for ds, sd in rows:
        v = [lget(ds, sd, m, col, gt) for m, _ in LINGER_COND]
        for (m, _), x in zip(LINGER_COND, v):
            if x is not None:
                acc[m].append(x)
        out.append(f"| {ds} | {sd} | {lmeta(ds, sd)} | " + " | ".join(f3(x) for x in v) + " |")
    if rows:
        out.append(f"| **Mean over the {len(rows)} runs** | | | " +
                   " | ".join(f3(sum(a) / len(a)) if a else "–" for a in acc.values()) + " |")
    return "\n".join(out)


def bear_metric_table():
    """LINGER on BEAR-GRN's own metric (AUROC over the evaluable edges, no hub control): the paper's numbers next to
    our scoring of the released network and of our re-runs."""
    P = PAPER_SHUF[PAPER_SHUF["Method"] == "LINGER"]
    pv = lambda ds, c: f3(float(P[(P["dataset"] == ds) & (P["condition"] == c)]["AUROC"].iloc[0])) \
        if len(P[(P["dataset"] == ds) & (P["condition"] == c)]) else "–"
    def ours(ds, m, sd):
        x = LBM[(LBM["dataset"] == ds) & (LBM["method"] == m) & (LBM["seed"] == sd)] if len(LBM) else LBM
        return float(x["AUROC"].iloc[0]) if len(x) else None
    head = ("| Dataset | Seed | Paper: LINGER | Paper: RNA and ATAC both shuffled (its near-null baseline) | Released, our scoring | "
            "Re-run, full data | Re-run, ATAC peaks shuffled | Re-run, ATAC fully randomised |")
    out = [head, "|" + "---|" * 8]
    for ds, sd in linger_rows():
        out.append(f"| {ds} | {sd} | {pv(ds, 'Original')} | {pv(ds, 'ATAC_Gene_Shuffle')} | {f3(ours(ds, 'LINGER', -1))} | "
                   + " | ".join(f3(ours(ds, m, sd)) for m, _ in LINGER_COND[1:]) + " |")
    return "\n".join(out)


def lmean(m, col, gt="ChIP"):
    v = [lget(ds, sd, m, col, gt) for ds, sd in linger_rows(gt)]
    v = [x for x in v if x is not None]
    return sum(v) / len(v) if v else None


def nparams(model, nf):
    cov = nf * (nf + 1) // 2
    return {"lr": nf + 1, "lda": 2 * nf + cov, "qda": 2 * (nf + cov), "gnb": 4 * nf, "gmm": 2 * 4 * (nf + cov + 1),
            "rbf": 301, "mlp": nf * 32 + 32 + 32 + 1, "hgb": "200 trees"}[model]


SIMPLE = []
for mdl in ["lr", "lda", "qda", "gnb", "gmm", "rbf", "mlp", "hgb"]:
    for fs, nf in (("all", 20), ("data", 19)):
        SIMPLE.append((f"simple_{mdl}_{fs}", f"{t27.MODEL[mdl]}, {'all 20 features' if fs == 'all' else 'cell data only'}"
                       f" ({nparams(mdl, nf)}{'' if mdl == 'hgb' else ' parameters'})"))
SIMPLE_KO = [(f"simple_{m}_{fs}_perturbation", f"{t27.MODEL[m]}, {'all 20 features' if fs == 'all' else 'cell data only'}, "
              "trained on knockout labels only") for m in ["lr", "lda", "gnb", "hgb"] for fs in ("data", "all")]
LABELFREE = [("lf_ggm_ridge", "Gaussian graphical model (ridge neighbourhood regression)"),
             ("lf_regdiffusion", "RegDiffusion (diffusion model with a learned gene x gene adjacency)"),
             ("lf_deepsem", "DeepSEM (sparse structural-equation VAE)"),
             ("baseline_pearson", "Pearson"), ("baseline_grnboost2", "GRNBoost2"),
             ("SCENIC+", "SCENIC+ (released)"), ("LINGER", "LINGER (released)")]

SMG_ATAC = [(d14.MEVD, "MeVD-GRN, full data"), ("mevd_fm_h384_obs_atacnone", "MeVD-GRN, every ATAC input removed"),
            ("mevd_fm_h384_obs_atacshuffle", "MeVD-GRN, every ATAC input shuffled across genes"),
            (d14.SMG, "scMultiomeGRN, full data"), ("official_scmultiomegrn_scrna_only", "scMultiomeGRN, ATAC removed (RNA only)"),
            ("official_scmultiomegrn_atac_shuffle", "scMultiomeGRN, ATAC shuffled across TFs")]
LADDER = [("lr_degree_only", "Logistic regression on the two link counts (4 parameters)"),
          ("ladder_beta", "beta-model (one parameter per TF)"),
          ("ladder_lsm2", "Latent-space model, 2 dimensions"), ("ladder_lsm4", "Latent-space model, 4 dimensions"),
          ("ladder_lsm8", "Latent-space model, 8 dimensions"),
          ("ladder_dclsm2", "Degree-corrected latent-space model, 2 dimensions"),
          ("ladder_dclsm8", "Degree-corrected latent-space model, 8 dimensions"),
          ("ladder_lda", "LDA on cell-data pair features (Gaussian)"), ("ladder_qda", "QDA on cell-data pair features"),
          ("ladder_gnb", "Gaussian naive Bayes on cell-data pair features"),
          ("ladder_gmm", "Gaussian mixture classifier on cell-data pair features")]


def mark(rows, ncols):
    """rows: [(label, [values])]; bold = best, italics = second best per column; None prints '–'."""
    out = []
    tops = []
    for j in range(ncols):
        col = sorted({round(v[j], 3) for _, v in rows if v[j] is not None}, reverse=True)
        tops.append(col[:2])
    for lab, v in rows:
        cells = []
        for j, x in enumerate(v):
            if x is None:
                cells.append("–")
                continue
            t = f"{x:.3f}"
            if round(x, 3) == tops[j][0]:
                t = f"**{t}**"
            elif len(tops[j]) > 1 and round(x, 3) == tops[j][1]:
                t = f"*{t}*"
            cells.append(t)
        out.append(f"| {lab} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def pm(model, space, col):
    r = PTS[(PTS["model"] == model) & (PTS["space"] == space)]
    return float(r[col].mean()) if len(r) else None


def pbmc_table():
    E, T = "expressed", "linger_tg"
    rows = [
        ("LINGER, re-run on the same cells", [pm(PBMC_LINGER, E, "own"), pm(PBMC_LINGER, E, "own_auprr"),
                                              pm(PBMC_LINGER, T, "own"), pm(PBMC_LINGER, T, "own_auprr")]),
        ("MeVD-GRN, TF-held-out (`tf`), 5 seeds (October run)", [0.7343, 2.135, None, None]),
        ("MeVD-GRN, TF-held-out (`tf`), seed 42", [pm(PBMC_TF, E, "own"), pm(PBMC_TF, E, "own_auprr"),
                                                   pm(PBMC_TF, T, "own"), pm(PBMC_TF, T, "own_auprr")]),
        ("MeVD-GRN, target-held-out (`target_all`), seed 42", [pm(PBMC_TA, E, "own"), pm(PBMC_TA, E, "own_auprr"),
                                                               pm(PBMC_TA, T, "own"), pm(PBMC_TA, T, "own_auprr")]),
        ("ATAC gene activity of the target (same for every TF)", [pm(PBMC_LINGER, E, "atac"), pm(PBMC_LINGER, E, "atac_auprr"),
                                                                  pm(PBMC_LINGER, T, "atac"), pm(PBMC_LINGER, T, "atac_auprr")]),
        ("RNA mean of the target (same for every TF)", [pm(PBMC_LINGER, E, "rna_mean"), None, pm(PBMC_LINGER, T, "rna_mean"), None]),
        ("LINGER, published (Table S7; its own target genes)", [None, None, 0.7143, 2.2526]),
        ("SCENIC+, published (Table S7)", [None, None, 0.5481, 1.2905]),
    ]
    return ("| Method | All expressed genes: AUROC | AUPR ratio | LINGER's target genes: AUROC | AUPR ratio |\n"
            "|---|---|---|---|---|\n" + mark(rows, 4))


def pbmc_spec_table():
    lines = ["| Genes scored | Method | own TF's row | another TF's row | mean of all TF rows | own row minus mean row | own row within ATAC strata |",
             "|---|---|---|---|---|---|---|"]
    for sp, spl in [("linger_tg", "LINGER's target genes"), ("expressed", "All expressed genes")]:
        for m, ml in [(PBMC_LINGER, "LINGER"), (PBMC_TF, "MeVD-GRN `tf`"), (PBMC_TA, "MeVD-GRN `target_all`")]:
            lines.append(f"| {spl} | {ml} | " + " | ".join(f3(pm(m, sp, c)) for c in
                                                            ["own", "swap", "mean_row", "resid", "in_atac"]) + " |")
    return "\n".join(lines)


def chipcov_table(scope):
    rows = [(lab.format(scope=scope), list(a) + list(b)) for lab, a, b in K562_CHIPCOV]
    return ("| Score | Covariate over all labels: caliper-matched | caliper pair win rate | covariate-adjusted "
            "| Covariate over ChIP labels: caliper-matched | caliper pair win rate | covariate-adjusted |\n"
            "|---|---|---|---|---|---|---|\n" + mark(rows, 6))


def smg_ds(ds, m, key="test_aupr"):
    """scMultiomeGRN ablation on one dataset (lung or hema), from docs/results/scmgrn/baselines/vs_smg_<ds>.json."""
    import json
    f = REPO / f"docs/results/scmgrn/baselines/vs_smg_{ds}.json"
    if not f.exists():
        return None
    for sec in json.load(open(f))["sections"]:
        for r in sec["rows"]:
            if r["method"] == m:
                return r.get(key)
    return None


def smg_ds_table():
    items = [(d14.SMG, "Full model (ATAC + RNA)"), ("official_scmultiomegrn_scrna_only", "RNA only (ATAC removed)"),
             ("official_scmultiomegrn_atac_only", "ATAC only (RNA removed)"),
             ("official_scmultiomegrn_no_prior", "Without the known-links graph")]
    out = ["| scMultiomeGRN variant | Lung (9 cell types): AUPR | p vs full | Blood (3 cell types): AUPR | p vs full |",
           "|---|---|---|---|---|"]
    pf = lambda x: "–" if x is None else ("< 0.001" if x < 1e-3 else f"{x:.2f}")
    for m, lab in items:
        out.append(f"| {lab} | {f3(smg_ds('lung', m))} | {pf(smg_ds('lung', m, 'test_aupr_p'))} | "
                   f"{f3(smg_ds('hema', m))} | {pf(smg_ds('hema', m, 'test_aupr_p'))} |")
    return "\n".join(out)


def best_of(gt, items, col):
    xs = [(bget(gt, m, col), lab) for m, lab in items if bget(gt, m, col) is not None]
    xs = [x for x in xs if x[0] == x[0]]
    return max(xs) if xs else (None, "–")


# Each part: divider slide, content slides, conclusion slide.
PARTS = [
    ("Metric sources", "Where each metric comes from, and which are own", ["sources"]),
    ("Hub control", "BEAR-GRN methods against the in-degree rule", ["bear_chip", "bear_ko", "chipcov"]),
    ("ATAC on BEAR-GRN", "MeVD-GRN and a LINGER re-run without ATAC", ["atac_bear", "linger_setup", "linger_more",
                                                                        "linger_bearmetric"]),
    ("scMultiomeGRN", "ATAC, the input graph and the parameter ladder", ["atac_smg", "smg_atac",
                                                                                      "ladder_off", "ladder_tf"]),
    ("Simple models", "Supervised and label-free models on BEAR-GRN", ["simple_chip", "simple_ko",
                                                                             "simple_ko_only", "labelfree"]),
    ("MeVD-GRN retrained", "Same-TF negatives and a within-TF ranking loss", ["retrain", "retrain_ko", "retrain_boot"]),
    ("PBMC10k", "LINGER's own benchmark, compared like-for-like", ["pbmc", "pbmc_spec"]),
]
ORDER = ["summary"]
for _i, (_t, _s, _ks) in enumerate(PARTS, 1):
    ORDER += [f"part{_i}"] + _ks + [f"concl{_i}"]
ORDER += ["next"]
N = {k: i + 1 for i, k in enumerate(ORDER)}
PART_OF = {k: i for i, (_, _, ks) in enumerate(PARTS, 1) for k in ks}


def rng(a, b):
    return f"slides {N[a]}-{N[b]}"


def part(i):
    return f"Part {i} (slides {N[f'part{i}']}-{N[f'concl{i}']})"


def parts(*keys):
    ps = sorted({PART_OF[k] for k in keys})
    return "Parts " + ", ".join(map(str, ps[:-1])) + f" and {ps[-1]}" if len(ps) > 1 else f"Part {ps[0]}"


def main():
    S = {}
    all_methods = RELEASED + BASE + MEVD + SIMPLE + LABELFREE[:3]
    bc = best_of("ChIP", all_methods, "AUROC_caliper")
    ba = best_of("ChIP", all_methods, "AUROC_adjusted")
    H, ST, BP = "mevd_fm_h384_hubmotif_seeds42to44", "mevd_fm_h384_hubmotif_sametf", "mevd_fm_h384_hubmotif_sametf_bpr"
    H0 = M = "mevd_fm_h384_hubmotif"
    lr = linger_rows()
    lds = sorted({d for d, _ in lr}, key=LINGER_DS.index)
    o = lambda m, k: f3(d14.v(d14.OFF, m, k))
    t = lambda m, k: f3(d14.v(d14.TF, m, k))
    old_scope = parts('bear_chip', 'atac_bear', 'simple_chip', 'retrain')

    title = """# Degree-controlled evaluation, ATAC value, simple models, non-GNN models and PBMC10k

Advisor meeting, follow-up on the feedback of 19 November 2026. Covers the work from 15 November to 4 December 2026
(the meetings of 22 and 29 November did not take place). In every table **bold** marks the best value in a column and
*italics* the second best."""

    S["summary"] = f"""Summary

- **Metric sources, {part(1)}.** Degree-matched test negatives are published (Aiyappa et al., ICML 2025; Cappelletti
  et al., Bioinformatics Advances 2024; BioGraphBench-PPI, Frontiers in Bioinformatics 2026). The caliper test is the
  covariate-adjusted ROC of biostatistics (Janes & Pepe, Biometrika 2009) with degree as the covariate. No
  link-prediction paper uses a caliper on degree; the statistical method is established.
- **Hub control on BEAR-GRN, {part(2)}.** On ChIP, no released method exceeds
  {f3(best_of('ChIP', RELEASED, 'AUROC_caliper')[0])} caliper-matched AUROC ({best_of('ChIP', RELEASED, 'AUROC_caliper')[1]}). MeVD-GRN:
  {f3(bget('ChIP', M, 'AUROC_caliper'))} caliper-matched, {f3(bget('ChIP', M, 'AUROC_adjusted'))} covariate-adjusted,
  level with the in-degree rule. The covariate counts ChIP and knockout labels together; on K562, in-degree over ChIP
  labels alone still scores {K562_CHIPCOV[0][1][0]:.3f} caliper-matched under it, so the ChIP matched numbers are upper
  bounds until re-scored on all 9 datasets.
- **ATAC on BEAR-GRN, {part(3)}:** no model gains from ATAC. MeVD-GRN, ChIP caliper-matched AUROC: full
  {f3(bget('ChIP', H, 'AUROC_caliper'))}, ATAC removed {f3(bget('ChIP', M + '_atacnone', 'AUROC_caliper'))}, ATAC shuffled
  {f3(bget('ChIP', M + '_atacshuffle', 'AUROC_caliper'))} (9 datasets, 3 seeds). LINGER re-run ({', '.join(lds)}; mean of
  {len(lr)} runs): full {f3(lmean('linger_rerun_full', 'AUROC_caliper'))}, peaks shuffled
  {f3(lmean('linger_rerun_peakshuffle', 'AUROC_caliper'))}, fully randomised {f3(lmean('linger_rerun_random', 'AUROC_caliper'))}.
- **The scMultiomeGRN benchmark, {part(4)}:** MeVD-GRN and scMultiomeGRN are unchanged without ATAC; scMultiomeGRN's
  input graph is 90% of the ATAC-derived answer key and explains its score. The beta-model (one parameter per TF)
  matches MeVD-GRN on the official test ({o('ladder_beta', 'test_aupr')} vs {o(d14.MEVD, 'test_aupr')} AUPR).
- **Simple models, {part(5)}:** on BEAR-GRN ChIP a 20-parameter logistic regression on cell data reaches
  {f3(bget('ChIP', 'simple_lr_data', 'AUROC_caliper'))} caliper-matched AUROC (MeVD-GRN
  {f3(bget('ChIP', M, 'AUROC_caliper'))}). On KO, the in-degree counted over knockout labels alone scores
  {f3(bget('KO', 'simple_deg_all_perturbation', 'AUROC_caliper'))} caliper-matched; with it as the covariate MeVD-GRN
  falls to {f3(bget('KO', M, 'AUROC_caliper', BK))}. DeepSEM, RegDiffusion and a ridge Gaussian graphical model score at
  the level of the released methods.
- **MeVD-GRN retrained, {part(6)}:** same-TF negatives plus a within-TF ranking loss raise its ChIP caliper-matched
  AUROC from {f3(bget('ChIP', H, 'AUROC_caliper'))} to {f3(bget('ChIP', BP, 'AUROC_caliper'))} and the covariate-adjusted
  AUROC to {f3(bget('ChIP', BP, 'AUROC_adjusted'))}. It is then ahead of the logistic regression on the caliper pair win
  rate and level on the covariate-adjusted AUROC. KO stays at chance with the knockout-label covariate.
- **PBMC10k, {part(7)}:** LINGER re-run on the same cells reproduces its published score
  ({f3(pm(PBMC_LINGER, 'linger_tg', 'own'))} vs 0.714 AUROC) and is ahead of MeVD-GRN like-for-like
  ({f3(pm(PBMC_LINGER, 'linger_tg', 'own'))} vs {f3(pm(PBMC_TA, 'linger_tg', 'own'))}); the earlier "MeVD-GRN 0.734 vs LINGER
  0.714" compared different gene sets and is withdrawn. Both methods' scores are TF-agnostic (another TF's row
  scores as well as the TF's own) and below a ranker on the target's ATAC activity alone."""

    def sl(*keys):
        return ", ".join(str(n) for n in sorted({N[k] for k in keys}))

    BEARK = ("bear_chip", "bear_ko", "atac_bear", "simple_chip", "simple_ko", "simple_ko_only", "retrain", "retrain_ko",
             "labelfree")
    SMGK = ("atac_smg", "smg_atac", "ladder_off", "ladder_tf")
    L_AIY = "[Aiyappa et al., ICML 2025](https://arxiv.org/abs/2405.14985)"
    L_BGB = "[BioGraphBench-PPI, Front. Bioinform. 2026](https://doi.org/10.3389/fbinf.2026.1966469)"
    L_CAP = "[Cappelletti et al., Bioinform. Adv. 2024](https://doi.org/10.1093/bioadv/vbae036)"
    L_JP08 = "[Janes & Pepe, Biometrics 2008](https://doi.org/10.1111/j.1541-0420.2007.00823.x)"
    L_JP09 = "[Janes & Pepe, Biometrika 2009](https://doi.org/10.1093/biomet/asp002)"
    L_PFS = "[Pepe, Fan & Seymour, Acad. Radiol. 2013](https://doi.org/10.1016/j.acra.2013.03.004)"
    L_RR = "[Rosenbaum & Rubin, Am. Stat. 1985](https://doi.org/10.1080/00031305.1985.10479383)"
    L_AUS = "[Austin, Pharm. Stat. 2011](https://doi.org/10.1002/pst.433)"
    L_STU = "[Stuart, Stat. Sci. 2010](https://doi.org/10.1214/09-STS313)"
    L_BEL = "[Bellogin et al., Inf. Retr. J. 2017](https://doi.org/10.1007/s10791-017-9312-z)"
    L_BEAR = "[BEAR-GRN, Nat. Commun. 2026](https://doi.org/10.1038/s41467-026-77838-w)"
    L_SMG = "[scMultiomeGRN, NAR 2025](https://doi.org/10.1093/nar/gkaf138)"
    L_LIN = "[LINGER, Nat. Biotechnol. 2024](https://doi.org/10.1038/s41587-024-02182-7)"
    L_PM = "[Park & Marcotte, Nat. Methods 2012](https://doi.org/10.1038/nmeth.2259)"
    FIG = "figures/metric_sources"

    S["sources"] = f"""Where each metric in this deck comes from (item 1)

| Metric | Slides | Defined in | Published, or own |
|---|---|---|---|
| AUROC and AUPR, official split of the scMultiomeGRN benchmark | {sl(*SMGK[:3])} | {L_SMG} | Published (the benchmark's own metrics) |
| BEAR-GRN's own AUROC: edges a method outputs, kept if TF and target are in the ground truth, equal positives and negatives | {sl('linger_bearmetric', 'concl3')} | {L_BEAR} | Published (the benchmark's own metric) |
| Cistrome AUROC and AUPR ratio, PBMC10k | {sl('pbmc')} | {L_LIN} | Published (the benchmark's own metrics) |
| Degree-corrected AUROC (non-links drawn with the links' endpoint-degree distributions) | {sl(*BEARK)} | {L_AIY} | Published, used as defined |
| Covariate-adjusted AUROC (AUROC within covariate strata, weighted by positives) | {sl(*BEARK, 'linger_more', 'retrain_boot', 'chipcov')} | {L_JP09}; {L_PFS}; popularity strata in recommender evaluation: {L_BEL} | Published method; the strata (TF x 20 in-degree groups) are own |
| Caliper-matched AUROC (non-link within 0.1 log-degree, else the link is dropped) | {sl(*BEARK, *SMGK, 'linger_setup', 'chipcov')} | Caliper matching: {L_RR}; {L_AUS}; dropped units: {L_STU}; matched case-control ROC: {L_JP08} | Published method; applying it to node degree and the pooled estimator are own |
| Degree-matched AUROC (each link paired with a non-link of similar endpoint degrees) | {sl(*BEARK, *SMGK[:3])} | Closest: {L_BGB} and {L_CAP} (degree-aware negatives) | Own: the published versions match the degree distribution, not each pair |
| Caliper pair win rate (share of matched pairs in which the link outscores its non-link) | {sl('retrain', 'retrain_boot', 'chipcov')} | none | Own |
| AUROC on all measured pairs, non-output pairs scored 0; AUROC per TF (mean over TFs) | {sl(*BEARK, 'linger_more')} | none (variant of BEAR-GRN's AUROC on one fixed pair set) | Own |
| Covariate choice: in-degree over the training TFs' labels; knockout-label and ChIP-label versions | {sl(*BEARK, 'chipcov')} | none | Own |
| AUROC on pairs with one or two unseen TFs (held-out-TF split) | {sl('ladder_tf')} | Pair classes C2 and C3 of {L_PM} | Published idea; the split is own |
| TF-specificity checks: own TF's row vs another TF's row, mean row, TF-agnostic ATAC ranker | {sl('pbmc_spec')} | none | Own |
| Paired TF-level bootstrap of differences | {sl('retrain_boot')} | standard percentile bootstrap, resampling TFs | Standard method, own application |

- Screenshots of the defining passages and of the tables or figures where each published metric is used: slides 2a-2e.
- No paper was found that applies a caliper on node degree to link-prediction negatives; the claim is the transfer of
  standard matching methods to a covariate (degree) that recent work shows confounds the evaluation.
- Full survey (33 sources, verification log): `docs/reference/lit_survey/degree_controlled_evaluation.md`."""

    SUBS = {"sources": [
        (f"{N['sources']}a", f"""Sources: degree-corrected and degree-matched negatives

Degree-corrected test, definition ({L_AIY}, arXiv version p. 5):

![Aiyappa et al., definition of the degree-corrected benchmark]({FIG}/aiyappa_degree_corrected.png)

Where it is used: method ranks change between the original and the degree-corrected benchmark (p. 6, Fig. 2):

![Aiyappa et al., Fig. 2]({FIG}/aiyappa_fig2.png)

Degree-matched negatives, definition ({L_BGB}, p. 3) and use (p. 6, Table 3):

![BioGraphBench-PPI, degree-matched contract]({FIG}/biographbench_degree_matched.png)

![BioGraphBench-PPI, Table 3]({FIG}/biographbench_table3.png)

Degree-aware evaluation negatives ({L_CAP}; quoted from the full text, the PDF could not be downloaded):

- "we randomly sample two edges e1=(s1,d1), e2=(s2,d2) from U{{1,|E|}}, and build a new negative edge by connecting the
  source node of e1 and the destination node of e2"
- "a different sampling mechanism that assigns a number of negative edges to each node proportional to its node degree
  ... (DANS)\""""),
        (f"{N['sources']}b", f"""Sources: caliper matching and the covariate-adjusted AUROC

Caliper, definition ({L_STU}, arXiv version p. 8):

![Stuart 2010, caliper]({FIG}/stuart_caliper.png)

Caliper width ({L_AUS}; quoted from the full text, the PDF could not be downloaded):

- "pairs of treated and untreated subjects are formed whose propensity scores differ by at most a pre-specified amount
  (the caliper width)"
- "we recommend that researchers match on the logit of the propensity score using calipers of width equal to 0.2 of the
  standard deviation of the logit of the propensity score"

Matched case-control ROC and covariate-adjusted AUC ({L_PFS}; quoted from the full text):

- "For each case with disease one ascertains for the study a set of controls with the same covariate values as the
  case. This practice is called matching."
- "Matching eliminates the potential for covariates to make the diagnostic test appear more accurate than it is."
- "the [A]AUC is a weighted average of the X-category specific AUCs"

Covariate-adjusted ROC ({L_JP09}; quoted from the abstract): "we propose the covariate-adjusted receiver operating
characteristic curve, a measure of covariate-adjusted classification accuracy."

- These are statistics papers on diagnostic tests and causal inference; they have no link-prediction result tables.
  {L_RR} and {L_JP08} are cited for the method only (no screenshot)."""),
        (f"{N['sources']}c", f"""Sources: BEAR-GRN's own metric

Edges kept for scoring ({L_BEAR}, Methods, p. 17):

![BEAR-GRN, edge filter]({FIG}/bear_filter.png)

AUROC with equal positives and negatives (p. 17):

![BEAR-GRN, AUROC]({FIG}/bear_auroc.png)

Where it is used: AUROC per method and dataset, ChIP-seq and knockout ground truth (p. 4, Fig. 2c-d):

![BEAR-GRN, Fig. 2c-d]({FIG}/bear_fig2cd.png)"""),
        (f"{N['sources']}d", f"""Sources: scMultiomeGRN's metrics and split

Ground-truth graph ({L_SMG}, p. 3) and the tenfold split (p. 4):

![scMultiomeGRN, ground truth]({FIG}/scmgrn_groundtruth.png)

![scMultiomeGRN, split]({FIG}/scmgrn_split_b.png)

Metrics (p. 5):

![scMultiomeGRN, metrics]({FIG}/scmgrn_metrics.png)

Where they are used: comparison with baselines on lung (p. 7, Fig. 2B) and the ATAC-only / scRNA-only ablation
(p. 8, Fig. 3A-B):

![scMultiomeGRN, Fig. 2B]({FIG}/scmgrn_fig2b.png)

![scMultiomeGRN, Fig. 3A-B]({FIG}/scmgrn_fig3ab.png)"""),
        (f"{N['sources']}e", f"""Sources: LINGER's PBMC10k metrics

AUPR ratio, definition ({L_LIN}, Methods, p. 14):

![LINGER, AUPR ratio]({FIG}/linger_auprratio.png)

Where it is used: STAT1 ChIP-seq ROC and PR curves and AUC over the Cistrome datasets (p. 6, Fig. 4a-c):

![LINGER, Fig. 4a-c]({FIG}/linger_fig4.png)"""),
    ]}

    S["bear_chip"] = f"""BEAR-GRN under degree control: ChIP-seq ground truth (item 2)

- Covariate = target in-degree among the training TFs of the fold that holds the scored TF out (never the scored TF's
  own labels). Every method is scored on identical pairs; non-output pairs score 0.
- Degree-matched and caliper-matched pair each link (t, g) with a non-link (t, g') of the same TF, so the TF's own
  number of targets cannot help either. Covariate-adjusted = AUROC within (TF, in-degree group) cells, weighted by
  links. Degree-corrected = non-links drawn with the links' endpoint-degree distributions (Aiyappa et al.).
- The in-degree baseline is the covariate, so it scores about 0.5 on the caliper-matched and covariate-adjusted tests.
- The in-degree counts all label files of the training TFs (ChIP and knockout). For the ChIP ground truth that is
  too weak a control on the datasets with knockout labels (slide {N['chipcov']}).

{btable('ChIP', RELEASED + BASE + MEVD)}"""

    S["bear_ko"] = f"""BEAR-GRN under degree control: knockout ground truth (item 2)

- Same tests and covariate as slide {N['bear_chip']}; 5 datasets have knockout ground truth.
- With the knockout-label covariate MeVD-GRN falls to chance (slide {N['simple_ko_only']}).

{btable('KO', RELEASED + BASE + MEVD)}"""

    S["atac_bear"] = f"""How much ATAC adds on BEAR-GRN: MeVD-GRN (item 3)

- MeVD-GRN uses ATAC in four places: the ATAC features, promoter openness, the peak-derived motif features and the
  accessibility filter of the TF-candidate graph. "Removed" cuts all four; "shuffled" gives every gene another gene's
  ATAC values (same distribution, broken gene mapping). All three rows: the same seeds 42-44 on all 9 datasets.

MeVD-GRN, ChIP-seq ground truth:

{btable('ChIP', ATAC_BEAR)}

MeVD-GRN, knockout ground truth:

{btable('KO', ATAC_BEAR)}"""

    S["linger_setup"] = f"""LINGER re-run under the ATAC conditions: setup and caliper-matched AUROC (item 3)

- LINGER (LingerGRN 1.110) re-run on BEAR-GRN's own input matrices with LINGER's bulk reference: full data, ATAC
  peaks shuffled (each peak takes another peak's cell profile: genomic location broken, cell structure kept) and ATAC
  fully randomised (every value permuted across peaks and cells: no ATAC information left).
- Datasets: {', '.join(lds)} ({len(lr)} runs); LINGER's bulk reference is human only. Two input fixes: K562 peaks are
  already named chr:start-end and include unplaced hg38 contigs (KI270xxx, dropped; LINGER's reference covers only
  standard chromosomes), and iPS hit a LINGER bug (a loop variable left unset for chromosomes with fewer than 50 genes;
  patched in a private copy, results unchanged elsewhere).
- Pseudo-labels: LINGER builds floor(sqrt(N)) + 1 metacells per cell label and its training needs >= 50. iPS: a fixed
  random 2,500 of its 5,711 cells give 51 metacells from one population, so LINGER runs there as published. Macrophage
  and K562 are one population of 411-528 cells (21-23 metacells), so their cells are split by k-means on RNA PCA (no
  labels used) into 60-62 metacells. The LINGER paper builds metacells per annotated cell type and reports no
  significant change with SEACells metacells (Yuan & Duren, Nat Biotechnol 2025).
- Seeds: LINGER fixes its training seed at 42. Seed s > 0 changes the k-means split, the metacell draw, the ATAC
  permutation and LINGER's training seed (42 + s).

Caliper-matched AUROC, ChIP-seq ground truth:

{linger_table('AUROC_caliper')}"""

    S["linger_more"] = f"""LINGER re-run under the ATAC conditions: AUROC and covariate-adjusted AUROC (item 3)

- Same runs as slide {N['linger_setup']}. Without hub control, and within in-degree groups, the three ATAC conditions
  stay within run-to-run noise.

AUROC (no hub control), ChIP-seq ground truth:

{linger_table('AUROC_inspace')}

Covariate-adjusted AUROC, ChIP-seq ground truth:

{linger_table('AUROC_adjusted')}"""

    S["linger_bearmetric"] = f"""LINGER re-run on BEAR-GRN's own metric, next to the paper's numbers (item 3)

- BEAR-GRN's own metric: AUROC over the edges a method outputs that fall in the ground-truth universe; no hub control.
  ChIP-seq ground truth. Our metric port reproduces the paper's released-network numbers to within 0.005.
- The paper has no ATAC-only shuffle: its "ATAC-gene shuffle" permutes both the expression rows and the ATAC data (a
  near-null baseline), and those runs are scored on about 10% as many edges. Its ATAC-only test is cross-cell-type
  substitution (ATAC from another cell type), where only LINGER is sensitive.

{bear_metric_table()}

- The differences between the conditions go both ways (full ahead on Macrophage_S2, behind on K562), within
  run-to-run noise (compare the two Macrophage_S1 seeds)."""

    S["atac_smg"] = f"""How much ATAC adds on the scMultiomeGRN benchmark (item 3)

- The ground-truth network of this benchmark is itself built from the ATAC peaks (motif in an open promoter), so ATAC
  could only look more useful here than it is; BEAR-GRN (slides {N['atac_bear']}-{N['linger_bearmetric']}) is the clean test.

{d14.table(d14.OFF, SMG_ATAC, d14.OFF_COLS, d14.OFF_HEAD)}"""

    S["smg_atac"] = f"""Does scMultiomeGRN use ATAC? Its ablations, and how its graph is built (item 3)

- How the benchmark is built (scMultiomeGRN paper, "Construction of initial adjacency matrix" and "Dataset split";
  same in the official code): the ground-truth TF-TF network comes from scATAC-seq and motifs only. Peaks open in at
  least 10% of cells are scanned with FIMO (p <= 1e-6); TF A is linked to TF B if a binding site of B lies in A's
  promoter (TSS +- 2 kb). Its positive links are split tenfold: 9 tenths form the graph the model receives as input
  (the "known-links graph"), the remaining tenth is the test set.
- So the input graph is ATAC-derived, but it enters the model as labels (90% of the answer key), not as ATAC data.
  The ATAC data the model reads is the MAESTRO accessibility of each TF in each cell (node features).

Official split, 12 cell types x 10 folds:

{d14.table(d14.OFF, [(d14.SMG, 'scMultiomeGRN, full model (ATAC + RNA)'),
                     ('official_scmultiomegrn_scrna_only', 'RNA only (ATAC removed)'),
                     ('official_scmultiomegrn_atac_shuffle', 'ATAC shuffled across TFs'),
                     ('official_scmultiomegrn_atac_only', 'ATAC only (RNA removed)'),
                     ('official_scmultiomegrn_no_edge', 'Without the pair histograms'),
                     ('official_scmultiomegrn_no_prior', 'Without the known-links graph'),
                     ('official_scmultiomegrn_string_prior', 'STRING network instead of the known links'),
                     ('ladder_beta', 'Beta-model on the training links (no cell data)'),
                     ('lr_degree_only', 'Logistic regression on the two link counts (no cell data)'),
                     ('heur_degree_product', 'Degree product of the training links (no fit, no cell data)'),
                     ('unsup_maestro_pearson_abs', 'Correlation of MAESTRO accessibility (no labels, no graph)'),
                     ('lr_maestro', 'Logistic regression on MAESTRO accessibility only (no graph)')],
                d14.OFF_COLS, d14.OFF_HEAD)}

Per dataset:

{smg_ds_table()}

- **Neither modality matters:** ATAC removed {d14.f3(d14.v(d14.OFF, 'official_scmultiomegrn_scrna_only', 'test_aupr'))}
  (p = {d14.pval(d14.OFF, 'official_scmultiomegrn_scrna_only', 'test_aupr')}), ATAC shuffled
  {d14.f3(d14.v(d14.OFF, 'official_scmultiomegrn_atac_shuffle', 'test_aupr'))}
  (p = {d14.pval(d14.OFF, 'official_scmultiomegrn_atac_shuffle', 'test_aupr')}), RNA removed
  {d14.f3(d14.v(d14.OFF, 'official_scmultiomegrn_atac_only', 'test_aupr'))}
  (p = {d14.pval(d14.OFF, 'official_scmultiomegrn_atac_only', 'test_aupr')}), against
  {d14.f3(d14.v(d14.OFF, d14.SMG, 'test_aupr'))} for the full model.
- **Only the known-links graph matters:** without it AUPR falls to
  {d14.f3(d14.v(d14.OFF, 'official_scmultiomegrn_no_prior', 'test_aupr'))} (blood {f3(smg_ds('hema', 'official_scmultiomegrn_no_prior'))}).
  Rules that only count the training links score as high or higher with no cell data
  ({d14.f3(d14.v(d14.OFF, 'heur_degree_product', 'test_aupr'))}-{d14.f3(d14.v(d14.OFF, 'ladder_beta', 'test_aupr'))}). The
  {d14.f3(d14.v(d14.OFF, 'official_scmultiomegrn_atac_only', 'test_aupr'))} with ATAC only is what the training graph gives on
  its own, not evidence that ATAC is used.
- **Under hub control every variant is near chance** (caliper-matched AUROC
  {d14.f3(d14.v(d14.OFF, 'official_scmultiomegrn_string_prior', 'test_degcaliper_auroc'))}-{d14.f3(d14.v(d14.OFF, d14.SMG, 'test_degcaliper_auroc'))}):
  what carries over from the 9 training tenths to the test tenth is which TFs have many links (open, motif-rich
  promoters), not which pairs are linked.
- **Lung has no real RNA:** its "scRNA" matrix is gene-body accessibility from the same sci-ATAC experiment (GEO
  GSE149683), so on 9 of 12 cell types "RNA only" is not ATAC-free. Blood (real scRNA, separate experiment) is the
  clean test: RNA only equals the full model there.
- **The paper's Fig. 3A is not reproduced:** it reports (lymphoid, AUROC / AUPR) ATAC only 0.79 / 0.66, scRNA only
  0.38 / 0.44, fused 0.93 / 0.86. Our switch turns off one modality in the official code and keeps the rest of the
  model; the paper's single-modality runs are separate model variants, not re-run here.
- **Conclusion:** the benchmark's labels come from ATAC, but scMultiomeGRN does not use the ATAC data; its score comes
  from the ATAC-derived answer key it is given as the training graph. A model that used the ATAC data fully could
  re-derive the ground truth with the same motif scan (AUPR 1.0 by construction)."""

    S["simple_chip"] = f"""Simple and Gaussian models on BEAR-GRN, ChIP (item 4)

- Same TF-held-out folds as MeVD-GRN (seed 42), so no label of a scored TF is used. 20 interpretable features per
  (TF, gene) pair: target in-degree among training TFs (left out for the pair's own link), Pearson correlation,
  GRNBoost2 importance, RNA statistics of TF and gene, the gene's ATAC and promoter-openness summaries, 3 motif scores,
  Geneformer cosine. Training negatives are non-links of the same TF, so the models rank genes within a TF.
- Their scores are not calibrated across held-out TFs, so the per-TF and matched columns are the fair comparison.

{btable('ChIP', [('baseline_indegree', 'In-degree'), (M, 'MeVD-GRN')] + SIMPLE)}"""

    S["simple_ko"] = f"""Simple and Gaussian models on BEAR-GRN, knockout ground truth (item 4)

- Training labels as for MeVD-GRN: binding (ChIP-derived) and knockout labels pooled. Binding labels dominate, and
  the models then rank knockout targets below chance within a TF. Slide {N['simple_ko_only']} trains the same models on
  the knockout labels only.

{btable('KO', [('baseline_indegree', 'In-degree'), ('baseline_pearson', 'Pearson'), (M, 'MeVD-GRN')] + SIMPLE)}"""

    S["simple_ko_only"] = f"""Knockout labels only, and the knockout-label covariate (item 4)

- Same models trained on the knockout labels only (6 datasets with knockout labels; same folds).

{btable('KO', [(M, 'MeVD-GRN'), ('simple_deg_all_perturbation', 'In-degree rule, knockout labels only (no fit)')] + SIMPLE_KO)}

- The matched tests above control the in-degree counted over all label files. Trained on knockout labels only, the
  models pick up "genes that many knockouts affect", a hub of the knockout network that this covariate does not
  control; the in-degree rule on knockout labels alone measures how much of the gain that is.

Same knockout ground truth, matched tests re-drawn with the covariate = target in-degree over the knockout labels
of the training TFs (5 datasets):

{btable('KO', [('simple_deg_all_perturbation', 'In-degree rule, knockout labels only (= covariate)'),
               ('baseline_indegree', 'In-degree, all labels'), ('baseline_pearson', 'Pearson'),
               (M, 'MeVD-GRN'),
               ('simple_lr_data', 'Logistic regression, cell data only, all labels'),
               ('simple_lda_data', 'LDA, cell data only, all labels')] + SIMPLE_KO, D=BK)}

- With this covariate MeVD-GRN is at chance ({f3(bget('KO', M, 'AUROC_caliper', BK))} caliper-matched); knockout-trained
  cell-data LDA keeps {f3(bget('KO', 'simple_lda_data_perturbation', 'AUROC_caliper', BK))}."""

    S["retrain"] = f"""MeVD-GRN retrained with same-TF negatives and a within-TF ranking loss: ChIP

- Same-TF negatives (only the training negatives change). Headline MeVD-GRN: a negative's TF is drawn by out-degree
  and its target by in-degree, independently, so a TF's negatives match its links only on average and targets follow
  the in-degree. Same-TF: every TF gets non-links in proportion to its links, targets drawn uniformly among its
  non-links (the rule of the simple models on slides {N['simple_chip']}-{N['simple_ko']}). On dense datasets a hub TF has
  few non-links and gets all of them.
- Within-TF ranking loss (on top of same-TF negatives): each training link (t, g) is paired with 2 non-links (t, g')
  of the same TF from the training pool; loss = softplus(-(s(t, g) - s(t, g'))), i.e. the model is trained on the
  ranking the caliper test scores (a link above its own TF's non-links), instead of on absolute link probability.
  Validation and early stopping unchanged.
- Same 9 datasets, TF-held-out folds, model and seeds 42-44 as the headline rows shown.
- Result (caliper pair win rate, difference [95% CI], p; slide {N['retrain_boot']}): same-TF negatives
  {bdiff('ChIP', ST, H0)}; the ranking loss adds {bdiff('ChIP', BP, ST)}. With both, MeVD-GRN is ahead of the
  logistic regression on the pair win rate (LR minus MeVD-GRN {bdiff('ChIP', 'simple_lr_data', BP)}) and level on the
  covariate-adjusted AUROC ({f3(bget('ChIP', BP, 'AUROC_adjusted'))} vs {f3(bget('ChIP', 'simple_lr_data', 'AUROC_adjusted'))};
  {bdiff('ChIP', 'simple_lr_data', BP, 'adjusted_auroc')}). On the caliper-matched AUROC the logistic regression stays
  ahead ({f3(bget('ChIP', 'simple_lr_data', 'AUROC_caliper'))} vs {f3(bget('ChIP', BP, 'AUROC_caliper'))}): that AUROC pools
  all matched pairs, so it also compares a link of one TF with a non-link of another TF, which the ranking loss never
  trains.

ChIP-seq ground truth:

{btable('ChIP', NEG)}"""

    S["retrain_ko"] = f"""MeVD-GRN retrained: knockout ground truth

- Same-TF negatives cost {bdiff('KO', ST, H0)}; the ranking loss adds {bdiff('KO', BP, ST)} (not significant).
- With the knockout-label covariate every version stays at chance ({f3(bget('KO', H, 'AUROC_caliper', BK))} /
  {f3(bget('KO', ST, 'AUROC_caliper', BK))} / {f3(bget('KO', BP, 'AUROC_caliper', BK))} caliper-matched).

Knockout ground truth:

{btable('KO', NEG)}

Knockout ground truth, covariate = target in-degree over the knockout labels of the training TFs (5 datasets):

{btable('KO', [NEG[1], NEG[2], NEG[3], ('simple_lda_data', 'LDA, cell data only, all labels'), ('simple_lda_data_perturbation', 'LDA, cell data only, knockout labels only')], D=BK)}"""

    S["retrain_boot"] = f"""MeVD-GRN retrained: paired TF-bootstrap differences

- TFs resampled within each dataset (2,000 resamples, the same resamples for every method, so differences are
  paired); seeds averaged inside each TF first. Every MeVD-GRN version and the simple models on seeds 42-44.
- Caveat on the pair win rate: the +-0.1 caliper leaves a small degree difference inside each pair, and in-degree
  alone scores {bci('ChIP', 'baseline_indegree')} on it, level with MeVD-GRN
  ({bdiff('ChIP', BP, 'baseline_indegree')}). The covariate-adjusted AUROC compares links and non-links inside one
  TF x in-degree cell, where in-degree carries nothing ({f3(bget('ChIP', 'baseline_indegree', 'AUROC_adjusted'))});
  there MeVD-GRN leads in-degree by {bdiff('ChIP', BP, 'baseline_indegree', 'adjusted_auroc')}.

ChIP-seq:

{boot_table('ChIP', [(ST, H0, 'Same-TF negatives', 'Headline'), (BP, ST, '+ ranking loss', 'Same-TF negatives'), (BP, H0, '+ ranking loss', 'Headline'), ('simple_lr_data', BP, 'Logistic regression', '+ ranking loss'), (BP, 'baseline_indegree', '+ ranking loss', 'In-degree'), (BP, 'LINGER', '+ ranking loss', 'LINGER (released)')])}

Knockout:

{boot_table('KO', [(ST, H0, 'Same-TF negatives', 'Headline'), (BP, ST, '+ ranking loss', 'Same-TF negatives'), (BP, 'baseline_indegree', '+ ranking loss', 'In-degree'), (H0, 'baseline_indegree', 'Headline', 'In-degree')])}"""

    S["ladder_off"] = f"""Parameter ladder on the scMultiomeGRN benchmark: official split (item 4)

- Network models fitted on the training links only: the beta-model (one parameter per TF; Chatterjee, Diaconis & Sly
  2011), the latent-space model (Hoff, Raftery & Handcock 2002) and its degree-corrected form (Krivitsky et al. 2009).
  Gaussian classifiers use MAESTRO and GRNBoost2 pair features only (32 numbers, no training-graph input).

{d14.table(d14.OFF, [(d14.MEVD, 'MeVD-GRN')] + LADDER, d14.OFF_COLS, d14.OFF_HEAD)}

- The beta-model (one parameter per TF) matches MeVD-GRN ({o('ladder_beta', 'test_aupr')} vs
  {o(d14.MEVD, 'test_aupr')} AUPR); a 4-dimensional latent-space model gives the best caliper-matched AUROC."""

    S["ladder_tf"] = f"""Parameter ladder on the scMultiomeGRN benchmark: held-out-TF split (item 4)

- Same models; the test TFs never appear in training.

{d14.table(d14.TF, [(d14.MEVD_TF, 'MeVD-GRN')] + LADDER, d14.TF_COLS, d14.TF_HEAD)}

- On pairs with one unseen TF every network model scores {t('ladder_lsm2', 'test_c2_auroc')}-{t('ladder_beta', 'test_c2_auroc')}
  vs MeVD-GRN {t(d14.MEVD_TF, 'test_c2_auroc')}; under the caliper every model is near chance."""

    S["labelfree"] = f"""Label-free, non-GNN models on BEAR-GRN (item 5)

- No labels at all, one model per dataset scores every TF, as the released BEAR-GRN methods do.

ChIP-seq ground truth:

{btable('ChIP', LABELFREE)}

Knockout ground truth:

{btable('KO', LABELFREE)}"""

    S["pbmc"] = f"""MeVD-GRN and LINGER on PBMC10k, LINGER's own benchmark

- Data: 10x PBMC10k Multiome, 9,543 labelled cells; classical monocytes, naive CD4 T, naive B and myeloid DC.
- Ground truth and metric: LINGER's code (`Benchmk.bm_trans`). For each of 19 Cistrome ChIP-seq datasets, the
  AUROC and AUPR ratio of the ChIP TF's row in the cell type's network; positives = the top-1000 genes by ChIP
  regulatory potential. LINGER's published numbers (Table S7) score only its own target genes.
- MeVD-GRN: trained on CollecTRI labels with every evaluation TF removed as a regulator. `tf` holds out TFs
  (headline); `target_all` holds out target genes, and its training negatives also cover never-labelled genes.
- LINGER (LingerGRN 1.110) re-run on Ada on the same cells, peaks and genes (29 Nov; same loop-variable patch as on
  BEAR-GRN). It outputs 14,862 target genes x 451 TFs per cell type; these genes are "LINGER's target genes" below. In
  "all expressed genes" (25,477), genes outside LINGER's set get its lowest score.

Mean over the 19 datasets:

{pbmc_table()}

- **Reproduction:** {f3(pm(PBMC_LINGER, 'linger_tg', 'own'))} / {pm(PBMC_LINGER, 'linger_tg', 'own_auprr'):.3f} vs the published
  0.714 / 2.253; per dataset r = 0.66 over the 19 datasets (one run, no seed control).
- **Like-for-like, LINGER is ahead of MeVD-GRN in both gene sets:** by
  {pm(PBMC_LINGER, 'linger_tg', 'own') - pm(PBMC_TA, 'linger_tg', 'own'):+.3f} AUROC on LINGER's target genes and by
  {pm(PBMC_LINGER, 'expressed', 'own') - 0.7343:+.3f} over the 5-seed MeVD-GRN on all expressed genes. The October
  comparison (MeVD-GRN 0.734 vs LINGER 0.714) used different gene sets and is withdrawn.
- The 5-seed MeVD-GRN score matrices of October are no longer on /share1, so its LINGER-gene-set number needs
  retraining; seed 42 is 0.044 below the 5-seed mean on all expressed genes, far less than the
  {pm(PBMC_LINGER, 'linger_tg', 'own') - pm(PBMC_TA, 'linger_tg', 'own'):.2f} gap.
- **Neither method beats the target's ATAC gene activity**, a ranker that gives every TF the same row
  ({f3(pm(PBMC_LINGER, 'linger_tg', 'atac'))} on LINGER's target genes); it beats the LINGER re-run on 13 of 19 datasets."""

    S["pbmc_spec"] = f"""PBMC10k: is the signal TF-specific?

- Same 19 datasets. "Another TF's row" = mean AUROC of the other evaluation TFs' rows against this dataset's ChIP
  labels; "own row minus mean row" = AUROC of the z-scored residual; ATAC strata = 20 quantile groups of the target's
  ATAC activity.

{pbmc_spec_table()}

- **Both methods' rows are TF-agnostic:** another TF's row scores a dataset almost as well as the TF's own row
  (LINGER {f3(pm(PBMC_LINGER, 'linger_tg', 'own'))} vs {f3(pm(PBMC_LINGER, 'linger_tg', 'swap'))}), and the TF-specific
  residual is near or below chance. LINGER's lead over MeVD-GRN comes from its shared per-gene ranking, not from TF
  specificity.
- **Consequence:** the PBMC Cistrome AUROC ranks per-gene priors (accessibility, expression), not regulation; it
  cannot carry a MeVD-GRN claim. If reported, then with the ATAC ranker and the own-vs-another-TF control next to it."""

    S["chipcov"] = f"""Check of the ChIP matched tests: covariate counted over ChIP labels only (K562)

- {old_scope.capitalize()} use one covariate for every ground truth: target in-degree over all label files of the
  training TFs (ChIP and knockout). For KO this was already shown to be too weak and replaced by the knockout-label
  in-degree (slides {N['simple_ko_only']} and {N['retrain_ko']}). The same check for ChIP was run on K562 (seed-42 folds,
  all ChIP-scored TFs).
- Same matched tests and pairs as before; only the covariate changes to the in-degree over the training TFs' ChIP
  labels. The two covariates differ only on the 6 datasets that have knockout labels.

{chipcov_table(old_scope)}

- **The covariate of {old_scope} does not control ChIP hubness on K562:** the ChIP-label in-degree scores
  {K562_CHIPCOV[0][1][0]:.3f} caliper-matched and {K562_CHIPCOV[0][1][2]:.3f} covariate-adjusted under it, above every method.
- **With the ChIP-label covariate,** MeVD-GRN (ranking loss) falls from {K562_CHIPCOV[2][1][0]:.3f} to
  {K562_CHIPCOV[2][2][0]:.3f} caliper-matched and from {K562_CHIPCOV[2][1][2]:.3f} to {K562_CHIPCOV[2][2][2]:.3f}
  covariate-adjusted; the logistic regression falls to {K562_CHIPCOV[3][2][0]:.3f} / {K562_CHIPCOV[3][2][2]:.3f}. Both stay
  above the covariate itself ({K562_CHIPCOV[0][2][0]:.3f} / {K562_CHIPCOV[0][2][2]:.3f}), so a smaller TF-specific signal
  remains.
- The caliper pair win rate still favours in-degree ({K562_CHIPCOV[0][2][1]:.3f} vs MeVD-GRN {K562_CHIPCOV[2][2][1]:.3f}): the
  +-0.1 caliper leaves a degree difference inside each pair (slide {N['retrain_boot']}). The covariate-adjusted AUROC is
  the statistic to use.
- One dataset, one seed. Pending: re-score every method on all 9 datasets with the ChIP-label covariate, as done
  for KO; until then the ChIP matched numbers of {old_scope} are upper bounds."""

    rel_c = best_of("ChIP", RELEASED, "AUROC_caliper")
    for i, (ttl, sub, _) in enumerate(PARTS, 1):
        S[f"part{i}"] = f"""Part {i}: {ttl}

{sub}."""

    S["concl1"] = f"""Conclusions, Part 1: metric sources

- **Published, used as defined:** the AUROC / AUPR of scMultiomeGRN, BEAR-GRN's own AUROC, LINGER's AUPR ratio, and
  degree-corrected negatives (Aiyappa et al., ICML 2025).
- **Published method, own settings:** the covariate-adjusted AUROC (Janes & Pepe 2009) and caliper matching
  (Rosenbaum & Rubin 1985; Austin 2011). In-degree as the covariate, the 0.1 caliper width on log-degree, the in-degree
  groups and the pooled caliper AUROC are own choices.
- **Own:** the pair-level degree-matched AUROC, the caliper pair win rate, the AUROC over all measured pairs and per
  TF, and the PBMC10k TF-specificity controls."""

    S["concl2"] = f"""Conclusions, Part 2: hub control on BEAR-GRN

- **ChIP:** no released method exceeds {f3(rel_c[0])} caliper-matched AUROC ({rel_c[1]}). MeVD-GRN reaches
  {f3(bget('ChIP', M, 'AUROC_caliper'))} caliper-matched and {f3(bget('ChIP', M, 'AUROC_adjusted'))} covariate-adjusted,
  level with the in-degree rule ({f3(bget('ChIP', 'baseline_indegree', 'AUROC_caliper'))},
  {f3(bget('ChIP', 'baseline_indegree', 'AUROC_adjusted'))}).
- **KO:** MeVD-GRN leads caliper-matched ({f3(bget('KO', M, 'AUROC_caliper'))}), but the in-degree over knockout labels
  alone scores {f3(bget('KO', 'simple_deg_all_perturbation', 'AUROC_caliper'))}; with it as the covariate MeVD-GRN falls to
  {f3(bget('KO', M, 'AUROC_caliper', BK))} (slide {N['simple_ko_only']}).
- **Covariate source:** on K562 the ChIP-label in-degree scores {K562_CHIPCOV[0][1][0]:.3f} caliper-matched under the
  all-label covariate; with the ChIP-label covariate retrained MeVD-GRN keeps {K562_CHIPCOV[2][2][2]:.3f}
  covariate-adjusted (in-degree {K562_CHIPCOV[0][2][2]:.3f}).
- **Consequence:** the covariate must count the ground truth's own label source; the ChIP matched numbers of
  {old_scope} are upper bounds until re-scored on all 9 datasets."""

    S["concl3"] = f"""Conclusions, Part 3: ATAC on BEAR-GRN

- **MeVD-GRN:** no gain from ATAC. ChIP caliper-matched {f3(bget('ChIP', H, 'AUROC_caliper'))} full,
  {f3(bget('ChIP', M + '_atacnone', 'AUROC_caliper'))} removed, {f3(bget('ChIP', M + '_atacshuffle', 'AUROC_caliper'))}
  shuffled (caliper pair win rate, full minus removed {bdiff('ChIP', M, M + '_atacnone')}).
- **LINGER re-run:** caliper-matched {f3(lmean('linger_rerun_full', 'AUROC_caliper'))} /
  {f3(lmean('linger_rerun_peakshuffle', 'AUROC_caliper'))} / {f3(lmean('linger_rerun_random', 'AUROC_caliper'))} (full /
  peaks shuffled / fully randomised, mean of {len(lr)} runs): no loss without ATAC under hub control.
- **BEAR-GRN's own metric:** without hub control the differences go both ways (full ahead on Macrophage_S2, behind
  on K562), within run-to-run noise.
- **The paper's shuffle:** its "ATAC-gene shuffle" permutes RNA and ATAC together, so it does not test ATAC alone."""

    S["concl4"] = f"""Conclusions, Part 4: the scMultiomeGRN benchmark

- **Ground truth:** built from ATAC peaks and motifs; 90% of the answer key is the model's own input graph.
- **ATAC:** removing or shuffling it leaves MeVD-GRN at {o(d14.MEVD, 'test_aupr')} AUPR; scMultiomeGRN is unchanged with
  its ATAC shuffled ({o(d14.SMG, 'test_aupr')} vs {o('official_scmultiomegrn_atac_shuffle', 'test_aupr')}).
- **The graph is the signal:** link-count rules with no cell data match the deep models on AUPR; under hub control
  every scMultiomeGRN variant is near chance.
- **Parameter ladder:** the beta-model (one parameter per TF) matches MeVD-GRN ({o('ladder_beta', 'test_aupr')} vs
  {o(d14.MEVD, 'test_aupr')} AUPR); a 4-dimensional latent-space model has the best caliper-matched AUROC
  ({o('ladder_lsm4', 'test_degcaliper_auroc')} vs {o(d14.MEVD, 'test_degcaliper_auroc')}).
- **Unseen TFs:** on pairs with one unseen TF every network model scores {t('ladder_lsm2', 'test_c2_auroc')}-{t('ladder_beta', 'test_c2_auroc')}
  vs MeVD-GRN {t(d14.MEVD_TF, 'test_c2_auroc')}; under the caliper every model is near chance."""

    S["concl5"] = f"""Conclusions, Part 5: simple models

- **ChIP:** logistic regression on 19 cell-data features (20 parameters) reaches
  {f3(bget('ChIP', 'simple_lr_data', 'AUROC_caliper'))} caliper-matched and
  {f3(bget('ChIP', 'simple_lr_data', 'AUROC_adjusted'))} covariate-adjusted, above MeVD-GRN
  ({f3(bget('ChIP', M, 'AUROC_caliper'))} / {f3(bget('ChIP', M, 'AUROC_adjusted'))}).
- **KO, knockout-label covariate:** knockout-trained cell-data LDA keeps
  {f3(bget('KO', 'simple_lda_data_perturbation', 'AUROC_caliper', BK))} caliper-matched, the largest signal left beyond
  hubness (Pearson {f3(bget('KO', 'baseline_pearson', 'AUROC_caliper', BK))}); MeVD-GRN is at chance
  ({f3(bget('KO', M, 'AUROC_caliper', BK))}).
- **Label-free:** DeepSEM, RegDiffusion and the ridge Gaussian graphical model score
  {f3(bget('ChIP', 'lf_ggm_ridge', 'AUROC_caliper'))}-{f3(bget('ChIP', 'lf_deepsem', 'AUROC_caliper'))} caliper-matched on ChIP,
  the level of the released BEAR-GRN methods."""

    S["concl6"] = f"""Conclusions, Part 6: MeVD-GRN retrained

- **ChIP:** same-TF negatives raise caliper-matched AUROC from {f3(bget('ChIP', H, 'AUROC_caliper'))} to
  {f3(bget('ChIP', ST, 'AUROC_caliper'))}; the within-TF ranking loss raises it to {f3(bget('ChIP', BP, 'AUROC_caliper'))}
  and the covariate-adjusted AUROC to {f3(bget('ChIP', BP, 'AUROC_adjusted'))}.
- **Against the logistic regression:** ahead on the caliper pair win rate (LR minus MeVD-GRN
  {bdiff('ChIP', 'simple_lr_data', BP)}), level on the covariate-adjusted AUROC, behind on the pooled caliper AUROC.
- **Against in-degree:** level on the caliper pair win rate; ahead on the covariate-adjusted AUROC by
  {bdiff('ChIP', BP, 'baseline_indegree', 'adjusted_auroc')}.
- **KO:** same-TF negatives cost {bdiff('KO', ST, H0)}; every version stays at chance with the knockout-label
  covariate."""

    S["concl7"] = f"""Conclusions, Part 7: PBMC10k

- **Reproduction:** LINGER re-run {f3(pm(PBMC_LINGER, 'linger_tg', 'own'))} /
  {pm(PBMC_LINGER, 'linger_tg', 'own_auprr'):.3f} vs the published 0.714 / 2.253 (AUROC / AUPR ratio).
- **Like-for-like:** LINGER leads MeVD-GRN by
  {pm(PBMC_LINGER, 'linger_tg', 'own') - pm(PBMC_TA, 'linger_tg', 'own'):+.3f} AUROC on its target genes; the October claim
  compared different gene sets and is withdrawn.
- **ATAC ranker:** the target's ATAC gene activity alone ({f3(pm(PBMC_LINGER, 'linger_tg', 'atac'))}) beats both, and beats
  LINGER on 13 of 19 datasets.
- **TF-specificity:** another TF's row scores almost as well as the TF's own (LINGER
  {f3(pm(PBMC_LINGER, 'linger_tg', 'own'))} vs {f3(pm(PBMC_LINGER, 'linger_tg', 'swap'))}): the metric ranks per-gene priors,
  not regulation."""

    S["next"] = f"""Next steps (for discussion)

- Re-score every method on all 9 BEAR-GRN datasets with the ChIP-label covariate (CPU only, Ada), and report ChIP and
  KO each with the in-degree of its own label source; then update {old_scope}.
- Adopt same-TF negatives + within-TF ranking loss for ChIP-style evaluation; understand the small KO cost.
- Report BEAR-GRN with the covariate-adjusted and degree-corrected AUROC next to the standard metrics.
- Decide the role of ATAC in MeVD-GRN: no test shows a contribution.
- PBMC10k: report the Cistrome AUROC only with the ATAC ranker and the own-vs-another-TF control."""

    assert set(S) == set(ORDER), set(ORDER) ^ set(S)
    slides = []
    for k in ORDER:
        slides.append(f"## Slide {N[k]}. {S[k]}")
        slides += [f"## Slide {n}. {txt}" for n, txt in SUBS.get(k, [])]
    OUT.write_text(title + "\n\n---\n\n" + "\n\n---\n\n".join(slides) + "\n")
    print(f"wrote {OUT} ({len(slides)} slides)")


if __name__ == "__main__":
    main()
