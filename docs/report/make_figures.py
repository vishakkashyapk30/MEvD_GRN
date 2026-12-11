"""Figures for the Aug-Dec 2026 technical report (docs/report/technical_report.tex).

Reads only committed result tables under docs/results/ and writes PDFs to docs/report/figures/.
Run from the repo root:  python docs/report/make_figures.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager

for _f in ("lmroman10-regular.otf", "lmroman10-bold.otf", "lmroman10-italic.otf"):
    _p = os.path.join("/usr/share/texmf/fonts/opentype/public/lm", _f)
    if os.path.exists(_p):
        font_manager.fontManager.addfont(_p)

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "docs", "results")
OUT = os.path.join(ROOT, "docs", "report", "figures")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Latin Modern Roman", "CMU Serif", "DejaVu Serif"],
    "mathtext.fontset": "cm",
    "font.size": 8.5,
    "axes.titlesize": 9,
    "axes.labelsize": 8.5,
    "legend.fontsize": 7.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
})

# Okabe-Ito (colour-blind safe)
C = {"grey": "#999999", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73",
     "yellow": "#F0E442", "blue": "#0072B2", "red": "#D55E00", "purple": "#CC79A7", "black": "#000000"}

DS_ORDER = ["K562", "Macrophage_S1", "Macrophage_S2", "iPS", "mESC_E7.5_rep1", "mESC_E7.5_rep2",
            "mESC_E8.5_rep1", "mESC_E8.5_rep2", "Naive_mESC"]
DS_SHORT = {"K562": "K562", "Macrophage_S1": "Mac-S1", "Macrophage_S2": "Mac-S2", "iPS": "iPS",
            "mESC_E7.5_rep1": "E7.5 r1", "mESC_E7.5_rep2": "E7.5 r2", "mESC_E8.5_rep1": "E8.5 r1",
            "mESC_E8.5_rep2": "E8.5 r2", "Naive_mESC": "naive"}
RELEASED = ["CellOracle", "FigR", "GRaNIE", "LINGER", "Pando-GLM", "Pando-XGB", "SCENIC+", "TRIPOD"]


def save(fig, name):
    fig.savefig(os.path.join(OUT, name))
    plt.close(fig)
    print("wrote", name)


# ---------------------------------------------------------------- BEAR-GRN: hub collapse
def bear_hub_collapse():
    d = pd.read_csv(os.path.join(RES, "bear", "matched.csv"))
    d = d[d["gt"] == "ChIP"].set_index("method")
    rows = [("LINGER (released)", "LINGER", C["grey"]),
            ("TRIPOD (released)", "TRIPOD", C["grey"]),
            ("CellOracle (released)", "CellOracle", C["grey"]),
            ("|Pearson r|", "baseline_pearson", C["sky"]),
            ("Target in-degree", "baseline_indegree", C["black"]),
            ("Logistic regression, cell data", "simple_lr_data", C["orange"]),
            ("MeVD-GRN (headline)", "mevd_fm_h384_hubmotif", C["blue"]),
            ("MeVD-GRN + same-TF neg. + rank loss", "mevd_fm_h384_hubmotif_sametf_bpr", C["green"])]
    metrics = [("AUROC_inspace", "AUROC\n(all pairs)"), ("AUROC_perTF", "AUROC\nper TF"),
               ("AUROC_caliper", "caliper-\nmatched"), ("AUROC_adjusted", "covariate-\nadjusted")]
    fig, ax = plt.subplots(figsize=(6.3, 2.2))
    w = 0.8 / len(rows)
    x = np.arange(len(metrics))
    for i, (lab, key, col) in enumerate(rows):
        vals = [d.loc[key, m] for m, _ in metrics]
        hatch = "//" if "released" in lab else None
        ax.bar(x - 0.4 + w / 2 + i * w, np.array(vals) - 0.5, w * 0.92, bottom=0.5, color=col,
               edgecolor="white" if hatch is None else "#555555", linewidth=0.3, hatch=hatch, label=lab)
    ax.axhline(0.5, color="#444444", lw=0.6, ls="--")
    ax.set_xticks(x, [m[1] for m in metrics])
    ax.set_ylim(0.47, 0.73)
    ax.set_ylabel("AUROC (ChIP GT, 9 datasets)")
    ax.legend(ncol=4, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.30), handlelength=1.2,
              columnspacing=0.8, handletextpad=0.3)
    save(fig, "bear_hub_collapse.pdf")


# ---------------------------------------------------------------- BEAR-GRN: per dataset, caliper
def bear_per_dataset():
    d = pd.read_csv(os.path.join(RES, "bear", "matched_per_dataset.csv"))
    d = d[d["gt"] == "ChIP"]
    piv = d.pivot_table(index="dataset", columns="method", values="AUROC_caliper")
    piv = piv.loc[DS_ORDER]
    best_rel = piv[RELEASED].max(axis=1)
    series = [("Best released method", best_rel, C["grey"], "s"),
              ("LINGER (released)", piv["LINGER"], C["purple"], "v"),
              ("Target in-degree", piv["baseline_indegree"], C["black"], "D"),
              ("Logistic regression, cell data", piv["simple_lr_data"], C["orange"], "^"),
              ("MeVD-GRN (headline)", piv["mevd_fm_h384_hubmotif"], C["blue"], "o"),
              ("MeVD-GRN + rank loss", piv["mevd_fm_h384_hubmotif_sametf_bpr"], C["green"], "P")]
    fig, ax = plt.subplots(figsize=(6.3, 2.2))
    x = np.arange(len(DS_ORDER))
    offs = np.linspace(-0.27, 0.27, len(series))
    for (lab, s, col, mk), o in zip(series, offs):
        ax.scatter(x + o, s.values, s=16, color=col, marker=mk, label=lab, zorder=3, linewidths=0.3,
                   edgecolors="white")
    ax.axhline(0.5, color="#444444", lw=0.6, ls="--")
    for xi in x[:-1]:
        ax.axvline(xi + 0.5, color="#dddddd", lw=0.5, zorder=0)
    ax.set_xticks(x, [DS_SHORT[s] for s in DS_ORDER])
    ax.set_xlim(-0.5, len(DS_ORDER) - 0.5)
    ax.set_ylabel("Caliper-matched AUROC (ChIP)")
    ax.legend(ncol=3, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.27), handletextpad=0.2,
              columnspacing=0.9)
    save(fig, "bear_per_dataset.pdf")


# ---------------------------------------------------------------- BEAR-GRN: ATAC ablation
def bear_atac():
    d = pd.read_csv(os.path.join(RES, "bear", "matched.csv"))
    d = d[d["gt"] == "ChIP"].set_index("method")
    groups = [("MeVD-GRN\n(9 datasets, seeds 42-44)",
               [("full", "mevd_fm_h384_hubmotif_seeds42to44"), ("ATAC removed", "mevd_fm_h384_hubmotif_atacnone"),
                ("ATAC shuffled", "mevd_fm_h384_hubmotif_atacshuffle")]),
              ("LINGER re-run\n(4 datasets, 5 runs)",
               [("full", "linger_rerun_full"), ("peaks shuffled", "linger_rerun_peakshuffle"),
                ("ATAC randomised", "linger_rerun_random")])]
    cols = [C["blue"], C["sky"], C["yellow"]]
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 1.9), sharey=True)
    for ax, (title, items) in zip(axes, groups):
        for j, metric in enumerate(["AUROC_inspace", "AUROC_caliper", "AUROC_adjusted"]):
            for k, (lab, key) in enumerate(items):
                v = d.loc[key, metric]
                ax.bar(j + (k - 1) * 0.26, v - 0.5, 0.25, bottom=0.5, color=cols[k], edgecolor="white", lw=0.3,
                       label=lab if j == 0 else None)
        ax.set_xticks([0, 1, 2], ["AUROC\n(all pairs)", "caliper-\nmatched", "covariate-\nadjusted"])
        ax.axhline(0.5, color="#444444", lw=0.6, ls="--")
        ax.set_title(title, fontsize=8)
        ax.legend(frameon=False, loc="upper right", fontsize=7)
    axes[0].set_ylim(0.49, 0.59)
    axes[0].set_ylabel("AUROC (ChIP GT)")
    save(fig, "bear_atac.pdf")


# ---------------------------------------------------------------- PBMC10k: per dataset
def pbmc_per_dataset():
    d = pd.read_csv(os.path.join(RES, "pbmc", "tf_specificity.csv"))
    d = d[d.space == "linger_tg"]
    lin = d[d.model == "unsupervised/none/linger"].set_index("id")
    mev = d[d.model == "collectri/target_all/fm_h384/seed42"].set_index("id")
    ids = lin.index.intersection(mev.index)
    lin, mev = lin.loc[ids], mev.loc[ids]
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 2.35))
    ax = axes[0]
    ax.scatter(lin["atac"], lin["own"], s=14, color=C["purple"], label="LINGER re-run", zorder=3)
    ax.scatter(mev["atac"], mev["own"], s=14, color=C["blue"], marker="^", label="MeVD-GRN (target_all)", zorder=3)
    lo, hi = 0.4, 0.95
    ax.plot([lo, hi], [lo, hi], color="#444444", lw=0.6, ls="--")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel("TF-agnostic ATAC ranker AUROC")
    ax.set_ylabel("Method AUROC (own TF row)")
    n_above = int((lin["atac"] > lin["own"]).sum())
    ax.set_title(f"ATAC ranker beats LINGER on {n_above}/{len(ids)} datasets", fontsize=8)
    ax.legend(frameon=False, loc="upper left")
    ax = axes[1]
    ax.scatter(lin["swap"], lin["own"], s=14, color=C["purple"], label="LINGER re-run", zorder=3)
    ax.scatter(mev["swap"], mev["own"], s=14, color=C["blue"], marker="^", label="MeVD-GRN (target_all)", zorder=3)
    ax.plot([lo, hi], [lo, hi], color="#444444", lw=0.6, ls="--")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel("AUROC of another TF's row (mean)")
    ax.set_ylabel("AUROC of the TF's own row")
    ax.set_title("Rows are TF-agnostic (points on the diagonal)", fontsize=8)
    save(fig, "pbmc_tf_specificity.pdf")


# ---------------------------------------------------------------- scMultiomeGRN: per cell type + hub collapse
def scmgrn_fig():
    rows = {}
    for f in ("cmp_lung.json", "cmp_hema.json"):
        d = json.load(open(os.path.join(RES, "scmgrn", f)))
        for key in ("mevd_fm_h384_obs", "official_scmultiomegrn", "degree_logreg"):
            for ct, v in d[key].items():
                if ct.startswith("_") or not isinstance(v, dict):
                    continue
                rows.setdefault(ct, {})[key] = v["test_aupr"]
    short = {"Bronchiolar_and_alveolar_epithelial_cells": "Bronch./alv.", "Ciliated_epithelial_cells": "Ciliated",
             "Lymphatic_endothelial_cells": "Lymph. endo.", "Vascular_endothelial_cells": "Vasc. endo.",
             "Megakaryocytes": "Megakaryo.", "Myeloid_cells": "Myeloid", "Neuroendocrine_cells": "Neuroendo.",
             "Stromal_cells": "Stromal", "Lymphoid_cells": "Lymphoid", "HSC": "HSC", "CMP": "CMP", "GMP": "GMP"}
    cts = list(short)
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 2.5), gridspec_kw={"width_ratios": [1.9, 1]})
    ax = axes[0]
    x = np.arange(len(cts))
    for key, lab, col, mk, o in [("official_scmultiomegrn", "scMultiomeGRN (official code)", C["red"], "s", -0.2),
                                 ("degree_logreg", "LR on two link counts", C["black"], "D", 0.0),
                                 ("mevd_fm_h384_obs", "MeVD-GRN", C["blue"], "o", 0.2)]:
        ax.scatter(x + o, [rows[c][key] for c in cts], s=15, color=col, marker=mk, label=lab, zorder=3,
                   edgecolors="white", linewidths=0.3)
    ax.axvline(8.5, color="#bbbbbb", lw=0.6)
    ax.text(4, 0.947, "fetal lung", ha="center", fontsize=7, color="#555555")
    ax.text(10, 0.947, "haematopoiesis", ha="center", fontsize=7, color="#555555")
    ax.set_xticks(x, [short[c] for c in cts], rotation=55, ha="right")
    ax.set_ylim(0.895, 0.952)
    ax.set_ylabel("Test AUPR")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.22), fontsize=6.8, ncol=3,
              handletextpad=0.2, columnspacing=0.8)
    ax.text(-0.12, 1.27, "(a)", transform=ax.transAxes, fontsize=8.5, fontweight="bold")
    # (b) metric collapse, numbers from docs/results/scmgrn/final/official_vs_scmultiomegrn.md
    ax = axes[1]
    models = [("scMultiomeGRN", (0.913, 0.651, 0.524), C["red"]),
              ("LR, link counts", (0.919, 0.671, 0.507), C["black"]),
              ("beta-model", (0.920, 0.695, 0.541), C["grey"]),
              ("LSM, 4 dims", (0.679, 0.625, 0.566), C["orange"]),
              ("MeVD-GRN", (0.924, 0.708, 0.560), C["blue"])]
    xs = np.arange(3)
    for lab, vals, col in models:
        ax.plot(xs, vals, marker="o", ms=3.2, lw=1.0, color=col, label=lab)
    ax.axhline(0.5, color="#444444", lw=0.6, ls="--")
    ax.set_xticks(xs, ["test", "degree-\nmatched", "caliper-\nmatched"])
    ax.set_ylabel("AUROC")
    ax.set_ylim(0.45, 0.95)
    ax.legend(frameon=False, fontsize=6.6, loc="center left", bbox_to_anchor=(0.98, 0.55), handlelength=1.4)
    ax.text(-0.2, 1.27, "(b)", transform=ax.transAxes, fontsize=8.5, fontweight="bold")
    ax.set_title("Mean over 12 cell types", fontsize=7.5)
    fig.tight_layout(w_pad=1.2)
    save(fig, "scmgrn.pdf")


if __name__ == "__main__":
    bear_hub_collapse()
    bear_per_dataset()
    bear_atac()
    pbmc_per_dataset()
    scmgrn_fig()
