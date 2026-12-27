"""Figures for the M26 honors project report (docs/report/m26_honors_project_report.tex).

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
    "font.size": 9,
    "axes.titlesize": 9,
    "axes.labelsize": 9,
    "legend.fontsize": 8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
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


def panel_label(ax, text):
    ax.set_title(text, loc="left", fontsize=8.5, fontweight="bold", pad=6)


# ---------------------------------------------------------------- BEAR-GRN: hub collapse (dot plot)
def bear_hub_collapse():
    d = pd.read_csv(os.path.join(RES, "bear", "matched.csv"))
    d = d[d["gt"] == "ChIP"].set_index("method")
    rows = [("LINGER (released)", "LINGER", C["grey"], "s"),
            ("CellOracle (released)", "CellOracle", C["grey"], "s"),
            ("TRIPOD (released)", "TRIPOD", C["grey"], "s"),
            ("|Pearson r|", "baseline_pearson", C["sky"], "D"),
            ("Target in-degree", "baseline_indegree", C["black"], "D"),
            ("Logistic regression, cell data", "simple_lr_data", C["orange"], "^"),
            ("MeVD-GRN (selected model)", "mevd_fm_h384_hubmotif", C["blue"], "o"),
            ("MeVD-GRN, same-TF neg. + rank loss", "mevd_fm_h384_hubmotif_sametf_bpr", C["green"], "o")]
    metrics = [("AUROC_inspace", "AUROC (all pairs)"), ("AUROC_perTF", "AUROC per TF"),
               ("AUROC_caliper", "Caliper-matched"), ("AUROC_adjusted", "Covariate-adjusted")]
    fig, axes = plt.subplots(1, 4, figsize=(6.3, 2.5), sharey=True)
    y = np.arange(len(rows))[::-1]
    for ax, (m, title) in zip(axes, metrics):
        for yi, (lab, key, col, mk) in zip(y, rows):
            v = d.loc[key, m]
            ax.plot([0.5, v], [yi, yi], color=col, lw=1.1, alpha=0.6, solid_capstyle="butt")
            ax.scatter([v], [yi], s=22, color=col, marker=mk, zorder=3, edgecolors="white", linewidths=0.4)
        ax.axvline(0.5, color="#444444", lw=0.6, ls="--")
        ax.set_title(title, fontsize=8)
        ax.set_xlim(0.48, 0.74)
        ax.set_xticks([0.5, 0.6, 0.7])
        ax.grid(axis="x", color="#eeeeee", lw=0.5, zorder=0)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
    axes[0].set_yticks(y, [r[0] for r in rows])
    fig.tight_layout(w_pad=0.6, rect=(0, 0.05, 1, 1))
    fig.text(0.62, 0.02, "AUROC, ChIP ground truth, mean over 9 datasets", ha="center", fontsize=8)
    save(fig, "bear_hub_collapse.pdf")


# ---------------------------------------------------------------- BEAR-GRN: per dataset, caliper
def bear_per_dataset():
    d = pd.read_csv(os.path.join(RES, "bear", "matched_per_dataset.csv"))
    d = d[d["gt"] == "ChIP"]
    piv = d.pivot_table(index="dataset", columns="method", values="AUROC_caliper")
    piv = piv.loc[DS_ORDER]
    best_rel = piv[RELEASED].max(axis=1)
    series = [("Best released method", best_rel, C["grey"], "s"),
              ("Target in-degree", piv["baseline_indegree"], C["black"], "D"),
              ("Logistic regression, cell data", piv["simple_lr_data"], C["orange"], "^"),
              ("MeVD-GRN (selected model)", piv["mevd_fm_h384_hubmotif"], C["blue"], "o"),
              ("MeVD-GRN + rank loss", piv["mevd_fm_h384_hubmotif_sametf_bpr"], C["green"], "o")]
    fig, ax = plt.subplots(figsize=(6.3, 2.05))
    x = np.arange(len(DS_ORDER))
    offs = np.linspace(-0.26, 0.26, len(series))
    for (lab, s, col, mk), o in zip(series, offs):
        ax.scatter(x + o, s.values, s=20, color=col, marker=mk, label=lab, zorder=3, linewidths=0.4,
                   edgecolors="white")
    ax.axhline(0.5, color="#444444", lw=0.6, ls="--")
    for xi in x[:-1]:
        ax.axvline(xi + 0.5, color="#e4e4e4", lw=0.5, zorder=0)
    ax.set_xticks(x, [DS_SHORT[s] for s in DS_ORDER])
    ax.set_xlim(-0.5, len(DS_ORDER) - 0.5)
    ax.set_ylim(0.485, 0.59)
    ax.set_ylabel("Caliper-matched AUROC")
    ax.legend(ncol=3, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), handletextpad=0.1,
              columnspacing=1.2)
    save(fig, "bear_per_dataset.pdf")


# ---------------------------------------------------------------- BEAR-GRN: ATAC ablation
def bear_atac():
    d = pd.read_csv(os.path.join(RES, "bear", "matched.csv"))
    d = d[d["gt"] == "ChIP"].set_index("method")
    groups = [("(a) MeVD-GRN, 9 datasets, seeds 42-44",
               [("all ATAC inputs", "mevd_fm_h384_hubmotif_seeds42to44"), ("ATAC removed", "mevd_fm_h384_hubmotif_atacnone"),
                ("ATAC shuffled", "mevd_fm_h384_hubmotif_atacshuffle")]),
              ("(b) LINGER re-run, 4 human datasets, 5 runs",
               [("intact peaks", "linger_rerun_full"), ("peaks shuffled", "linger_rerun_peakshuffle"),
                ("ATAC randomised", "linger_rerun_random")])]
    cols = [C["blue"], C["sky"], C["orange"]]
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.4), sharey=True)
    for ax, (title, items) in zip(axes, groups):
        for j, metric in enumerate(["AUROC_inspace", "AUROC_caliper", "AUROC_adjusted"]):
            for k, (lab, key) in enumerate(items):
                v = d.loc[key, metric]
                ax.bar(j + (k - 1) * 0.27, v - 0.5, 0.25, bottom=0.5, color=cols[k], edgecolor="white", lw=0.3,
                       label=lab if j == 0 else None)
        ax.set_xticks([0, 1, 2], ["AUROC\n(all pairs)", "caliper-\nmatched", "covariate-\nadjusted"])
        ax.axhline(0.5, color="#444444", lw=0.6, ls="--")
        panel_label(ax, title)
        ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=3, fontsize=7.6,
                  handlelength=0.9, handletextpad=0.3, columnspacing=0.7)
    axes[0].set_ylim(0.49, 0.59)
    axes[0].set_ylabel("AUROC (ChIP)")
    fig.tight_layout(w_pad=1.5)
    save(fig, "bear_atac.pdf")


# ---------------------------------------------------------------- PBMC10k: per dataset
def pbmc_per_dataset():
    d = pd.read_csv(os.path.join(RES, "pbmc", "tf_specificity.csv"))
    d = d[d.space == "linger_tg"]
    lin = d[d.model == "unsupervised/none/linger"].set_index("id")
    mev = d[d.model == "collectri/target_all/fm_h384/seed42"].set_index("id")
    ids = lin.index.intersection(mev.index)
    lin, mev = lin.loc[ids], mev.loc[ids]
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 2.45))
    lo, hi = 0.45, 0.85
    for ax, col, xlab, ylab, title in [
            (axes[0], "atac", "TF-agnostic ATAC ranker", "Method, own TF row", "(a) ATAC ranker vs method"),
            (axes[1], "swap", "Another TF's row (mean)", "TF's own row", "(b) Own TF row vs another TF's row")]:
        ax.plot([lo, hi], [lo, hi], color="#444444", lw=0.6, ls="--", zorder=1)
        ax.scatter(lin[col], lin["own"], s=16, color=C["purple"], label="LINGER re-run", zorder=3,
                   edgecolors="white", linewidths=0.3)
        ax.scatter(mev[col], mev["own"], s=18, color=C["blue"], marker="^", label="MeVD-GRN (target_all)",
                   zorder=3, edgecolors="white", linewidths=0.3)
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
        ax.set_xticks([0.5, 0.6, 0.7, 0.8]); ax.set_yticks([0.5, 0.6, 0.7, 0.8])
        ax.set_xlabel(xlab + " AUROC"); ax.set_ylabel(ylab + " AUROC")
        panel_label(ax, title)
    axes[0].legend(frameon=False, loc="upper left", handletextpad=0.2)
    fig.tight_layout(w_pad=2.5)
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
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.8), gridspec_kw={"width_ratios": [1.75, 1]})
    ax = axes[0]
    x = np.arange(len(cts))
    ax.axvspan(8.5, 11.5, color="#f2f2f2", zorder=0, lw=0)
    for key, lab, col, mk, o in [("official_scmultiomegrn", "scMultiomeGRN (official)", C["red"], "s", -0.2),
                                 ("degree_logreg", "LR, two link counts", C["black"], "D", 0.0),
                                 ("mevd_fm_h384_obs", "MeVD-GRN", C["blue"], "o", 0.2)]:
        ax.scatter(x + o, [rows[c][key] for c in cts], s=18, color=col, marker=mk, label=lab, zorder=3,
                   edgecolors="white", linewidths=0.3)
    ax.text(4, 0.8915, "fetal lung", ha="center", va="bottom", fontsize=7.6, color="#555555")
    ax.text(10, 0.8915, "blood", ha="center", va="bottom", fontsize=7.6, color="#555555")
    ax.set_xticks(x, [short[c] for c in cts], rotation=45, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.6, 11.6)
    ax.set_ylim(0.89, 0.959)
    ax.set_ylabel("Test AUPR")
    panel_label(ax, "(a) Test AUPR per cell type")
    ax.legend(frameon=False, loc="upper left", fontsize=7.6, ncol=3, handletextpad=0.1, columnspacing=0.5,
              bbox_to_anchor=(-0.01, 1.02))
    # (b) metric collapse, numbers from docs/results/scmgrn/final/official_vs_scmultiomegrn.md
    ax = axes[1]
    models = [("scMultiomeGRN", (0.913, 0.651, 0.524), C["red"]),
              ("LR", (0.919, 0.671, 0.507), C["black"]),
              ("beta-model", (0.920, 0.695, 0.541), C["grey"]),
              ("LSM", (0.679, 0.625, 0.566), C["orange"]),
              ("MeVD-GRN", (0.924, 0.708, 0.560), C["blue"])]
    xs = np.arange(3)
    for lab, vals, col in models:
        ax.plot(xs, vals, marker="o", ms=3.2, lw=1.0, color=col, label=lab)
    ax.axhline(0.5, color="#444444", lw=0.6, ls="--")
    ax.set_xticks(xs, ["test", "degree-\nmatched", "caliper-\nmatched"])
    ax.set_xlim(-0.25, 2.25)
    ax.set_ylabel("AUROC")
    ax.set_ylim(0.45, 0.97)
    panel_label(ax, "(b) Mean AUROC, 12 cell types")
    ax.legend(frameon=False, fontsize=7.4, loc="upper right", handlelength=1.0, handletextpad=0.4, borderaxespad=0.0, bbox_to_anchor=(1.06, 1.03))
    fig.tight_layout(w_pad=1.5)
    save(fig, "scmgrn.pdf")


if __name__ == "__main__":
    bear_hub_collapse()
    bear_per_dataset()
    bear_atac()
    pbmc_per_dataset()
    scmgrn_fig()
