"""One table from the per-dataset outputs of 31_bear_rerun_compare.py: released vs re-run, per dataset and method.

  python scripts/bear/32_rerun_summary.py docs/results/bear/rerun_compare

For every (dataset, method) it reports ChIP-ground-truth AUPRC and top-10k precision for the released and the re-run
network, their differences, and how much the two networks agree (edge-set Jaccard, Spearman of scores on shared
edges). DIRECT-NET has no continuous score in the benchmark, so only its top-10k precision is defined.
"""
import glob
import os
import sys
from pathlib import Path

import pandas as pd

ORDER = {"Pando-GLM": 0, "Pando-XGB": 1, "FigR": 2, "GRaNIE": 3, "DIRECT-NET": 4, "TRIPOD": 5, "CellOracle": 6,
         "LINGER": 7, "SCENIC+": 8}


def long_table(d: str):
    """Every metric for every (dataset, method, ground truth): released (= the paper's numbers) next to the re-run."""
    keep = ["AUROC", "AUPRC", "AUPRC_random", "top10k_Precision", "top10k_Recall", "top10k_F1", "n_total_edges"]
    rows = []
    for f in sorted(glob.glob(str(Path(d) / "rerun_*.csv"))):
        df = pd.read_csv(f)
        for (ds, m, gt), g in df[df["kind"].isin(["released", "rerun"])].groupby(["dataset", "method", "gt"]):
            r = {"dataset": ds, "method": m, "gt": gt}
            for k in ("released", "rerun"):
                v = g[g["kind"] == k]
                for c in keep:
                    r[f"{c}_{k[:3]}"] = v.iloc[0][c] if len(v) and c in v else float("nan")
            r["dAUPRC"] = r["AUPRC_rer"] - r["AUPRC_rel"]
            r["dAUROC"] = r["AUROC_rer"] - r["AUROC_rel"]
            r["dP10k"] = r["top10k_Precision_rer"] - r["top10k_Precision_rel"]
            rows.append(r)
    t = pd.DataFrame(rows)
    t["o"] = t["method"].map(ORDER)
    t["g"] = t["gt"].map({"ChIP": 0, "KO": 1, "Union": 2, "Intersection": 3, "Core": 4, "CellTypeExclusive": 5})
    t = t.sort_values(["dataset", "o", "g"]).drop(columns=["o", "g"])
    t = add_paper(t)
    t.to_csv(Path(d) / "summary_all_metrics.csv", index=False)
    write_md(t, Path(d) / "summary_all_metrics.md")
    return t


def write_md(t: pd.DataFrame, out: Path):
    """Reading copy: one row per dataset x method, AUPRC paper -> re-run for each ground truth, top-10k precision."""
    gts = ["ChIP", "KO", "Union", "Intersection"]
    lines = ["# BEAR-GRN re-run vs paper (AUPRC; top-10k precision on the ChIP ground truth)", "",
             "Each cell is `paper -> re-run`. DIRECT-NET has no continuous score, so only top-10k precision exists.", "",
             "| dataset | method | " + " | ".join(f"AUPRC {g}" for g in gts) + " | P@10k ChIP |",
             "|---|---|" + "---|" * (len(gts) + 1)]
    fmt = lambda a, b: "n/a" if pd.isna(b) else (f"{a:.4f} -> {b:.4f}" if pd.notna(a) else f"- -> {b:.4f}")
    for (ds, m), g in t.groupby(["dataset", "method"], sort=False):
        g = g.set_index("gt")
        cells = [fmt(g.loc[x, "AUPRC_paper"], g.loc[x, "AUPRC_rer"]) if x in g.index else "n/a" for x in gts]
        pk = fmt(g.loc["ChIP", "top10k_Precision_paper"], g.loc["ChIP", "top10k_Precision_rer"]) if "ChIP" in g.index else "n/a"
        lines.append(f"| {ds} | {m} | " + " | ".join(cells) + f" | {pk} |")
    out.write_text("\n".join(lines) + "\n")


# Paper numbers (Supplementary Data, extracted to tidy CSVs) ship in data/paper/; BEAR_PAPER_DIR overrides.
PAPER = Path(os.environ.get("BEAR_PAPER_DIR", Path(__file__).resolve().parents[2] / "data" / "paper"))
P10K_DS = {"Mac-S1": "Macrophage_S1", "Mac-S2": "Macrophage_S2", "iPSC": "iPS", "E7.5-Rep1": "mESC_E7.5_rep1",
           "E7.5-Rep2": "mESC_E7.5_rep2", "E8.5-Rep1": "mESC_E8.5_rep1", "E8.5-Rep2": "mESC_E8.5_rep2",
           "Naive-mESC": "Naive_mESC", "K562": "K562"}


def add_paper(t: pd.DataFrame) -> pd.DataFrame:
    """Append the numbers printed in the paper's Supplementary Data (extracted to data/paper) and the
    re-run's difference from them. Released-network columns (*_rel) should equal these; the paper columns make that
    checkable."""
    a = PAPER / "bear_grn_auroc_auprc_tidy.csv"
    b = PAPER / "bear_grn_top10k_prf_chip_tidy.csv"
    if not a.exists() or not b.exists():
        return t
    pa = pd.read_csv(a)
    pa["dataset"] = pa["dataset"].map(lambda x: x if x in ("K562", "Macrophage_S1", "Macrophage_S2", "iPS", "Naive_mESC") else "mESC_" + x)
    pa = pa.rename(columns={"AUROC": "AUROC_paper", "AUPRC": "AUPRC_paper"})[["dataset", "method", "gt", "AUROC_paper", "AUPRC_paper"]]
    pb = pd.read_csv(b)
    pb["dataset"] = pb["dataset"].map(P10K_DS)
    pb["gt"] = "ChIP"
    pb = pb.rename(columns={"Method": "method", "Precision": "top10k_Precision_paper"})[["dataset", "method", "gt", "top10k_Precision_paper"]]
    t = t.merge(pa, on=["dataset", "method", "gt"], how="left").merge(pb, on=["dataset", "method", "gt"], how="left")
    t["dAUPRC_vs_paper"] = t["AUPRC_rer"] - t["AUPRC_paper"]
    t["dAUROC_vs_paper"] = t["AUROC_rer"] - t["AUROC_paper"]
    t["dP10k_vs_paper"] = t["top10k_Precision_rer"] - t["top10k_Precision_paper"]
    return t


def main(d: str):
    rows = []
    for f in sorted(glob.glob(str(Path(d) / "rerun_*.csv"))):
        df = pd.read_csv(f)
        ds = df["dataset"].iloc[0]
        for m in df["method"].unique():
            s = df[(df["method"] == m) & df["kind"].isin(["released", "rerun"])]
            a = df[(df["method"] == m) & (df["kind"] == "agreement")]
            r = {"dataset": ds, "method": m}
            for k in ("released", "rerun"):
                v = s[(s["kind"] == k) & (s["gt"] == "ChIP")]
                if len(v):
                    r[f"AUPRC_{k[:3]}"] = v.iloc[0].get("AUPRC")
                    r[f"P10k_{k[:3]}"] = v.iloc[0].get("top10k_Precision")
            if len(a):
                r["edge_jaccard"] = a.iloc[0].get("jaccard_all")
                r["spearman"] = a.iloc[0].get("spearman_shared")
            rows.append(r)
    t = pd.DataFrame(rows)
    for c in ("AUPRC_rel", "AUPRC_rer", "P10k_rel", "P10k_rer"):
        if c not in t:
            t[c] = float("nan")
    t["dAUPRC"] = t["AUPRC_rer"] - t["AUPRC_rel"]
    t["dP10k"] = t["P10k_rer"] - t["P10k_rel"]
    t["o"] = t["method"].map(ORDER)
    t = t.sort_values(["dataset", "o"]).drop(columns="o")
    cols = ["dataset", "method", "AUPRC_rel", "AUPRC_rer", "dAUPRC", "P10k_rel", "P10k_rer", "dP10k", "edge_jaccard", "spearman"]
    t[cols].to_csv(Path(d) / "summary_chip.csv", index=False)
    long_table(d)
    pd.set_option("display.width", 230)
    print(t[cols].round(4).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "docs/results/bear/rerun_compare")
