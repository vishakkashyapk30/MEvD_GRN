#!/usr/bin/env python
"""Confidence intervals and paired tests for the hub-controlled BEAR-GRN numbers (2026-11-28).

The matched test sets are rebuilt exactly as in src/benchmarks/bear_matched.py (same frame, same covariate, same
seed), so the point estimates are those of the tables. Two statistics decompose into per-TF sums, which makes a
TF-level bootstrap exact and fast:

  caliper pair win rate   share of links scoring above their own caliper-matched non-link of the same TF (ties 1/2);
                          estimates the degree-adjusted AUROC (Pepe, Fan & Seymour 2013)
  covariate-adjusted AUROC  sum over TF x in-degree-stratum cells of n_links(cell) * AUROC(cell) / total links
                          (Janes & Pepe 2009); every cell belongs to one TF

Bootstrap: TFs are resampled with replacement within each dataset (the TF is the unit the folds hold out, and links of
one TF are not independent); the statistic of a resample = per-dataset value, then the mean over datasets (as in the
tables). Every method sees the SAME resamples, so method differences are paired. Seeds of one method are averaged
inside each TF before resampling. Two-sided p = 2 * min(P(diff <= 0), P(diff >= 0)) over the resamples.

  python scripts/bear/29_bear_bootstrap.py --root ~/.cache/bear/data --gts ChIP KO \\
      --methods mevd_fm_h384_hubmotif:42,43,44 mevd_fm_h384_hubmotif_sametf simple_lr_data baseline_indegree \\
      --pairs mevd_fm_h384_hubmotif_sametf:mevd_fm_h384_hubmotif simple_lr_data:mevd_fm_h384_hubmotif_sametf \\
      --out docs/results/bear/bootstrap
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from src.benchmarks import bear_matched as bmx  # noqa: E402
from src.benchmarks import bear_metrics as bm  # noqa: E402
from src.utils.io import load_config  # noqa: E402

DATASETS = ["K562", "Macrophage_S1", "Macrophage_S2", "iPS", "Naive_mESC", "mESC_E7.5_rep1", "mESC_E7.5_rep2",
            "mESC_E8.5_rep1", "mESC_E8.5_rep2"]


def per_tf_sums(s_full: np.ndarray, T: dict, n_tf: int) -> np.ndarray:
    """(n_tf, 4): caliper wins, caliper pairs, adjusted numerator, adjusted denominator."""
    s = s_full[T["ins"]]
    y = T["y"]
    out = np.zeros((n_tf, 4))
    if T["cal"] is not None:
        p, n = T["cal"]
        w = (s[p] > s[n]) + 0.5 * (s[p] == s[n])
        tf = T["tfc"][p]
        np.add.at(out[:, 0], tf, w)
        np.add.at(out[:, 1], tf, 1.0)
    cell = T["cell"]
    order = np.argsort(cell, kind="stable")
    bounds = np.flatnonzero(np.diff(cell[order])) + 1
    for ii in np.split(order, bounds):
        npos = int(y[ii].sum())
        if npos and npos < len(ii):
            out[T["tfc"][ii[0]], 2] += npos * roc_auc_score(y[ii], s[ii])
            out[T["tfc"][ii[0]], 3] += npos
    return out


def parse_methods(specs):
    out = {}
    for sp in specs:
        name, _, seeds = sp.partition(":")
        out[name] = [int(x) for x in seeds.split(",")] if seeds else None
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--datasets", nargs="+", default=DATASETS)
    ap.add_argument("--config", default=str(REPO / "configs/bear/datasets.yaml"))
    ap.add_argument("--gts", nargs="+", default=["ChIP", "KO"])
    ap.add_argument("--cov_seed", type=int, default=42)
    ap.add_argument("--cov_dir", default="baseline_indegree")
    ap.add_argument("--methods", nargs="+", required=True,
                    help="results dir names (optionally :seed,seed) or released method names (e.g. LINGER)")
    ap.add_argument("--pairs", nargs="*", default=[], help="A:B, reports A - B")
    ap.add_argument("--n_boot", type=int, default=2000)
    ap.add_argument("--boot_seed", type=int, default=0)
    ap.add_argument("--out", required=True, help="prefix: writes <out>.csv, <out>_pairs.csv, <out>.md")
    a = ap.parse_args()
    root = Path(a.root).expanduser()
    dcfg = load_config(a.config)
    meths = parse_methods(a.methods)
    rng = np.random.default_rng(a.boot_seed)
    est, pairs_out = [], []
    for g in a.gts:
        sums = {m: {} for m in meths}            # method -> dataset -> (n_tf, 4)
        boots_idx = {}
        for ds in a.datasets:
            c = dcfg["datasets"][ds]
            p = c["gts"].get(g)
            if not p or not (root / p).exists():
                continue
            f = bmx.frame(root, ds, a.cov_seed, a.cov_dir)
            T = bmx.build_tests(f, bm.load_gt(str(root / p)))
            if T is None:
                continue
            n_tf = int(T["tfc"].max()) + 1
            edges = bmx.method_edges(root, ds, dcfg["inferred_dir"][ds], "^(" + "|".join(meths) + ")$")
            for m, seeds in meths.items():
                got = [(sd, pc) for (nm, kind, sd), pc in edges.items() if nm == m and (seeds is None or sd in seeds)]
                if not got:
                    continue
                acc = []
                for sd, (path, cols) in got:
                    e = bmx.load_edges(path, cols)
                    if e is not None:
                        acc.append(per_tf_sums(bmx.scores_on(f, e), T, n_tf))
                if acc:
                    sums[m][ds] = np.mean(acc, axis=0)
            boots_idx[ds] = rng.integers(0, n_tf, size=(a.n_boot, n_tf))
            print(f"[{g}] {ds}: {n_tf} TFs; methods {[m for m in meths if ds in sums[m]]}", flush=True)

        def stat(m, ds_list, col_num, col_den):
            """point estimate and bootstrap vector (mean over the datasets in ds_list)."""
            pt, bs = [], []
            for ds in ds_list:
                S = sums[m][ds]
                pt.append(S[:, col_num].sum() / S[:, col_den].sum())
                Sb = S[boots_idx[ds]]                           # (B, n_tf, 4)
                bs.append(Sb[:, :, col_num].sum(1) / np.maximum(Sb[:, :, col_den].sum(1), 1e-12))
            return float(np.mean(pt)), np.mean(bs, axis=0)

        for m in meths:
            ds_m = [d for d in a.datasets if d in sums[m]]
            if not ds_m:
                continue
            for tag, cn, cd in (("caliper_pairwin", 0, 1), ("adjusted_auroc", 2, 3)):
                pt, bv = stat(m, ds_m, cn, cd)
                lo, hi = np.percentile(bv, [2.5, 97.5])
                est.append({"gt": g, "method": m, "statistic": tag, "estimate": pt, "ci_low": lo, "ci_high": hi,
                            "n_datasets": len(ds_m)})
        for pr in a.pairs:
            A, B = pr.split(":")
            ds_ab = [d for d in a.datasets if d in sums.get(A, {}) and d in sums.get(B, {})]
            if not ds_ab:
                continue
            for tag, cn, cd in (("caliper_pairwin", 0, 1), ("adjusted_auroc", 2, 3)):
                pa, ba = stat(A, ds_ab, cn, cd)
                pb, bb = stat(B, ds_ab, cn, cd)
                d = ba - bb
                lo, hi = np.percentile(d, [2.5, 97.5])
                pval = min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()))
                pairs_out.append({"gt": g, "A": A, "B": B, "statistic": tag, "A_est": pa, "B_est": pb,
                                  "diff": pa - pb, "ci_low": lo, "ci_high": hi, "p_two_sided": pval,
                                  "n_datasets": len(ds_ab)})
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    E, P = pd.DataFrame(est), pd.DataFrame(pairs_out)
    E.to_csv(out.with_suffix(".csv"), index=False)
    P.to_csv(out.with_name(out.name + "_pairs.csv"), index=False)
    lines = [f"# Bootstrap over TFs ({a.n_boot} resamples, TFs resampled within each dataset; paired across methods)",
             "", "Estimates with 95% percentile intervals:", "",
             "| Ground truth | Method | Statistic | Estimate | 95% CI | Datasets |", "|---|---|---|---|---|---|"]
    for r in E.itertuples():
        lines.append(f"| {r.gt} | {r.method} | {r.statistic} | {r.estimate:.3f} | [{r.ci_low:.3f}, {r.ci_high:.3f}] | "
                     f"{r.n_datasets} |")
    lines += ["", "Paired differences (A - B):", "",
              "| Ground truth | A | B | Statistic | A | B | A - B | 95% CI | p (two-sided) | Datasets |",
              "|---|---|---|---|---|---|---|---|---|---|"]
    for r in P.itertuples():
        lines.append(f"| {r.gt} | {r.A} | {r.B} | {r.statistic} | {r.A_est:.3f} | {r.B_est:.3f} | {r.diff:+.3f} | "
                     f"[{r.ci_low:+.3f}, {r.ci_high:+.3f}] | {r.p_two_sided:.3g} | {r.n_datasets} |")
    out.with_suffix(".md").write_text("\n".join(lines) + "\n")
    print(f"wrote {out}.csv / _pairs.csv / .md ({len(E)} estimates, {len(P)} pairs)")


if __name__ == "__main__":
    main()
