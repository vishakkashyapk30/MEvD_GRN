"""BEAR-GRN reproduction check: compare re-runs of the published methods with their released networks.

For each method with a re-run output, the released network (INFERRED.GRNS/<ds>/<method>/) and the re-run file
are parsed with the same column map (scripts/bear/24_bear_score.py: standardise_released) and scored with the
same verified port of BEAR's metrics on every ground truth of the dataset. Agreement between the two networks
is also reported: edge-set Jaccard, Jaccard of the top-10k edges by |score|, and Spearman correlation of the
scores on shared edges.

  python scripts/bear/31_bear_rerun_compare.py --root $BEAR_ROOT --dataset K562 \
      --rerun_dir $BEAR_ROOT/rerun/K562 --out docs/results/bear/rerun_K562.csv

The re-run directory holds one sub-directory per method, named as in INFERRED.GRNS (CellOracle, Pando, ...),
each containing the method's output file with the same name pattern as the released one.
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from src.benchmarks import bear_metrics as bm   # noqa: E402
from src.utils.io import load_config            # noqa: E402

_spec = importlib.util.spec_from_file_location("bear_score", REPO / "scripts/bear/24_bear_score.py")
bs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bs)


def first_file(d: Path, released: Path | None = None):
    """The re-run file to score. A method directory can hold several outputs (Pando writes a raw and a filtered
    network); the paper used the raw one for eight datasets and the filtered one for Macrophage_S2, so prefer the
    file of the same kind as the released one, else the first by name (as R's list.files()[1] does)."""
    files = sorted(f for f in d.iterdir() if f.is_file() and not f.name.startswith("."))
    if released is not None:
        for kind in ("filtered", "raw"):
            if kind in released.name:
                same = [f for f in files if kind in f.name]
                if same:
                    return same[0]
    return files[0] if files else None


def edge_frame(e):
    """Standardised edges -> DataFrame(source, target, score) with |score|, one row per pair."""
    df = e.rename(columns={"tf": "source"})
    if "score" not in df.columns:
        df = df.assign(score=np.nan)
    df["score"] = np.abs(pd.to_numeric(df["score"], errors="coerce"))
    return df.groupby(["source", "target"], as_index=False)["score"].max()


def agreement(rel: pd.DataFrame, rer: pd.DataFrame, k: int = 10_000):
    a = set(zip(rel.source, rel.target))
    b = set(zip(rer.source, rer.target))
    out = {"n_edges_released": len(a), "n_edges_rerun": len(b),
           "jaccard_all": len(a & b) / max(1, len(a | b))}
    if rel.score.notna().any() and rer.score.notna().any():
        ta = set(map(tuple, rel.nlargest(k, "score")[["source", "target"]].values))
        tb = set(map(tuple, rer.nlargest(k, "score")[["source", "target"]].values))
        out["jaccard_top10k"] = len(ta & tb) / max(1, len(ta | tb))
        m = rel.merge(rer, on=["source", "target"], suffixes=("_rel", "_rer")).dropna()
        out["n_shared"] = len(m)
        out["spearman_shared"] = float(spearmanr(m.score_rel, m.score_rer)[0]) if len(m) > 2 else np.nan
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--rerun_dir", required=True)
    ap.add_argument("--config", default=str(REPO / "configs/bear/datasets.yaml"))
    ap.add_argument("--n_rep", type=int, default=20)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    root, ds = Path(args.root), args.dataset
    cfg = load_config(args.config)
    c = cfg["datasets"][ds]
    gts = {g: bm.load_gt(str(root / p)) for g, p in c["gts"].items() if (root / p).exists()}
    released = bs.released_files(root, cfg["inferred_dir"][ds])
    rows = []
    for mdir in sorted(Path(args.rerun_dir).iterdir()):
        if not mdir.is_dir() or mdir.name not in released:
            continue
        f_rer = first_file(mdir, released[mdir.name])
        if f_rer is None:
            continue
        m = mdir.name
        frames = {}
        rel_src = None
        for kind, f in (("released", released[m]), ("rerun", f_rer)):
            df = bm.read_table(str(f))
            if kind == "released" and {"Source", "Target"} <= set(df.columns):
                rel_src = set(zip(df["Source"], df["Target"]))
            # LINGER: the authors' Step_060 melts the trans-regulatory matrix as if it were TF x TG, but LINGER writes it
            # TG x TF, so its "Source" column holds target genes. The released networks differ: the human ones
            # (Macrophage_S1/S2, K562, iPS) were re-oriented to TF -> gene, while Naive_mESC was released as written
            # (gene -> TF) and scored that way in the paper. So the re-run is put in whichever orientation matches its
            # released network: flipped only if that shares more edges. Checked 23 Dec: Macrophage_S1 Jaccard 0.014
            # as written vs 0.77 flipped; Naive_mESC 0.9986 as written vs 0.015 flipped.
            if kind == "rerun" and m == "LINGER" and rel_src and {"Source", "Target"} <= set(df.columns):
                as_is = len(rel_src & set(zip(df["Source"], df["Target"])))
                flipped = len(rel_src & set(zip(df["Target"], df["Source"])))
                if flipped > as_is:
                    df = df.rename(columns={"Source": "Target", "Target": "Source"})
                print(f"[{ds}] LINGER re-run orientation: {'flipped' if flipped > as_is else 'as written'} "
                      f"(shared edges as written {as_is}, flipped {flipped})", flush=True)
            e_roc, e_early = bs.standardise_released(df, m)
            frames[kind] = (e_roc, e_early)
            for g, gt in gts.items():
                rng = np.random.default_rng(43)
                rec = {"dataset": ds, "method": bs.PAPER_NAME.get(m, m), "kind": kind, "gt": g, "file": f.name}
                rec.update(bs.score_one(e_roc, e_early, gt, rng, args.n_rep))
                rows.append(rec)
                print(f"[{ds} {g}] {rec['method']:<11} {kind:<8} AUROC={rec.get('AUROC', np.nan):.4f} "
                      f"AUPRC={rec.get('AUPRC', np.nan):.4f} P@10k={rec.get('top10k_Precision', np.nan):.4f}",
                      flush=True)
        src = 0 if frames["released"][0] is not None else 1
        rel_e, rer_e = frames["released"][src], frames["rerun"][src]
        if src == 1:
            rel_e, rer_e = rel_e.assign(score=np.nan), rer_e.assign(score=np.nan)
        ag = agreement(edge_frame(rel_e), edge_frame(rer_e))
        rows.append({"dataset": ds, "method": bs.PAPER_NAME.get(m, m), "kind": "agreement", **ag})
        print(f"[{ds}] {m} agreement: {ag}", flush=True)
    out = pd.DataFrame(rows)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
