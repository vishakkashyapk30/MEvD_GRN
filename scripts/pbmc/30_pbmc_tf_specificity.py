"""TF-specificity of PBMC Cistrome scores, in both candidate spaces (expressed, linger_tg).

LINGER protocol (positives = Cistrome top-1000 genes inside the space; `pbmc_eval.bm_trans_scores`), LINGER
Table S7's 19 datasets. Per dataset and score file (eval_scores.npz: eval-TF rows x all genes):
  own        AUROC of the dataset TF's own row (the reported metric); own_auprr its AUPR ratio
  swap       mean AUROC of the other eval TFs' rows against this dataset's labels
  mean_row   AUROC of the TF-agnostic mean of all eval-TF rows (rows z-scored first)
  resid      AUROC of own row minus mean row (z-scored)
  in_atac    own row's AUROC within 20 ATAC-activity quantile strata of the space (n-weighted)
  atac, rna_mean, rna_det   TF-agnostic rankers (ATAC RP gene activity, RNA mean, RNA detection rate)
Usage: 30_pbmc_tf_specificity.py --root ~/.cache/pbmc/root --out tf_specificity.csv <eval_scores.npz ...>
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
REPO = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(REPO))
from src.benchmarks import pbmc_eval as pe
from src.utils.io import load_config

ap = argparse.ArgumentParser()
ap.add_argument("--root", type=Path, default=Path.home() / ".cache/pbmc/root")
ap.add_argument("--out", type=Path, required=True)
ap.add_argument("files", nargs="+", type=Path)
a = ap.parse_args()
root = a.root
dcfg = load_config(REPO / "configs/pbmc/benchmark.yaml")
genes = np.array([l.strip() for l in open(root / "cells/genes.txt") if l.strip()])
gt = pe.load_groundtruth(dcfg, root)
z = lambda v: (v - v.mean()) / (v.std() + 1e-12)
rows = []
for f in a.files:
    ct = f.parts[f.parts.index("results") + 1]
    model = "/".join(f.parts[f.parts.index("results") + 2:-1])
    Z = np.load(f); S = Z["scores"].astype(np.float64); tfs = list(Z["tfs"])
    P = root / "processed" / ct
    atac = np.load(P / "atac_features_aligned.npy")[:, 0]; rna = np.load(P / "rna_features_aligned.npy")
    for space in ["expressed", "linger_tg"]:
        cand = pe.candidate_genes(dcfg, root, ct, genes, space)
        if cand is None:
            continue
        m = np.isin(genes, cand); g = genes[m]; Sm = S[:, m]; at = atac[m]
        q = np.unique(np.quantile(at, np.linspace(0, 1, 21)[1:-1])); st = np.searchsorted(q, at, side="right")
        M = np.mean([z(r) for r in Sm], axis=0)
        for d in gt["datasets"]:
            if d["cell_type"] != ct or not d["in_linger_table"] or d["tf"] not in tfs:
                continue
            y = np.isin(g, d["top"]).astype(int); own = Sm[tfs.index(d["tf"])]
            ia = [(k.sum(), roc_auc_score(y[k], own[k])) for s in np.unique(st) for k in [st == s]
                  if 0 < y[k].sum() < k.sum()]
            r = pe.bm_trans_scores(g, own, d["top"])
            rows.append({"model": model, "space": space, "cell_type": ct, "tf": d["tf"], "id": d["id"],
                         "n_genes": int(m.sum()), "own": r["auc"], "own_auprr": r["aupr_ratio"],
                         "swap": float(np.mean([roc_auc_score(y, Sm[k]) for k, t in enumerate(tfs) if t != d["tf"]])),
                         "mean_row": roc_auc_score(y, M), "resid": roc_auc_score(y, z(own) - M),
                         "in_atac": float(sum(w * x for w, x in ia) / sum(w for w, _ in ia)),
                         "atac": roc_auc_score(y, at), "atac_auprr": pe.bm_trans_scores(g, at, d["top"])["aupr_ratio"],
                         "rna_mean": roc_auc_score(y, rna[m, 0]), "rna_det": roc_auc_score(y, rna[m, 2])})
df = pd.DataFrame(rows)
a.out.parent.mkdir(parents=True, exist_ok=True); df.to_csv(a.out, index=False)
C = ["own", "own_auprr", "swap", "mean_row", "resid", "in_atac", "atac", "atac_auprr", "rna_mean", "rna_det"]
pd.set_option("display.width", 250)
print(df.groupby(["space", "model"])[C].mean().round(4).to_string())
print("\ndatasets per (space, model):", df.groupby(["space", "model"]).size().to_dict())
