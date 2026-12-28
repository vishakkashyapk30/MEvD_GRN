"""LINGER-mode (bulk-pretrained) stages for linger_run.sh with LINGER_METHOD=LINGER.

The authors' fork (github.com/emoeller80281/LINGER) only wires its BASH_LINGER steps for scNN: Step_010 never calls
preprocess(), Step_020 calls linger_1_92's scNN training, and Step_030 imports linger_1_92 (whose LINGER-mode
TF_RE_binding does not write the per-chromosome files that Step_050's LINGER branch reads; Step_030 keeps the
`elif method == "linger": import linger.LL_net` switch commented out). This script runs the LINGER-mode calls of the
fork's own `linger` package in the order of LINGER's tutorial, between the fork's Step_010 and its Step_050 LINGER branch:

  preprocess  linger.preprocess.preprocess(TG_pseudobulk, RE_pseudobulk, Peaks.txt, data_bulk, genome, 'LINGER', res)
  train       linger.LINGER_tr.training_cpu(data_bulk, res, activef, species)
  population  linger.LL_net.TF_RE_binding / cis_reg / trans_reg(..., 'LINGER', ...)

usage: python linger_mode_steps.py <stage> <grn_dir/> <res_dir/> <species> <genome> <activef>
"""
import logging
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # the fork's packages are copied next to this file
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
stage, G, D, species, genome, activef = sys.argv[1:7]
G = os.path.join(G, "")
D = os.path.join(D, "")
logging.info("stage=%s grn=%s res=%s species=%s genome=%s activef=%s", stage, G, D, species, genome, activef)

if stage == "preprocess":
    from linger.preprocess import preprocess
    TG = pd.read_csv(D + "TG_pseudobulk.tsv", sep="\t", index_col=0)
    RE = pd.read_csv(D + "RE_pseudobulk.tsv", sep="\t", index_col=0)
    logging.info("TG_pseudobulk %s, RE_pseudobulk %s", TG.shape, RE.shape)
    preprocess(TG, RE, D + "Peaks.txt", G, genome, "LINGER", D)
    for f in ("Exp.txt", "Symbol.txt", "TFexp.txt", "Openness.txt", "index.txt"):
        if not (os.path.exists(D + f) and os.path.getsize(D + f) > 0):
            sys.exit(f"preprocess did not write {f}")
    logging.info("genes kept: %d", sum(1 for _ in open(D + "Symbol.txt")))
elif stage == "train":
    from linger import LINGER_tr
    LINGER_tr.training_cpu(G, D, activef, species)
elif stage == "population":
    from linger import LL_net
    adata_RNA = sc.read_h5ad(D + "adata_RNA.h5ad")
    adata_ATAC = sc.read_h5ad(D + "adata_ATAC.h5ad")
    LL_net.TF_RE_binding(G, D, adata_RNA, adata_ATAC, genome, "LINGER", D)
    LL_net.cis_reg(G, D, adata_RNA, adata_ATAC, genome, "LINGER", D)
    LL_net.trans_reg(G, D, "LINGER", D, genome)
    if not os.path.exists(D + "cell_population_trans_regulatory.txt"):
        sys.exit("trans_reg did not write cell_population_trans_regulatory.txt")
else:
    sys.exit(f"unknown stage {stage}")
logging.info("stage %s done", stage)
