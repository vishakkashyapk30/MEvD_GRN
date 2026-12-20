#!/bin/bash
# Equivalence check for the parallel-gene Pando patch: diff the re-run K562 Pando network (parallel) against the serial
# one that was produced first (backed up to ~/bear_rerun/serial_ref/). Same genes, regions, coefficients?
#SBATCH --job-name=br-pandocmp
#SBATCH --account=research
#SBATCH --qos=medium
#SBATCH --partition=u22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=bear_rerun/logs/pandocmp_%j.out
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate mevd-grn
python - <<'PY'
import os, numpy as np, pandas as pd
B = os.path.expanduser("~/bear_rerun")
a = pd.read_csv(f"{B}/serial_ref/K562_Pando_raw_network.csv.gz", low_memory=False)
b = pd.read_csv(f"{B}/out/K562/Pando/K562_raw_network.csv.gz", low_memory=False)
print("serial  :", a.shape, "\nparallel:", b.shape)
print("same columns:", list(a.columns) == list(b.columns), list(a.columns))
num = [c for c in a.columns if pd.api.types.is_numeric_dtype(a[c])]
key = [c for c in a.columns if c not in num]
print("key columns:", key, "| numeric:", num)
a = a.sort_values(key + num).reset_index(drop=True); b = b.sort_values(key + num).reset_index(drop=True)
same_keys = a[key].equals(b[key]) if a.shape == b.shape else False
print("identical key columns (row for row):", same_keys)
if a.shape == b.shape and same_keys:
    for c in num:
        x, y = a[c].to_numpy(float), b[c].to_numpy(float)
        both = ~(np.isnan(x) | np.isnan(y))
        print(f"  {c:<12} NA-pattern same: {bool((np.isnan(x) == np.isnan(y)).all())}  max|diff|: {np.max(np.abs(x[both] - y[both])) if both.any() else 0:.3e}")
PY
