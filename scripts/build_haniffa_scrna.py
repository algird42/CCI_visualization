"""Haniffa scRNA atlas (1.73M cells x 32,732 genes, dense zarr) -> balanced subset, one h5ad per sample
in data/processed/haniffa_scrna/. Keeps healthy, AD and psoriasis samples (lesional, non-lesional,
post-treatment) and at most CAP cells per (sample, lvl5 type), which keeps rare types whole and
trims the abundant ones. Restartable. Run: python -I scripts/build_haniffa_scrna.py"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cci import RAW, PROCESSED
from cci.zarr_rows import extract_groups, open_obs_var

CAP = 100
Z = RAW / "haniffa2026_spatial_skin_atlas/scrna/adata_scrna_webportal.zarr"
g, obs, _ = open_obs_var(Z)
keep = obs["Patient_status"].isin(["AD", "Psoriasis", "Healthy"]).to_numpy()
rng = np.random.default_rng(0)
key = obs["sample_id"].astype(str) + "|" + obs["lvl5_annotation"].astype(str)
mask = np.zeros(len(obs), bool)
for _, ix in key[keep].groupby(key[keep]).indices.items():
    rows = np.flatnonzero(keep)[ix]
    mask[rng.choice(rows, min(CAP, len(rows)), replace=False)] = True
print("selected cells", mask.sum(), "samples", obs.loc[mask, "sample_id"].nunique(), flush=True)
s = extract_groups(Z, mask, "sample_id", PROCESSED / "haniffa_scrna", obsm_keys=("X_scvi",))
print(s.n_cells.describe())
