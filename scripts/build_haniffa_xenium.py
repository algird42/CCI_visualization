"""Haniffa Xenium 5k (1.67M cells) -> one sparse h5ad per section in data/processed/haniffa_xenium/.
Restartable; ~1 pass over the 3 GB zarr. Run: python -I scripts/build_haniffa_xenium.py"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cci import RAW, PROCESSED
from cci.zarr_rows import extract_groups, open_obs_var

Z = RAW / "haniffa2026_spatial_skin_atlas/combined/adata_combined_inc_relapse_webportal.zarr"
COLS = ["sample_id", "Sanger patient ID", "Patient_status", "Site_status", "Site_status2", "Timepoint2",
        "disease_overall", "response", "lvl0", "lvl1_new", "lvl5_annotation", "niche19", "cell_id"]
_, obs, _ = open_obs_var(Z)
mask = (obs["tech"] == "xenium").to_numpy()
s = extract_groups(Z, mask, "sample_id", PROCESSED / "haniffa_xenium", obs_cols=COLS)
print(s.n_cells.describe())
