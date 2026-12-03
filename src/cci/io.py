"""Loaders: every dataset -> AnnData with raw counts in .X and layers['counts'], and a common obs schema.

Common obs columns (filled where the source has them):
    dataset, sample_id, donor_id, condition, disease, celltype (shared VOCAB), celltype_fine
Spatial data carry obsm['spatial'] in micrometres.

Condition vocabulary: healthy | nonlesional | lesional | treated | other.
"""
from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import PROCESSED, RAW
from .celltypes import UNASSIGNED, VOCAB, map_haniffa

CONDITIONS = ["healthy", "nonlesional", "lesional", "treated", "other"]

# Haniffa Site_status -> condition
_HANIFFA_SITE = {
    "Healthy": "healthy",
    "Non-lesional": "nonlesional", "Psoriasis_replicate_non-lesional": "nonlesional",
    "Lesional": "lesional", "3D_Lesional_baseline": "lesional", "Psoriasis_replicate_Lesional": "lesional",
    "Relapse": "lesional",
    "Week 12": "treated", "3D_Week12": "treated", "Week 8 Psoriasis": "treated", "PostRx": "treated",
    "Psoriasis_replicate_PostRx": "treated", "PostRx-Lesional Dupilumab (16 wk)": "treated",
    "PostRx-Lesional Dupilumab (1 yr)": "treated",
}
_HANIFFA_DISEASE = {"AD": "AD", "3d_Lesional_baseline": "AD", "3d_Week12": "AD", "relapse": "AD",
                    "Psoriasis": "psoriasis", "Healthy": "healthy"}


def _finish(a: ad.AnnData, dataset: str) -> ad.AnnData:
    a.obs["dataset"] = dataset
    for c in ["sample_id", "donor_id", "condition", "disease", "celltype", "celltype_fine"]:
        if c not in a.obs:
            a.obs[c] = UNASSIGNED if c.startswith("celltype") else "unknown"
    a.obs["condition"] = pd.Categorical(a.obs["condition"].astype(str), categories=CONDITIONS + ["unknown"])
    if not isinstance(a.obs["celltype"].dtype, pd.CategoricalDtype):
        a.obs["celltype"] = pd.Categorical(a.obs["celltype"].astype(str), categories=VOCAB + [UNASSIGNED])
    if "counts" not in a.layers:
        a.layers["counts"] = a.X.copy()
    a.var_names_make_unique()
    return a


# ---------------------------------------------------------------- Haniffa Xenium 5k (per section)
def haniffa_xenium_index() -> pd.DataFrame:
    """One row per Xenium section with condition, disease and cell count."""
    d = PROCESSED / "haniffa_xenium"
    idx = pd.read_csv(d / "index.tsv", sep="\t")
    meta = pd.read_csv(d / "sections.tsv", sep="\t") if (d / "sections.tsv").exists() else None
    return idx.merge(meta, on="sample_id", how="left") if meta is not None else idx


def load_haniffa_xenium(sample_id: str) -> ad.AnnData:
    a = ad.read_h5ad(PROCESSED / "haniffa_xenium" / f"{_safe(sample_id)}.h5ad")
    o = a.obs
    o["donor_id"] = o["Sanger patient ID"].astype(str)
    o["condition"] = o["Site_status"].astype(str).map(_HANIFFA_SITE).fillna("other")
    o["disease"] = o["Patient_status"].astype(str).map(_HANIFFA_DISEASE).fillna("other")
    o.loc[o["Site_status"].astype(str).str.startswith("Psoriasis_replicate"), "disease"] = "psoriasis"
    o["celltype_fine"] = o["lvl5_annotation"].astype(str)
    o["celltype"] = map_haniffa(o["lvl5_annotation"], o["niche19"])
    a.obsm["spatial"] = np.asarray(a.obsm["spatial"], dtype=np.float32)
    return _finish(a, "haniffa_xenium")


# ---------------------------------------------------------------- 10x Xenium human skin preview
def load_10x_xenium() -> ad.AnnData:
    """282-gene panel, melanoma FFPE section. No cell-type labels (annotated later by label transfer)."""
    import scanpy as sc

    d = RAW / "xenium_10x_hskin_melanoma" / "outs"
    a = sc.read_10x_h5(d / "cell_feature_matrix.h5")
    cells = pd.read_parquet(d / "cells.parquet")
    cells["cell_id"] = cells["cell_id"].astype(str)
    cells = cells.set_index("cell_id").reindex(a.obs_names.astype(str))
    a.obs = cells
    a.obsm["spatial"] = cells[["x_centroid", "y_centroid"]].to_numpy(np.float32)
    a.obs["sample_id"] = "10x_hSkin_melanoma"
    a.obs["donor_id"] = "10x_hSkin_melanoma"
    a.obs["condition"] = "other"
    a.obs["disease"] = "melanoma"
    a.X = sp.csr_matrix(a.X, dtype=np.float32)
    return _finish(a, "10x_xenium_skin")


# ---------------------------------------------------------------- GSE162183 psoriasis scRNA (3 + 3)
def load_gse162183() -> ad.AnnData:
    f = PROCESSED / "gse162183.h5ad"
    if f.exists():
        return ad.read_h5ad(f)
    src = RAW / "GSE162183_psoriasis_scrna" / "GSE162183_Raw_gene_counts_matrix.tab.gz"
    chunks = []
    reader = pd.read_csv(src, sep="\t", index_col=0, chunksize=2000, dtype={0: str})
    genes = []
    for ch in reader:  # genes x cells, read 2000 genes at a time to keep memory low
        genes.extend(ch.index.astype(str))
        chunks.append(sp.csr_matrix(ch.to_numpy(np.float32).T))
        cells = ch.columns
    X = sp.hstack(chunks, format="csr")
    a = ad.AnnData(X=X, obs=pd.DataFrame(index=cells.astype(str)), var=pd.DataFrame(index=genes))
    s = a.obs_names.str.split("_").str[0]  # Ctrl1..3 / Psor1..3
    a.obs["sample_id"] = s
    a.obs["donor_id"] = s
    a.obs["condition"] = np.where(s.str.startswith("Psor"), "lesional", "healthy")
    a.obs["disease"] = np.where(s.str.startswith("Psor"), "psoriasis", "healthy")
    a = _finish(a, "gse162183")
    f.parent.mkdir(parents=True, exist_ok=True)
    a.write_h5ad(f, compression="gzip")
    return a


def _safe(s: str) -> str:
    return "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in s)
