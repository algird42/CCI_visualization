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


def _apply_labels(a: ad.AnnData, name: str) -> ad.AnnData:
    """Fill celltype from label transfer (scripts/transfer_labels.py) where the source has no labels."""
    f = PROCESSED / "labels" / f"{name}.tsv"
    if not f.exists():
        return a
    lab = pd.read_csv(f, sep="\t", index_col=0).reindex(a.obs_names.astype(str))
    miss = a.obs["celltype"].astype(str).eq(UNASSIGNED).to_numpy() & lab["celltype"].notna().to_numpy()
    ct = a.obs["celltype"].astype(str).to_numpy(dtype=object)
    ct[miss] = lab["celltype"].to_numpy()[miss]
    a.obs["celltype"] = pd.Categorical(ct, categories=VOCAB + [UNASSIGNED])
    a.obs["celltype_source"] = np.where(miss, "label_transfer", "original")
    a.obs["celltype_prob"] = lab["prob"].to_numpy()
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
    return _apply_labels(_finish(a, "haniffa_xenium"), f"haniffa_xenium_{sample_id}")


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
    return _apply_labels(_finish(a, "10x_xenium_skin"), "10x_xenium")


# ---------------------------------------------------------------- GSE162183 psoriasis scRNA (3 + 3)
def load_gse162183() -> ad.AnnData:
    f = PROCESSED / "gse162183.h5ad"
    if f.exists():
        return _apply_labels(ad.read_h5ad(f), "gse162183")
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


# ---------------------------------------------------------------- Castillo 2023 Visium (psoriasis, PsA, healthy)
_CASTILLO_COND = {"Healthy skin": "healthy", "Non-Lesional": "nonlesional", "Lesional": "lesional"}


def load_castillo() -> ad.AnnData:
    """All 30 Visium sections (7 healthy, 23 psoriasis / psoriatic arthritis) from the batch-corrected object.

    Spots hold several cells, so ``celltype`` stays Unassigned; per-spot type fractions come from
    deconvolution later. ``obsm['spatial']`` is in micrometres (spot pitch scaled to 100 um)."""
    f = PROCESSED / "castillo.h5ad"
    if f.exists():
        return ad.read_h5ad(f)
    import scipy.io
    from scipy.spatial import cKDTree

    d = PROCESSED / "castillo" / "psoriasis"  # written by scripts/export_castillo_seurat.R
    X = scipy.io.mmread(d / "counts.mtx").T.tocsr().astype(np.float32)
    genes = (d / "genes.tsv").read_text().split("\n")[: X.shape[1]]
    cells = (d / "barcodes.tsv").read_text().split("\n")[: X.shape[0]]
    meta = pd.read_csv(d / "meta.csv", index_col=0).reindex(cells)
    co = pd.read_csv(d / "coords.csv").drop_duplicates("cell").set_index("cell").reindex(cells)
    xy = co[["col", "row"]].to_numpy(np.float64)
    um = np.full_like(xy, np.nan)
    for img, ix in co.groupby("image_index").indices.items():
        pts = xy[ix]
        dist, _ = cKDTree(pts).query(pts, k=2)
        pitch = np.median(dist[:, 1])  # neighbouring Visium spots are 100 um apart
        um[ix] = pts * (100.0 / pitch)
    a = ad.AnnData(X=X, obs=meta, var=pd.DataFrame(index=genes))
    a.obsm["spatial"] = um.astype(np.float32)
    o = a.obs
    o["sample_id"] = o["sample.id"].astype(str)
    o["donor_id"] = o["sample_id"].str.replace(r"_(R\d|S\d)$", "", regex=True).str.replace(r"_S\d$", "", regex=True)
    o["donor_id"] = o["donor_id"].str.replace("_NON_LES", "").str.replace("_LES", "")
    o["condition"] = o["DISEASE_STATUS"].map(_CASTILLO_COND).fillna("other")
    o["disease"] = np.where(o["SPECIFIC_STATUS"].str.contains("PSA"), "psoriatic_arthritis",
                            np.where(o["SPECIFIC_STATUS"].str.contains("PSO"), "psoriasis", "healthy"))
    o["region"] = o["Spatial.regions"].astype(str)
    a = _finish(a, "castillo_visium")
    a.write_h5ad(f, compression="gzip")
    return a


# ---------------------------------------------------------------- Haniffa scRNA atlas (balanced subset)
_SCRNA_COND = {"Nonlesional": "nonlesional", "Lesional": "lesional", "PostRx": "treated"}


def load_haniffa_scrna(sample_ids: list[str] | None = None) -> ad.AnnData:
    """Balanced scRNA subset (<=100 cells per sample and lvl5 type). Healthy donors -> condition 'healthy'."""
    d = PROCESSED / "haniffa_scrna"
    idx = pd.read_csv(d / "index.tsv", sep="\t")
    if sample_ids is not None:
        idx = idx[idx.sample_id.isin(sample_ids)]
    a = ad.concat([ad.read_h5ad(d / f) for f in idx.file], join="outer", merge="same")
    o = a.obs
    o["donor_id"] = o["sample_id"].astype(str)
    o["disease"] = o["Patient_status"].astype(str).map({"AD": "AD", "Psoriasis": "psoriasis", "Healthy": "healthy"})
    o["condition"] = o["Site_status_simple"].astype(str).map(_SCRNA_COND).fillna("other")
    o.loc[o["disease"] == "healthy", "condition"] = "healthy"
    o["celltype_fine"] = o["lvl5_annotation"].astype(str)
    o["celltype"] = map_haniffa(o["lvl5_annotation"])
    return _finish(a, "haniffa_scrna")


def haniffa_scrna_reference(per_type: int = 3000, seed: int = 0) -> ad.AnnData:
    """Small balanced reference (<= per_type cells per shared type) read lazily, for label transfer.
    The full balanced subset is ~1e9 non-zeros and does not fit in 15 GB RAM with its counts layer."""
    d = PROCESSED / "haniffa_scrna"
    idx = pd.read_csv(d / "index.tsv", sep="\t")
    obs = []
    for f in idx.file:
        b = ad.read_h5ad(d / f, backed="r")
        o = b.obs[["lvl5_annotation"]].copy()
        o["file"] = f
        o["row"] = np.arange(b.n_obs)
        obs.append(o)
        b.file.close()
    obs = pd.concat(obs)
    obs["celltype"] = np.asarray(map_haniffa(obs["lvl5_annotation"]))
    rng = np.random.default_rng(seed)
    pick = np.concatenate([rng.choice(ix, min(per_type, len(ix)), replace=False)
                           for ix in obs.groupby("celltype").indices.values()])
    sel = obs.iloc[np.sort(pick)]
    # Read only X rows straight from HDF5 (CSR): AnnData backed slicing keeps per-file copies of var,
    # layers etc. and grew to >8 GB for 286 files, which froze the laptop once.
    import h5py

    mats, obs_parts, var_names = [], [], None
    for f, g in sel.groupby("file"):
        rows = np.sort(g["row"].to_numpy())
        with h5py.File(d / f, "r") as h:
            x = h["X"]
            indptr = x["indptr"][:]
            data, indices = x["data"], x["indices"]
            pieces_d, pieces_i, ptr = [], [], [0]
            for r in rows:
                s, e = indptr[r], indptr[r + 1]
                pieces_d.append(data[s:e]); pieces_i.append(indices[s:e]); ptr.append(ptr[-1] + e - s)
            n_genes = int(x.attrs["shape"][1])
            mats.append(sp.csr_matrix((np.concatenate(pieces_d).astype(np.float32),
                                       np.concatenate(pieces_i), np.array(ptr)), shape=(len(rows), n_genes)))
            if var_names is None:
                var_names = ad.io.read_elem(h["var"]).index.astype(str)
        obs_parts.append(g.set_index(g["file"].str.replace(".h5ad", "", regex=False) + ":" + g["row"].astype(str))
                         .loc[:, ["lvl5_annotation"]].iloc[np.argsort(g["row"].to_numpy(), kind="stable")])
    a = ad.AnnData(X=sp.vstack(mats, format="csr"), obs=pd.concat(obs_parts), var=pd.DataFrame(index=var_names))
    a.obs["celltype_fine"] = a.obs["lvl5_annotation"].astype(str)
    a.obs["celltype"] = map_haniffa(a.obs["lvl5_annotation"])
    return a
