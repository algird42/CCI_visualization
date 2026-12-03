"""Extract a subset of rows from a huge column-chunked dense AnnData zarr into per-group sparse h5ad files.

The Haniffa web-portal zarrs store X as dense float32 sharded by columns (all rows x 10 genes per inner
chunk), so reading one cell means decompressing a whole gene column. We therefore stream over genes once
(pass 1, spilling a CSR block per gene block to disk) and then assemble each group from those blocks
(pass 2). Peak memory stays around 2-3 GB whatever the number of cells. Both passes are restartable.
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import zarr
from anndata.io import read_elem


def open_obs_var(zarr_path: Path) -> tuple[zarr.Group, pd.DataFrame, pd.DataFrame]:
    g = zarr.open_group(str(zarr_path), mode="r")
    return g, read_elem(g["obs"]), read_elem(g["var"])


def _pass1(X, rows: np.ndarray, tmp: Path, block: int) -> list[tuple[int, int]]:
    n_genes = X.shape[1]
    spans = [(a, min(a + block, n_genes)) for a in range(0, n_genes, block)]
    for i, (a, b) in enumerate(spans):
        out = tmp / f"b{i:04d}"
        if (out / "done").exists():
            continue
        dense = X[:, a:b]  # all rows of this gene block (column chunks are cheap to read whole)
        sub = np.ascontiguousarray(dense[rows])
        del dense
        m = sp.csr_matrix(sub)
        del sub
        out.mkdir(parents=True, exist_ok=True)
        np.save(out / "data.npy", m.data.astype(np.float32))
        np.save(out / "indices.npy", m.indices.astype(np.int16))
        np.save(out / "indptr.npy", m.indptr.astype(np.int64))
        (out / "done").touch()
        print(f"  pass1 block {i + 1}/{len(spans)} genes {a}-{b} nnz {m.nnz:,}", flush=True)
    return spans


def _assemble(tmp: Path, spans, lo: int, hi: int) -> sp.csr_matrix:
    parts = []
    for i, (a, b) in enumerate(spans):
        d = tmp / f"b{i:04d}"
        indptr = np.load(d / "indptr.npy", mmap_mode="r")
        s, e = int(indptr[lo]), int(indptr[hi])
        data = np.array(np.load(d / "data.npy", mmap_mode="r")[s:e])
        idx = np.array(np.load(d / "indices.npy", mmap_mode="r")[s:e], dtype=np.int32)
        ptr = np.array(indptr[lo : hi + 1]) - s
        parts.append(sp.csr_matrix((data, idx, ptr), shape=(hi - lo, b - a)))
    return sp.hstack(parts, format="csr")


def extract_groups(
    zarr_path: Path,
    obs_mask: np.ndarray,
    group_col: str,
    out_dir: Path,
    obs_cols: list[str] | None = None,
    obsm_keys: tuple[str, ...] = ("spatial",),
    block: int = 100,
    keep_tmp: bool = False,
) -> pd.DataFrame:
    """Write one h5ad per value of ``obs[group_col]`` among rows where ``obs_mask`` is True.

    Returns a summary table (group, n_cells, file)."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    g, obs, var = open_obs_var(zarr_path)
    sel = obs.loc[obs_mask]
    groups = sel[group_col].astype(str)
    order = np.argsort(groups.to_numpy(), kind="stable")
    rows = np.flatnonzero(obs_mask)[order]
    sel = sel.iloc[order]
    groups = groups.iloc[order].to_numpy()

    tmp = out_dir / "_blocks"
    meta = {"zarr": str(zarr_path), "n_rows": int(len(rows)), "group_col": group_col, "block": block}
    if (tmp / "meta.json").exists() and json.loads((tmp / "meta.json").read_text()) != meta:
        shutil.rmtree(tmp)  # different subset: start over
    tmp.mkdir(parents=True, exist_ok=True)
    (tmp / "meta.json").write_text(json.dumps(meta))

    print(f"pass 1: {len(rows):,} rows x {g['X'].shape[1]} genes", flush=True)
    spans = _pass1(g["X"], rows, tmp, block)

    obsm = {k: np.asarray(g["obsm"][k][:])[rows] for k in obsm_keys if k in g["obsm"]}
    if obs_cols is not None:
        sel = sel[[c for c in obs_cols if c in sel.columns]]
    sel = sel.copy()
    for c in sel.columns:  # drop unused categories so small files stay small
        if isinstance(sel[c].dtype, pd.CategoricalDtype):
            sel[c] = sel[c].cat.remove_unused_categories()

    bounds = np.flatnonzero(np.r_[True, groups[1:] != groups[:-1], True])
    summary = []
    for lo, hi in zip(bounds[:-1], bounds[1:]):
        name = groups[lo]
        f = out_dir / f"{_safe(name)}.h5ad"
        if not f.exists():
            X = _assemble(tmp, spans, lo, hi)
            o = sel.iloc[lo:hi].copy()
            for c in o.columns:
                if isinstance(o[c].dtype, pd.CategoricalDtype):
                    o[c] = o[c].cat.remove_unused_categories()
            a = ad.AnnData(X=X, obs=o, var=pd.DataFrame(index=var.index.astype(str)))
            for k, v in obsm.items():
                a.obsm[k] = v[lo:hi]
            a.layers["counts"] = a.X.copy()
            part = f.with_suffix(".h5ad.part")
            a.write_h5ad(part, compression="gzip")
            part.replace(f)
        summary.append({group_col: name, "n_cells": int(hi - lo), "file": f.name})
    summary = pd.DataFrame(summary)
    summary.to_csv(out_dir / "index.tsv", sep="\t", index=False)
    if not keep_tmp:
        shutil.rmtree(tmp)
    return summary


def _safe(s: str) -> str:
    return "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in s)
