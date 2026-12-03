"""Visium deconvolution with cell2location: per-spot abundance of the 16 shared cell types in
Castillo 2023 (30 sections), using signatures learnt from the Haniffa scRNA atlas.
CPU only. Run through scripts/run_limited.sh. Outputs data/processed/castillo_c2l.h5ad and
reports/castillo_celltype_fractions.tsv (mean fraction per section)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd, torch
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cci import PROCESSED, ROOT
from cci.io import haniffa_scrna_reference, load_castillo
from cci.celltypes import UNASSIGNED
import cell2location
from cell2location.models import Cell2location

torch.set_num_threads(8)
out = PROCESSED / "c2l"; out.mkdir(parents=True, exist_ok=True)
sig_f = out / "signatures.tsv"

if not sig_f.exists():
    # Signatures = mean expression per shared type (library-size normalised counts). cell2location's
    # RegressionModel is better but took ~3 h for the reference alone on this CPU-only laptop.
    import scipy.sparse as sp
    ref = haniffa_scrna_reference(per_type=2000)
    ref = ref[ref.obs.celltype.astype(str) != UNASSIGNED].copy()
    X = sp.csr_matrix(ref.X)
    lib = np.asarray(X.sum(1)).ravel()
    X = sp.diags(np.median(lib) / lib) @ X
    types = ref.obs.celltype.astype(str).to_numpy()
    names = sorted(set(types))
    mean = np.vstack([np.asarray(X[types == t].mean(0)).ravel() for t in names]).T  # genes x types
    sig = pd.DataFrame(mean, index=ref.var_names, columns=names)
    # marker genes: top 200 per type by fold change over the mean of the other types
    other = (sig.sum(1).to_numpy()[:, None] - sig.to_numpy()) / (len(names) - 1)
    fc = np.log2((sig.to_numpy() + 1e-3) / (other + 1e-3))
    keep = set()
    for j in range(len(names)):
        ok = np.flatnonzero(sig.iloc[:, j].to_numpy() > 0.05)
        keep.update(sig.index[ok[np.argsort(fc[ok, j])[::-1][:200]]])
    keep = [g for g in sig.index if g in keep and not g.startswith("MT-")]
    sig = sig.loc[keep]
    sig.to_csv(sig_f, sep="\t")
    print("signatures", sig.shape, flush=True)

sig = pd.read_csv(sig_f, sep="\t", index_col=0)
vis = load_castillo()
vis = vis[:, vis.var_names.intersection(sig.index)].copy()
mt = vis.var_names.str.startswith("MT-")
vis = vis[:, ~mt].copy()
sig = sig.loc[vis.var_names]
print("visium", vis.shape, flush=True)
Cell2location.setup_anndata(vis, batch_key="sample_id")
m = Cell2location(vis, cell_state_df=sig, N_cells_per_location=10, detection_alpha=20)
m.train(max_epochs=5000, batch_size=None, train_size=1, accelerator="cpu")
vis = m.export_posterior(vis, sample_kwargs={"num_samples": 500, "batch_size": m.adata.n_obs})
ab = vis.obsm["q05_cell_abundance_w_sf"].copy()
ab.columns = [c.replace("q05cell_abundance_w_sf_", "") for c in ab.columns]
frac = ab.div(ab.sum(1), axis=0)
for c in frac.columns:
    vis.obs[f"frac_{c}"] = frac[c].to_numpy()
vis.obsm["celltype_abundance"] = ab.to_numpy()
vis.uns["celltype_abundance_names"] = list(ab.columns)
vis.write_h5ad(PROCESSED / "castillo_c2l.h5ad", compression="gzip")
rep = frac.groupby([vis.obs.sample_id, vis.obs.disease, vis.obs.condition], observed=True).mean().round(3)
rep.to_csv(ROOT / "reports/castillo_celltype_fractions.tsv", sep="\t")
print(rep.groupby(level=["disease", "condition"]).mean().round(3).to_string(), flush=True)
