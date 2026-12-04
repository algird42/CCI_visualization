"""Add measured keratinocyte response programs to the Studio section JSONs (web/studio/data/<id>.json).

For each exported window (same cells and order as export_studio_tissue.py) and each program of the GNN
(IL-17, TNF / NF-kB, IFN, type 2): mean of the program's genes, log1p CP100 standardised with the GNN's
training mean / sd (web/studio/data/gnn_model.json), for keratinocytes; null for other cells.
Writes "prog": {program: [...]} into each section JSON.
"""
import json
import sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, "src")
sys.path.insert(0, "scripts")
from cci import ROOT  # noqa: E402
from cci.celltypes import cci_group  # noqa: E402
from cci.io import load_haniffa_xenium  # noqa: E402
import export_studio_tissue as est  # noqa: E402

WEB = ROOT / "web" / "studio" / "data"


def main():
    M = json.loads((WEB / "gnn_model.json").read_text())
    genes, mu, sd = M["genes"], np.array(M["mu"]), np.array(M["sd"])
    for sid, sample in est.SECTIONS:
        f = WEB / f"{sid}.json"
        if not f.exists():
            continue
        rec = json.loads(f.read_text())
        a = load_haniffa_xenium(sample)
        g = np.asarray(cci_group(a.obs["celltype"], a.obs["celltype_fine"]).astype(str))
        fine = a.obs["celltype_fine"].astype(str).to_numpy()
        g = np.where(fine == "Neutrophil", "Neutrophil", g)
        xy = np.asarray(a.obsm["spatial"], dtype=float)
        x0, y0 = rec["window_origin_um"]
        w, h = est.best_window(xy, g)[3:]
        m = (xy[:, 0] >= x0) & (xy[:, 0] < x0 + w) & (xy[:, 1] >= y0) & (xy[:, 1] < y0 + h)
        assert m.sum() == len(rec["cells"]), (sid, m.sum(), len(rec["cells"]))
        X = sp.csr_matrix(a.X[m]).astype(np.float32)
        lib = np.asarray(X.sum(1)).ravel(); lib[lib == 0] = 1
        vi = {v: i for i, v in enumerate(a.var_names)}
        Z = (np.log1p((sp.diags(100 / lib) @ X[:, [vi[x] for x in genes]]).toarray()) - mu) / sd
        kc = np.isin(g[m], list(est.KC))
        rec["prog"] = {p: [round(float(v), 2) if k else None for v, k in zip(Z[:, [genes.index(x) for x in gs]].mean(1), kc)]
                       for p, gs in M["programs"].items()}
        f.write_text(json.dumps(rec, separators=(",", ":")))
        print(sid, {p: round(float(np.mean([v for v in vs if v is not None])), 2) for p, vs in rec["prog"].items()}, flush=True)


if __name__ == "__main__":
    main()
