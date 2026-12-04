"""Stage 4, layer 2: per-keratinocyte training table for the cell-response model.

For every Haniffa Xenium section:
  * the same ligand-field model as the Studio page (web/studio/index.html, FL / simulate): 7 cytokines,
    steady state of D lap(c) - k c - u(x) c + s(x) = 0 on an 8 um grid, no-flux edges, IL-23 -> T-cell
    activation cascade; gives receptor occupancy x/(1+x) of IL-17, IL-22, TNF, IL-13 at each keratinocyte;
  * neighbourhood features for a small graph model: mean one-hot cell type and log1p ligand counts of
    neighbours, kernel exp(-d/20) within 40 um and exp(-d/60) within 150 um;
  * the target: measured keratinocyte inflammation score (same 8 genes and the same scale as the page:
    raw / q, q = 99th percentile over the KC of the six exported windows, capped at 1).
Keratinocytes are subsampled to at most 4000 per section. Writes data/processed/response/features.parquet
(one row per sampled KC) and meta.json.
"""
import json
import re
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.linalg import cg
from scipy.spatial import cKDTree

sys.path.insert(0, "src")
sys.path.insert(0, "scripts")
from cci import ROOT  # noqa: E402
from cci.celltypes import cci_group  # noqa: E402
from cci.io import load_haniffa_xenium  # noqa: E402
import export_studio_tissue as est  # noqa: E402

OUT = ROOT / "data" / "processed" / "response"
SCORE_GENES = est.SCORE_GENES
LIGANDS = est.LIGANDS
G2T = {"KC_basal": "KCb", "KC_suprabasal": "KCs", "KC_appendage": "APP", "Melanocyte": "MEL", "Fibroblast": "FIB",
       "Endothelial": "END", "Pericyte_SMC": "PER", "Schwann_neural": "SCH", "T_TRM": "TH17", "Treg": "T",
       "T_other": "T", "ILC_NK": "NK", "B_plasma": "B", "DC": "DC", "LC": "DC", "Mono_Mac": "MAC",
       "Mast_cell": "MAST", "Neutrophil": "NEU"}
TYPES = ["KCb", "KCs", "APP", "MEL", "FIB", "END", "PER", "SCH", "TH17", "T", "NK", "B", "DC", "MAC", "MAST", "NEU", "OTH"]
# --- must match the page (FL, BASE, UPT, kh, gates) ---
FL = [
    dict(id="IL23", genes=["IL23A"], src={"DC": 1, "MAC": .3}, rcv=["TH17", "T"]),
    dict(id="IL17", base=0, genes=["IL17A", "IL17F"], src={"TH17": 1, "T": .3, "NK": .3}, gate=1, rcv=["KCb", "KCs"]),
    dict(id="IL22", base=0, genes=["IL22"], src={"TH17": .6, "T": .3, "NK": .4}, gate=1, rcv=["KCb", "KCs"]),
    dict(id="TNF", base=.1, genes=["TNF"], src={"DC": .6, "MAC": .6, "TH17": .3, "T": .2}, gate=1, rcv=["KCb", "KCs"]),
    dict(id="IL13", base=0, genes=["IL13", "IL4"], src={"TH17": .6, "T": .4, "MAST": .5, "NK": .3}, gate=1, rcv=["KCb", "KCs"]),
]
GH, BASE, UPT, LAM, TGATE = 8.0, .3, .08, 50.0, ["TH17", "T", "NK"]
MAXKC = 4000
sig = lambda z: 1 / (1 + np.exp(-z))  # noqa: E731
occ = lambda x: x / (1 + x)  # noqa: E731


def lap(nx, ny):
    """No-flux 5-point operator: (number of neighbours) on the diagonal, -1 to each neighbour."""
    idx = np.arange(nx * ny).reshape(ny, nx)
    rows, cols = [], []
    for a, b in [(idx[:, :-1], idx[:, 1:]), (idx[:-1, :], idx[1:, :])]:
        rows += [a.ravel(), b.ravel()]
        cols += [b.ravel(), a.ravel()]
    r, c = np.concatenate(rows), np.concatenate(cols)
    A = sp.csr_matrix((-np.ones(len(r)), (r, c)), shape=(nx * ny, nx * ny))
    deg = -np.asarray(A.sum(1)).ravel()
    return A + sp.diags(deg)


def solve(L, src, upt, lam):
    A = (L + sp.diags((GH / lam) ** 2 + upt)).tocsr()
    M = sp.diags(1 / A.diagonal())
    c, _ = cg(A, src, M=M, rtol=1e-7, maxiter=3000)
    return c


def unit_level(lam):
    nx = ny = 61
    src = np.zeros(nx * ny); src[30 * nx + 30] = 1
    c = solve(lap(nx, ny), src, np.zeros(nx * ny), lam)
    d = 30 / GH; i0 = int(d); t = d - i0
    return c[30 * nx + 30 + i0] * (1 - t) + c[30 * nx + 30 + i0 + 1] * t


def donor_of(s):
    m = re.search(r"(BK\d+|CE\d+|Healthy\d)", s)
    return m.group(1) if m else s


def q_from_windows():
    """Recompute the page's score scale (99th percentile of raw score over the exported windows' KC)."""
    vals = []
    for _sid, sample in est.SECTIONS:
        a = load_haniffa_xenium(sample)
        g = np.asarray(cci_group(a.obs["celltype"], a.obs["celltype_fine"]).astype(str))
        xy = np.asarray(a.obsm["spatial"], float)
        b = est.best_window(xy, g)
        _, x0, y0, w, h = b
        m = (xy[:, 0] >= x0) & (xy[:, 0] < x0 + w) & (xy[:, 1] >= y0) & (xy[:, 1] < y0 + h) & np.isin(g, list(est.KC))
        vals.append(raw_score(a, m))
    return float(np.quantile(np.concatenate(vals), .99))


def raw_score(a, m):
    X = sp.csr_matrix(a.X[m]).astype(np.float32)
    lib = np.asarray(X.sum(1)).ravel(); lib[lib == 0] = 1
    vi = {v: i for i, v in enumerate(a.var_names)}
    return np.asarray(np.log1p(sp.diags(100 / lib) @ X[:, [vi[x] for x in SCORE_GENES]]).mean(1)).ravel()


def section(sample, q, U, rng):
    a = load_haniffa_xenium(sample)
    g = np.asarray(cci_group(a.obs["celltype"], a.obs["celltype_fine"]).astype(str))
    fine = a.obs["celltype_fine"].astype(str).to_numpy()
    g = np.where(fine == "Neutrophil", "Neutrophil", g)
    ty = np.array([G2T.get(x, "OTH") for x in g])
    kc = np.isin(ty, ["KCb", "KCs"])
    if kc.sum() < 200:
        return None
    xy = np.asarray(a.obsm["spatial"], float)
    xy = xy - xy.min(0) + 2 * GH
    nx, ny = int(xy[:, 0].max() / GH) + 3, int(xy[:, 1].max() / GH) + 3
    vox = np.clip(np.rint(xy[:, 1] / GH), 0, ny - 1).astype(int) * nx + np.clip(np.rint(xy[:, 0] / GH), 0, nx - 1).astype(int)
    X = sp.csc_matrix(a.X).astype(np.float32)
    vi = {v: i for i, v in enumerate(a.var_names)}
    cnt = {gname: X[:, vi[gname]].toarray().ravel() for gname in LIGANDS}
    L = lap(nx, ny)
    N = nx * ny
    aT = np.zeros(len(ty))
    occs = {}
    for f in FL:
        s = np.zeros(len(ty))
        for t, wt in f["src"].items():
            m = ty == t
            v = wt * (f.get("base", BASE) + sum(cnt[gn][m] for gn in f["genes"]))
            if f.get("gate") and t in TGATE:
                v = v * (.2 + .8 * aT[m])
            s[m] = v
        src = np.bincount(vox, weights=s, minlength=N)
        upt = np.bincount(vox, weights=UPT * np.isin(ty, f["rcv"]), minlength=N)
        c = solve(L, src, upt, LAM) / (U * f.get("kh", 3))
        x = c[vox]
        occs[f["id"]] = occ(x)
        if f["id"] == "IL23":
            aT = np.where(np.isin(ty, TGATE), sig(4 * (occ(x) - .4)), 0)
    # sampled KC targets
    idx = np.nonzero(kc)[0]
    if len(idx) > MAXKC:
        idx = np.sort(rng.choice(idx, MAXKC, replace=False))
    y = np.minimum(1, raw_score(a, idx) / q)
    # neighbourhood features
    tree = cKDTree(xy)
    onehot = (ty[:, None] == np.array(TYPES)[None, :]).astype(np.float32)
    lig = np.log1p(np.stack([cnt[gn] for gn in LIGANDS], 1)).astype(np.float32)
    F = np.concatenate([onehot, lig], 1)
    feats = {}
    for name, r, sc in [("n1", 40, 20), ("n2", 150, 60)]:
        nb = tree.query_ball_point(xy[idx], r)
        out = np.zeros((len(idx), F.shape[1]), np.float32)
        for k, (i, js) in enumerate(zip(idx, nb)):
            js = np.array([j for j in js if j != i])
            if len(js) == 0:
                continue
            w = np.exp(-np.hypot(*(xy[js] - xy[i]).T) / sc)
            out[k] = (w[:, None] * F[js]).sum(0) / w.sum()
        cols = [f"{name}_{t}" for t in TYPES] + [f"{name}_{gn}" for gn in LIGANDS]
        feats.update({c: out[:, j] for j, c in enumerate(cols)})
    o = a.obs
    df = pd.DataFrame({
        "sample_id": sample, "donor": donor_of(sample), "condition": str(o["condition"].iloc[0]),
        "disease": str(o["disease"].iloc[0]), "response": str(o["response"].iloc[0]) if "response" in o else "",
        "x": xy[idx, 0], "y_um": xy[idx, 1], "suprabasal": (ty[idx] == "KCs").astype(np.int8), "score": y,
        **{f"occ_{k}": v[idx] for k, v in occs.items()}, **feats})
    return df


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    q = q_from_windows()
    U = unit_level(LAM)
    print("q", q, "U", U, flush=True)
    meta = pd.read_csv(ROOT / "data" / "processed" / "haniffa_xenium" / "sections.tsv", sep="\t")
    parts = []
    for s in meta["sample_id"]:
        try:
            df = section(s, q, U, rng)
        except Exception as e:  # noqa: BLE001
            print("skip", s, e, flush=True)
            continue
        if df is None:
            print("skip", s, "few KC", flush=True)
            continue
        parts.append(df)
        print(s, len(df), df["condition"].iloc[0], df["disease"].iloc[0], round(float(df["score"].mean()), 3),
              {k: round(float(df[f"occ_{k}"].mean()), 3) for k in ["IL17", "IL22", "TNF", "IL13"]}, flush=True)
    pd.concat(parts).to_parquet(OUT / "features.parquet")
    (OUT / "meta.json").write_text(json.dumps({"q": q, "U": U, "lam": LAM, "grid_um": GH}, indent=1))


if __name__ == "__main__":
    main()
