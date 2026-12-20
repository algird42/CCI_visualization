"""Export real Haniffa Xenium windows for the SkinSignal Perturbation Studio page.

For each chosen section, finds a 1000 x 560 um window (either orientation, rotated so the
epidermis sits on top) rich in immune cells next to epidermis, and writes the cells with their
CCI group to web/studio/data/<id>.json: {id, sample_id, condition, disease, width, height, cells:[[x,y,g],...]}
where g indexes the groups list. Coordinates are um relative to the window.

Also per cell: "score" = measured keratinocyte inflammation score (KC only, else null): mean log-normalised
expression of genes most raised in lesional vs non-lesional KC in the Xenium 5k panel (SERPINB4, DEFB4A,
TYMP, ZC3H12A, A2ML1, MX1, TGM1, SGK1; psoriasis pseudobulk, 8 vs 16 sections), scaled so the 99th
percentile over all exported KC = 1. And "expr" = raw counts of key ligands, sparse {gene: [[cell, count]]}.
"""
import json
import sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, "src")
from cci import ROOT  # noqa: E402
from cci.celltypes import cci_group  # noqa: E402
from cci.io import load_haniffa_xenium  # noqa: E402

SECTIONS = [  # (short id, sample_id)
    ("PSO-L-CE5", "Lesional_CE5-SKI-28-FO-1-S22-A1"),
    ("PSO-NL-CE5", "Baseline_never_CE5-SKI-27-FO-2-S22-C1"),
    ("PSO-L-CE4", "Lesional_CE4-SKI-27-FO-4-S22-A2"),
    ("HEALTHY-1", "Healthy1"),
    ("AD-L-BK22", "BK22_Lesional Baseline"),
    ("AD-NL-BK22", "BK22_Non-lesional Baseline"),
]
W, H, STEP = 1000, 560, 100
KC = {"KC_basal", "KC_suprabasal"}
IMM = {"T_TRM", "Treg", "T_other", "DC", "LC", "Mono_Mac", "ILC_NK", "Mast_cell", "B_plasma"}
SCORE_GENES = ["SERPINB4", "DEFB4A", "TYMP", "ZC3H12A", "A2ML1", "MX1", "TGM1", "SGK1"]
LIGANDS = ["IL17A", "IL17F", "IL22", "IL13", "IL4", "IL31", "TNF", "IFNG", "IL23A", "CCL20", "TSLP", "CCL17"]
OUT = ROOT / "web" / "studio" / "data"


def best_window(xy, g):
    kc = np.isin(g, list(KC))
    imm = np.isin(g, list(IMM))
    best = None
    lo, hi = xy.min(0), xy.max(0)
    for w, h in [(W, H), (H, W)]:
        for x0 in np.arange(lo[0], max(lo[0] + 1, hi[0] - w), STEP):
            mx = (xy[:, 0] >= x0) & (xy[:, 0] < x0 + w)
            for y0 in np.arange(lo[1], max(lo[1] + 1, hi[1] - h), STEP):
                m = mx & (xy[:, 1] >= y0) & (xy[:, 1] < y0 + h)
                n = m.sum()
                if n < 1500:
                    continue
                fk = kc[m].mean()
                if not 0.2 <= fk <= 0.6:
                    continue
                score = imm[m].sum() * (1 - abs(fk - 0.4))
                if best is None or score > best[0]:
                    best = (score, x0, y0, w, h)
    return best


def orient(p, g):
    """Rotate/flip (multiples of 90 deg) so the window is W x H and KC sit at the top (small y)."""
    kc = np.isin(g, list(KC))
    cands = []
    for k in range(4):
        q = p.copy()
        for _ in range(k):
            q = np.c_[q[:, 1], -q[:, 0]]
        q -= q.min(0)
        if q[:, 0].max() > q[:, 1].max():  # landscape
            cands.append(q)
    return min(cands, key=lambda q: q[kc, 1].mean()), g


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    meta, recs = [], []
    for sid, sample in SECTIONS:
        a = load_haniffa_xenium(sample)
        g = np.asarray(cci_group(a.obs["celltype"], a.obs["celltype_fine"]).astype(str))
        fine = a.obs["celltype_fine"].astype(str).to_numpy()
        g = np.where(fine == "Neutrophil", "Neutrophil", g)
        xy = np.asarray(a.obsm["spatial"], dtype=float)
        b = best_window(xy, g)
        if b is None:
            print("no window", sample)
            continue
        _, x0, y0, w, h = b
        m = (xy[:, 0] >= x0) & (xy[:, 0] < x0 + w) & (xy[:, 1] >= y0) & (xy[:, 1] < y0 + h)
        p, gg = orient(xy[m] - [x0, y0], g[m])
        X = sp.csr_matrix(a.X[m]).astype(np.float32)
        lib = np.asarray(X.sum(1)).ravel(); lib[lib == 0] = 1
        vi = {v: i for i, v in enumerate(a.var_names)}
        sc = np.asarray(np.log1p(sp.diags(100 / lib) @ X[:, [vi[x] for x in SCORE_GENES]]).mean(1)).ravel()
        expr = {}
        for gname in LIGANDS:
            col = X[:, vi[gname]].toarray().ravel()
            nz = np.nonzero(col)[0]
            expr[gname] = [[int(i), int(col[i])] for i in nz]
        groups = sorted(set(gg))
        gi = {k: i for i, k in enumerate(groups)}
        cells = [[round(float(x), 1), round(float(y), 1), gi[t]] for (x, y), t in zip(p, gg)]
        rec = {"id": sid, "sample_id": sample, "condition": str(a.obs["condition"].iloc[0]),
               "disease": str(a.obs["disease"].iloc[0]), "width": W, "height": H,
               "window_origin_um": [float(x0), float(y0)], "groups": groups, "cells": cells,
               "score_genes": SCORE_GENES, "_score": sc, "_kc": np.isin(gg, list(KC)), "expr": expr}
        rec["receptors"] = {
            gene: np.flatnonzero(X[:, vi[gene]].toarray().ravel() > 0).tolist()
            for gene in ("IL17RA", "IL22RA1", "TNFRSF1A") if gene in vi
        }
        recs.append(rec)
        counts = {k: int((gg == k).sum()) for k in groups}
        meta.append({"id": sid, "sample_id": sample, "condition": rec["condition"], "disease": rec["disease"],
                     "n_cells": len(cells), "counts": counts})
        print(sid, len(cells), counts, flush=True)
    q = np.quantile(np.concatenate([r["_score"][r["_kc"]] for r in recs]), 0.99)
    for r in recs:
        sc, kc = r.pop("_score"), r.pop("_kc")
        r["score"] = [round(float(min(1, v / q)), 3) if k else None for v, k in zip(sc, kc)]
        (OUT / f"{r['id']}.json").write_text(json.dumps(r, separators=(",", ":")))
    (OUT / "sections.json").write_text(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
