"""Reference for the Celcomen comparison: how much do neighbours' expressions of the same genes predict a keratinocyte?

Supervised ridge regression from the mean log1p CP-like expression of neighbours (within 15 and 30 um) of the
40 Celcomen genes (27 response genes + 13 cytokine genes) to the cell's 27 standardised response genes.
Same sections, folds and scoring as train_gnn.py / celcomen_compare.py. This is the information Celcomen uses,
fitted directly for prediction; it also shows how much of a cell's state is just shared with its neighbours
(spatial autocorrelation), which a model of cytokine signalling should not be credited for.
Writes data/processed/graphs/nbr_expr_cv.json.
"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.model_selection import GroupKFold

sys.path.insert(0, "src")
from cci import ROOT  # noqa: E402

D = ROOT / "data" / "processed" / "graphs"
G = json.loads((D / "genes.json").read_text())
GENES, PROGRAMS = G["genes"], G["programs"]


def pear(a, b):
    return np.nan if a.std() == 0 or b.std() == 0 else float(np.corrcoef(a, b)[0, 1])


def main():
    idx = pd.read_csv(D / "index.tsv", sep="\t")
    Xs, Ys = [], []
    for r in idx.itertuples():
        z = np.load(D / r.file); E = np.load(D / f"expr_{r.file}")["X"]
        lib = E.sum(1, keepdims=True); lib[lib == 0] = 1
        L = np.log1p(E / lib * 100)
        t = cKDTree(z["xy"]); kc = z["kc"]
        F = []
        for rad in (15, 30):
            nb = t.query_ball_point(z["xy"][kc], rad)
            M = np.zeros((len(kc), L.shape[1]), np.float32)
            for k, (i, js) in enumerate(zip(kc, nb)):
                js = [j for j in js if j != i]
                if js:
                    M[k] = L[js].mean(0)
            F.append(M)
        Xs.append(np.concatenate(F + [(z["type"][kc] == G["types"].index("KCs"))[:, None].astype(np.float32)], 1))
        Ys.append(z["Y"].astype(np.float32))
    pred, Zs = [None] * len(Xs), [None] * len(Xs)
    for tr, te in GroupKFold(5).split(idx, groups=idx["donor"]):
        Ytr = np.concatenate([Ys[i] for i in tr]); mu, sd = Ytr.mean(0), Ytr.std(0) + 1e-6
        X = np.concatenate([Xs[i] for i in tr]); X1 = np.c_[X, np.ones(len(X))]
        W = np.linalg.solve(X1.T @ X1 + np.eye(X1.shape[1]), X1.T @ ((Ytr - mu) / sd))
        for i in te:
            pred[i] = np.c_[Xs[i], np.ones(len(Xs[i]))] @ W; Zs[i] = (Ys[i] - mu) / sd
    Z, P = np.concatenate(Zs), np.concatenate(pred)
    sec = np.concatenate([np.full(len(y), j) for j, y in enumerate(Ys)])
    gr = [pear(Z[:, j], P[:, j]) for j in range(len(GENES))]
    res = {"gene_r_mean": round(float(np.nanmean(gr)), 3), "programs": {}}
    for p, gs in PROGRAMS.items():
        j = [GENES.index(g) for g in gs]; a, b = Z[:, j].mean(1), P[:, j].mean(1)
        sm = np.array([[a[sec == k].mean(), b[sec == k].mean()] for k in range(len(Ys))])
        res["programs"][p] = {"r": round(pear(a, b), 3), "section_r": round(pear(sm[:, 0], sm[:, 1]), 3),
                              "within_r": round(float(np.nanmedian([pear(a[sec == k], b[sec == k]) for k in range(len(Ys))])), 3)}
    (D / "nbr_expr_cv.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
