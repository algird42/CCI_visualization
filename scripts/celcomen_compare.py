"""Stage 4, layer 2 (v2): Celcomen on the same sections, folds and targets as train_gnn.py.

Celcomen (Teichmann lab, ICLR 2025; official package `celcomen`) learns a symmetric gene-to-gene interaction
matrix between neighbouring cells (G2G, a GCN layer) and inside a cell (intra), from expression alone.
Genes here: the 27 keratinocyte response genes + 13 cytokine genes (the ligands of the field model).
Preprocessing and graph as in the package's data reader (x / sum(x^2) per cell, cells closer than 15 um).
Prediction for a held-out keratinocyte: the mean-field direction of its expression given its neighbours,
h_i = G2G-message from neighbours (conv1 without self loops); the response genes are read from h_i and scored
like the GNN (Pearson r per gene and per program on standardised log1p CP100).
Note: Celcomen sees the neighbours' expression of the same response genes, so it partly predicts a cell
from the similar state of its neighbours; the GNN only sees cell types and cytokine fields.
Writes data/processed/graphs/celcomen_cv.json.
"""
import json
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from scipy.spatial import cKDTree
from sklearn.model_selection import GroupKFold
from torch_geometric.data import Data
from torch_geometric.loader import DataLoader

sys.path.insert(0, "src")
sys.path.insert(0, "scripts")
from cci import ROOT  # noqa: E402
from cci.io import load_haniffa_xenium  # noqa: E402
from celcomen.models.celcomen import celcomen  # noqa: E402
from celcomen.training_plan.train import train  # noqa: E402

torch.set_num_threads(8)
D = ROOT / "data" / "processed" / "graphs"
G = json.loads((D / "genes.json").read_text())
GENES, PROGRAMS = G["genes"], G["programs"]
LIG = ["IL17A", "IL17F", "IL22", "IL13", "IL4", "IL31", "TNF", "IFNG", "IL23A", "CCL20", "TSLP", "CCL17", "IL1B"]
CG = GENES + [g for g in LIG if g not in GENES]
EPOCHS, LR = 5, 5e-3


def expr(row):
    f = D / f"expr_{row.file}"
    if not f.exists():
        a = load_haniffa_xenium(row.sample_id)
        vi = {v: i for i, v in enumerate(a.var_names)}
        X = sp.csc_matrix(a.X)[:, [vi[g] for g in CG]].toarray().astype(np.float32)
        np.savez_compressed(f, X=X)
    return np.load(f)["X"]


def graph(xy, X):
    pairs = cKDTree(xy).query_pairs(15.0, output_type="ndarray")
    ei = np.concatenate([pairs, pairs[:, ::-1]]).T
    n = (X ** 2).sum(1, keepdims=True); n[n == 0] = 1
    return Data(x=torch.tensor(X / n), edge_index=torch.tensor(ei, dtype=torch.long))


def pear(a, b):
    if a.std() == 0 or b.std() == 0:
        return np.nan
    return float(np.corrcoef(a, b)[0, 1])


def main():
    idx = pd.read_csv(D / "index.tsv", sep="\t")
    data, kcs, Ys = [], [], []
    for r in idx.itertuples():
        z = np.load(D / r.file)
        data.append(graph(z["xy"], expr(r)))
        kcs.append(z["kc"]); Ys.append(z["Y"].astype(np.float32))
        print("loaded", r.file, flush=True)
    pred, Zs = [None] * len(data), [None] * len(data)
    for fold, (tr, te) in enumerate(GroupKFold(5).split(idx, groups=idx["donor"])):
        Ytr = np.concatenate([Ys[i] for i in tr]); mu, sd = Ytr.mean(0), Ytr.std(0) + 1e-6
        m = celcomen(len(CG), len(CG), n_neighbors=6, seed=0)
        losses = train(EPOCHS, LR, m, DataLoader([data[i] for i in tr], batch_size=1, shuffle=True), zmft_scalar=1e-1, seed=1)
        print("fold", fold, "loss", [round(float(x), 2) for x in losses[::3]], flush=True)
        m.eval()
        with torch.no_grad():
            for i in te:
                m.set_gex(data[i].x)
                msg, _, _ = m(data[i].edge_index, 1)
                h = msg.numpy()[kcs[i]][:, :len(GENES)]
                pred[i] = h
                Zs[i] = (Ys[i] - mu) / sd
    Z, P = np.concatenate(Zs), np.concatenate(pred)
    sec_of = np.concatenate([np.full(len(k), j) for j, k in enumerate(kcs)])
    gene_r = {g: round(pear(Z[:, j], P[:, j]), 3) for j, g in enumerate(GENES)}
    res = {"gene_r_mean": round(float(np.nanmean(list(gene_r.values()))), 3), "gene_r": gene_r, "programs": {}}
    Ps = (P - P.mean(0)) / (P.std(0) + 1e-9)
    for p, gs in PROGRAMS.items():
        j = [GENES.index(g) for g in gs]
        a, b = Z[:, j].mean(1), Ps[:, j].mean(1)
        sm = np.array([[a[sec_of == k].mean(), b[sec_of == k].mean()] for k in range(len(kcs))])
        within = [pear(a[sec_of == k], b[sec_of == k]) for k in range(len(kcs))]
        res["programs"][p] = {"r": round(pear(a, b), 3), "section_r": round(pear(sm[:, 0], sm[:, 1]), 3),
                              "within_r": round(float(np.nanmedian(within)), 3)}
    res.update(genes=CG, epochs=EPOCHS, lr=LR)
    (D / "celcomen_cv.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in ["gene_r_mean", "programs"]}, indent=1))


if __name__ == "__main__":
    main()
