"""Label transfer from the Haniffa scRNA atlas to unlabelled data (shared VOCAB level).

Logistic regression on log-normalised expression of the genes the reference and the query share.
Simple and fast on a laptop, and it works on small panels (282-gene Xenium) where integration
methods have little to go on. Returns the predicted type and its probability for each query cell.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import train_test_split

from .celltypes import UNASSIGNED


def _lognorm(X, target=1e4):
    X = sp.csr_matrix(X, dtype=np.float32)
    s = np.asarray(X.sum(1)).ravel()
    s[s == 0] = 1
    X = sp.diags((target / s).astype(np.float32)) @ X
    X.data = np.log1p(X.data)
    return X


def train_and_transfer(ref, query, per_type: int = 3000, max_genes: int = 3000, seed: int = 0,
                       min_prob: float = 0.5):
    """ref, query: AnnData with raw counts in .X; ref.obs['celltype'] is the label.

    Returns (labels Series, probability Series, held-out accuracy on the reference)."""
    genes = ref.var_names.intersection(query.var_names)
    r = ref[ref.obs["celltype"].astype(str) != UNASSIGNED]
    # balanced training set
    rng = np.random.default_rng(seed)
    idx = np.concatenate([
        rng.choice(ix, min(per_type, len(ix)), replace=False)
        for ix in r.obs.groupby("celltype", observed=True).indices.values()
    ])
    r = r[idx]
    Xr = _lognorm(r[:, genes].X)
    if len(genes) > max_genes:  # keep the most variable shared genes
        m = np.asarray(Xr.mean(0)).ravel()
        v = np.asarray(Xr.multiply(Xr).mean(0)).ravel() - m**2
        keep = np.argsort(v)[::-1][:max_genes]
        genes = genes[np.sort(keep)]
    # reference and query are both normalised on exactly the same final gene set
    Xr = _lognorm(r[:, genes].X)
    y = r.obs["celltype"].astype(str).to_numpy()
    Xtr, Xte, ytr, yte = train_test_split(Xr, y, test_size=0.2, random_state=seed, stratify=y)
    clf = LogisticRegression(max_iter=300, C=0.5, n_jobs=1)
    clf.fit(Xtr, ytr)
    acc = float((clf.predict(Xte) == yte).mean())
    # note: query normalised on the same gene set so library sizes are comparable
    Xq = _lognorm(query[:, genes].X)
    P = clf.predict_proba(Xq)
    best = P.argmax(1)
    lab = clf.classes_[best].astype(object)
    prob = P.max(1)
    lab[prob < min_prob] = UNASSIGNED
    return pd.Series(lab, index=query.obs_names), pd.Series(prob, index=query.obs_names), acc
