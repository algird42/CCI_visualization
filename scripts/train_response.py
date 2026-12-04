"""Stage 4, layer 2: does a keratinocyte's neighbourhood predict its inflammation score?

Input: data/processed/response/features.parquet (scripts/build_response_features.py).
Cross-validation: 5 folds grouped by donor, so a donor's sections are never both in training and test.
Models, all predicting the measured KC score (0..1):
  baseline   mean score of the cell's layer (basal / suprabasal), no neighbours
  field      sigmoid(b + b_s*suprabasal + sum_k w_k * occupancy_k), k = IL-17, IL-22, TNF, IL-13,
             occupancies from the page's ligand-field model (6 parameters; the page uses these weights)
  nbr_comp   small MLP on the cell layer + neighbour cell-type mix at 40 and 150 um (graph model, no ligands)
  nbr_full   same MLP + neighbours' ligand mRNA
  nbr_field  nbr_full + field occupancies
Metrics on held-out cells: R2, Pearson r; and r between section means (does it rank sections?).
Writes data/processed/response/cv.json, web/studio/data/response_model.json (field weights fit on all data
plus the CV table) and prints a summary.
"""
import json
import sys

import numpy as np
import pandas as pd
import torch
from sklearn.model_selection import GroupKFold

sys.path.insert(0, "src")
from cci import ROOT  # noqa: E402

torch.manual_seed(0)
torch.set_num_threads(4)
D = ROOT / "data" / "processed" / "response"
OCC = ["occ_IL17", "occ_IL22", "occ_TNF", "occ_IL13"]


def r2(y, p):
    return float(1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum())


def pear(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def fit_field(X, y, epochs=300):
    X = torch.tensor(X, dtype=torch.float32); y = torch.tensor(y, dtype=torch.float32)
    w = torch.zeros(X.shape[1], requires_grad=True); b = torch.tensor(-2.0, requires_grad=True)
    opt = torch.optim.LBFGS([w, b], max_iter=epochs, line_search_fn="strong_wolfe")

    def closure():
        opt.zero_grad()
        loss = ((torch.sigmoid(X @ w + b) - y) ** 2).mean()
        loss.backward()
        return loss
    opt.step(closure)
    return w.detach().numpy(), float(b.detach())


def fit_mlp(Xtr, ytr, Xte, epochs=12):
    mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-6
    Xtr = torch.tensor((Xtr - mu) / sd, dtype=torch.float32); Xte = torch.tensor((Xte - mu) / sd, dtype=torch.float32)
    ytr = torch.tensor(ytr, dtype=torch.float32)
    net = torch.nn.Sequential(torch.nn.Linear(Xtr.shape[1], 64), torch.nn.ReLU(), torch.nn.Dropout(.1),
                              torch.nn.Linear(64, 64), torch.nn.ReLU(), torch.nn.Linear(64, 1))
    opt = torch.optim.AdamW(net.parameters(), 2e-3, weight_decay=1e-4)
    n = len(Xtr)
    for _ in range(epochs):
        net.train()
        for i in torch.randperm(n).split(2048):
            opt.zero_grad()
            loss = ((torch.sigmoid(net(Xtr[i]).squeeze(1)) - ytr[i]) ** 2).mean()
            loss.backward(); opt.step()
    net.eval()
    with torch.no_grad():
        return torch.sigmoid(net(Xte).squeeze(1)).numpy(), sum(p.numel() for p in net.parameters())


def main():
    df = pd.read_parquet(D / "features.parquet").reset_index(drop=True)
    y = df["score"].to_numpy(np.float32)
    ligs = {"IL17A", "IL17F", "IL22", "IL13", "IL4", "IL31", "TNF", "IFNG", "IL23A", "CCL20", "TSLP", "CCL17"}
    lig = [c for c in df.columns if c[:3] in ("n1_", "n2_") and c[3:] in ligs]
    comp = [c for c in df.columns if c[:3] in ("n1_", "n2_") and c[3:] not in ligs]
    sets = {"nbr_comp": ["suprabasal"] + comp, "nbr_full": ["suprabasal"] + comp + lig,
            "nbr_field": ["suprabasal"] + comp + lig + OCC}
    print(len(df), "KC from", df["sample_id"].nunique(), "sections,", df["donor"].nunique(), "donors", flush=True)
    pred = {k: np.zeros(len(df), np.float32) for k in ["baseline", "field", *sets]}
    nparam = {"baseline": 2, "field": 6}
    for fold, (tr, te) in enumerate(GroupKFold(5).split(df, groups=df["donor"])):
        s = df["suprabasal"].to_numpy()
        for v in (0, 1):
            pred["baseline"][te[s[te] == v]] = y[tr][s[tr] == v].mean()
        Xf = df[["suprabasal"] + OCC].to_numpy(np.float32)
        w, b = fit_field(Xf[tr], y[tr])
        pred["field"][te] = 1 / (1 + np.exp(-(Xf[te] @ w + b)))
        for k, cols in sets.items():
            X = df[cols].to_numpy(np.float32)
            pred[k][te], nparam[k] = fit_mlp(X[tr], y[tr], X[te])
        print("fold", fold, {k: round(r2(y[te], p[te]), 3) for k, p in pred.items()}, flush=True)
    res = {}
    sec = df.groupby("sample_id").indices
    for k, p in pred.items():
        sm = np.array([[y[i].mean(), p[i].mean()] for i in sec.values()])
        res[k] = {"r2": round(r2(y, p), 3), "r": round(pear(y, p), 3), "section_r": round(pear(sm[:, 0], sm[:, 1]), 3),
                  "params": int(nparam[k])}
    # within-section: does the model rank KC inside one section? (removes between-section differences)
    for k, p in pred.items():
        rs = [pear(y[i], p[i]) for i in sec.values() if y[i].std() > 0 and p[i].std() > 0]
        res[k]["within_section_r"] = round(float(np.median(rs)), 3) if rs else None
    Xf = df[["suprabasal"] + OCC].to_numpy(np.float32)
    w, b = fit_field(Xf, y)
    out = {"field_weights": {"intercept": round(b, 4), "suprabasal": round(float(w[0]), 4),
                             **{o[4:]: round(float(v), 4) for o, v in zip(OCC, w[1:])}},
           "cv": res, "n_cells": int(len(df)), "n_sections": int(df["sample_id"].nunique()),
           "n_donors": int(df["donor"].nunique()),
           "by_condition": df.assign(field=pred["field"], nbr=pred["nbr_full"]).groupby(["disease", "condition"])[
               ["score", "field", "nbr"]].mean().round(3).reset_index().to_dict("records")}
    (D / "cv.json").write_text(json.dumps(out, indent=1))
    (ROOT / "web" / "studio" / "data" / "response_model.json").write_text(json.dumps(out, indent=1))
    df.assign(**{f"pred_{k}": p for k, p in pred.items()})[["sample_id", "donor", "condition", "disease", "score"] + [f"pred_{k}" for k in pred]].to_parquet(D / "cv_pred.parquet")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
