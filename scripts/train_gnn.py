"""Stage 4, layer 2 (v2): graph neural network for keratinocyte response programs.

Input: data/processed/graphs (scripts/build_graph_data.py). Graph: cells within RADIUS um are neighbours.
Node features: cell type one-hot (17, includes the KC layer) + receptor occupancy of 5 cytokines from the
ligand-field model. Output: 27 response genes of keratinocytes (standardised log1p CP100), grouped into
IL-17, TNF / NF-kB, IFN and type 2 programs.

Models (5-fold CV, whole donors held out):
  baseline    mean of each gene in the cell's layer
  field_lin   linear in the cell's own layer + occupancies (what the page's field model can express)
  mlp_own     MLP on the cell's own features (no neighbours)
  gnn_struct  2-layer GraphSAGE on cell types only (no field)
  gnn_field   2-layer GraphSAGE on cell types + field  <- the "touchable" model; used on the page
Metrics on held-out keratinocytes: per-gene Pearson r (mean over genes), and for each program score
(mean of its standardised genes): r over cells, r of section means, median r within sections.
In-silico perturbations of gnn_field: set one cytokine's occupancy to 0 in lesional sections and report the
predicted change of each program as a fraction of the lesional - non-lesional gap.
Writes data/processed/graphs/gnn_cv.json and web/studio/data/gnn_model.json (weights for the browser).
"""
import json
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import torch
from scipy.spatial import cKDTree
from sklearn.model_selection import GroupKFold

sys.path.insert(0, "src")
from cci import ROOT  # noqa: E402

torch.manual_seed(0)
torch.set_num_threads(8)
D = Path(os.environ.get("CCI_PROCESSED", ROOT / "data" / "processed")) / "graphs"
RADIUS = 30.0
HID = 64
EPOCHS = 25
G = json.loads((D / "genes.json").read_text())
GENES, PROGRAMS, FIELDS, TYPES = G["genes"], G["programs"], G["fields"], G["types"]
NT, NF, NG = len(TYPES), len(FIELDS), len(GENES)
KCB, KCS = TYPES.index("KCb"), TYPES.index("KCs")


def load():
    idx = pd.read_csv(D / "index.tsv", sep="\t")
    secs = []
    for r in idx.itertuples():
        z = np.load(D / r.file)
        xy = z["xy"]
        pairs = cKDTree(xy).query_pairs(RADIUS, output_type="ndarray")
        src = np.concatenate([pairs[:, 0], pairs[:, 1]]); dst = np.concatenate([pairs[:, 1], pairs[:, 0]])
        deg = np.bincount(dst, minlength=len(xy)).astype(np.float32)
        secs.append(dict(type=torch.tensor(z["type"].astype(np.int64)), occ=torch.tensor(z["occ"].astype(np.float32)),
                         kc=torch.tensor(z["kc"].astype(np.int64)), Y=z["Y"].astype(np.float32),
                         src=torch.tensor(src), dst=torch.tensor(dst), deg=torch.tensor(np.maximum(deg, 1))[:, None],
                         supra=(z["type"][z["kc"]] == KCS)))
    return idx, secs


def feats(s, use_field=True, occ=None):
    x = torch.nn.functional.one_hot(s["type"], NT).float()
    o = s["occ"] if occ is None else occ
    return torch.cat([x, o if use_field else torch.zeros_like(o)], 1)


def nbr_mean(h, s):
    out = torch.zeros_like(h).index_add_(0, s["dst"], h[s["src"]])
    return out / s["deg"]


class SAGE(torch.nn.Module):
    def __init__(self, din, graph=True):
        super().__init__()
        self.graph = graph
        self.s1, self.s2 = torch.nn.Linear(din, HID), torch.nn.Linear(HID, HID)
        if graph:
            self.n1, self.n2 = torch.nn.Linear(din, HID, bias=False), torch.nn.Linear(HID, HID, bias=False)
        self.out = torch.nn.Linear(HID, NG)

    def forward(self, x, s):
        h = self.s1(x) + (self.n1(nbr_mean(x, s)) if self.graph else 0)
        h = torch.relu(h)
        h = self.s2(h) + (self.n2(nbr_mean(h, s)) if self.graph else 0)
        h = torch.relu(h)
        return self.out(h[s["kc"]])


def train(model_kind, secs, tr, mu, sd):
    graph = model_kind.startswith("gnn")
    use_field = model_kind != "gnn_struct"
    net = SAGE(NT + NF, graph)
    opt = torch.optim.Adam(net.parameters(), 3e-3, weight_decay=1e-5)
    rng = np.random.default_rng(0)
    for ep in range(EPOCHS):
        for i in rng.permutation(tr):
            s = secs[i]
            y = torch.tensor((s["Y"] - mu) / sd)
            opt.zero_grad()
            loss = ((net(feats(s, use_field), s) - y) ** 2).mean()
            loss.backward(); opt.step()
        for g in opt.param_groups:
            g["lr"] *= .9
    net.eval()
    return net, use_field


def ridge(X, Y, lam=1.0):
    X1 = np.c_[X, np.ones(len(X))]
    return np.linalg.solve(X1.T @ X1 + lam * np.eye(X1.shape[1]), X1.T @ Y)


def own_lin(s):
    return np.c_[s["supra"].astype(np.float32), s["occ"][s["kc"]].numpy()]


def program_scores(Z):
    return {p: Z[:, [GENES.index(g) for g in gs]].mean(1) for p, gs in PROGRAMS.items()}


def pear(a, b):
    if a.std() == 0 or b.std() == 0:
        return np.nan
    return float(np.corrcoef(a, b)[0, 1])


def main():
    idx, secs = load()
    print(len(secs), "sections,", idx["donor"].nunique(), "donors,", int(idx["n_kc"].sum()), "KC", flush=True)
    kinds = ["baseline", "field_lin", "mlp_own", "gnn_struct", "gnn_field"]
    pred = {k: [None] * len(secs) for k in kinds}
    folds = list(GroupKFold(5).split(idx, groups=idx["donor"]))
    for fold, (tr, te) in enumerate(folds):
        Ytr = np.concatenate([secs[i]["Y"] for i in tr]); mu, sd = Ytr.mean(0), Ytr.std(0) + 1e-6
        sup = np.concatenate([secs[i]["supra"] for i in tr])
        Ztr = (Ytr - mu) / sd
        lm = {v: Ztr[sup == v].mean(0) for v in (0, 1)}
        W = ridge(np.concatenate([own_lin(secs[i]) for i in tr]), Ztr)
        for i in te:
            s = secs[i]
            pred["baseline"][i] = np.where(s["supra"][:, None], lm[1], lm[0])
            pred["field_lin"][i] = np.c_[own_lin(s), np.ones(len(s["kc"]))] @ W
        for k in ["mlp_own", "gnn_struct", "gnn_field"]:
            net, uf = train(k, secs, tr, mu, sd)
            with torch.no_grad():
                for i in te:
                    pred[k][i] = net(feats(secs[i], uf), secs[i]).numpy()
        for i in te:
            secs[i]["Z"] = (secs[i]["Y"] - mu) / sd
        print("fold", fold, "done", flush=True)
    # metrics
    Z = np.concatenate([s["Z"] for s in secs])
    sec_of = np.concatenate([np.full(len(s["kc"]), j) for j, s in enumerate(secs)])
    res = {}
    for k in kinds:
        P = np.concatenate(pred[k])
        gene_r = {g: round(pear(Z[:, j], P[:, j]), 3) for j, g in enumerate(GENES)}
        r = {"gene_r_mean": round(float(np.nanmean(list(gene_r.values()))), 3), "gene_r": gene_r, "programs": {}}
        pz, pp = program_scores(Z), program_scores(P)
        for p in PROGRAMS:
            a, b = pz[p], pp[p]
            sm = np.array([[a[sec_of == j].mean(), b[sec_of == j].mean()] for j in range(len(secs))])
            within = [pear(a[sec_of == j], b[sec_of == j]) for j in range(len(secs))]
            r["programs"][p] = {"r": round(pear(a, b), 3), "section_r": round(pear(sm[:, 0], sm[:, 1]), 3),
                                "within_r": round(float(np.nanmedian(within)), 3)}
        res[k] = r
        print(k, r["gene_r_mean"], {p: v["r"] for p, v in r["programs"].items()},
              {p: v["within_r"] for p, v in r["programs"].items()}, flush=True)
    # final gnn_field on all sections, perturbations
    Yall = np.concatenate([s["Y"] for s in secs]); mu, sd = Yall.mean(0), Yall.std(0) + 1e-6
    net, _ = train("gnn_field", secs, np.arange(len(secs)), mu, sd)
    pert = {}
    for dis in ["psoriasis", "AD"]:
        L = [j for j in range(len(secs)) if idx.disease[j] == dis and idx.condition[j] == "lesional"]
        NL = [j for j in range(len(secs)) if idx.disease[j] == dis and idx.condition[j] == "nonlesional"]
        if not L or not NL:
            continue
        with torch.no_grad():
            base = {j: program_scores(net(feats(secs[j]), secs[j]).numpy()) for j in L + NL}
            gap = {p: np.mean([base[j][p].mean() for j in L]) - np.mean([base[j][p].mean() for j in NL]) for p in PROGRAMS}
            pert[dis] = {"gap": {p: round(float(v), 3) for p, v in gap.items()}}
            for fi, f in enumerate(FIELDS):
                d = {p: [] for p in PROGRAMS}
                for j in L:
                    o = secs[j]["occ"].clone(); o[:, fi] = 0
                    ps = program_scores(net(feats(secs[j], occ=o), secs[j]).numpy())
                    for p in PROGRAMS:
                        d[p].append(ps[p].mean() - base[j][p].mean())
                pert[dis]["block_" + f] = {p: round(float(np.mean(v) / gap[p]), 3) if abs(gap[p]) > 1e-3 else None
                                           for p, v in d.items()}
        print(dis, pert[dis], flush=True)
    sd_ = {k: v.detach().numpy().round(5).tolist() for k, v in net.state_dict().items()}
    out = {"cv": res, "perturbation_fraction_of_gap": pert, "n_sections": len(secs), "n_donors": int(idx["donor"].nunique()),
           "n_kc": int(idx["n_kc"].sum()), "radius_um": RADIUS, "hidden": HID}
    (D / "gnn_cv.json").write_text(json.dumps(out, indent=1))
    web = dict(genes=GENES, programs=PROGRAMS, fields=FIELDS, types=TYPES, radius_um=RADIUS, mu=mu.round(5).tolist(),
               sd=sd.round(5).tolist(), weights=sd_, cv={k: {"gene_r_mean": v["gene_r_mean"], "programs": v["programs"]} for k, v in res.items()},
               perturbation_fraction_of_gap=pert, n_sections=len(secs), n_donors=out["n_donors"], n_kc=out["n_kc"])
    (ROOT / "web" / "studio" / "data" / "gnn_model.json").write_text(json.dumps(web))
    print(json.dumps({k: v for k, v in out.items() if k != "cv"}, indent=1))


if __name__ == "__main__":
    main()
