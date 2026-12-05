"""Stage 4, scenario C: virtual biologics checked against the treated Haniffa sections.

For every donor with a lesional section and a treated one (AD: baseline -> week 12, 9 donors; psoriasis:
baseline -> week 8 resolved, 4 donors), run the field model + response GNN on the donor's lesional sections under
virtual drugs, and compare the predicted change of the four keratinocyte programs with the measured change
(treated - lesional, section means of measured program scores, same standardisation as the GNN).

Virtual drugs act on the whole section: the drug's cytokine field is multiplied by (1 - EFF) before receptor
occupancy, so downstream steps follow (anti-IL-23 lowers T-cell activation and with it IL-17, IL-22, TNF from T cells,
IL-13 and IFN-gamma). "broad" scales every field (a crude stand-in for an immunosuppressant such as methotrexate).
The dataset does not say which drug each donor received, so the question is which virtual drug best reproduces
each donor's measured change. Writes data/processed/graphs/virtual_biologic.json and web/studio/data/virtual_biologic.json.
"""
import json
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from scipy.spatial import cKDTree

sys.path.insert(0, "src")
sys.path.insert(0, "scripts")
from cci import ROOT  # noqa: E402
from cci.celltypes import cci_group  # noqa: E402
from cci.io import load_haniffa_xenium  # noqa: E402
import build_response_features as brf  # noqa: E402
import build_graph_data as bgd  # noqa: E402

D = ROOT / "data" / "processed" / "graphs"
EFF = 0.9
DRUGS = {"none": {}, "anti-IL-17A": {"IL17": 1 - EFF}, "anti-IL-23": {"IL23": 1 - EFF}, "anti-TNF": {"TNF": 1 - EFF},
         "anti-IL-4Rα (dupilumab-like)": {"IL13": 1 - EFF}, "anti-IFN-γ": {"IFNG": 1 - EFF},
         "broad (all cytokines ×0.3)": {k: .3 for k in ["IL23", "IL17", "IL22", "TNF", "IL13", "IFNG"]}}


class Net(torch.nn.Module):
    def __init__(self, W):
        super().__init__()
        st = {k: torch.tensor(np.array(v, np.float32)) for k, v in W.items()}
        self.st = st

    def forward(self, x, nb_src, nb_dst, deg, kc):
        st = self.st

        def agg(h):
            return torch.zeros_like(h).index_add_(0, nb_dst, h[nb_src]) / deg

        h = torch.relu(x @ st["s1.weight"].T + st["s1.bias"] + agg(x) @ st["n1.weight"].T)
        h = torch.relu(h @ st["s2.weight"].T + st["s2.bias"] + agg(h) @ st["n2.weight"].T)
        return (h @ st["out.weight"].T + st["out.bias"])[kc]


def prepare(sample):
    a = load_haniffa_xenium(sample)
    g = np.asarray(cci_group(a.obs["celltype"], a.obs["celltype_fine"]).astype(str))
    fine = a.obs["celltype_fine"].astype(str).to_numpy()
    g = np.where(fine == "Neutrophil", "Neutrophil", g)
    ty = np.array([brf.G2T.get(x, "OTH") for x in g])
    xy = np.asarray(a.obsm["spatial"], float); xy = xy - xy.min(0) + 2 * brf.GH
    nx, ny = int(xy[:, 0].max() / brf.GH) + 3, int(xy[:, 1].max() / brf.GH) + 3
    vox = np.clip(np.rint(xy[:, 1] / brf.GH), 0, ny - 1).astype(int) * nx + np.clip(np.rint(xy[:, 0] / brf.GH), 0, nx - 1).astype(int)
    X = sp.csc_matrix(a.X).astype(np.float32)
    vi = {v: i for i, v in enumerate(a.var_names)}
    cnt = {gn: X[:, vi[gn]].toarray().ravel() for gn in set(brf.LIGANDS) | {"IFNG"}}
    pairs = cKDTree(xy).query_pairs(30.0, output_type="ndarray")
    src = np.concatenate([pairs[:, 0], pairs[:, 1]]); dst = np.concatenate([pairs[:, 1], pairs[:, 0]])
    deg = np.maximum(np.bincount(dst, minlength=len(xy)), 1).astype(np.float32)
    return dict(ty=ty, vox=vox, nx=nx, ny=ny, cnt=cnt, L=brf.lap(nx, ny), src=torch.tensor(src), dst=torch.tensor(dst),
                deg=torch.tensor(deg)[:, None], kc=np.nonzero(np.isin(ty, ["KCb", "KCs"]))[0])


def occupancies(P, U, scale):
    ty, N = P["ty"], P["nx"] * P["ny"]
    aT = np.zeros(len(ty)); occ = {}
    for f in bgd.FL:
        s = np.zeros(len(ty))
        for t, wt in f["src"].items():
            m = ty == t
            v = wt * (f.get("base", brf.BASE) + sum(P["cnt"][gn][m] for gn in f["genes"]))
            if f.get("gate") and t in brf.TGATE:
                v = v * (.2 + .8 * aT[m])
            s[m] = v
        srcv = np.bincount(P["vox"], weights=s, minlength=N)
        upt = np.bincount(P["vox"], weights=brf.UPT * np.isin(ty, f["rcv"]), minlength=N)
        x = (brf.solve(P["L"], srcv, upt, brf.LAM) / (U * f.get("kh", 3)))[P["vox"]] * scale.get(f["id"], 1)
        occ[f["id"]] = brf.occ(x)
        if f["id"] == "IL23":
            aT = np.where(np.isin(ty, brf.TGATE), brf.sig(4 * (brf.occ(x) - .4)), 0)
    return occ


def main():
    M = json.loads((ROOT / "web" / "studio" / "data" / "gnn_model.json").read_text())
    net = Net(M["weights"]); mu, sd = np.array(M["mu"]), np.array(M["sd"])
    progs = {p: [M["genes"].index(g) for g in gs] for p, gs in M["programs"].items()}
    types, fields, cap = M["types"], M["fields"], M["occ_max"]
    idx = pd.read_csv(D / "index.tsv", sep="\t")
    U = brf.unit_level(brf.LAM)

    def measured(rows):
        v = []
        for r in rows.itertuples():
            Z = (np.load(D / r.file)["Y"].astype(np.float32) - mu) / sd
            v.append([Z[:, j].mean(1).mean() for j in progs.values()])
        return np.mean(v, 0)

    st = idx.sample_id.str
    groups = []
    for dn in sorted(idx.donor.unique()):
        d = idx[idx.donor == dn]
        if dn.startswith("BK"):
            les = d[st.contains("Lesional Baseline").reindex(d.index)]
            trt = d[st.contains("Week 12").reindex(d.index) & ~st.startswith("3D").reindex(d.index)]
            dis = "AD"
        else:
            les = d[st.startswith("Lesional").reindex(d.index)]
            trt = d[st.startswith("Week 8").reindex(d.index)]
            dis = "psoriasis"
        nl = d[d.condition == "nonlesional"]
        if len(les) and len(trt):
            groups.append((dn, dis, les, trt, nl))
    out = []
    for dn, dis, les, trt, nl in groups:
        obs = measured(trt) - measured(les)
        pred = {k: [] for k in DRUGS}
        for r in les.itertuples():
            P = prepare(r.sample_id)
            onehot = torch.nn.functional.one_hot(torch.tensor([types.index(t) for t in P["ty"]]), len(types)).float()
            for k, scale in DRUGS.items():
                o = occupancies(P, U, scale)
                occ = torch.tensor(np.stack([np.minimum(o[f], cap[f]) for f in fields], 1), dtype=torch.float32)
                with torch.no_grad():
                    Zp = net(torch.cat([onehot, occ], 1), P["src"], P["dst"], P["deg"], torch.tensor(P["kc"])).numpy()
                pred[k].append([Zp[:, j].mean(1).mean() for j in progs.values()])
        base = np.mean(pred["none"], 0)
        dpred = {k: (np.mean(v, 0) - base) for k, v in pred.items() if k != "none"}
        err = {k: float(((v - obs) ** 2).sum()) for k, v in dpred.items()}
        row = dict(donor=dn, disease=dis, response=None, observed={p: round(float(v), 3) for p, v in zip(progs, obs)},
                   nonlesional_minus_lesional={p: round(float(v), 3) for p, v in zip(progs, measured(nl) - measured(les))} if len(nl) else None,
                   predicted={k: {p: round(float(x), 3) for p, x in zip(progs, v)} for k, v in dpred.items()},
                   best=min(err, key=err.get), sq_error={k: round(v, 3) for k, v in err.items()},
                   sq_error_no_change=round(float((obs ** 2).sum()), 3))
        out.append(row)
        print(dn, dis, "obs", row["observed"], "best", row["best"], {k: round(v, 2) for k, v in err.items()}, flush=True)
    # AD clinical response (% improvement) from the atlas obs
    resp = {}
    for r in idx.itertuples():
        if r.donor.startswith("BK"):
            a = load_haniffa_xenium(r.sample_id)
            if "response" in a.obs and a.obs["response"].notna().any():
                resp[r.donor] = float(pd.to_numeric(a.obs["response"].astype(str), errors="coerce").dropna().iloc[0])
    for row in out:
        row["response"] = resp.get(row["donor"])
    summ = {}
    for dis in ["AD", "psoriasis"]:
        rows = [r for r in out if r["disease"] == dis]
        summ[dis] = {"n_donors": len(rows), "best_counts": pd.Series([r["best"] for r in rows]).value_counts().to_dict(),
                     "mean_observed": {p: round(float(np.mean([r["observed"][p] for r in rows])), 3) for p in progs},
                     "mean_predicted": {k: {p: round(float(np.mean([r["predicted"][k][p] for r in rows])), 3) for p in progs} for k in DRUGS if k != "none"}}
    res = {"efficacy": EFF, "drugs": [k for k in DRUGS if k != "none"], "donors": out, "summary": summ}
    (D / "virtual_biologic.json").write_text(json.dumps(res, indent=1, ensure_ascii=False))
    (ROOT / "web" / "studio" / "data" / "virtual_biologic.json").write_text(json.dumps(res, ensure_ascii=False))
    print(json.dumps(summ, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
