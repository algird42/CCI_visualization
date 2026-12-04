"""Add reference levels to web/studio/data/gnn_model.json (run after train_gnn.py).

occ_max: per cytokine, the 99.9th percentile of receptor occupancy over all training cells. The page clips the
         GNN's field inputs to it, so a scenario (e.g. an injection) cannot push the network outside the range
         it was trained on; beyond that the model has no data.
ref_nl:  per disease and program, the mean measured program score (standardised) of keratinocytes in
         non-lesional sections; the page reports a change as a share of the circle's excess over this level.
ref_l:   the same for lesional sections.
"""
import json
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "src")
from cci import ROOT  # noqa: E402

D = ROOT / "data" / "processed" / "graphs"
WEB = ROOT / "web" / "studio" / "data" / "gnn_model.json"


def main():
    M = json.loads(WEB.read_text())
    mu, sd = np.array(M["mu"]), np.array(M["sd"])
    idx = pd.read_csv(D / "index.tsv", sep="\t")
    occ, prog = [], {}
    for r in idx.itertuples():
        z = np.load(D / r.file)
        occ.append(z["occ"].astype(np.float32))
        Z = (z["Y"].astype(np.float32) - mu) / sd
        for p, gs in M["programs"].items():
            prog.setdefault((r.disease, r.condition, p), []).append(Z[:, [M["genes"].index(g) for g in gs]].mean(1))
    O = np.concatenate(occ)
    M["occ_max"] = {f: round(float(np.quantile(O[:, k], .999)), 4) for k, f in enumerate(M["fields"])}
    for key, cond in [("ref_nl", "nonlesional"), ("ref_l", "lesional")]:
        M[key] = {d: {p: round(float(np.concatenate(prog[(d, cond, p)]).mean()), 3) for p in M["programs"]}
                  for d in ["psoriasis", "AD"]}
    WEB.write_text(json.dumps(M))
    print(M["occ_max"], M["ref_nl"], M["ref_l"])


if __name__ == "__main__":
    main()
