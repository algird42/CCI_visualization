"""Run with the cci environment. Input: local SkinSignal processed data and pathway catalogue."""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/home/admin1/Portfolio/CCI_visualization")
OUT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from panel_audit import PATHWAYS
from cci.io import haniffa_xenium_index, load_haniffa_xenium
from cci.celltypes import cci_group

# Each variant is a specific molecular ligand. '+' requires simultaneous detection.
variants = {
    "IL17": {"IL17A": ["IL17RA+IL17RC"], "IL17F": ["IL17RA+IL17RC"]},
    "IL22": {"IL22": ["IL22RA1+IL10RB"]},
    "IL23": {"IL23A+IL12B": ["IL23R+IL12RB1"]},
    "IL13": {"IL13": ["IL4R+IL13RA1"], "IL4": ["IL4R+IL13RA1"]},  # KC type II
    "IFN1": {g: ["IFNAR1+IFNAR2"] for g in ["IFNA1", "IFNB1"]},
    "IL1B": {"IL1B": ["IL1R1+IL1RAP"]},
    "OSM": {"OSM": ["OSMR+IL6ST", "LIFR+IL6ST"]},
    "CXCL8": {"CXCL8": ["CXCR1", "CXCR2"], "CXCL1": ["CXCR2"], "CXCL2": ["CXCR2"]},
}
axes = []
for key, d in PATHWAYS.items():
    default = {g: ["+".join(c) for c in d["receptor"]] for g in d["ligands"]}
    for ligand, receptors in variants.get(key, default).items():
        targets = sorted(set(d["targets"]) - {"CTGF"})  # alias CCN2
        axes.append((ligand, receptors, d["senders"], d["receivers"], targets, d["relay"] + d["tfs"]))
markers = sorted({m for l, r, s, t, y, z in axes for m in [l, *r, *y, *z]})
markers = sorted(set(markers) | {g for m in markers for g in m.split("+")})
meta = haniffa_xenium_index()
meta["donor"] = meta.donor_id.fillna(meta.sample_id.str.extract(r"(BK\d+|CE\d+)", expand=False))
meta["state"] = meta.condition.mask(meta.site_status == "Relapse", "relapse")
meta["reason"] = "eligible"
meta.loc[~meta.state.isin(["lesional","nonlesional","treated","relapse"]), "reason"] = "outside disease states"
meta.loc[meta.donor.isna(), "reason"] = "unknown donor"
meta.loc[meta.frac_unassigned >= .5, "reason"] = "insufficient annotation"
meta["alternative"] = meta.sample_id.str.contains("replicate|^3D_",case=False)
eligible = meta[meta.reason.eq("eligible")].sort_values(["alternative","n_cells","sample_id"],ascending=[True,False,True])
chosen = eligible.drop_duplicates(["disease","state","donor"])
meta.loc[eligible.index,"reason"] = "additional section of donor/state"
meta.loc[chosen.index,"reason"] = "included"
meta.to_csv(OUT/"sections.tsv",sep="\t",index=False)

rows, by_type = [], []
for r in chosen.itertuples():
    a = load_haniffa_xenium(r.sample_id)
    assert a.n_obs == r.n_cells and a.var_names.is_unique
    fine = a.obs.celltype_fine
    groups = np.asarray(cci_group(a.obs.celltype, fine)).astype(object)
    groups[fine.to_numpy()=="Neutrophil"] = "Neutrophil"
    genes = [m for m in markers if m in a.var_names]
    hits = pd.DataFrame(a[:, genes].X.toarray() > 0,columns=genes)
    for m in markers:
        parts = m.split("+")
        if len(parts)>1 and set(parts)<=set(genes):
            hits[m] = hits[parts].all(axis=1)
    counts = hits.groupby(groups).sum()
    sizes = hits.groupby(groups).size()
    info = dict(donor=r.donor,disease=r.disease,state=r.state,sample_id=r.sample_id)
    block = counts.reindex(columns=markers).assign(n_cells=sizes).rename_axis("celltype").reset_index()
    by_type.append(block.assign(**info))
    for ligand, receptors, senders, receivers, targets, relay in axes:
        def fractions(types):
            selected = counts.index.intersection(types)
            n = sizes.loc[selected].sum()
            return counts.loc[selected].sum()/n if n else pd.Series(dtype=float)
        send, receive = fractions(senders), fractions(receivers)
        lf = send.get(ligand,np.nan)
        rf = receive.reindex(receptors).max()
        observed = [g for g in targets if receive.get(g,0)>=.05]
        rows.append(dict(**info,ligand=ligand,receptors=" | ".join(receptors),ligand_fraction=lf,
                         receptor_fraction=rf,n_targets=len(observed),targets=",".join(observed),
                         passes=bool(lf>=.005 and rf>=.02 and len(observed)>=3)))
df = pd.DataFrame(rows)
df.to_csv(OUT/"donor_axes.tsv",sep="\t",index=False)
pd.concat(by_type).to_csv(OUT/"celltype_counts.tsv.gz",sep="\t",index=False)
summary=df.groupby(["disease","state","ligand"]).agg(donors=("donor","nunique"),passed=("passes","sum"),
    median_ligand=("ligand_fraction","median"),median_receptor=("receptor_fraction","median"),median_targets=("n_targets","median"))
summary.to_csv(OUT/"summary.tsv",sep="\t")
pd.DataFrame([(l,role,m) for l,rs,s,t,ys,z in axes for role,ms in
              [("sender",s),("receiver",t),("ligand",[l]),("receptor",rs),("target",ys),("relay_or_tf",z)] for m in ms],
             columns=["axis","role","item"]).to_csv(OUT/"catalog.tsv",sep="\t",index=False)
assert len(df)==len(chosen)*len(axes)
print(len(meta),len(chosen),chosen.n_cells.sum(),chosen.donor.nunique(),len(axes))
print(summary.query("state=='lesional' and passed>0"))
