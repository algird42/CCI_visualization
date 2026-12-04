"""Stage 2 step 4: compact JSON per disease for the CCI circle (frontend input).

web/data/cci_<disease>.json = {disease, groups, pathways, conditions: {healthy|nonlesional|lesional:
  {n_samples, nodes: [{id, fraction}], edges: [{s, t, l, r, pathway, strength, frac_sig, log2fc, fdr, ref}]}}}
- Edges come from per-sample LIANA+ on the Haniffa scRNA atlas (cells balanced per type, so they
  carry good expression estimates but not tissue composition).
- Node fractions come from the Haniffa Xenium sections of the same condition (real tissue composition).
- strength = mean CellPhoneDB-style lr_means over samples (0 where the pair failed the filter);
  frac_sig = share of samples where p < 0.05; log2fc / fdr = sample-level Mann-Whitney vs the
  reference condition (lesional vs non-lesional, non-lesional vs healthy)."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cci import PROCESSED, ROOT
from cci.celltypes import CCI_GROUPS, COLORS, cci_group
from cci.pathways import PATHWAYS, pathway
from cci.io import haniffa_xenium_index, load_haniffa_xenium

TOP = 400        # strongest edges kept per condition
MIN_SIG = 0.25   # edge must be significant in >= 25 % of samples of that condition
KEY = ["source", "target", "ligand_complex", "receptor_complex"]
d = PROCESSED / "cci_scrna"
long = pd.read_parquet(d / "all_samples.parquet")
diff = pd.read_csv(d / "differential.tsv.gz", sep="\t")
samples = pd.read_csv(d / "samples.tsv", sep="\t")
out = ROOT / "web" / "data"; out.mkdir(parents=True, exist_ok=True)

# tissue composition from Xenium (CCI groups), mean of per-section fractions
idx = haniffa_xenium_index()
comp = {}
for (dis, cond), g in idx.groupby(["disease", "condition"]):
    if cond not in ("healthy", "nonlesional", "lesional"):
        continue
    fr = []
    for s in g.sample_id:
        a = load_haniffa_xenium(s)
        grp = pd.Series(cci_group(a.obs.celltype, a.obs.celltype_fine)).astype(str)
        fr.append(grp[grp != "Unassigned"].value_counts(normalize=True))
    comp[(dis, cond)] = pd.concat(fr, axis=1).fillna(0).mean(1)

REF = {"lesional": "nonlesional", "nonlesional": "healthy"}
for dis in ["psoriasis", "AD"]:
    conds = {}
    for cond, sdis in [("healthy", "healthy"), ("nonlesional", dis), ("lesional", dis)]:
        sids = samples[(samples.disease == sdis) & (samples.condition == cond)].sample_id
        sids = [s for s in sids if s in set(long.sample_id)]
        L = long[long.sample_id.isin(sids)]
        n = len(sids)
        agg = L.groupby(KEY).agg(strength=("lr_means", "sum"), frac_sig=("sig", "sum")).reset_index()
        agg["strength"] /= n; agg["frac_sig"] /= n
        e = agg[agg.frac_sig >= MIN_SIG]
        if cond in REF:
            ct = f"{dis}: {cond} vs {REF[cond]}"
            dd = diff[diff.contrast == ct][KEY + ["log2fc", "fdr"]]
            e = e.merge(dd, on=KEY, how="left")
            sig_diff = e[(e.fdr < 0.05)]
        else:
            e = e.assign(log2fc=np.nan, fdr=np.nan); sig_diff = e.iloc[:0]
        e = e.assign(score=e.strength * e.frac_sig)
        e = pd.concat([e.nlargest(TOP, "score"), sig_diff]).drop_duplicates(KEY)
        c = comp.get((sdis, cond), pd.Series(dtype=float))
        conds[cond] = {
            "n_samples": n,
            "n_xenium_sections": int(((idx.disease == sdis) & (idx.condition == cond)).sum()),
            "reference": REF.get(cond),
            "nodes": [{"id": g_, "fraction": round(float(c.get(g_, 0.0)), 4)} for g_ in CCI_GROUPS],
            "edges": [{"s": r.source, "t": r.target, "l": r.ligand_complex, "r": r.receptor_complex,
                       "pathway": pathway(r.ligand_complex), "strength": round(float(r.strength), 4),
                       "frac_sig": round(float(r.frac_sig), 3),
                       "log2fc": None if pd.isna(r.log2fc) else round(float(r.log2fc), 3),
                       "fdr": None if pd.isna(r.fdr) else float(f"{r.fdr:.3g}")}
                      for r in e.itertuples()],
        }
    doc = {"disease": dis, "source": "Haniffa skin atlas: scRNA (edges, LIANA+ per sample), Xenium 5k (node fractions)",
           "note": "CCI is predicted from mRNA of ligands and receptors: a hypothesis, not a measurement.",
           "groups": [{"id": g_, "color": COLORS.get(g_, COLORS.get("T_cell", "#c0392b"))} for g_ in CCI_GROUPS],
           "pathways": PATHWAYS, "conditions": conds}
    f = out / f"cci_{dis}.json"
    f.write_text(json.dumps(doc, ensure_ascii=False, separators=(",", ":")))
    print(f, f.stat().st_size // 1024, "KB", {k: len(v["edges"]) for k, v in conds.items()}, flush=True)
