"""Castillo Visium sections for the Studio page: spot centres and cell-type fractions (cell2location).

web/studio/data/visium.json = {types, sections: [{id, condition, disease, region_names, spots: [[x, y, region, f1..f16 in %]]}]}
Coordinates in um (spot pitch 100 um, as in load_castillo). T cells are one type here (the
deconvolution reference used the shared 15-type vocabulary).
"""
import json, sys
from pathlib import Path
import anndata as ad
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cci import PROCESSED, ROOT

PICK = ["HV2_S1_R2", "HV3_S1", "PSO_NON_LES_P4", "PSO_LES_P4", "PSO_NON_LES_P5", "PSO_LES_P5"]
a = ad.read_h5ad(PROCESSED / "castillo_c2l.h5ad", backed="r")
obs = a.obs
fc = [c for c in obs.columns if c.startswith("frac_")]
types = [c[5:] for c in fc]
have = set(obs.sample_id.astype(str))
print(sorted(have))
out = []
for sid in PICK:
    if sid not in have:
        print("missing", sid); continue
    m = (obs.sample_id.astype(str) == sid).to_numpy()
    o = obs[m]
    xy = np.asarray(a.obsm["spatial"][np.where(m)[0]], dtype=float)
    xy -= xy.min(0)
    reg = o.region.astype(str).str.replace(r"^\d+ ", "", regex=True).to_numpy()
    rn = sorted(set(reg)); ri = {r: i for i, r in enumerate(rn)}
    F = np.round(o[fc].to_numpy() * 100).astype(int)
    spots = [[round(float(x), 1), round(float(y), 1), ri[r], *map(int, f)] for (x, y), r, f in zip(xy, reg, F)]
    out.append({"id": sid, "condition": str(o.condition.iloc[0]), "disease": str(o.disease.iloc[0]),
                "pasi": None if str(o.PASI.iloc[0]) in ("nan", "NA") else str(o.PASI.iloc[0]),
                "region_names": rn, "spots": spots})
    print(sid, len(spots), xy.max(0).round())
f = ROOT / "web" / "studio" / "data" / "visium.json"
f.write_text(json.dumps({"types": types, "sections": out}, separators=(",", ":")))
print(f, f.stat().st_size // 1024, "KB")
