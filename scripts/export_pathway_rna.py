"""Export raw RNA-positive cell indices in the existing Studio coordinate order."""
import json
import sys
from pathlib import Path
import numpy as np

repo = Path(sys.argv[1]).resolve()
sys.path[:0] = [str(repo / "src"), str(repo / "scripts")]
from export_studio_tissue import SECTIONS, orient, cci_group, load_haniffa_xenium

studio = Path(__file__).resolve().parents[1] / "web/studio"
genes = "TNF TNFRSF1A TRADD TRAF2 RIPK1 IKBKB NFKB1 RELA ICAM1 CCL20 IL17A IL17RA IL17RC TRAF3IP2 TRAF6 DEFB4A IL36G IL13 IL4 IL4R IL13RA1 JAK1 JAK2 TYK2 STAT6 SERPINB4 ALOX15 TNC DPP4 SOCS1".split()
for sid, sample in SECTIONS:
    rec = json.loads((studio / "data" / (sid + ".json")).read_text())
    a = load_haniffa_xenium(sample)
    xy = np.asarray(a.obsm["spatial"], dtype=float)
    fine = a.obs["celltype_fine"]
    groups = np.where(fine == "Neutrophil", "Neutrophil", cci_group(a.obs["celltype"], fine))
    origin = np.asarray(rec["window_origin_um"])
    for size in ([1000, 560], [560, 1000]):
        mask = ((xy >= origin) & (xy < origin + size)).all(axis=1)
        if mask.sum() != len(rec["cells"]):
            continue
        coords, labels = orient(xy[mask] - origin, groups[mask])
        cells = [[round(float(x),1),round(float(y),1),rec["groups"].index(k)] for (x,y),k in zip(coords,labels)]
        if cells == rec["cells"]:
            break
    else:
        raise ValueError(f"Unmatched Studio window: {sid}")
    result = {g: np.flatnonzero(a.X[mask, a.var_names.get_loc(g)].toarray().ravel()>0).tolist()
              if g in a.var_names else None for g in genes}
    for g in ("TNF", "IL17A"):
        assert result[g] == [i for i,n in rec["expr"][g] if n>0]
    (studio / "pathways" / (sid+".json")).write_text(json.dumps(result,separators=(",",":")))
