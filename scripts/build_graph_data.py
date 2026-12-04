"""Stage 4, layer 2 (v2): per-section cell graphs for the keratinocyte response GNN.

For every Haniffa Xenium section, all cells:
  * cell type (17 Studio types; KCb/KCs carry the layer);
  * receptor occupancy of IL-17, IL-22, TNF, IL-13 and IFN-gamma at the cell, from the same ligand-field model
    as the Studio page (build_response_features.FL plus IFN-gamma from T/NK cells, gated by IL-23 activation);
  * x, y in um;
  * for keratinocytes: log1p(CP100) of the response target genes, grouped into four programs (PROGRAMS).
Targets are chosen from genes on the 5k panel detected in >= 5% of keratinocytes:
IL-17 targets from the psoriasis literature, TNF / NF-kB and IFN targets from CytoSig (Jiang 2021) top
responders, type 2 from IL-13 keratinocyte signatures (few type 2 KC genes are on the panel or detected).
Writes data/processed/graphs/<sample>.npz and index.tsv.
"""
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, "src")
sys.path.insert(0, "scripts")
from cci import ROOT  # noqa: E402
from cci.celltypes import cci_group  # noqa: E402
from cci.io import load_haniffa_xenium  # noqa: E402
import build_response_features as brf  # noqa: E402

OUT = ROOT / "data" / "processed" / "graphs"
PROGRAMS = {
    "IL17": ["DEFB4A", "SERPINB4", "ZC3H12A", "IL36G", "TYMP"],
    "TNF": ["NFKB2", "NFKB1", "TNIP1", "RELB", "MAFF", "RIPK2"],
    "IFN": ["IFIT1", "IFIT3", "MX1", "STAT1", "IRF7", "OAS1", "OAS3", "STAT2", "IFI44L", "RSAD2", "GBP1", "IRF1"],
    "T2": ["SERPINB4", "ALOX15", "TNC", "DPP4", "SOCS1"],
}
GENES = list(dict.fromkeys(g for v in PROGRAMS.values() for g in v))
FL = brf.FL + [dict(id="IFNG", base=0, genes=["IFNG"], src={"TH17": .5, "T": .5, "NK": .6}, gate=1, rcv=["KCb", "KCs"])]
FIELDS = ["IL17", "IL22", "TNF", "IL13", "IFNG"]
GH, BASE, UPT, LAM, TGATE = brf.GH, brf.BASE, brf.UPT, brf.LAM, brf.TGATE


def section(sample, U):
    a = load_haniffa_xenium(sample)
    g = np.asarray(cci_group(a.obs["celltype"], a.obs["celltype_fine"]).astype(str))
    fine = a.obs["celltype_fine"].astype(str).to_numpy()
    g = np.where(fine == "Neutrophil", "Neutrophil", g)
    ty = np.array([brf.G2T.get(x, "OTH") for x in g])
    kc = np.isin(ty, ["KCb", "KCs"])
    if kc.sum() < 200:
        return None
    xy = np.asarray(a.obsm["spatial"], float)
    xy = xy - xy.min(0) + 2 * GH
    nx, ny = int(xy[:, 0].max() / GH) + 3, int(xy[:, 1].max() / GH) + 3
    vox = np.clip(np.rint(xy[:, 1] / GH), 0, ny - 1).astype(int) * nx + np.clip(np.rint(xy[:, 0] / GH), 0, nx - 1).astype(int)
    X = sp.csc_matrix(a.X).astype(np.float32)
    vi = {v: i for i, v in enumerate(a.var_names)}
    cnt = {gn: X[:, vi[gn]].toarray().ravel() for gn in set(brf.LIGANDS) | {"IFNG"}}
    L = brf.lap(nx, ny)
    N = nx * ny
    aT = np.zeros(len(ty))
    occ = {}
    for f in FL:
        s = np.zeros(len(ty))
        for t, wt in f["src"].items():
            m = ty == t
            v = wt * (f.get("base", BASE) + sum(cnt[gn][m] for gn in f["genes"]))
            if f.get("gate") and t in TGATE:
                v = v * (.2 + .8 * aT[m])
            s[m] = v
        src = np.bincount(vox, weights=s, minlength=N)
        upt = np.bincount(vox, weights=UPT * np.isin(ty, f["rcv"]), minlength=N)
        x = (brf.solve(L, src, upt, LAM) / (U * f.get("kh", 3)))[vox]
        occ[f["id"]] = brf.occ(x)
        if f["id"] == "IL23":
            aT = np.where(np.isin(ty, TGATE), brf.sig(4 * (brf.occ(x) - .4)), 0)
    Xr = sp.csr_matrix(a.X[kc]).astype(np.float32)
    lib = np.asarray(Xr.sum(1)).ravel(); lib[lib == 0] = 1
    Y = np.log1p((sp.diags(100 / lib) @ Xr[:, [vi[x] for x in GENES]]).toarray())
    o = a.obs
    meta = dict(sample_id=sample, donor=brf.donor_of(sample), condition=str(o["condition"].iloc[0]),
                disease=str(o["disease"].iloc[0]), n_cells=len(ty), n_kc=int(kc.sum()))
    tidx = np.array([brf.TYPES.index(t) for t in ty], np.int8)
    np.savez_compressed(OUT / f"{len(list(OUT.glob('*.npz'))):03d}.npz", xy=xy.astype(np.float32), type=tidx,
                        occ=np.stack([occ[k] for k in FIELDS], 1).astype(np.float16),
                        kc=np.nonzero(kc)[0].astype(np.int32), Y=Y.astype(np.float16))
    return meta


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for f in OUT.glob("*.npz"):
        f.unlink()
    U = brf.unit_level(LAM)
    secs = pd.read_csv(ROOT / "data" / "processed" / "haniffa_xenium" / "sections.tsv", sep="\t")["sample_id"]
    rows = []
    for s in secs:
        try:
            m = section(s, U)
        except Exception as e:  # noqa: BLE001
            print("skip", s, e, flush=True)
            continue
        if m is None:
            print("skip", s, "few KC", flush=True)
            continue
        m["file"] = f"{len(rows):03d}.npz"
        rows.append(m)
        print(m, flush=True)
    pd.DataFrame(rows).to_csv(OUT / "index.tsv", sep="\t", index=False)
    (OUT / "genes.json").write_text(__import__("json").dumps({"genes": GENES, "programs": PROGRAMS, "fields": FIELDS,
                                                               "types": brf.TYPES, "U": U}, indent=1))


if __name__ == "__main__":
    main()
