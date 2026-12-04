"""Stage 2: CCI per Haniffa scRNA sample with LIANA+ rank_aggregate (consensus resource), grouped by
CCI_GROUPS (shared types with T cells split into T_TRM / Treg / T_other). Healthy, non-lesional and
lesional skin in AD and psoriasis. Output data/processed/cci_scrna/<sample>.tsv.gz + samples.tsv.
Restartable. Run via scripts/run_limited.sh."""
import sys, time
from pathlib import Path
import pandas as pd, scanpy as sc, anndata as ad, liana as li
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cci import PROCESSED
from cci.celltypes import map_haniffa, cci_group, UNASSIGNED
from cci.resource import resource
RES = resource()

src = PROCESSED / "haniffa_scrna"
out = PROCESSED / "cci_scrna"; out.mkdir(parents=True, exist_ok=True)
DIS = {"AD": "AD", "Psoriasis": "psoriasis", "Healthy": "healthy"}
COND = {"Nonlesional": "nonlesional", "Lesional": "lesional", "PostRx": "treated"}
meta = []
for f in pd.read_csv(src / "index.tsv", sep="\t").file:
    s = f[:-5]
    a = ad.read_h5ad(src / f)
    o = a.obs
    disease = DIS.get(str(o.Patient_status.iloc[0]), "other")
    cond = "healthy" if disease == "healthy" else COND.get(str(o.Site_status_simple.iloc[0]), "other")
    meta.append({"sample_id": s, "disease": disease, "condition": cond, "dataset": str(o.dataset_id.iloc[0]),
                 "n_cells": a.n_obs})
    res = out / f"{s}.tsv.gz"
    if cond not in ("healthy", "nonlesional", "lesional") or res.exists():
        continue
    t = time.time()
    a.obs["celltype"] = map_haniffa(o["lvl5_annotation"])
    a.obs["cci_group"] = cci_group(a.obs["celltype"], o["lvl5_annotation"])
    a = a[a.obs.cci_group.astype(str) != UNASSIGNED].copy()
    n = a.obs.cci_group.value_counts()
    a = a[a.obs.cci_group.isin(n[n >= 10].index)].copy()
    a.obs["cci_group"] = a.obs["cci_group"].cat.remove_unused_categories()
    if a.obs.cci_group.nunique() < 3:
        continue
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    li.mt.rank_aggregate(a, groupby="cci_group", resource=RES, expr_prop=0.1,
                         use_raw=False, n_perms=100, seed=0, verbose=False)
    r = a.uns["liana_res"]; r.insert(0, "sample_id", s)
    r.to_csv(res.with_suffix(".part"), sep="\t", index=False, compression="gzip")
    res.with_suffix(".part").replace(res)
    print(f"{s} {disease} {cond}: {a.n_obs} cells, {len(r)} rows, {time.time() - t:.0f}s", flush=True)
pd.DataFrame(meta).to_csv(out / "samples.tsv", sep="\t", index=False)
print("done", flush=True)
