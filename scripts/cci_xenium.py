"""Stage 2: CCI per Haniffa Xenium section with LIANA+ rank_aggregate (consensus resource),
grouped by CCI_GROUPS (T cells split into T_TRM / Treg / T_other).
Sections: healthy, non-lesional and lesional skin in AD and psoriasis. One result table per
section in data/processed/cci_xenium/<sample>.tsv.gz (restartable). Run via scripts/run_limited.sh."""
import sys, time
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc, liana as li
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cci import PROCESSED
from cci.io import haniffa_xenium_index, load_haniffa_xenium
from cci.celltypes import UNASSIGNED, cci_group
from cci.resource import resource
RES = resource()

N_PERMS = int(sys.argv[1]) if len(sys.argv) > 1 else 100
ONLY = sys.argv[2:]  # optional sample ids
out = PROCESSED / "cci_xenium"; out.mkdir(parents=True, exist_ok=True)
idx = haniffa_xenium_index()
idx = idx[idx.condition.isin(["healthy", "nonlesional", "lesional"]) & idx.disease.isin(["AD", "psoriasis", "healthy"])]
if ONLY:
    idx = idx[idx.sample_id.isin(ONLY)]
print(len(idx), "sections", flush=True)
for s in idx.sample_id:
    f = out / f"{s}.tsv.gz"
    if f.exists():
        continue
    t = time.time()
    a = load_haniffa_xenium(s)
    a.obs["cci_group"] = cci_group(a.obs["celltype"], a.obs["celltype_fine"])
    a = a[a.obs.cci_group.astype(str) != UNASSIGNED].copy()
    keep = a.obs.cci_group.value_counts()
    a = a[a.obs.cci_group.isin(keep[keep >= 20].index)].copy()
    a.obs["cci_group"] = a.obs["cci_group"].cat.remove_unused_categories()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    li.mt.rank_aggregate(a, groupby="cci_group", resource=RES, expr_prop=0.1,
                         use_raw=False, n_perms=N_PERMS, seed=0, verbose=False)
    r = a.uns["liana_res"]
    r.insert(0, "sample_id", s)
    r.to_csv(f.with_suffix(".part"), sep="\t", index=False, compression="gzip")
    f.with_suffix(".part").replace(f)
    print(f"{s}: {a.n_obs} cells, {len(r)} interactions, {time.time() - t:.0f}s", flush=True)
print("done", flush=True)
