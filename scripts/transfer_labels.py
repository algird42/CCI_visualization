"""Transfer shared cell-type labels from the Haniffa scRNA atlas to GSE162183, the 10x Xenium preview
and the unannotated healthy Haniffa Xenium sections. Writes data/processed/labels/*.tsv and a report."""
import sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cci import PROCESSED, ROOT
from cci.io import haniffa_scrna_reference, load_gse162183, load_10x_xenium, load_haniffa_xenium, haniffa_xenium_index
from cci.annotate import train_and_transfer

ref = haniffa_scrna_reference()
print("reference", ref.shape, flush=True)
out = PROCESSED / "labels"; out.mkdir(parents=True, exist_ok=True)
idx = haniffa_xenium_index()
healthy = idx[idx.condition == "healthy"].sample_id.tolist()
queries = {"gse162183": load_gse162183(), "10x_xenium": load_10x_xenium()}
for s in healthy:
    queries[f"haniffa_xenium_{s}"] = load_haniffa_xenium(s)
rows = []
for name, q in queries.items():
    lab, prob, acc = train_and_transfer(ref, q)
    pd.DataFrame({"celltype": lab, "prob": prob.round(3)}).to_csv(out / f"{name}.tsv", sep="\t")
    vc = lab.value_counts(normalize=True).round(3)
    rows.append({"query": name, "cells": q.n_obs, "shared_genes": len(ref.var_names.intersection(q.var_names)),
                 "ref_heldout_acc": round(acc, 3), "unassigned_frac": vc.get("Unassigned", 0),
                 **{k: v for k, v in vc.items() if k != "Unassigned"}})
    print(rows[-1], flush=True)
pd.DataFrame(rows).fillna(0).to_csv(ROOT / "reports/label_transfer_summary.tsv", sep="\t", index=False)
