"""Measured (atlas) CCI changes for the Perturbation Studio page.

From the stage-2 sample-level comparisons (Haniffa scRNA, LIANA+ per sample, Mann-Whitney + BH)
writes web/studio/data/cci_measured.json: {contrast: [{lr, source, target, pathway, before, after,
fs_before, fs_after, fdr}]} where before = reference condition mean lr_means, after = lesional (or
non-lesional) mean. Keeps the 250 largest significant (FDR < 0.05) changes, plus every IL-17/IL-23/type 2/IL-22/TNF/IFN pair with FDR < 0.25.
"""
import json, sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cci import PROCESSED, ROOT
from cci.pathways import pathway

MAX = 250
KEY_PW = {"IL-17", "IL-23", "Type 2 (IL-4/13, IL-31, TSLP, IL-33)", "IL-22 / IL-20 family", "TNF", "Interferon"}
d = pd.read_csv(PROCESSED / "cci_scrna" / "differential.tsv.gz", sep="\t")
out = {}
for ct, g in d.groupby("contrast"):
    g = g.assign(delta=(g.mean_1 - g.mean_2).abs())
    pw = g.ligand_complex.map(pathway)
    sig = g[g.fdr < 0.05]
    key = g[pw.isin(KEY_PW) & (g.fdr < 0.25)]  # the axes the demo is about, always kept
    keep = pd.concat([key, sig.nlargest(MAX, "delta"), g.nlargest(40, "delta")]).drop_duplicates(
        ["source", "target", "ligand_complex", "receptor_complex"])
    out[ct] = [{"lr": f"{r.ligand_complex}-{r.receptor_complex}", "source": r.source, "target": r.target,
                "pathway": pathway(r.ligand_complex), "before": round(float(r.mean_2), 4),
                "after": round(float(r.mean_1), 4), "fs_before": round(float(r.frac_sig_2), 3),
                "fs_after": round(float(r.frac_sig_1), 3), "n": [int(r.n_2), int(r.n_1)],
                "fdr": float(f"{r.fdr:.3g}")} for r in keep.itertuples()]
    print(ct, len(out[ct]), "fdr<0.05:", int((g.fdr < 0.05).sum()))
f = ROOT / "web" / "studio" / "data" / "cci_measured.json"
f.write_text(json.dumps(out, separators=(",", ":")))
print(f, f.stat().st_size // 1024, "KB")
