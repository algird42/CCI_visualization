"""Stage 2: compare CCI between conditions at sample level (not pooled cells).

Per interaction (source, target, ligand, receptor) and sample: strength = LIANA lr_means (0 when the
pair did not pass the expression filter in that sample) and a 'significant' flag (CellPhoneDB p < 0.05).
Contrasts per disease: lesional vs non-lesional, lesional vs healthy, non-lesional vs healthy.
Mann-Whitney U on sample strengths, Benjamini-Hochberg FDR within each contrast.
Usage: python -I scripts/cci_compare.py cci_scrna   (or cci_xenium)"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cci import PROCESSED, ROOT

name = sys.argv[1] if len(sys.argv) > 1 else "cci_scrna"
d = PROCESSED / name
if name == "cci_scrna":
    meta = pd.read_csv(d / "samples.tsv", sep="\t")
else:
    meta = pd.read_csv(PROCESSED / "haniffa_xenium/sections.tsv", sep="\t")
meta = meta[meta.sample_id.map(lambda s: (d / f"{s}.tsv.gz").exists())]
KEY = ["source", "target", "ligand_complex", "receptor_complex"]
tabs = []
for s in meta.sample_id:
    r = pd.read_csv(d / f"{s}.tsv.gz", sep="\t", usecols=["sample_id", *KEY, "lr_means", "cellphone_pvals", "magnitude_rank"])
    tabs.append(r)
long = pd.concat(tabs)
long["sig"] = long.cellphone_pvals < 0.05
long = long.merge(meta[["sample_id", "disease", "condition"]], on="sample_id")
long.to_parquet(d / "all_samples.parquet", index=False)
strength = long.pivot_table(index=KEY, columns="sample_id", values="lr_means", fill_value=0.0)
sig = long.pivot_table(index=KEY, columns="sample_id", values="sig", fill_value=False, aggfunc="max")
m = meta.set_index("sample_id").loc[strength.columns]
print("interactions", strength.shape, "samples per group:\n", m.groupby(["disease", "condition"]).size().to_string(), flush=True)

contrasts = []
for dis in ["psoriasis", "AD"]:
    contrasts += [(dis, ("lesional", dis), ("nonlesional", dis)), (dis, ("lesional", dis), ("healthy", "healthy")),
                  (dis, ("nonlesional", dis), ("healthy", "healthy"))]
res = []
for dis, (c1, d1), (c2, d2) in contrasts:
    a = (m.condition == c1) & (m.disease == d1)
    b = (m.condition == c2) & (m.disease == d2)
    if a.sum() < 3 or b.sum() < 3:
        continue
    A, B = strength.loc[:, a.to_numpy()], strength.loc[:, b.to_numpy()]
    # test interactions significant in at least 30 % of samples of either group
    keep = (sig.loc[:, a.to_numpy()].mean(1) >= 0.3) | (sig.loc[:, b.to_numpy()].mean(1) >= 0.3)
    A, B = A[keep], B[keep]
    p = np.array([mannwhitneyu(x, y, alternative="two-sided").pvalue for x, y in zip(A.to_numpy(), B.to_numpy())])
    q = multipletests(p, method="fdr_bh")[1]
    df = A.index.to_frame(index=False)
    df["contrast"] = f"{dis}: {c1} vs {c2}"
    df["mean_1"], df["mean_2"] = A.mean(1).to_numpy(), B.mean(1).to_numpy()
    df["log2fc"] = np.log2((df.mean_1 + 1e-3) / (df.mean_2 + 1e-3))
    df["frac_sig_1"] = sig.loc[keep, a.to_numpy()].mean(1).to_numpy()
    df["frac_sig_2"] = sig.loc[keep, b.to_numpy()].mean(1).to_numpy()
    df["n_1"], df["n_2"], df["pval"], df["fdr"] = a.sum(), b.sum(), p, q
    res.append(df)
res = pd.concat(res).sort_values(["contrast", "fdr"])
res.to_csv(d / "differential.tsv.gz", sep="\t", index=False, compression="gzip")
summ = res.assign(up=(res.fdr < 0.05) & (res.log2fc > 0), down=(res.fdr < 0.05) & (res.log2fc < 0)) \
          .groupby("contrast")[["up", "down"]].sum().assign(tested=res.groupby("contrast").size())
summ.to_csv(ROOT / f"reports/{name}_differential_summary.tsv", sep="\t")
print(summ.to_string(), flush=True)
# sanity checks from the plan
checks = res[((res.ligand_complex.isin(["IL17A", "IL17F", "IL17A_IL17F", "IL12B_IL23A", "IL22"])) & res.contrast.str.startswith("psoriasis")) |
             ((res.ligand_complex.isin(["IL13", "IL4", "IL31", "TSLP", "CCL17", "CCL22"])) & res.contrast.str.startswith("AD"))]
checks = checks.sort_values(["contrast", "pval"]).groupby("contrast").head(12)
checks.to_csv(ROOT / f"reports/{name}_sanity_checks.tsv", sep="\t", index=False)
print(checks[["contrast", "source", "target", "ligand_complex", "receptor_complex", "mean_1", "mean_2", "log2fc", "frac_sig_1", "frac_sig_2", "fdr"]].round(3).to_string(index=False))
