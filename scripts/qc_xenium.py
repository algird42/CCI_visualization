"""Basic QC + visualization of the Haniffa Xenium 5k skin sections (data/processed/haniffa_xenium/*.h5ad)
and the 10x Xenium hSkin reference section (which, unlike the portal data, keeps control-probe counts).

Writes reports/qc_xenium/: per_section.tsv, per_gene.tsv, ref10x_metrics.tsv, figs/*.png.
Read-only on all inputs. Run: bash scripts/run_limited.sh logs/qc_xenium.log python -I scripts/qc_xenium.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data/processed/haniffa_xenium"
REF = ROOT / "data/raw/xenium_10x_hskin_melanoma/outs"
OUT = ROOT / "reports/qc_xenium"
FIG = OUT / "figs"
FIG.mkdir(parents=True, exist_ok=True)

# reference palette (categorical slots in fixed order), text inks
SLOT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
COND = ["healthy", "nonlesional", "lesional", "treated", "other"]
COND_RU = {"healthy": "здоровая", "nonlesional": "нелезионная", "lesional": "лезионная",
           "treated": "после лечения", "other": "другое"}
COND_COL = dict(zip(COND, SLOT))
CT = ["KC", "T", "Fibroblast", "Myeloid", "VE/Pericyte/muscle", "Sweat gland", "Other", "Unannotated"]
CT_COL = dict(zip(CT, SLOT[:7] + ["#b8b8b8"]))
LOW_COUNTS, LOW_GENES = 20, 10  # "low-quality cell" thresholds used for flagging only

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "figure.dpi": 110,
    "savefig.dpi": 150, "savefig.bbox": "tight", "legend.frameon": False,
})


def short_id(s):
    """'output-XETG00272__0080896__BK72-SKI-28-FO-1-s5__20260413__125221' -> 'BK72-SKI-28-FO-1-s5'"""
    return s.split("__")[2] if s.startswith("output-XETG") else s


def batch_of(s):
    return "relapse run 2026-04" if s.startswith("output-XETG") else "atlas"


def area_mm2(xy, bin_um=50.0):
    """Tissue area as the number of occupied 50x50 um bins (coordinates are in um)."""
    b = np.floor(xy / bin_um).astype(np.int64)
    return len(np.unique(b[:, 0] * 1_000_003 + b[:, 1])) * (bin_um / 1000) ** 2


# ---------------------------------------------------------------- Haniffa 5k sections
meta = pd.read_csv(SRC / "sections.tsv", sep="\t").set_index("sample_id")
idx = pd.read_csv(SRC / "index.tsv", sep="\t")
rows, cells, gene_sum, gene_ncell, n_total = [], [], None, None, 0
for f in idx.file:
    a = ad.read_h5ad(SRC / f)
    X = a.layers["counts"].tocsr()
    counts = np.asarray(X.sum(1)).ravel()
    genes = np.diff(X.indptr)
    if gene_sum is None:
        var_names = a.var_names.to_numpy()
        gene_sum, gene_ncell = np.zeros(a.n_vars), np.zeros(a.n_vars)
    gene_sum += np.asarray(X.sum(0)).ravel()
    gene_ncell += np.bincount(X.indices, minlength=a.n_vars)
    n_total += a.n_obs
    sid = a.obs.sample_id.iloc[0]
    xy = np.asarray(a.obsm["spatial"], dtype=float)
    m = meta.loc[sid]
    ar = area_mm2(xy)
    rows.append(dict(
        sample_id=sid, patient=str(a.obs["Sanger patient ID"].iloc[0]), disease=m.disease,
        condition=m.condition, site_status=m.site_status, n_cells=a.n_obs,
        total_transcripts=int(counts.sum()), median_counts=float(np.median(counts)),
        mean_counts=float(counts.mean()), p05_counts=float(np.percentile(counts, 5)),
        median_genes=float(np.median(genes)), min_counts=int(counts.min()),
        frac_low_counts=float((counts < LOW_COUNTS).mean()), frac_low_genes=float((genes < LOW_GENES).mean()),
        genes_detected=int((np.asarray(X.sum(0)).ravel() > 0).sum()),
        tissue_area_mm2=ar, cells_per_mm2=a.n_obs / ar,
        short_id=short_id(sid), batch=batch_of(sid),
    ))
    cells.append(pd.DataFrame(dict(sample_id=sid, x=xy[:, 0], y=xy[:, 1], counts=counts.astype(np.int32),
                                   genes=genes.astype(np.int32), lvl1=a.obs.lvl1_new.astype(str).values,
                                   lvl5=a.obs.lvl5_annotation.astype(str).values)))
    print(sid, a.n_obs, flush=True)

sec = pd.DataFrame(rows)
cells = pd.concat(cells, ignore_index=True)
# Some sections (the 2026-04 relapse run) carry only the fine lvl5 label: map it to lvl1 by majority over
# the labelled sections. Healthy1/2 are labelled 'beacon_ffpe' (no annotation in the portal).
lab = cells[~cells.lvl1.isin(["nan", "beacon_ffpe"])]
l5_to_l1 = lab.groupby("lvl5").lvl1.agg(lambda v: v.value_counts().index[0])
lvl1 = cells.lvl1.where(cells.lvl1 != "nan", cells.lvl5.map(l5_to_l1).fillna("nan"))
cells["ct"] = np.where(lvl1.isin(["nan", "beacon_ffpe"]), "Unannotated", np.where(lvl1.isin(CT), lvl1, "Other"))
cells["ct"] = pd.Categorical(cells.ct, CT)
comp = pd.crosstab(cells.sample_id, cells.ct, normalize="index").reindex(columns=CT, fill_value=0)
sec = sec.join(comp.add_prefix("frac_"), on="sample_id")
sec["qc_flag"] = np.where((sec.median_counts < 100) | (sec.frac_low_counts > 0.05), "low counts", "")
sec["condition"] = pd.Categorical(sec.condition, COND, ordered=True)
sec = sec.sort_values(["condition", "disease", "median_counts"]).reset_index(drop=True)
sec.to_csv(OUT / "per_section.tsv", sep="\t", index=False, float_format="%.4g")
cells = cells.merge(sec[["sample_id", "condition", "disease"]], on="sample_id")

gene = pd.DataFrame(dict(gene=var_names, total_counts=gene_sum, frac_cells=gene_ncell / n_total))
gene["share_of_all"] = gene.total_counts / gene.total_counts.sum()
gene = gene.sort_values("total_counts", ascending=False)
gene.to_csv(OUT / "per_gene.tsv", sep="\t", index=False, float_format="%.4g")

# ---------------------------------------------------------------- fig 1: per-section QC strips
def per_section_panel(ax, col, label, log=False):
    xs = np.arange(len(sec))
    ax.bar(xs, sec[col], width=0.8, color=[COND_COL[c] for c in sec.condition], linewidth=0)
    ax.set_ylabel(label)
    if log:
        ax.set_yscale("log")
    ax.set_xlim(-0.8, len(sec) - 0.2)
    ax.set_xticks([])
    ax.grid(axis="x", visible=False)


fig, axes = plt.subplots(4, 1, figsize=(12, 9), sharex=True)
per_section_panel(axes[0], "n_cells", "клеток в срезе")
per_section_panel(axes[1], "median_counts", "медиана\nтранскриптов/клетку")
per_section_panel(axes[2], "median_genes", "медиана\nгенов/клетку")
per_section_panel(axes[3], "frac_low_counts", f"доля клеток\n<{LOW_COUNTS} транскриптов")
for x in np.flatnonzero(sec.batch != "atlas"):
    axes[0].annotate("▼", (x, 1), xycoords=("data", "axes fraction"), ha="center", va="bottom", fontsize=6, color=INK2)
axes[0].annotate("▼ = отдельный прогон 2026-04 (рецидив/ремиссия)", (1, 1.08), xycoords="axes fraction", ha="right", fontsize=8, color=INK2)
# condition brackets under the last panel
for c in COND:
    xs = np.flatnonzero(sec.condition == c)
    if len(xs):
        axes[3].annotate(f"{COND_RU[c]} ({len(xs)})", xy=((xs[0] + xs[-1]) / 2, 0), xycoords=("data", "axes fraction"),
                         xytext=(0, -14), textcoords="offset points", ha="center", va="top", color=INK, fontsize=9)
        for ax in axes:
            ax.axvspan(xs[0] - 0.5, xs[-1] + 0.5, color=COND_COL[c], alpha=0.06, linewidth=0)
fig.suptitle(f"QC по срезам: {len(sec)} срезов Xenium 5k, {n_total:,} клеток (сортировка: состояние, болезнь, медиана транскриптов)",
             x=0.01, ha="left", color=INK, fontsize=11)
fig.savefig(FIG / "01_per_section.png")
plt.close(fig)

# ---------------------------------------------------------------- fig 2: per-cell distributions by condition
fig, axes = plt.subplots(1, 3, figsize=(12, 3.6))
for ax, col, lab in [(axes[0], "counts", "транскриптов на клетку"), (axes[1], "genes", "генов на клетку")]:
    bins = np.unique(np.round(np.logspace(0.6, np.log10(cells[col].max() + 1), 45))) + 0.5
    for c in COND:
        v = cells.loc[cells.condition == c, col]
        ax.hist(v, bins=bins, histtype="step", density=True, lw=2, color=COND_COL[c], label=f"{COND_RU[c]} (мед. {np.median(v):.0f})")
    ax.set_xscale("log"); ax.set_xlabel(lab); ax.set_ylabel("плотность")
    ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(0, -0.2), ncol=2)
ax = axes[2]
med = cells.groupby("ct", observed=True).counts.median().reindex(CT)
q = cells.groupby("ct", observed=True).counts.quantile([0.25, 0.75]).unstack().reindex(CT)
ys = np.arange(len(CT))[::-1]
ax.barh(ys, med.values, color=[CT_COL[c] for c in CT], height=0.6)
ax.errorbar(med.values, ys, xerr=[med - q[0.25], q[0.75] - med], fmt="none", ecolor=INK2, lw=1)
ax.set_yticks(ys, CT); ax.set_xlabel("транскриптов на клетку (медиана, IQR)"); ax.grid(axis="y", visible=False)
fig.suptitle("Распределения по клеткам (все срезы)", x=0.01, ha="left", color=INK, fontsize=11)
fig.tight_layout()
fig.savefig(FIG / "02_per_cell.png")
plt.close(fig)

# ---------------------------------------------------------------- fig 3: composition per section
fig, ax = plt.subplots(figsize=(12, 3.8))
bottom = np.zeros(len(sec))
for c in CT:
    v = sec[f"frac_{c}"].values
    ax.bar(np.arange(len(sec)), v, bottom=bottom, width=0.85, color=CT_COL[c], label=c, linewidth=0)
    bottom += v
ax.set_xlim(-0.8, len(sec) - 0.2); ax.set_ylim(0, 1); ax.set_xticks([]); ax.grid(False)
ax.set_ylabel("доля клеток")
for c in COND:
    xs = np.flatnonzero(sec.condition == c)
    if len(xs):
        ax.annotate(COND_RU[c], xy=((xs[0] + xs[-1]) / 2, 0), xycoords=("data", "axes fraction"), xytext=(0, -6),
                    textcoords="offset points", ha="center", va="top", fontsize=9, color=INK)
        ax.axvline(xs[-1] + 0.5, color="white", lw=2)
ax.legend(ncol=8, loc="upper left", bbox_to_anchor=(0, 1.14), fontsize=8)
fig.suptitle("Состав клеточных типов по срезам (тот же порядок срезов, что на рис. 1)", x=0.01, y=1.06, ha="left", color=INK, fontsize=11)
fig.savefig(FIG / "03_composition.png")
plt.close(fig)

# ---------------------------------------------------------------- fig 4: gene-level QC
fig, axes = plt.subplots(1, 2, figsize=(12, 4))
top = gene.head(25)[::-1]
axes[0].barh(top.gene, top.share_of_all * 100, color=SLOT[0], height=0.65)
axes[0].set_xlabel("% всех транскриптов"); axes[0].grid(axis="y", visible=False)
axes[0].set_title(f"25 самых частых генов из {len(gene)} (вместе {gene.head(25).share_of_all.sum()*100:.0f}% транскриптов)",
                  loc="left", fontsize=10, color=INK)
fc = gene.frac_cells.clip(lower=1e-7)
axes[1].hist(np.log10(fc), bins=70, color=SLOT[0])
axes[1].set_xlabel("доля клеток, где ген найден (log10)"); axes[1].set_ylabel("генов")
n_rare = int((gene.frac_cells < 0.001).sum())
axes[1].axvline(-3, color=INK2, lw=1, ls="--")
axes[1].set_title(f"Детекция генов: {n_rare} генов найдены в <0.1% клеток", loc="left", fontsize=10, color=INK)
fig.tight_layout()
fig.savefig(FIG / "04_genes.png")
plt.close(fig)

# ---------------------------------------------------------------- fig 5/6: spatial small multiples of all sections
def montage(kind, fname, title):
    n = len(sec); ncol = 11; nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(ncol * 1.55, nrow * 1.75))
    g = dict(tuple(cells.groupby("sample_id", sort=False)))
    for ax, (_, r) in zip(axes.flat, sec.iterrows()):
        d = g[r.sample_id]
        if len(d) > 15000:
            d = d.sample(15000, random_state=0)
        if kind == "ct":
            ax.scatter(d.x, d.y, s=0.15, c=d.ct.map(CT_COL).astype(str), linewidths=0, rasterized=True)
        else:
            ax.scatter(d.x, d.y, s=0.15, c=np.log10(d.counts), cmap="viridis", vmin=1, vmax=3.3, linewidths=0, rasterized=True)
        ax.set_aspect("equal", adjustable="datalim"); ax.invert_yaxis(); ax.axis("off")
        ax.set_title(r.short_id.replace("_", " ")[:28], fontsize=5.2, color=INK, pad=1)
        ax.add_patch(plt.Rectangle((0, 0), 1, 0.035, transform=ax.transAxes, color=COND_COL[r.condition], clip_on=False))
    for ax in axes.flat[n:]:
        ax.axis("off")
    if kind == "ct":
        hs = [plt.Line2D([], [], marker="o", ls="", color=CT_COL[c], label=c, ms=6) for c in CT]
    else:
        sm = plt.cm.ScalarMappable(cmap="viridis", norm=plt.Normalize(1, 3.3))
        cax = fig.add_axes([0.80, 0.975, 0.15, 0.006]); cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
        cb.set_ticks([1, 2, 3], labels=["10", "100", "1000"]); cb.ax.tick_params(labelsize=7)
        cb.set_label("транскриптов на клетку", fontsize=7); cb.ax.xaxis.set_label_position("top")
        hs = []
    hs += [plt.Rectangle((0, 0), 1, 1, color=COND_COL[c], label=f"полоска: {COND_RU[c]}") for c in COND]
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.01, top=0.95, wspace=0.05, hspace=0.25)
    fig.legend(handles=hs, ncol=len(hs), loc="lower left", bbox_to_anchor=(0.01, 0.96), fontsize=7)
    fig.suptitle(title, x=0.01, y=0.99, ha="left", color=INK, fontsize=12)
    fig.savefig(FIG / fname, dpi=170)
    plt.close(fig)


montage("ct", "05_spatial_celltype.png", "Все срезы: клетки, окрашенные по типу")
montage("counts", "06_spatial_counts.png", "Все срезы: клетки, окрашенные по числу транскриптов")

# ---------------------------------------------------------------- fig 7: close-up examples, one per condition
picks = []
for c in COND:
    s = sec[(sec.condition == c) & (sec.batch == "atlas")]
    if len(s):
        picks.append(s.iloc[(s.n_cells - s.n_cells.median()).abs().argsort().iloc[0]])
fig, axes = plt.subplots(3, len(picks), figsize=(3.4 * len(picks), 10.5))
for j, r in enumerate(picks):
    d = cells[cells.sample_id == r.sample_id]
    for i in range(3):
        ax = axes[i, j]
        if i == 0:
            ax.scatter(d.x, d.y, s=0.6, c=d.ct.map(CT_COL).astype(str), linewidths=0, rasterized=True)
            ax.set_title(f"{COND_RU[r.condition]}, {r.disease}\n{r.short_id}\n{r.n_cells:,} клеток", fontsize=8, color=INK)
        elif i == 1:
            sc = ax.scatter(d.x, d.y, s=0.6, c=np.log10(d.counts), cmap="viridis", vmin=1, vmax=3.3, linewidths=0, rasterized=True)
        else:
            ax.scatter(d.x, d.y, s=0.6, c=d.genes, cmap="magma_r", vmin=0, vmax=np.percentile(cells.genes, 99), linewidths=0, rasterized=True)
        ax.set_aspect("equal"); ax.invert_yaxis(); ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
        for sp in ax.spines.values():
            sp.set_visible(False)
        if i == 2:
            xmin, ymax = d.x.min(), d.y.max()
            ax.plot([xmin, xmin + 1000], [ymax + 150] * 2, color=INK, lw=2)
            ax.text(xmin + 500, ymax + 260, "1 мм", ha="center", va="top", fontsize=7)
axes[0, 0].set_ylabel("тип клетки"); axes[1, 0].set_ylabel("log10 транскриптов"); axes[2, 0].set_ylabel("генов на клетку")
hs = [plt.Line2D([], [], marker="o", ls="", color=CT_COL[c], label=c, ms=6) for c in CT]
fig.legend(handles=hs, ncol=8, loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=8)
fig.colorbar(sc, ax=axes[1, :], shrink=0.6, pad=0.01).set_label("log10 транскриптов")
fig.colorbar(plt.cm.ScalarMappable(cmap="magma_r", norm=plt.Normalize(0, np.percentile(cells.genes, 99))),
             ax=axes[2, :], shrink=0.6, pad=0.01).set_label("генов на клетку")
fig.savefig(FIG / "07_examples.png")
plt.close(fig)

# ---------------------------------------------------------------- 10x reference section: control probes, areas
ref = pd.read_parquet(REF / "cells.parquet")
ref["neg"] = ref.control_probe_counts + ref.control_codeword_counts
tot = ref.transcript_counts + ref.neg + ref.unassigned_codeword_counts
ms = pd.read_csv(REF / "metrics_summary.csv")
import json
panel = json.load(open(REF / "gene_panel.json"))
types = pd.Series([t["type"]["descriptor"] for t in panel["payload"]["targets"]]).value_counts()
n_genes = int(types.get("gene", 0))
n_negp = int(types.drop("gene", errors="ignore").sum())
ref_m = dict(
    n_cells=len(ref), median_transcripts=float(ref.transcript_counts.median()),
    median_cell_area_um2=float(ref.cell_area.median()), median_nucleus_area_um2=float(ref.nucleus_area.median()),
    neg_control_rate_per_cell=float(ref.neg.sum() / tot.sum()),
    frac_cells_zero_transcripts=float((ref.transcript_counts == 0).mean()),
    panel_genes=n_genes, panel_control_targets=n_negp,
)
for c in ms.columns:
    if any(k in c for k in ("control", "decoded", "fraction", "median", "num_cells", "per_100um2", "cells_detected")):
        ref_m["10x_" + c] = ms[c].iloc[0]
pd.Series(ref_m).dropna().rename_axis("metric").rename("value").to_csv(OUT / "ref10x_metrics.tsv", sep="\t", float_format="%.6g")

fig, axes = plt.subplots(1, 4, figsize=(14, 3.5))
axes[0].hist(ref.transcript_counts.clip(upper=np.percentile(ref.transcript_counts, 99.5)), bins=80, color=SLOT[0])
axes[0].set_xlabel("транскриптов на клетку"); axes[0].set_ylabel("клеток")
axes[1].hist(ref.cell_area.clip(upper=np.percentile(ref.cell_area, 99.5)), bins=80, color=SLOT[0], label="клетка")
axes[1].hist(ref.nucleus_area.clip(upper=np.percentile(ref.cell_area, 99.5)), bins=80, histtype="step", lw=2, color=SLOT[1], label="ядро")
axes[1].set_xlabel("площадь, мкм²"); axes[1].legend()
rate = (ref.neg / tot.replace(0, np.nan)).dropna()
axes[2].hist(rate.clip(upper=0.2), bins=60, color=SLOT[0])
axes[2].set_xlabel("доля негативных контролей в клетке"); axes[2].set_yscale("log")
axes[3].scatter(ref.x_centroid, ref.y_centroid, s=0.1, c=np.log10(ref.transcript_counts + 1), cmap="viridis", linewidths=0, rasterized=True)
axes[3].set_aspect("equal"); axes[3].invert_yaxis(); axes[3].axis("off"); axes[3].set_title("log10 транскриптов", fontsize=9)
fig.suptitle(f"Эталонный срез 10x (кожа, меланома, панель {n_genes} генов): {len(ref):,} клеток, "
             f"негативные контроли {ref_m['neg_control_rate_per_cell']*100:.3f}% событий в клетках; "
             f"adjusted neg. probe rate (10x) {ref_m.get('10x_adjusted_negative_control_probe_rate', np.nan)*100:.3f}%",
             x=0.01, ha="left", color=INK, fontsize=11)
fig.tight_layout()
fig.savefig(FIG / "08_ref10x.png")
plt.close(fig)

# web-sized copies of the figures for the dashboard
from PIL import Image
(OUT / "web").mkdir(exist_ok=True)
for png in sorted(FIG.glob("*.png")):
    im = Image.open(png).convert("RGB")
    if im.width > 2400:
        im = im.resize((2400, round(im.height * 2400 / im.width)), Image.LANCZOS)
    im.save(OUT / "web" / (png.stem + ".webp"), quality=82)

print(sec.describe().T.to_string())
print(pd.Series(ref_m).to_string())
