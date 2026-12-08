"""Figures for scripts/thermo_fields.py: maps of the thermodynamic read-outs and section-level bars."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "thermo"
BLUE = LinearSegmentedColormap.from_list("blue", ["#f4f8fe", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.edgecolor": GRID, "font.family": "DejaVu Sans"})
WIN = [("HEALTHY-1", "Здоровая кожа"), ("PSO-L-CE5", "Псориаз, очаг (CE5)"), ("AD-L-BK22", "Атопический дерматит, очаг")]
KCF = ["IL17", "IL22", "TNF", "IL13", "IFNG"]


def maps():
    G = np.load(OUT / "grids.npz")
    cols = [("mu", "μ лиганда IL-17 = ln(c/Kd), RT"), ("sigma", "Производство энтропии σ (все 5 цитокинов)"),
            ("dF", "ΔF клетки относительно здоровой кожи"), ("info", "Информация рецепторов, бит")]
    fig, ax = plt.subplots(len(WIN), 4, figsize=(17, 2.75 * len(WIN) + .9))
    norms = {"mu": Normalize(-8, 1), "sigma": LogNorm(1e-4, 1), "dF": LogNorm(1e-2, 30), "info": Normalize(0, 1.5)}
    ims = {}
    for r, (w, lab) in enumerate(WIN):
        df = pd.read_csv(OUT / f"cells_{w}.tsv", sep="\t")
        kc, ot = df[df.kc], df[~df.kc]
        mu = np.log(np.maximum(G[f"{w}__IL17__c"], 1e-12))
        sg = np.maximum(sum(G[f"{w}__{c}__s_tot"] for c in KCF), 1e-6)
        ext = (0, mu.shape[1] * 8, mu.shape[0] * 8, 0)
        ims["mu"] = ax[r, 0].imshow(mu, cmap=BLUE, norm=norms["mu"], extent=ext)
        ims["sigma"] = ax[r, 1].imshow(sg, cmap=BLUE, norm=norms["sigma"], extent=ext)
        for j, key, col in [(2, "dF", "dF_total"), (3, "info", "info_bits")]:
            ax[r, j].scatter(ot.x, ot.y, s=2, c="#d9d9d9", lw=0)
            v = kc[col].clip(lower=norms[key].vmin if key == "dF" else None)
            ims[key] = ax[r, j].scatter(kc.x, kc.y, s=4, c=v, cmap=BLUE, norm=norms[key], lw=0)
            ax[r, j].set_xlim(0, 1000); ax[r, j].set_ylim(560, 0)
        for j in range(4):
            ax[r, j].set_xticks([]); ax[r, j].set_yticks([]); ax[r, j].set_aspect("equal")
            for s in ax[r, j].spines.values():
                s.set_visible(False)
            if r == 0:
                ax[r, j].set_title(cols[j][1], fontsize=10, loc="left")
        ax[r, 0].set_ylabel(lab, fontsize=10)
    for j, (k, _) in enumerate(cols):
        cb = fig.colorbar(ims[k], ax=ax[:, j], orientation="horizontal", fraction=.035, pad=.03)
        cb.outline.set_visible(False)
    fig.suptitle("Термодинамические скоры поверх поля цитокинов (окна 1000×560 мкм Xenium 5k, λ = 50 мкм). "
                 "Серые точки — не кератиноциты.", x=.01, ha="left", fontsize=11)
    fig.savefig(OUT / "thermo_maps.png", dpi=130, bbox_inches="tight", facecolor="white")


def bars():
    S = pd.read_csv(OUT / "summary.tsv", sep="\t")
    names = {"HEALTHY-1": "Здоровая", "PSO-NL-CE5": "Псориаз НО", "PSO-L-CE5": "Псориаз О (CE5)", "PSO-L-CE4": "Псориаз О (CE4)",
             "AD-NL-BK22": "АД НО", "AD-L-BK22": "АД О"}
    met = [("mean_dF_total", "ΔF, среднее по KC"), ("sigma_tissue_per_voxel", "σ ткани на воксель"),
           ("pattern_F_per_voxel", "Свободная энергия узора"), ("mean_info_bits", "Информация, бит/KC\n(= граница Ландауэра, kT ln2)"),
           ("mean_U_landscape", "Ландшафт U = −ln p, среднее по KC")]
    fig, ax = plt.subplots(1, len(met), figsize=(17, 3.6))
    y = np.arange(len(S))
    for a, (c, t) in zip(ax, met):
        v = S[c].to_numpy()
        a.barh(y, v, color=["#338ced" if cond == "lesional" else "#9dc8f7" for cond in S.condition], height=.62)
        if c not in ("mean_U_landscape", "mean_info_bits"):
            a.set_xscale("log")
        a.set_yticks(y, [names[w] for w in S.window] if a is ax[0] else [""] * len(y))
        a.invert_yaxis(); a.set_title(t, fontsize=10, loc="left")
        a.grid(axis="x", color=GRID, lw=.6); a.set_axisbelow(True)
        for s in ["top", "right", "left"]:
            a.spines[s].set_visible(False)
        for yi, vi in zip(y, v):
            a.text(vi, yi, f" {vi:.3g}", va="center", fontsize=8, color=INK)
    fig.text(.01, -.04, "Тёмные столбцы — очаги поражения, светлые — здоровая и непоражённая кожа (НО). Ось x в логарифмическом масштабе, кроме информации и ландшафта.",
             fontsize=9, color=MUTED)
    fig.savefig(OUT / "thermo_sections.png", dpi=130, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    maps()
    bars()
