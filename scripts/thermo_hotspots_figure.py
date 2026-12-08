"""Figure for scripts/thermo_hotspots.py (needs its kc_<window>.tsv and summary.tsv)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
sys.path.insert(0, str(Path(__file__).resolve().parent))
import thermo_fields as tf  # noqa: E402

D = tf.ROOT / "reports" / "thermo" / "hotspots"
BLUE = LinearSegmentedColormap.from_list("b", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans"})
S = pd.read_csv(D / "summary.tsv", sep="\t").set_index("window")
WIN = [("PSO-L-CE5", "Псориаз, очаг CE5 (12 клеток-источников, 28 транскриптов IL-17)"),
       ("PSO-L-CE4", "Псориаз, очаг CE4 (2 клетки-источника, 3 транскрипта IL-17)")]
fig, ax = plt.subplots(2, 3, figsize=(18, 8.2))
for r, (w, lab) in enumerate(WIN):
    k = pd.read_csv(D / f"kc_{w}.tsv", sep="\t")
    d, xy, ty, cnt, _ = tf.load_window(w)
    src = (cnt["IL17A"] + cnt["IL17F"] > 0) & np.isin(ty, ["TH17", "T", "NK"])
    for a in ax[r]:
        a.scatter(xy[:, 0], xy[:, 1], s=2, c="#e6e6e6", lw=0)
        a.scatter(k.x, k.y, s=3, c="#cfcfcf", lw=0)
    # 1 field hot spots coloured by stability under transcript thinning
    h = k[k.hot_field]
    im = ax[r, 0].scatter(h.x, h.y, s=7, c=h.hot_freq_thinning, cmap=BLUE, norm=Normalize(0, 1), lw=0)
    ax[r, 0].scatter(xy[src, 0], xy[src, 1], s=40, marker="*", c="#e8a33d", edgecolors="#7a4f00", lw=.5, zorder=4)
    # 2 measured program hot spots
    m = k[k.hot_prog]
    ax[r, 1].scatter(m.x, m.y, s=7, c="#c0504d", lw=0)
    # 3 overlap
    both = k.hot_field & k.hot_prog
    ax[r, 2].scatter(k.x[k.hot_field & ~k.hot_prog], k.y[k.hot_field & ~k.hot_prog], s=7, c="#84b9f3", lw=0, label="только поле")
    ax[r, 2].scatter(k.x[~k.hot_field & k.hot_prog], k.y[~k.hot_field & k.hot_prog], s=7, c="#f2a7a5", lw=0, label="только измерено")
    ax[r, 2].scatter(k.x[both], k.y[both], s=9, c="#5b2a86", lw=0, label="совпало")
    s = S.loc[w]
    titles = [f"Горячие точки поля IL-17: {int(s.hot_field_n)} KC\nцвет = доля прогонов с выбрасыванием половины транскриптов,\nгде точка осталась горячей; ★ — клетки-источники",
              f"Горячие точки измеренной программы IL-17: {int(s.hot_prog_n)} KC\n(гены DEFB4A, SERPINB4, ZC3H12A, IL36G, TYMP)",
              f"Совпадение: Жаккар {s.jaccard_field_vs_measured:.2f} (случайно {s.null_jaccard_mean:.2f}, p = {s.p_perm_jaccard:.3f})\nотношение шансов {s.odds_ratio_field_vs_measured:.1f}; ρ(x, программа) = {s.spearman_x_prog:.2f} (случайно {s.null_rho_mean:.2f})"]
    for j, a in enumerate(ax[r]):
        a.set_xlim(0, 1000); a.set_ylim(560, 0); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
        for sp_ in a.spines.values():
            sp_.set_visible(False)
        a.set_title(titles[j], loc="left", fontsize=9)
    fig.text(.03, [.865, .43][r], lab, fontsize=11, weight="bold")
    if r == 0:
        ax[r, 2].legend(loc="lower left", fontsize=8.5, frameon=False, markerscale=2.5)
cb = fig.colorbar(im, cax=fig.add_axes([0.03, 0.035, 0.2, 0.014]), orientation="horizontal")
cb.outline.set_visible(False); cb.set_label("устойчивость горячей точки (0–1)", fontsize=9)
fig.suptitle("Проверка очагов IL-17. Горячие точки Getis–Ord Gi* (соседи в 50 мкм, FDR 5%) для поля и для измеренного ответа кератиноцитов",
             x=.01, ha="left", fontsize=12)
fig.subplots_adjust(left=.03, right=.99, top=.8, bottom=.1, wspace=.05, hspace=.62)
fig.savefig(D / "hotspots.png", dpi=120, facecolor="white")
print(D / "hotspots.png")
