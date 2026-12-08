"""Maps of raw ligand counts used by the field model (one panel per gene), for the simple-words doc."""
import sys
sys.path.insert(0, "scripts")
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import thermo_fields as tf

W = sys.argv[1] if len(sys.argv) > 1 else "PSO-L-CE5"
OUT = tf.ROOT / "reports" / "thermo" / "simple"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans"})
GENES = [("IL23A", "IL-23"), ("IL17A", "IL-17"), ("IL17F", "IL-17"), ("IL22", "IL-22"),
         ("TNF", "TNF"), ("IL13", "IL-13"), ("IL4", "IL-13"), ("IFNG", "IFN-γ")]
d, xy, ty, cnt, _ = tf.load_window(W)
src_types = {f["id"]: set(f["src"]) for f in tf.FL}
COL = ["#cce3fd", "#6aabf1", "#2370cd", "#0e3d7e"]  # 1, 2, 3, 4+ counts
fig, ax = plt.subplots(2, 4, figsize=(18, 6.6))
for a, (g, cyt) in zip(ax.ravel(), GENES):
    v = cnt[g]
    used = np.isin(ty, list(src_types[{"IL-23": "IL23", "IL-17": "IL17", "IL-22": "IL22", "TNF": "TNF", "IL-13": "IL13", "IFN-γ": "IFNG"}[cyt]]))
    a.scatter(xy[:, 0], xy[:, 1], s=2, c="#e4e4e4", lw=0)
    for k, cl in enumerate(COL, 1):
        m = (np.minimum(v, 4) == k) & used
        a.scatter(xy[m, 0], xy[m, 1], s=14 + 6 * k, c=cl, lw=.4, edgecolors="#0e3d7e", zorder=3)
    mo = (v > 0) & ~used
    a.scatter(xy[mo, 0], xy[mo, 1], s=14, marker="x", c="#c0504d", lw=.9, zorder=3)
    a.set_xlim(0, 1000); a.set_ylim(560, 0); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values():
        s.set_visible(False)
    a.set_title(f"{g}  →  поле {cyt}\nисточников с счётом > 0: {int(((v > 0) & used).sum())}; транскриптов: {int(v[used].sum())}",
                loc="left", fontsize=9.5)
h = [plt.scatter([], [], s=14 + 6 * k, c=cl, edgecolors="#0e3d7e", lw=.4) for k, cl in enumerate(COL, 1)]
h += [plt.scatter([], [], s=14, marker="x", c="#c0504d"), plt.scatter([], [], s=8, c="#e4e4e4")]
fig.legend(h, ["1 транскрипт", "2", "3", "4 и больше", "счёт есть, но тип клетки не источник (в расчёт не идёт)", "остальные клетки"],
           loc="lower center", ncol=6, frameon=False, fontsize=9.5)
fig.suptitle(f"Сырые счёты генов-цитокинов, которые идут в источники s (окно {W}, {len(xy)} клеток)", x=.01, ha="left", fontsize=12)
fig.subplots_adjust(left=.01, right=.99, top=.86, bottom=.08, wspace=.08, hspace=.32)
fig.savefig(OUT / f"00_expression_{W}.png", dpi=120, facecolor="white")
print(OUT / f"00_expression_{W}.png")
