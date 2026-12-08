"""Are the IL-17 field 'hot spots' real? Checks on the Studio Xenium windows.

1. Getis-Ord Gi* of the IL-17 field x at keratinocytes (binary weights, KC within R um incl. itself),
   BH-FDR 0.05, positive z only -> field hot spots. Same statistic on the measured IL-17 program -> measured hot spots.
2. Robustness: lambda = 30 / 50 / 100 um; transcript thinning (each IL17A/F transcript kept with p = 0.5, N_BOOT times)
   -> how often each KC is a hot spot; Jaccard with the baseline set.
3. Overlay: IL-17 program in field-hot vs other KC (difference of means, Spearman of x vs program),
   overlap with measured hot spots (Jaccard, odds ratio), and a permutation null that moves the same IL-17
   transcripts to random T/TRM/NK cells of the window (N_PERM times): is the observed agreement better than
   'inflamed tissue with the same amount of IL-17 placed at random'?
Writes reports/thermo/hotspots/summary.tsv, per-KC tables and figures.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import norm, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import thermo_fields as tf  # noqa: E402

OUT = tf.ROOT / "reports" / "thermo" / "hotspots"
R, ALPHA, N_BOOT, N_PERM = 50.0, 0.05, 100, 200
WINDOWS = ["PSO-L-CE5", "PSO-L-CE4"]
F17 = next(f for f in tf.FL if f["id"] == "IL17")
F23 = next(f for f in tf.FL if f["id"] == "IL23")


class Window:
    """Fixed geometry of one window; IL-17 field for any IL-17 count vector."""

    def __init__(self, wid, lam):
        d, xy, ty, cnt, prog = tf.load_window(wid)
        self.wid, self.xy, self.ty, self.cnt, self.lam = wid, xy, ty, cnt, lam
        self.prog = prog["IL17"]
        gh = tf.GH
        nx, ny = int(d["width"] // gh) + 1, int(d["height"] // gh) + 1
        self.vox = np.clip(np.rint(xy[:, 1] / gh), 0, ny - 1).astype(int) * nx + np.clip(np.rint(xy[:, 0] / gh), 0, nx - 1).astype(int)
        N = nx * ny
        L, k = tf.lap(nx, ny), (gh / lam) ** 2
        self.scale = tf.unit_level(lam, gh) * tf.KH

        def op(rcv):
            upt = np.bincount(self.vox, weights=tf.UPT * np.isin(ty, rcv), minlength=N)
            return sp.linalg.splu((L + sp.diags(k + upt)).tocsc())
        self.N = N
        # IL-23 field (sources DC/MAC, unchanged by IL-17 resampling) -> T-cell activation gate
        s23 = np.zeros(len(ty))
        for t, wt in F23["src"].items():
            m = ty == t
            s23[m] = wt * (tf.BASE + cnt["IL23A"][m])
        c23 = op(F23["rcv"]).solve(np.bincount(self.vox, weights=s23, minlength=N)) / self.scale
        self.aT = np.where(np.isin(ty, tf.TGATE), tf.sig(4 * (tf.occ(c23[self.vox]) - .4)), 0)
        self.lu17 = op(F17["rcv"])
        self.w17 = np.array([F17["src"].get(t, 0.0) for t in ty])
        self.gate = np.where(np.isin(ty, tf.TGATE), .2 + .8 * self.aT, 1.0)
        self.n17 = cnt["IL17A"] + cnt["IL17F"]
        self.kc = np.isin(ty, ["KCb", "KCs"])
        self.donor_cells = np.nonzero(self.w17 > 0)[0]

    def field(self, n17=None):
        n = self.n17 if n17 is None else n17
        s = self.w17 * (0 + n) * self.gate
        c = self.lu17.solve(np.bincount(self.vox, weights=s, minlength=self.N)) / self.scale
        return c[self.vox]


def gistar_weights(xy):
    t = cKDTree(xy)
    pairs = t.query_pairs(R, output_type="ndarray")
    n = len(xy)
    i = np.concatenate([pairs[:, 0], pairs[:, 1], np.arange(n)])
    j = np.concatenate([pairs[:, 1], pairs[:, 0], np.arange(n)])
    return sp.csr_matrix((np.ones(len(i)), (i, j)), shape=(n, n))


def gistar(W, v):
    n = len(v)
    xbar, s = v.mean(), v.std()
    wi = np.asarray(W.sum(1)).ravel()
    num = W @ v - xbar * wi
    den = s * np.sqrt((n * wi - wi ** 2) / (n - 1))  # binary weights: sum w^2 = sum w
    z = num / np.where(den > 0, den, np.inf)
    p = norm.sf(z)
    return z, p


def bh(p, alpha=ALPHA):
    n = len(p)
    o = np.argsort(p)
    thr = alpha * np.arange(1, n + 1) / n
    ok = p[o] <= thr
    cut = np.max(np.nonzero(ok)[0]) if ok.any() else -1
    out = np.zeros(n, bool)
    if cut >= 0:
        out[o[:cut + 1]] = True
    return out


def hot(W, v):
    z, p = gistar(W, v)
    return bh(p) & (z > 0), z


def jacc(a, b):
    u = (a | b).sum()
    return float((a & b).sum() / u) if u else np.nan


def odds(a, b):
    t = np.array([[(a & b).sum(), (a & ~b).sum()], [(~a & b).sum(), (~a & ~b).sum()]], float) + .5
    return float(t[0, 0] * t[1, 1] / (t[0, 1] * t[1, 0]))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    rows = []
    for wid in WINDOWS:
        base = Window(wid, 50.0)
        kc = base.kc & np.isfinite(base.prog)
        idx = np.nonzero(kc)[0]
        W = gistar_weights(base.xy[idx])
        prog = base.prog[idx]
        x50 = base.field()[idx]
        hot50, z50 = hot(W, x50)
        hot_meas, zmeas = hot(W, prog)
        per = pd.DataFrame({"x": base.xy[idx, 0], "y": base.xy[idx, 1], "type": base.ty[idx], "prog_IL17": prog,
                            "x_IL17": x50, "gi_field": z50, "hot_field": hot50, "gi_prog": zmeas, "hot_prog": hot_meas})
        # robustness to lambda
        lam_j = {}
        for lam in (30.0, 100.0):
            wl = Window(wid, lam)
            h, _ = hot(W, wl.field()[idx])
            per[f"hot_field_lam{int(lam)}"] = h
            lam_j[lam] = jacc(hot50, h)
        # transcript thinning
        freq = np.zeros(len(idx))
        jb = []
        for _ in range(N_BOOT):
            n = rng.binomial(base.n17.astype(int), .5)
            h, _ = hot(W, base.field(n)[idx])
            freq += h
            jb.append(jacc(hot50, h))
        per["hot_freq_thinning"] = freq / N_BOOT
        # agreement with measured program
        diff = float(prog[hot50].mean() - prog[~hot50].mean()) if hot50.any() else np.nan
        rho = float(spearmanr(x50, prog).statistic)
        J, OR = jacc(hot50, hot_meas), odds(hot50, hot_meas)
        # permutation null: same transcripts, random T/TRM/NK cells
        tot = base.n17[base.donor_cells]
        null = {"diff": [], "rho": [], "J": []}
        for _ in range(N_PERM):
            n = np.zeros_like(base.n17)
            n[rng.permutation(base.donor_cells)] = tot
            xp = base.field(n)[idx]
            hp, _ = hot(W, xp)
            null["diff"].append(prog[hp].mean() - prog[~hp].mean() if hp.any() else 0.0)
            null["rho"].append(spearmanr(xp, prog).statistic)
            null["J"].append(jacc(hp, hot_meas))
        pv = {k: float((1 + np.sum(np.array(v) >= obs)) / (N_PERM + 1)) for k, v, obs in
              [("diff", null["diff"], diff), ("rho", null["rho"], rho), ("J", null["J"], J)]}
        # same within basal and suprabasal separately (layer confound)
        strat = {}
        for t in ["KCb", "KCs"]:
            m = per.type.to_numpy() == t
            strat[t] = float(spearmanr(x50[m], prog[m]).statistic)
        per.round(4).to_csv(OUT / f"kc_{wid}.tsv", sep="\t", index=False)
        rows.append({"window": wid, "n_kc": len(idx), "il17_source_cells": int((base.n17[base.donor_cells] > 0).sum()),
                     "il17_transcripts": int(tot.sum()), "hot_field_n": int(hot50.sum()), "hot_prog_n": int(hot_meas.sum()),
                     "jaccard_lam30": lam_j[30.0], "jaccard_lam100": lam_j[100.0],
                     "jaccard_thinning_median": float(np.median(jb)), "kc_stable_hot_ge80pct": int((per.hot_freq_thinning >= .8).sum()),
                     "prog_hot_minus_rest": diff, "p_perm_diff": pv["diff"], "null_diff_mean": float(np.mean(null["diff"])),
                     "spearman_x_prog": rho, "p_perm_rho": pv["rho"], "null_rho_mean": float(np.mean(null["rho"])),
                     "spearman_KCb": strat["KCb"], "spearman_KCs": strat["KCs"],
                     "jaccard_field_vs_measured": J, "odds_ratio_field_vs_measured": OR, "p_perm_jaccard": pv["J"],
                     "null_jaccard_mean": float(np.mean(null["J"]))})
        print(pd.Series(rows[-1]).to_string(), flush=True)
    pd.DataFrame(rows).round(4).to_csv(OUT / "summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
