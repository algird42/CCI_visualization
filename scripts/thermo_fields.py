"""Thermodynamic read-outs of the Studio ligand-field model (prototype).

Same field as the page (web/studio/index.html, simulate / FL): for each cytokine the steady state of
    D lap(c) - k c - u(x) c + s(x) = 0,   k = D / lambda^2,
on an 8 um grid with no-flux edges, IL-23 -> T-cell activation gate, field in units where x = 1 half-occupies
the receptor (fieldRef). Time and length are in grid units (D = 1, h = 8 um), energies in RT (kT per molecule).

Per cell (Xenium windows) or per spot (Visium), for the keratinocyte cytokines IL17, IL22, TNF, IL13, IFNG:
  mu      = ln x                          chemical potential of the ligand at the cell, relative to Kd
  theta   = x / (1 + x)                   receptor occupancy (Langmuir = Fermi function of mu)
  chi     = theta (1 - theta)             susceptibility d theta / d mu (= occupancy variance, fluctuation-dissipation)
  omega   = -sum ln(1 + x)                grand potential of the cell's receptor sites (signal free energy)
  dF_ref  = sum x ln(x/x0) - x + x0       non-equilibrium free energy of the local milieu vs healthy skin (x0 = healthy KC mean)
  sigma   = |grad x|^2 / x                local entropy production of diffusion (J . X, Fick + ideal mu)
            + (u + k)(x - x0) ln(x/x0)      capture and decay terms (mass action, >= 0), irreversible steps closed by the healthy level x0
  info    = KL(Bern(theta) || Bern(mean))  bits the receptor state carries about the cell's position in the pattern;
                                          its mean over cells is the mutual information I(position; receptor state)
Plus per section: total dissipation, pattern free energy (Falasco et al. 2018) and the Landauer bound kT ln2 * I.
Landscape: U = -ln p(z) of the measured 4 keratinocyte programs (Gaussian KDE over all six windows).

Writes reports/thermo/cells_<id>.tsv, reports/thermo/summary.tsv, reports/thermo/visium_spots.tsv and figures.
Runs on the data in web/studio/data only (no processed AnnData needed).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.stats import gaussian_kde, spearmanr

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "web" / "studio" / "data"
OUT = ROOT / "reports" / "thermo"

G2T = {"KC_basal": "KCb", "KC_suprabasal": "KCs", "KC_appendage": "APP", "Melanocyte": "MEL", "Fibroblast": "FIB",
       "Endothelial": "END", "Pericyte_SMC": "PER", "Schwann_neural": "SCH", "T_TRM": "TH17", "Treg": "T",
       "T_other": "T", "ILC_NK": "NK", "B_plasma": "B", "DC": "DC", "LC": "DC", "Mono_Mac": "MAC",
       "Mast_cell": "MAST", "Neutrophil": "NEU"}
# --- must match the page (FL, BASE, UPT, gates) ---
FL = [
    dict(id="IL23", genes=["IL23A"], src={"DC": 1, "MAC": .3}, rcv=["TH17", "T"]),
    dict(id="IL17", base=0, genes=["IL17A", "IL17F"], src={"TH17": 1, "T": .3, "NK": .3}, gate=1, rcv=["KCb", "KCs"]),
    dict(id="IL22", base=0, genes=["IL22"], src={"TH17": .6, "T": .3, "NK": .4}, gate=1, rcv=["KCb", "KCs"]),
    dict(id="TNF", base=.1, genes=["TNF"], src={"DC": .6, "MAC": .6, "TH17": .3, "T": .2}, gate=1, rcv=["KCb", "KCs"]),
    dict(id="IL13", base=0, genes=["IL13", "IL4"], src={"TH17": .6, "T": .4, "MAST": .5, "NK": .3}, gate=1, rcv=["KCb", "KCs"]),
    dict(id="IFNG", base=0, genes=["IFNG"], src={"TH17": .5, "T": .5, "NK": .6}, gate=1, rcv=["KCb", "KCs"]),
]
KCF = ["IL17", "IL22", "TNF", "IL13", "IFNG"]
GH, BASE, UPT, KH, TGATE = 8.0, .3, .08, 3.0, ["TH17", "T", "NK"]
FLOOR = 1e-3  # lower bound of the reference level x0 (irreversible steps need a finite back-reaction)
WINDOWS = ["HEALTHY-1", "PSO-NL-CE5", "PSO-L-CE5", "PSO-L-CE4", "AD-NL-BK22", "AD-L-BK22"]
sig = lambda z: 1 / (1 + np.exp(-z))  # noqa: E731
occ = lambda x: x / (1 + x)  # noqa: E731


def lap(nx, ny):
    idx = np.arange(nx * ny).reshape(ny, nx)
    r, c = [], []
    for a, b in [(idx[:, :-1], idx[:, 1:]), (idx[:-1, :], idx[1:, :])]:
        r += [a.ravel(), b.ravel()]
        c += [b.ravel(), a.ravel()]
    r, c = np.concatenate(r), np.concatenate(c)
    A = sp.csr_matrix((-np.ones(len(r)), (r, c)), shape=(nx * ny, nx * ny))
    return A + sp.diags(-np.asarray(A.sum(1)).ravel())


def solve(L, src, upt, k):
    return spsolve((L + sp.diags(k + upt)).tocsc(), src)


def unit_level(lam, gh):
    nx = ny = 61
    src = np.zeros(nx * ny); src[30 * nx + 30] = 1
    c = solve(lap(nx, ny), src, np.zeros(nx * ny), (gh / lam) ** 2)
    d = 30 / gh; i0 = int(d); t = d - i0
    return c[30 * nx + 30 + i0] * (1 - t) + c[30 * nx + 30 + i0 + 1] * t


def fields(xy, ty, cnt, W, H, lam, gh=GH):
    """The page's simulate() without perturbation. Returns per-cytokine grid fields (Kd units), uptake grids, grid shape, voxel of each cell."""
    nx, ny = int(W // gh) + 1, int(H // gh) + 1
    N = nx * ny
    vox = np.clip(np.rint(xy[:, 1] / gh), 0, ny - 1).astype(int) * nx + np.clip(np.rint(xy[:, 0] / gh), 0, nx - 1).astype(int)
    L, k, U = lap(nx, ny), (gh / lam) ** 2, unit_level(lam, gh)
    aT = np.zeros(len(ty))
    F, UP = {}, {}
    for f in FL:
        s = np.zeros(len(ty))
        for t, wt in f["src"].items():
            m = ty == t
            v = wt * (f.get("base", BASE) + sum(cnt.get(g, np.zeros(len(ty)))[m] for g in f["genes"]))
            if f.get("gate") and t in TGATE:
                v = v * (.2 + .8 * aT[m])
            s[m] = v
        src = np.bincount(vox, weights=s, minlength=N)
        upt = np.bincount(vox, weights=UPT * np.isin(ty, f["rcv"]), minlength=N)
        c = solve(L, src, upt, k) / (U * KH)
        F[f["id"]], UP[f["id"]] = c, upt
        if f["id"] == "IL23":
            aT = np.where(np.isin(ty, TGATE), sig(4 * (occ(c[vox]) - .4)), 0)
    return F, UP, (nx, ny), vox, k


def thermo(F, UP, shape, vox, k, x0):
    """Per-voxel thermodynamic maps for each keratinocyte cytokine; returns per-cell dict and grid dict."""
    nx, ny = shape
    cell, grid = {}, {}
    for cid in KCF:
        c = np.maximum(F[cid], 1e-12)
        g = c.reshape(ny, nx)
        gy, gx = np.gradient(g)
        s_diff = ((gx ** 2 + gy ** 2) / g).ravel()           # D |grad c|^2 / c, D = 1
        a = np.log(c / x0[cid])                              # affinity of capture/decay vs the healthy level
        s_cap = UP[cid] * (c - x0[cid]) * a                   # net uptake flux x affinity, >= 0 (reverse rate set by x0)
        s_dec = k * (c - x0[cid]) * a                        # net decay flux x affinity, >= 0
        grid[cid] = dict(c=c, s_diff=s_diff, s_tot=s_diff + s_cap + s_dec)
        xc = c[vox]
        cell[cid] = dict(x=xc, mu=np.log(xc), theta=occ(xc), s_diff=s_diff[vox], s_cap=s_cap[vox], s_dec=s_dec[vox],
                         dF=xc * np.log(xc / x0[cid]) - xc + x0[cid])
    return cell, grid


def kl_bern(p, q):
    p, q = np.clip(p, 1e-9, 1 - 1e-9), np.clip(q, 1e-9, 1 - 1e-9)
    return (p * np.log2(p / q) + (1 - p) * np.log2((1 - p) / (1 - q)))


def load_window(wid):
    d = json.loads((DATA / f"{wid}.json").read_text())
    C = np.array(d["cells"], float)
    xy, ty = C[:, :2], np.array([G2T.get(d["groups"][int(i)], "OTH") for i in C[:, 2]])
    n = len(C)
    cnt = {}
    for g, pairs in d["expr"].items():
        v = np.zeros(n)
        for i, c in pairs:
            if i < n:
                v[i] += c
        cnt[g] = v
    prog = {p: np.array([np.nan if v is None else v for v in vals], float) for p, vals in d["prog"].items()}
    return d, xy, ty, cnt, prog


def main(lam=50.0):
    OUT.mkdir(parents=True, exist_ok=True)
    # 1) healthy reference levels x0 at keratinocytes
    d, xy, ty, cnt, _ = load_window("HEALTHY-1")
    F, UP, shape, vox, k = fields(xy, ty, cnt, d["width"], d["height"], lam)
    kc = np.isin(ty, ["KCb", "KCs"])
    x0 = {c: max(FLOOR, float(F[c][vox[kc]].mean())) for c in KCF}
    print("healthy reference x0", {c: round(v, 4) for c, v in x0.items()})
    rows, cells_all, grids = [], [], {}
    for wid in WINDOWS:
        d, xy, ty, cnt, prog = load_window(wid)
        F, UP, shape, vox, k = fields(xy, ty, cnt, d["width"], d["height"], lam)
        cell, grid = thermo(F, UP, shape, vox, k, x0)
        grids[wid] = dict(shape=shape, grid=grid, xy=xy, ty=ty)
        kc = np.isin(ty, ["KCb", "KCs"])
        df = pd.DataFrame({"window": wid, "x": xy[:, 0], "y": xy[:, 1], "type": ty, "kc": kc})
        for cid in KCF:
            for key in ["x", "mu", "theta", "s_diff", "dF"]:
                df[f"{key}_{cid}"] = cell[cid][key]
        th = np.stack([cell[c]["theta"] for c in KCF], 1)
        df["omega"] = -np.log1p(np.stack([cell[c]["x"] for c in KCF], 1)).sum(1)
        df["chi_IL17"] = th[:, 0] * (1 - th[:, 0])
        df["dF_total"] = sum(cell[c]["dF"] for c in KCF)
        df["sigma_diff"] = sum(cell[c]["s_diff"] for c in KCF)
        df["sigma_total"] = sum(cell[c]["s_diff"] + cell[c]["s_cap"] + cell[c]["s_dec"] for c in KCF)
        tbar = th[kc].mean(0)
        df["info_bits"] = np.where(kc, sum(kl_bern(th[:, j], tbar[j]) for j in range(len(KCF))), np.nan)
        for p, v in prog.items():
            df[f"prog_{p}"] = v
        for c in ["omega", "chi_IL17", "dF_total", "sigma_diff", "sigma_total", "info_bits"]:
            df.loc[~kc, c] = np.nan if c == "info_bits" else df.loc[~kc, c]
        df.round(5).to_csv(OUT / f"cells_{wid}.tsv", sep="\t", index=False)
        cells_all.append(df)
        # section-level numbers (per keratinocyte / per grid voxel)
        area = shape[0] * shape[1]
        r = {"window": wid, "condition": d["condition"], "disease": d["disease"], "n_kc": int(kc.sum())}
        for c in ["theta_IL17", "dF_total", "omega", "sigma_diff", "sigma_total", "info_bits"]:
            r[f"mean_{c}"] = float(df.loc[kc, c].mean())
        r["sigma_tissue_per_voxel"] = float(sum(grid[c]["s_tot"].sum() for c in KCF) / area)
        r["pattern_F_per_voxel"] = float(sum((lambda g: (g * np.log(g / g.mean()) - g + g.mean()).sum())(grid[c]["c"]) for c in KCF) / area)
        r["landauer_kTln2_per_kc"] = r["mean_info_bits"]  # minimal erasure cost of that information, in kT ln2 per cell
        m = kc & np.isfinite(df["prog_IL17"])
        for c in ["theta_IL17", "mu_IL17", "dF_total", "omega", "sigma_diff", "sigma_total", "info_bits", "chi_IL17"]:
            r[f"rho_{c}_vs_IL17prog"] = float(spearmanr(df.loc[m, c], df.loc[m, "prog_IL17"]).statistic)
        rows.append(r)
    S = pd.DataFrame(rows)
    # 2) landscape U = -ln p(programs) over all windows' keratinocytes
    A = pd.concat(cells_all, ignore_index=True)
    P = ["prog_IL17", "prog_TNF", "prog_IFN", "prog_T2"]
    m = A["kc"] & A[P].notna().all(1)
    Z = A.loc[m, P].to_numpy().T
    kde = gaussian_kde(Z, bw_method=.4)
    A.loc[m, "U_landscape"] = -np.log(kde(Z) + 1e-300)
    S = S.merge(A[m].groupby("window")["U_landscape"].mean().rename("mean_U_landscape"), on="window")
    rho = [spearmanr(A.loc[m & (A.window == w), "dF_total"], A.loc[m & (A.window == w), "U_landscape"]).statistic for w in S.window]
    S["rho_dF_vs_U"] = rho
    rho_all = spearmanr(A.loc[m, "dF_total"], A.loc[m, "U_landscape"]).statistic
    print("pooled Spearman dF_total vs U_landscape:", round(float(rho_all), 3))
    S.round(4).to_csv(OUT / "summary.tsv", sep="\t", index=False)
    A[["window", "x", "y", "U_landscape"]].dropna().round(4).to_csv(OUT / "landscape_kc.tsv", sep="\t", index=False)
    print(S.round(3).T.to_string())
    np.savez_compressed(OUT / "grids.npz", **{f"{w}__{c}__{k2}": g["grid"][c][k2].reshape(g["shape"][1], g["shape"][0])
                                               for w, g in grids.items() for c in KCF for k2 in ["c", "s_diff", "s_tot"]})
    return S, A, grids, x0


def visium(lam=50.0, gh=25.0):
    """Composition-only version on Castillo Visium: sources = cell-type fraction x type weight (no ligand counts)."""
    V = json.loads((DATA / "visium.json").read_text())
    vt = {"T_cell": "T", "DC": "DC", "LC": "DC", "Mono_Mac": "MAC", "Mast_cell": "MAST", "ILC_NK": "NK",
          "KC_basal": "KCb", "KC_suprabasal": "KCs"}
    out = []
    for sec in V["sections"]:
        P = np.array(sec["spots"], float)
        xy = P[:, :2] + 2 * gh
        frac = P[:, 3:] / 100
        W, H = xy[:, 0].max() + 2 * gh, xy[:, 1].max() + 2 * gh
        nx, ny = int(W // gh) + 1, int(H // gh) + 1
        vox = np.clip(np.rint(xy[:, 1] / gh), 0, ny - 1).astype(int) * nx + np.clip(np.rint(xy[:, 0] / gh), 0, nx - 1).astype(int)
        L, k, U = lap(nx, ny), (gh / lam) ** 2, unit_level(lam, gh)
        ftype = {t: frac[:, i] for i, t in enumerate(V["types"])}
        res = {"section": sec["id"], "condition": sec["condition"], "x": P[:, 0], "y": P[:, 1],
               "region": [sec["region_names"][int(i)] for i in P[:, 2]]}
        kcf = ftype["KC_basal"] + ftype["KC_suprabasal"]
        dF = np.zeros(len(P)); sdiff = np.zeros(len(P)); om = np.zeros(len(P))
        for f in FL[1:]:
            s = sum(wt * sum(ftype[g] for g, tt in vt.items() if tt == t) for t, wt in f["src"].items()) * 10  # ~10 cells per spot
            src = np.bincount(vox, weights=s, minlength=nx * ny)
            upt = np.bincount(vox, weights=UPT * 10 * kcf, minlength=nx * ny)
            c = np.maximum(solve(L, src, upt, k) / (U * KH), 1e-12)
            g = c.reshape(ny, nx); gy, gx = np.gradient(g)
            sd = ((gx ** 2 + gy ** 2) / g).ravel()
            xc = c[vox]
            res[f"x_{f['id']}"] = xc
            sdiff += sd[vox]; om -= np.log1p(xc)
            res[f"_raw_{f['id']}"] = xc
        res["omega"], res["sigma_diff"] = om, sdiff
        out.append(pd.DataFrame({k2: v for k2, v in res.items() if not k2.startswith("_raw")}))
    D = pd.concat(out, ignore_index=True)
    # reference: healthy sections' epidermis mean
    href = D[(D.condition == "healthy") & D.region.str.contains("Epidermis|keratinocytes")]
    for cid in KCF:
        x0 = max(FLOOR, float(href[f"x_{cid}"].mean()))
        D[f"dF_{cid}"] = D[f"x_{cid}"] * np.log(D[f"x_{cid}"] / x0) - D[f"x_{cid}"] + x0
    D["dF_total"] = D[[f"dF_{c}" for c in KCF]].sum(1)
    D.round(5).to_csv(OUT / "visium_spots.tsv", sep="\t", index=False)
    print(D.groupby(["section", "condition"])[["dF_total", "omega", "sigma_diff"]].mean().round(4).to_string())
    return D


if __name__ == "__main__":
    lam = float(sys.argv[1]) if len(sys.argv) > 1 else 50.0
    main(lam)
    visium(lam)
