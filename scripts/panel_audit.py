"""Stage 5, step 0: what the Xenium 5k panel can carry for the cytokine pathway app.

The app needs, for every cytokine it lets you block: the ligand (who secretes it), the receptor
complex (who can hear it), the intracellular relay (what a receptor blocker or a JAK inhibitor would
hit) and a readout of target genes, some of which are themselves ligands - that is what closes the
loop "block one cytokine, see the others move".

reports/key_cytokine_genes_in_panels.tsv already says which genes are on the panel. Being on the
panel is not enough: a gene detected in 0.1 % of the cells that should express it carries no signal.
So this script measures, per cell-type group, the share of cells with at least one count, pooled over
a sample of sections, and turns that into a per-pathway verdict.

Writes reports/panel_audit/gene_detection.tsv (one row per pathway x role x gene),
reports/panel_audit/by_celltype.tsv (ligand detection per cell-type group),
reports/panel_audit/pathway_verdict.tsv and reports/PANEL_AUDIT.md.

Usage: python scripts/panel_audit.py [n_sections_per_condition]
"""
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, "src")
from cci import ROOT  # noqa: E402
from cci.celltypes import CCI_GROUPS, UNASSIGNED, cci_group  # noqa: E402
from cci.io import haniffa_xenium_index, load_haniffa_xenium  # noqa: E402

OUT = ROOT / "reports" / "panel_audit"
PER_CONDITION = 2  # sections per (disease, condition) cell

KC = ["KC_basal", "KC_suprabasal"]
TC = ["T_TRM", "Treg", "T_other"]
APC = ["DC", "LC", "Mono_Mac"]
STROMA = ["Fibroblast", "Endothelial", "Pericyte_SMC"]

# Thresholds for the verdict: share of cells of the relevant group with >= 1 count.
MIN_LIGAND = 0.005
MIN_RECEPTOR = 0.02
MIN_TARGET = 0.05
MIN_TARGETS_NEEDED = 3

# Each pathway: who sends it, who hears it, and the four roles the app draws.
# "receptor" holds complexes: a complex works only if every subunit is on the panel.
# Target genes that are themselves ligands are what carries the cascade to the next cytokine.
PATHWAYS = {
    "IL17": dict(
        label="IL-17A/F", senders=TC + ["ILC_NK"], receivers=KC,
        ligands=["IL17A", "IL17F"],
        receptor=[["IL17RA", "IL17RC"], ["IL17RA"]],
        relay=["TRAF3IP2", "TRAF6", "NFKBIZ", "CHUK", "IKBKB"],
        tfs=["NFKB1", "RELA", "NFKBIZ"],
        targets=["DEFB4A", "SERPINB3", "SERPINB4", "LCN2", "ZC3H12A", "TYMP", "IL36G", "CCL20",
                 "CXCL1", "CXCL8", "S100A7", "S100A8", "S100A9"]),
    "IL22": dict(
        label="IL-22", senders=TC + ["ILC_NK"], receivers=KC,
        ligands=["IL22"],
        receptor=[["IL22RA1", "IL10RB"], ["IL20RA", "IL20RB"]],
        relay=["JAK1", "TYK2"],
        tfs=["STAT3"],
        targets=["SERPINB3", "SERPINB4", "S100A7", "S100A8", "S100A9", "KRT6A", "KRT16", "TYMP"]),
    "IL23": dict(
        label="IL-23", senders=APC, receivers=TC,
        ligands=["IL23A", "IL12B"],
        receptor=[["IL23R", "IL12RB1"]],
        relay=["JAK2", "TYK2"],
        tfs=["STAT3", "STAT4", "RORC"],
        targets=["IL17A", "IL17F", "IL22", "IL26", "CCR6"]),
    "TNF": dict(
        label="TNF", senders=APC + TC, receivers=KC + STROMA,
        ligands=["TNF"],
        receptor=[["TNFRSF1A"], ["TNFRSF1B"]],
        relay=["TRADD", "TRAF2", "RIPK1", "CHUK", "IKBKB", "TNIP1"],
        tfs=["NFKB1", "NFKB2", "RELB", "RELA", "MAFF"],
        targets=["NFKB1", "NFKB2", "TNIP1", "RELB", "MAFF", "RIPK2", "CXCL1", "CXCL2", "CCL20",
                 "IL1B", "ICAM1", "NFKBIA"]),
    "IL13": dict(
        label="IL-13 / IL-4 (type 2)", senders=TC + ["Mast_cell", "ILC_NK"], receivers=KC,
        ligands=["IL13", "IL4"],
        receptor=[["IL4R", "IL13RA1"], ["IL4R", "IL2RG"], ["IL13RA2"]],
        relay=["JAK1", "JAK2", "JAK3", "TYK2"],
        tfs=["STAT6"],
        targets=["CCL26", "SERPINB4", "ALOX15", "TNC", "DPP4", "POSTN", "CA2", "SOCS1", "NTRK1"]),
    "IFNG": dict(
        label="IFN-gamma", senders=TC + ["ILC_NK"], receivers=KC + STROMA,
        ligands=["IFNG"],
        receptor=[["IFNGR1", "IFNGR2"]],
        relay=["JAK1", "JAK2"],
        tfs=["STAT1", "IRF1"],
        targets=["GBP1", "CXCL9", "CXCL10", "CXCL11", "STAT1", "IRF1", "HLA-DRA", "PSMB9"]),
    "IFN1": dict(
        label="Type I IFN", senders=APC, receivers=KC,
        ligands=["IFNA1", "IFNB1", "IFNL1"],
        receptor=[["IFNAR1", "IFNAR2"]],
        relay=["JAK1", "TYK2"],
        tfs=["STAT1", "STAT2", "IRF7", "IRF9"],
        targets=["MX1", "IFIT1", "IFIT3", "ISG15", "OAS1", "OAS3", "RSAD2", "IFI44L"]),
    "IL36": dict(
        label="IL-36", senders=KC, receivers=KC + APC,
        ligands=["IL36G", "IL36A", "IL36B"],
        receptor=[["IL1RL2", "IL1RAP"]],
        relay=["MYD88", "IRAK1", "IRAK4"],
        tfs=["NFKB1", "RELA"],
        targets=["DEFB4A", "CXCL1", "CXCL8", "CCL20", "IL36G", "LCN2"]),
    "IL1B": dict(
        label="IL-1 beta", senders=APC + KC, receivers=KC + STROMA,
        ligands=["IL1B", "IL1A"],
        receptor=[["IL1R1", "IL1RAP"]],
        relay=["MYD88", "IRAK1", "IRAK4"],
        tfs=["NFKB1", "RELA"],
        targets=["CXCL1", "CXCL8", "IL6", "CCL20", "PTGS2", "NFKBIA"]),
    "CCL20": dict(
        label="CCL20 (recruits T cells)", senders=KC, receivers=TC + APC,
        ligands=["CCL20"],
        receptor=[["CCR6"]],
        relay=["GNAI1", "GNAI2"],
        tfs=[],
        targets=["IL17A", "IL17F", "IL22"]),
    "CXCL8": dict(
        label="CXCL8 / CXCL1 (recruits neutrophils)", senders=KC, receivers=["Neutrophil"] + APC,
        ligands=["CXCL8", "CXCL1", "CXCL2"],
        receptor=[["CXCR1"], ["CXCR2"]],
        relay=["GNAI2"],
        tfs=[],
        targets=["IL1B", "TNF"]),
    "CXCL9": dict(
        label="CXCL9/10/11 (recruits Th1)", senders=KC + APC, receivers=TC + ["ILC_NK"],
        ligands=["CXCL9", "CXCL10", "CXCL11"],
        receptor=[["CXCR3"]],
        relay=["GNAI2"],
        tfs=[],
        targets=["IFNG"]),
    "TSLP": dict(
        label="TSLP", senders=KC, receivers=APC + TC,
        ligands=["TSLP"],
        receptor=[["CRLF2", "IL7R"]],
        relay=["JAK1", "JAK2"],
        tfs=["STAT5A", "STAT5B"],
        targets=["IL13", "IL4", "CCL17", "CCL22"]),
    "IL31": dict(
        label="IL-31 (itch)", senders=TC, receivers=["Schwann_neural"] + KC,
        ligands=["IL31"],
        receptor=[["IL31RA", "OSMR"]],
        relay=["JAK1", "JAK2"],
        tfs=["STAT3"],
        targets=["NPPB", "TRPV1"]),
    "IL33": dict(
        label="IL-33 (alarmin)", senders=KC + STROMA, receivers=["Mast_cell", "ILC_NK"] + TC,
        ligands=["IL33"],
        receptor=[["IL1RL1", "IL1RAP"]],
        relay=["MYD88", "IRAK1"],
        tfs=["NFKB1"],
        targets=["IL13", "IL4", "IL5"]),
    "OSM": dict(
        label="Oncostatin M", senders=APC, receivers=KC + STROMA,
        ligands=["OSM", "IL6"],
        receptor=[["OSMR", "IL6ST"], ["IL6R", "IL6ST"]],
        relay=["JAK1", "JAK2", "TYK2"],
        tfs=["STAT3"],
        targets=["SOCS3", "LCN2", "S100A8", "S100A9"]),
    "TGFB": dict(
        label="TGF-beta", senders=STROMA + APC, receivers=KC + STROMA,
        ligands=["TGFB1", "TGFB2", "TGFB3"],
        receptor=[["TGFBR1", "TGFBR2"]],
        relay=["SMAD2", "SMAD3", "SMAD4"],
        tfs=["SMAD3", "SMAD4"],
        targets=["SERPINE1", "COL1A1", "ACTA2", "CTGF", "CCN2"]),
}
ROLES = ["ligand", "receptor", "relay", "tf", "target"]


def gene_roles():
    """(pathway, role, gene, complex_id) rows, in a stable order, duplicates kept per role."""
    rows = []
    for pw, d in PATHWAYS.items():
        for g in d["ligands"]:
            rows.append((pw, "ligand", g, ""))
        for i, cx in enumerate(d["receptor"]):
            for g in cx:
                rows.append((pw, "receptor", g, f"c{i + 1}"))
        for g in d["relay"]:
            rows.append((pw, "relay", g, ""))
        for g in d["tfs"]:
            rows.append((pw, "tf", g, ""))
        for g in d["targets"]:
            rows.append((pw, "target", g, ""))
    return rows


def pick_sections(per_condition):
    """A few sections per (disease, condition), the largest first, so every axis is represented.

    sections.tsv does not always carry n_cells; haniffa_xenium_index() merges it with index.tsv,
    which usually does. Without it the order falls back to the sample id, which is still stable.
    """
    try:
        meta = haniffa_xenium_index()
    except Exception as e:  # noqa: BLE001
        print("index merge failed, using sections.tsv alone:", e, flush=True)
        meta = pd.read_csv(ROOT / "data" / "processed" / "haniffa_xenium" / "sections.tsv", sep="\t")
    if "frac_unassigned" in meta:  # sections the authors left unannotated carry no cell types
        meta = meta[meta["frac_unassigned"].fillna(0) < 0.5]
    meta = meta[~meta["condition"].astype(str).isin(["other", "unknown"])]
    if "n_cells" in meta:
        meta = meta[meta["n_cells"].fillna(1e9) >= 5000]
        meta = meta.sort_values(["disease", "condition", "n_cells"], ascending=[True, True, False])
    else:
        meta = meta.assign(n_cells=np.nan).sort_values(["disease", "condition", "sample_id"])
    return meta.groupby(["disease", "condition"], observed=True).head(per_condition).reset_index(drop=True)


def main():
    per_condition = int(sys.argv[1]) if len(sys.argv) > 1 else PER_CONDITION
    OUT.mkdir(parents=True, exist_ok=True)
    rows = gene_roles()
    genes = sorted({g for _, _, g, _ in rows})
    groups = CCI_GROUPS + ["Neutrophil", UNASSIGNED]
    gidx = {g: i for i, g in enumerate(groups)}

    sections = pick_sections(per_condition)
    pos = np.zeros((len(genes), len(groups)))   # cells with >= 1 count
    tot = np.zeros(len(groups))                 # cells
    on_panel, used = {}, []
    for r in sections.itertuples():
        try:
            a = load_haniffa_xenium(r.sample_id)
        except Exception as e:  # noqa: BLE001
            print("skip", r.sample_id, e, flush=True)
            continue
        g = np.asarray(cci_group(a.obs["celltype"], a.obs["celltype_fine"]).astype(str))
        fine = a.obs["celltype_fine"].astype(str).to_numpy()
        g = np.where(fine == "Neutrophil", "Neutrophil", g)
        gi = np.array([gidx.get(x, gidx[UNASSIGNED]) for x in g])
        tot += np.bincount(gi, minlength=len(groups))
        X = sp.csc_matrix(a.X)
        vi = {v: i for i, v in enumerate(a.var_names)}
        for j, gene in enumerate(genes):
            on_panel[gene] = gene in vi
            if gene not in vi:
                continue
            hit = (X[:, vi[gene]].toarray().ravel() > 0).astype(float)
            pos[j] += np.bincount(gi, weights=hit, minlength=len(groups))
        used.append((r.sample_id, str(r.disease), str(r.condition), int(a.n_obs)))
        print("done", r.sample_id, r.disease, r.condition, a.n_obs, flush=True)

    if not used:
        raise SystemExit("no sections could be loaded")

    def share(gene, types):
        """Share of cells of these groups with >= 1 count of the gene."""
        j = genes.index(gene)
        cols = [gidx[t] for t in types if t in gidx]
        n = tot[cols].sum()
        return float(pos[j][cols].sum() / n) if n else float("nan")

    all_types = [t for t in groups if t != UNASSIGNED]
    det = []
    for pw, role, gene, cx in rows:
        d = PATHWAYS[pw]
        det.append(dict(
            pathway=pw, label=d["label"], role=role, gene=gene, complex=cx,
            on_panel=on_panel.get(gene, False),
            det_all=round(share(gene, all_types), 5) if on_panel.get(gene) else np.nan,
            det_senders=round(share(gene, d["senders"]), 5) if on_panel.get(gene) else np.nan,
            det_receivers=round(share(gene, d["receivers"]), 5) if on_panel.get(gene) else np.nan))
    det = pd.DataFrame(det)
    det.to_csv(OUT / "gene_detection.tsv", sep="\t", index=False)

    # ligand detection per cell-type group: who could secrete what
    lig = sorted({g for _, role, g, _ in rows if role == "ligand" and on_panel.get(g)})
    by_type = pd.DataFrame(
        [[round(float(pos[genes.index(g)][gidx[t]] / tot[gidx[t]]), 5) if tot[gidx[t]] else np.nan
          for t in all_types] for g in lig], index=lig, columns=all_types)
    by_type.index.name = "gene"
    by_type.to_csv(OUT / "by_celltype.tsv", sep="\t")

    # per-pathway verdict
    ver = []
    for pw, d in PATHWAYS.items():
        sub = det[det["pathway"] == pw]
        lg = sub[sub["role"] == "ligand"]
        ligand_ok = bool((lg["det_senders"] >= MIN_LIGAND).any())
        best_cx, cx_state = "", "none"
        for i, cx in enumerate(d["receptor"]):
            tag = f"c{i + 1}"
            part = sub[(sub["role"] == "receptor") & (sub["complex"] == tag)]
            if not part["on_panel"].all():
                continue
            ok = bool((part["det_receivers"] >= MIN_RECEPTOR).all())
            if ok:
                best_cx, cx_state = "+".join(cx), "ok"
                break
            if cx_state == "none":
                best_cx, cx_state = "+".join(cx), "weak"
        relay = sub[sub["role"].isin(["relay", "tf"])]
        tgt = sub[sub["role"] == "target"]
        n_targets = int((tgt["det_receivers"] >= MIN_TARGET).sum())
        # target genes that are themselves ligands somewhere: these carry the cascade
        all_ligands = {g for _, role, g, _ in rows if role == "ligand"}
        casc = sorted({r.gene for r in tgt.itertuples()
                       if r.gene in all_ligands and r.det_receivers >= MIN_LIGAND})
        verdict = ("blockable" if ligand_ok and cx_state != "none" and n_targets >= MIN_TARGETS_NEEDED
                   else "partial" if ligand_ok and n_targets >= 1
                   else "no")
        ver.append(dict(
            pathway=pw, label=d["label"], verdict=verdict,
            ligand_best=lg.sort_values("det_senders", ascending=False)["gene"].iloc[0] if len(lg) else "",
            ligand_det_senders=round(float(lg["det_senders"].max()), 5) if len(lg) else np.nan,
            receptor_complex=best_cx, receptor_state=cx_state,
            relay_on_panel=f"{int(relay['on_panel'].sum())}/{len(relay)}",
            targets_detected=f"{n_targets}/{len(tgt)}",
            cascade_ligands=",".join(casc)))
    ver = pd.DataFrame(ver).sort_values(["verdict", "pathway"])
    ver.to_csv(OUT / "pathway_verdict.tsv", sep="\t", index=False)

    write_report(ver, det, used, per_condition)
    print(ver.to_string(index=False), flush=True)


def write_report(ver, det, used, per_condition):
    n_sec = len(used)
    cells = sum(u[3] for u in used)
    lines = [
        "# Panel audit: what the Xenium 5k panel can carry for the cytokine pathway app",
        "",
        f"Pooled over {n_sec} sections ({cells:,} cells), up to {per_condition} per (disease, condition) cell, "
        "largest first. Numbers are the share of cells of the relevant group with at least one count "
        "(`scripts/panel_audit.py`).",
        "",
        f"A pathway counts as **blockable** when a ligand is seen in >= {MIN_LIGAND:.1%} of its sender cells, "
        f"a full receptor complex is on the panel, and >= {MIN_TARGETS_NEEDED} target genes reach "
        f"{MIN_TARGET:.0%} of the receiver cells. `partial` means the readout is thin, `no` means the app "
        "cannot honestly offer this blocker.",
        "",
        "| Pathway | Verdict | Ligand (share in senders) | Receptor | Relay on panel | Targets detected | Carries on to |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in ver.itertuples():
        lig = f"{r.ligand_best} {r.ligand_det_senders:.3%}" if r.ligand_best and r.ligand_det_senders == r.ligand_det_senders else "-"
        rec = f"{r.receptor_complex} ({r.receptor_state})" if r.receptor_complex else "not on panel"
        lines.append(f"| {r.label} | {r.verdict} | {lig} | {rec} | {r.relay_on_panel} | "
                     f"{r.targets_detected} | {r.cascade_ligands or '-'} |")
    missing = sorted(set(det.loc[~det["on_panel"], "gene"]))
    lines += [
        "",
        "## Genes the app would want but the panel does not carry",
        "",
        ", ".join(missing) if missing else "none",
        "",
        "## Sections used",
        "",
        "| Section | Disease | Condition | Cells |",
        "| --- | --- | --- | --- |",
    ]
    for s, dis, cond, n in used:
        lines.append(f"| {s} | {dis} | {cond} | {n:,} |")
    lines += [
        "",
        "Caveat: detection in Xenium is a floor, not the truth. A cytokine mRNA is short-lived and the "
        "probe set is small, so a low share can mean a quiet gene or a hard one to catch. The audit only "
        "says what the app can show without inventing data.",
        "",
    ]
    (ROOT / "reports" / "PANEL_AUDIT.md").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
