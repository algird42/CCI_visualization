# Panel audit: what the Xenium 5k panel can carry for the cytokine pathway app

Pooled over 12 sections (270,582 cells), up to 2 per (disease, condition) cell, largest first. Numbers are the share of cells of the relevant group with at least one count (`scripts/panel_audit.py`).

A pathway counts as **blockable** when a ligand is seen in >= 0.5% of its sender cells, a full receptor complex is on the panel, and >= 3 target genes reach 5% of the receiver cells. `partial` means the readout is thin, `no` means the app cannot honestly offer this blocker.

| Pathway | Verdict | Ligand (share in senders) | Receptor | Relay on panel | Targets detected | Carries on to |
| --- | --- | --- | --- | --- | --- | --- |
| IL-13 / IL-4 (type 2) | blockable | IL13 0.561% | IL4R+IL13RA1 (ok) | 5/5 | 4/9 | - |
| TNF | blockable | TNF 3.234% | TNFRSF1A (ok) | 10/11 | 4/12 | - |
| CCL20 (recruits T cells) | no | CCL20 0.415% | CCR6 (ok) | 2/2 | 0/3 | IL22 |
| CXCL8 / CXCL1 (recruits neutrophils) | no | CXCL2 0.356% | CXCR1 (weak) | 1/1 | 0/2 | IL1B,TNF |
| CXCL9/10/11 (recruits Th1) | no | CXCL9 0.898% | CXCR3 (ok) | 1/1 | 0/1 | - |
| Type I IFN | no | IFNL1 0.060% | IFNAR1+IFNAR2 (weak) | 5/6 | 6/8 | - |
| IFN-gamma | no | IFNG 0.329% | IFNGR1+IFNGR2 (ok) | 4/4 | 3/8 | - |
| IL-17A/F | no | IL17F 0.239% | IL17RA (ok) | 6/8 | 5/13 | IL36G |
| IL-1 beta | no | IL1B 0.345% | IL1R1+IL1RAP (ok) | 5/5 | 0/6 | - |
| IL-31 (itch) | no | IL31 0.007% | not on panel | 3/3 | 0/2 | - |
| IL-33 (alarmin) | no | IL33 2.554% | IL1RL1+IL1RAP (ok) | 3/3 | 0/3 | IL13 |
| Oncostatin M | no | OSM 0.421% | IL6R+IL6ST (ok) | 4/4 | 1/4 | - |
| IL-22 | partial | IL22 1.462% | IL22RA1+IL10RB (ok) | 3/3 | 2/8 | - |
| IL-23 | partial | IL12B 0.588% | IL23R+IL12RB1 (weak) | 5/5 | 1/5 | IL22 |
| IL-36 | partial | IL36G 6.879% | IL1RL2+IL1RAP (ok) | 5/5 | 2/6 | IL36G |
| TGF-beta | partial | TGFB1 2.981% | TGFBR1+TGFBR2 (ok) | 5/5 | 1/5 | - |
| TSLP | partial | TSLP 1.032% | not on panel | 4/4 | 1/4 | - |

## Genes the app would want but the panel does not carry

ACTA2, CA2, COL1A1, CRLF2, CTGF, CXCL1, CXCL8, HLA-DRA, IL17RC, IL20RA, IL20RB, IL31RA, IL36A, IL36B, IL7R, IRF9, ISG15, KRT16, KRT6A, LCN2, NFKBIA, NFKBIZ, OSMR, PSMB9, S100A7, S100A8, S100A9, SERPINB3, TRADD

## Sections used

| Section | Disease | Condition | Cells |
| --- | --- | --- | --- |
| output-XETG00272__0080896__BK72-SKI-0-FO-1-s5_BK72-SKI-22-FO-1-s5__20260413__125221 | AD | lesional | 27,877 |
| BK23_Lesional Baseline | AD | lesional | 24,433 |
| BK23_Non-lesional Baseline | AD | nonlesional | 17,684 |
| BK30_Non-lesional Baseline | AD | nonlesional | 16,910 |
| 3D_BK25_week12-D2 | AD | treated | 41,325 |
| BK39_Week 12 | AD | treated | 32,058 |
| Lesional_CE3-SKI-24-FO-1-S22-A1 | psoriasis | lesional | 22,124 |
| Lesional_Baseline_resolved_CE3-SKI-24-FO-1-S22_replicate | psoriasis | lesional | 21,443 |
| Baseline_resolved_CE5-SKI-27-FO-1-S22-B1 | psoriasis | nonlesional | 15,680 |
| Baseline_resolved_CE5-SKI-27-FO-1-S22_replicate | psoriasis | nonlesional | 15,256 |
| Week 8 (resolved)_CE5-SKI-27-FO-4-S22-E1 | psoriasis | treated | 18,088 |
| Week 8 (resolved)_CE5-SKI-27-FO-4-S22_replicate | psoriasis | treated | 17,704 |

Caveat: detection in Xenium is a floor, not the truth. A cytokine mRNA is short-lived and the probe set is small, so a low share can mean a quiet gene or a hard one to catch. The audit only says what the app can show without inventing data.
