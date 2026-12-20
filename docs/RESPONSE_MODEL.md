# Stage 4, layer 2: keratinocyte response model

## Hybrid receptor availability

Studio selects a separate [hybrid GraphSAGE](../web/studio/data/gnn_hybrid.json) for hybrid receptor availability. The cell-type default and RNA-only sensitivity check use the original weights. Both interactive networks use all sections. The [paired therapy evaluation](../reports/therapy_cv/README.md) refits both models from scratch, keeps every donor out of their own training set and compares predicted changes with real follow-up biopsies. The historical metrics below refer to the original network.

## v2 (original): four response programs and a graph neural network

Data: all 1.67 M cells of 109 Haniffa Xenium 5k sections (25 donors); 556,101 keratinocytes are scored
(`scripts/build_graph_data.py`). Per cell: Studio cell type and the receptor occupancy of five cytokine fields
(IL-17, IL-22, TNF, IL-13 and the new IFN-γ field) from the same ligand-field model as the page.

Targets: 27 genes of the 5k panel detected in at least 5% of keratinocytes, in four programs:

| Program | Genes | Source |
|---|---|---|
| IL-17 | DEFB4A, SERPINB4, ZC3H12A, IL36G, TYMP | psoriasis literature |
| TNF / NF-κB | NFKB2, NFKB1, TNIP1, RELB, MAFF, RIPK2 | CytoSig TNF top responders |
| Interferon | IFIT1, IFIT3, MX1, STAT1, IRF7, OAS1, OAS3, STAT2, IFI44L, RSAD2, GBP1, IRF1 | CytoSig IFN-γ / type I |
| Type 2 | SERPINB4, ALOX15, TNC, DPP4, SOCS1 | IL-13 keratinocyte signatures |

Classic type 2 keratinocyte genes (CCL26, NTRK1, SH2D1B, CA2, CISH…) are missing from the panel or almost never
detected, and AD lesional vs non-lesional keratinocytes differ little on all four programs (section means
0.04–0.10 SD), so the type 2 readout is weak.

Models (`scripts/train_gnn.py`, 5-fold CV, whole donors held out). Correlation of each program score with the
measured one over held-out keratinocytes (median within a section in brackets):

| Model | genes, mean r | IL-17 | TNF | IFN | Type 2 |
|---|---:|---:|---:|---:|---:|
| Layer mean only | 0.04 | 0.14 (0.09) | 0.00 | 0.03 | −0.03 |
| Own field, linear | 0.10 | 0.36 (0.11) | 0.13 | 0.15 | 0.19 |
| Own field, MLP | 0.11 | 0.39 (0.10) | 0.13 | 0.18 | 0.21 |
| GNN, cell types only | 0.11 | 0.28 (0.16) | 0.14 | 0.17 | 0.15 |
| **GNN, cell types + fields** | **0.14** | **0.51 (0.14)** | **0.16** | **0.18** | **0.26** |

Per-cell gene correlations are low because single Xenium transcripts are sparse; program scores are the readout.
The GNN with fields is best on every program, and fields add the most for IL-17 and type 2.

In-silico perturbations (whole lesional sections, occupancy of one cytokine set to 0, change as a share of the
lesional − non-lesional gap of the GNN's predictions): psoriasis, IL-17 off → IL-17 program −60%, IFN −36%,
type 2 −60%; TNF off → TNF program −48%, IFN −44%; IL-13 and IFN-γ off → under 6%.

In the Studio: the GNN runs in the browser on the window's cells (`gnnPredict`), inputs capped at the 99.9th
percentile of training occupancies (`scripts/gnn_reference_levels.py`). Before = measured program (exported by
`scripts/export_studio_programs.py`), After = measured + GNN change; the change is reported as a share of the
circle's excess over non-lesional skin of the same disease. Example: anti-IL-17A in a 300 µm circle of PSO-L-CE5
lowers the IL-17 program by 45% of that excess, TNF −22%, type 2 −48%.

Celcomen comparison: `scripts/celcomen_compare.py` (official package, same sections, folds and genes).

## v1 (superseded): one inflammation score

Logistic model on 6 parameters and an MLP on averaged neighbour features (`scripts/train_response.py`,
`build_response_features.py`): field model r 0.35, neighbour MLP r 0.69 on the 8-gene score; the score followed
IL-17 targets only, so anti-TNF and anti-IL-4Rα had no effect.

### Celcomen result

| Model | genes, mean r | IL-17 | TNF | IFN | Type 2 |
|---|---:|---:|---:|---:|---:|
| Celcomen (official package, 5 epochs) | −0.05 | −0.00 | −0.06 | −0.14 | −0.03 |
| Reference: neighbours' expression of the same genes, ridge (`scripts/neighbour_expr_baseline.py`) | 0.30 | 0.81 (0.12) | 0.20 (0.10) | 0.66 (0.17) | 0.48 (0.16) |

Celcomen's unsupervised energy objective was still falling after 5 epochs (about 13 min per fold; the 15-epoch run
ran out of 5 GB). Read out as the mean-field prediction from neighbours, it does not predict held-out donors.
The reference row shows that neighbours of an inflamed keratinocyte share its state (spatial autocorrelation):
good at telling sections apart, no better than the GNN inside a section, and not usable for interventions.

## Virtual biologic vs real treatment (`scripts/virtual_biologic.py`)

Paired donors: AD baseline → week 12 (9 donors), psoriasis baseline → week 8 resolved (4 donors). The atlas does
not record which drug each donor received. Each virtual drug cuts its cytokine field by 90% over the whole lesional
section; predicted change of the programs (section mean, SD) vs measured change treated − lesional.

| | IL-17 | TNF | IFN | Type 2 |
|---|---:|---:|---:|---:|
| Psoriasis measured | −1.16 | −0.06 | −0.37 | −0.46 |
| anti-IL-17A | −0.21 | −0.00 | −0.03 | −0.09 |
| anti-IL-23 | −0.08 | −0.01 | −0.01 | −0.04 |
| broad (all ×0.3) | −0.20 | −0.03 | −0.06 | −0.10 |
| AD measured | −0.22 | −0.01 | −0.04 | −0.19 |
| anti-IL-4Rα (dupilumab-like) | −0.00 | −0.00 | 0.00 | −0.00 |
| broad (all ×0.3) | −0.05 | −0.03 | −0.04 | −0.03 |

Psoriasis: the ranking of programs matches an IL-17 blocker, but the size is about a fifth of the measured change:
treated plaques reach non-lesional level, which includes immune cells leaving and epidermal remodelling over 8 weeks,
while the model blocks signalling in the unchanged tissue. Anti-IL-23 comes out weaker than anti-IL-17A, unlike the
clinic, because the cascade from IL-23 to T-cell cytokines is a hand-set step. AD: the dupilumab-like scenario predicts
almost nothing, since the panel carries little keratinocyte IL-13 response.
