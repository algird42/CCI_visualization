# Datasets (inventory as of 3 December 2026)

All raw files live in `data/raw/` and are not in git. To download again: `setsid nohup bash scripts/fetch_all.sh &`.
Processed files in `data/processed/` are built by the scripts in `scripts/` and are also outside git.

| Dataset | Type | Contents | Conditions | Loader (`src/cci/io.py`) |
| --- | --- | --- | --- | --- |
| Haniffa spatial skin atlas, Xenium 5k ([Steele et al.](https://www.biorxiv.org/content/10.64898/2026.03.20.713219v1.full)) | Xenium, 4993 genes | 110 sections, 1.67 M cells, raw counts, centroid coordinates, `lvl5_annotation`, `niche19` niches | AD: lesional 21 sections, non-lesional 10, treated 19, remission / other 24. Psoriasis: lesional 8, non-lesional 16, treated 10. Healthy: 2 sections from one donor, no cell-type annotation | `load_haniffa_xenium(sample_id)`, section list `haniffa_xenium_index()` |
| Haniffa scRNA atlas | scRNA-seq, 32,732 genes | 1.73 M cells; a balanced subset is used: ≤100 cells per (sample, type), healthy skin, AD and psoriasis only | healthy 160 samples; AD lesional 36, non-lesional 24; psoriasis lesional 27, non-lesional 23; treated 16 | `load_haniffa_scrna()` |
| [Castillo et al., Sci Immunol 2023](https://datacatalog.med.nyu.edu/dataset/10587) (Zenodo 7562864) | Visium | 30 sections, 16,424 spots, 36,601 genes, `Spatial.regions`, PASI | healthy 7 sections (3 donors); psoriasis non-lesional 5, lesional 6; psoriatic arthritis non-lesional 4, lesional 8 | `load_castillo()` |
| [GSE162183](https://pmc.ncbi.nlm.nih.gov/articles/PMC12439697/) | scRNA-seq | 24,234 cells, 19,968 genes, no cell-type labels | healthy 3, psoriasis 3 | `load_gse162183()` |
| [10x Xenium Human Skin preview](https://www.10xgenomics.com/datasets/human-skin-preview-data-xenium-human-skin-gene-expression-panel-1-standard) | Xenium, 282 genes | 1 melanoma section, 106,980 cells, no cell-type labels | one condition | `load_10x_xenium()` |

## Shared AnnData layout

- `.X` and `layers['counts']`: raw counts (float32, sparse).
- `obs`: `dataset`, `sample_id`, `donor_id`, `condition` (healthy / nonlesional / lesional / treated / other), `disease`, `celltype` (shared vocabulary), `celltype_fine` (original label).
- `obsm['spatial']`: coordinates in micrometres (Xenium: cell centroids; Visium: spot centres, 100 µm pitch).

## Shared cell-type vocabulary

15 types + `Unassigned`, see `src/cci/celltypes.py`; the Haniffa mapping is in `docs/celltype_mapping_haniffa.tsv`:
KC_basal, KC_suprabasal, KC_appendage, Melanocyte, Fibroblast, Endothelial, Pericyte_SMC, Schwann_neural, T_cell, ILC_NK, B_plasma, DC, LC, Mono_Mac, Mast_cell, Other.

Only Haniffa has labels. For GSE162183, the 10x preview and the two healthy Haniffa sections (`beacon_ffpe`), types were transferred from the Haniffa scRNA atlas by logistic regression (`scripts/transfer_labels.py`, summary in `reports/label_transfer_summary.tsv`). Accuracy on held-out atlas cells is 0.92–0.95; the "Unassigned" share (probability < 0.5) is 0.5–4.6 %. The loaders apply these labels automatically (`obs['celltype_source'] = 'label_transfer'`). In the 10x melanoma section 36 % of cells fall into Schwann_neural and 20 % into Melanocyte: these are tumour cells of neural-crest origin, not real Schwann cells. For Visium, cell-type fractions come from deconvolution (cell2location) against the same atlas.

## Gene panels and ligand–receptor pairs

Checked against the LIANA+ `consensus` resource (4620 pairs), report in `reports/`:

| Panel | Genes | Complete LR pairs | Key axes |
| --- | --- | --- | --- |
| 10x Xenium skin | 282 | 15 | almost nothing: the only cytokines are IFNG, IL1B, IL33, CCL22 |
| Haniffa Xenium 5k | 4993 | 1589 | IL-17A/F → IL17RA, IL-23 → IL23R/IL12RB1, IL-4/IL-13 → IL4R/IL13RA1, IL-22 → IL22RA1/IL10RB, TNF, IFNG, CCL17/22 → CCR4, CCL20 → CCR6, CXCL9/10 → CXCR3 |

Conclusion: the main spatial dataset for CCI and the sandbox is Haniffa 5k. The 10x preview is only useful as an example of the "cells on a section" view. The 5k panel lacks IL17RC, IL31RA, OSMR, CRLF2, IL7R, CXCL1/8, S100A7/8/9: these pairs need scRNA.
