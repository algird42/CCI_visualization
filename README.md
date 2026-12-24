# SkinSignal: cell-cell communication in lesional and non-lesional skin

A portfolio demo of how cell-cell communication (cell-cell interaction, CCI) changes in skin with psoriasis and atopic dermatitis (AD), and what happens when you "poke" the tissue: block a cytokine, inject one or remove cells. Everything is computed in the browser on real Xenium 5k sections.

### ▶ [Open the live demo: SkinSignal Perturbation Studio](https://algird42.github.io/CCI_visualization/web/studio/)

[![SkinSignal Perturbation Studio: a psoriasis plaque before and after a virtual anti-IL-17A antibody](docs/img/studio.jpg)](https://algird42.github.io/CCI_visualization/web/studio/)

*Psoriasis plaque (Xenium section PSO-L-CE5). Left half: the tissue as measured. Right half: the model's prediction after an anti-IL-17A antibody inside the dashed circle. Tiles on the right: predicted change of the keratinocyte response programs inside the circle.*

Runs as a static page (GitHub Pages), no install; to run it locally see [below](#running-the-page-locally). Source: `web/studio/index.html` + `web/studio/data/`.
**Plan:** [docs/PLAN.md](docs/PLAN.md). **Reports:** [reports/STAGE2_CCI.md](reports/STAGE2_CCI.md), [docs/RESPONSE_MODEL.md](docs/RESPONSE_MODEL.md).

[Try hybrid receptor availability](https://algird42.github.io/CCI_visualization/web/studio/?section=PSO-L-CE5&block=IL17&reception=hybrid) and compare **Availability** with **Received** for IL-17, IL-22 and TNF. The original mode remains the default. See the [34-window CellAgentChat comparison](reports/hybrid/README.md) for donor results and limitations.

[Compare models on CE5](https://algird42.github.io/CCI_visualization/web/studio/?section=PSO-L-CE5&block=IL17#compareModels) or use **Compare models ↓** at the top of Studio. Select at least two models. The table reports mean changes for all four programs. Choose a program to view aligned maps of the same circle with a shared colour scale. Diffusion uses a separate activation scale. Changes to the intervention or region invalidate the comparison until you rerun it. Incompatible recovery scenarios are disabled to preserve the common settings.

Choose **Keratinocyte model** to switch between GraphSAGE, [GraphSAGE with recovery](https://algird42.github.io/CCI_visualization/web/studio/?section=PSO-L-CE5&model=recovery), [partial recovery](https://algird42.github.io/CCI_visualization/web/studio/?section=PSO-L-CE5&model=partial), the non-lesional reference, ridge regression, layer-specific ridge, quadratic ridge, a decision tree, a random forest, [diffusion and activation](https://algird42.github.io/CCI_visualization/web/studio/?section=PSO-L-CE5&model=diffusion) and a no-change control. The [validation panel](https://algird42.github.io/CCI_visualization/web/studio/#therapyCheck) compares held-out changes. Recovery is a cohort-level scenario for lesional biopsies. Its use inside a circle is exploratory.

Hybrid receptor mode uses its own retrained GraphSAGE. See the [paired biopsy check](reports/therapy_cv/README.md) for predictions on donors excluded from training and the no-change control.

## December 2026 updates

- [Pathway maps](https://algird42.github.io/CCI_visualization/web/studio/pathways/) now open from Studio and carry the active scenario back. Compare regional predictions with whole-biopsy RNA changes after [secukinumab](reports/IL36G_GSE137218.tsv) and [dupilumab](audit/BK22_dupilumab.tsv). The direction matched for IL36G at week 12 and for two of five genes in the AD comparison at week 16.
- The [CE5 comparison](comparison/README.md) and [34-window analysis](comparison/cohort/README.md) show how receptor detection affects agreement with CellAgentChat. [Hybrid weighting](reports/hybrid/README.md) improved rank agreement in all 49 evaluable window–axis pairs across all keratinocytes and in 30 of 49 among receptor-positive cells. Repeat sections share donors.
- [Donor charts](https://algird42.github.io/CCI_visualization/web/studio/#therapyCheck) show why the original model remains the default. After retraining, hybrid mean absolute error rose from 0.4558 to 0.4853 in psoriasis (4 donors) and from 0.1343 to 0.1354 in AD (9 donors). These are [held-out predictions](reports/therapy_cv/README.md) under assumed interventions.

## Guided tour: lesional vs non-lesional psoriasis (5 minutes)

The page mixes two kinds of results. **Measured** = patient data (Xenium sections, scRNA-seq). **Model** = computed in the browser from those data. Panels carry a matching tag: a blue "Patient data, not the model" tag, or a yellow dashed "Inside the circle only" tag for model output.

Every step starts from a card in the "Start here: ready-made views" gallery at the top of the page.

| Step | Card to click | What you see | Measured or model |
|---|---|---|---|
| 1 | **IL-17 from resident T cells to keratinocytes** | Two communication circles: non-lesional skin on the left, plaque on the right. IL-17A/F arcs from resident memory T cells (TRM) to keratinocytes appear only in the plaque: significant in 46% of plaque samples vs 4% of non-lesional ones (FDR 0.028). | **Measured.** scRNA-seq of patient samples, LIANA+ per sample, Mann–Whitney + FDR. Inferred from mRNA, so a hypothesis about signalling, not a protein measurement. |
| 2 | **Inflamed keratinocytes in a plaque** | Every keratinocyte of the plaque coloured by its IL-17 response program (DEFB4A, SERPINB4…). Then pick `PSO-NL-CE5` (non-lesional skin of the same donor) in *Tissue section*: the program is low almost everywhere. | **Measured.** Gene expression of real Xenium cells at their real positions. |
| 3 | **Block IL-17A in part of a plaque** | Back on the plaque, an antibody soaks up IL-17 inside the circle. The right half and the tiles show the predicted response: the IL-17 program falls by about 45% of its excess over non-lesional skin. | **Model.** Cytokine diffusion field + graph neural network (GraphSAGE) trained on 556,101 keratinocytes from 25 donors. A scenario, not an experiment. |
| 4 | **Virtual drug vs real treatment** | The model's anti-IL-17A against the same donors' sections after 8 weeks of real treatment: the right direction (IL-17 program falls most), about one fifth of the size (−0.21 vs −1.16 SD). | **Both:** model prediction next to the measured change. |

The "How to read this dashboard" panel at the top of the page explains every panel, the data and the methods.

## What's inside

| Stage | What was done | Where |
|---|---|---|
| 1. Data | Haniffa atlas (Xenium 5k, 110 sections, ~1.7 M cells; scRNA), Castillo Visium, GSE162183, 10x Xenium; a shared cell-type vocabulary | `scripts/fetch*.py`, `scripts/build_*.py`, `src/cci/` |
| 2. CCI | LIANA+ per sample, conditions compared across samples with FDR; checks of the IL-17 (psoriasis) and IL-13 (AD) axes | `scripts/cci_*.py`, `reports/STAGE2_CCI.md` |
| 3. Visualization | CCI circle over tissue, non-lesional vs lesional comparison, Visium view, gallery of ready-made views | `web/studio/` |
| 4.1 Ligand field | Steady-state field of 8 cytokines (D∇²c − kc − u(x)c + s(x) = 0) on an 8 µm grid, secretion from measured mRNA, cascade IL-23 → T cells → keratinocytes | `simulate()` in `web/studio/index.html` |
| 4.2 Cell response | GraphSAGE on the neighbour graph (30 µm) + cytokine fields → 27 keratinocyte target genes in 4 programs (IL-17, TNF/NF-κB, IFN, type 2); tested on held-out donors; compared with baselines and Celcomen | `scripts/build_graph_data.py`, `scripts/train_gnn.py`, `scripts/celcomen_compare.py` |
| 4.3 Virtual biologic | Anti-IL-17A, anti-IL-23, anti-TNF, anti-IL-4Rα and others applied to baseline sections, compared with measured sections of the same donor after 8–12 weeks of treatment | `scripts/virtual_biologic.py` |

## Main results

- Per-sample CCI recovers known biology: IL-17A/F and IL-22 from resident T cells to keratinocytes in psoriasis plaques, IL-13 in AD lesions.
- The graph network with cytokine fields predicts keratinocyte response programs in unseen donors better than every baseline: IL-17 r 0.51, type 2 0.26, IFN 0.18, TNF 0.16. Celcomen (official package, 5 epochs) gives r ≈ 0 on the same task.
- The virtual anti-IL-17A reproduces the pattern of psoriasis treatment (the IL-17 program falls most, then type 2 and IFN), but at about one fifth of the magnitude.

## Limitations

- CCI and fields are computed from mRNA, not protein; they are hypotheses, not measurements of causality.
- Field parameters (diffusion, decay, thresholds) are approximate; signal range is exposed as a slider.
- Within a single section all models are weak (r 0.1–0.2): they separate inflamed tissue from quiet tissue well but rank neighbouring cells poorly.
- The 5k panel carries almost no keratinocyte response to IL-13, so AD scenarios (dupilumab) change almost nothing.
- The model blocks signalling in the tissue as it was; it does not describe immune cells leaving or the epidermis remodelling over weeks of treatment. Which drug each donor received is not stated in the atlas data or preprint.
- The "IL-23 → T-cell activation" step is set by hand, so anti-IL-23 comes out weaker than anti-IL-17A.

## Recomputing the response model (stage 4)
```bash
bash scripts/run_limited.sh logs/graph_data.log python scripts/build_graph_data.py     # graphs and fields for 109 sections
bash scripts/run_limited.sh logs/train_gnn.log python scripts/train_gnn.py             # CV and weights -> web/studio/data/gnn_model.json
python scripts/gnn_reference_levels.py                                                  # field limits and non-lesional reference levels
python scripts/export_studio_programs.py                                                # measured programs into the page's sections
python scripts/celcomen_compare.py; python scripts/neighbour_expr_baseline.py           # comparisons
python scripts/virtual_biologic.py                                                      # virtual biologic
```
`scripts/run_limited.sh` caps memory and threads so the laptop does not freeze.

## Layout
```
data/raw/<dataset>/   source files as downloaded (not in git)
data/processed/       processed AnnData (not in git)
data/manifests/       Haniffa atlas file lists
data/DATASETS.md      inventory of datasets, conditions, gene panels
docs/PLAN.md          stage-by-stage plan
src/cci/              package: io.py (loaders), celltypes.py (shared vocabulary), zarr_rows.py
scripts/              download and build of processed data
reports/              small result tables (in git)
web/studio/           the SkinSignal Perturbation Studio page and its data
envs/cci.yml          conda environment
```

## Building the processed data
```bash
conda activate cci
python -I scripts/build_haniffa_xenium.py   # 110 Xenium 5k sections -> data/processed/haniffa_xenium/
python -I scripts/build_haniffa_scrna.py    # balanced scRNA atlas -> data/processed/haniffa_scrna/
Rscript scripts/export_castillo_seurat.R "data/raw/castillo2023_psoriasis_visium/zenodo_7562864/ALL_SPATIAL_SAMPLES(HM_BATCH_CORRECTED).RDS" data/processed/castillo/psoriasis
```
In Python: `import sys; sys.path.insert(0, "src"); from cci.io import load_castillo, load_haniffa_xenium, ...`

## Environment
```bash
conda env create -f envs/cci.yml
conda activate cci
```
Jupyter kernel: `Python (cci)`.

## Data
Download everything with one command, from a shell with `conda activate cci` (or set `PYTHON=/path/to/python`); it resumes partial files, checks sizes, retries on dropped connections, and a second instance will not start. The interpreter and its version are written to the log; the script exits non-zero if it gives up:
```bash
setsid nohup bash scripts/fetch_all.sh >/dev/null 2>&1 &
tail -f logs/fetch_all.log
```
Inside: `scripts/fetch.py` (Haniffa Xenium 5k, Haniffa scRNA, 10x Xenium preview, GSE162183, Castillo code) and `scripts/extract_castillo_rds.py` (only the Visium RDS from the 30 GB Zenodo archive).
Full list of sources, licences and sizes: [data/DATASETS.md](data/DATASETS.md).

## Running the page locally
```bash
python -m http.server 8000   # from the repository root
# open http://localhost:8000/web/studio/
```

## License
Code: [MIT](LICENSE). Data downloaded by the scripts, and the tables derived from it in `reports/` and `web/studio/data/`, stay under the licences of the source datasets: see [data/DATASETS.md](data/DATASETS.md).
