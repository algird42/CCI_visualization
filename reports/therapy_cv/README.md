# Does retraining GraphSAGE on hybrid fields improve treatment predictions?

**The retrained hybrid did not improve prediction of change in either primary scenario.** The original model remains the Studio default. Errors below use held-out donors and standardised program units.

| Cohort | Donors | No change MAE | Original MAE | Transfer MAE | Hybrid MAE | Hybrid wins | Original → hybrid RMSE |
|---|---:|---:|---:|---:|---:|---:|---:|
| Psoriasis, week 8 | 4 | 0.5450 | 0.4558 | 0.4834 | 0.4853 | 0/4 | 0.6042 → 0.6439 |
| AD, week 12 | 9 | 0.1359 | 0.1343 | 0.1338 | 0.1354 | 2/9 | 0.1801 → 0.1815 |

[Open the donor charts in SkinSignal](https://algird42.github.io/CCI_visualization/web/studio/#therapyCheck) to compare the signed change in each program with the original and retrained predictions. Each chart uses its own scale. The charts use only the primary scenarios in [predictions.tsv](predictions.tsv).

![Mean absolute error by donor](paired.png)

In psoriasis MAE rose 6.5%. Both models got all 16 directions right but underestimated the magnitude. The [IL-17 program](programs.tsv) fell 1.233 units on average, versus predicted drops of 0.217 for original and 0.141 for hybrid. Most of the loss already appeared when substituting hybrid inputs alone. In AD MAE rose 0.8%. Directional agreement fell from 26/36 to 22/36. Two improvements were below 0.000003 units and one donor tied. Predictions barely differed from no change.

Dropping any single donor from the comparison left the hybrid MAE higher by 0.0237–0.0353 in psoriasis and 0.00073–0.00118 in AD. These small cohorts do not establish population effects. Results depend on the assumed intervention. For example, in the secondary TNF scenario in psoriasis, hybrid lowered MAE from 0.5211 to 0.4999, still above the original IL-17 scenario.

When given the actual post-treatment tissue, the hybrid estimated average program levels slightly better in psoriasis (MAE 0.0371 → 0.0355) and worse in AD (0.0678 → 0.0750). The psoriasis gain did not extend to cell-level RMSE (0.30225 → 0.30229) or to predicting change from baseline.

## Study design

We refit both versions on the same five GroupKFold splits of 109 whole Xenium sections with 556,101 basal and suprabasal keratinocytes. All sections from a person stay together across visits, 3D series and replicates. The 25 donor labels form 23 groups because library names link BK70 with BK72 and BK73 with BK74. See [fold assignments](folds.tsv). This is internal validation in one atlas. The gene panel and program definitions were fixed by the existing project.

The [original architecture](../../scripts/train_gnn.py) uses two 64-unit GraphSAGE layers, a 30 µm graph, cell type and five occupancy features. The two fits share initialisation, section order, 25 epochs and Adam settings (seed 0). Each fold estimates gene means, standard deviations and inference caps (99.9th percentiles) on training sections only. We train on section-level batches to predict 27 standardised log-expression values per keratinocyte. No weights are fitted to treatment changes. We use a single seed, so small differences can reflect optimisation noise.

* **Original** uses cell type for receptor availability. The published full-data weights would have seen the evaluation donors, so the comparator is a fresh fit of the original model.
* **Transfer** runs the original fold network and its caps on hybrid fields.
* **Hybrid** recomputes uptake and sensitivity for IL-17, IL-22 and TNF in keratinocytes using [same-layer receptor RNA smoothing](../hybrid/README.md), then retrains with the new inputs and recomputes caps.
* **No change** predicts a zero difference in every program.

## What counts as a prediction?

For the primary comparison the input is the lesional baseline biopsy. We reduce the IL-17A/F field by 90% in psoriasis or the IL-4/13 field by 90% in atopic dermatitis (AD), following the project's [virtual biologic scenarios](../../scripts/virtual_biologic.py). This whole-section perturbation holds cell locations, cell types and receptor weights fixed. The local interactive circle uses a different intervention. Individual treatment assignments are unavailable in the local metadata. These scenarios test molecular changes under proxy interventions and cannot establish drug-specific or clinical efficacy.

We compare predicted perturbed minus unperturbed scores to measured follow-up minus lesional scores. We average standardised genes per program, keratinocytes per section and sections per donor and visit. The primary metric is mean absolute error (MAE) across IL-17, TNF, IFN and type 2, giving each donor equal weight. Lower is better. Seventeen baseline sections pair with 19 follow-up sections. The paired endpoint excludes 3D series, early visits, relapses and BK27, who lacks a matching baseline.

[Predictions](predictions.tsv) include secondary perturbations and a reconstruction using actual follow-up fields. [Summary](summary.tsv) includes RMSE, directional agreement and the range of mean paired MAE differences after dropping each evaluation donor in turn without refitting. Negative differences favour hybrid. [Donor errors](donors.tsv) use the primary scenarios only.

[Section scores](sections.tsv) describe the measured tissue using its own inputs in the held-out fold. [Treated biopsy scores](treated.tsv) include all 29 treated sections, including BK27 and the BK25 3D series. They report MAE of donor-average program levels and the square root of mean within-section cell MSE, averaging sections within donor and weighting programs and donors equally. This diagnostic uses information unavailable at baseline.

## Reproduction

Use the project's Python environment with PyTorch, SciPy, scikit-learn, matplotlib and the processed Xenium atlas including the output of scripts/build_graph_data.py. Run from the repository root. Set CCI_PROCESSED to the processed data directory if outside data/processed. Start with an empty data/processed/therapy_cv directory when inputs or the field calculation change. Existing per-section caches are reused.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python scripts/hybrid/fields.py
python scripts/hybrid/check_training.py
python scripts/hybrid/retrain.py type
python scripts/hybrid/retrain.py hybrid
python scripts/hybrid/evaluate.py
python scripts/hybrid/therapy_report.py
python scripts/hybrid/check_training.py
node scripts/hybrid/test.cjs
node scripts/hybrid/test_response.cjs
node scripts/hybrid/test_charts.cjs
```

The hybrid command also trains a separate all-section network for Studio. Evaluation exports that network to gnn_hybrid.json and the held-out comparison to therapy_cv.json. The original gnn_model.json remains unchanged.
