# Receptor availability and agreement with CellAgentChat

The hybrid model improves rank agreement across all keratinocytes in every evaluable primary plaque and repeat. Among cells with detected receptor RNA, improvement is consistent across the three evaluable primary IL-22 windows, mixed for IL-17 and TNF, and sometimes negative. Both methods now use the same receptor RNA observations. These results establish agreement between algorithms, not receptor function, protein abundance or treatment efficacy.

![Paired rank correlations in primary plaque windows](agreement.png)

## Primary plaques

Each number is the median of within-window Spearman correlations, with one window per donor. The last column counts improvements among receptor-positive cells.

| Axis | All, original → hybrid | RNA-positive, original → hybrid | Improved among RNA-positive |
|---|---:|---:|---:|
| IL-17A/F | 0.037 → 0.261 | 0.606 → 0.615 | 2/4 |
| IL-22 | 0.015 → 0.193 | 0.820 → 0.838 | 3/3 |
| TNF | 0.028 → 0.584 | 0.303 → 0.299 | 2/4 |

IL-17 agreement among IL17RA-positive cells fell from 0.543 to 0.489 in CE4 and from 0.642 to 0.633 in CE6. In CE6 no eligible source expressed IL22, so the SkinSignal field was constant. Across all keratinocytes, the improvement persisted in 11/11 evaluable plaque repeats. Among RNA-positive cells, 7/11 repeats improved. Repeats are additional windows from the same four donors.

The same-layer frequency alone, without neighbours, gave median all-cell correlations of 0.255, 0.183 and 0.581. The neighbourhood adds little to these medians. RNA-only gating produced 0.978, 0.863 and 0.980 because it shares many exact zeros with CellAgentChat. Agreement on which cells have receptor RNA accounts for much of the gain. No variant was fitted to the CellAgentChat scores.

Across 34 windows and three axes, 49 of 102 comparisons were estimable. All 49 improved across all keratinocytes, including with negative numerical residuals clipped to zero. Among RNA-positive cells 30 of 49 improved. These counts include correlated sections. TNF was estimable in all 34 windows. Outside plaques, IL-17 was never estimable and IL-22 was estimable in one treated window. A constant ligand field is uninformative for rank correlation.

The change in agreement does not imply better perturbation estimates. For example, the median absolute difference in predicted IL-17 reduction after silencing the TRM ligand transcripts was 15.47 percentage points with the original model and 16.22 with hybrid on the primary plaques. This historical comparison kept the original GraphSAGE weights for both inputs. Studio now uses a [separately retrained hybrid network](../therapy_cv/README.md). On CE5, local anti-IL-17 lowered the estimated excess program by approximately 45% in the original mode and 10% in hybrid.

## Model

The Studio control **Receptor availability** defaults to **Cell type**. For IL17RA, IL22RA1 and TNFRSF1A in basal and suprabasal keratinocytes, a cell with detected RNA gets weight 1. In hybrid mode each remaining cell uses the fraction of detected neighbours in the same layer within 30 µm, excluding itself, smoothed with eight prior observations. The layer prior is (positive cells + 0.5) / (cells + 1). With k positive neighbours among n, the weight is (k + 8 × prior) / (n + 8). The radius and smoothing strength are design choices. RNA-only mode gives undetected cells zero weight. Missing panel genes and other axes retain type-based weights. A single measured subunit is a proxy. The panel lacks IL17RC.

Weights scale both the uptake sink and the field received by a cell before saturation. Baseline receptor weights stay fixed across interventions. Signal shows the extracellular field. Availability shows the baseline weight. Received shows x/(1+x) for weighted signal x. Correlations use x, preserving the original field comparison at unit weight. The original solver can leave small negative residuals near zero. The clipped columns provide a sensitivity check.

## Data and reproduction

[Manifest](manifest.tsv) contains the fixed Studio windows, one per section, 77,183 cell observations including 29,089 basal or suprabasal keratinocytes. The 8 plaque, 16 non-lesional and 10 treated windows include repeat sections. Four non-lesional CE6 windows used a 1,000-cell minimum instead of 1,500. Primary sections follow the repository audit. Only the six existing Studio windows are bundled for interactive use.

[Paired results](paired.tsv) contain 408 rows across windows, circles and the two layers. The circle has centre (700,252) and radius 150 µm. The diffusion range is 50 µm. The all, pos and matched columns refer to all keratinocytes, receptor-positive keratinocytes and receptor-positive keratinocytes after restricting CellAgentChat senders to eligible SkinSignal types. Drop is the percent reduction in summed received signal after removing TRM ligand RNA contributions throughout the window. Program delta is the mean GraphSAGE shift from local antibody blockade. NA indicates an undefined or inapplicable result.

[Summary](summary.tsv) uses primary windows for medians. Median change is the median of within-donor differences. LOO gives the range after leaving out one evaluable donor at a time. Repeat counts describe additional sections labelled as replicates. The sample size is too small to infer population performance.

Run from the repository root with Node.js, the cci environment, a local processed Xenium atlas, and CellAgentChat 0.2.0 installed in the cellagentchat environment. The optional ATLAS path points to an existing CCI checkout with processed data. The preparation step refreshes the receptor indices for the six Studio windows. Raw matrices and cell identifiers remain in the temporary working directory.

```bash
root="$PWD"
atlas="${ATLAS:-$root}"
node scripts/hybrid/test.cjs
work=$(mktemp -d)
cd "$work"
conda run -n cci python "$root/scripts/hybrid/prepare.py" "$atlas"
conda run -n cellagentchat python "$root/scripts/hybrid/agent.py"
node "$root/scripts/hybrid/simulate.cjs"
conda run -n cci python "$root/scripts/hybrid/compare.py"
conda run -n cci python "$root/scripts/hybrid/plot.py"
```

The agent run retains all sender cells and all receptor normalizers. It uses the native single-step message calculation with Delta 1 and Tau 2 after log1p normalization to 10,000. Each axis uses one receptor, so any shared positive receptor coefficient cancels in ranks and relative drops. Unit coefficients reproduce the earlier CE5-weighted comparison across the cohort. This simplification does not apply to absolute scores, multi-receptor sums or dynamics.
