# Stage 2: per-sample CCI (4 December 2026)

**Method.** LIANA+ `rank_aggregate` run separately for each sample (Haniffa scRNA atlas: 160 healthy, AD lesional 36 / non-lesional 24, psoriasis 27 / 23; Xenium 5k: 57 sections). Cell groups: the shared vocabulary, with T cells split into T_TRM / Treg / T_other (`src/cci/celltypes.py`). Resource: LIANA `consensus` + 3 IL-17A/F → IL17RA pairs added by hand (`src/cci/resource.py`). Conditions are compared across samples: Mann-Whitney on the mean pair strength (lr_means), Benjamini-Hochberg FDR; pairs significant (p < 0.05) in at least 30 % of samples of either group are tested.

## Check against known biology (scRNA)

| Axis | Comparison | Pair | Share of samples with signal | FDR |
| --- | --- | --- | --- | --- |
| IL-17 (psoriasis) | lesional vs non-lesional | T_TRM → keratinocytes, IL17A → IL17RA | 46 % vs 4 % | 0.028 |
| IL-17 (psoriasis) | lesional vs healthy | T_TRM → KC_suprabasal, IL17A_IL17F → IL17RA_IL17RC | 42 % vs 1 % | < 0.001 |
| IL-22 (psoriasis) | lesional vs non-lesional | T_TRM → KC, IL22 → IL20RA | 35–46 % vs 0 % | 0.02–0.03 |
| IL-13 (AD) | lesional vs non-lesional | T_TRM → KC_basal, IL13 → IL13RA1_IL4R | 42 % vs 0 % | 0.021 |
| IL-13 (AD) | lesional vs healthy | T_TRM → KC_suprabasal, IL13 → TMEM219 | 69 % vs 7 % | < 0.001 |

IL-23 (DC → T, IL12B_IL23A → IL12RB1_IL23R) does not pass the expression filter in any group: IL23A is barely detected in skin scRNA.

## How many pairs change (FDR < 0.05)

See `reports/cci_scrna_differential_summary.tsv` and `reports/cci_xenium_differential_summary.tsv`. Psoriasis, lesional vs non-lesional: 2544 pairs up, 74 down (scRNA). On Xenium, AD lesional vs non-lesional shows no significant differences (open question: mixed cohorts and an unpaired test; a paired test by donor is needed).

## Output for the front end

`web/data/cci_psoriasis.json`, `web/data/cci_AD.json`: nodes (18 groups, fractions from Xenium), edges (ligand, receptor, pathway, strength, share of samples, log2FC and FDR relative to the previous condition).

Caveat: CCI is inferred from ligand and receptor mRNA; it is a hypothesis, not a measurement of protein or causality.
