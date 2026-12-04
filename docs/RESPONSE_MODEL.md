# Stage 4, layer 2: keratinocyte response model

Data: 382,729 keratinocytes (up to 4000 per section) from 109 Haniffa Xenium 5k sections, 25 donors
(`scripts/build_response_features.py`). Target: measured inflammation score of each keratinocyte
(SERPINB4, DEFB4A, TYMP, ZC3H12A, A2ML1, MX1, TGM1, SGK1; raw / q, q = 0.714, capped at 1).
Evaluation: 5-fold cross-validation with whole donors held out (`scripts/train_response.py`).

| Model | Parameters | r | R² | section-mean r | within-section r (median) |
|---|---:|---:|---:|---:|---:|
| Layer mean only | 2 | 0.19 | 0.04 | 0.25 | 0.20 |
| Field model, fitted weights (used on the page) | 6 | 0.35 | 0.12 | 0.75 | 0.19 |
| MLP on neighbour cell types (40 and 150 µm) | 6.5k | 0.56 | 0.29 | 0.76 | 0.25 |
| + neighbours' cytokine mRNA | 8.1k | 0.70 | 0.48 | 0.91 | 0.24 |
| + field occupancies | 8.3k | 0.69 | 0.48 | 0.94 | 0.24 |

Fitted field weights (all data): intercept −3.57, suprabasal 1.13, IL-17 7.88, IL-22 1.20, TNF 0.24, IL-13 −0.29.
The page uses them, with IL-13 set to 0: its negative weight comes from AD sections having IL-13 and a
low score (the score genes are mostly IL-17 targets), not from IL-13 calming keratinocytes.

Reading:
- Neighbourhood explains far more than the 6-parameter field model, and every model ranks sections well.
- Inside a section no model beats the layer much (r ≈ 0.2): they mostly separate inflamed from calm tissue.
- Neighbours' cytokine mRNA partly echoes the same inflammation (spatially smooth), so the graph model
  describes the niche rather than a cause. Only the field model can be perturbed, so the page uses it.
- Effect on the page: anti-IL-17A in a 300 µm circle of the PSO-L-CE5 plaque now lowers keratinocyte
  activation by 56% (was 17–24% with hand-set weights); anti-TNF and anti-IL-4Rα change little.

Next: compare the model's anti-IL-17 / anti-IL-4Rα scenarios with the treated Haniffa sections
(virtual biologic), and Celcomen.
