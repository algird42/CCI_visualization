# CCI demo: stage-by-stage plan

Copy of the plan as of 3 December 2026. Remarks from Jane in the original document are kept and marked "Jane:".

## In short

The idea is realistic for one person if it is split into two parts: an "atlas" (precomputed CCI, the circle and the spatial view) and a "sandbox" (click on the tissue and recompute the signal field). The atlas takes 3–5 weeks with standard tools. The sandbox only works honestly as a **ligand diffusion model on top of real cell coordinates** with a trained predictor of the neighbours' response, not as "an AI that knows biology".

The end product for a CV: a static site with a gallery of "healthy vs lesional" tissues, an interactive CCI circle, a Xenium section view with cells and signal arrows, and a "poke and see" mode that runs in the browser without a GPU.

Caveat: CCI methods predict the *potential* for communication from ligand and receptor mRNA. This is not a protein measurement and not causality; the demo should say so in one line.

## Stage 1. Data (1–2 weeks)

Start with skin: a single-cell atlas with healthy, psoriatic and eczema skin, plus spatial data with lesional / non-lesional pairs. Add other tissues only after the pipeline works on skin.

| Dataset | Type | What to compare | Why in the demo |
| --- | --- | --- | --- |
| [Reynolds et al., Science 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7611557) | scRNA-seq | healthy vs psoriasis vs AD | basis for CCI circles, good annotation |
| [GSE162183](https://pmc.ncbi.nlm.nih.gov/articles/PMC12439697/) | scRNA-seq | psoriasis vs healthy (3 + 3) | independent dataset for validation |
| [Castillo et al., Sci Immunol 2023](https://datacatalog.med.nyu.edu/dataset/10587) (GSE202011, Zenodo 7813973) | Visium | healthy, non-lesional and lesional, 25 biopsies | "adjacent skin vs plaque" comparison |
| [10x Xenium Human Skin (preview)](https://www.10xgenomics.com/datasets/human-skin-preview-data-xenium-human-skin-gene-expression-panel-1-standard) | Xenium, 282 genes | melanoma | single-cell spatial, CC BY 4.0 |
| [CELLxGENE Census](https://cellxgene.cziscience.com/) | scRNA-seq, many tissues | healthy vs disease in lung, gut, kidney | extension beyond skin |

Xenium: the Haniffa dataset (Sanger, preprint [Hidden immune memory niches in inflammatory skin diseases](https://www.biorxiv.org/content/10.64898/2026.03.20.713219v1.full)): 113 Xenium 5k sections covering healthy and non-lesional skin, AD and psoriasis lesions, and AD before and 12 weeks after dupilumab or methotrexate. **Update 3 December 2026:** the dataset is public (GCS `haniffalab/adult-skin`), downloaded, and becomes the main spatial dataset; Castillo and the 10x preview stay as supporting data.

Tasks for this stage:
1. Download everything and convert to AnnData (`scanpy`, `spatialdata` / `spatialdata-io` for Xenium).
2. Harmonise cell types across datasets (a shared vocabulary of 10–15 types: keratinocytes by layer, fibroblasts, endothelium, melanocytes, T cells, DC, macrophages, mast cells).
3. Deconvolve Visium spots into cell-type fractions (`cell2location` or `RCTD`).
4. Check which ligands and receptors are in the Xenium panels. This decides which cytokines can be "poked".

## Stage 2. CCI inference (1–2 weeks)

No model training is needed: CCI is computed with existing methods over ligand–receptor databases. What matters is a statistically careful "healthy vs lesional" comparison done the same way for every tissue. Jane: SpaTalk could be used as well.

| Tool | What it gives | When to use |
| --- | --- | --- |
| LIANA+ (Python) | one interface to CellPhoneDB, CellChat-like and other methods, consensus rank, spatial metrics | main engine |
| CellChat v2 (R) | signalling probabilities by pathway, standard circle plots | cross-check and reference figures |
| CellPhoneDB v5 | curated database, multimeric receptors | database for LIANA+ |
| NicheNet | which ligands explain expression changes in targets | "what it changes" |
| COMMOT | optimal transport of signal in space | basis for the spatial view |
| Tensor-cell2cell | decomposition of CCI across many samples and conditions | when there are more than 5–6 samples |

**SpaTalk** (R) suits Visium well: it decomposes spots into cells, scores interactions with distance, and follows the signal through a "ligand → receptor → TF → target genes" graph. SpaTalk or LIANA+ give "what is known", the model gives "what is predicted".

Order of work:
1. Compute CCI separately for each sample, not on pooled cells from all donors.
2. Compare conditions at the sample level (healthy vs non-lesional vs lesional) with multiple-testing correction.
3. Check against known biology: the IL-23 / IL-17 axis in psoriasis (DC, T cells, keratinocytes), the IL-4 / IL-13 and Th2 axis in AD. If they do not show up, look for an annotation error.
4. Export the result as compact JSON per tissue and condition: nodes (cell types, fractions), edges (ligand, receptor, pathway, strength, p-value).

## Stage 3. Visualisation: CCI circle and spatial view (1–2 weeks)

Layout (agreed with Jane): two columns, each a "circle over tissue", one component shown twice.
- **Compare:** healthy or non-lesional skin on the left, lesional on the right.
- **Sandbox:** the original tissue on the left, where you can poke; after Run, the predicted circle and the tissue with the new signal distribution appear on the right.

Arcs of the right circle are coloured by the difference from the left one (red = stronger, blue = weaker). Jane: "I like this one."

**CCI circle (D3).** Nodes = cell types, size = cell fraction. Arcs = interactions, width = strength, colour = pathway. A "difference" mode and a pathway filter (IL-17, TNF, IFN, TGF-β, chemokines). Jane: agreed.

**Spatial view (deck.gl or three.js).** Xenium: cells as dots or polygons, with COMMOT flow arrows and a ligand heat map on top. Visium: spot hexagons with cell-type pie charts.

**Gallery.** 6–10 precomputed cards; everything offline, static JSON and tiles (GitHub Pages or Cloud Storage + CDN).

## Stage 4. Model and "poke and see" (3–5 weeks)

**Status 5 December 2026: first version done.** A field of 8 cytokines in the browser; GraphSAGE with fields predicts 4 keratinocyte response programs (tested on held-out donors, compared with baselines and Celcomen); the virtual biologic is checked against paired sections after treatment. The model runs in the browser as plain JS (no ONNX). Details: [RESPONSE_MODEL.md](RESPONSE_MODEL.md).

Two layers: physics carries the signal, a trained model predicts the cells' response.

**Layer 1: ligand field (no training).** Secretion proportional to expression, diffusion, decay and uptake by receptor-bearing cells; a steady-state field on a grid in the browser (WebGL/WebGPU, Jacobi iterations). A click adds a cytokine source, switches a cell off, or blocks a receptor (like anti-IL-17).

```latex
D \nabla^2 c - k\,c - u(x)\,c + s(x) = 0
```

c is ligand concentration, D diffusion, k decay, u(x) uptake, s(x) secretion. Parameters are approximate and exposed as a slider.

**Layer 2: cell response (GNN).** A small graph network on Xenium predicts response-gene expression from the cell type and the signals from neighbours (the idea behind NCEM, MISTy). Example: from the IL-17A field, predict DEFB4A, S100A7/8/9, CXCL1/CXCL8 in keratinocytes.

**Validation.** Train on some regions of a section, test on held-out ones; baseline = mean expression of the cell type without neighbours. Perturbations are called "model scenarios", not "predictions of an experiment".

**Where it runs.** A 1–5 M parameter model → ONNX → ONNX Runtime Web in the browser. Training: Colab or one L4 for a couple of hours.

**Comparison with [Celcomen / Simcomen](https://celcomen.readthedocs.io)** (Teichmann lab, [ICLR 2025](https://proceedings.iclr.cc/paper_files/paper/2025/file/f8d8d09728100b1947d6add8ec625d56-Paper-Conference.pdf)): a "our simple model vs Celcomen" tab. Jane: very interesting; if ours turns out worse, see what to borrow from them.

## Alternatives and improvements

Recommendation (Jane agrees): option B as the base, with scenario C "virtual biologic" built into it.

| Option | What it is | Time | Strength | Risk |
| --- | --- | --- | --- | --- |
| A. Atlas (MVP) | stages 1–3 without a model | 3–5 weeks | certain to be finished | looks like existing portals |
| B. Atlas + sandbox | A + ligand field + GNN in the browser | 8–12 weeks | interactivity portals do not have | the GNN may not beat the baseline |
| C. "Virtual biologic" | pick a drug (anti-IL-17A, anti-IL-23, anti-IL-4Rα) and see which arcs fade | +2–3 weeks on top of B | check against before / after treatment studies | needs a before / after dataset (Haniffa has one) |
| D. Link with CellGemma | an LLM labels clusters and explains interactions | +1–2 weeks | two demos in one portfolio | hallucinations, needs database references |
| E. Similar niche search | niche embeddings, search for matching niches | 3–4 weeks after A | ML skills | compatible gene panels |
| F. One pathway, many tissues | one axis (IL-17 or TNF) in skin, gut, lung | +3–4 weeks | "inflammation at barriers" narrative | lots of manual annotation |

Improvements: show agreement between LIANA+ methods as a confidence measure; filter distant cell pairs out of the spatial view.

## Roadmap, cost, risks

Timelines assume 10–15 hours a week. Stages 1–3 give a self-contained result.

Cost: hosting is free (GitHub Pages); GNN training on Colab or a few hours of an L4. No permanent GPU is needed.

Risks:
- Xenium panels are small; key cytokines may be missing. Check in the first week.
- mRNA-based CCI gives hypotheses, not measurements: label results "predicted from expression" and add a limitations page.
- An overloaded circle: needs pathway filters and a "difference" mode.
