# Наборы данных (опись на 3 декабря 2026)

Все сырые файлы лежат в `data/raw/` и в git не попадают. Скачать заново: `setsid nohup bash scripts/fetch_all.sh &`.
Обработанные файлы в `data/processed/` собираются скриптами из `scripts/` и тоже вне git.

| Набор | Тип | Что внутри | Условия | Загрузчик (`src/cci/io.py`) |
| --- | --- | --- | --- | --- |
| Haniffa spatial skin atlas, Xenium 5k ([Steele et al.](https://www.biorxiv.org/content/10.64898/2026.03.20.713219v1.full)) | Xenium, 4993 гена | 110 срезов, 1.67 млн клеток, сырые счёты, координаты центроидов, `lvl5_annotation`, ниши `niche19` | AD: поражённая 21 срез, непоражённая 10, после лечения 19, ремиссия/прочее 24. Псориаз: поражённая 8, непоражённая 16, после лечения 10. Здоровая: 2 среза одного донора, без аннотации типов | `load_haniffa_xenium(sample_id)`, список срезов `haniffa_xenium_index()` |
| Haniffa scRNA atlas | scRNA-seq, 32 732 гена | 1.73 млн клеток; берём сбалансированное подмножество: ≤100 клеток на (образец, тип), только здоровая кожа, AD и псориаз | здоровая 160 образцов; AD поражённая 36, непоражённая 24; псориаз поражённая 27, непоражённая 23; после лечения 16 | `load_haniffa_scrna()` |
| [Castillo et al., Sci Immunol 2023](https://datacatalog.med.nyu.edu/dataset/10587) (Zenodo 7562864) | Visium | 30 срезов, 16 424 спота, 36 601 ген, области `Spatial.regions`, PASI | здоровая 7 срезов (3 донора); псориаз непоражённая 5, поражённая 6; псориатический артрит непоражённая 4, поражённая 8 | `load_castillo()` |
| [GSE162183](https://pmc.ncbi.nlm.nih.gov/articles/PMC12439697/) | scRNA-seq | 24 234 клетки, 19 968 генов, без меток типов | здоровая 3, псориаз 3 | `load_gse162183()` |
| [10x Xenium Human Skin preview](https://www.10xgenomics.com/datasets/human-skin-preview-data-xenium-human-skin-gene-expression-panel-1-standard) | Xenium, 282 гена | 1 срез меланомы, 106 980 клеток, без меток типов | одно состояние | `load_10x_xenium()` |

## Общая схема AnnData

- `.X` и `layers['counts']`: сырые счёты (float32, разреженные).
- `obs`: `dataset`, `sample_id`, `donor_id`, `condition` (healthy / nonlesional / lesional / treated / other), `disease`, `celltype` (общий словарь), `celltype_fine` (исходная метка).
- `obsm['spatial']`: координаты в микрометрах (Xenium: центроиды клеток; Visium: центры спотов, шаг 100 мкм).

## Общий словарь типов клеток

15 типов + `Unassigned`, см. `src/cci/celltypes.py`, маппинг Haniffa в `docs/celltype_mapping_haniffa.tsv`:
KC_basal, KC_suprabasal, KC_appendage, Melanocyte, Fibroblast, Endothelial, Pericyte_SMC, Schwann_neural, T_cell, ILC_NK, B_plasma, DC, LC, Mono_Mac, Mast_cell, Other.

Метки есть только у Haniffa. Для GSE162183, 10x-превью и двух здоровых срезов Haniffa (`beacon_ffpe`) типы перенесены с атласа Haniffa scRNA логистической регрессией (`scripts/transfer_labels.py`, итоги в `reports/label_transfer_summary.tsv`). Точность на отложенных клетках атласа 0.92–0.95; доля «Unassigned» (вероятность < 0.5) 0.5–4.6 %. Загрузчики подставляют эти метки сами (`obs['celltype_source'] = 'label_transfer'`). В 10x-срезе меланомы 36 % клеток попали в Schwann_neural и 20 % в Melanocyte: это опухолевые клетки нейрогребневого происхождения, а не настоящие шванновские клетки. Для Visium доли типов даст деконволюция (cell2location) по тому же атласу.

## Панели генов и лиганд-рецепторные пары

Проверено по базе LIANA+ `consensus` (4620 пар), отчёт в `reports/`:

| Панель | Генов | Полных LR-пар | Ключевые оси |
| --- | --- | --- | --- |
| 10x Xenium skin | 282 | 15 | почти ничего: из цитокинов только IFNG, IL1B, IL33, CCL22 |
| Haniffa Xenium 5k | 4993 | 1589 | IL-17A/F → IL17RA, IL-23 → IL23R/IL12RB1, IL-4/IL-13 → IL4R/IL13RA1, IL-22 → IL22RA1/IL10RB, TNF, IFNG, CCL17/22 → CCR4, CCL20 → CCR6, CXCL9/10 → CXCR3 |

Вывод: для CCI и песочницы основной пространственный набор Haniffa 5k. 10x-превью годится только как пример вида «клетки на срезе». В панели 5k нет IL17RC, IL31RA, OSMR, CRLF2, IL7R, CXCL1/8, S100A7/8/9: для этих пар нужен scRNA.
