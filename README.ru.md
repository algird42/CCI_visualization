# SkinSignal: общение клеток в поражённой и непоражённой коже

[English](README.md) · **Русский**

Портфолио-демо: как меняется межклеточная коммуникация (cell-cell interaction, CCI) в коже при псориазе и атопическом дерматите (AD), и что будет, если «ткнуть» в ткань: заблокировать цитокин, ввести его или убрать клетки. Всё считается в браузере на реальных срезах Xenium 5k.

**Страница:** [SkinSignal Perturbation Studio](https://algird42.github.io/CCI_visualization/web/studio/?lang=ru) (GitHub Pages, русский и английский). Исходник: `web/studio/index.html` + `web/studio/data/`.
**План:** [docs/PLAN.md](docs/PLAN.md). **Отчёты:** [reports/STAGE2_CCI.md](reports/STAGE2_CCI.md), [docs/RESPONSE_MODEL.md](docs/RESPONSE_MODEL.md).

## Что внутри

| Этап | Что сделано | Где |
|---|---|---|
| 1. Данные | Атлас Haniffa (Xenium 5k, 110 срезов, ~1.7 млн клеток; scRNA), Castillo Visium, GSE162183, 10x Xenium; общий словарь типов клеток | `scripts/fetch*.py`, `scripts/build_*.py`, `src/cci/` |
| 2. CCI | LIANA+ по каждому образцу, сравнение условий по образцам с FDR; проверка осей IL-17 (псориаз) и IL-13 (AD) | `scripts/cci_*.py`, `reports/STAGE2_CCI.md` |
| 3. Визуализация | Круг CCI над тканью, сравнение «непоражённая / поражённая», вид Visium, галерея готовых видов | `web/studio/` |
| 4.1 Поле лиганда | Стационарное поле 8 цитокинов (D∇²c − kc − u(x)c + s(x) = 0) на сетке 8 мкм, секреция по измеренной мРНК, каскад IL-23 → T-клетки → кератиноциты | `simulate()` в `web/studio/index.html` |
| 4.2 Ответ клеток | GraphSAGE на графе соседей (30 мкм) + поля цитокинов → 27 генов-мишеней кератиноцитов в 4 программах (IL-17, TNF/NF-κB, IFN, тип 2); проверка на отложенных донорах; сравнение с базовыми линиями и Celcomen | `scripts/build_graph_data.py`, `scripts/train_gnn.py`, `scripts/celcomen_compare.py` |
| 4.3 Виртуальный биопрепарат | Анти-IL-17A, анти-IL-23, анти-TNF, анти-IL-4Rα и др. на исходных срезах против измеренных срезов того же донора после 8–12 недель лечения | `scripts/virtual_biologic.py` |

## Главные результаты

- CCI по образцам находит известную биологию: IL-17A/F и IL-22 от резидентных T-клеток к кератиноцитам в бляшке псориаза, IL-13 в очагах AD.
- Графовая сеть с полями цитокинов предсказывает программы ответа кератиноцитов у новых доноров лучше всех базовых линий: IL-17 r 0.51, тип 2 0.26, IFN 0.18, TNF 0.16. Celcomen (официальный пакет, 5 эпох) на той же задаче даёт r около 0.
- Виртуальный анти-IL-17A воспроизводит картину лечения псориаза (сильнее всего падает IL-17-программа, затем тип 2 и IFN), но примерно на пятую часть по величине.

## Ограничения

- CCI и поля посчитаны по мРНК, а не по белку; это гипотезы, а не измерения причинности.
- Параметры поля (диффузия, распад, пороги) приближённые; дальность сигнала вынесена на ползунок.
- Внутри одного среза все модели слабы (r 0.1–0.2): они хорошо отличают воспалённую ткань от спокойной, но плохо ранжируют соседние клетки.
- Панель 5k почти не несёт ответа кератиноцитов на IL-13, поэтому сценарии для AD (дупилумаб) почти ничего не меняют.
- Модель блокирует сигнал в ткани, какой она была; уход иммунных клеток и перестройку эпидермиса за недели лечения она не описывает. Какой препарат получал каждый донор, в данных атласа и препринта не указано.
- Шаг «IL-23 → активация T-клеток» задан вручную, поэтому анти-IL-23 выходит слабее анти-IL-17A.

## Пересчёт модели ответа (этап 4)
```bash
bash scripts/run_limited.sh logs/graph_data.log python scripts/build_graph_data.py     # графы и поля по 109 срезам
bash scripts/run_limited.sh logs/train_gnn.log python scripts/train_gnn.py             # CV и веса -> web/studio/data/gnn_model.json
python scripts/gnn_reference_levels.py                                                  # пределы полей и уровни непоражённой кожи
python scripts/export_studio_programs.py                                                # измеренные программы в срезы страницы
python scripts/celcomen_compare.py; python scripts/neighbour_expr_baseline.py           # сравнения
python scripts/virtual_biologic.py                                                      # виртуальный биопрепарат
```
`scripts/run_limited.sh` ограничивает память и потоки, чтобы ноутбук не зависал.

## Структура
```
data/raw/<набор>/     исходные файлы, как скачаны (вне git)
data/processed/       AnnData после обработки (вне git)
data/manifests/       списки файлов атласа Haniffa
data/DATASETS.md      опись наборов, условий, панелей генов
docs/PLAN.md          план по этапам (копия Claude Doc)
src/cci/              пакет: io.py (загрузчики), celltypes.py (общий словарь), zarr_rows.py
scripts/              загрузка и сборка обработанных данных
reports/              небольшие таблицы-результаты (в git)
web/studio/           страница SkinSignal Perturbation Studio и её данные
envs/cci.yml          conda-окружение
```

## Сборка обработанных данных
```bash
conda activate cci
python -I scripts/build_haniffa_xenium.py   # 110 срезов Xenium 5k -> data/processed/haniffa_xenium/
python -I scripts/build_haniffa_scrna.py    # сбалансированный scRNA-атлас -> data/processed/haniffa_scrna/
Rscript scripts/export_castillo_seurat.R "data/raw/castillo2023_psoriasis_visium/zenodo_7562864/ALL_SPATIAL_SAMPLES(HM_BATCH_CORRECTED).RDS" data/processed/castillo/psoriasis
```
В Python: `import sys; sys.path.insert(0, "src"); from cci.io import load_castillo, load_haniffa_xenium, ...`

## Окружение
```bash
conda env create -f envs/cci.yml
conda activate cci
```
Jupyter-ядро: `Python (cci)`.

## Данные
Загрузка всего нужного одной командой (докачивает оборванное, проверяет размеры, повторяет при обрывах связи; второй экземпляр не запустится):
```bash
setsid nohup bash scripts/fetch_all.sh >/dev/null 2>&1 &
tail -f logs/fetch_all.log
```
Внутри: `scripts/fetch.py` (Haniffa Xenium 5k, Haniffa scRNA, 10x Xenium preview, GSE162183, код Castillo) и `scripts/extract_castillo_rds.py` (только Visium RDS из 30-ГБ архива Zenodo). Старый `download_data.sh` больше не нужен.
Подробный список источников, лицензий и размеров: [data/DATASETS.md](data/DATASETS.md).

## Лицензия
Код: [MIT](LICENSE). Данные, которые скачивают скрипты, и производные от них таблицы в `reports/` и `web/studio/data/` остаются под лицензиями исходных наборов: см. [data/DATASETS.md](data/DATASETS.md).
