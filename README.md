# CCI visualization: общение клеток в поражённой и непоражённой коже

Портфолио-демо: как меняется межклеточная коммуникация (cell-cell interaction, CCI) в коже при псориазе и атопическом дерматите. План по этапам: [CCI-демо: план по этапам](https://claude.ai/artifact/7Lk1eWHqFhYQzmbJcgait5).

**Этап 1 (атлас):** single-cell + пространственные данные (Visium, Xenium), сравнение «поражённая / непоражённая / здоровая», круговая диаграмма CCI и вид Xenium-среза с отдельными клетками.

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
