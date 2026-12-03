# CCI visualization: общение клеток в поражённой и непоражённой коже

Портфолио-демо: как меняется межклеточная коммуникация (cell-cell interaction, CCI) в коже при псориазе и атопическом дерматите. План по этапам: [CCI-демо: план по этапам](https://claude.ai/artifact/7Lk1eWHqFhYQzmbJcgait5).

**Этап 1 (атлас):** single-cell + пространственные данные (Visium, Xenium), сравнение «поражённая / непоражённая / здоровая», круговая диаграмма CCI и вид Xenium-среза с отдельными клетками.

## Структура
```
data/raw/<набор>/     исходные файлы, как скачаны (не редактировать)
data/processed/       AnnData / JSON после обработки
data/manifests/       списки файлов для загрузки атласа Haniffa
notebooks/            анализ
src/                  код пайплайна
scripts/              загрузка данных
envs/cci.yml          conda-окружение
```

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
