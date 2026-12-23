set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=2 PYTHONHASHSEED=42 NUMBA_CACHE_DIR=/tmp/ce5-numba MPLCONFIGDIR=/tmp/ce5-mpl
py=$HOME/miniconda3/envs/cci/bin/python
"$py" prepare.py
for d in s[0-9]*;do node skin.cjs "$d";node global.cjs "$d";done
FORCE_COHORT=1 "$HOME/miniconda3/envs/cellagentchat/bin/python" batch.py
for f in analyze summary plot maps;do "$py" "$f.py";done
