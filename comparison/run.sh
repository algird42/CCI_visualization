set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=3 PYTHONHASHSEED=42 NUMBA_CACHE_DIR=/tmp/ce5-numba MPLCONFIGDIR=/tmp/ce5-mpl
~/miniconda3/envs/cci/bin/python extract.py
node skin.cjs
~/miniconda3/envs/cellagentchat/bin/python -u cac.py
~/miniconda3/envs/cci/bin/python compare.py
