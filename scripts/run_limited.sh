#!/usr/bin/env bash
# Run a heavy job without freezing the 15 GB laptop: hard RAM cap (killed instead of swapping the
# whole system), 4 CPU threads, low priority. Usage: bash scripts/run_limited.sh <log> <cmd...>
log=$1; shift
mkdir -p "$(dirname "$log")" || { echo "run_limited: cannot create $(dirname "$log")" >&2; exit 1; }
export MPLBACKEND=Agg OMP_NUM_THREADS=${THREADS:-4} OPENBLAS_NUM_THREADS=${THREADS:-4} MKL_NUM_THREADS=${THREADS:-4} NUMBA_NUM_THREADS=${THREADS:-4}
exec systemd-run --user --scope --quiet -p MemoryMax=${MEM:-8G} -p MemorySwapMax=0 nice -n 10 "$@" > "$log" 2>&1
