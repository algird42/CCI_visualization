#!/usr/bin/env bash
# Single background download: repeats fetch.py and the Castillo extraction until everything is downloaded.
# Survives dropped connections; after a laptop reboot just run it again (from a shell with `conda activate cci`):
#   setsid nohup bash scripts/fetch_all.sh >/dev/null 2>&1 &
# Interpreter: $PYTHON if set, otherwise `python` from the active environment.
# Exit codes: 0 all done or another instance already running; 1 setup error; 2 gave up after all passes.
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs || { echo "fetch_all: cannot create logs/" >&2; exit 1; }
LOG=logs/fetch_all.log; LOCK=logs/fetch_all.lock; PASSES=200

if ! exec 9>>"$LOCK"; then
  echo "fetch_all: cannot open $LOCK" | tee -a "$LOG" >&2; exit 1
fi
flock -n -E 75 9; rc=$?
if [ $rc = 75 ]; then echo "fetch_all: already running"; exit 0; fi
if [ $rc != 0 ]; then echo "fetch_all: flock failed (code $rc)" | tee -a "$LOG" >&2; exit 1; fi

PY=${PYTHON:-$(command -v python)}
if [ -z "$PY" ] || ! "$PY" --version >/dev/null 2>&1; then
  echo "fetch_all: no python found; run 'conda activate cci' first or set PYTHON" | tee -a "$LOG" >&2; exit 1
fi
{ echo "=== start $(date -Is) python: $PY ($("$PY" --version 2>&1)) env: ${CONDA_DEFAULT_ENV:-none}"
  [ "${CONDA_DEFAULT_ENV:-}" = cci ] || [ -n "${PYTHON:-}" ] || echo "WARNING: conda env 'cci' is not active"
} >>"$LOG"

for n in $(seq $PASSES); do
  echo "=== pass $n $(date -Is)" >>"$LOG"
  "$PY" scripts/fetch.py >>"$LOG" 2>&1; a=$?
  "$PY" scripts/extract_castillo_rds.py >>"$LOG" 2>&1; b=$?
  [ $a = 0 ] && [ $b = 0 ] && { echo "=== ALL DONE $(date -Is)" >>"$LOG"; exit 0; }
  [ $n -lt $PASSES ] && sleep $(( n < 10 ? 60 : 300 ))
done
echo "=== GAVE UP after $PASSES passes $(date -Is) (fetch.py=$a, extract=$b)" | tee -a "$LOG" >&2
exit 2
