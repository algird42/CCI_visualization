#!/usr/bin/env bash
# Single background download: repeats fetch.py and the Castillo extraction until everything is downloaded.
# Survives dropped connections; after a laptop reboot just run it again:
#   setsid nohup bash scripts/fetch_all.sh >/dev/null 2>&1 &
cd "$(dirname "$0")/.." || exit 1
LOG=logs/fetch_all.log; PY=/home/admin1/miniconda3/envs/cci/bin/python
exec 9>logs/fetch_all.lock; flock -n 9 || { echo "already running"; exit 0; }
for n in $(seq 200); do
  echo "=== pass $n $(date -Is)" >>"$LOG"
  python3 scripts/fetch.py >>"$LOG" 2>&1; a=$?
  "$PY" scripts/extract_castillo_rds.py >>"$LOG" 2>&1; b=$?
  [ $a = 0 ] && [ $b = 0 ] && { echo "=== ALL DONE $(date -Is)" >>"$LOG"; exit 0; }
  sleep $(( n < 10 ? 60 : 300 ))
done
