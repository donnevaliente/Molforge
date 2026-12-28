#!/usr/bin/env bash
# The full Phase 3a engine comparison (docs/phase3a.md §4), sequentially on this computer:
# three replicas, then a fixed-length timing run with nothing else running, then the summary.
#   MOLFORGE_OFFLINE=1 bash scripts/run_crosslink_compare.sh .demo/react_models .demo/crosslink_compare
set -e
MODELS=$1
OUT=$2
PY=.venv/Scripts/python
for k in 1 2 3; do
  $PY -u scripts/crosslink_compare.py "$MODELS" "$OUT" --only $k
done
$PY -u scripts/crosslink_compare.py "$MODELS" "$OUT" --timing 20
$PY -u scripts/crosslink_compare.py "$MODELS" "$OUT" --summarise
