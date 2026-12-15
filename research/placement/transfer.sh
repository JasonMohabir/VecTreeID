#!/usr/bin/env bash
set -euo pipefail
export PY="${PY:-python}"
"$PY" transfer.py
"$PY" -c "from external import run; run('transfer')"
if [[ -n "${1:-}" ]]; then cmp "$1" transfer/panel_audit.tsv; fi
(
  cd transfer
  PYTHONPATH=../.. "$PY" -m vectreeid ends.fa --amplicon COX1 --threads 2 --out release --name trial \
    --cache-dir ../../field/.vectreeid-cache > release.log 2>&1
)
for policy in guard open synthesis; do
    "$PY" place.py --repo .. --query transfer/complete.fa --layout aligned --out "transfer/$policy" --policy "$policy"
done
"$PY" transfer.py --report
