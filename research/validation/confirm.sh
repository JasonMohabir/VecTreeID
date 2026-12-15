#!/usr/bin/env bash
set -euo pipefail
d="$(cd "$(dirname "$0")" && pwd)"
export PYTHONPATH="$d/../placement:$d"
export PY="${PY:-python}"
"$PY" "$d/confirm.py" prepare
(
  cd confirmation
  for arm in release extended; do
    bash "$d/classify.sh" "$arm"
    "$PY" "$d/scores.py" --arm "$arm"
  done
)
"$PY" "$d/confirm.py" evaluate
