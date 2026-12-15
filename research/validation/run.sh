#!/usr/bin/env bash
# Run from a checkout of the research branch. The output directory must be new.
set -euo pipefail
umask 077
export PY="${PY:-python}" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
d="$(cd "$(dirname "$0")" && pwd)"
repo="$(cd "$d/../.." && pwd)"
export PYTHONPATH="$d/../placement:$d"
target="${1:?Provide a fresh output directory}"
mkdir "$target"
cd "$target"
if [[ -n "${ENA_ARCHIVE:-}" ]]; then
  ln -s "$ENA_ARCHIVE" ena
fi
cp "$d/selected.tsv" .
"$PY" "$d/acquire.py"
"$PY" "$d/restore.py" --repo "$repo" --out previous
"$PY" "$d/curate.py" --repo "$repo" --study previous
cp "$d"/report/{calibration.tsv,frozen.json} report/
for arm in refit backed extended traceable; do
  bash "$d/tree.sh" "$arm"
done
"$PY" "$d/panel.py"
for file in sources panel curation inventory; do
  cmp "report/$file.tsv" "$d/report/$file.tsv"
done
for arm in release refit backed extended traceable; do
  bash "$d/classify.sh" "$arm"
  "$PY" "$d/scores.py" --arm "$arm"
done
"$PY" "$d/summarize.py"
"$PY" "$d/diagnostics.py"
"$PY" "$d/inventory.py"
"$PY" "$d/verify.py"
cmp report/library.tsv "$d/report/library.tsv"
cmp report/cases.tsv "$d/report/cases.tsv"
cp "$d/reserve_hits.tsv" .
bash "$d/confirm.sh"
cmp confirmation/report/cases.tsv "$d/confirmation/cases.tsv"
"$PY" "$d/combined.py"
"$PY" "$d/provenance.py"
"$PY" "$d/stress.py"
