#!/bin/bash
set -euo pipefail
export PY="${PY:-python}"
"$PY" -u external.py
cd external
ln -s ../../reference_databases/COX1.reference.msa ref.fa
ln -s ../../reference_databases/COX1.reference.resolved.nwk tree.nwk
mkdir stable
epa-ng --no-pre-mask --filter-acc-lwr .9999 --filter-max 6000 --model GTR+G -s ref.fa -t tree.nwk -q queries.fa -T 4 -w stable > stable/run.log 2>&1
PYTHONPATH=../.. "$PY" -m vectreeid ends.fa --amplicon COX1 --threads 3 --out release --name trial --cache-dir ../../field/.vectreeid-cache >release.log 2>&1
