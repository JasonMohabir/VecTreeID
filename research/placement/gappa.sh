#!/usr/bin/env bash
set -euo pipefail
export PY="${PY:-python}"
for p in "$@"; do
    out="gappa/$p"
    mkdir -p "$out"
    "$PY" taxopath.py "$p/ref.fa" > "$out/taxa.tsv"
    gappa examine assign --taxon-file "$out/taxa.tsv" --jplace-path "$p/stable/epa_result.jplace" \
        --per-query-results --out-dir "$out" --threads 2 > "$out/gappa.log" 2>&1
done
