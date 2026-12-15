#!/usr/bin/env bash
set -euo pipefail
arm=$1
mkdir "$arm/epa"
epa-ng --no-pre-mask --filter-acc-lwr .9999 --filter-max 6000 --model GTR+G \
    -s "$arm/ref.fa" -t "$arm/tree.nwk" -q queries.fa -T 2 -w "$arm/epa" > "$arm/epa.log" 2>&1
gappa examine assign --jplace-path "$arm/epa/epa_result.jplace" --taxon-file "$arm/taxa.tsv" \
    --per-query-results --out-dir "$arm" --threads 2 > "$arm/gappa.log" 2>&1
