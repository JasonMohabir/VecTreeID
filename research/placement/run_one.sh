#!/bin/bash
set -euo pipefail
dir=$1
cd "$dir"
if [ ! -s tree.nwk ]; then
  FastTree -nt -gtr -nosupport ref.fa > raw.nwk 2>fit.log
  "$PY" - <<'PY'
from ete3 import Tree
t=Tree('raw.nwk',format=1)
t.resolve_polytomy(default_dist=5e-9)
if len(t.children)==2:t.unroot()
t.write(outfile='tree.nwk',format=5,dist_formatter='%.10g')
PY
fi
mkdir -p stable
epa-ng --no-pre-mask --filter-acc-lwr .9999 --filter-max 6000 --model GTR+G -s ref.fa -t tree.nwk -q queries.fa -T 2 -w stable > stable/run.log 2>&1
if [[ "$dir" = test/* ]]; then
  makeblastdb -dbtype nucl -in ref.fa -out db >database.log
  PYTHONPATH=../../.. "$PY" -m vectreeid ends.fa --amplicon COX1 --threads 2 --out release --name trial --reference_msa ref.fa --reference_tree tree.nwk --reference_database db --taxonomy_dictionary_path ../../../tax.pkl --run_blast --run_msa --run_tree >release.log 2>&1
fi
