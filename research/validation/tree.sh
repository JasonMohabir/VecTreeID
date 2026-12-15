#!/usr/bin/env bash
set -euo pipefail
cd "$1"
FastTree -nt -gtr -nosupport ref.fa > raw.nwk 2> fit.log
"$PY" - <<'PY'
from ete3 import Tree
t=Tree('raw.nwk',format=1)
t.resolve_polytomy(default_dist=5e-9)
if len(t.children)==2:t.unroot()
t.write(outfile='tree.nwk',format=5,dist_formatter='%.10g')
PY
