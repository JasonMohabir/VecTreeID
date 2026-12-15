#!/usr/bin/env bash
set -euo pipefail
export PY="${PY:-python}"
mkdir lengths
ln -s ../external/ref.fa lengths/ref.fa
ln -s ../external/queries.fa lengths/queries.fa
# Two released labels contain embedded apostrophes. Use reversible temporary IDs.
"$PY" - <<'PY'
from pathlib import Path
from engine import fa
from design import write
from ete3 import Tree
ref=fa('external/ref.fa')
ids={k:'T'+str(i) for i,k in enumerate(ref)}
t=Tree('external/tree.nwk',format=1)
for tip in t: tip.name=ids[tip.name]
t.write(outfile='lengths/input.nwk',format=5,dist_formatter='%.15g')
write(Path('lengths/input.fa'), ((ids[k],v) for k,v in ref.items()))
PY
raxml-ng --evaluate --msa lengths/input.fa --tree lengths/input.nwk --model GTR+G --threads 2 \
  --seed 3107 --prefix lengths/optimized > lengths/raxml.log 2>&1
"$PY" - <<'PY'
from engine import fa
from ete3 import Tree
ref=list(fa('external/ref.fa'))
t=Tree('lengths/optimized.raxml.bestTree',format=1)
for tip in t: tip.name=ref[int(tip.name[1:])]
original=Tree('external/tree.nwk',format=1)
assert len(t)==len(ref) and set(t.get_leaf_names())==set(ref)
assert t.robinson_foulds(original,unrooted_trees=True)[0]==0
t.write(outfile='lengths/tree.nwk',format=5,dist_formatter='%.15g')
PY
bash run_one.sh lengths
"$PY" -c "from build import calc; print(calc('lengths'))"
