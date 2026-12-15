#!/usr/bin/env bash
set -euo pipefail
export PY="${PY:-python}"
"$PY" challenge.py
# Fixed reference, full common query set. Compare EPA model and FastTree refit separately.
for arm in jc_model refit sparse; do
  mkdir -p "$arm"
  ln -s ../external/queries.fa "$arm/queries.fa"
  if [[ $arm == sparse ]]; then
    "$PY" - <<'PY'
from design import write
from engine import fa,load
from hashlib import sha256
ref=fa("external/ref.fa")
met=load("../met.json")
tips={}
for k in sorted(ref,key=lambda s:sha256(s.encode()).hexdigest()):
    tips.setdefault(met[k]["species"],k)
write(__import__('pathlib').Path("sparse/ref.fa"),((k,ref[k]) for k in tips.values()))
PY
  else
    ln -s ../external/ref.fa "$arm/ref.fa"
  fi
done
ln -s ../control/tree.nwk refit/tree.nwk
ln -s ../external/tree.nwk jc_model/tree.nwk
mkdir -p jc_model/stable
epa-ng --no-pre-mask --filter-acc-lwr .9999 --filter-max 6000 --model JC -s jc_model/ref.fa -t jc_model/tree.nwk -q jc_model/queries.fa -T 2 -w jc_model/stable > jc_model/stable/run.log 2>&1 &
epa=$!
printf "%s\n" unseen/? refit sparse | xargs -n 1 -P 6 bash run_one.sh
wait "$epa"
"$PY" - <<'PY'
from build import calc
from pathlib import Path
for x in [*sorted(Path('unseen').glob('?')),'refit','jc_model','sparse']:print(calc(x))
PY
