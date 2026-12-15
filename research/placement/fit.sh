#!/bin/bash
set -euo pipefail
export PY="${PY:-python}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
"$PY" design.py > design.log
printf "%s\n" development/novel? development/absent? development/record? test/novel? test/absent? test/record? | xargs -n 1 -P 9 bash run_one.sh
