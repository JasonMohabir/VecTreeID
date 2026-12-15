#!/bin/bash
set -euo pipefail
export PY="${PY:-python}"
"$PY" augment.py
printf "%s\n" control expanded | xargs -n 1 -P 2 bash run_one.sh
"$PY" analyze_addition.py
