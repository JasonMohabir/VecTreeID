#!/usr/bin/env bash
set -euo pipefail
d="$(cd "$(dirname "$0")" && pwd)"
export PYTHONPATH="$d/../placement:$d"
exec "${PY:-python}" "$d/apply.py" "$@"
