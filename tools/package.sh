#!/usr/bin/env bash
# Export committed files only, exactly as they appear at HEAD.
set -euo pipefail
cd "$(dirname "$0")/.."
revision=$(git rev-parse --verify HEAD)
version=$(git show "$revision:vectreeid/__init__.py" | sed -n 's/^__version__ = "\([0-9.]*\)"$/\1/p')
[[ "$version" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]] || { echo "Invalid version" >&2; exit 1; }

mkdir -p dist
archive="VecTreeID-$version.zip"
git archive --format=zip --prefix=VecTreeID/ -o "dist/$archive" "$revision" -- \
  README.md CITATION.cff TaxonomyAssignmentPipeline.yml taxon_assignment.master.py \
  docs examples reference_databases tests tools vectreeid
cd dist
shasum -a 256 "$archive" | tee SHA256SUMS
