#!/usr/bin/env bash
# Run in a new study directory. Reference and published results remain read-only.
set -euo pipefail
umask 077
export PY="${PY:-python}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
source_dir="$(cd "$(dirname "$0")" && pwd)"
repo="$(cd "$source_dir/.." && pwd)"
target="${1:?Provide a new study directory outside the repository}"
for tool in "$PY" FastTree gappa raxml-ng epa-ng makeblastdb blastn mafft curl; do
    command -v "$tool" > /dev/null || { echo "Missing $tool" >&2; exit 1; }
done
"$PY" -c 'import sys, sklearn, pandas, Bio, ete3; assert sys.flags.optimize==0, "Disable Python optimization for checks"'
mkdir "$target"
if [[ -n "${VECTREE_ENA_CACHE:-}" ]]; then
    cache="$(cd "$VECTREE_ENA_CACHE" && pwd)"
fi
cd "$target"
cp -R "$repo/vectreeid" .
mkdir -p reference_databases assignment_results placement/external
cp "$repo"/reference_databases/{COX1.reference.msa,COX1.reference.resolved.nwk,ITS2.reference.fasta,taxonomy.zip} reference_databases/
cp "$repo"/assignment_results/{All_ASVSeqs_FieldSamples,S1_Field_Sample_Assessment_Table}.xlsx assignment_results/
cp "$source_dir"/*.py .
cp "$source_dir"/placement/*.{sh,py} placement/
cp "$source_dir"/placement/external/{meta,selected}.tsv placement/external/
"$PY" catalog.py --repo . --out catalog > catalog.log
"$PY" paired.py --repo . --out paired > paired.log
"$PY" fusion.py --demo-dir demo
"$PY" fusion.py --taxonomy demo/taxonomy.tsv --evidence demo/evidence.tsv --out demo/results.tsv
"$PY" -m unittest discover -s .
"$PY" prepare.py > prepare.log
"$PY" compact.py
cd placement
bash fit.sh
if [[ -n "${VECTREE_ENA_CACHE:-}" ]]; then
    cp "$cache"/part[0-9]*.fa external/
fi
bash panel.sh
# Stop if live ENA versions, intervals, or accepted signatures have changed.
cmp "$source_dir/evidence/placement/external/panel_audit.tsv" external/panel_audit.tsv
"$PY" build.py development test external
"$PY" learn.py
"$PY" decision.py
"$PY" evaluate.py
bash expand.sh
bash challenge.sh
bash lengths.sh
bash gappa.sh external development/*[0-4] test/*[0-4] unseen/?
"$PY" geometry.py --jplace external/stable/epa_result.jplace --labels labels.json --out geometry.tsv
"$PY" compare_all.py
"$PY" synthesis.py
"$PY" replay.py
"$PY" replay.py --relaxed
"$PY" replay.py --open
"$PY" replay.py --synthesis
"$PY" quality.py
"$PY" benchmark.py
"$PY" frontier.py
"$PY" boundaries.py
"$PY" stress.py
"$PY" verify.py
"$PY" explore.py --jplace mix_replay/public0/epa/epa_result.jplace --decisions mix_replay/public0/calls.tsv --out synthesis.html
"$PY" -m unittest discover -s .
mkdir -p transfer
cp "$source_dir"/placement/transfer/{meta,selected}.tsv transfer/
if [[ -n "${VECTREE_TRANSFER_CACHE:-}" ]]; then
    cp "$VECTREE_TRANSFER_CACHE"/part[0-9]*.fa transfer/
fi
bash transfer.sh "$source_dir/evidence/placement/transfer/panel_audit.tsv"
"$PY" check_policies.py
"$PY" "$source_dir/compare_runs.py" .. --out report/reproduction.tsv
