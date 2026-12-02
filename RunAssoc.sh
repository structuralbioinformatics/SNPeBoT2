#!/usr/bin/env bash
set -euo pipefail

TF=$1
Chrom=$2
Prediction=$3
Position=$4
jobid=$5
assembly=$6
SNPId=$7
cd AssociationFilter
echo "python AssociationFilter.py $TF $Chrom $Prediction $Position $assembly ../Output_$jobid/associations/assoc_$SNPId.csv"

mkdir -p ../Output_$jobid/associations
python AssociationFilter.py "$TF" "$Chrom" "$Prediction" "$Position" "$assembly" "../Output_$jobid/associations/assoc_$SNPId.csv"

mkdir -p ../Output_$jobid/enrichment
cd ..
target_dir="Output_$jobid/enrichment/$SNPId"
summary="$target_dir/disease_summary.json"
attempt_marker=$(mktemp "Output_$jobid/enrichment/.attempt.XXXXXX")
trap 'rm -f -- "$attempt_marker"' EXIT
for i in 4 3 2; do
    touch "$attempt_marker"
    if python enrichment_worker.py "$jobid" "$i" "$SNPId" &&
        [[ -s "$summary" && "$summary" -nt "$attempt_marker" ]]; then
        echo "Enrichment summary written at completeness threshold $i."
        exit 0
    fi
    echo "No completed enrichment summary at completeness threshold $i." >&2
done

echo "No completed enrichment summary at any completeness threshold." >&2
exit 1
