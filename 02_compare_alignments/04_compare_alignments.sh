#!/bin/bash
set -euo pipefail

BASEDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTDIR="${BASEDIR}/scripts"
OUTDIR="${BASEDIR}/alignments_compared"

source "${BASEDIR}/../venv/bin/activate"


echo "Comparing similarities between query alignments..."

python "${SCRIPTDIR}/calculate_diff_query.py" \
    "${BASEDIR}/alignments_merged/query_alignments.parquet" \
    "${BASEDIR}/alignments_compared/query_metrics.parquet" \
    "${BASEDIR}/alignments_compared/query_fails.parquet" \
    "${BASEDIR}/alignments_compared/query_overview.tsv"


echo "Comparing similarities between reference alignments..."

python "${SCRIPTDIR}/calculate_diff_reference.py" \
    "${BASEDIR}/alignments_merged/reference_alignments.parquet" \
    "${BASEDIR}/alignments_compared/reference_metrics.parquet" \
    "${BASEDIR}/alignments_compared/reference_fails.parquet" \
    "${BASEDIR}/alignments_compared/reference_overview.tsv"
