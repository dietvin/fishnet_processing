#!/bin/bash
set -euo pipefail

BASEDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTDIR="${BASEDIR}/scripts"
OUTDIR="${BASEDIR}/alignments_compared"

source "${BASEDIR}/../venv/bin/activate"


echo "Comparing similarities between Fishnet and Remora for the query alignment..."

python "${SCRIPTDIR}/calculate_diff_all.py" \
    "${MERGED_DIR}/query_alignments.parquet" \
    "${COMPDIR}/query_metrics.parquet"


echo "Comparing similarities between Fishnet and Remora for the reference alignment..."

python "${SCRIPTDIR}/calculate_diff_fishnet_remora.py" \
    "${MERGED_DIR}/reference_alignments.parquet" \
    "${COMPDIR}/reference_metrics.parquet"
