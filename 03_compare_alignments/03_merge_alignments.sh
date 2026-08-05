#!/bin/bash
set -euo pipefail

BASEDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTDIR="${BASEDIR}/scripts"
OUTDIR="${BASEDIR}/alignments_merged"
BAMFILE="${BASEDIR}/../01_data/dna_giab/subsets/mixed_100000/subset.bam"

source "${BASEDIR}/../venv/bin/activate"

echo "Merging the query alignments..."

python "${SCRIPTDIR}/merge_parsed_alignments.py" \
    "${BASEDIR}/alignments/fishnet_query.parquet" \
    "${BASEDIR}/alignments/remora_query.tsv" \
    "${BASEDIR}/alignments_parsed/f5c_query.tsv" \
    "${BASEDIR}/alignments_parsed/uncalled4_query.tsv" \
    "${BASEDIR}/alignments_merged" \
    "query"


echo "Merging the reference alignments..."

python "${SCRIPTDIR}/merge_parsed_alignments.py" \
    "${BASEDIR}/alignments/fishnet_reference.parquet" \
    "${BASEDIR}/alignments/remora_reference.tsv" \
    "${BASEDIR}/alignments_parsed/f5c_reference.tsv" \
    "${BASEDIR}/alignments_parsed/uncalled4_reference.tsv" \
    "${BASEDIR}/alignments_merged" \
    "reference" \
    "$BAMFILE"
