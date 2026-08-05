#!/bin/bash
set -euo pipefail

BASEDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INDIR="${BASEDIR}/alignments"
SCRIPTDIR="${BASEDIR}/scripts"
OUTDIR="${BASEDIR}/alignments_parsed"

BAMFILE="${BASEDIR}/../01_data/dna_giab/subsets/mixed_100000/subset.bam"

source "${BASEDIR}/../venv/bin/activate"

echo "Parsing the output files into a uniform format"

echo "Parsing f5c query output..."
python "${SCRIPTDIR}/parse_f5c_output.py" "${INDIR}/f5c_query.tsv" "${OUTDIR}/f5c_query.tsv" "query"

echo "Parsing f5c reference output..."
python "${SCRIPTDIR}/parse_f5c_output.py" "${INDIR}/f5c_reference.tsv" "${OUTDIR}/f5c_reference.tsv" "reference" "$BAMFILE"

echo "Parsing uncalled4 query output..."
python "${SCRIPTDIR}/parse_uncalled4_output.py" "${INDIR}/uncalled4_query.tsv" "${OUTDIR}/uncalled4_query.tsv" "query"

echo "Parsing uncalled4 reference output..."
python "${SCRIPTDIR}/parse_uncalled4_output.py" "${INDIR}/uncalled4_reference.tsv" "${OUTDIR}/uncalled4_reference.tsv" "reference" "$BAMFILE"