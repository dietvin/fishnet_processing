#!/bin/bash
set -euo pipefail

BASEDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

FISHNET="${BASEDIR}/../bin/fishnet"
ALIGNDIR="${BASEDIR}/alignments"

source "${BASEDIR}/../venv/bin/activate"
source "${BASEDIR}/.env"


POD5DIR_OLIGO="${BASEDIR}/../01_data/rna_cox_oligo/pod5"
BAMDIR_OLIGO="${BASEDIR}/../01_data/rna_cox_oligo/bam"

SAMPLES_OLIGO=(cox{1..3}_mod cox{1..3}_unmod)


POD5DIR_HUMAN="${BASEDIR}/../01_data/rna_cox_human/pod5"
BAMDIR_HUMAN="${BASEDIR}/../01_data/rna_cox_human/bam"

SAMPLES_HUMAN=(h{1..4} as{1..6}) # CHANGE ONCE h5 & h6 WERE BASECALLED AND MAPPED


function run_alignment {
    local bam_file=$1
    local pod5_file=$2
    local out_file=$3

    echo "Processing ${pod5_file} and ${bam_file}; Writing to ${out_file}"

    $FISHNET align \
        --bam "$bam_file" \
        --pod5 "$pod5_file" \
        --out "$out_file" \
        --rna \
        --alignment-type "reference" \
        --output-level 2 \
        --threads "$THREADS" \
        --force-overwrite
}


echo "Running reference-to-signal alignment for oligo data"

for sample in "${SAMPLES_OLIGO[@]}"; do
    bam_file="${BAMDIR_OLIGO}/${sample}.bam"
    pod5_file="${POD5DIR_OLIGO}/${sample}.pod5"
    aligned_file="${ALIGNDIR}/${sample}.parquet"

    run_alignment "$bam_file" "$pod5_file" "$aligned_file"
done

echo "Running reference-to-signal alignment for human data"

for sample in "${SAMPLES_HUMAN[@]}"; do
    bam_file="${BAMDIR_HUMAN}/${sample}.bam"
    pod5_file="${POD5DIR_HUMAN}/${sample}.pod5"
    aligned_file="${ALIGNDIR}/${sample}.parquet"

    run_alignment "$bam_file" "$pod5_file" "$aligned_file"
done

bam_file="${BAMDIR_HUMAN}/h6.bam"
pod5_file="${POD5DIR_HUMAN}/h6.pod5"
aligned_file="${ALIGNDIR}/h6.parquet"

run_alignment "$bam_file" "$pod5_file" "$aligned_file"
