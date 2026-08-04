#!/bin/bash
set -euo pipefail

BASEDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

FISHNET="${BASEDIR}/../bin/fishnet"
ALIGNDIR="${BASEDIR}/alignments"

POD5DIR_HUMAN="${BASEDIR}/../01_data/rna_cox_human/pod5"
POD5DIR_OLIGO="${BASEDIR}/../01_data/rna_cox_oligo/pod5"

BASEWISESTATS_DIR="${BASEDIR}/reformat_stats"
INTERPOLATE_DIR_9MER="${BASEDIR}/reformat_interp_9mer"

SAMPLES_HUMAN=(h{1..4} as{1..6}) # CHANGE ONCE h5 & h6 WERE BASECALLED AND MAPPED
GENES=(COX{1..3})


function base_wise_stats {
    local alignment_file="$1"
    local pod5_data="$2"
    local region_of_interest="$3"
    local out_file="$4"

    echo "Caluclating base-wise statistics for ${alignment_file}; Writing to ${out_file}"

    $FISHNET reformat \
        --alignment "$alignment_file" \
        --out "$out_file" \
        --pod5 "$pod5_data" --rna \
        --positions-of-interest "$region_of_interest" \
        --threads "32" \
        --force-overwrite \
        --output-shape "melted"
}

function interpolate {
    local alignment_file="$1"
    local pod5_data="$2"
    local region_of_interest="$3"
    local target_size="$4"
    local out_file="$5"

    echo "Interpolating aligned signals into ${target_size} measurements per base for ${alignment_file}; Writing to ${out_file}"

    $FISHNET reformat \
        --alignment "$alignment_file" \
        --out "$out_file" \
        --pod5 "$pod5_data" --rna \
        --positions-of-interest "$region_of_interest" \
        --threads "32" \
        --force-overwrite \
        --strategy "interpolate" \
        --target-size "$target_size" \
        --output-shape "exploded"
}

function stats_interpolate {
    local alignment_file="$1"
    local pod5_data="$2"
    local region_of_interest_full="$3"
    local region_of_interest_9mer="$4"
    local out_filename="$5"

    local out_file_stats="${BASEWISESTATS_DIR}/${out_filename}"
    base_wise_stats "$alignment_file" "$pod5_data" "$region_of_interest_9mer" "$out_file_stats"

    local target_size="100"
    local out_file_interp_9mer="${INTERPOLATE_DIR_9MER}/${out_filename}"
    interpolate "$alignment_file" "$pod5_data" "$region_of_interest_9mer" "$target_size" "$out_file_interp_9mer"
}


echo "Setting up and loading the m1A coordinates"
python "${BASEDIR}/scripts/get_m1a_coordinates.py" \
    "${BASEDIR}/../01_data/rna_cox_human/ref" \
    "${BASEDIR}/../01_data/rna_cox_oligo/ref" \
    "${BASEDIR}/coordinates.txt" \
    5
source "${BASEDIR}/coordinates.txt"


echo "Reformatting the human samples"

for sample in "${SAMPLES_HUMAN[@]}"; do
    alignment_file="${ALIGNDIR}/${sample}.parquet"
    pod5_data="${POD5DIR_HUMAN}/${sample}.pod5"

    region_of_interest_full="chrM:${cox1_chrM_site}-${HALF_SIZE}"
    region_of_interest_9mer="chrM:${cox1_chrM_site}-4"
    stats_interpolate \
        "$alignment_file" \
        "$pod5_data" \
        "$region_of_interest_full" \
        "$region_of_interest_9mer" \
        "${sample}_cox1.parquet"

    region_of_interest_full="chrM:${cox2_chrM_site}-${HALF_SIZE}"
    region_of_interest_9mer="chrM:${cox2_chrM_site}-4"
    stats_interpolate \
        "$alignment_file" \
        "$pod5_data" \
        "$region_of_interest_full" \
        "$region_of_interest_9mer" \
        "${sample}_cox2.parquet"

    region_of_interest_full="chrM:${cox3_chrM_site}-${HALF_SIZE}"
    region_of_interest_9mer="chrM:${cox3_chrM_site}-4"
    stats_interpolate \
        "$alignment_file" \
        "$pod5_data" \
        "$region_of_interest_full" \
        "$region_of_interest_9mer" \
        "${sample}_cox3.parquet"
done


echo "Reformatting the oligo samples"

for i in 1 2 3; do
    alignment_file="${ALIGNDIR}/mod_cox${i}.parquet"
    pod5_data="${POD5DIR_OLIGO}/mod_cox${i}.pod5"
    region_of_interest_full="COX${i}_mod:${oligo_mod_site}-${HALF_SIZE}"
    region_of_interest_9mer="COX${i}_mod:${oligo_mod_site}-4"
    stats_interpolate \
        "$alignment_file" \
        "$pod5_data" \
        "$region_of_interest_full" \
        "$region_of_interest_9mer" \
        "mod_cox${i}.parquet"

    alignment_file="${ALIGNDIR}/unmod_cox${i}.parquet"
    pod5_data="${POD5DIR_OLIGO}/unmod_cox${i}.pod5"
    region_of_interest_full="COX${i}_unmod:${oligo_unmod_site}-${HALF_SIZE}"
    region_of_interest_9mer="COX${i}_unmod:${oligo_unmod_site}-4"
    stats_interpolate \
        "$alignment_file" \
        "$pod5_data" \
        "$region_of_interest_full" \
        "$region_of_interest_9mer" \
        "unmod_cox${i}.parquet"
done