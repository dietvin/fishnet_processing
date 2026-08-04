#!/bin/bash
set -euo pipefail

#########################################################################################################
# This script sets up the benchmark datasets from ONT's genome in a bottle dataset. To run it make sure #
# that samtools is in the $PATH. It downloads the reference file, the kmer table and the pod5 files.    #
# The pod5 file files are base-called and mapped. Afterwards, the data is split into short, medium and  #
# long reads. The three subsets are then subset again by different number of reads.                     # 
#########################################################################################################

BASEDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GIABDIR="${BASEDIR}/dna_giab"

SCRIPTDIR="${GIABDIR}/scripts"
POD5DIR="${GIABDIR}/pod5"
SUBSETDIR="${GIABDIR}/subsets"

# Load dorado basecaller variables (model & cuda settings; must contain DORADO_BIN, DORADO_MODEL & DORADO_CUDA)
source "${GIABDIR}/.env"
# f5c path
F5C="${BASEDIR}/../bin/f5c"


echo "Preparing the Python environment..."

VENVDIR="${BASEDIR}/../venv"
python -m venv "$VENVDIR"
source "${VENVDIR}/bin/activate"
pip install -r "${BASEDIR}/../requirements.txt"


echo "Downloading the reference genome..."

wget -O "${GIABDIR}/ref.fa.gz" \
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_48/GRCh38.primary_assembly.genome.fa.gz"
gzip -d "${GIABDIR}/ref.fa.gz"


echo "Downloading the kmer-table..."

wget -O "${GIABDIR}/levels.txt" \
    "https://raw.githubusercontent.com/nanoporetech/kmer_models/refs/heads/master/dna_r10.4.1_e8.2_400bps/9mer_levels_v1.txt"


echo "Downloading pod5 files..."

for i in {0..19}; do
    filename="PAW79146_c6420e1f_4af91fd6_${i}.pod5"
    echo "Downloading file '${filename}'"
    aws s3 cp --no-sign-request \
        "s3://ont-open-data/giab_2025.01/flowcells/HG001/PAW79146/pod5/${filename}" \
        "$POD5DIR"
done


echo "Base-calling pod5 data..."

dorado basecaller "$MODEL" "$POD5DIR" \
    --reference "${GIABDIR}/ref.fa" \
    --emit-moves \
    -x "$DORADO_CUDA" \
    > "${GIABDIR}/giab.bam"


echo "Subsetting the data into into short, medium and long reads..."

python "${SCRIPTDIR}/subset_full_data.py" \
    "${GIABDIR}/giab.bam" \
    "$POD5DIR" \
    "$SUBSETDIR" \
    "100,1000,10000,100000"


SUBSETDIR="${GIABDIR}/subsets_new"

python "${SCRIPTDIR}/subset_full_data.py" \
    "${GIABDIR}/giab.bam" \
    "$POD5DIR" \
    "$SUBSETDIR" \
    "100,1000,10000,100000"



echo "Setting up special data for f5c..."
ml samtools

# Prepares bam and pod5 data for the benchmarking since some tools require
# other input files. Transforms pod5 data to blow5 and bam data to fastq for
# F5C. Also runs F5C's index command to set up all files required for it.
# Explicit bam sorting is implemented to get uncalled4 to work with the
# subset data.
function prep_for_benchmark {
    local bam_in="$1"
    local pod5_in="$2"
    local blow5_out="$3"
    local fastq_out="$4"

    blue-crab p2s --threads 32 "$pod5_in" --output "$blow5_out"

    sorted_bam="${bam_in%.bam}.sorted.bam"

    # Filtering supplementary & secondary alignments is done to prevent a bug
    # in Uncalled4 that hasn't been fixed yet (https://github.com/skovaka/uncalled4/issues/46)
    samtools sort -@ 32 "$bam_in" | samtools view -@ 32 -F 2304 -b > "$sorted_bam"
    mv "$sorted_bam" "$bam_in"
    samtools index -@ 32 "${bam_in}"

    # This is required only for f5c
    samtools fastq -@ 32 "$bam_in" > "$fastq_out"
    $F5C index -t 32 --slow5 "$blow5_out" "$fastq_out"
}

echo "Processing full GIAB dataset"
prep_for_benchmark \
    "${GIABDIR}/giab.bam" \
    "${GIABDIR}/pod5" \
    "${GIABDIR}/giab.blow5" \
    "${GIABDIR}/giab.fastq"

for read_length in mixed; do
    for n_reads in 100 1000 10000 100000; do
        subset_name="${read_length}_${n_reads}"
        echo "Processing subset ${subset_name}"

        prep_for_benchmark \
            "${SUBSETDIR}/${subset_name}/subset.bam" \
            "${SUBSETDIR}/${subset_name}/subset.pod5" \
            "${SUBSETDIR}/${subset_name}/subset.blow5" \
            "${SUBSETDIR}/${subset_name}/subset.fastq"
    done
done