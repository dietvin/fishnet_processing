#!/bin/bash
set -eu

#########################################################################################################
# This script sets up the benchmark datasets from ONT's genome in a bottle dataset. To run it make sure #
# that (1) the SAMTOOLS and (2) the F5C variables are set in the .env file. The python dependencies are #
# installed automatically in a virtual environment in this script.                                      # 
#########################################################################################################

BASEDIR="/mnt/data01/vdietric/fishnet_processing"
SCRIPTDIR="${BASEDIR}/01_data/scripts"
POD5DIR="${BASEDIR}/01_data/pod5"
SUBSETDIR="${BASEDIR}/01_data/subsets"

REFFILE="${BASEDIR}/01_data/ref.fa"

# Variables for Dorado basecaller
MODEL="/mnt/data01/vdietric/tools/dorado-1.0.2-linux-x64/models/dna_r10.4.1_e8.2_400bps_sup@v5.0.0"
CUDA="cuda:0,1"
# f5c path
F5C="${BASEDIR}/bin/f5c"


echo "Preparing the Python environment..."

VENVDIR="${BASEDIR}/venv"
python -m venv "$VENVDIR"
source "${VENVDIR}/bin/activate"
pip install -r "${BASEDIR}/requirements.txt"


echo "Downloading the reference genome..."

wget -O "${BASEDIR}/01_data/ref.fa.gz" \
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_48/GRCh38.primary_assembly.genome.fa.gz"
gzip -d "${BASEDIR}/01_data/ref.fa.gz"


echo "Downloading the kmer-table..."

wget -O "${BASEDIR}/01_data/levels.txt" \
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
    --reference "${BASEDIR}/01_data/ref.fa" \
    --emit-moves \
    -x "$CUDA" \
    > "${BASEDIR}/01_data/giab.bam"


echo "Subsetting the data into into short, medium and long reads..."

python "${SCRIPTDIR}/subset_full_data.py" \
    "${BASEDIR}/01_data/giab.bam" \
    "$POD5DIR" \
    "$SUBSETDIR" \
    "100,1000,10000,100000"


echo "Setting up special data for f5c..."

for read_length in short medium long; do
    for n_reads in 100 1000 10000 100000; do
        subset_name="${read_length}_${n_reads}"
        echo "Processing subset ${subset_name}"

        blue-crab p2s "${SUBSETDIR}/${subset_name}/subset.pod5" \
            -o "${SUBSETDIR}/${subset_name}/subset.blow5"

        samtools fastq -@ 32 \
            "${SUBSETDIR}/${subset_name}/subset.bam" \
            > "${SUBSETDIR}/${subset_name}/subset.fastq"

        # Needed to get Uncalled4 to work with the data...
        samtools sort -@ 32 \
            "${SUBSETDIR}/${subset_name}/subset.bam" \
            > "${SUBSETDIR}/${subset_name}/subset.sorted.bam"
        
        mv "${SUBSETDIR}/${subset_name}/subset.sorted.bam" \
            "${SUBSETDIR}/${subset_name}/subset.bam"

        samtools index -@ 32 \
            "${SUBSETDIR}/${subset_name}/subset.bam"
        
        # Creates subset.blow5.idx, subset.fastq.index, subset.fastq.index.fai and subset.fastq.index.gzi
        $F5C index -t 32 --slow5 "${SUBSETDIR}/${subset_name}/subset.blow5" \
            "${SUBSETDIR}/${subset_name}/subset.fastq"
    done
done