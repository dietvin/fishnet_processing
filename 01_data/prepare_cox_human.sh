#!/bin/bash
set -euo pipefail

#########################################################################################################
# This script sets up the human post-mortem alzheimers and healthy data from the provided pod5 reads.   #
#########################################################################################################

BASEDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATADIR="${BASEDIR}/rna_cox_human"

POD5DIR="${DATADIR}/pod5"
BAMDIR="${DATADIR}/bam"
REFDIR="${DATADIR}/ref"

# .env needs to contain: DORADO_BIN, DORADO_MODEL & DORADO_CUDA
source "${DATADIR}/.env"


echo "Setting up the reference"

REF="${REFDIR}/GRCh38_chrM.fa"
wget -O - "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/GRCh38.primary_assembly.genome.fa.gz" \
    | gzip -d | awk '/^>chrM/ {flag=1; print; next} /^>/ {flag=0} flag' \
    > "$REF"


echo "Setting up the annotations"

ANNOT="${REFDIR}/GRCh38_annot.bed"
wget -O - "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.basic.annotation.gtf.gz" \
    | gzip -d | awk '
        BEGIN {
            rename["MT-CO1"] = "COX1"
            rename["MT-CO2"] = "COX2"
            rename["MT-CO3"] = "COX3"
        }

        $3=="gene" && /ENSG00000198804|ENSG00000198712|ENSG00000198938/ {
            match($0, /gene_name "([^"]+)"/, a)
            print $1 "\t" ($4-1) "\t" $5 "\t" rename[a[1]] "\t0\t" $7
        }
    ' \
    > "$ANNOT"


echo "Basecalling and mapping the data"

function basecall_map {
    local pod5_file="$1"
    local bam_out="$2"

    $DORADO_BIN basecaller "$DORADO_MODEL" "$pod5_file" \
        --reference "$REF" \
        --emit-moves \
        -x "$DORADO_CUDA" \
        > "$bam_out"
}

for pod5_file in $POD5DIR/*.pod5; do
    sample=$(basename "$pod5_file" ".pod5")
    bam_file="${BAMDIR}/${sample}.bam"
    basecall_map "$pod5_file" "$bam_file"
done

basecall_map "/mnt/data01/vdietric/fishnet_processing/01_data/rna_cox_human/pod5/h5.pod5" "/mnt/data01/vdietric/fishnet_processing/01_data/rna_cox_human/bam/h5.bam"
basecall_map "/mnt/data01/vdietric/fishnet_processing/01_data/rna_cox_human/pod5/h6.pod5" "/mnt/data01/vdietric/fishnet_processing/01_data/rna_cox_human/bam/h6.bam"