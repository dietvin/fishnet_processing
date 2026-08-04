# Data preparation

This module contains all code needed to prepare the alignment tools, the *Genome in a bottle* (GIAB) data and the human and oligo COX1/2/3 direct RNA datasets for the following modules.

## Environment variables

For execution, the following variables must be set in the `.env` file:
- `DORADO_BIN`: The path to the dorado binary
- `DORADO_MODEL`: The path to the dorado `rna004_130bps_sup@v5.2.0`
- `DORADO_CUDA`: Cuda configuration (e.g. `cuda:0`)


## Preparing tools

[`prepare_tools.sh`](./prepare_tools.sh) does the following:
1. Set up the Fishnet binary in [`../bin/fishnet`](../bin/fishnet)
2. Set up the f5c binary in [`../bin/f5c`](../bin/f5c)
3. Set up a clean mamba environment called `uncalled4_env` and installs Uncalled4 into it
4. Set up a clean mamba environment called `remora_env` and installs Remora into it


## GIAB DNA

To prepare the GIAB DNA data, execute the [`prepare_giab_data.sh`](./prepare_giab_data.sh) script. This does the following:
1. Sets up the Python venv and installs dependencies
2. Downloads the reference genome
3. Downloads the kmer-levels table
4. Downloads the POD5 files
5. Basecalls and maps the POD5 data
6. Subsets the data into subsets of 100/1000/10000/100000 short/medium/long/mixed reads
7. For each subset, prepares various input files that are required later:
    - POD5 -> BLOW5
    - BAM -> FASTQ
    - Sorts and indexes BAM file
    - Runs the f5c `index` command (this creates the `subset.blow5.idx`, `subset.fastq.index`, `subset.fastq.index.fai` and `subset.fastq.index.gzi` files)

All output is written to [`./dna_giab/`](./dna_giab/), and all subsets are written to the [`./dna_giab/subsets/`](./dna_giab/subsets/) directory.


## COX oligo

To prepare the direct RNA data from the oligos for the m1A analysis, execute the [`prepare_m1a_data.sh`](./prepare_m1a_data.sh) script. It requires that the pod5 files are placed in [./rna_cox_oligo/pod5/](./rna_cox_oligo/pod5/):
```
./rna_cox_oligo/
└── pod5
    ├── mod_cox1.pod5
    ├── mod_cox2.pod5
    ├── mod_cox3.pod5
    ├── unmod_cox1.pod5
    ├── unmod_cox2.pod5
    └── unmod_cox3.pod5
```

The script performs basecalling and mapping against the fitting references provided in [./rna_m1a/ref/](./rna_m1a/ref/) for each sample.


## COX human

The script [`prepare_cox_human.sh`](./prepare_cox_human.sh) set up the human data for the m1A analysis. It requires the pod5 files in [`./rna_cox_human/pod5`](./rna_cox_human/pod5):
```
./rna_cox_human/
└── pod5
    ├── as1.pod5
    ├── as2.pod5
    ├── as3.pod5
    ├── as4.pod5
    ├── as5.pod5
    ├── as6.pod5
    ├── h1.pod5
    ├── h2.pod5
    ├── h3.pod5
    ├── h4.pod5
    ├── h5.pod5
    └── h6.pod5
```

The script does the following:
1. Download and isolate the chrM sequence from gencode GRCh38 primary assembly
2. Download and isolate the COX1, COX2 and COX3 annotations from the Gencode basic gene annotation
3. Basecall and map each replicate against chrM