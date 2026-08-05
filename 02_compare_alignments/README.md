# Comparing produced alignments

This module contains all code for comparing alignments produced by `Fishnet`, `Remora`, `f5c` and `Uncalled4`. Here, the subset containing [100000 mixed-length reads](../01_data/dna_giab/subsets/mixed_100000/) is used.

## Environment variables

For execution, the following variables must be set in the `.env` file:
- `MAMBA`: Path to the mamba binary


## Create alignments

To calculates both reference- and query-to-signal alignments for all four tools, execute the [`01_create_alginments.sh`](./01_create_alignments.sh) script. The alignments are written to the [`./alignments/`](./alignments/). Fishnet alignments are written to PARQUET format, all others are written to TSV. The output files are named as follows: `<tool-name>_<alignment-type>.<tsv/parquet>`

## Parse alignments

The [02_parse_alignments.sh](./02_parse_alignments.sh) script processes the output files produced by f5c and Uncalled4 into the same format produced by Remora and Fishnet. F5c output is parsed in [`./scripts/parse_f5c_output.py`](./scripts/parse_f5c_output.py) and Uncalled4 output in [`./scripts/parse_uncalled4_output.py`](./scripts/parse_uncalled4_output.py). The parsed data is written to the [`./alignments_parsed/`](./alignments_parsed/) directory.

## Merge alignments

The [`03_merge_alignments.sh`](./03_merge_alignments.sh) script merges the (parsed) alignments into one large dataset, where one row contains the alignments from all tools as a numpy array. Datasets are merged in [`./scripts/merge_parsed_alignments.py`](./scripts/merge_parsed_alignments.py) 

Merging query alignments results in a dataset that contains a `read_id` column and an `alignment_<tool-name>` column for each tool. With reference-to-signal alignments, these columns are supplemented with the following columns:
- `ref_name_<tool-name>`: For each tool, the reference sequence name where a read mapped (parsed from the alignment files)
- `ref_start_<tool-name>`: For each tool, the start on the refernce sequence of a read
- `ref_name`: The reference sequence name of a read, as found in the original BAM file 
- `ref_start`: The start coordinate on the reference sequence of a read, as found in the original BAM file 
- `ref_len`: The alignment length of a read, as found in the original BAM file
- `ref_strand`: The strand of a read, as found in the original BAM file 


The merged datasets are written to PARQUET format and are placed in the [`./alignments_merged/`](./alignments_merged/) directory.

Additionally for each tool, the read IDs of all successfully aligned read are written to `<alignment-type>_<tool-name>_read_ids.txt` in [`./alignments_merged/`](./alignments_merged/). These will be later used to generate Upsetplots. 


## Compare alignments

The [`04_compare_alignments.sh`](./04_compare_alignments.sh) script calculates pairwise a normalized mean difference (NMD) for each read from the merged data. This is done in [`./scripts/calculate_diff_query.py`](./scripts/calculate_diff_query.py) and [`./scripts/calculate_diff_reference.py`](./scripts/calculate_diff_reference.py) for query- and reference-to-signal alignments, respectively. 

Here, the alignments of Fishnet and Remora are truncacted by 4 bases at the start and end to account for the slightly shorter alignments produced by f5c and Uncalled4. 

A comparison of two query-to-signal alignments fails if the alignment lengths differ from each other. For reference-to-signal alignments a comparison fails if:
- The size of one alignment is more than 5% shorter than the expected length
- The alignment start coordinate of one differs by more than 5% of the expected length

Failed comparisons are logged in `<alignment-type>_fails.parquet`. Successfully calculated NMD scores are written to `<alignment-type>_metrics.parquet`, both in [`./alignments_compared/`](./alignments_compared/). Additionally, small overviews of the number of successful and failed/skipped comparisons are written to `<alignment-type>_overview.tsv`.

The successful data has the following column:
- `read_id`: Read id
- `tool1`: First tool of the comparison
- `tool2`: Second tool of the comparison
- `nmd`: The NMD score for the comparison

The failed data has the following columns:
- `read_id`: Read id
- `tool1`: First tool of the comparison
- `tool2`: Second tool of the comparison
- `bad_alignment_by`: The tool from which the alignment didn't meet a given requirement
- `message`: The requirement that wasn't met

## Visualize

To visualize the calculated statistics, run the code in the [`visualize.ipynb`](./visualize.ipynb) jupyter notebook. Generated figures are collected in the [`./figures/`](./figures/) directory.
