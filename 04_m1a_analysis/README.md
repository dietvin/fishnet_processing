# Analyze m1A data

This module contains all code for analyzing the m1A sites in the COX1, COX2 and COX3 samples.

## Environment variables

The provided `.env` file contains the following variable:
- `THREADS`: The number of parallel threads to use (**24**)

## Create Alignments

To create the alignments for each sample, run the [`01_run_alignments.sh`](./01_run_alignments.sh) script. This calculates the reference-to-signal alignment using Fishnet.

The alignments for each sample are written to the [./alignments/](./alignments/) directory.

## Calculate base-wise statistics

Base-wise statistics are calculated for all samples in the [`02_run_stats.sh`](./02_run_stats.sh) script. Here Fishnet's `align` function is called for all alignment files, calculating the mean current intensity and dwell time for each base of each read. Bases are filtered to the 9-mer context centered on the m1A site of interest. Base-wise statistics are written to [./reformat_stats/](./reformat_stats/) and interpolated signals are written to [./reformat_interp/](./reformat_interp/) as `<condition>_<sample>_stats.parquet`.

## Processing and visualization

The [visualize.ipynb](./visualize.ipynb) notebook contains all code to set up the visualizations. It generates the main panel, the supplementary figure and all raw statistics in Excel format.

