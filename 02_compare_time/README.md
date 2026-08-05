# Processing speed benchmark

This module contains all code for benchmarking the processing time and memory usage of `Fishnet`, `Remora`, `f5c` and `Uncalled4`.

## Environment variables

For execution, the following variables must be set in the `.env` file:
- `SLURM_MEM`: The memory allocated to the slurm jobs (64G)
- `SLURM_CPU`: The number of CPU cores allocated to the slurm jobs (32)
- `SLURM_EMAIL`: The email address slurm notification get sent to
- `MAMBA`: Path to the mamba binary

## Generating jobs

To keep the benchmark modular, each benchmark run is contained in an individual bash script. To generate these scripts, run the [`01_generate_jobs.sh`](./01_generate_jobs.sh) script. This generates one script for each job that can later be submitted (see next section). The job scripts are written to [./jobs](./jobs/)

The following processing parameters are varied between jobs:
- Tools: fishnet | remora | f5c | uncalled4
- Alignment type: query-to-signal | reference-to-signal
- Number of threads: 16 | 24

All processing parameter combinations are tested on the full data, as well as specific subsets. The subsets differ in both number of reads and read lengths:
- Number of reads: 100 | 1000 | 10000 | 100000
- Read length: short (<7615b) | medium (>=7615b & <22306b) | long (>=22306b) | mixed length

Accordingly there are **273** individual jobs.

The job script names follow the following convention according to the specified combinations:
```
<tool-name>_<read-length>_<number-of-reads>_<alignment-type>_<number-of-threads>.sh
```

## Job details

Each job runs a given command four times. During each run, the processing time and peak RAM usage is measured using `/bin/usr/time`. An interation / a job (default) is cancelled if one of the following occurs:
- An iteration runs longer than 48h
- The output file size exceeds 3TB

Afterwards the results are parsed from the output to a results TSV file in [`./results/`](./results/). A results dataset has the following columns:
1. `run_id`: Run identifyer in the format `[read-len]_[num-reads]_[aligment-type]_[num-threads]_[tool]`
2. `timestamp`: The start time of the job
3. `wall_time`: Wall time in seconds
4. `user_time`: User time
5. `sys_time`: System time
6. `max_rss`: Peak RAM usage in KB
7. `cpu_pct`: CPU usage
8. `output_size_bytes`: The final size of the output file
9. `exit_code`: Exit code of the run
10. `status`: OK if it finished successfully, TIMEOUT if the 48 hours were exceeded, DISK_LIMIT_EXCEEDED if the output file size limit was exceeded, ERROR if another error occured

When jobs are running general info is logged to the job type specific log file in [`./logs/`](./logs/). Additionally, STDOUT and STDERR are redirected to files in [`./stdout/`](./stdout/). Temporary output files and run-wise results are stored in [`./tmp/`](./tmp/), all of which are cleaned once a job finishes.

## Submitting jobs

To start benchmark runs, execute the [`02_run_jobs.sh`](./02_run_jobs.sh) script. This submits the slurm jobs. Jobs are executed sequentially as to not flood the given node with hundreds of jobs. This has the added benefit that the slurm jobs are unlikely to time out.

Upon execution, the following options are given:
1. Submit all jobs: All 312 are submitted at the same time 
2. Submit a specific subset of jobs: Here a pattern can be provided that uses the wildcard character to filter for specific options. The pattern should match the convention stated above. For example, to submit all reference alignments runs for Fishnet, use: 
```
fishnet_*_reference_*
``` 

Afterwards given jobs are added to the queue for sequential execution (Note that this will take a while depending on the parameter combination).

The results of each benchmarking run are written to the [./results/](./results/) directory in JSON format. The naming convention follows the input file with the added timestamp that corresponds to the starting time of the job.

## Visualization

Visualization functions are provided in the [`visualize.ipynb`](./visualize.ipynb) jupyter notebook. Figures are generated and written to the [./figures/](./figures/) directory.