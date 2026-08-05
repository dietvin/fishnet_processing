#!/bin/bash
set -euo pipefail

BASEDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
JOBDIR="${BASEDIR}/jobs"
TMPOUTDIR="${BASEDIR}/tmp/out"
TMPRESULTDIR="${BASEDIR}/tmp/results"
STDOUTDIR="${BASEDIR}/stdout"
LOGDIR="${BASEDIR}/logs"
RESULTDIR="${BASEDIR}/results"

F5C_BIN="${BASEDIR}/../bin/f5c"
REMORA_BIN="${BASEDIR}/../bin/remora"
FISHNET_BIN="${BASEDIR}/../bin/fishnet"

# Input data paths
KMERTABLEFILE="${BASEDIR}/../01_data/dna_giab/levels.txt"
REFFILE="${BASEDIR}/../01_data/dna_giab/ref.fa"
SUBSETDIR="${BASEDIR}/../01_data/dna_giab/subsets"

# Load variables (slurm memory, cpus and email)
source "${BASEDIR}/.env"

# Saftety limits (can be overwritten in .env)
# Time limit for a run. Timeout will SIGTERM the run once hit.
ITER_TIMEOUT="${ITER_TIMEOUT:-48h}"

# Grace period after SIGTERM before SIGKILL (in case SIGTERM is ignored)
KILL_AFTER="${KILL_AFTER:-300}"

# Terminate a run if the output file exceed the max size.
MAX_OUTPUT_BYTES="${MAX_OUTPUT_BYTES-$((3000*1024*1024*1024))}" # 3TB

# How often the output file size is checked
SIZE_CHECK_INTERVAL="${SIZE_CHECK_INTERVAL:-120}" # 10min

# If true a timeout or file size limit will terminate the entire run.
# Otherwise only the current iteration fails and the next one starts.
STOP_ON_FAILURE="${STOP_ON_FAILURE:-true}"

JOB_TIME_LIMIT="${JOB_TIME_LIMIT:-7-00:00:00}"

function generate_job {
    local job_id="$1"
    local tool="$2"
    local bam_path="$3"
    local pod5_path="$4"
    local fastq_path="$5"
    local blow5_path="$6"
    local n_threads="$7"
    local alignment_type="$8"

    local job_file="${JOBDIR}/${job_id}.sh"

    local cmd=""
    case "$tool" in 
        remora)
            if [[ "$alignment_type" == "reference" ]]; then
                cmd="${MAMBA} run -n remora_env ${REMORA_BIN} --bam ${bam_path} --pod5 ${pod5_path} --kmer ${KMERTABLEFILE} --out ${TMPOUTDIR}/outfile.tsv --workers ${n_threads} --alignment_type reference"
            else
                cmd="${MAMBA} run -n remora_env ${REMORA_BIN} --bam ${bam_path} --pod5 ${pod5_path} --kmer ${KMERTABLEFILE} --out ${TMPOUTDIR}/outfile.tsv --workers ${n_threads}"
            fi
            ;;
        fishnet)
            if [[ "$alignment_type" == "reference" ]]; then
                cmd="${FISHNET_BIN} align --bam ${bam_path} --pod5 ${pod5_path} --out ${TMPOUTDIR}/outfile.parquet --threads ${n_threads} --alignment-type reference"
            else
                cmd="${FISHNET_BIN} align --bam ${bam_path} --pod5 ${pod5_path} --out ${TMPOUTDIR}/outfile.parquet --threads ${n_threads}"
            fi
            ;;
        uncalled4)
            if [[ "$alignment_type" == "reference" ]]; then
                cmd="${MAMBA} run -n uncalled4_env uncalled4 align --bam-in ${bam_path} --reads ${pod5_path} --bam-out ${TMPOUTDIR}/outfile.bam --processes ${n_threads} --flowcell FLO-PRO114M --kit SQK-LSK114 --ref ${REFFILE}"
            else
                cmd="${MAMBA} run -n uncalled4_env uncalled4 align --bam-in ${bam_path} --reads ${pod5_path} --bam-out ${TMPOUTDIR}/outfile.bam --processes ${n_threads} --flowcell FLO-PRO114M --kit SQK-LSK114 --self"
            fi
            ;;
        f5c)
            if [[ "$alignment_type" == "reference" ]]; then
                cmd="${F5C_BIN} eventalign -r ${fastq_path} -b ${bam_path} -g ${REFFILE} --slow5 ${blow5_path} -t ${n_threads} -x hpc-low > ${TMPOUTDIR}/outfile.tsv"
            else
                cmd="${F5C_BIN} resquiggle ${fastq_path} ${blow5_path} -t ${n_threads} -x hpc-low > ${TMPOUTDIR}/outfile.tsv"
            fi
            ;;
    esac

    cat > "$job_file" <<EOF
#!/bin/bash
#SBATCH --dependency=singleton
#SBATCH --job-name=FishnetBenchmark
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=${STDOUTDIR}/${job_id}.stdOut
#SBATCH --error=${STDOUTDIR}/${job_id}.stdErr
#SBATCH --cpus-per-task=${SLURM_CPU}
#SBATCH --mem=${SLURM_MEM}
#SBATCH --time=${JOB_TIME_LIMIT}
#SBATCH --nodelist=dgxstation
#SBATCH --gpus=1
#SBATCH --mail-type=BEGIN,END
#SBATCH --mail-user=${SLURM_EMAIL}

set -euo pipefail

TIMESTAMP=\$(date +"%Y%m%d_%H%M%S")
LOGFILE="${LOGDIR}/${job_id}_\${TIMESTAMP}.log"

log() {
    echo "[\$(date '+%Y-%m-%d %H:%M:%S')] \$*" | tee -a "\$LOGFILE"
}

log "=== Starting Benchmark: ${job_id} ==="
log "Command: ${cmd}"
log "Per-iteration timeout: ${ITER_TIMEOUT} (kill-after ${KILL_AFTER}s), output size cap: ${MAX_OUTPUT_BYTES} bytes"

# Clean workspace 
rm -f "${TMPOUTDIR:?}"/* "${TMPRESULTDIR:?}"/*

RESULTS_AGG="${RESULTDIR}/${job_id}_\${TIMESTAMP}.tsv"
echo -e "run_id\\ttimestamp\\titeration\\twall_time\\tuser_time\\tsys_time\\tmax_rss\\tcpu_pct\\toutput_size_bytes\\texit_code\\tstatus" > "\$RESULTS_AGG"

for i in {0..3}; do
    log "Starting iteration \${i}"

    rm -f "${TMPOUTDIR:?}"/*
    RESULTS="${TMPRESULTDIR}/results\${i}.txt"
    ABORT_FLAG="${TMPRESULTDIR}/.abort_reason_\${i}"
    rm -f "\$ABORT_FLAG"

    set +e

    setsid /usr/bin/time --verbose --output="\$RESULTS" \\
        timeout --kill-after="$KILL_AFTER" "$ITER_TIMEOUT" bash -c "$cmd" &
    CMD_PID=\$!

    # Watchdog to abort early if the output file size exceeds the MAX_OUTPUT_BYTES limit
    (
        while kill -0 "\$CMD_PID" 2>/dev/null; do
            sleep "${SIZE_CHECK_INTERVAL}"
            size_bytes=\$(du -sb "${TMPOUTDIR}" 2>/dev/null | cut -f1)
            if [[ -n "\${size_bytes:-}" && "\$size_bytes" -gt "${MAX_OUTPUT_BYTES}" ]]; then
                echo "DISK_LIMIT_EXCEEDED" > "\$ABORT_FLAG"
                kill -TERM -- -"\$CMD_PID" 2>/dev/null || true
                sleep 10
                kill -KILL -- -"\$CMD_PID" 2>/dev/null || true
                break
            fi
        done
    ) &
    WATCHDOG_PID=\$!

    wait "\$CMD_PID"
    EXIT_CODE=\$?

    kill "\$WATCHDOG_PID" 2>/dev/null || true
    wait "\$WATCHDOG_PID" 2>/dev/null || true

    set -e

    # Determine why the iteration ended
    if [[ -f "\$ABORT_FLAG" ]]; then
        status=\$(cat "\$ABORT_FLAG")
        rm -f "\$ABORT_FLAG"
    elif [[ "\$EXIT_CODE" -eq 124 ]]; then
        status="TIMEOUT"
    elif [[ "\$EXIT_CODE" -eq 0 ]]; then
        status="OK"
    else
        status="ERROR_\${EXIT_CODE}"
    fi

    # Size of the output file (regardless of success/failure)
    out_size_bytes=\$(du -sb "$TMPOUTDIR" 2>/dev/null | cut -f1)
    [[ -z "\${out_size_bytes:-}" ]] && out_size_bytes="NA"

    wall_time_sec="NA"; user_time="NA"; sys_time="NA"; max_rss="NA"; pct_cpu="NA"

    if [[ -f "\$RESULTS" ]]; then
        wall_time=\$(grep "Elapsed (wall clock) time" "\$RESULTS" | awk -F ": " '{print \$2}')
        if [[ -n "\${wall_time:-}" ]]; then
            wall_time_sec=\$(awk -F ":" '{
                if (NF==3) {print (\$1*3600)+(\$2*60)+\$3}
                else if (NF==2) {print (\$1*60)+\$2}
                else {print \$1}
            }' <<< "\$wall_time")
        fi

        val=\$(grep "User time (seconds)" "\$RESULTS" | awk -F': ' '{print \$2}'); [[ -n "\${val:-}" ]] && user_time="\$val"
        val=\$(grep "System time (seconds)" "\$RESULTS" | awk -F': ' '{print \$2}'); [[ -n "\${val:-}" ]] && sys_time="\$val"
        val=\$(grep "Maximum resident set size" "\$RESULTS" | awk -F': ' '{print \$2}'); [[ -n "\${val:-}" ]] && max_rss="\$val"
        val=\$(grep "Percent of CPU this job got" "\$RESULTS" | awk -F': ' '{print \$2}'); [[ -n "\${val:-}" ]] && pct_cpu="\$val"
    fi

    log "Iteration \${i} finished: exit_code=\${EXIT_CODE} status=\${status} wall_time=\${wall_time_sec}s output_size=\${out_size_bytes} bytes"
    echo -e "${job_id}\\t\${TIMESTAMP}\\t\${i}\\t\${wall_time_sec}\\t\${user_time}\\t\${sys_time}\\t\${max_rss}\\t\${pct_cpu}\\t\${out_size_bytes}\\t\${EXIT_CODE}\\t\${status}" >> "\$RESULTS_AGG"

    rm -f "${TMPOUTDIR:?}"/*

    if [[ "$STOP_ON_FAILURE" == "true" && ( "\$status" == "TIMEOUT" || "\$status" == "DISK_LIMIT_EXCEEDED" || "\$status" == ERROR* ) ]]; then
        log "Iteration \${i} hit \${status}. Skipping remaining iterations for ${job_id} (STOP_ON_FAILURE=true)"
        break
    fi
done

log "Cleaning temp directories"
rm -f "${TMPOUTDIR:?}"/* "${TMPRESULTDIR:?}"/*

log "Finished benchmarking"
EOF

    chmod +x "$job_file"
    echo "Generated: ${job_file}"
}


for tool in fishnet remora f5c uncalled4; do
    for alignment_type in reference query; do
        for n_threads in 16 24; do

            job_id="mixed_fullset_${alignment_type}_${n_threads}_${tool}"
            fullset_dir="${BASEDIR}/../01_data/dna_giab"
            bam_path="${fullset_dir}/giab.bam"
            pod5_path="${fullset_dir}/pod5"
            fastq_path="${fullset_dir}/giab.fastq"
            blow5_path="${fullset_dir}/giab.blow5"

            generate_job \
                "$job_id" \
                "$tool" \
                "$bam_path" \
                "$pod5_path" \
                "$fastq_path" \
                "$blow5_path" \
                "$n_threads" \
                "$alignment_type"

            for read_len in short medium long mixed; do
                for n_reads in 100 1000 10000 100000; do

                    job_id="${read_len}_${n_reads}_${alignment_type}_${n_threads}_${tool}"

                    subset_dir="${SUBSETDIR}/${read_len}_${n_reads}"
                    bam_path="${subset_dir}/subset.bam"
                    pod5_path="${subset_dir}/subset.pod5"
                    fastq_path="${subset_dir}/subset.fastq"
                    blow5_path="${subset_dir}/subset.blow5"

                    generate_job \
                        "$job_id" \
                        "$tool" \
                        "$bam_path" \
                        "$pod5_path" \
                        "$fastq_path" \
                        "$blow5_path" \
                        "$n_threads" \
                        "$alignment_type"
                done
            done
        done
    done
done

echo ""
echo "Job scripts generated in: $JOBDIR"
echo ""