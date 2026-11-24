#!/usr/bin/env bash
#SBATCH --job-name=mo-bgc
#SBATCH --partition=main
#SBATCH --qos=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=32G
#SBATCH --time=4-00:00:00
#SBATCH --requeue

set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 || ( $# -eq 3 && "$3" != --recover-fastq-http ) ]]; then
    echo "Usage: sbatch scripts/profile_reads.sbatch <experiment-root> <git-commit> [--recover-fastq-http]" >&2
    exit 2
fi
experiment=$1
revision=$2
cd "${SLURM_SUBMIT_DIR:?Submit from the repository root}"
if [[ "$(git rev-parse HEAD)" != "$revision" || -n "$(git status --porcelain)" ]]; then
    echo "Expected a clean repository at $revision" >&2
    exit 2
fi

export PATH="$experiment/env/bin:$PATH"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
# Fail before downloading if the tools needed for the final report are absent.
Rscript -e 'stopifnot(requireNamespace("ggplot2", quietly=TRUE))'
printf 'Job %s on %s, commit %s\n' "$SLURM_JOB_ID" "$(hostname)" "$revision"
if [[ ${3:-} == --recover-fastq-http ]]; then
    python3 scripts/recover_fastq.py --work-dir "$experiment/profiling" --http
fi
python3 scripts/05_profile_reads.py --jobs 8 --threads 2 \
    --work-dir "$experiment/profiling" --scratch-budget-gib 48 --min-free-gib 15
python3 scripts/06_summarize_profiles.py --work-dir "$experiment/profiling" \
    --output-dir "$experiment/results"
Rscript scripts/plot_prevalence.R "$experiment/results"
