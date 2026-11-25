#!/usr/bin/env bash
#SBATCH --job-name=mo-hmm
#SBATCH --partition=main
#SBATCH --qos=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=32G
#SBATCH --time=4-00:00:00
#SBATCH --requeue

set -euo pipefail

if [[ $# -lt 2 ]]; then
    echo "Usage: sbatch scripts/search_hmm.sbatch <experiment-root> <git-commit> [run.py options]" >&2
    exit 2
fi
experiment=$1
revision=$2
shift 2
cd "${SLURM_SUBMIT_DIR:?Submit from the repository root}"
if [[ "$(git rev-parse HEAD)" != "$revision" || -n "$(git status --porcelain)" ]]; then
    echo "Expected a clean repository at $revision" >&2
    exit 2
fi

export PATH="$experiment/env/bin:$PATH"
cpus=${SLURM_CPUS_PER_TASK:-1}
jobs=$((cpus / 4))
if (( jobs < 1 )); then jobs=1; fi
if (( jobs > 8 )); then jobs=8; fi
threads=$((cpus / jobs - 1))
if (( threads < 1 )); then threads=1; fi
printf 'Job %s on %s, commit %s\n' "$SLURM_JOB_ID" "$(hostname)" "$revision"
python3 scripts/run.py --from-stage 8 --work-dir "$experiment/work" \
    --output-dir "$experiment/results" --jobs "$jobs" --threads "$threads" --min-free-gib 15 "$@"
