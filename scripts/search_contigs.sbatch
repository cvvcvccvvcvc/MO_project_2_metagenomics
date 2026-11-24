#!/usr/bin/env bash
#SBATCH --job-name=mo-contigs
#SBATCH --partition=main
#SBATCH --qos=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=4-00:00:00
#SBATCH --requeue

set -euo pipefail

if [[ $# -lt 2 ]]; then
    echo "Usage: sbatch scripts/search_contigs.sbatch <experiment-root> <git-commit> [run.py options]" >&2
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
printf 'Job %s on %s, commit %s\n' "$SLURM_JOB_ID" "$(hostname)" "$revision"
python3 scripts/run.py --from-stage 7 --work-dir "$experiment/assembly-work" \
    --output-dir "$experiment/assembly-results" --threads "${SLURM_CPUS_PER_TASK:-1}" \
    --min-free-gib 15 "$@"
