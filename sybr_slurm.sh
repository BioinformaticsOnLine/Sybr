#!/bin/bash -l
#SBATCH --job-name=sybr
#SBATCH --output=sybr_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=24:00:00
##SBATCH --partition=compute        # uncomment and set your cluster's partition

# Run a SYBR project as a SLURM batch job.
#
#   sbatch sybr_slurm.sh <project-dir> [sybr run options]
#   e.g. sbatch sybr_slurm.sh $HOME/sybr_demo -w 30000,60000,90000 -p 3000
#
# The project must be on a filesystem the compute node can see (e.g. your
# home directory) and be created with `sybr init`. -j is set from
# --cpus-per-task above.

set -euo pipefail

PROJECT="${1:?usage: sbatch sybr_slurm.sh <project-dir> [sybr run options]}"
shift

# Make Apptainer/Singularity available on the compute node. Many clusters
# provide it as a module; adjust the name to what `module avail` shows, or
# point SYBR_RUNTIME at the binary. If the compute nodes have none at all,
# run `./install.sh --user-apptainer` once on the login node - it installs
# Apptainer into your (shared) home, where `sybr` finds it automatically.
if command -v module >/dev/null 2>&1; then
    module load apptainer 2>/dev/null || module load singularity 2>/dev/null || true
fi
# export SYBR_RUNTIME=/usr/local/bin/apptainer

# The sybr command (installed by install.sh). Set SYBR=/path/to/sybr-v1.0.0/sybr
# when submitting if it isn't on the job's PATH.
SYBR="${SYBR:-$(command -v sybr || echo "$HOME/.local/bin/sybr")}"

echo "host: $(hostname)  cpus: ${SLURM_CPUS_PER_TASK:-?}  project: $PROJECT"
echo "start: $(date)"
"$SYBR" run --project "$PROJECT" -j "${SLURM_CPUS_PER_TASK:-8}" "$@"
echo "end: $(date)"
