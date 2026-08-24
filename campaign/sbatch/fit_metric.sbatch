#!/bin/bash
# Build the deterministic dense Laplace metric once, before split chains.
#
#   REPO=... VENV=... VPOP=... CONFIG=... sbatch fit_metric.sbatch
#
# The matrix is only 44x44 in the reduced PDAC fit.  The cost is differentiating
# the 2000-patient row map; it is identical for every chain and therefore belongs
# in one prerequisite job, not once per array task.
#SBATCH --job-name=vpop_metric
#SBATCH --partition=shared
#SBATCH --account=apopel1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=%x-%j.out

set -euo pipefail

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=true \
intra_op_parallelism_threads=${SLURM_CPUS_PER_TASK:-8}"

REPO=${REPO:?set REPO to the pdac-paper checkout}
VENV=${VENV:?set VENV to the Python environment}
VPOP=${VPOP:?set VPOP to the vpop checkout}
CONFIG=${CONFIG:-$REPO/campaign/campaign.yaml}

# Compiler state is regenerable and caused NFS failures when it landed in home.
: "${QSP_JAX_CACHE:=${TMPDIR:-/tmp}/jaxcache-${SLURM_JOB_ID:-$$}}"
export QSP_JAX_CACHE
export JAX_COMPILATION_CACHE_DIR="$QSP_JAX_CACHE"
mkdir -p "$QSP_JAX_CACHE"

echo "host $(hostname)  cpus ${SLURM_CPUS_PER_TASK:-?}"
echo "pdac-paper $(git -C "$REPO" rev-parse --short HEAD) $(git -C "$REPO" rev-parse --abbrev-ref HEAD)"
echo "vpop       $(git -C "$VPOP" rev-parse --short HEAD) $(git -C "$VPOP" rev-parse --abbrev-ref HEAD)"

cd "$REPO"
time env PYTHONPATH="$REPO:$VPOP/src" "$VENV/bin/python" -u \
    -m campaign.stages.fit --config "$CONFIG" --metric
