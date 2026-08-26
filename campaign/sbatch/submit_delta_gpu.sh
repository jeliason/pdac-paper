#!/bin/bash
# Submit the target-dependent rebuild, shared metric, independent GPU chains,
# and lightweight combine on NCSA Delta.
#
# Required paths name exact checkouts and the environment that carries CUDA JAX:
#
#   REPO=/projects/<project>/<user>/qsp-projects/pdac-paper \
#   VENV=/projects/<project>/<user>/qsp-projects/.venv \
#   VPOP=/projects/<project>/<user>/qsp-projects/vpop \
#   CONFIG=$REPO/campaign/exploratory-diagnosed.yaml \
#   CHAINS=2 campaign/sbatch/submit_delta_gpu.sh
#
# The paper's computation rule is one chain per device: a chain already carries
# the full simulated-patient cloud, so vectorizing chains on one GPU multiplies
# that memory. The metric is a one-time packed Jacobian and stays on CPU.

set -euo pipefail

REPO=${REPO:?set REPO to the pdac-paper checkout}
VENV=${VENV:?set VENV to the CUDA-JAX Python environment}
VPOP=${VPOP:?set VPOP to the vpop checkout}
CONFIG=${CONFIG:-$REPO/campaign/exploratory-diagnosed.yaml}
CHAINS=${CHAINS:-2}

CPU_ACCOUNT=${CPU_ACCOUNT:-bgre-delta-cpu}
GPU_ACCOUNT=${GPU_ACCOUNT:-bgre-delta-gpu}
# Regular partitions are the operational default.  The preempt QOS left both
# the metric and an otherwise runnable two-chain array eligible but unplaced;
# callers can still opt into a preempt partition explicitly when desired.
CPU_PARTITION=${CPU_PARTITION:-cpu}
GPU_PARTITION=${GPU_PARTITION:-gpuA100x4}

if (( CHAINS < 1 )); then
    echo "CHAINS must be positive, got $CHAINS" >&2
    exit 2
fi

cd "$REPO"

basis=$(sbatch --parsable \
    -A "$CPU_ACCOUNT" -p "$CPU_PARTITION" \
    --time=02:00:00 --mem=32G --cpus-per-task=16 \
    --export="ALL,JAX_PLATFORMS=cpu,STAGE=basis,REPO=$REPO,VENV=$VENV,VPOP=$VPOP,CONFIG=$CONFIG" \
    campaign/sbatch/climb.sbatch)

metric=$(sbatch --parsable --dependency="afterok:$basis" \
    -A "$CPU_ACCOUNT" -p "$CPU_PARTITION" \
    --time=00:30:00 --mem=32G --cpus-per-task=8 \
    --export="ALL,JAX_PLATFORMS=cpu,REPO=$REPO,VENV=$VENV,VPOP=$VPOP,CONFIG=$CONFIG" \
    campaign/sbatch/fit_metric.sbatch)

last_chain=$((CHAINS - 1))
chains=$(sbatch --parsable --dependency="afterok:$metric" \
    -A "$GPU_ACCOUNT" -p "$GPU_PARTITION" \
    --array="0-$last_chain" --gpus-per-node=1 \
    --time=04:00:00 --mem=64G --cpus-per-task=8 \
    --export="ALL,JAX_PLATFORMS=cuda,REPO=$REPO,VENV=$VENV,VPOP=$VPOP,CONFIG=$CONFIG" \
    campaign/sbatch/fit_chains.sbatch)

combine=$(sbatch --parsable --dependency="afterok:$chains" \
    -A "$CPU_ACCOUNT" -p "$CPU_PARTITION" \
    --time=00:30:00 --mem=16G --cpus-per-task=4 \
    --export="ALL,JAX_PLATFORMS=cpu,STAGE=fit,REPO=$REPO,VENV=$VENV,VPOP=$VPOP,CONFIG=$CONFIG" \
    campaign/sbatch/climb.sbatch)

echo "basis=$basis"
echo "metric=$metric"
echo "gpu_chains=$chains (array 0-$last_chain, one A100 per task)"
echo "combine=$combine"
