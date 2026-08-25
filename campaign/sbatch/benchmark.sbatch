#!/bin/bash
# Reproducible performance probe, usable unchanged on CPU or GPU Slurm nodes.
# Partition, account and --gres belong to the cluster and are supplied to sbatch.
#
# Required: REPO, VENV, VPOP, CONFIG, OUTPUT
# Optional: MODE=gradient|metric|combine|sampler, REFERENCE, REPEATS, SAMPLER, CHAINS,
#           WARMUP, SAMPLES
#
# This writes benchmark JSON (and short sampler draws), never a campaign rung.
#SBATCH --job-name=pdac_benchmark
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=%x-%j.out

set -euo pipefail

REPO=${REPO:?set REPO to the pdac-paper checkout}
VENV=${VENV:?set VENV to the Python environment}
VPOP=${VPOP:?set VPOP to the vpop checkout}
CONFIG=${CONFIG:?set CONFIG to the diagnosed campaign YAML}
OUTPUT=${OUTPUT:?set OUTPUT to the benchmark result path}
MODE=${MODE:-gradient}

# Regenerable compiler state belongs on node-local storage, never $HOME/NFS.
: "${QSP_JAX_CACHE:=${TMPDIR:-/tmp}/jaxcache-${SLURM_JOB_ID:-$$}}"
export QSP_JAX_CACHE
export JAX_COMPILATION_CACHE_DIR="$QSP_JAX_CACHE"
mkdir -p "$QSP_JAX_CACHE" "$(dirname "$OUTPUT")"

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}

echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  mode $MODE"
echo "pdac-paper $(git -C "$REPO" rev-parse --short HEAD)"
echo "vpop       $(git -C "$VPOP" rev-parse --short HEAD)"

cd "$REPO"
if [ "$MODE" = gradient ]; then
    exec env PYTHONPATH="$REPO:$VPOP/src" "$VENV/bin/python" -u \
        -m campaign.benchmark gradient --config "$CONFIG" \
        --repeats "${REPEATS:-10}" --output "$OUTPUT"
fi
if [ "$MODE" = metric ]; then
    reference=()
    if [ -n "${REFERENCE:-}" ]; then
        reference=(--reference "$REFERENCE")
    fi
    exec env PYTHONPATH="$REPO:$VPOP/src" "$VENV/bin/python" -u \
        -m campaign.benchmark metric --config "$CONFIG" \
        "${reference[@]}" --output "$OUTPUT"
fi
if [ "$MODE" = combine ]; then
    exec env PYTHONPATH="$REPO:$VPOP/src" "$VENV/bin/python" -u \
        -m campaign.benchmark combine --config "$CONFIG" \
        --output "$OUTPUT"
fi
if [ "$MODE" = sampler ]; then
    : "${SAMPLER:?set SAMPLER to nuts or walnuts}"
    exec env PYTHONPATH="$REPO:$VPOP/src" "$VENV/bin/python" -u \
        -m campaign.benchmark sampler --config "$CONFIG" \
        --sampler "$SAMPLER" --chains "${CHAINS:-2}" \
        --warmup "${WARMUP:-50}" --samples "${SAMPLES:-50}" \
        --output "$OUTPUT"
fi
echo "MODE must be gradient, metric, combine or sampler, got $MODE" >&2
exit 2
