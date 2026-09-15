#!/bin/bash
# Source your local .env before sbatch; account/partition come from SBATCH_* settings.
# Run a preparation stage on a compute node.
# STAGE=pool REPO=... VENV=... BAYES_VPOP_ROOT=... sbatch campaign/sbatch/climb.sbatch
#SBATCH --job-name=pdac_prepare
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=%x-%j.out

set -euo pipefail
if [[ -n "${QSP_MODULES:-}" ]]; then
    read -r -a modules <<< "$QSP_MODULES"
    module load "${modules[@]}"
fi
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}

STAGE=${STAGE:?set STAGE to prior, corpus, pool, simulate, or reduce}
REPO=${REPO:-${SLURM_SUBMIT_DIR:-$PWD}}
VENV=${VENV:-$REPO/.venv}
BAYES_VPOP_ROOT=${BAYES_VPOP_ROOT:-$(dirname "$REPO")/bayes-vpop}
CONFIG=${CONFIG:-$REPO/campaign/campaign.yaml}

echo "pdac-paper $(git -C "$REPO" rev-parse --short HEAD)"
echo "bayes-vpop $(git -C "$BAYES_VPOP_ROOT" rev-parse --short HEAD)"
cd "$REPO"
PYTHONPATH="$REPO:$BAYES_VPOP_ROOT/src" "$VENV/bin/python" -u -m campaign.run \
    "$STAGE" --config "$CONFIG" "$@"
