#!/bin/bash
# submit_ephys.sh � freezes a timestamped copy of the config, then submits
# the array job with CONFIG_OVERRIDE pointing at that frozen copy.
#
# Use this instead of calling `sbatch slurm_ephys_array_MH065_named_logs.sh`
# directly. This guarantees the entire array job (running + queued tasks)
# uses one consistent config, and that editing the "live" config afterward
# never affects this submission, no matter what's still queued.
#
# Usage:
#   ./submit_ephys.sh
#   ./submit_ephys.sh --array=5-40%15   # override the array range if needed
#   INPUT_FILE=/home/bisi/code/ephys_preprocessing/config/inputs_x.txt ./submit_ephys.sh --array=2-9%8

set -euo pipefail

CONFIG_DIR="/home/bisi/code/ephys_preprocessing/config"
SOURCE_CONFIG="${SOURCE_CONFIG:-${CONFIG_DIR}/preprocess_config_si_hpc_array_axel_full_work.yaml}"
# Optional inputs file (rows: <session path> [probe ids]); default = the one set in the SLURM script
INPUT_FILE="${INPUT_FILE:-}"
SLURM_SCRIPT="/home/bisi/code/ephys_preprocessing/singularity/slurm_ephys_array_kuma_work_log_frozenconfig.sh"

if [ ! -f "${SOURCE_CONFIG}" ]; then
    echo "ERROR: source config not found: ${SOURCE_CONFIG}"
    exit 1
fi

if [ ! -f "${SLURM_SCRIPT}" ]; then
    echo "ERROR: SLURM script not found: ${SLURM_SCRIPT}"
    exit 1
fi

TIMESTAMP=$(date +%Y%m%d_%H%M%S)
FROZEN_CONFIG="${CONFIG_DIR}/config_snapshots/preprocess_config_axel_${TIMESTAMP}.yaml"

cp "${SOURCE_CONFIG}" "${FROZEN_CONFIG}"
echo "Frozen config snapshot: ${FROZEN_CONFIG}"

EXPORTS="ALL,CONFIG_OVERRIDE=${FROZEN_CONFIG}"
if [ -n "${INPUT_FILE}" ]; then
    FROZEN_INPUT="${CONFIG_DIR}/config_snapshots/inputs_${TIMESTAMP}.txt"
    cp "${INPUT_FILE}" "${FROZEN_INPUT}"
    echo "Frozen inputs snapshot: ${FROZEN_INPUT}"
    EXPORTS="${EXPORTS},INPUT_OVERRIDE=${FROZEN_INPUT}"
fi

# Any extra args passed to this wrapper (e.g. --array=...) are forwarded to sbatch
sbatch --export="${EXPORTS}" "$@" "${SLURM_SCRIPT}"

echo ""
echo "Submitted using frozen config: ${FROZEN_CONFIG}"
echo "The live config (${SOURCE_CONFIG}) can now be edited safely �"
echo "this submission will not be affected."
