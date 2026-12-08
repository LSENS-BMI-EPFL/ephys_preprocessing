#!/bin/bash
#SBATCH --job-name=ephys-array
#SBATCH --array=1-3%3  # skip first as it is a comment in the .txt file
#SBATCH --output=logs/ephys_%A_%a.out
#SBATCH --error=logs/ephys_%A_%a.err
#SBATCH --time=1-00:00:00 #was 16h
#SBATCH --partition=h100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G #was 48
#SBATCH --mail-user=axel.bisi@epfl.ch
#SBATCH --mail-type=END
# ============================================================================
# SLURM job array � unified ephys pipeline per session
# Each task reads one line from inputs_axel.txt and runs preprocess_si.py
#
# NOTE on logging: #SBATCH --output/--error are fixed at submission time and
# can only use SLURM's own placeholders (%A, %a, %j, ...) � they cannot
# reference the mouse/session parsed from the input file at runtime. So the
# directives above act as a fallback (catches anything printed before the
# input line is parsed, e.g. comment/blank lines). Once MOUSE and
# SESSION_NAME are known, we redirect all further output into files named
# after them via `exec`.
# ============================================================================
export EPHYS_LOG_DIR=/home/bisi/logs
export CUDA_VISIBLE_DEVICES=0
# Prevent KMeans/MKL deadlocks during Kilosort4 drift correction
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

SIF_IMAGE="ephys-pipeline_latest.sif"
CONFIG_DIR="/home/bisi/code/ephys_preprocessing/config"
CONFIG_FILE="${CONFIG_OVERRIDE:-${CONFIG_DIR}/preprocess_config_si_hpc_array_axel_full_work.yaml}"
#CONFIG_BASENAME=$(basename "${CONFIG_FILE}")
CONFIG_RELPATH="${CONFIG_FILE#${CONFIG_DIR}/}"
#LOG_DIR="/home/bisi/logs"
LOG_DIR="/home/bisi/code/ephys_preprocessing/singularity/logs"
INPUT_FILE="${INPUT_OVERRIDE:-${CONFIG_DIR}/inputs_axel_MH064_expert.txt}"
CODE_DIR="/home/bisi/code/ephys_preprocessing"
BIND_DATA="/work/lsens/bisi/data:/work/lsens/bisi/data"
BIND_MICE="/home/bisi/mice_info:/home/bisi/mice_info:ro"
BIND_CONFIG="${CONFIG_DIR}:/mnt/config:ro"
BIND_LOGS="${LOG_DIR}:/opt/ephys/log"
BIND_CODE="${CODE_DIR}/ephys_preprocessing:/opt/ephys/ephys_preprocessing,${CODE_DIR}/scripts:/opt/ephys/scripts"
BIND_BOMBCELL="${CODE_DIR}/patches/quality_metrics_patched.py:/usr/local/lib/python3.11/dist-packages/bombcell/quality_metrics.py:ro"

mkdir -p "${LOG_DIR}"

# Read and sanitise the row for this array task: <session path> [comma-separated probe ids]
ROW=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${INPUT_FILE}" \
          | tr -d '\n\r' \
          | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')

if [ -z "$ROW" ] || [[ "$ROW" =~ ^[[:space:]]*# ]]; then
    echo "No valid session for array task ${SLURM_ARRAY_TASK_ID}"
    echo "Line content: '${ROW}'"
    exit 0
fi

SESSION=$(echo "$ROW" | awk '{print $1}' | sed 's:/*$::')
# Optional probe selection (e.g. "0,2,3"), read by ephys_utils.probe_selected; empty = all probes
export EPHYS_PROBES=$(echo "$ROW" | awk '{print $2}')

# Expected row format: .../<mouse>/<session_name>/Ephys
# (row is an absolute path, e.g. /work/lsens/bisi/data/MH065/MH065_20260117_105034/Ephys)
SESSION_NAME=$(basename "$(dirname "$SESSION")")
MOUSE=$(basename "$(dirname "$(dirname "$SESSION")")")

# Fallback in case parsing yields empty fields (unexpected row format)
if [ -z "$MOUSE" ]; then MOUSE="unknownmouse"; fi
if [ -z "$SESSION_NAME" ]; then SESSION_NAME="unknownsession"; fi

# Redirect all further stdout/stderr to mouse+session-named log files
PROBE_TAG=${EPHYS_PROBES:+_imec${EPHYS_PROBES//,/-}}
OUT_FILE="${LOG_DIR}/ephys_${SESSION_NAME}${PROBE_TAG}_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.out"
ERR_FILE="${LOG_DIR}/ephys_${SESSION_NAME}${PROBE_TAG}_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.err"
exec > "${OUT_FILE}" 2> "${ERR_FILE}"

echo "=================================="
echo "Array Job ID : ${SLURM_ARRAY_JOB_ID}"
echo "Array Task ID: ${SLURM_ARRAY_TASK_ID}"
echo "Job ID       : ${SLURM_JOB_ID}"
echo "Node         : ${SLURM_NODELIST}"
echo "CPUs         : ${SLURM_CPUS_PER_TASK}"
echo "Mouse        : ${MOUSE}"
echo "Session      : ${SESSION_NAME}"
echo "Full row     : ${ROW}"
echo "Probes       : ${EPHYS_PROBES:-all}"
echo "Inputs file  : ${INPUT_FILE}"
echo "Config used  : ${CONFIG_FILE}"
echo "Start Time   : $(date)"
echo "=================================="

singularity exec \
    --nv \
    --bind ${BIND_DATA} \
    --bind ${BIND_MICE} \
    --bind ${BIND_CONFIG} \
    --bind ${BIND_LOGS} \
    --bind ${BIND_CODE} \
    --bind ${BIND_BOMBCELL} \
    ${SIF_IMAGE} \
    python3.11 -c "
import sys
sys.path.insert(0, '/opt/ephys')
from pathlib import Path
from scripts.preprocess_si import main
import yaml
#config_path = Path('/mnt/config/${CONFIG_BASENAME}')
config_path = Path('/mnt/config/${CONFIG_RELPATH}')
session = Path('''${SESSION}''')
if not session.is_absolute():
    with open(config_path) as f:
        cfg = yaml.safe_load(f)
    session = Path(cfg['raw_data_path']) / session
print(f'Processing: {session}')
main(session, config_path)
"
EXIT_STATUS=$?

echo "=================================="
echo "End Time   : $(date)"
echo "Exit Status: ${EXIT_STATUS}"
echo "=================================="

exit ${EXIT_STATUS}
