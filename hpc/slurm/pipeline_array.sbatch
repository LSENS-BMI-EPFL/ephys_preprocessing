#!/bin/bash
# =============================================================================
# One SLURM array task = one row of the inputs file = one session (optionally some probes).
# Submit through hpc/submit.sh, which freezes the config + inputs and sets every variable below.
#
# Row format: <session Ephys folder, absolute or relative to EPHYS_DATA_ROOT> [comma-separated probe ids]
# Comment and blank lines are removed by submit.sh, so array index i = data row i.
# =============================================================================
#SBATCH --job-name=ephys
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err

set -uo pipefail

: "${EPHYS_RUN_DIR:?set by hpc/submit.sh}"
: "${EPHYS_SIF:?}" "${EPHYS_DATA_ROOT:?}" "${EPHYS_OUTPUT_ROOT:?}" "${EPHYS_MICE_INFO:?}"

CONFIG="${EPHYS_RUN_DIR}/config/${EPHYS_CONFIG_NAME}"
INPUTS="${EPHYS_RUN_DIR}/inputs.txt"
LOG_DIR="${EPHYS_RUN_DIR}/logs"
mkdir -p "${LOG_DIR}"

ROW=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${INPUTS}" | tr -d '\r' | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')
if [ -z "${ROW}" ]; then
    echo "No row ${SLURM_ARRAY_TASK_ID} in ${INPUTS}"; exit 0
fi
SESSION=$(echo "${ROW}" | awk '{print $1}' | sed 's:/*$::')
PROBES=$(echo "${ROW}" | awk '{print $2}')
SESSION_NAME=$(basename "$(dirname "${SESSION}")")
TAG="${SESSION_NAME}${PROBES:+_imec${PROBES//,/-}}"

# Named per-session logs from here on (the #SBATCH logs only catch what happens before this line)
exec > "${LOG_DIR}/${TAG}_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.out" \
    2> "${LOG_DIR}/${TAG}_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.err"

echo "== ${TAG} | job ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} | node ${SLURMD_NODENAME:-?} | $(date)"
echo "   row     : ${ROW}"
echo "   config  : ${CONFIG}"
echo "   image   : ${EPHYS_SIF}"
echo "   steps   : ${EPHYS_STEP_ARGS:-as in config}"

# Prevent KMeans/MKL deadlocks during Kilosort 4 clustering
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

# Job-local scratch, also used as HOME inside the container: Bombcell's joblib cache (~/.bombcell)
# then starts empty. A large shared cache on GPFS stalled imports for 20-45 min (2026-11).
JOB_TMP=$(mktemp -d "${TMPDIR:-/tmp}/ephys_${SLURM_JOB_ID}_XXXX")
trap 'rm -rf "${JOB_TMP}"' EXIT

BINDS=(
    --bind "${EPHYS_DATA_ROOT}"
    --bind "${EPHYS_MICE_INFO}:${EPHYS_MICE_INFO}:ro"
    --bind "${EPHYS_RUN_DIR}"
)
[ "${EPHYS_OUTPUT_ROOT}" != "${EPHYS_DATA_ROOT}" ] && BINDS+=(--bind "${EPHYS_OUTPUT_ROOT}")
# Run this checkout's code instead of the copy inside the image (no rebuild for code changes)
if [ "${EPHYS_BIND_CODE:-1}" = "1" ]; then
    BINDS+=(--bind "${EPHYS_REPO}/ephys_preprocessing:/opt/ephys/ephys_preprocessing")
fi

# Extra binds, space-separated src:dst[:ro] (e.g. to run an older image: its Bombcell patch, an iblapps clone)
for b in ${EPHYS_EXTRA_BINDS:-}; do BINDS+=(--bind "$b"); done

GPU_FLAG=""
[ -n "${EPHYS_GPU:-}" ] && GPU_FLAG="--nv"

# Environment for the container (--cleanenv: nothing else leaks in). A file, because --env splits on commas.
ENV_FILE="${JOB_TMP}/env"
cat > "${ENV_FILE}" <<EOF
EPHYS_DATA_ROOT="${EPHYS_DATA_ROOT}"
EPHYS_OUTPUT_ROOT="${EPHYS_OUTPUT_ROOT}"
EPHYS_MICE_INFO="${EPHYS_MICE_INFO}"
EPHYS_PROBES="${PROBES}"
EPHYS_IMAGE_DIGEST="${EPHYS_IMAGE_DIGEST:-}"
SLURM_CPUS_PER_TASK="${SLURM_CPUS_PER_TASK:-8}"
SLURM_JOB_ID="${SLURM_JOB_ID}"
CUDA_VISIBLE_DEVICES="${CUDA_VISIBLE_DEVICES:-0}"
OMP_NUM_THREADS=1
MKL_NUM_THREADS=1
OPENBLAS_NUM_THREADS=1
EOF
[ -n "${IBLAPPS_PATH:-}" ] && echo "IBLAPPS_PATH=\"${IBLAPPS_PATH}\"" >> "${ENV_FILE}"

"${EPHYS_CONTAINER_CMD:-apptainer}" exec ${GPU_FLAG} --cleanenv --home "${JOB_TMP}:/home/ephys" \
    --env-file "${ENV_FILE}" "${BINDS[@]}" "${EPHYS_SIF}" \
    python3.11 -m ephys_preprocessing.pipeline --session "${SESSION}" --config "${CONFIG}" ${PROBES:+--probes "${PROBES}"} \
    ${EPHYS_STEP_ARGS:-}
STATUS=$?

echo "== exit ${STATUS} | $(date)"
exit ${STATUS}
