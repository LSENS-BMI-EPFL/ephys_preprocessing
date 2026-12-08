#!/bin/bash
# =============================================================================
# Submit the pipeline as a SLURM array: one task per row of an inputs file.
#
#   source hpc/sites/kuma.env
#   hpc/submit.sh --config config/default.yaml --inputs my_sessions.txt [options] [-- extra sbatch args]
#
# Options
#   --sync-in raw|processed  first copy the sessions from the NAS (one transfer job; the array waits for it)
#                            raw       = raw SpikeGLX sessions (EPHYS_NAS_RAW), for a full run with CatGT
#                            processed = existing CatGT output (EPHYS_NAS_OUT) without sorter/preprocess
#                                        folders, to re-sort
#   --sync-out               after the array, check outputs and copy the complete sessions to the NAS
#                            (EPHYS_NAS_OUT); incomplete ones are listed in failed_inputs.txt to resubmit
#   --two-stage              run the GPU steps (CatGT .. sorting) as one array on EPHYS_PARTITION, then the
#                            CPU steps (Bombcell, TPrime, C_Waves, metrics, IBL) as a second array on
#                            EPHYS_POST_PARTITION; task i of stage 2 starts when task i of stage 1 succeeds.
#                            Frees the GPU node during the CPU-only hours.
#   --throttle N             max simultaneous tasks (default EPHYS_THROTTLE or 10)
#   --dry-run                prepare the run folder and print the sbatch commands, submit nothing
#
# Everything a run needs is frozen in a run folder, so editing configs or inputs afterwards
# never changes a queued job:
#   $EPHYS_LOG_DIR/runs/<YYYYmmdd_HHMMSS>_<config>/
#       config/      copy of the config tree (base: chains resolve as in the repo)
#       inputs.txt   data rows only (comments removed): array index i = row i
#       logs/        one .out/.err per task, named <session>[_imec<probes>]_<job>_<task>
#       jobs.txt     submitted job ids;  run.txt  git version, image, settings
# =============================================================================
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
die() { echo "ERROR: $*" >&2; exit 1; }

CONFIG="" INPUTS="" SYNC_IN="" SYNC_OUT=0 TWO=0 DRY=0 THROTTLE="${EPHYS_THROTTLE:-10}" EXTRA=()
while [ $# -gt 0 ]; do
    case "$1" in
        --config) CONFIG="$2"; shift 2 ;;
        --inputs) INPUTS="$2"; shift 2 ;;
        --sync-in) SYNC_IN="$2"; shift 2 ;;
        --sync-out) SYNC_OUT=1; shift ;;
        --two-stage) TWO=1; shift ;;
        --throttle) THROTTLE="$2"; shift 2 ;;
        --dry-run) DRY=1; shift ;;
        --) shift; EXTRA=("$@"); break ;;
        -h|--help) sed -n '2,32p' "$0"; exit 0 ;;
        *) die "unknown option $1 (see --help)" ;;
    esac
done
[ -n "${CONFIG}" ] && [ -f "${CONFIG}" ] || die "--config <file> required"
[ -n "${INPUTS}" ] && [ -f "${INPUTS}" ] || die "--inputs <file> required"
case "${SYNC_IN}" in ""|raw|processed) ;; *) die "--sync-in raw|processed" ;; esac
for v in EPHYS_SIF EPHYS_DATA_ROOT EPHYS_OUTPUT_ROOT EPHYS_MICE_INFO EPHYS_LOG_DIR EPHYS_PARTITION; do
    [ -n "${!v:-}" ] || die "$v is not set: source hpc/sites/<site>.env first"
done
[ -f "${EPHYS_SIF}" ] || die "container image not found: ${EPHYS_SIF} (see container/README.md)"

# ---- freeze config tree + inputs ------------------------------------------------------------
CONFIG_ABS="$(cd "$(dirname "${CONFIG}")" && pwd)/$(basename "${CONFIG}")"
STAMP=$(date +%Y%m%d_%H%M%S)
RUN_DIR="${EPHYS_LOG_DIR}/runs/${STAMP}_$(basename "${CONFIG}" .yaml)"
mkdir -p "${RUN_DIR}/logs"
cp -r "${REPO}/config" "${RUN_DIR}/config"
case "${CONFIG_ABS}" in
    "${REPO}/config/"*) CONFIG_NAME="${CONFIG_ABS#${REPO}/config/}" ;;
    *) mkdir -p "${RUN_DIR}/config/local"
       cp "${CONFIG_ABS}" "${RUN_DIR}/config/local/"; CONFIG_NAME="local/$(basename "${CONFIG_ABS}")"
       echo "note: ${CONFIG} is outside config/: copied to config/local/ (a relative 'base:' must then be ../default.yaml)" ;;
esac
grep -v '^[[:space:]]*#' "${INPUTS}" | sed 's/\r$//' | sed '/^[[:space:]]*$/d' > "${RUN_DIR}/inputs.txt"
N=$(wc -l < "${RUN_DIR}/inputs.txt")
[ "${N}" -gt 0 ] || die "no data rows in ${INPUTS}"

# ---- check the config resolves (inside the image: same Python as the jobs) ------------------
"${EPHYS_CONTAINER_CMD:-apptainer}" exec --cleanenv \
    --env EPHYS_DATA_ROOT="${EPHYS_DATA_ROOT}" --env EPHYS_OUTPUT_ROOT="${EPHYS_OUTPUT_ROOT}" \
    --env EPHYS_MICE_INFO="${EPHYS_MICE_INFO}" --bind "${REPO}/ephys_preprocessing:/opt/ephys/ephys_preprocessing" \
    --bind "${RUN_DIR}" "${EPHYS_SIF}" python3.11 -c \
    "from ephys_preprocessing.config import load_config as l; from ephys_preprocessing.pipeline import selected_steps as s; c=l('${RUN_DIR}/config/${CONFIG_NAME}'); print('steps:', ', '.join(s(c, None, None)))" \
    || die "config ${CONFIG} does not load (see the error above)"

# Sessions must exist on the cluster unless they are fetched first
if [ -z "${SYNC_IN}" ]; then
    missing=0
    while read -r session _; do
        p="${session}"; [[ "${p}" = /* ]] || p="${EPHYS_DATA_ROOT}/${p}"
        [ -d "${p}" ] || { echo "missing on cluster: ${p}"; missing=$((missing + 1)); }
    done < "${RUN_DIR}/inputs.txt"
    [ "${missing}" -eq 0 ] || die "${missing} session folder(s) not found: copy them first (--sync-in raw|processed)"
fi

{
    echo "submitted : $(date)"
    echo "repo      : ${REPO} @ $(git -C "${REPO}" describe --always --dirty --tags 2>/dev/null || echo unknown)"
    echo "image     : ${EPHYS_SIF}"
    echo "config    : ${CONFIG} -> config/${CONFIG_NAME}"
    echo "inputs    : ${INPUTS} (${N} rows)"
    echo "sync      : in=${SYNC_IN:-no} out=$([ ${SYNC_OUT} = 1 ] && echo yes || echo no)"
    env | grep '^EPHYS_' | sort
} > "${RUN_DIR}/run.txt"

export EPHYS_RUN_DIR="${RUN_DIR}" EPHYS_CONFIG_NAME="${CONFIG_NAME}" EPHYS_REPO="${REPO}"
# Content hash of the image, cached next to it (recorded in each session's provenance file)
if [ -f "${EPHYS_SIF}.sha256" ] && [ "${EPHYS_SIF}.sha256" -nt "${EPHYS_SIF}" ]; then
    EPHYS_IMAGE_DIGEST=$(cut -d' ' -f1 "${EPHYS_SIF}.sha256")
else
    EPHYS_IMAGE_DIGEST=$(sha256sum "${EPHYS_SIF}" | tee "${EPHYS_SIF}.sha256" 2>/dev/null | cut -d' ' -f1) || EPHYS_IMAGE_DIGEST=""
fi
export EPHYS_IMAGE_DIGEST

GPU_ARGS=(); [ -n "${EPHYS_GPU:-}" ] && GPU_ARGS=(--gres="${EPHYS_GPU}")
SYNC_GPU=(); [ -n "${EPHYS_GPU:-}" ] && SYNC_GPU=(--gres=gpu:1)   # Kuma: every job needs a GPU
read -r -a SITE_EXTRA <<< "${EPHYS_SLURM_EXTRA:-}"
COMMON=(--parsable --chdir "${RUN_DIR}/logs" --export=ALL "${SITE_EXTRA[@]}")

run_sbatch() {  # prints the job id (or a placeholder in dry-run)
    if [ "${DRY}" = 1 ]; then echo "sbatch $*" >&2; echo "DRYRUN"; else sbatch "$@"; fi
}

DEP=()
if [ -n "${SYNC_IN}" ]; then
    JIN=$(run_sbatch "${COMMON[@]}" --job-name=ephys-in --partition="${EPHYS_SYNC_PARTITION:-${EPHYS_PARTITION}}" \
          "${SYNC_GPU[@]}" --cpus-per-task="${EPHYS_SYNC_CPUS:-2}" --mem=8G --time=1-00:00:00 \
          --output=sync_in_%j.out --wrap "bash '${REPO}/hpc/sync_in.sh' '${RUN_DIR}/inputs.txt' --source ${SYNC_IN} --apply")
    echo "sync-in job : ${JIN}"; echo "sync_in ${JIN}" >> "${RUN_DIR}/jobs.txt"
    DEP=("--dependency=afterok:${JIN}")
fi

GPU_STEPS="band_extractor,catgt,overstrike,motion,sorter"
POST_STEPS="bombcell,tprime,cwaves,waveform_metrics,ibl_conversion"
[ "${TWO}" = 1 ] && export EPHYS_STEP_ARGS="--skip ${POST_STEPS}" || export EPHYS_STEP_ARGS=""
JARR=$(run_sbatch "${COMMON[@]}" "${DEP[@]}" --array=1-${N}%${THROTTLE} --job-name=ephys \
       --partition="${EPHYS_PARTITION}" "${GPU_ARGS[@]}" --cpus-per-task="${EPHYS_CPUS:-16}" \
       --mem="${EPHYS_MEM:-48G}" --time="${EPHYS_TIME:-1-00:00:00}" "${EXTRA[@]}" \
       "${REPO}/hpc/slurm/pipeline_array.sbatch")
echo "array job   : ${JARR} (${N} tasks, max ${THROTTLE} at once$([ "${TWO}" = 1 ] && echo ', GPU steps'))"
echo "array ${JARR}" >> "${RUN_DIR}/jobs.txt"
LAST="${JARR}"

if [ "${TWO}" = 1 ]; then
    export EPHYS_STEP_ARGS="--skip ${GPU_STEPS}"
    POST_GPU=(); [ -n "${EPHYS_POST_GPU:-${EPHYS_GPU:-}}" ] && POST_GPU=(--gres="${EPHYS_POST_GPU:-gpu:1}")
    JPOST=$(run_sbatch "${COMMON[@]}" --dependency=aftercorr:${JARR} --array=1-${N}%${THROTTLE} --job-name=ephys-post \
            --partition="${EPHYS_POST_PARTITION:-${EPHYS_PARTITION}}" "${POST_GPU[@]}" \
            --cpus-per-task="${EPHYS_POST_CPUS:-${EPHYS_CPUS:-8}}" --mem="${EPHYS_POST_MEM:-${EPHYS_MEM:-48G}}" \
            --time="${EPHYS_POST_TIME:-${EPHYS_TIME:-1-00:00:00}}" "${EXTRA[@]}" "${REPO}/hpc/slurm/pipeline_array.sbatch")
    echo "post job    : ${JPOST} (CPU steps; task i after task i of ${JARR})"
    echo "post ${JPOST}" >> "${RUN_DIR}/jobs.txt"
    LAST="${JPOST}"
fi

if [ "${SYNC_OUT}" = 1 ]; then
    JOUT=$(run_sbatch "${COMMON[@]}" --dependency=afterany:${LAST} --job-name=ephys-out \
           --partition="${EPHYS_SYNC_PARTITION:-${EPHYS_PARTITION}}" "${SYNC_GPU[@]}" \
           --cpus-per-task="${EPHYS_SYNC_CPUS:-2}" --mem=8G --time=1-00:00:00 --output=sync_out_%j.out \
           --wrap "bash '${REPO}/hpc/status.sh' '${RUN_DIR}' --write-failed; bash '${REPO}/hpc/sync_out.sh' '${RUN_DIR}/complete_inputs.txt' --apply")
    echo "sync-out job: ${JOUT} (after the array, whatever its outcome)"; echo "sync_out ${JOUT}" >> "${RUN_DIR}/jobs.txt"
fi

echo "run folder  : ${RUN_DIR}"
echo "status      : hpc/status.sh ${RUN_DIR}"
[ "${DRY}" = 1 ] && echo "(dry run: nothing submitted)"
exit 0
