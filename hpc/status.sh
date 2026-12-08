#!/bin/bash
# =============================================================================
# Status of a submitted run: SLURM states, errors of failed tasks, output check per session.
#
#   hpc/status.sh <run folder> [--write-failed]
#
# <run folder> is printed by hpc/submit.sh ($EPHYS_LOG_DIR/runs/<time>_<config>).
# --write-failed: also write complete_inputs.txt / failed_inputs.txt into the run folder.
# To rerun what failed:  hpc/submit.sh --config <same config> --inputs <run folder>/failed_inputs.txt
# (the sorter never overwrites an existing kilosort4/ folder: move partial outputs away first).
# =============================================================================
set -uo pipefail
RUN_DIR="${1:?usage: status.sh <run folder> [--write-failed]}"; RUN_DIR="${RUN_DIR%/}"
WRITE=0; [ "${2:-}" = "--write-failed" ] && WRITE=1
[ -f "${RUN_DIR}/inputs.txt" ] || { echo "not a run folder: ${RUN_DIR}"; exit 1; }
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

echo "== run: ${RUN_DIR}"
sed -n '1,6p' "${RUN_DIR}/run.txt" 2>/dev/null

# ---- SLURM ----------------------------------------------------------------------------------
if [ -f "${RUN_DIR}/jobs.txt" ] && command -v sacct >/dev/null; then
    IDS=$(awk '{print $2}' "${RUN_DIR}/jobs.txt" | paste -sd, -)
    echo; echo "== SLURM (${IDS})"
    sacct -j "${IDS}" -X -n -o JobID%22,JobName%10,State%12,Elapsed,ExitCode 2>/dev/null \
        | awk '{print $3}' | sort | uniq -c | sed 's/^/   /'
    FAILED=$(sacct -j "${IDS}" -X -n -o JobID%22,State%12 2>/dev/null | awk '$2 ~ /FAILED|TIMEOUT|OUT_OF|CANCELLED|NODE_FAIL/ {print $1}')
    for j in ${FAILED}; do
        task="${j##*_}"; [ "${task}" = "${j}" ] && continue
        row=$(sed -n "${task}p" "${RUN_DIR}/inputs.txt")
        err=$(ls -t "${RUN_DIR}"/logs/*_"${j}".err 2>/dev/null | head -1)
        echo "   -- ${j}: ${row}"
        [ -n "${err}" ] && grep -v -i "warning" "${err}" | tail -4 | sed 's/^/      /'
    done
fi

# ---- outputs ----------------------------------------------------------------------------------
echo; echo "== outputs"
CONFIG="${RUN_DIR}/config/$(grep '^config' "${RUN_DIR}/run.txt" | sed 's/.*-> config\///')"
SPLIT=(); [ "${WRITE}" = 1 ] && SPLIT=(--split "${RUN_DIR}")
if [ -n "${EPHYS_SIF:-}" ] && [ -f "${EPHYS_SIF}" ]; then
    "${EPHYS_CONTAINER_CMD:-apptainer}" exec --cleanenv \
        --env EPHYS_DATA_ROOT="${EPHYS_DATA_ROOT}" --env EPHYS_OUTPUT_ROOT="${EPHYS_OUTPUT_ROOT}" \
        --env EPHYS_MICE_INFO="${EPHYS_MICE_INFO}" \
        --bind "${REPO}/ephys_preprocessing:/opt/ephys/ephys_preprocessing" --bind "${RUN_DIR}" \
        --bind "${EPHYS_OUTPUT_ROOT}" --bind "${EPHYS_DATA_ROOT}" "${EPHYS_SIF}" \
        python3.11 -m ephys_preprocessing.checks outputs "${RUN_DIR}/inputs.txt" --config "${CONFIG}" \
        --tsv "${RUN_DIR}/output_check.tsv" "${SPLIT[@]}"
else
    ephys-check outputs "${RUN_DIR}/inputs.txt" --config "${CONFIG}" --tsv "${RUN_DIR}/output_check.tsv" "${SPLIT[@]}"
fi
[ "${WRITE}" = 1 ] && echo "complete: $(wc -l < "${RUN_DIR}/complete_inputs.txt") rows, failed: $(wc -l < "${RUN_DIR}/failed_inputs.txt") rows -> ${RUN_DIR}/failed_inputs.txt"
exit 0
