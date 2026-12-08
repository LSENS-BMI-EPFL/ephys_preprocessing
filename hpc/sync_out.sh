#!/bin/bash
# =============================================================================
# Copy pipeline results from the cluster to the NAS (rclone), then verify sizes.
#
#   hpc/sync_out.sh <inputs.txt> [--apply] [--with-preprocess] [--with-whitened]
#
# EPHYS_OUTPUT_ROOT/<mouse>/<session>/Ephys/{catgt_*,pipeline_provenance} -> EPHYS_NAS_OUT/<mouse>/<session>/Ephys
#
# - Only results are copied: the catgt_* folder (CatGT output, sorting, Bombcell, TPrime, C_Waves,
#   motion, IBL files) and the provenance records. Raw SpikeGLX folders are never copied back.
# - Not copied unless asked: preprocess/ (drift-corrected traces cached for the sorter, ~1x the raw
#   size per probe; --with-preprocess) and KS4's temp_wh.dat (whitened copy; --with-whitened).
# - rclone copy, never sync: nothing on the NAS is deleted. A NAS file that would be replaced
#   (e.g. an older sorting) is moved to EPHYS_NAS_OUT/../_replaced/<timestamp>/ first, so earlier
#   results and manual edits (alignment files) are never lost.
# Without --apply: dry run.
# =============================================================================
set -euo pipefail
die() { echo "ERROR: $*" >&2; exit 1; }

INPUTS="${1:-}"; shift || true
APPLY=0 PRE=0 WH=0
while [ $# -gt 0 ]; do
    case "$1" in
        --apply) APPLY=1; shift ;;
        --with-preprocess) PRE=1; shift ;;
        --with-whitened) WH=1; shift ;;
        *) die "unknown option $1" ;;
    esac
done
[ -f "${INPUTS}" ] || die "usage: sync_out.sh <inputs.txt> [--apply] [--with-preprocess] [--with-whitened]"
: "${EPHYS_OUTPUT_ROOT:?source hpc/sites/<site>.env}" "${EPHYS_NAS_OUT:?}"

if [ -n "${EPHYS_RCLONE_MODULE:-}" ] && command -v module >/dev/null 2>&1; then module load "${EPHYS_RCLONE_MODULE}"; fi
command -v rclone >/dev/null || die "rclone not found"

STAMP=$(date +%Y%m%d_%H%M%S)
BACKUP="${EPHYS_NAS_OUT%/*}/_replaced/${STAMP}"
FILTERS=()
[ "${PRE}" = 1 ] || FILTERS+=(--filter "- **/preprocess/**")
[ "${WH}" = 1 ] || FILTERS+=(--filter "- **/temp_wh.dat")
FILTERS+=(--filter "- **/recording.dat" --filter "- *.bak*" --filter "+ catgt_*/**" --filter "+ pipeline_provenance/**" --filter "- *")
P=(--transfers 8 --checkers 16 --fast-list --stats 60s --stats-one-line)
[ "${APPLY}" = 1 ] || P+=(--dry-run)

n=0 fail=0
while read -r session _; do
    [ -z "${session}" ] || [[ "${session}" = \#* ]] && continue
    rel="${session#${EPHYS_DATA_ROOT:-}/}"; rel="${rel#${EPHYS_OUTPUT_ROOT}/}"; rel="${rel%/}"
    src="${EPHYS_OUTPUT_ROOT}/${rel}"; dst="${EPHYS_NAS_OUT}/${rel}"
    n=$((n + 1))
    [ -d "${src}" ] || { echo "[$n] no output folder ${src}"; fail=$((fail + 1)); continue; }
    echo "[$n] ${src} -> ${dst}"
    if ! rclone copy "${P[@]}" "${FILTERS[@]}" --backup-dir "${BACKUP}/${rel}" "${src}" "${dst}"; then
        echo "    COPY FAILED"; fail=$((fail + 1)); continue
    fi
    if [ "${APPLY}" = 1 ] && ! rclone check --one-way --size-only "${FILTERS[@]}" "${src}" "${dst}" 2>&1 | tail -2; then
        echo "    CHECK FAILED"; fail=$((fail + 1))
    fi
done < <(sed 's/\r$//' "${INPUTS}")

echo "${n} session(s), ${fail} failed$([ "${APPLY}" = 1 ] || echo ' (dry run: add --apply)')"
[ "${APPLY}" = 1 ] && echo "replaced NAS files (if any): ${BACKUP}"
[ "${fail}" -eq 0 ]
