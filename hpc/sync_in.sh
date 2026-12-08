#!/bin/bash
# =============================================================================
# Copy sessions from the NAS to the cluster (rclone), then verify sizes.
#
#   hpc/sync_in.sh <inputs.txt> --source raw|processed [--apply]
#
#   raw        EPHYS_NAS_RAW/<mouse>/[Recording/]<session>/Ephys -> EPHYS_DATA_ROOT/<mouse>/<session>/Ephys
#              (EPHYS_RAW_LAYOUT=recording adds the Recording/ level on the NAS side)
#   processed  EPHYS_NAS_OUT/<mouse>/<session>/Ephys -> EPHYS_DATA_ROOT/...: CatGT output and sync
#              files only. Sorter folders (kilosort*/), cached preprocessed traces (preprocess/),
#              motion and IBL outputs are NOT copied: a re-sort starts clean, and stale caches on
#              the NAS (e.g. traces_cached_seg0.raw older than the sorting) are never reused.
#
# Without --apply: dry run (lists what would be copied). Rows as in the inputs file:
# <mouse>/<session>/Ephys (or an absolute path under EPHYS_DATA_ROOT) [probes, ignored here].
# =============================================================================
set -euo pipefail
die() { echo "ERROR: $*" >&2; exit 1; }

INPUTS="${1:-}"; shift || true
SOURCE="" APPLY=0
while [ $# -gt 0 ]; do
    case "$1" in
        --source) SOURCE="$2"; shift 2 ;;
        --apply) APPLY=1; shift ;;
        *) die "unknown option $1" ;;
    esac
done
[ -f "${INPUTS}" ] || die "usage: sync_in.sh <inputs.txt> --source raw|processed [--apply]"
: "${EPHYS_DATA_ROOT:?source hpc/sites/<site>.env}"
case "${SOURCE}" in
    raw) : "${EPHYS_NAS_RAW:?}"; SRC_ROOT="${EPHYS_NAS_RAW}"
         FILTERS=() ;;
    processed) : "${EPHYS_NAS_OUT:?}"; SRC_ROOT="${EPHYS_NAS_OUT}"
         FILTERS=(--exclude "**/kilosort*/**" --exclude "**/preprocess/**" --exclude "**/dredge*/**"
                  --exclude "**/ibl_format/**" --exclude "**/pipeline_provenance/**" --exclude "*.bak*") ;;
    *) die "--source raw|processed" ;;
esac

if [ -n "${EPHYS_RCLONE_MODULE:-}" ] && command -v module >/dev/null 2>&1; then module load "${EPHYS_RCLONE_MODULE}"; fi
command -v rclone >/dev/null || die "rclone not found"
P=(--transfers 16 --checkers 32 --fast-list --stats 60s --stats-one-line)
[ "${APPLY}" = 1 ] || P+=(--dry-run)

n=0 fail=0
while read -r session _; do
    [ -z "${session}" ] || [[ "${session}" = \#* ]] && continue
    rel="${session#${EPHYS_DATA_ROOT}/}"; rel="${rel%/}"              # <mouse>/<session>/Ephys
    mouse="${rel%%/*}"; rest="${rel#*/}"
    src_rel="${rel}"
    [ "${SOURCE}" = raw ] && [ "${EPHYS_RAW_LAYOUT:-recording}" = recording ] && src_rel="${mouse}/Recording/${rest}"
    src="${SRC_ROOT}/${src_rel}"; dst="${EPHYS_DATA_ROOT}/${rel}"
    n=$((n + 1))
    echo "[$n] ${src} -> ${dst}"
    if ! rclone copy "${P[@]}" "${FILTERS[@]}" "${src}" "${dst}"; then
        echo "    COPY FAILED"; fail=$((fail + 1)); continue
    fi
    if [ "${APPLY}" = 1 ] && ! rclone check --one-way --size-only "${FILTERS[@]}" "${src}" "${dst}" 2>&1 | tail -2; then
        echo "    CHECK FAILED (size mismatch or missing files)"; fail=$((fail + 1))
    fi
done < <(sed 's/\r$//' "${INPUTS}")

echo "${n} session(s), ${fail} failed$([ "${APPLY}" = 1 ] || echo ' (dry run: add --apply)')"
[ "${fail}" -eq 0 ]
