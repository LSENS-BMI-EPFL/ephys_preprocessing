#!/bin/bash
# =============================================================================
# Copy sessions from the NAS to the cluster (rclone), then verify sizes.
#
#   hpc/sync_in.sh <inputs.txt> --source raw|processed [--apply]
#
#   raw        EPHYS_NAS_RAW/<mouse>/[Recording/]<session>/Ephys -> EPHYS_DATA_ROOT/<mouse>/<session>/Ephys
#              The whole raw SpikeGLX session (EPHYS_RAW_LAYOUT=recording adds the Recording/ level
#              on the NAS side). For a full run starting with CatGT.
#   processed  EPHYS_NAS_OUT/<mouse>/<session>/Ephys -> EPHYS_DATA_ROOT/...: existing CatGT output, to
#              re-sort. Copied: per probe ONE AP binary (the artefact-corrected *corrected*.ap.bin if
#              the NAS has one, else the CatGT tcat one: the sorter refuses a probe folder with two),
#              LF binaries, all .meta and .txt (event times, sync edges), and the session's anatomy
#              tracks (<session>/Anatomy/.../tracks, for the IBL export).
#              NOT copied: sorter folders, cached preprocess/ traces (stale on the NAS for many
#              probes in 2026), motion, IBL and provenance outputs: a re-sort starts clean.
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
    raw) : "${EPHYS_NAS_RAW:?}"; SRC_ROOT="${EPHYS_NAS_RAW}" ;;
    processed) : "${EPHYS_NAS_OUT:?}"; SRC_ROOT="${EPHYS_NAS_OUT}" ;;
    *) die "--source raw|processed" ;;
esac

if [ -n "${EPHYS_RCLONE_MODULE:-}" ] && command -v module >/dev/null 2>&1; then module load "${EPHYS_RCLONE_MODULE}"; fi
command -v rclone >/dev/null || die "rclone not found"
P=(--transfers 16 --checkers 32 --fast-list --stats 60s --stats-one-line)
[ "${APPLY}" = 1 ] || P+=(--dry-run)

copy_checked() {  # src dst filters...
    local src="$1" dst="$2"; shift 2
    rclone copy "${P[@]}" "$@" "${src}" "${dst}" || return 1
    [ "${APPLY}" = 1 ] || return 0
    rclone check --one-way --size-only "$@" "${src}" "${dst}" 2>&1 | tail -2
}

n=0 fail=0
while read -r session _; do
    [ -z "${session}" ] || [[ "${session}" = \#* ]] && continue
    rel="${session#${EPHYS_DATA_ROOT}/}"; rel="${rel%/}"              # <mouse>/<session>/Ephys
    mouse="${rel%%/*}"; rest="${rel#*/}"
    n=$((n + 1))

    if [ "${SOURCE}" = raw ]; then
        src_rel="${rel}"
        [ "${EPHYS_RAW_LAYOUT:-recording}" = recording ] && src_rel="${mouse}/Recording/${rest}"
        echo "[$n] ${SRC_ROOT}/${src_rel} -> ${EPHYS_DATA_ROOT}/${rel}"
        copy_checked "${SRC_ROOT}/${src_rel}" "${EPHYS_DATA_ROOT}/${rel}" || { echo "    FAILED"; fail=$((fail + 1)); }
        continue
    fi

    src="${SRC_ROOT}/${rel}"; dst="${EPHYS_DATA_ROOT}/${rel}"
    if rclone lsf -R --files-only --include "*corrected*.ap.bin" "${src}" 2>/dev/null | grep -q .; then
        AP=(--filter "- **/*tcat.imec*.ap.bin" --filter "+ catgt_*/**/*corrected*.ap.bin"); kind="corrected"
    else
        AP=(--filter "+ catgt_*/**/*.ap.bin"); kind="tcat"
    fi
    F=(--filter "- **/kilosort*/**" --filter "- **/preprocess/**" --filter "- **/dredge*/**"
       --filter "- **/ibl_format/**" --filter "- **/pipeline_provenance/**" --filter "- **/_archive/**"
       --filter "- *.bak*" "${AP[@]}" --filter "+ catgt_*/**/*.lf.bin" --filter "- **/*.bin" --filter "+ **/*.meta"
       --filter "+ **/*.txt" --filter "- *")
    echo "[$n] ${src} -> ${dst}  (AP: ${kind})"
    copy_checked "${src}" "${dst}" "${F[@]}" || { echo "    FAILED"; fail=$((fail + 1)); continue; }

    anat_src="${SRC_ROOT}/${rel%/Ephys}/Anatomy"
    if rclone lsf --max-depth 1 "${anat_src}" >/dev/null 2>&1; then
        copy_checked "${anat_src}" "${EPHYS_DATA_ROOT}/${rel%/Ephys}/Anatomy" --filter "+ **/tracks/**" --filter "- *" \
            || echo "    (anatomy tracks: copy failed; the IBL export will skip xyz_picks)"
    else
        echo "    (no Anatomy folder on the NAS: the IBL export will skip xyz_picks)"
    fi
done < <(sed 's/\r$//' "${INPUTS}")

echo "${n} session(s), ${fail} failed$([ "${APPLY}" = 1 ] || echo ' (dry run: add --apply)')"
[ "${fail}" -eq 0 ]
