#!/bin/bash

# Script to detect Ephys sessions where spike sorting preprocessing failed.
#
# Session discovery is driven by the insertion table, NOT by scanning for
# .ap.bin files. Every unique (mouse, date) pair listed in the Excel sheet
# is expected to have a corresponding session folder on disk named
# <mouse>_<date_ymd>_* (the trailing part is the session time / hour and
# is ignored via glob matching).
#
# For each such session:
#   - a catgt_* directory must exist under Ephys/
#   - per-probe output checks are run, but ONLY for probes marked valid
#     in the insertion table (same validity gate as before)
#
# Insertion table: /home/bisi/mice_info/joint_probe_insertion_info.xlsx
# Columns expected: mouse_name, date (DD.MM.YYYY as text, or Excel date), probe_id, valid

DATA_DIR="/work/lsens/bisi/data"
OUTPUT_FILE="/home/bisi/code/ephys_preprocessing/config/failed_sessions_axel.txt"
INSERTION_XLSX="/home/bisi/mice_info/joint_probe_insertion_info.xlsx"

echo "========================================"
echo "Checking preprocessing outputs in: $DATA_DIR"
echo "========================================"
echo ""

# -----------------------------------------------------------------------
# Step 1 � Parse the insertion table with Python into two lookup files:
#   VALID_INSERTIONS : mouse|DD.MM.YYYY|probe_id   (one valid insertion per line)
#   SESSIONS_FILE     : mouse|YYYYMMDD              (unique mouse+date pairs)
# -----------------------------------------------------------------------
VALID_INSERTIONS=$(mktemp)
SESSIONS_FILE=$(mktemp)
_PROBE_FAIL_LOG=$(mktemp)
trap 'rm -f "$VALID_INSERTIONS" "$SESSIONS_FILE" "$_PROBE_FAIL_LOG"' EXIT

python3 - "$INSERTION_XLSX" "$VALID_INSERTIONS" "$SESSIONS_FILE" << 'PYEOF'
import sys, subprocess
subprocess.check_call([sys.executable, "-m", "pip", "install", "openpyxl", "--quiet", "--user"])
import pandas as pd

xlsx_path       = sys.argv[1]
insertions_out  = sys.argv[2]
sessions_out    = sys.argv[3]

df = pd.read_excel(xlsx_path, dtype=str)

# Normalise column names: lowercase + strip whitespace
df.columns = [c.strip().lower().replace(" ", "_") for c in df.columns]

# Identify the valid column (accept 'valid', 'is_valid', 'validity', ...)
valid_col = next((c for c in df.columns if "valid" in c), None)
if valid_col is None:
    print(f"ERROR: no 'valid' column found. Columns: {list(df.columns)}", file=sys.stderr)
    sys.exit(1)

# Keep only valid rows (handle 1/0, TRUE/FALSE, yes/no, true/false)
truthy = {"1", "true", "yes", "y"}
df = df[df[valid_col].str.strip().str.lower().isin(truthy)]

def normalize_date(val):
    """Return (DD.MM.YYYY, YYYYMMDD) from a variety of possible input formats."""
    val = str(val).strip()
    dt = None
    # Case 1: pandas stringified a real Timestamp -> "2022-09-24 00:00:00"
    if "-" in val and ":" in val:
        try:
            dt = pd.to_datetime(val)
        except Exception:
            dt = None
    if dt is None:
        # Case 2: already text, DD.MM.YYYY or DD/MM/YYYY
        try:
            dt = pd.to_datetime(val.replace("/", "."), format="%d.%m.%Y")
        except Exception:
            dt = None
    if dt is None:
        # Last resort: let pandas guess
        try:
            dt = pd.to_datetime(val)
        except Exception:
            return None, None
    return dt.strftime("%d.%m.%Y"), dt.strftime("%Y%m%d")

seen_sessions = set()

with open(insertions_out, "w") as f_ins, open(sessions_out, "w") as f_sess:
    for _, row in df.iterrows():
        mouse    = str(row.get("mouse_name", "")).strip()
        date_raw = str(row.get("date", "")).strip()
        date_dmy, date_ymd = normalize_date(date_raw)
        probe    = str(row.get("probe_id", "")).strip()
        try:
            probe = str(int(probe))
        except Exception:
            continue

        if not mouse or not date_dmy or not date_ymd or not probe:
            continue

        f_ins.write(f"{mouse}|{date_dmy}|{probe}\n")

        key = f"{mouse}|{date_ymd}"
        if key not in seen_sessions:
            seen_sessions.add(key)
            f_sess.write(f"{key}\n")

print(f"Parsed {len(df)} valid insertion(s) from {xlsx_path}")
print(f"Found {len(seen_sessions)} unique (mouse, date) session(s)")
PYEOF

python_exit=$?
if [ "$python_exit" -ne 0 ]; then
    echo "ERROR: failed to parse insertion table � aborting."
    exit 1
fi

echo "Valid insertions loaded: $(wc -l < "$VALID_INSERTIONS") entries"
echo "Sessions to check:       $(wc -l < "$SESSIONS_FILE") entries"
echo ""

# -----------------------------------------------------------------------
# Helper � look up whether a (mouse, session_date_YYYYMMDD, probe_dir_name)
# combination is marked valid in the insertion table.
#
# probe_dir_name example: MH039_g0_imec0  -> extract token containing "imec"
# date example: 20240724 -> convert to 24.07.2024
# -----------------------------------------------------------------------
is_valid_insertion() {
    local mouse="$1"
    local date_ymd="$2"   # YYYYMMDD
    local probe_dir="$3"  # e.g. MH039_g0_imec0

    # Convert date YYYYMMDD -> DD.MM.YYYY
    local dd="${date_ymd:6:2}"
    local mm="${date_ymd:4:2}"
    local yyyy="${date_ymd:0:4}"
    local date_dmy="${dd}.${mm}.${yyyy}"

    # Extract imecN token from probe dir name (last field containing "imec")
    local probe_id
    probe_id=$(echo "$probe_dir" | tr '_' '\n' | grep -i "imec" | tail -1 | sed 's/[^0-9]//g')

    if [ -z "$probe_id" ]; then
        echo "    [warn] could not extract probe number from: $probe_dir"
        return 1
    fi

    # Check lookup file
    grep -qF "${mouse}|${date_dmy}|${probe_id}" "$VALID_INSERTIONS"
}

# -----------------------------------------------------------------------
# Check helpers � print on failure only; write short reason to _PROBE_FAIL_LOG
# -----------------------------------------------------------------------
check_dir_nonempty() {
    local label="$1" path="$2" indent="$3"
    if [ ! -d "$path" ]; then
        echo "${indent}  X MISSING dir  : $label"
        echo "MISSING dir: $label" >> "$_PROBE_FAIL_LOG"
        return 1
    fi
    if [ -z "$(find "$path" -mindepth 1 -maxdepth 1 2>/dev/null | head -1)" ]; then
        echo "${indent}  X EMPTY dir    : $label"
        echo "EMPTY dir: $label" >> "$_PROBE_FAIL_LOG"
        return 1
    fi
    return 0
}

check_file_exists() {
    local label="$1" dir="$2" pattern="$3" indent="$4"
    if [ ! -d "$dir" ]; then
        echo "${indent}  X MISSING dir  : $label (parent dir absent)"
        echo "MISSING dir: $label (parent absent)" >> "$_PROBE_FAIL_LOG"
        return 1
    fi
    local match
    match=$(find "$dir" -maxdepth 1 -name "$pattern" 2>/dev/null | head -1)
    if [ -z "$match" ]; then
        echo "${indent}  X MISSING file : $label"
        echo "MISSING file: $label" >> "$_PROBE_FAIL_LOG"
        return 1
    fi
    return 0
}

check_glob_nonempty() {
    local label="$1" dir="$2" pattern="$3" indent="$4"
    if [ ! -d "$dir" ]; then
        echo "${indent}  X MISSING dir  : $label (parent dir absent)"
        echo "MISSING dir: $label (parent absent)" >> "$_PROBE_FAIL_LOG"
        return 1
    fi
    local match
    match=$(find "$dir" -maxdepth 1 -name "$pattern" 2>/dev/null | head -1)
    if [ -z "$match" ]; then
        echo "${indent}  X MISSING      : $label"
        echo "MISSING: $label" >> "$_PROBE_FAIL_LOG"
        return 1
    fi
    return 0
}

# Checks that cluster_Lratio.tsv exists AND its "Lratio" column contains at
# least one real numeric value (not exclusively empty/NaN/None/NA/null).
check_lratio_valid() {
    local label="$1" so_dir="$2" indent="$3"
    local file="$so_dir/cluster_Lratio.tsv"

    if [ ! -f "$file" ]; then
        echo "${indent}  X MISSING file : $label"
        echo "MISSING file: $label" >> "$_PROBE_FAIL_LOG"
        return 1
    fi

    local result
    result=$(python3 - "$file" << 'PYEOF'
import sys, csv

path = sys.argv[1]
try:
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if reader.fieldnames is None or "Lratio" not in reader.fieldnames:
            print("NOCOL")
            sys.exit(0)
        found_valid = False
        for row in reader:
            val = (row.get("Lratio") or "").strip()
            if val == "" or val.lower() in ("nan", "none", "na", "null"):
                continue
            try:
                float(val)
                found_valid = True
                break
            except ValueError:
                continue
        print("OK" if found_valid else "EMPTY")
except Exception as e:
    print(f"ERROR:{e}")
PYEOF
)

    case "$result" in
        OK)
            return 0
            ;;
        NOCOL)
            echo "${indent}  X NO Lratio col : $label"
            echo "No Lratio column: $label" >> "$_PROBE_FAIL_LOG"
            return 1
            ;;
        EMPTY)
            echo "${indent}  X Lratio empty  : $label (all NaN/None/empty)"
            echo "Lratio all NaN/empty: $label" >> "$_PROBE_FAIL_LOG"
            return 1
            ;;
        *)
            echo "${indent}  X Lratio ERROR  : $label ($result)"
            echo "Lratio check error: $label ($result)" >> "$_PROBE_FAIL_LOG"
            return 1
            ;;
    esac
}

check_probe_outputs() {
    local probe_dir="$1" indent="$2"
    local failures=0
    local ks4="$probe_dir/kilosort4"
    local so="$ks4/sorter_output"
    local ibl="$ks4/ibl_format"
    local dredge="$probe_dir/dredge"
    local preprocess="$probe_dir/preprocess"

    check_dir_nonempty  "kilosort4"                              "$ks4"               "$indent" || (( failures++ ))
    check_dir_nonempty  "kilosort4/sorter_output"                "$so"                "$indent" || (( failures++ ))
    check_dir_nonempty  "kilosort4/ibl_format"                   "$ibl"               "$indent" || (( failures++ ))
    check_file_exists   "sorter_output/cluster_info.tsv"         "$so" "cluster_info.tsv" "$indent" || (( failures++ ))
    check_lratio_valid  "sorter_output/cluster_Lratio.tsv"       "$so"                "$indent" || (( failures++ ))
    check_dir_nonempty  "sorter_output/bombcell"                 "$so/bombcell"       "$indent" || (( failures++ ))
    check_dir_nonempty  "sorter_output/bombcell_plots"           "$so/bombcell_plots" "$indent" || (( failures++ ))
    #check_dir_nonempty  "sorter_output/cwaves"                   "$so/cwaves"         "$indent" || (( failures++ ))
    #check_glob_nonempty "sorter_output/cwaves/waveform_metrics*" "$so/cwaves" "waveform_metrics*" "$indent" || (( failures++ ))
    #check_glob_nonempty "kilosort4_spike_times_*"                "$probe_dir" "*kilosort4_spike_times_*" "$indent" || (( failures++ ))
    #check_glob_nonempty "*.ap.bin"                                "$probe_dir" "*.ap.bin"           "$indent" || (( failures++ ))
    #check_glob_nonempty "*.ap.meta"                               "$probe_dir" "*.ap.meta"          "$indent" || (( failures++ ))
     check_dir_nonempty  "dredge"                                 "$dredge"            "$indent" || (( failures++ ))
    #check_dir_nonempty  "preprocess"                             "$preprocess"        "$indent" || (( failures++ ))

    return $failures
}

# -----------------------------------------------------------------------
# Build session list from the Excel-derived SESSIONS_FILE
# -----------------------------------------------------------------------
mapfile -t session_entries < <(sort "$SESSIONS_FILE")
total_sessions=${#session_entries[@]}

if [ "$total_sessions" -eq 0 ]; then
    echo "ERROR: No sessions found in insertion table ($INSERTION_XLSX)"
    exit 1
fi

echo "Found $total_sessions session(s) to check (from insertion table)"
echo ""

# -----------------------------------------------------------------------
# Per-session / per-probe checks
# -----------------------------------------------------------------------
failed_sessions=()
session_reasons=()

for entry in "${session_entries[@]}"; do
    mouse="${entry%%|*}"
    session_date="${entry##*|}"   # YYYYMMDD

    echo "========================================"
    echo "Session : $mouse / date $session_date"
    echo "========================================"

    # Locate the session folder: <mouse>_<date>_* (trailing part = time, ignored)
    mouse_dir="$DATA_DIR/$mouse"
    if [ ! -d "$mouse_dir" ]; then
        echo "  X MISSING: mouse directory not found: $mouse_dir"
        echo "  X Session FAILED"
        echo ""
        failed_sessions+=("$mouse_dir/${mouse}_${session_date}_*")
        session_reasons+=("mouse directory not found")
        continue
    fi

    mapfile -t matched_dirs < <(find "$mouse_dir" -maxdepth 1 -type d -name "${mouse}_${session_date}_*" 2>/dev/null | sort)

    if [ "${#matched_dirs[@]}" -eq 0 ]; then
        echo "  X MISSING: no session directory matching ${mouse}_${session_date}_* under $mouse_dir"
        echo "  X Session FAILED"
        echo ""
        failed_sessions+=("$mouse_dir/${mouse}_${session_date}_*")
        session_reasons+=("no session directory matching pattern")
        continue
    fi

    if [ "${#matched_dirs[@]}" -gt 1 ]; then
        echo "  [warn] multiple session directories matched ${mouse}_${session_date}_* � checking each"
    fi

    for session_dir in "${matched_dirs[@]}"; do
        ephys_dir="$session_dir/Ephys"
        echo ""
        echo "  Path: $ephys_dir"

        if [ ! -d "$ephys_dir" ]; then
            echo "  X MISSING: Ephys directory not found: $ephys_dir"
            echo "  X Session FAILED"
            echo ""
            failed_sessions+=("$ephys_dir")
            session_reasons+=("no Ephys directory")
            continue
        fi

        catgt_dirs=$(find "$ephys_dir" -maxdepth 1 -type d -name "catgt_*" 2>/dev/null | sort)

        if [ -z "$catgt_dirs" ]; then
            echo "  X MISSING: no catgt_* directory found under Ephys/"
            echo "  X Session FAILED"
            echo ""
            failed_sessions+=("$ephys_dir")
            session_reasons+=("no catgt_* directory")
            continue
        fi

        session_total_failures=0
        session_probes_checked=0
        session_probes_failed=0
        session_probes_skipped=0
        session_reason_parts=()

        while IFS= read -r catgt_dir; do
            catgt_name=$(basename "$catgt_dir")
            echo ""
            echo "  catgt: $catgt_name"

            probe_dirs=$(find "$catgt_dir" -maxdepth 1 -type d -name "*imec*" 2>/dev/null | sort)

            while IFS= read -r probe_dir; do
                [ -z "$probe_dir" ] && continue
                probe_name=$(basename "$probe_dir")
                echo ""
                echo "    Probe: $probe_name"

                # --- Validity gate (only check probes marked valid in Excel) ---
                if ! is_valid_insertion "$mouse" "$session_date" "$probe_name"; then
                    echo "    - Skipped (not a valid insertion)"
                    (( session_probes_skipped++ ))
                    continue
                fi

                (( session_probes_checked++ ))

                > "$_PROBE_FAIL_LOG"
                check_probe_outputs "$probe_dir" "    "
                probe_failures=$?

                if [ "$probe_failures" -gt 0 ]; then
                    echo "    X $probe_failures check(s) FAILED"
                    (( session_probes_failed++ ))
                    (( session_total_failures += probe_failures ))
                    probe_reasons=$(paste -sd "; " "$_PROBE_FAIL_LOG")
                    session_reason_parts+=("${probe_name}: ${probe_reasons}")
                else
                    echo "    OK All checks passed"
                fi
            done <<< "$probe_dirs"

        done <<< "$catgt_dirs"

        echo ""
        echo "  Session summary: $session_probes_checked probe(s) checked, $session_probes_failed failed, $session_probes_skipped skipped (invalid insertion)"

        if [ "$session_total_failures" -gt 0 ]; then
            echo "  X Session FAILED ($session_total_failures total check failure(s))"
            failed_sessions+=("$ephys_dir")
            joined=$(printf "%s | " "${session_reason_parts[@]}"); joined="${joined% | }"
            session_reasons+=("$joined")
        else
            echo "  OK Session OK"
        fi
        echo ""
    done
done

# -----------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------
num_failed=${#failed_sessions[@]}
num_ok=$(( total_sessions - num_failed ))

echo "========================================"
echo "SUMMARY"
echo "========================================"
echo "Total sessions checked : $total_sessions"
echo "Passed                 : $num_ok"
echo "Failed                 : $num_failed"
echo ""

if [ "$num_failed" -eq 0 ]; then
    echo "All sessions passed � no preprocessing failures detected."
    exit 0
fi

echo "========================================"
echo "FAILED SESSIONS"
echo "========================================"
for i in "${!failed_sessions[@]}"; do
    printf "%3d. %s\n     %s\n" $((i+1)) "${failed_sessions[$i]}" "${session_reasons[$i]}"
done
echo ""

# -----------------------------------------------------------------------
# Write output file: path TAB reasons
# Extract paths only: cut -f1 failed_sessions_axel.txt
# -----------------------------------------------------------------------
mkdir -p "$(dirname "$OUTPUT_FILE")"
> "$OUTPUT_FILE"
for i in "${!failed_sessions[@]}"; do
    printf "%s\t%s\n" "${failed_sessions[$i]}" "${session_reasons[$i]}" >> "$OUTPUT_FILE"
done

echo "========================================"
echo "Writing failed sessions to: $OUTPUT_FILE"
echo "========================================"
echo "Written $num_failed failed session(s) to:"
echo "  $OUTPUT_FILE"
echo ""
echo "To re-run spike sorting only on failed sessions:"
echo "  cut -f1 $OUTPUT_FILE > /tmp/rerun_sessions.txt"
echo "  sbatch --array=1-${num_failed}%4 slurm_spikesort_array_jed.sh"
