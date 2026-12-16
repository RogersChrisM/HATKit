#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — shared utils from <repo>/lib
# =============================================================================
# encode_entex_download_liftover.sh
#
# Downloads replicated ATAC-seq peak files from ENCODE for a list of
# experiment accessions, then lifts over from GRCh38 to hg19.
#
# Usage:
#   bash encode_entex_download_liftover.sh \
#       --accessions accessions.txt \
#       --chain     hg38ToHg19.over.chain.gz \
#       --outdir    entex_peaks_hg19
#
# Accessions file: one ENCODE experiment accession per line, with optional
# tissue label in a second tab-separated column, e.g.:
#   ENCSR868FGK    liver
#   ENCSR123ABC    lung
#   ENCSR456DEF    heart
#
# If no label is provided, the accession is used as the filename stem.
#
# Dependencies: curl, liftOver (UCSC)
# =============================================================================

set -euo pipefail

# ---------------------------------------------------------------------------
# Source utils and load dependencies
# ---------------------------------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
UTILS="${HATKIT_ROOT:-$(cd "${SCRIPT_DIR}/../../.." && pwd)}/lib/shell_utils.sh"
if [[ ! -f "${UTILS}" ]]; then
    echo "[ERROR] utils.sh not found at ${UTILS}" >&2
    exit 1
fi
source "${UTILS}"
# NOTE: intentionally NO `module purge` here. The wrapper pre-loads modules
# (and step 05 loads a conda env for deeptools); purging unloads conda3, whose
# unload hook runs `conda deactivate` and fails ("Run 'conda init' before ...").
# ucsc is already loaded by the wrapper; this is a self-contained re-load.
module load ucsc
if ! command -v liftOver &>/dev/null; then
    echo "[ERROR] liftOver not found in PATH after loading ucsc module" >&2
    exit 1
fi
echo "[INFO] liftOver loaded: $(which liftOver)"

# ---------------------------------------------------------------------------
# Defaults
# ---------------------------------------------------------------------------
ACCESSIONS_FILE=""
CHAIN_FILE=""
OUTDIR="entex_peaks_hg19"
ENCODE_BASE="https://www.encodeproject.org"
MIN_MATCH=0.95       # liftOver minimum match ratio (default 0.95 = 95%)

# ---------------------------------------------------------------------------
# Parse arguments
# ---------------------------------------------------------------------------
usage() {
    grep "^#" "$0" | grep -v "^#!/" | sed 's/^# \{0,3\}//'
    exit 0
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --accessions) ACCESSIONS_FILE="$2"; shift 2 ;;
        --chain)      CHAIN_FILE="$2";      shift 2 ;;
        --outdir)     OUTDIR="$2";          shift 2 ;;
        --min-match)  MIN_MATCH="$2";       shift 2 ;;
        -h|--help)    usage ;;
        *) echo "[ERROR] Unknown argument: $1" >&2; exit 1 ;;
    esac
done

# ---------------------------------------------------------------------------
# Validate inputs
# ---------------------------------------------------------------------------
if [[ -z "${ACCESSIONS_FILE}" ]]; then
    echo "[ERROR] --accessions is required" >&2; exit 1
fi
if [[ -z "${CHAIN_FILE}" ]]; then
    echo "[ERROR] --chain is required" >&2; exit 1
fi
if [[ ! -f "${ACCESSIONS_FILE}" ]]; then
    echo "[ERROR] Accessions file not found: ${ACCESSIONS_FILE}" >&2; exit 1
fi
if [[ ! -f "${CHAIN_FILE}" ]]; then
    echo "[ERROR] Chain file not found: ${CHAIN_FILE}" >&2
    echo "        Download with:" >&2
    echo "        wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz" >&2
    exit 1
fi

mkdir -p "${OUTDIR}/grch38" "${OUTDIR}/hg19" "${OUTDIR}/unmapped" "${OUTDIR}/logs"

# ---------------------------------------------------------------------------
# Helper: query ENCODE API for the replicated peak file of an experiment
# Priority order: IDR thresholded peaks > overlap replicated peaks
# Returns the download URL or empty string if not found
# ---------------------------------------------------------------------------
get_peak_url() {
    local accession="$1"
    local api_url="${ENCODE_BASE}/experiments/${accession}/?format=json&frame=embedded"

    # Write the Python helper to a temp file
    local py_script
    py_script=$(mktemp /tmp/encode_parse_XXXXXX.py)
    cat > "${py_script}" <<'PYEOF'
import sys, json

accession = sys.argv[1]
base = sys.argv[2]
json_file = sys.argv[3]

with open(json_file) as fh:
    data = json.load(fh)

files = data.get("files", [])

candidates = []
for f in files:
    if f.get("file_format") != "bed":
        continue
    if f.get("file_format_type") not in ("narrowPeak", "broadPeak"):
        continue
    if f.get("assembly") != "GRCh38":
        continue
    if f.get("status") != "released":
        continue
    output_type = f.get("output_type", "")
    if "IDR thresholded peaks" in output_type:
        score = 0
    elif "replicated peaks" in output_type or "overlap" in output_type.lower():
        score = 1
    else:
        continue
    candidates.append((score, f.get("href", "")))

if not candidates:
    sys.exit(0)

candidates.sort(key=lambda x: x[0])
print(base + candidates[0][1])
PYEOF

    # Fetch JSON to a temp file
    local json_file
    json_file=$(mktemp /tmp/encode_json_XXXXXX.json)

    if ! curl -s --retry 3 --retry-delay 2 "${api_url}" -o "${json_file}"; then
        echo "[WARN] curl failed for ${accession}" >&2
        rm -f "${py_script}" "${json_file}"
        echo ""
        return
    fi

    local url
    url=$(python3 "${py_script}" "${accession}" "${ENCODE_BASE}" "${json_file}")
    local exit_code=$?

    rm -f "${py_script}" "${json_file}"

    if [[ ${exit_code} -ne 0 ]]; then
        echo "[WARN] Python parsing failed for ${accession}" >&2
        echo ""
        return
    fi

    echo "${url}"
}

# ---------------------------------------------------------------------------
# Main loop
# ---------------------------------------------------------------------------
TOTAL=0
SUCCESS=0
FAILED=0

while IFS=$'\t' read -r accession label || [[ -n "${accession}" ]]; do
    # Skip blank lines and comments
    [[ -z "${accession}" || "${accession}" == \#* ]] && continue

    # Default label to accession if not provided
    label="${label:-${accession}}"
    # Sanitise label for use in filenames
    label=$(echo "${label}" | tr ' /' '__')

    TOTAL=$((TOTAL + 1))
    echo ""
    echo "[$(date '+%H:%M:%S')] Processing: ${accession} (${label})"

    # --- Download ---
    grch38_raw="${OUTDIR}/grch38/${label}_${accession}.narrowPeak.gz"
    grch38_bed="${OUTDIR}/grch38/${label}_${accession}.bed"

    if [[ -f "${grch38_bed}" ]]; then
        echo "  [SKIP] GRCh38 BED already exists: ${grch38_bed}"
    else
        echo "  [API ] Querying ENCODE for peak file..."
        peak_url=$(get_peak_url "${accession}")

        if [[ -z "${peak_url}" ]]; then
            echo "  [FAIL] No suitable replicated peak file found for ${accession}" >&2
            echo "${accession}	${label}	NO_PEAK_FILE_FOUND" >> "${OUTDIR}/logs/failed.tsv"
            FAILED=$((FAILED + 1))
            continue
        fi

        echo "  [DL  ] ${peak_url}"
        curl -sL --retry 3 --retry-delay 5 \
            -o "${grch38_raw}" \
            "${peak_url}" || {
            echo "  [FAIL] Download failed for ${accession}" >&2
            echo "${accession}	${label}	DOWNLOAD_FAILED" >> "${OUTDIR}/logs/failed.tsv"
            FAILED=$((FAILED + 1))
            continue
        }

        # Decompress if gzipped, extract first 3 columns as BED
        if file "${grch38_raw}" | grep -q gzip; then
            zcat "${grch38_raw}" | cut -f1-3 > "${grch38_bed}"
        else
            cut -f1-3 "${grch38_raw}" > "${grch38_bed}"
        fi

        n_grch38=$(wc -l < "${grch38_bed}")
        echo "  [OK  ] GRCh38 peaks: ${n_grch38}"
    fi

    # --- LiftOver GRCh38 → hg19 ---
    hg19_bed="${OUTDIR}/hg19/${label}_${accession}_hg19.bed"
    unmapped="${OUTDIR}/unmapped/${label}_${accession}_unmapped.bed"

    if [[ -f "${hg19_bed}" ]]; then
        echo "  [SKIP] hg19 BED already exists: ${hg19_bed}"
    else
        echo "  [LIFT] Running liftOver GRCh38 → hg19..."
        liftOver \
            "${grch38_bed}" \
            "${CHAIN_FILE}" \
            "${hg19_bed}" \
            "${unmapped}" \
            -minMatch="${MIN_MATCH}" || {
            echo "  [FAIL] liftOver failed for ${accession}" >&2
            echo "${accession}	${label}	LIFTOVER_FAILED" >> "${OUTDIR}/logs/failed.tsv"
            FAILED=$((FAILED + 1))
            continue
        }

        n_grch38=$(wc -l < "${grch38_bed}")
        n_hg19=$(wc -l < "${hg19_bed}")
        n_unmapped=$(grep -c "^[^#]" "${unmapped}" 2>/dev/null || echo 0)
        pct_retained=$(awk "BEGIN {printf \"%.1f\", ${n_hg19}/${n_grch38}*100}")

        echo "  [OK  ] hg19 peaks: ${n_hg19} / ${n_grch38} retained (${pct_retained}%)"
        if [[ "${n_unmapped}" -gt 0 ]]; then
            echo "  [WARN] ${n_unmapped} regions unmapped — see ${unmapped}"
        fi

        # Log summary
        echo -e "${accession}\t${label}\t${n_grch38}\t${n_hg19}\t${n_unmapped}\t${pct_retained}" \
            >> "${OUTDIR}/logs/liftover_summary.tsv"
    fi

    SUCCESS=$((SUCCESS + 1))

done < "${ACCESSIONS_FILE}"

# ---------------------------------------------------------------------------
# Summary header (write if file was just created)
# ---------------------------------------------------------------------------
SUMMARY="${OUTDIR}/logs/liftover_summary.tsv"
if [[ -f "${SUMMARY}" ]] && ! grep -q "^accession" "${SUMMARY}" 2>/dev/null; then
    # Prepend header
    tmp=$(mktemp)
    echo -e "accession\tlabel\tpeaks_grch38\tpeaks_hg19\tunmapped\tpct_retained" \
        | cat - "${SUMMARY}" > "${tmp}" && mv "${tmp}" "${SUMMARY}"
fi

echo ""
echo "========================================"
echo " Done: ${TOTAL} accessions processed"
echo "  Success : ${SUCCESS}"
echo "  Failed  : ${FAILED}"
echo "  hg19 peaks : ${OUTDIR}/hg19/"
echo "  Summary    : ${OUTDIR}/logs/liftover_summary.tsv"
if [[ "${FAILED}" -gt 0 ]]; then
    echo "  Failures   : ${OUTDIR}/logs/failed.tsv"
fi
echo "========================================"
