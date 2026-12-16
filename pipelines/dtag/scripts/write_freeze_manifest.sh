#!/usr/bin/env bash
# write_freeze_manifest.sh — emit a conformant freeze_manifest.tsv for one
# frozen pipeline. Called by each pipeline's freeze step (WT/KO/miniAID/dTAG)
# AFTER its frozen artifacts are written.
#
# The manifest is what 00_stage_validate.py and verify_frozen.sh consume to
# enforce the staleness gate. Format (07_freeze.py's row shape + a stamp header):
#     # reframe_stamp: <derived stamp>
#     # reframe_params: <human-readable param string>
#     # written: <iso8601>
#     role<TAB>path<TAB>sha256<TAB>n_lines
#     <role> <abs path> <sha256> <data-row count>
#
# The artifacts to hash are the pipeline's FROZEN OUTPUTS that downstream
# consumes, declared in pipeline.config as FREEZE_ARTIFACTS: a whitespace- or
# newline-separated list of `role=CONFIG_VAR` entries, where CONFIG_VAR holds the
# absolute path. Example (dTAG):
#     FREEZE_ARTIFACTS="
#       dtag_gained=DTAG_GAINED
#       dtag_lost=DTAG_LOST
#       dtag_bcl11a_stringent=DTAG_BCL11A_STRINGENT
#     "
#
# Usage:
#   write_freeze_manifest.sh --config <pipeline.config> --out <freeze_dir> \
#       [--artifacts "role=VAR role=VAR ..."]
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

CONFIG="" OUT="" ARTIFACTS_CLI=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --config)    CONFIG="$2";        shift 2 ;;
        --out)       OUT="$2";           shift 2 ;;
        --artifacts) ARTIFACTS_CLI="$2"; shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 2 ;;
    esac
done
[[ -n "${CONFIG}" && -f "${CONFIG}" ]] || { echo "ERROR: --config <pipeline.config> required" >&2; exit 2; }
[[ -n "${OUT}" ]] || { echo "ERROR: --out <freeze_dir> required" >&2; exit 2; }
mkdir -p "${OUT}"

# shellcheck disable=SC1090
source "${CONFIG}"
# reframe_stamp.sh sits next to this script (shared helper)
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/reframe_stamp.sh"

STAMP="$(derive_reframe_stamp)"
PARAMS="$(reframe_param_string)"
NOW="$(date +"%Y-%m-%dT%H:%M:%S%z")"

# resolve the artifact list: CLI overrides config
ARTIFACTS="${ARTIFACTS_CLI:-${FREEZE_ARTIFACTS:-}}"
[[ -n "${ARTIFACTS}" ]] || { echo "ERROR: no FREEZE_ARTIFACTS declared (config) or --artifacts given" >&2; exit 2; }

MANIFEST="${OUT}/freeze_manifest.tsv"
n_data_rows() { grep -cvE '^(#|$)' "$1" 2>/dev/null || echo 0; }

missing=0
{
    echo "# reframe_stamp: ${STAMP}"
    echo "# reframe_params: ${PARAMS}"
    echo "# written: ${NOW}"
    printf 'role\tpath\tsha256\tn_lines\n'
    for entry in ${ARTIFACTS}; do
        role="${entry%%=*}"
        var="${entry#*=}"
        path="${!var:-}"
        if [[ -z "${path}" ]]; then
            echo "  [FAIL] artifact '${role}': config var \$${var} is unset" >&2
            missing=1; continue
        fi
        if [[ ! -f "${path}" ]]; then
            echo "  [FAIL] artifact '${role}': not found: ${path}" >&2
            missing=1; continue
        fi
        sha="$(sha256sum "${path}" | cut -d' ' -f1)"
        printf '%s\t%s\t%s\t%s\n' "${role}" "$(readlink -f "${path}")" "${sha}" "$(n_data_rows "${path}")"
    done
} > "${MANIFEST}"

if [[ "${missing}" -ne 0 ]]; then
    echo "ERROR: freeze manifest incomplete -- some artifacts missing/unset (see above)." >&2
    echo "  wrote partial: ${MANIFEST}" >&2
    exit 1
fi

echo "freeze manifest written: ${MANIFEST}"
echo "  reframe_stamp: ${STAMP}   (${PARAMS})"
echo "  artifacts: $(grep -vE '^#' "${MANIFEST}" | tail -n +2 | grep -c .)"
