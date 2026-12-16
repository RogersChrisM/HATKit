#!/usr/bin/env bash
# verify_frozen.sh — pre-cluster staleness preflight for the integrative fold-in.
#
# 00_stage_validate.py is the in-run gate; this is the cheap SUBMIT-TIME gate, so
# a stale or missing freeze is caught before the job burns a cluster slot. It
# checks only what is fast and decisive: for each upstream system, does its
# freeze_manifest exist, carry reframe_stamp == EXPECT_REFRAME_STAMP, and (with
# --hash) do the listed artifacts still match their frozen sha256.
#
# Reads the SAME config vars 00 uses: EXPECT_REFRAME_STAMP and
# {WT,KO,MINIAID,DTAG}_FREEZE_MANIFEST. Exit non-zero on any stale/missing.
#
# Usage:
#   verify_frozen.sh --config <integrative pipeline.config> [--hash]
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

CONFIG="" DO_HASH=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --config) CONFIG="$2"; shift 2 ;;
        --hash)   DO_HASH=1;   shift ;;
        *) echo "Unknown arg: $1" >&2; exit 2 ;;
    esac
done
[[ -n "${CONFIG}" && -f "${CONFIG}" ]] || { echo "ERROR: --config required" >&2; exit 2; }
# shellcheck disable=SC1090
source "${CONFIG}"

EXPECT="${EXPECT_REFRAME_STAMP:-}"
GATE="${REFRAME_GATE:-on}"
if [[ "${GATE,,}" == "off" ]]; then
    echo "verify_frozen: REFRAME_GATE=off -- staleness preflight bypassed (dev only)."
    exit 0
fi
if [[ -z "${EXPECT}" ]]; then
    echo "  [FAIL] EXPECT_REFRAME_STAMP is unset -- cannot verify freezes are post-reframe." >&2
    echo "verify_frozen: FAILED"; exit 1
fi

echo "== verify_frozen: staleness preflight =="
echo "   expected reframe_stamp: ${EXPECT}"
echo

fails=0
manifest_stamp() { grep -m1 -iE '^#\s*reframe_stamp:' "$1" 2>/dev/null | sed -E 's/^#\s*reframe_stamp:\s*//I'; }

check_hashes() {  # manifest -> verify each listed artifact still matches
    local man="$1" bad=0 path sha cur
    while IFS=$'\t' read -r _role path sha _n; do
        [[ "${_role}" == "role" || "${_role}" == \#* || -z "${path}" ]] && continue
        if [[ ! -f "${path}" ]]; then
            echo "      [FAIL] listed artifact missing: ${path}"; bad=1; continue
        fi
        cur="$(sha256sum "${path}" | cut -d' ' -f1)"
        if [[ "${cur}" != "${sha}" ]]; then
            echo "      [FAIL] edited since freeze: ${path##*/} (frozen ${sha:0:12}.., now ${cur:0:12}..)"; bad=1
        fi
    done < "${man}"
    return "${bad}"
}

for sysname in WT KO MINIAID DTAG; do
    var="${sysname}_FREEZE_MANIFEST"
    man="${!var:-}"
    printf '  %-8s ' "${sysname}"
    if [[ -z "${man}" ]]; then
        echo "[FAIL] ${var} unset"; fails=$((fails+1)); continue
    fi
    if [[ ! -f "${man}" ]]; then
        echo "[FAIL] manifest not found: ${man}"; fails=$((fails+1)); continue
    fi
    stamp="$(manifest_stamp "${man}")"
    if [[ "${stamp}" != "${EXPECT}" ]]; then
        echo "[FAIL] STALE: reframe_stamp '${stamp}' != expected '${EXPECT}'"; fails=$((fails+1)); continue
    fi
    if [[ "${DO_HASH}" -eq 1 ]]; then
        if check_hashes "${man}"; then
            echo "[ok] stamp + hashes match"
        else
            echo "  [FAIL] ${sysname}: artifact hash mismatch (above)"; fails=$((fails+1))
        fi
    else
        echo "[ok] stamp matches (${stamp})"
    fi
done

echo
if [[ "${fails}" -ne 0 ]]; then
    echo "verify_frozen: FAILED (${fails}) -- re-freeze the stale system(s) under the reframe before submitting."
    exit 1
fi
echo "verify_frozen: PASSED -- all upstream freezes are post-reframe."
exit 0
