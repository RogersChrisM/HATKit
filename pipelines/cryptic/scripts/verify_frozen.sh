#!/usr/bin/env bash
# tests/verify_frozen.sh — assert the frozen inputs exist and record their
# hashes, so a silently-swapped input is caught. Run before a real pipeline run.
#   bash tests/verify_frozen.sh            # check + write frozen.sha256
#   bash tests/verify_frozen.sh --check    # compare against frozen.sha256
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${ROOT}/config/pipeline.config"

FROZEN=(
  "${CRYPTIC_BED}" "${CRYPTIC_FIMO_BED}" "${GAINED_165_BED}" "${WT_CUTRUN_UNION}"
  "${TREATED_JSON_FULL}" "${UNTREATED_JSON_FULL}"
)
SUMFILE="${ROOT}/tests/frozen.sha256"
MODE="${1:-write}"

miss=0
for f in "${FROZEN[@]}"; do
  [[ -f "$f" ]] || { echo "[MISSING] $f"; miss=$((miss+1)); }
done
[[ "$miss" -eq 0 ]] || { echo "verify_frozen: $miss frozen input(s) missing"; exit 1; }

if [[ "${MODE}" == "--check" && -f "${SUMFILE}" ]]; then
  echo "Checking against ${SUMFILE} ..."
  sha256sum -c "${SUMFILE}"
else
  sha256sum "${FROZEN[@]}" > "${SUMFILE}"
  echo "Wrote ${SUMFILE}:"; cat "${SUMFILE}"
fi
