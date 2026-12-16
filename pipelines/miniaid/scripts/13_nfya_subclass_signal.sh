#!/usr/bin/env bash
# =============================================================================
# 13_nfya_subclass_signal.sh
# NF-YA ChIP signal (miniAID untreated vs treated, plus WT reference) at WT
# co-occupancy subclasses. Parallel to step 12 for the NF-YA assay.
#
# All logic lives in subclass_signal_lib.sh — see that file's header.
# The WT bigWig now comes from the exported WT_NFY_MERGED_BW rather than a
# hardcoded ${WT_DATA_DIR}/NFY/nfy_merged.bw, so a config edit takes effect.
#
# Args:
#   1: MERGE_BW_ENV      step 01 env file
#   2: OUTDIR
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
_SUBCLASS_LIB_DIR="${SCRIPT_DIR}"
source "${SCRIPT_DIR}/utils.sh"
source "${SCRIPT_DIR}/subclass_signal_lib.sh"
module purge &>/dev/null || true

MERGE_BW_ENV="${1:?MERGE_BW_ENV (step 01 env file) required}"
OUTDIR="${2:?OUTDIR required}"

require_file "${MERGE_BW_ENV}" "step 01 merged bigWig env file"
# shellcheck source=/dev/null
source "${MERGE_BW_ENV}"

mkdir -p "${OUTDIR}"
log_info "13_nfya_subclass_signal: output → ${OUTDIR}"

load_deeptools || exit 1
load_python || exit 1

require_merged_bw MERGED_NFY_UNTREATED_BW
require_merged_bw MERGED_NFY_TREATED_BW

SIG_ASSAY_LC="nfy"
SIG_TITLE="NF-YA ChIP"
SIG_BW=("${MERGED_NFY_UNTREATED_BW}" "${MERGED_NFY_TREATED_BW}")
SIG_LBL=("NFY_untreated" "NFY_treated")
SIG_COLORS=("#2166ac" "#d6604d")
SIG_CMAP="PuRd"

# WT reference is optional; colours stay parallel to the bigWig list.
if [[ -n "${WT_NFY_MERGED_BW:-}" && -f "${WT_NFY_MERGED_BW}" ]]; then
    SIG_BW+=("${WT_NFY_MERGED_BW}")
    SIG_LBL+=("NFY_WT")
    SIG_COLORS+=("#636363")
    log_info "  WT reference: ${WT_NFY_MERGED_BW}"
else
    log_warn "  WT NF-YA merged bigWig not available — plotting miniAID only"
fi

subclass_signal_run
log_info "13_nfya_subclass_signal: done"
