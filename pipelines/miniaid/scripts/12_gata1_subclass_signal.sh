#!/usr/bin/env bash
# =============================================================================
# 12_gata1_subclass_signal.sh
# GATA1 ChIP signal (miniAID untreated vs treated, plus WT reference) at WT
# co-occupancy subclasses. Primary redistribution analysis.
#
# All logic lives in subclass_signal_lib.sh — see that file's header.
# The WT bigWig now comes from the exported WT_GATA1_MERGED_BW rather than a
# hardcoded ${WT_DATA_DIR}/GATA1/gata1_merged.bw, so a config edit takes effect.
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
log_info "12_gata1_subclass_signal: output → ${OUTDIR}"

load_deeptools || exit 1
load_python || exit 1

require_merged_bw MERGED_GATA1_UNTREATED_BW
require_merged_bw MERGED_GATA1_TREATED_BW

SIG_ASSAY_LC="gata1"
SIG_TITLE="GATA1 ChIP"
SIG_BW=("${MERGED_GATA1_UNTREATED_BW}" "${MERGED_GATA1_TREATED_BW}")
SIG_LBL=("GATA1_untreated" "GATA1_treated")
SIG_COLORS=("#2166ac" "#d6604d")
SIG_CMAP="RdBu_r"

# WT reference is optional; colours stay parallel to the bigWig list.
if [[ -n "${WT_GATA1_MERGED_BW:-}" && -f "${WT_GATA1_MERGED_BW}" ]]; then
    SIG_BW+=("${WT_GATA1_MERGED_BW}")
    SIG_LBL+=("GATA1_WT")
    SIG_COLORS+=("#636363")
    log_info "  WT reference: ${WT_GATA1_MERGED_BW}"
else
    log_warn "  WT GATA1 merged bigWig not available — plotting miniAID only"
fi

subclass_signal_run
log_info "12_gata1_subclass_signal: done"
