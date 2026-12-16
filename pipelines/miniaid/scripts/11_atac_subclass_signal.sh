#!/usr/bin/env bash
# =============================================================================
# 11_atac_subclass_signal.sh
# ATAC signal (miniAID untreated vs treated) at WT co-occupancy subclasses.
# Fig 3 chromatin response.
#
# All logic lives in subclass_signal_lib.sh — see that file's header for what
# was wrong with the three separate copies of it. This script only declares
# WHICH bigWigs and colours to use; the class list comes from utils.py, so it
# cannot disagree with step 10's assignment.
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
log_info "11_atac_subclass_signal: output → ${OUTDIR}"

load_deeptools || exit 1
load_python || exit 1

require_merged_bw MERGED_ATAC_UNTREATED_BW
require_merged_bw MERGED_ATAC_TREATED_BW

SIG_ASSAY_LC="atac"
SIG_TITLE="ATAC"
SIG_BW=("${MERGED_ATAC_UNTREATED_BW}" "${MERGED_ATAC_TREATED_BW}")
SIG_LBL=("untreated" "treated")
SIG_COLORS=("#2166ac" "#d6604d")
SIG_CMAP="Blues"

subclass_signal_run
log_info "11_atac_subclass_signal: done"
