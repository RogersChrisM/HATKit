#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — shared utils from <repo>/lib
# =============================================================================
# 02_signal_at_peaks.sh
# deepTools multiBigwigSummary at all KO and WT consensus peaks.
# Produces per-assay signal matrices used by step 03 (replicate QC).
#
# Inputs (from env via pipeline.config):
#   All *_BW_* bigWig paths
#   All *_CONSENSUS peak BED paths
#   WT_ATAC_BW_1/2, WT_GATA1_BW_1/2, WT_NFYA_BW_1/2
#
# Outputs (to STEP_OUT_DIR):
#   <assay>_signal_matrix.npz   — deepTools compressed matrix
#   <assay>_signal_matrix.tab   — tab-delimited signal values
# =============================================================================

set -euo pipefail

source "${HATKIT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}/lib/shell_utils.sh"

OUT="${STEP_OUT_DIR}"
mkdir -p "${OUT}"

CORES="${LSF_CORES_DEFAULT:-4}"

# ── Build union peak universes FIRST (before the deeptools conda env loads) ───
# Rationale: using one clone's consensus as the universe makes replicate QC
# circular — that clone is scored at its own peaks while the others are scored
# largely at background. With GATA1 (KO51 96k vs KO56 25k) that asymmetry alone
# manufactures an apparent quality gap. The union of KO51 u KO56 u WT is
# symmetric: no genotype is privileged.
#
# Done before `module load deeptools` because that module activates a conda env
# which can shadow the working bedtools the wrapper resolved (the miniconda
# build has a GLIBCXX_3.4.29 mismatch).
if ! command -v bedtools &>/dev/null; then
    echo "ERROR: bedtools not on PATH (wrapper should have resolved one)" >&2
    exit 1
fi
echo "bedtools: $(command -v bedtools)  ($(bedtools --version 2>/dev/null))"

# NF-YA-INCLUSIVE output -> ${OUT}/nfya/ ; NF-YA-EXCLUSIVE stays in ${OUT}.
# Step 03 mirrors this when reading, so the two must change together.
out_dir_for() {
    case "$1" in
        nfya) mkdir -p "${OUT}/nfya"; printf '%s\n' "${OUT}/nfya" ;;
        *)    printf '%s\n' "${OUT}" ;;
    esac
}

UNIVERSE_PATH=""
build_union() {
    # $1 = label; remaining args = consensus BEDs to union
    local label="$1"; shift
    local o; o="$(out_dir_for "${label}")"
    UNIVERSE_PATH="${o}/${label}_union_universe.bed"
    if [[ -f "${UNIVERSE_PATH}" ]]; then
        echo "  CHECKPOINT: ${label} union universe exists — skipping"
        return 0
    fi
    local n_files=$#
    echo "[$(date '+%H:%M:%S')] Building ${label} union universe from ${n_files} peak sets..."
    local f
    for f in "$@"; do
        if [[ ! -f "${f}" ]]; then
            echo "ERROR: ${label} union input missing: ${f}" >&2
            exit 1
        fi
        echo "    $(wc -l < "${f}") peaks  ${f##*/}"
    done
    cat "$@" | cut -f1,2,3 | sort -k1,1 -k2,2n \
        | bedtools merge -i - > "${UNIVERSE_PATH}"
    echo "  ${label} union: $(wc -l < "${UNIVERSE_PATH}") regions"
}

build_union "atac"  "${ATAC_KO51_CONSENSUS}"  "${ATAC_KO56_CONSENSUS}"  "${WT_ATAC_CONSENSUS}"
ATAC_UNIVERSE="${UNIVERSE_PATH}"
build_union "gata1" "${GATA1_KO51_CONSENSUS}" "${GATA1_KO56_CONSENSUS}" "${WT_GATA1_CONSENSUS}"
GATA1_UNIVERSE="${UNIVERSE_PATH}"
build_union "nfya"  "${NFYA_KO51_CONSENSUS}"  "${NFYA_KO56_CONSENSUS}"  "${WT_NFYA_CONSENSUS}"
NFYA_UNIVERSE="${UNIVERSE_PATH}"

# ── Now load deeptools (conda env) ───────────────────────────────────────────
module load deeptools/3.5.6 2>&1 || true
export PATH="${DEEPTOOLS_BIN}:${PATH}"
if ! command -v multiBigwigSummary &>/dev/null; then
    echo "ERROR: multiBigwigSummary not found at ${DEEPTOOLS_BIN}" >&2
    exit 1
fi
echo "deeptools bin: ${DEEPTOOLS_BIN}"
echo "multiBigwigSummary: $(command -v multiBigwigSummary)"

# ── Signal matrix function ────────────────────────────────────────────────────
signal_at_peaks() {
    local label="$1"     # e.g. atac
    local peaks="$2"     # consensus BED (used as regions)
    shift 2
    local bigwigs=("$@") # all bigWigs to include

    local n_bw="${#bigwigs[@]}"
    local o; o="$(out_dir_for "${label}")"
    echo "[$(date '+%H:%M:%S')] ${label}: signal at $(wc -l < "${peaks}") peaks across ${n_bw} bigWigs -> ${o}"

    multiBigwigSummary BED-file \
        --BED          "${peaks}" \
        --bwfiles      "${bigwigs[@]}" \
        --outFileName  "${o}/${label}_signal_matrix.npz" \
        --outRawCounts "${o}/${label}_signal_matrix.tab" \
        --numberOfProcessors "${CORES}" \
        --verbose

    echo "  Written: ${OUT}/${label}_signal_matrix.tab"
}

# ── ATAC: KO51 rep1/2, KO56 rep1/2, WT rep1/2 at ATAC union universe ────────
# Universe = KO51 u KO56 u WT consensus (symmetric; see build_union rationale)
signal_at_peaks "atac" \
    "${ATAC_UNIVERSE}" \
    "${ATAC_KO51_BW_1}" \
    "${ATAC_KO51_BW_2}" \
    "${ATAC_KO56_BW_1}" \
    "${ATAC_KO56_BW_2}" \
    "${WT_ATAC_BW_1}" \
    "${WT_ATAC_BW_2}"

# ── GATA1: KO51 rep1/2, KO56 rep1/2, WT rep1/2 at GATA1 union universe ──────
signal_at_peaks "gata1" \
    "${GATA1_UNIVERSE}" \
    "${GATA1_KO51_BW_1}" \
    "${GATA1_KO51_BW_2}" \
    "${GATA1_KO56_BW_1}" \
    "${GATA1_KO56_BW_2}" \
    "${WT_GATA1_BW_1}" \
    "${WT_GATA1_BW_2}"

# ── NF-YA: KO51 rep1/2, KO56 rep1/2, WT rep1/2 at NF-YA union universe ──────
signal_at_peaks "nfya" \
    "${NFYA_UNIVERSE}" \
    "${NFYA_KO51_BW_1}" \
    "${NFYA_KO51_BW_2}" \
    "${NFYA_KO56_BW_1}" \
    "${NFYA_KO56_BW_2}" \
    "${WT_NFYA_BW_1}" \
    "${WT_NFYA_BW_2}"

echo ""
echo "02_signal_at_peaks complete. Outputs in ${OUT}"
