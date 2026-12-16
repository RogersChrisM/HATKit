#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — shared utils from <repo>/lib
# =============================================================================
# 00_merge_bigwigs.sh
# Merge per-replicate bigWigs into per-clone mean tracks using
# deepTools bigwigAverage. Outputs written to the source assay directories
# (not the dated run dir) so they persist across pipeline runs.
#
# Produces:
#   ATAC/atac_ko51_merged.bw
#   ATAC/atac_ko56_merged.bw
#   GATA1/gata1_ko51_merged.bw
#   GATA1/gata1_ko56_merged.bw
#   NFY/nfya_ko51_merged.bw
#   NFY/nfya_ko56_merged.bw
#
# Inputs (from env via pipeline.config):
#   ATAC_KO51_BW_1/2, ATAC_KO56_BW_1/2
#   GATA1_KO51_BW_1/2, GATA1_KO56_BW_1/2
#   NFYA_KO51_BW_1/2, NFYA_KO56_BW_1/2
#   ATAC_DIR, GATA1_DIR, NFY_DIR
#   LSF_CORES_DEFAULT
#
# Invoked via: run_ko_pipeline.sh --merge-bigwigs
# NOT part of the default sequential pipeline.
# =============================================================================

set -euo pipefail

source "${HATKIT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}/lib/shell_utils.sh"

# deeptools/3.5.6 loads via conda env — add bin to PATH explicitly after module load
module load deeptools/3.5.6 2>&1 || true
export PATH="${DEEPTOOLS_BIN}:${PATH}"
if ! command -v bigwigAverage &>/dev/null; then
    echo "ERROR: bigwigAverage not found at ${DEEPTOOLS_BIN}" >&2
    exit 1
fi
echo "deeptools bin: ${DEEPTOOLS_BIN}"
echo "bigwigAverage: $(command -v bigwigAverage)"

CORES="${LSF_CORES_DEFAULT:-4}"

# ── Merge function ────────────────────────────────────────────────────────────
merge_bw() {
    local label="$1"   # e.g. atac_ko51
    local out="$2"     # full output path
    local bw1="$3"
    local bw2="$4"

    if [[ -f "${out}" ]]; then
        echo "  EXISTS: ${out} — skipping (delete to regenerate)"
        return 0
    fi

    echo "[$(date '+%H:%M:%S')] Merging ${label}..."
    echo "  rep1: ${bw1}"
    echo "  rep2: ${bw2}"

    bigwigAverage \
        -b "${bw1}" "${bw2}" \
        -o "${out}" \
        -p "${CORES}"

    echo "  Written: ${out}"
}

# ── ATAC ──────────────────────────────────────────────────────────────────────
merge_bw "atac_ko51" \
    "${ATAC_DIR}/atac_ko51_merged.bw" \
    "${ATAC_KO51_BW_1}" "${ATAC_KO51_BW_2}"

merge_bw "atac_ko56" \
    "${ATAC_DIR}/atac_ko56_merged.bw" \
    "${ATAC_KO56_BW_1}" "${ATAC_KO56_BW_2}"

# ── GATA1 ─────────────────────────────────────────────────────────────────────
merge_bw "gata1_ko51" \
    "${GATA1_DIR}/gata1_ko51_merged.bw" \
    "${GATA1_KO51_BW_1}" "${GATA1_KO51_BW_2}"

merge_bw "gata1_ko56" \
    "${GATA1_DIR}/gata1_ko56_merged.bw" \
    "${GATA1_KO56_BW_1}" "${GATA1_KO56_BW_2}"

# ── NF-YA ─────────────────────────────────────────────────────────────────────
merge_bw "nfya_ko51" \
    "${NFY_DIR}/nfya_ko51_merged.bw" \
    "${NFYA_KO51_BW_1}" "${NFYA_KO51_BW_2}"

merge_bw "nfya_ko56" \
    "${NFY_DIR}/nfya_ko56_merged.bw" \
    "${NFYA_KO56_BW_1}" "${NFYA_KO56_BW_2}"

echo ""
echo "00_merge_bigwigs complete."
echo "Add merged bigWig paths to pipeline.config before running the main pipeline."
echo ""
echo "  ATAC_KO51_MERGED=${ATAC_DIR}/atac_ko51_merged.bw"
echo "  ATAC_KO56_MERGED=${ATAC_DIR}/atac_ko56_merged.bw"
echo "  GATA1_KO51_MERGED=${GATA1_DIR}/gata1_ko51_merged.bw"
echo "  GATA1_KO56_MERGED=${GATA1_DIR}/gata1_ko56_merged.bw"
echo "  NFYA_KO51_MERGED=${NFY_DIR}/nfya_ko51_merged.bw"
echo "  NFYA_KO56_MERGED=${NFY_DIR}/nfya_ko56_merged.bw"
