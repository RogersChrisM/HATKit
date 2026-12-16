#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — shared utils from <repo>/lib
# =============================================================================
# 04_atac_subclass_signal.sh
# deepTools computeMatrix (reference-point, summit) + plotHeatmap/plotProfile
# for KO51 and KO56 ATAC signal at each WT subclass.
#
# Checkpoint: skips any subclass whose _matrix.gz already exists.
# Combined matrix disabled (too memory-intensive — use per-subclass outputs).
# =============================================================================

set -euo pipefail

source "${HATKIT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}/lib/shell_utils.sh"

module load deeptools/3.5.6 2>&1 || true
export PATH="${DEEPTOOLS_BIN}:${PATH}"
if ! command -v computeMatrix &>/dev/null; then
    echo "ERROR: computeMatrix not found at ${DEEPTOOLS_BIN}" >&2
    exit 1
fi
echo "computeMatrix: $(command -v computeMatrix)"

OUT="${STEP_OUT_DIR}"
mkdir -p "${OUT}/per_subclass"

# NF-YA partitioning: every subclass is still COMPUTED (nothing is discarded, so
# NF-YA can be reinstated without regenerating anything), but NF-YA-DEFINED
# subclasses are written to per_subclass/nfya/ so the primary BCL11A x GATA1
# deliverable is unambiguous. bcl11a_gata1 / bcl11a_only / gata1_only /
# atac_only carry no NF-YA information and stay in per_subclass/.
mkdir -p "${OUT}/per_subclass/nfya"

sub_out_dir() {
    case "$1" in
        bcl11a_gata1_nfya|bcl11a_nfya|gata1_nfya|nfya_only)
            printf '%s\n' "${OUT}/per_subclass/nfya" ;;
        *)  printf '%s\n' "${OUT}/per_subclass" ;;
    esac
}

UPSTREAM="${COMPUTE_MATRIX_UPSTREAM:-2000}"
DOWNSTREAM="${COMPUTE_MATRIX_DOWNSTREAM:-2000}"
BINSIZE="${COMPUTE_MATRIX_BINSIZE:-10}"
CORES="${LSF_CORES_DEFAULT:-4}"

SAMPLE_LABELS="KO51_rep1 KO51_rep2 KO56_rep1 KO56_rep2 WT_rep1 WT_rep2"

ALL_BWS=(
    "${ATAC_KO51_BW_1}"
    "${ATAC_KO51_BW_2}"
    "${ATAC_KO56_BW_1}"
    "${ATAC_KO56_BW_2}"
    "${WT_ATAC_BW_1}"
    "${WT_ATAC_BW_2}"
)

declare -A SUBCLASS_BEDS=(
    [bcl11a_gata1_nfya]="${WT_BCL11A_GATA1_NFYA}"
    [bcl11a_gata1]="${WT_BCL11A_GATA1}"
    [bcl11a_nfya]="${WT_BCL11A_NFYA}"
    [gata1_nfya]="${WT_GATA1_NFYA}"
    [bcl11a_only]="${WT_BCL11A_ONLY}"
    [gata1_only]="${WT_GATA1_ONLY}"
    [nfya_only]="${WT_NFYA_ONLY}"
    [atac_only]="${WT_ATAC_ONLY}"
)

for subclass in bcl11a_gata1_nfya bcl11a_gata1 bcl11a_nfya gata1_nfya \
                bcl11a_only gata1_only nfya_only atac_only; do

    bed="${SUBCLASS_BEDS[$subclass]}"
    sdir="$(sub_out_dir "${subclass}")"
    matrix="${sdir}/${subclass}_matrix.gz"

    if [[ ! -f "${bed}" ]]; then
        echo "  WARNING: ${subclass} BED not found — skipping"
        continue
    fi

    # Checkpoint: skip if matrix already exists
    if [[ -f "${matrix}" ]]; then
        echo "  CHECKPOINT: ${subclass} matrix exists — skipping computeMatrix"
    else
        n_peaks="$(wc -l < "${bed}")"
        echo "[$(date '+%H:%M:%S')] ${subclass}: ${n_peaks} peaks..."

        computeMatrix reference-point \
            --referencePoint center \
            --scoreFileName "${ALL_BWS[@]}" \
            --regionsFileName "${bed}" \
            --outFileName "${matrix}" \
            --upstream "${UPSTREAM}" \
            --downstream "${DOWNSTREAM}" \
            --binSize "${BINSIZE}" \
            --numberOfProcessors "${CORES}" \
            --skipZeros \
            --missingDataAsZero
    fi

    # Checkpoint: skip plots if they already exist
    profile_out="${sdir}/${subclass}_profile.pdf"
    heatmap_out="${sdir}/${subclass}_heatmap.pdf"

    if [[ -f "${profile_out}" ]]; then
        echo "  CHECKPOINT: ${subclass} profile exists — skipping plotProfile"
    else
        plotProfile \
            --matrixFile "${matrix}" \
            --outFileName "${profile_out}" \
            --samplesLabel ${SAMPLE_LABELS} \
            --regionsLabel "${subclass}" \
            --plotTitle "ATAC signal at ${subclass}" \
            --colors "#d64e12" "#d64e12" "#e8a020" "#e8a020" "#2c2c2c" "#2c2c2c" \
            --perGroup
    fi

    if [[ -f "${heatmap_out}" ]]; then
        echo "  CHECKPOINT: ${subclass} heatmap exists — skipping plotHeatmap"
    else
        plotHeatmap \
            --matrixFile "${matrix}" \
            --outFileName "${heatmap_out}" \
            --samplesLabel ${SAMPLE_LABELS} \
            --regionsLabel "${subclass}" \
            --plotTitle "ATAC signal at ${subclass}" \
            --colorMap RdYlBu_r \
            --zMin 0 \
            --whatToShow "heatmap and colorbar" \
            --heatmapHeight 8 \
            --heatmapWidth 6
    fi

    echo "  Done: ${subclass}"
done

echo ""
echo "04_atac_subclass_signal complete. Outputs in ${OUT}"
