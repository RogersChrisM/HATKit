#!/usr/bin/env bash
# =============================================================================
# 05b_anchor_heatmap.sh — anchor 3-assay heatmap over the BCL11A+GATA1 set (§3.4)
#
# The missing anchor figure: at the co-localized BCL11A+GATA1 subclass (the
# ~7,722 anchor peaks), show ATAC, BCL11A, and GATA1 signal side by side in one
# sorted heatmap, so the reader sees the three signals co-registered at the
# shared regulatory elements that define the co-occupancy story.
#
# Method: ONE computeMatrix reference-point call with THREE --scoreFileName
# bigWigs (ATAC, BCL11A, GATA1) over ONE --regionsFileName (bcl11a_gata1.bed).
# deepTools produces a matrix with three sample panels over the same regions;
# plotHeatmap draws them side by side, all sharing one region sort order so
# rows are comparable across panels.
#
# Sort: rows sorted by ATAC signal (descending) by default — ATAC is the
# universe-defining accessibility signal, so sorting by it lets the reader see
# how BCL11A and GATA1 occupancy track accessibility. Override with SORT_ASSAY.
#
# Uses the SAME merged bigWigs and refpoint geometry as 03_metaplots_heatmaps
# (center, ±2kb, binSize 10).
#
# Inputs (from env): RUN_DIR, SAMPLES_TSV, INVOCATION_DIR, DEEPTOOLS_VERSION,
#                    LSF_CORES_DEFAULT
#   Optional: SORT_ASSAY (atac|bcl11a|gata1; default atac)
#   Merged bigWigs: <bw_dir>/<assay_lower>_merged.bw for ATAC, BCL11A, GATA1
#   Anchor BED:     ${RUN_DIR}/04_subclasses/bcl11a_gata1.bed
#
# Outputs -> ${RUN_DIR}/05b_anchor_heatmap/
#   anchor_3assay_matrix.gz
#   anchor_3assay_heatmap.png / .svg      (3-panel sorted heatmap)
#   anchor_3assay_metaplot.png / .svg     (3-line summary profile)
#
# Depends on: 00_merge_bigwigs, 04_cooccupancy_intersections
# NON-LOAD-BEARING (figure output; nothing downstream consumes it).
#
# Creation Date: 2026-08-03
# =============================================================================

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPTS_DIR}/utils.sh"
command -v module &>/dev/null && module purge
load_dependency "${DEEPTOOLS_VERSION:-deeptools/3.5.4}"

OUT_DIR="${RUN_DIR}/05b_anchor_heatmap"
mkdir -p "$OUT_DIR"

ANCHOR_BED="${RUN_DIR}/04_subclasses/bcl11a_gata1.bed"
SORT_ASSAY="${SORT_ASSAY:-atac}"

if [[ ! -s "$ANCHOR_BED" ]]; then
    log_error "05b_anchor_heatmap: anchor BED missing/empty: ${ANCHOR_BED}"
    log_error "  This step consumes the 4-class NF-YA-exclusive primary bcl11a_gata1 set from step 04."
    exit 1
fi

# ---------------------------------------------------------------------------
# Resolve merged bigWigs for ATAC, BCL11A, GATA1 (03's naming convention).
# ---------------------------------------------------------------------------
header=$(head -n1 "$SAMPLES_TSV")
assay_col=$(echo "$header" | tr '\t' '\n' | grep -n '^assay$' | cut -d: -f1 || true)
bw_col=$(echo "$header"    | tr '\t' '\n' | grep -n '^bw$'    | cut -d: -f1 || true)
if [[ -z "$assay_col" || -z "$bw_col" ]]; then
    log_error "05b_anchor_heatmap: could not locate 'assay'/'bw' columns in samples.tsv"
    exit 1
fi

declare -A MERGED_BW
while IFS=$'\t' read -r -a fields; do
    assay="${fields[$((assay_col - 1))]}"
    bw="${fields[$((bw_col - 1))]}"
    [[ "$bw" != /* ]] && bw="${INVOCATION_DIR}/${bw}"
    assay_lower=$(echo "$assay" | tr '[:upper:]' '[:lower:]')
    MERGED_BW["$assay"]="$(dirname "$bw")/${assay_lower}_merged.bw"
done < <(tail -n +2 "$SAMPLES_TSV")

# Ordered assay list for the three panels.
PANEL_ASSAYS=(ATAC BCL11A GATA1)
PANEL_LABELS=("ATAC" "BCL11A" "GATA1")
SCORE_FILES=()
for assay in "${PANEL_ASSAYS[@]}"; do
    bw="${MERGED_BW[$assay]:-}"
    if [[ -z "$bw" || ! -f "$bw" ]]; then
        log_error "05b_anchor_heatmap: merged bigWig not found for ${assay}: ${bw:-<unset>}"
        log_error "  Run step 00 (--merge-bigwigs) first."
        exit 1
    fi
    SCORE_FILES+=("$bw")
done

# Map SORT_ASSAY -> 1-based sample index for plotHeatmap --sortUsingSamples.
case "$SORT_ASSAY" in
    atac)   SORT_IDX=1 ;;
    bcl11a) SORT_IDX=2 ;;
    gata1)  SORT_IDX=3 ;;
    *) log_error "05b_anchor_heatmap: SORT_ASSAY must be atac|bcl11a|gata1 (got '${SORT_ASSAY}')"; exit 1 ;;
esac
log_info "Sorting rows by ${SORT_ASSAY} (sample index ${SORT_IDX}), descending."

REF_POINT_WINDOW=2000
BINSIZE=10
MATRIX="${OUT_DIR}/anchor_3assay_matrix.gz"
N_ANCHOR=$(grep -vcE '^(#|track|browser)' "$ANCHOR_BED")

# ---------------------------------------------------------------------------
# computeMatrix: 3 score files over the single anchor region set.
# ---------------------------------------------------------------------------
log_info "computeMatrix (reference-point) — ATAC/BCL11A/GATA1 over $(wc -l < "$ANCHOR_BED") anchor peaks..."
if ! computeMatrix reference-point \
    --referencePoint center \
    --scoreFileName "${SCORE_FILES[@]}" \
    --regionsFileName "$ANCHOR_BED" \
    --beforeRegionStartLength "$REF_POINT_WINDOW" \
    --afterRegionStartLength  "$REF_POINT_WINDOW" \
    --binSize "$BINSIZE" \
    --samplesLabel "${PANEL_LABELS[@]}" \
    --skipZeros \
    -p "${LSF_CORES_DEFAULT:-4}" \
    -o "$MATRIX"; then
    log_error "05b_anchor_heatmap: computeMatrix failed"
    rm -f "$MATRIX"
    exit 1
fi

# ---------------------------------------------------------------------------
# 3-panel sorted heatmap. One sort order (by SORT_ASSAY) shared across panels
# so rows are comparable across the three signals.
# ---------------------------------------------------------------------------
log_info "plotHeatmap (3-panel, sorted by ${SORT_ASSAY})..."
plotHeatmap \
    --matrixFile "$MATRIX" \
    -o "${OUT_DIR}/anchor_3assay_heatmap.png" \
    --sortUsing mean \
    --sortRegions descend \
    --sortUsingSamples "$SORT_IDX" \
    --refPointLabel center \
    --regionsLabel "BCL11A+GATA1" \
    --plotTitle "Signal at BCL11A+GATA1 co-localized peaks (n = ${N_ANCHOR}, WT HUDEP2)" \
    --colorMap Blues Reds Greens \
    || { log_error "plotHeatmap (png) failed"; exit 1; }

plotHeatmap \
    --matrixFile "$MATRIX" \
    -o "${OUT_DIR}/anchor_3assay_heatmap.svg" \
    --sortUsing mean \
    --sortRegions descend \
    --sortUsingSamples "$SORT_IDX" \
    --refPointLabel center \
    --regionsLabel "BCL11A+GATA1" \
    --plotTitle "Signal at BCL11A+GATA1 co-localized peaks (n = ${N_ANCHOR}, WT HUDEP2)" \
    --colorMap Blues Reds Greens \
    || { log_error "plotHeatmap (svg) failed"; exit 1; }

# ---------------------------------------------------------------------------
# 3-line summary metaplot (one profile per assay over the anchor set).
# ---------------------------------------------------------------------------
log_info "plotProfile (3-line summary)..."
plotProfile \
    --matrixFile "$MATRIX" \
    -o "${OUT_DIR}/anchor_3assay_metaplot.png" \
    --refPointLabel center \
    --regionsLabel "BCL11A+GATA1" \
    --plotTitle "Mean signal at BCL11A+GATA1 anchor peaks (n = ${N_ANCHOR}, WT HUDEP2)" \
    || { log_error "plotProfile (png) failed"; exit 1; }
plotProfile \
    --matrixFile "$MATRIX" \
    -o "${OUT_DIR}/anchor_3assay_metaplot.svg" \
    --refPointLabel center \
    --regionsLabel "BCL11A+GATA1" \
    || { log_error "plotProfile (svg) failed"; exit 1; }

log_info "05b_anchor_heatmap: complete. Outputs in: ${OUT_DIR}"
