#!/usr/bin/env bash
# 03_metaplots_heatmaps.sh — deepTools computeMatrix + plotProfile + plotHeatmap
#
# Generates per-factor signal profiles and ranked heatmaps at each assay's
# consensus peak set. Uses replicate-mean (merged) bigWigs from step 00.
#
# Two matrix modes:
#   reference-point  : signal centered on peak summits (+/- 2kb); used for
#                      metaplots and the main ranked heatmap figure
#   scale-regions    : signal across peak body (scaled to uniform length);
#                      used as supplementary heatmap
#
# Inputs (from env): RUN_DIR, WRAPPER_DIR, VERBOSE
#   Merged bigWigs expected at: <assay_dir>/<assay>_merged.bw
#   (written there by 00_merge_bigwigs.sh)
#
# Outputs -> ${RUN_DIR}/03_metaplots_heatmaps/
#   <assay>_refpoint_matrix.gz
#   <assay>_scaleregions_matrix.gz
#   <assay>_metaplot.png / .svg
#   <assay>_heatmap_ranked.png / .svg
#
# Depends on: 00_merge_bigwigs, 01_peak_annotation
#
# Revised 2026-06-25: guard `module purge` for non-HPC runs; source deepTools
#   version from config; add a missing-column guard; make the deepTools steps
#   best-effort so one assay's failure doesn't abort the rest.

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTS_DIR}/utils.sh"
# Guard so a workstation without environment-modules doesn't abort under set -e.
command -v module &>/dev/null && module purge

# DEEPTOOLS_VERSION from pipeline.config (sourced via utils.sh); fallback matches
# the config default. Under --local, load_dependency falls back to PATH.
load_dependency "${DEEPTOOLS_VERSION:-deeptools/3.5.4}"

OUT_DIR="${RUN_DIR}/03_metaplots_heatmaps"
mkdir -p "$OUT_DIR"

# SAMPLES_TSV exported by wrapper (absolute path)

# Map assay -> merged bigWig path and consensus peaks
# Merged bw naming convention (from 00_merge_bigwigs.sh): <assay_dir>/<assay_lower>_merged.bw
declare -A ASSAY_PEAKS
declare -A ASSAY_MERGED_BW

header=$(head -n1 "$SAMPLES_TSV")
# `|| true` so a missing column reports cleanly instead of aborting via set -e.
assay_col=$(echo "$header" | tr '\t' '\n' | grep -n '^assay$'           | cut -d: -f1 || true)
bw_col=$(echo "$header"    | tr '\t' '\n' | grep -n '^bw$'              | cut -d: -f1 || true)
peaks_col=$(echo "$header" | tr '\t' '\n' | grep -n '^consensus_peaks$' | cut -d: -f1 || true)

if [[ -z "$assay_col" || -z "$bw_col" || -z "$peaks_col" ]]; then
    log_error "03_metaplots_heatmaps: could not locate required columns (assay, bw, consensus_peaks) in samples.tsv"
    log_error "  Header: ${header}"
    exit 1
fi

while IFS=$'\t' read -r -a fields; do
    assay="${fields[$((assay_col - 1))]}"
    bw="${fields[$((bw_col - 1))]}"
    peaks="${fields[$((peaks_col - 1))]}"
    [[ "$bw"    != /* ]] && bw="${INVOCATION_DIR}/${bw}"
    [[ "$peaks" != /* ]] && peaks="${INVOCATION_DIR}/${peaks}"
    peaks=$(canonical_peaks_for "$assay" "$peaks")   # canonical-contig universe
    ASSAY_PEAKS["$assay"]="$peaks"
    # Infer merged bw path from the directory containing the per-rep bw
    assay_lower=$(echo "$assay" | tr '[:upper:]' '[:lower:]')
    bw_dir=$(dirname "$bw")
    ASSAY_MERGED_BW["$assay"]="${bw_dir}/${assay_lower}_merged.bw"
done < <(tail -n +2 "$SAMPLES_TSV")

# Window and bin parameters
REF_POINT_WINDOW=2000   # bp upstream/downstream of peak center
SCALE_BODY=5000         # scaled peak body length (bp)
FLANK=1000              # flanking region for scale-regions mode
BINSIZE=10              # bp per bin in matrices

FAILED=()

for assay in "${!ASSAY_PEAKS[@]}"; do
    assay_lower=$(echo "$assay" | tr '[:upper:]' '[:lower:]')
    peaks="${ASSAY_PEAKS[$assay]}"
    merged_bw="${ASSAY_MERGED_BW[$assay]}"

    if [[ ! -f "$merged_bw" ]]; then
        log_error "Merged bigWig not found for ${assay}: ${merged_bw}"
        log_error "Run step 00 (--merge-bigwigs) first."
        FAILED+=("$assay"); continue
    fi

    log_info "--- ${assay}: computeMatrix (reference-point) ---"
    ref_mat="${OUT_DIR}/${assay_lower}_refpoint_matrix.gz"

    # Each step is best-effort: on failure, log, record, drop partial output, and
    # move to the next assay. `cmd || { ...; continue; }` keeps set -e from
    # aborting the whole step (the failing cmd is the left side of `||`).
    computeMatrix reference-point \
        --referencePoint center \
        --scoreFileName  "$merged_bw" \
        --regionsFileName "$peaks" \
        --beforeRegionStartLength "$REF_POINT_WINDOW" \
        --afterRegionStartLength  "$REF_POINT_WINDOW" \
        --binSize        "$BINSIZE" \
        --samplesLabel   "$assay" \
        --skipZeros \
        -p "${LSF_CORES_DEFAULT:-4}" \
        -o    "$ref_mat" \
        || { log_error "computeMatrix (reference-point) failed for ${assay}"; rm -f "$ref_mat"; FAILED+=("$assay"); continue; }

    log_info "--- ${assay}: computeMatrix (scale-regions) ---"
    scale_mat="${OUT_DIR}/${assay_lower}_scaleregions_matrix.gz"

    computeMatrix scale-regions \
        --scoreFileName   "$merged_bw" \
        --regionsFileName "$peaks" \
        --regionBodyLength "$SCALE_BODY" \
        --beforeRegionStartLength "$FLANK" \
        --afterRegionStartLength  "$FLANK" \
        --binSize         "$BINSIZE" \
        --samplesLabel    "$assay" \
        --startLabel      "peak start" \
        --endLabel        "peak end" \
        --skipZeros \
        -p "${LSF_CORES_DEFAULT:-4}" \
        -o     "$scale_mat" \
        || { log_error "computeMatrix (scale-regions) failed for ${assay}"; rm -f "$scale_mat"; FAILED+=("$assay"); continue; }

    log_info "--- ${assay}: plotProfile ---"
    plotProfile \
        --matrixFile  "$ref_mat" \
        -o "${OUT_DIR}/${assay_lower}_metaplot.png" \
        --plotTitle   "${assay} signal at consensus peaks" \
        --regionsLabel peaks \
        --refPointLabel center \
        --perGroup \
        || { log_error "plotProfile (png) failed for ${assay}"; FAILED+=("$assay"); continue; }

    # SVG supplemental
    plotProfile \
        --matrixFile  "$ref_mat" \
        -o "${OUT_DIR}/${assay_lower}_metaplot.svg" \
        --regionsLabel peaks \
        --refPointLabel center \
        --perGroup \
        || { log_error "plotProfile (svg) failed for ${assay}"; FAILED+=("$assay"); continue; }

    log_info "--- ${assay}: plotHeatmap (ranked) ---"
    plotHeatmap \
        --matrixFile  "$ref_mat" \
        -o "${OUT_DIR}/${assay_lower}_heatmap_ranked.png" \
        --sortUsing   mean \
        --sortRegions descend \
        --plotTitle   "${assay} ranked heatmap" \
        --regionsLabel peaks \
        --refPointLabel center \
        --colorMap    Blues \
        || { log_error "plotHeatmap (png) failed for ${assay}"; FAILED+=("$assay"); continue; }

    plotHeatmap \
        --matrixFile  "$ref_mat" \
        -o "${OUT_DIR}/${assay_lower}_heatmap_ranked.svg" \
        --sortUsing   mean \
        --sortRegions descend \
        --regionsLabel peaks \
        --refPointLabel center \
        --colorMap    Blues \
        || { log_error "plotHeatmap (svg) failed for ${assay}"; FAILED+=("$assay"); continue; }

    log_info "Metaplots/heatmaps complete: ${assay}"
done

[[ ${#FAILED[@]} -gt 0 ]] && { log_error "03_metaplots_heatmaps failed for: ${FAILED[*]}"; exit 1; }
log_info "03_metaplots_heatmaps: complete. Outputs in: ${OUT_DIR}"
