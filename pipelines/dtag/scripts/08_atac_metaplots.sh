#!/usr/bin/env bash
# 08_atac_metaplots.sh — deepTools computeMatrix + plotHeatmap/plotProfile
#   ATAC signal at WT-defined subclasses (Fig 3B)
#   Runs reference-point mode centered on each subclass midpoint
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"


SUBCLASS_DIR=""; OUTDIR=""
BW_6F8_DMSO=""; BW_6F8_DTAG=""
BW_7C4_DMSO=""; BW_7C4_DTAG=""
BW_WT_ATAC=""
WINDOW=3000; BINSIZE=50; THREADS=8

while [[ $# -gt 0 ]]; do
    case "$1" in
        --subclass-dir) SUBCLASS_DIR="$2"; shift 2 ;;
        --bw-6f8-dmso)  BW_6F8_DMSO="$2"; shift 2 ;;
        --bw-6f8-dtag)  BW_6F8_DTAG="$2"; shift 2 ;;
        --bw-7c4-dmso)  BW_7C4_DMSO="$2"; shift 2 ;;
        --bw-7c4-dtag)  BW_7C4_DTAG="$2"; shift 2 ;;
        --bw-wt-atac)   BW_WT_ATAC="$2";  shift 2 ;;
        --window)       WINDOW="$2";       shift 2 ;;
        --binsize)      BINSIZE="$2";      shift 2 ;;
        --threads)      THREADS="$2";      shift 2 ;;
        --outdir)       OUTDIR="$2";       shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done

# `load_dependency "deeptools"` cannot work (no `deeptools` entrypoint exists);
# use the dedicated helper that probes for computeMatrix/plotProfile/etc.
load_deeptools || exit 1
mkdir -p "${OUTDIR}"

# WT subclass BED files (order = legend order in heatmap)
# C4: NF-YA-free 4-class scheme. The 8 WT subclasses are disjoint, so each
# collapsed class is a plain union (cat + sort, no bedtools merge) of its
# NF-YA-free parent and its NF-YA-containing member.
declare -A SUBCLASS_MEMBERS=(
    [gata1_only]="gata1_only gata1_nfya"
    [bcl11a_gata1]="bcl11a_gata1 bcl11a_gata1_nfya"
    [bcl11a_only]="bcl11a_only bcl11a_nfya"
    [atac_only]="atac_only nfya_only"
)
SUBCLASSES=( gata1_only bcl11a_gata1 bcl11a_only atac_only )   # 4-class display order

MERGED_SC_DIR="${OUTDIR}/merged_subclasses"
mkdir -p "${MERGED_SC_DIR}"
BED_LIST=(); REGION_LABELS=()
for sc in "${SUBCLASSES[@]}"; do
    merged="${MERGED_SC_DIR}/${sc}.bed"
    : > "${merged}"
    for member in ${SUBCLASS_MEMBERS[$sc]}; do
        mbed="${SUBCLASS_DIR}/${member}.bed"
        [[ -f "${mbed}" ]] && cat "${mbed}" >> "${merged}"
    done
    sort -k1,1 -k2,2n "${merged}" -o "${merged}"
    if [[ -s "${merged}" ]]; then
        BED_LIST+=("${merged}")
        REGION_LABELS+=("${sc//_/ }")
    else
        echo "[WARN] merged 4-class subclass empty: ${sc}" >&2
    fi
done

if [[ ${#BED_LIST[@]} -eq 0 ]]; then
    log_error "No subclass BED files found in ${SUBCLASS_DIR} — nothing to plot."
    log_error "Expected files like ${SUBCLASS_DIR}/bcl11a_gata1_nfya.bed"
    exit 1
fi

# ── Combined matrix: all clones + WT ─────────────────────────
MATRIX="${OUTDIR}/atac_at_wt_subclasses_matrix.gz"
if [[ ! -f "${MATRIX}" ]]; then
    log_info "Running computeMatrix (reference-point, ATAC @ WT subclasses)..."
    computeMatrix reference-point \
        --regionsFileName  "${BED_LIST[@]}" \
        --scoreFileName    \
            "${BW_WT_ATAC}" \
            "${BW_6F8_DMSO}" "${BW_6F8_DTAG}" \
            "${BW_7C4_DMSO}" "${BW_7C4_DTAG}" \
        --referencePoint   center \
        --beforeRegionStartLength "${WINDOW}" \
        --afterRegionStartLength  "${WINDOW}" \
        --binSize          "${BINSIZE}" \
        --missingDataAsZero \
        --skipZeros \
        --numberOfProcessors "${THREADS}" \
        --outFileName      "${MATRIX}" \
        --samplesLabel     "WT" "6F8 DMSO" "6F8 dTAG" "7C4 DMSO" "7C4 dTAG"
    log_info "Matrix written: ${MATRIX}"
fi

# ── plotProfile (average signal curves) ──────────────────────
PROFILE="${OUTDIR}/atac_at_wt_subclasses_profile.png"
if [[ ! -f "${PROFILE}" ]]; then
    log_info "Plotting profile..."
    plotProfile \
        --matrixFile    "${MATRIX}" \
        --outFileName   "${PROFILE}" \
        --perGroup \
        --plotWidth     12 \
        --plotHeight    5  \
        --yAxisLabel    "ATAC-seq signal (RPGC)" \
        --plotTitle     "ATAC signal at WT subclasses" \
        --colors        "#878787" "#4393C3" "#D6604D" "#74ADD1" "#F4A582"
    plotProfile \
        --matrixFile    "${MATRIX}" \
        --outFileName   "${OUTDIR}/atac_at_wt_subclasses_profile.svg" \
        --perGroup \
        --plotWidth     12 \
        --plotHeight    5  \
        --yAxisLabel    "ATAC-seq signal (RPGC)" \
        --plotTitle     "ATAC signal at WT subclasses" \
        --colors        "#878787" "#4393C3" "#D6604D" "#74ADD1" "#F4A582"
fi

# ── plotHeatmap (ranked heatmap; used for supplemental) ──────
HEATMAP="${OUTDIR}/atac_at_wt_subclasses_heatmap.png"
if [[ ! -f "${HEATMAP}" ]]; then
    log_info "Plotting heatmap..."
    plotHeatmap \
        --matrixFile    "${MATRIX}" \
        --outFileName   "${HEATMAP}" \
        --colorMap      Blues \
        --missingDataColor "#FFFFFF" \
        --plotTitle     "ATAC-seq signal at WT subclasses" \
        --yAxisLabel    "Peaks" \
        --xAxisLabel    "Distance from center (bp)"
fi

# ── Per-subclass matrix for LFC profiles (6F8 and 7C4 separately) ─────────
for CLONE in 6f8 7c4; do
    if [[ "${CLONE}" == "6f8" ]]; then
        BW_DMSO="${BW_6F8_DMSO}"; BW_DTAG="${BW_6F8_DTAG}"; CLABEL="6F8"
    else
        BW_DMSO="${BW_7C4_DMSO}"; BW_DTAG="${BW_7C4_DTAG}"; CLABEL="7C4"
    fi
    CLONE_MATRIX="${OUTDIR}/atac_${CLONE}_dmso_dtag_subclasses_matrix.gz"
    if [[ ! -f "${CLONE_MATRIX}" ]]; then
        log_info "computeMatrix ${CLONE} DMSO vs dTAG..."
        computeMatrix reference-point \
            --regionsFileName  "${BED_LIST[@]}" \
            --scoreFileName    "${BW_DMSO}" "${BW_DTAG}" \
            --referencePoint   center \
            --beforeRegionStartLength "${WINDOW}" \
            --afterRegionStartLength  "${WINDOW}" \
            --binSize          "${BINSIZE}" \
            --missingDataAsZero \
            --skipZeros \
            --numberOfProcessors "${THREADS}" \
            --outFileName      "${CLONE_MATRIX}" \
            --samplesLabel     "${CLABEL} DMSO" "${CLABEL} dTAG-13"
    fi
done

log_info "08_atac_metaplots: done"
