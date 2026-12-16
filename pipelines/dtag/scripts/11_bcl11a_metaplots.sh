#!/usr/bin/env bash
# 11_bcl11a_metaplots.sh — deepTools computeMatrix + plotProfile
#   BCL11A CUT&RUN signal (DMSO vs dTAG) centered on WT GATA1 subclasses
#   Produces matrices for Fig 4B (metaplot) and Fig 4C (heatmap stratification)
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"


SUBCLASS_DIR=""; WT_GATA1_PEAKS=""; OUTDIR=""
BW_6F8_DMSO=""; BW_6F8_DTAG=""
BW_7C4_DMSO=""; BW_7C4_DTAG=""
WINDOW=3000; BINSIZE=50; THREADS=8

while [[ $# -gt 0 ]]; do
    case "$1" in
        --subclass-dir)   SUBCLASS_DIR="$2";   shift 2 ;;
        --wt-gata1-peaks) WT_GATA1_PEAKS="$2"; shift 2 ;;
        --bw-6f8-dmso)    BW_6F8_DMSO="$2";   shift 2 ;;
        --bw-6f8-dtag)    BW_6F8_DTAG="$2";   shift 2 ;;
        --bw-7c4-dmso)    BW_7C4_DMSO="$2";   shift 2 ;;
        --bw-7c4-dtag)    BW_7C4_DTAG="$2";   shift 2 ;;
        --window)         WINDOW="$2";         shift 2 ;;
        --binsize)        BINSIZE="$2";        shift 2 ;;
        --threads)        THREADS="$2";        shift 2 ;;
        --outdir)         OUTDIR="$2";         shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done

# `load_dependency "deeptools"` cannot work (no `deeptools` entrypoint exists).
load_deeptools || exit 1
mkdir -p "${OUTDIR}"

# GATA1-centric subclass order (GATA1-containing first)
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
    exit 1
fi

# ── 1. Combined matrix: all 4 bigWigs at all GATA1 subclasses ────────────────
COMBINED_MATRIX="${OUTDIR}/bcl11a_at_wt_gata1_subclasses_matrix.gz"
if [[ ! -f "${COMBINED_MATRIX}" ]]; then
    log_info "computeMatrix: BCL11A signal at WT GATA1 subclasses (all clones)..."
    computeMatrix reference-point \
        --regionsFileName  "${BED_LIST[@]}" \
        --scoreFileName    \
            "${BW_6F8_DMSO}" "${BW_6F8_DTAG}" \
            "${BW_7C4_DMSO}" "${BW_7C4_DTAG}" \
        --referencePoint   center \
        --beforeRegionStartLength "${WINDOW}" \
        --afterRegionStartLength  "${WINDOW}" \
        --binSize          "${BINSIZE}" \
        --missingDataAsZero \
        --skipZeros \
        --numberOfProcessors "${THREADS}" \
        --outFileName      "${COMBINED_MATRIX}" \
        --samplesLabel     "6F8 DMSO" "6F8 dTAG" "7C4 DMSO" "7C4 dTAG"
fi

# ── 2. plotProfile: average BCL11A signal curves per subclass ─────────────────
PROFILE="${OUTDIR}/bcl11a_at_wt_gata1_subclasses_profile.png"
if [[ ! -f "${PROFILE}" ]]; then
    log_info "plotProfile: BCL11A at WT GATA1 subclasses..."
    plotProfile \
        --matrixFile    "${COMBINED_MATRIX}" \
        --outFileName   "${PROFILE}" \
        --perGroup \
        --plotWidth     14 \
        --plotHeight    5  \
        --yAxisLabel    "BCL11A CUT&RUN (RPGC)" \
        --plotTitle     "BCL11A signal at WT GATA1 subclasses" \
        --colors        "#4393C3" "#D6604D" "#74ADD1" "#F4A582"
    plotProfile \
        --matrixFile    "${COMBINED_MATRIX}" \
        --outFileName   "${OUTDIR}/bcl11a_at_wt_gata1_subclasses_profile.svg" \
        --perGroup \
        --plotWidth     14 \
        --plotHeight    5  \
        --yAxisLabel    "BCL11A CUT&RUN (RPGC)" \
        --plotTitle     "BCL11A signal at WT GATA1 subclasses" \
        --colors        "#4393C3" "#D6604D" "#74ADD1" "#F4A582"
fi

# ── 3. Per-clone matrices: DMSO vs dTAG only (for heatmap panels) ────────────
for CLONE in 6f8 7c4; do
    if [[ "${CLONE}" == "6f8" ]]; then
        BW_DMSO="${BW_6F8_DMSO}"; BW_DTAG="${BW_6F8_DTAG}"; CLABEL="6F8"
    else
        BW_DMSO="${BW_7C4_DMSO}"; BW_DTAG="${BW_7C4_DTAG}"; CLABEL="7C4"
    fi
    CLONE_MATRIX="${OUTDIR}/bcl11a_${CLONE}_dmso_dtag_gata1_subclasses_matrix.gz"
    if [[ ! -f "${CLONE_MATRIX}" ]]; then
        log_info "computeMatrix: ${CLONE} BCL11A DMSO vs dTAG..."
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

# ── 4. Matrix centered on all WT GATA1 peaks (not subclass-split) ────────────
# Used for the overall average profile in Fig 4B panel
ALL_GATA1_MATRIX="${OUTDIR}/bcl11a_at_all_wt_gata1_peaks_matrix.gz"
if [[ ! -f "${ALL_GATA1_MATRIX}" ]]; then
    log_info "computeMatrix: BCL11A at all WT GATA1 peaks..."
    computeMatrix reference-point \
        --regionsFileName  "${WT_GATA1_PEAKS}" \
        --scoreFileName    \
            "${BW_6F8_DMSO}" "${BW_6F8_DTAG}" \
            "${BW_7C4_DMSO}" "${BW_7C4_DTAG}" \
        --referencePoint   center \
        --beforeRegionStartLength "${WINDOW}" \
        --afterRegionStartLength  "${WINDOW}" \
        --binSize          "${BINSIZE}" \
        --missingDataAsZero \
        --skipZeros \
        --numberOfProcessors "${THREADS}" \
        --outFileName      "${ALL_GATA1_MATRIX}" \
        --samplesLabel     "6F8 DMSO" "6F8 dTAG" "7C4 DMSO" "7C4 dTAG"

    for ext in png svg; do
        plotProfile \
            --matrixFile    "${ALL_GATA1_MATRIX}" \
            --outFileName   "${OUTDIR}/bcl11a_at_all_wt_gata1_peaks_profile.${ext}" \
            --plotWidth     8 \
            --plotHeight    5 \
            --yAxisLabel    "BCL11A CUT&RUN (RPGC)" \
            --plotTitle     "BCL11A signal at all WT GATA1 peaks" \
            --colors        "#4393C3" "#D6604D" "#74ADD1" "#F4A582"
    done
fi

log_info "11_bcl11a_metaplots: done"
