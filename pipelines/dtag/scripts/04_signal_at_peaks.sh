#!/usr/bin/env bash
# 04_signal_at_peaks.sh — deepTools multiBigwigSummary at all consensus peaks
# Produces per-assay signal matrices used by replicate QC (step 05) and
# the supplemental QC figure (step 17).
# Runs one multiBigwigSummary per assay (ATAC, BCL11A, NFY) using merged bigWigs.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"


DATA_DIR=""; SAMPLES_TSV=""; MERGED_ENV=""; THREADS=8; OUTDIR=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --data-dir)    DATA_DIR="$2";    shift 2 ;;
        --samples-tsv) SAMPLES_TSV="$2"; shift 2 ;;
        --merged-env)  MERGED_ENV="$2";  shift 2 ;;
        --threads)     THREADS="$2";     shift 2 ;;
        --outdir)      OUTDIR="$2";      shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done

# NOTE: `load_dependency "deeptools"` cannot work — deepTools ships no
# `deeptools` entrypoint (only multiBigwigSummary, bigwigAverage, ...), so
# `command -v deeptools` always fails and the step exits. Use the dedicated,
# conda-shadow-aware helpers instead. bedtools is required for the ATAC/BCL11A/NFY
# `bedtools merge` union builds below.
load_bedtools  || exit 1
load_deeptools || exit 1
# --merged-env is accepted for wrapper compatibility but intentionally NOT
# sourced: this step uses per-replicate bigWigs (from samples.tsv), never the
# merged tracks, so sourcing MERGED_ENV would only add a needless failure point.

mkdir -p "${OUTDIR}"

# ── ATAC — per-replicate bigWigs (4 conditions × 2 clones, WT excluded) ──────
# Use per-replicate bws (not the merged ones) so replicate correlation is meaningful
ATAC_BWS=()
ATAC_LABELS=()
while IFS=$'\t' read -r sid clone cond rep assay bam bw peaks; do
    [[ "${sid}" =~ ^# ]] && continue
    [[ "${assay}" != "ATAC" || "${clone}" == "WT" ]] && continue
    [[ "${bw}" == "NA" ]] && continue
    ATAC_BWS+=("${DATA_DIR}/${bw}")
    ATAC_LABELS+=("${clone}_${cond}_r${rep}")
done < "${SAMPLES_TSV}"

# ATAC peak universe: union of all four clone/condition ATAC consensus peaks
# (built inline like BCL11A/NFY below, consistent with KO/miniAID). This replaces
# a previously hardcoded single-condition file (6f8_0h_atac_union_peaks.bed), which
# biased the ATAC replicate-QC matrix to 6F8-DMSO-accessible regions and was an
# unguarded external dependency. WT is excluded to match the ATAC sample set above.
ATAC_UNION="${OUTDIR}/atac_peak_union.bed"
if [[ ! -f "${ATAC_UNION}" ]]; then
    cat \
        "${DATA_DIR}/ATAC/6f8_0h_atac_consensus_peaks.bed" \
        "${DATA_DIR}/ATAC/6f8_3h_atac_consensus_peaks.bed" \
        "${DATA_DIR}/ATAC/7c4_0h_atac_consensus_peaks.bed" \
        "${DATA_DIR}/ATAC/7c4_3h_atac_consensus_peaks.bed" \
    | sort -k1,1 -k2,2n \
    | bedtools merge -i - \
    > "${ATAC_UNION}"
    log_info "ATAC peak union: $(wc -l < "${ATAC_UNION}") regions"
fi

ATAC_MATRIX="${OUTDIR}/atac_signal_matrix.npz"
ATAC_TABLE="${OUTDIR}/atac_signal_matrix.tab"
if [[ ! -f "${ATAC_TABLE}" ]]; then
    log_info "multiBigwigSummary: ATAC (${#ATAC_BWS[@]} samples)..."
    multiBigwigSummary BED-file \
        --BED              "${ATAC_UNION}" \
        -b   "${ATAC_BWS[@]}" \
        --labels           "${ATAC_LABELS[@]}" \
        --numberOfProcessors "${THREADS}" \
        --outFileName      "${ATAC_MATRIX}" \
        --outRawCounts     "${ATAC_TABLE}"
    log_info "  ATAC matrix: ${ATAC_TABLE}"
fi

# ── BCL11A — per-replicate bigWigs ────────────────────────────────────────────
BCL11A_BWS=()
BCL11A_LABELS=()
while IFS=$'\t' read -r sid clone cond rep assay bam bw peaks; do
    [[ "${sid}" =~ ^# ]] && continue
    [[ "${assay}" != "BCL11A" ]] && continue
    [[ "${bw}" == "NA" ]] && continue
    BCL11A_BWS+=("${DATA_DIR}/${bw}")
    BCL11A_LABELS+=("${clone}_${cond}_r${rep}")
done < "${SAMPLES_TSV}"

# Union of all BCL11A consensus peaks as the BED universe
BCL11A_UNION="${OUTDIR}/bcl11a_peak_union.bed"
if [[ ! -f "${BCL11A_UNION}" ]]; then
    cat \
        "${DATA_DIR}/BCL11A/6f8_dmso_cut_run_consensus_peaks.bed" \
        "${DATA_DIR}/BCL11A/6f8_treat_cut_run_consensus_peaks.bed" \
        "${DATA_DIR}/BCL11A/7c4_dmso_cut_run_consensus_peaks.bed" \
        "${DATA_DIR}/BCL11A/7c4_treat_cut_run_consensus_peaks.bed" \
    | sort -k1,1 -k2,2n \
    | bedtools merge -i - \
    > "${BCL11A_UNION}"
    log_info "BCL11A peak union: $(wc -l < "${BCL11A_UNION}") regions"
fi

BCL11A_MATRIX="${OUTDIR}/bcl11a_signal_matrix.npz"
BCL11A_TABLE="${OUTDIR}/bcl11a_signal_matrix.tab"
if [[ ! -f "${BCL11A_TABLE}" ]]; then
    log_info "multiBigwigSummary: BCL11A (${#BCL11A_BWS[@]} samples)..."
    multiBigwigSummary BED-file \
        --BED              "${BCL11A_UNION}" \
        -b   "${BCL11A_BWS[@]}" \
        --labels           "${BCL11A_LABELS[@]}" \
        --numberOfProcessors "${THREADS}" \
        --outFileName      "${BCL11A_MATRIX}" \
        --outRawCounts     "${BCL11A_TABLE}"
    log_info "  BCL11A matrix: ${BCL11A_TABLE}"
fi

# ── NFY — per-replicate bigWigs ───────────────────────────────────────────────
NFY_BWS=()
NFY_LABELS=()
while IFS=$'\t' read -r sid clone cond rep assay bam bw peaks; do
    [[ "${sid}" =~ ^# ]] && continue
    [[ "${assay}" != "NFY" ]] && continue
    [[ "${bw}" == "NA" ]] && continue
    NFY_BWS+=("${DATA_DIR}/${bw}")
    NFY_LABELS+=("${clone}_${cond}_r${rep}")
done < "${SAMPLES_TSV}"

NFY_UNION="${OUTDIR}/nfya_peak_union.bed"
if [[ ! -f "${NFY_UNION}" ]]; then
    cat \
        "${DATA_DIR}/NFY/6f8_dmso_consensus_peaks.bed" \
        "${DATA_DIR}/NFY/6f8_treat_consensus_peaks.bed" \
        "${DATA_DIR}/NFY/7c4_dmso_consensus_peaks.bed" \
        "${DATA_DIR}/NFY/7c4_treat_consensus_peaks.bed" \
    | sort -k1,1 -k2,2n \
    | bedtools merge -i - \
    > "${NFY_UNION}"
    log_info "NFY peak union: $(wc -l < "${NFY_UNION}") regions"
fi

NFY_MATRIX="${OUTDIR}/nfya_signal_matrix.npz"
NFY_TABLE="${OUTDIR}/nfya_signal_matrix.tab"
if [[ ! -f "${NFY_TABLE}" ]]; then
    log_info "multiBigwigSummary: NFY (${#NFY_BWS[@]} samples)..."
    multiBigwigSummary BED-file \
        --BED              "${NFY_UNION}" \
        -b   "${NFY_BWS[@]}" \
        --labels           "${NFY_LABELS[@]}" \
        --numberOfProcessors "${THREADS}" \
        --outFileName      "${NFY_MATRIX}" \
        --outRawCounts     "${NFY_TABLE}"
    log_info "  NFY matrix: ${NFY_TABLE}"
fi

log_info "04_signal_at_peaks: done"
