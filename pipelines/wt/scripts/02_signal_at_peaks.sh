#!/usr/bin/env bash
# 02_signal_at_peaks.sh — compute per-replicate TF signal matrices at consensus peaks
#
# Uses multiBigwigSummary (deepTools) to quantify signal from each replicate bigWig
# over each assay's consensus peak set. Produces one matrix per assay.
#
# Design notes:
#   - Uses RPGC-normalized bigWigs (already per-replicate normalized upstream).
#   - BED mode (--BED) used rather than bins -- signal at called peaks only.
#   - Output is a deepTools compressed numpy array (.npz) plus a tab-delimited
#     score matrix (.tab); the .tab is what downstream scripts consume.
#   - Merged bigWigs (from step 00) are NOT used here -- per-replicate bigWigs
#     are preferred for quantitative work so replicate structure is preserved.
#
# Inputs (from env): RUN_DIR, WRAPPER_DIR, VERBOSE
# Outputs -> ${RUN_DIR}/02_signal_matrices/
#   <assay>_signal_matrix.npz
#   <assay>_signal_matrix.tab    <- consumed by step 10 (occupancy distribution)
#
# Depends on: 00_merge_bigwigs (merged bw available, though not used directly here;
#             dependency retained from spec to ensure bw generation is complete)
#
# Revised 2026-06-25: guard `module purge` for non-HPC runs; source deepTools
#   version from config; add a missing-column guard; verify peak/bigWig files
#   exist on disk; make multiBigwigSummary best-effort so one assay's failure
#   doesn't abort the rest. NOTE: this step does NOT consume merged bigWigs (see
#   the dependency-graph discussion) — the merge_bigwigs dep was dropped from
#   signal_at_peaks in utils.sh; restore it if you want a pure ordering barrier.

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTS_DIR}/utils.sh"
# Guard so a workstation without environment-modules doesn't abort under set -e.
command -v module &>/dev/null && module purge

# DEEPTOOLS_VERSION comes from pipeline.config (sourced via utils.sh); fallback
# matches the config default. Under --local, load_dependency falls back to PATH.
load_dependency "${DEEPTOOLS_VERSION:-deeptools/3.5.4}"

OUT_DIR="${RUN_DIR}/02_signal_matrices"
mkdir -p "$OUT_DIR"

# SAMPLES_TSV exported by wrapper (absolute path)

# Parse samples.tsv -> assay: [bw_rep1, bw_rep2] and assay: peaks
declare -A ASSAY_PEAKS
declare -A ASSAY_BW_R1
declare -A ASSAY_BW_R2

header=$(head -n1 "$SAMPLES_TSV")
# `|| true` so a missing column reports cleanly instead of aborting via set -e.
assay_col=$(echo "$header"  | tr '\t' '\n' | grep -n '^assay$'           | cut -d: -f1 || true)
rep_col=$(echo "$header"    | tr '\t' '\n' | grep -n '^replicate$'       | cut -d: -f1 || true)
bw_col=$(echo "$header"     | tr '\t' '\n' | grep -n '^bw$'              | cut -d: -f1 || true)
peaks_col=$(echo "$header"  | tr '\t' '\n' | grep -n '^consensus_peaks$' | cut -d: -f1 || true)

if [[ -z "$assay_col" || -z "$rep_col" || -z "$bw_col" || -z "$peaks_col" ]]; then
    log_error "02_signal_at_peaks: could not locate required columns (assay, replicate, bw, consensus_peaks) in samples.tsv"
    log_error "  Header: ${header}"
    exit 1
fi

while IFS=$'\t' read -r -a fields; do
    assay="${fields[$((assay_col - 1))]}"
    rep="${fields[$((rep_col - 1))]}"
    bw="${fields[$((bw_col - 1))]}"
    peaks="${fields[$((peaks_col - 1))]}"
    [[ "$bw"    != /* ]] && bw="${INVOCATION_DIR}/${bw}"
    [[ "$peaks" != /* ]] && peaks="${INVOCATION_DIR}/${peaks}"
    peaks=$(canonical_peaks_for "$assay" "$peaks")   # canonical-contig universe
    ASSAY_PEAKS["$assay"]="$peaks"
    [[ "$rep" == "1" ]] && ASSAY_BW_R1["$assay"]="$bw"
    [[ "$rep" == "2" ]] && ASSAY_BW_R2["$assay"]="$bw"
done < <(tail -n +2 "$SAMPLES_TSV")

FAILED=()

for assay in "${!ASSAY_PEAKS[@]}"; do
    assay_lower=$(echo "$assay" | tr '[:upper:]' '[:lower:]')
    peaks="${ASSAY_PEAKS[$assay]}"
    bw_r1="${ASSAY_BW_R1[$assay]:-}"
    bw_r2="${ASSAY_BW_R2[$assay]:-}"

    if [[ -z "$bw_r1" || -z "$bw_r2" ]]; then
        log_error "Missing bigWig(s) for assay ${assay} (rep1=${bw_r1} rep2=${bw_r2})"
        FAILED+=("$assay"); continue
    fi
    if [[ ! -f "$peaks" ]]; then
        log_error "Consensus peaks not found for assay ${assay}: ${peaks}"
        FAILED+=("$assay"); continue
    fi
    if [[ ! -f "$bw_r1" ]]; then
        log_error "rep1 bigWig not found on disk for assay ${assay}: ${bw_r1}"
        FAILED+=("$assay"); continue
    fi
    if [[ ! -f "$bw_r2" ]]; then
        log_error "rep2 bigWig not found on disk for assay ${assay}: ${bw_r2}"
        FAILED+=("$assay"); continue
    fi

    npz_out="${OUT_DIR}/${assay_lower}_signal_matrix.npz"
    tab_out="${OUT_DIR}/${assay_lower}_signal_matrix.tab"

    log_info "--- ${assay}: multiBigwigSummary ---"
    log_info "  Peaks : ${peaks}"
    log_info "  bw_r1 : ${bw_r1}"
    log_info "  bw_r2 : ${bw_r2}"

    # Best-effort: one assay's failure must not abort the rest. The `if` context
    # also keeps set -e from killing the loop on a non-zero exit.
    if multiBigwigSummary BED-file \
        --BED         "$peaks" \
        -b "$bw_r1" "$bw_r2" \
        --labels      "${assay}_rep1" "${assay}_rep2" \
        -o "$npz_out" \
        --outRawCounts "$tab_out" \
        -p "${LSF_CORES_DEFAULT:-4}"; then
        log_info "  Matrix: ${tab_out} ($(( $(wc -l < "$tab_out") - 1 )) peaks)"
    else
        log_error "  multiBigwigSummary failed for assay ${assay}"
        rm -f "$npz_out" "$tab_out"
        FAILED+=("$assay"); continue
    fi
done

[[ ${#FAILED[@]} -gt 0 ]] && { log_error "02_signal_at_peaks failed for: ${FAILED[*]}"; exit 1; }
log_info "02_signal_at_peaks: complete. Outputs in: ${OUT_DIR}"
