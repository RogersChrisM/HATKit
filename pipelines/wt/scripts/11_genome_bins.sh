#!/usr/bin/env bash
# 11_genome_bins.sh — genome-wide bin signal matrices (1kb and 5kb)
#
# Generates blacklist-filtered genome bins at 1kb and 5kb resolution, then
# computes per-assay signal across all bins using multiBigwigSummary.
# Provides the genome-wide signal context for bin-level analyses in step 12.
#
# Bin generation:
#   bedtools makewindows on hg19 chrom sizes -> filter blacklist -> bin BEDs
#
# Signal computation:
#   multiBigwigSummary BED-file on per-replicate bigWigs (not merged) to
#   preserve replicate structure for downstream stats.
#
# Inputs (from env): RUN_DIR, HG19_CHROM_SIZES, HG19_BLACKLIST, WRAPPER_DIR
# Outputs -> ${RUN_DIR}/11_bins/
#   bins_1kb_filtered.bed
#   bins_5kb_filtered.bed
#   <assay>_bins_1kb_signal.tab
#   <assay>_bins_5kb_signal.tab
#   (+ .npz counterparts)
#
# Depends on: (none — independent of annotation steps)
#
# Revised 2026-06-25: guard `module purge`; source deepTools version from config;
#   drive bin sizes from config BIN_SIZES instead of hardcoding; guard column
#   detection; fail clearly if filtering removes all bins (chrom-naming
#   mismatch); verify bigWigs exist and make multiBigwigSummary best-effort.

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTS_DIR}/utils.sh"
# Guard so a workstation without environment-modules doesn't abort under set -e.
command -v module &>/dev/null && module purge

load_dependency "${BEDTOOLS_VERSION:-bedtools}"
load_dependency "${DEEPTOOLS_VERSION:-deeptools/3.5.4}"

OUT_DIR="${RUN_DIR}/11_bins"
mkdir -p "$OUT_DIR"

# Bin sizes come from pipeline.config (BIN_SIZES array, sourced via utils.sh).
if ! declare -p BIN_SIZES &>/dev/null; then
    log_warn "BIN_SIZES not set (config not sourced?); defaulting to (1000 5000)"
    BIN_SIZES=(1000 5000)
fi

# Label for a bin size: 1000 -> 1kb, 5000 -> 5kb, 500 -> 500bp
bin_label_for() {
    local n="$1"
    if (( n % 1000 == 0 )); then echo "$((n / 1000))kb"; else echo "${n}bp"; fi
}

# SAMPLES_TSV exported by wrapper (absolute path)

# Parse samples.tsv -> assay: [bw_rep1, bw_rep2]
declare -A ASSAY_BW_R1
declare -A ASSAY_BW_R2

header=$(head -n1 "$SAMPLES_TSV")
# `|| true` so a missing column reports cleanly instead of aborting via set -e.
assay_col=$(echo "$header" | tr '\t' '\n' | grep -n '^assay$'     | cut -d: -f1 || true)
rep_col=$(echo "$header"   | tr '\t' '\n' | grep -n '^replicate$' | cut -d: -f1 || true)
bw_col=$(echo "$header"    | tr '\t' '\n' | grep -n '^bw$'        | cut -d: -f1 || true)

if [[ -z "$assay_col" || -z "$rep_col" || -z "$bw_col" ]]; then
    log_error "11_genome_bins: could not locate required columns (assay, replicate, bw) in samples.tsv"
    log_error "  Header: ${header}"
    exit 1
fi

while IFS=$'\t' read -r -a fields; do
    assay="${fields[$((assay_col - 1))]}"
    rep="${fields[$((rep_col - 1))]}"
    bw="${fields[$((bw_col - 1))]}"
    [[ "$bw" != /* ]] && bw="${INVOCATION_DIR}/${bw}"
    [[ "$rep" == "1" ]] && ASSAY_BW_R1["$assay"]="$bw"
    [[ "$rep" == "2" ]] && ASSAY_BW_R2["$assay"]="$bw"
done < <(tail -n +2 "$SAMPLES_TSV")

# ---------------------------------------------------------------------------
# Step 1: generate blacklist-filtered bin BEDs for each bin size
# ---------------------------------------------------------------------------
for bin_size in "${BIN_SIZES[@]}"; do
    bin_label="$(bin_label_for "$bin_size")"
    raw_bins="${OUT_DIR}/bins_${bin_label}_raw.bed"
    filtered_bins="${OUT_DIR}/bins_${bin_label}_filtered.bed"

    if [[ -f "$filtered_bins" ]]; then
        log_info "Bins already exist: ${filtered_bins} — skipping generation"
        continue
    fi

    log_info "Generating ${bin_label} bins from ${HG19_CHROM_SIZES}"
    bedtools makewindows \
        -g "${HG19_CHROM_SIZES}" \
        -w "$bin_size" \
        > "$raw_bins"
    log_info "  Raw bins: $(wc -l < "$raw_bins")"

    # Filter out blacklist-overlapping bins and non-standard chromosomes.
    # `|| true` keeps a no-match grep (e.g. non-'chr' chrom names) from aborting
    # via set -e/pipefail before the explicit empty check below.
    bedtools intersect \
        -a "$raw_bins" \
        -b "${HG19_BLACKLIST}" \
        -v \
        | grep -P '^chr([0-9]+|X|Y)\t' \
        > "$filtered_bins" || true

    if [[ ! -s "$filtered_bins" ]]; then
        log_error "No bins remain after blacklist + standard-chrom filtering for ${bin_label}."
        log_error "  Check that ${HG19_CHROM_SIZES} uses UCSC chrom names (chr1, chr2, ... chrX/Y)."
        rm -f "$raw_bins"
        exit 1
    fi

    log_info "  Filtered bins: $(wc -l < "$filtered_bins") (removed blacklist + alt contigs)"
    rm "$raw_bins"
done

# ---------------------------------------------------------------------------
# Step 2: compute signal at bins for each assay
# ---------------------------------------------------------------------------
FAILED=()

for assay in "${!ASSAY_BW_R1[@]}"; do
    assay_lower=$(echo "$assay" | tr '[:upper:]' '[:lower:]')
    bw_r1="${ASSAY_BW_R1[$assay]}"
    bw_r2="${ASSAY_BW_R2[$assay]:-}"

    if [[ -z "$bw_r2" ]]; then
        log_error "Missing rep2 bigWig for assay ${assay}"
        FAILED+=("$assay"); continue
    fi
    if [[ ! -f "$bw_r1" ]]; then
        log_error "rep1 bigWig not found on disk for ${assay}: ${bw_r1}"
        FAILED+=("$assay"); continue
    fi
    if [[ ! -f "$bw_r2" ]]; then
        log_error "rep2 bigWig not found on disk for ${assay}: ${bw_r2}"
        FAILED+=("$assay"); continue
    fi

    for bin_size in "${BIN_SIZES[@]}"; do
        bin_label="$(bin_label_for "$bin_size")"
        filtered_bins="${OUT_DIR}/bins_${bin_label}_filtered.bed"
        npz_out="${OUT_DIR}/${assay_lower}_bins_${bin_label}_signal.npz"
        tab_out="${OUT_DIR}/${assay_lower}_bins_${bin_label}_signal.tab"

        log_info "--- ${assay} x ${bin_label} bins: multiBigwigSummary ---"

        if multiBigwigSummary BED-file \
            --BED          "$filtered_bins" \
            -b  "$bw_r1" "$bw_r2" \
            --labels       "${assay}_rep1" "${assay}_rep2" \
            -o  "$npz_out" \
            --outRawCounts "$tab_out" \
            -p "${LSF_CORES_DEFAULT:-4}"; then
            log_info "  Signal matrix: ${tab_out} ($(( $(wc -l < "$tab_out") - 1 )) bins)"
        else
            log_error "  multiBigwigSummary failed for ${assay} x ${bin_label}"
            rm -f "$npz_out" "$tab_out"
            FAILED+=("${assay}_${bin_label}"); continue
        fi
    done
done

[[ ${#FAILED[@]} -gt 0 ]] && { log_error "11_genome_bins failed for: ${FAILED[*]}"; exit 1; }
log_info "11_genome_bins: complete. Outputs in: ${OUT_DIR}"
