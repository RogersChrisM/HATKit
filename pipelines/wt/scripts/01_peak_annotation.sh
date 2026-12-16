#!/usr/bin/env bash
# 01_peak_annotation.sh — annotate consensus peaks with HOMER annotatePeaks.pl
#
# For each assay (ATAC, BCL11A, GATA1, NFY):
#   1. Run HOMER annotatePeaks.pl against the installed hg19 genome
#      (nearest-TSS gene assignment). NOTE: HOMER_PREPARSED_DIR is NOT used
#      here — annotatePeaks.pl reads the installed genome's data files
#      (data/genomes/hg19/*). A "-preparsedDir" is a findMotifsGenome.pl
#      concept and most likely belongs to the motif-enrichment step (06).
#   2. Extract a slim peak -> gene assignment table
#
# After all assays complete:
#   3. Concatenate all four annotation files into a single merged table
#      (with an added 'assay' column) for supplementary use
#
# Note: consensus peaks are assumed blacklist-filtered upstream.
#
# Inputs  (from env, set by wrapper):
#   consensus peak paths read from config/samples.tsv
#
# Outputs -> ${RUN_DIR}/01_annotations/
#   <assay>_homer_annotation.txt          full HOMER output (per assay)
#   <assay>_homer_annstats.txt            HOMER annotation statistics (per assay)
#   <assay>_peak_gene_assignments.tsv     peak ID + nearest gene (slim, per assay)
#   all_assays_homer_annotation.tsv       merged annotation table (supplement)
#
# Depends on: (none -- first step)
#
# Revised 2026-06-25: parse HOMER output with a tab field separator (annotation
#   columns contain spaces); take promoter_id from column 11 (col 10 is Distance
#   to TSS); check annotatePeaks.pl exit status explicitly (set -e is suppressed
#   in the `if run_annotation` call context); make the column guard reachable;
#   correct the HOMER_PREPARSED_DIR note.

set -euo pipefail

# ---------------------------------------------------------------------------
# Bootstrap: source utils (which sources logging)
# ---------------------------------------------------------------------------
SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTS_DIR}/utils.sh"

# ---------------------------------------------------------------------------
# Load required modules
# ---------------------------------------------------------------------------
load_dependency "${HOMER_VERSION:-homer/4.10}"

# ---------------------------------------------------------------------------
# Resolve output directory
# ---------------------------------------------------------------------------
OUT_DIR="${RUN_DIR}/01_annotations"
mkdir -p "$OUT_DIR"

# ---------------------------------------------------------------------------
# Parse samples.tsv -- build assay -> consensus_peaks map
# Deduplicates so each assay is processed only once (consensus_peaks repeats
# across replicates of the same assay in the TSV).
# ---------------------------------------------------------------------------
# SAMPLES_TSV exported by wrapper (absolute path)

declare -A ASSAY_PEAKS   # assay_name -> consensus peaks BED path

header=$(head -n1 "$SAMPLES_TSV")
# `|| true`: a missing column makes grep exit non-zero (pipefail), which would
# otherwise abort the assignment via set -e before the guard below can report it.
assay_col=$(echo "$header" | tr '\t' '\n' | grep -n '^assay$'           | cut -d: -f1 || true)
peaks_col=$(echo "$header" | tr '\t' '\n' | grep -n '^consensus_peaks$' | cut -d: -f1 || true)

if [[ -z "$assay_col" || -z "$peaks_col" ]]; then
    log_error "01_peak_annotation: could not locate 'assay' or 'consensus_peaks' columns in samples.tsv"
    exit 1
fi

while IFS=$'\t' read -r -a fields; do
    assay="${fields[$((assay_col - 1))]}"
    peaks="${fields[$((peaks_col - 1))]}"
    [[ "$peaks" != /* ]] && peaks="${INVOCATION_DIR}/${peaks}"
    peaks=$(canonical_peaks_for "$assay" "$peaks")   # canonical-contig universe
    ASSAY_PEAKS["$assay"]="$peaks"   # duplicate rows overwrite with same value
done < <(tail -n +2 "$SAMPLES_TSV")

log_info "Assays to annotate: ${!ASSAY_PEAKS[*]}"

# ---------------------------------------------------------------------------
# run_annotation <assay_name> <peaks_bed>
# ---------------------------------------------------------------------------
run_annotation() {
    local assay="$1"
    local peaks_bed="$2"
    local assay_lower
    assay_lower=$(echo "$assay" | tr '[:upper:]' '[:lower:]')

    local homer_out="${OUT_DIR}/${assay_lower}_homer_annotation.txt"
    local annstats="${OUT_DIR}/${assay_lower}_homer_annstats.txt"
    local slim_out="${OUT_DIR}/${assay_lower}_peak_gene_assignments.tsv"

    log_info "--- ${assay}: HOMER annotation ---"
    log_info "  Peaks          : ${peaks_bed} ($(wc -l < "$peaks_bed") regions)"
    log_info "  Output         : ${homer_out}"

    # run_annotation is called as `if run_annotation ...`, which suppresses set -e
    # for this whole function — so a HOMER failure would otherwise be swallowed
    # and the assay wrongly marked complete. Check the exit code explicitly.
    if ! annotatePeaks.pl \
        "$peaks_bed" \
        hg19 \
        -annStats     "${annstats}" \
        > "$homer_out"; then
        log_error "  annotatePeaks.pl failed for ${assay}"
        return 1
    fi

    if [[ ! -s "$homer_out" ]] || [[ "$(wc -l < "$homer_out")" -le 1 ]]; then
        log_error "  annotatePeaks.pl produced no annotated peaks for ${assay} (${homer_out})"
        return 1
    fi

    local n_annotated
    n_annotated=$(( $(wc -l < "$homer_out") - 1 ))
    log_info "  Annotated peaks: ${n_annotated}"
    log_info "  Ann stats       : ${annstats}"

    # ------------------------------------------------------------------
    # Slim peak -> gene assignment table
    # HOMER annotatePeaks.pl output columns (1-based, tab-delimited):
    #   1  = PeakID
    #   2  = chr
    #   3  = start
    #   4  = end
    #   10 = Distance to TSS
    #   11 = Nearest PromoterID
    #   16 = Gene Name
    # Columns 8 (Annotation) and 9 (Detailed Annotation) contain spaces, so the
    # output MUST be parsed with a tab field separator (-F'\t') — default awk
    # whitespace splitting would shift every field past column 7.
    # Verify on first run: head -1 <assay>_homer_annotation.txt
    # ------------------------------------------------------------------
    log_info "--- ${assay}: extracting peak-gene assignment table ---"

    awk -F'\t' 'BEGIN { OFS="\t" }
         NR == 1 { print "peak_id", "chr", "start", "end", "gene_name", "promoter_id"; next }
         { print $1, $2, $3, $4, $16, $11 }' \
        "$homer_out" \
        > "$slim_out"

    log_info "  Gene assignment table: ${slim_out} ($(( $(wc -l < "$slim_out") - 1 )) peaks)"
}

# ---------------------------------------------------------------------------
# Main: iterate over all assays
# ---------------------------------------------------------------------------
FAILED=()
COMPLETED=()

for assay in "${!ASSAY_PEAKS[@]}"; do
    peaks="${ASSAY_PEAKS[$assay]}"

    if [[ ! -f "$peaks" ]]; then
        log_error "Consensus peaks file not found for assay ${assay}: ${peaks}"
        FAILED+=("$assay")
        continue
    fi

    if run_annotation "$assay" "$peaks"; then
        log_info "Annotation complete: ${assay}"
        COMPLETED+=("$assay")
    else
        log_error "Annotation failed: ${assay}"
        FAILED+=("$assay")
    fi
done

# ---------------------------------------------------------------------------
# Merged supplement table -- all per-assay annotation files concatenated
# with an 'assay' column prepended to each row.
# Only built if all assays completed successfully.
# ---------------------------------------------------------------------------
MERGED_OUT="${OUT_DIR}/all_assays_homer_annotation.tsv"

if [[ ${#FAILED[@]} -eq 0 && ${#COMPLETED[@]} -gt 0 ]]; then
    log_info "--- Building merged annotation table ---"

    header_written=0

    for assay in "${COMPLETED[@]}"; do
        assay_lower=$(echo "$assay" | tr '[:upper:]' '[:lower:]')
        homer_out="${OUT_DIR}/${assay_lower}_homer_annotation.txt"

        if [[ "$header_written" -eq 0 ]]; then
            awk 'BEGIN{OFS="\t"} NR==1{print "assay", $0}' "$homer_out" > "$MERGED_OUT"
            header_written=1
        fi

        awk -v assay="$assay" 'BEGIN{OFS="\t"} NR>1{print assay, $0}' "$homer_out" >> "$MERGED_OUT"
    done

    n_merged=$(( $(wc -l < "$MERGED_OUT") - 1 ))
    log_info "  Merged table: ${MERGED_OUT} (${n_merged} total peaks across all assays)"
else
    log_warn "Skipping merged table -- one or more assays failed"
fi

# ---------------------------------------------------------------------------
# Exit status
# ---------------------------------------------------------------------------
if [[ ${#FAILED[@]} -gt 0 ]]; then
    log_error "01_peak_annotation: failed for assay(s): ${FAILED[*]}"
    exit 1
fi

log_info "01_peak_annotation: all assays complete"
log_info "Outputs in: ${OUT_DIR}"
