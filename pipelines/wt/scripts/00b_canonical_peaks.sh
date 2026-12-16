#!/usr/bin/env bash
# 00b_canonical_peaks.sh — canonical-contig restriction of the peak universe
#
# Emits canonical-contig-restricted copies of every assay's consensus peaks so
# the whole peak arm (01 annotation, 02 signal, 04 co-occupancy, 06 motif) draws
# from ONE harmonized universe. Downstream steps resolve their peaks through
# canonical_peaks_for() in utils.sh, which returns these files.
#
# VERIFY-AND-WARN (2026-07-21): canonical-contig filtering now happens UPSTREAM
# in consensus_peaks.sh, which emits already-canonical consensus BEDs. This step
# is therefore a VERIFICATION gate, not the primary filter:
#   - It still applies the canonical filter, so it ALSO functions as a fallback —
#     if the upstream filter ever regresses, the canonical universe is still
#     produced correctly here and the run is not silently poisoned.
#   - But a NON-ZERO removal count now means the upstream contract was violated
#     (consensus_peaks.sh should already have dropped these), so n_removed > 0
#     is logged as a loud WARNING rather than the expected normal outcome. The
#     run continues (warn-and-continue-but-still-filter): the fallback keeps the
#     universe correct, the warning tells you the upstream filter didn't fire.
#   - Expected steady state post-upstream-fix: n_removed == 0 for every assay.
#
# What this does (and deliberately does NOT do):
#   - DROPS non-canonical contigs (_hap / _random / chrUn / etc.) by keeping only
#     chr1..chr22, chrX, chrY — mirroring the bin arm's canonical-contig filter
#     (step 11: grep -P '^chr([0-9]+|X|Y)\t') so the peak and bin universes agree.
#   - Does NOT re-apply a blacklist. The consensus beds are already built from
#     .rmblck per-replicate narrowPeaks, so they are blacklist-filtered upstream.
#     Re-masking here would either be a no-op or, if a different blacklist were
#     used, silently strip peaks at the duplicated/paralogous loci the no-dedup
#     design intentionally preserves. Blacklisting is therefore left as an
#     explicit upstream decision, not folded into "harmonization".
#   - Canonicalizes ALL FOUR consensus beds (ATAC + BCL11A + GATA1 + NFY), not
#     just the ATAC scaffold: step 04 intersects all of them, so a factor peak on
#     an alt contig would otherwise shift subclass counts.
#
# Inputs (env): RUN_DIR, SAMPLES_TSV, INVOCATION_DIR
# Outputs -> ${RUN_DIR}/00_canonical_peaks/
#   <assay_lower>_consensus_canonical.bed      canonical-only consensus peaks
#   canonicalization_summary.tsv               assay, n_in, n_out, n_removed
#   <assay_lower>_removed_contigs.txt          per-contig removed counts (audit)
#
# Depends on: (nothing — reads samples.tsv; must run before 01/02/04/06)
#
# First version: 2026-07-12

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTS_DIR}/utils.sh"

OUT_DIR="${RUN_DIR}/00_canonical_peaks"
mkdir -p "$OUT_DIR"

# Canonical-contig filter: keep only chr1..chr22, chrX, chrY (drops _hap/_random/
# chrUn and chrM), identical to the bin arm in step 11.
CANONICAL_RE='^chr([0-9]+|X|Y)\t'

# --- parse samples.tsv -> assay -> consensus_peaks (dedup; each assay once) ---
header=$(head -n1 "$SAMPLES_TSV")
assay_col=$(echo "$header" | tr '\t' '\n' | grep -n '^assay$'           | cut -d: -f1 || true)
peaks_col=$(echo "$header" | tr '\t' '\n' | grep -n '^consensus_peaks$' | cut -d: -f1 || true)
if [[ -z "$assay_col" || -z "$peaks_col" ]]; then
    log_error "00b_canonical_peaks: could not locate 'assay'/'consensus_peaks' columns in samples.tsv"
    log_error "  Header: ${header}"
    exit 1
fi

declare -A ASSAY_PEAKS
while IFS=$'\t' read -r -a fields; do
    assay="${fields[$((assay_col - 1))]}"
    peaks="${fields[$((peaks_col - 1))]}"
    [[ -z "$assay" ]] && continue
    [[ "$peaks" != /* ]] && peaks="${INVOCATION_DIR}/${peaks}"
    ASSAY_PEAKS["$assay"]="$peaks"
done < <(tail -n +2 "$SAMPLES_TSV")

if [[ ${#ASSAY_PEAKS[@]} -eq 0 ]]; then
    log_error "00b_canonical_peaks: no assays parsed from ${SAMPLES_TSV}"
    exit 1
fi

SUMMARY="${OUT_DIR}/canonicalization_summary.tsv"
printf 'assay\traw_path\tn_in\tn_out\tn_removed\n' > "$SUMMARY"

# Accumulates peaks removed by the fallback filter. Post-upstream-fix this MUST
# stay 0; any non-zero total is an upstream-contract violation surfaced below.
TOTAL_UNEXPECTED_REMOVED=0

FAILED=()
for assay in "${!ASSAY_PEAKS[@]}"; do
    raw="${ASSAY_PEAKS[$assay]}"
    assay_lower=$(printf '%s' "$assay" | tr '[:upper:]' '[:lower:]')
    canon="${OUT_DIR}/${assay_lower}_consensus_canonical.bed"

    if [[ ! -f "$raw" ]]; then
        log_error "Consensus peaks not found for ${assay}: ${raw}"
        FAILED+=("$assay"); continue
    fi

    n_in=$(wc -l < "$raw")
    # Keep canonical contigs. `|| true` so a no-match grep doesn't abort via
    # set -e/pipefail before the explicit empty check below.
    grep -P "$CANONICAL_RE" "$raw" > "$canon" || true
    n_out=$(wc -l < "$canon")
    n_removed=$((n_in - n_out))

    if [[ "$n_out" -eq 0 ]]; then
        log_error "${assay}: 0 peaks remain after canonical-contig filtering (of ${n_in})."
        log_error "  Expected UCSC chrom names (chr1, chr2, ... chrX/Y) in ${raw}."
        rm -f "$canon"
        FAILED+=("$assay"); continue
    fi

    # Audit: which non-canonical contigs were dropped, and how many peaks each.
    removed_file="${OUT_DIR}/${assay_lower}_removed_contigs.txt"
    grep -vP "$CANONICAL_RE" "$raw" | cut -f1 | sort | uniq -c | sort -rn > "$removed_file" || true

    # VERIFY-AND-WARN: post-upstream-fix the expected removal is ZERO. A non-zero
    # count means consensus_peaks.sh did not canonicalize this assay's input — the
    # fallback filter above kept the universe correct, but the upstream contract
    # was violated and that must be surfaced loudly, not logged as routine.
    if [[ "$n_removed" -gt 0 ]]; then
        TOTAL_UNEXPECTED_REMOVED=$((TOTAL_UNEXPECTED_REMOVED + n_removed))
        log_warn "${assay}: removed ${n_removed} non-canonical peaks that consensus_peaks.sh should already have dropped."
        log_warn "  Upstream canonical filter may not have fired for this input. Fallback applied; universe is correct, but INVESTIGATE."
        log_warn "  removed contigs (top): $(head -n3 "$removed_file" | awk '{printf "%s(%s) ", $2, $1}')"
        log_warn "  raw input: ${raw}"
    else
        log_info "${assay}: ${n_out}/${n_in} peaks (0 non-canonical — upstream filter verified clean)"
    fi
    printf '%s\t%s\t%s\t%s\t%s\n' "$assay" "$raw" "$n_in" "$n_out" "$n_removed" >> "$SUMMARY"
done

if [[ ${#FAILED[@]} -gt 0 ]]; then
    log_error "00b_canonical_peaks failed for: ${FAILED[*]}"
    exit 1
fi

if [[ "$TOTAL_UNEXPECTED_REMOVED" -gt 0 ]]; then
    log_warn "00b_canonical_peaks: VERIFICATION FAILED — ${TOTAL_UNEXPECTED_REMOVED} peak(s) across all assays were non-canonical on input."
    log_warn "  The fallback filter produced a correct canonical universe, but consensus_peaks.sh did not canonicalize upstream as expected."
    log_warn "  Fix the upstream filter, then re-run. (This is a warning, not a failure: the pipeline proceeds on the corrected universe.)"
else
    log_info "00b_canonical_peaks: verification clean — all inputs were already canonical (upstream filter confirmed working)."
fi
log_info "00b_canonical_peaks: complete. Canonical peak universe in: ${OUT_DIR}"
log_info "  Summary: ${SUMMARY}"
