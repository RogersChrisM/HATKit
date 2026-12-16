#!/usr/bin/env bash
# 06_motif_enrichment.sh — HOMER findMotifsGenome.pl per co-occupancy subclass
#
# Runs de novo + known motif enrichment for each of the 7 locked subclasses,
# against TWO backgrounds so the accessible-chromatin result can be read against
# a genome-random QC floor:
#   vs_open              -bg = ATAC consensus MINUS this subclass's foreground
#                        (bedtools intersect -v; disjoint accessible background).
#                        This is the figure-of-record.
#   vs_randomized_genome no -bg; HOMER's default GC/length-matched random genomic
#                        background. This is the QC floor (does the motif enrich
#                        against the genome at all).
#
# Inputs (from env): RUN_DIR, WRAPPER_DIR, HOMER_PREPARSED_DIR
# Outputs -> ${RUN_DIR}/06_motif_enrichment/<background>/<subclass>/
#   homerResults/    de novo motifs
#   knownResults/    known motif enrichment
#   knownResults.txt known motif table (primary downstream input)
#   vs_open/<subclass>/<subclass>_bg.bed  the stripped ATAC background used
#
# Depends on: 04_cooccupancy_intersections
#
# Revised 2026-06-25: wire HOMER_PREPARSED_DIR into findMotifsGenome.pl via
#   -preparsedDir (this is the step that actually uses it); make HOMER
#   best-effort + pipefail-aware so one subclass's failure doesn't abort the
#   step; guard column detection.
# Revised 2026-07-10: strip each subclass's foreground ATAC peaks from the ATAC
#   consensus to form a disjoint per-subclass -bg background (bedtools intersect
#   -v). Previously -bg was the full unstripped ATAC consensus, which contains
#   the foreground and diluted the enrichment contrast (cost sensitivity). Adds
#   the bedtools dependency + a fail-fast preflight, and warns if the strip
#   removes nothing (a sign of chrom-naming / alt-contig mismatch).
# Revised 2026-07-12: run each subclass against two backgrounds — vs_open
#   (accessible ATAC, figure-of-record) and vs_randomized_genome (HOMER default,
#   QC floor) — into parallel subdirectories.

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTS_DIR}/utils.sh"

# HOMER 4.9.1 (NOT 4.10): 4.10's motif library dropped the GSE104676 BCL11A
# known motif, so BCL11A enrichment would be absent from knownResults entirely.
# This step's fig3 BCL11A row depends on that motif being present, so pin 4.9.1
# to match 00c_selfmotif_qc.
load_dependency "${HOMER_VERSION:-homer/4.9.1}"
load_dependency "${BEDTOOLS_VERSION:-bedtools/2.25.0}"
require_tool bedtools --version

OUT_DIR="${RUN_DIR}/06_motif_enrichment"
mkdir -p "$OUT_DIR"

SUBCLASS_DIR="${RUN_DIR}/04_subclasses"
# SAMPLES_TSV exported by wrapper (absolute path)

# ATAC consensus peaks as background
header=$(head -n1 "$SAMPLES_TSV")
# `|| true` so a missing column reports cleanly instead of aborting via set -e.
assay_col=$(echo "$header" | tr '\t' '\n' | grep -n '^assay$'           | cut -d: -f1 || true)
peaks_col=$(echo "$header" | tr '\t' '\n' | grep -n '^consensus_peaks$' | cut -d: -f1 || true)

if [[ -z "$assay_col" || -z "$peaks_col" ]]; then
    log_error "06_motif_enrichment: could not locate 'assay'/'consensus_peaks' columns in samples.tsv"
    log_error "  Header: ${header}"
    exit 1
fi

ATAC_BG=""
while IFS=$'\t' read -r -a fields; do
    assay="${fields[$((assay_col - 1))]}"
    peaks="${fields[$((peaks_col - 1))]}"
    if [[ "$assay" == "ATAC" ]]; then
        [[ "$peaks" != /* ]] && peaks="${INVOCATION_DIR}/${peaks}"
        ATAC_BG=$(canonical_peaks_for "$assay" "$peaks")   # canonical-contig universe
        break
    fi
done < <(tail -n +2 "$SAMPLES_TSV")

if [[ -z "$ATAC_BG" || ! -f "$ATAC_BG" ]]; then
    log_error "ATAC background peaks not found: ${ATAC_BG}"
    exit 1
fi
log_info "Background (ATAC consensus): ${ATAC_BG} ($(wc -l < "$ATAC_BG") peaks)"
ATAC_TOTAL=$(wc -l < "$ATAC_BG")

# Use a user-writable preparsed-genome dir so HOMER doesn't try to write into the
# (often read-only) HOMER install. HOMER_PREPARSED_DIR comes from pipeline.config.
PREPARSED_ARGS=()
if [[ -n "${HOMER_PREPARSED_DIR:-}" ]]; then
    mkdir -p "$HOMER_PREPARSED_DIR"
    PREPARSED_ARGS=(-preparsedDir "$HOMER_PREPARSED_DIR")
    log_info "Preparsed genome dir: ${HOMER_PREPARSED_DIR}"
fi

# 4-class NF-YA-exclusive set (PRIMARY, from item-1 collapse). atac_only is NOW
# a foreground (previously it was only the background-defining class): running it
# as foreground vs its own stripped-open background is what makes CTCF's
# accessible-but-unbound enrichment visible in fig3. Its vs_open background is
# "ATAC minus atac_only" (= all TF-bound accessible peaks) — a compositionally
# different reference than the other three columns use, by design; the strip rule
# (foreground removed from its own open background) is applied uniformly. Note
# this asymmetry in the figure caption.
SUBCLASSES=(bcl11a_gata1 bcl11a_only gata1_only atac_only)

# run_motif_pass <subclass> <subclass_bed> <pass_label> <bg_bed_or_empty>
# One HOMER findMotifsGenome.pl pass into ${OUT_DIR}/<pass_label>/<subclass>/.
# An empty bg arg => HOMER's default (randomized-genome) background. Best-effort
# and pipefail-aware; returns non-zero on failure so the caller can record it
# without aborting the whole step.
run_motif_pass() {
    local subclass="$1" subclass_bed="$2" pass="$3" bg="$4"
    local out="${OUT_DIR}/${pass}/${subclass}"
    mkdir -p "$out"
    local bg_args=()
    [[ -n "$bg" ]] && bg_args=(-bg "$bg")

    if ! findMotifsGenome.pl \
        "$subclass_bed" \
        hg19 \
        "$out" \
        ${bg_args[@]+"${bg_args[@]}"} \
        -size         200 \
        -mask \
        ${PREPARSED_ARGS[@]+"${PREPARSED_ARGS[@]}"} \
        -p            "${LSF_CORES_DEFAULT:-4}" \
        2>&1 | tee "${OUT_DIR}/${pass}/${subclass}_homer.log"; then
        log_error "  findMotifsGenome.pl failed for ${subclass} (${pass})"
        return 1
    fi
    if [[ ! -f "${out}/knownResults.txt" ]]; then
        log_error "  knownResults.txt not produced for ${subclass} (${pass})"
        return 1
    fi
    local n_motifs
    n_motifs=$(( $(wc -l < "${out}/knownResults.txt") - 1 ))
    log_info "  ${pass}: ${n_motifs} known motifs -> ${out}/knownResults.txt"
    return 0
}

FAILED=()

for subclass in "${SUBCLASSES[@]}"; do
    subclass_bed="${SUBCLASS_DIR}/${subclass}.bed"

    if [[ ! -f "$subclass_bed" ]]; then
        log_error "Subclass BED not found: ${subclass_bed}"
        FAILED+=("$subclass"); continue
    fi

    n_peaks=$(wc -l < "$subclass_bed")
    if [[ "$n_peaks" -lt 10 ]]; then
        log_warn "Skipping ${subclass}: only ${n_peaks} peaks (< 10 minimum for HOMER)"
        continue
    fi

    log_info "--- ${subclass}: findMotifsGenome.pl (${n_peaks} peaks) x2 backgrounds ---"

    # Accessible (open-chromatin) background for the vs_open pass: ATAC consensus
    # MINUS this subclass's foreground, so foreground and background are disjoint.
    # (The vs_randomized_genome pass uses HOMER's default genomic background and
    # needs no bg file.)
    subclass_bg="${OUT_DIR}/vs_open/${subclass}/${subclass}_bg.bed"
    mkdir -p "$(dirname "$subclass_bg")"
    if ! bedtools intersect -a "$ATAC_BG" -b "$subclass_bed" -v > "$subclass_bg"; then
        log_error "  background strip (bedtools intersect -v) failed for ${subclass}"
        rm -f "$subclass_bg"
        FAILED+=("$subclass"); continue
    fi
    n_bg=$(wc -l < "$subclass_bg")
    if [[ "$n_bg" -eq 0 ]]; then
        log_error "  background strip left 0 peaks for ${subclass} — skipping"
        rm -f "$subclass_bg"
        FAILED+=("$subclass"); continue
    fi
    if [[ "$n_bg" -eq "$ATAC_TOTAL" ]]; then
        log_warn "  ${subclass}: strip removed 0 peaks (bg == full ATAC). Foreground may not"
        log_warn "    overlap the ATAC consensus — check chrom naming / alt-contig harmonization."
    fi
    log_info "  vs_open background: ${n_bg} ATAC peaks (removed $((ATAC_TOTAL - n_bg)) overlapping ${subclass} foreground; consensus ${ATAC_TOTAL})"

    # Pass 1 — vs open chromatin (accessible ATAC background): figure of record.
    run_motif_pass "$subclass" "$subclass_bed" "vs_open" "$subclass_bg" \
        || FAILED+=("${subclass}:vs_open")
    # Pass 2 — vs randomized genome (HOMER default background): QC floor.
    run_motif_pass "$subclass" "$subclass_bed" "vs_randomized_genome" "" \
        || FAILED+=("${subclass}:vs_randomized_genome")
done

[[ ${#FAILED[@]} -gt 0 ]] && { log_error "06_motif_enrichment failed for: ${FAILED[*]}"; exit 1; }
log_info "06_motif_enrichment: complete. Outputs in: ${OUT_DIR}"
