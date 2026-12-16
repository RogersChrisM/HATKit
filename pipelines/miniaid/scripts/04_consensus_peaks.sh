#!/usr/bin/env bash
# =============================================================================
# 04_consensus_peaks.sh
# Derive the Ch5 consensus peak universe for ATAC, GATA1 and NFY from the
# PRE-BUILT per-condition consensus beds named in pipeline.config.
#
# ── WHY THIS SCRIPT CHANGED SHAPE (2026-07-16) ──────────────────────────────
# This step used to be BYPASSED: the wrapper symlinked pre-built beds into
# place instead. That bypass caused three separate problems.
#
#   1. It symlinked <assay>_consensus.bed -> the TREATED per-condition bed,
#      while this script's own header defined <assay>_consensus.bed as
#      "peaks present in both conditions (primary)". Two definitions, one
#      filename. Steps 05/06/07/09/15 all consume that name, so the annotation,
#      the signal matrix, the ATAC PCA, the WT overlap and the FIMO scan were
#      all computed over the treated universe while the code said otherwise.
#      That universe is biased in the direction of the measured effect:
#      depletion GAINS peaks, so the treated set contains gained sites that do
#      not exist untreated.
#   2. It never produced <assay>_union.bed, so step 05's union block — guarded
#      by [[ -f ]] — silently no-opped on every run.
#   3. `ln -sf` succeeds when the source is missing, so a bad config path
#      produced a dangling symlink, a cheerful "BYPASSED" log line, and an
#      opaque failure several steps downstream.
#
# The universe is now an explicit, logged decision (CONSENSUS_MODE) and every
# output is a REAL FILE, not a link.
#
# Args:
#   1: OUTDIR
#   2: CONSENSUS_MODE   treated | intersection | union
#
# Reads (exported by the wrapper, already absolute):
#   ATAC_CONSENSUS_UNTREATED   ATAC_CONSENSUS_TREATED
#   GATA1_CONSENSUS_UNTREATED  GATA1_CONSENSUS_TREATED
#   NFY_CONSENSUS_UNTREATED    NFY_CONSENSUS_TREATED
#
# Outputs per assay, in <OUTDIR>/<assay>/:
#   <assay>_untreated_consensus.bed   normalised copy of the untreated input
#   <assay>_treated_consensus.bed     normalised copy of the treated input
#   <assay>_intersection.bed          untreated ∩ treated  (merged, symmetric)
#   <assay>_union.bed                 untreated ∪ treated  (merged)
#   <assay>_consensus.bed             == whichever of the above CONSENSUS_MODE
#                                        selects. THE universe for 05/06/07/09/15.
#   consensus_manifest.tsv            what was chosen, and every count
#
# All outputs are TAB-delimited BED3. The WT pipeline lost a day to consensus
# beds written with space delimiters, which HOMER's annotatePeaks silently
# refuses.
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"
module purge &>/dev/null || true

OUTDIR="${1:?OUTDIR required}"
CONSENSUS_MODE="${2:?CONSENSUS_MODE required (treated|intersection|union)}"

case "${CONSENSUS_MODE}" in
    treated|intersection|union) ;;
    *) log_error "CONSENSUS_MODE must be treated|intersection|union (got: ${CONSENSUS_MODE})"; exit 1 ;;
esac

mkdir -p "${OUTDIR}"
log_info "04_consensus_peaks: output → ${OUTDIR}"
log_info "  CONSENSUS_MODE = ${CONSENSUS_MODE}"

load_dependency "${BEDTOOLS_MODULE:-bedtools/2.31.0}" bedtools || exit 1

# ── Normalise an input peak file to sorted, tab-delimited BED3 ───────────────
# cut -f1-3 keeps only coordinates; the tr/awk pass forces tabs and drops any
# header or comment line. Writes via a tmp so a failure leaves no artifact for
# a later --rerun-dir to mistake for complete.
normalize_peaks() {
    local src="$1" dst="$2" label="$3"
    local tmp="${dst}.tmp.$$"

    require_file "${src}" "${label} input peaks"

    awk 'BEGIN{OFS="\t"}
         /^#/       {next}
         /^track/   {next}
         /^browser/ {next}
         NF>=3 {
             gsub(/\r$/, "", $3)
             print $1, $2, $3
         }' "${src}" \
      | sort -k1,1 -k2,2n \
      > "${tmp}"

    local n
    n=$(wc -l < "${tmp}")
    if [[ "${n}" -lt 1 ]]; then
        log_error "  ${label}: normalised to 0 peaks from ${src}"
        rm -f "${tmp}"
        return 1
    fi
    mv -f "${tmp}" "${dst}"
    log_info "  ${label}: ${n} peaks"
}

# ── untreated ∩ treated, merged and symmetric ────────────────────────────────
# Concatenate, merge overlapping intervals, then require support from BOTH
# inputs via intersect -c. Symmetric by construction: `intersect -u` would keep
# only the A-side coordinates and would not merge.
intersect_two() {
    local a="$1" b="$2" out="$3"
    local tmp="${out}.tmp.$$"
    cat "${a}" "${b}" \
      | cut -f1-3 \
      | sort -k1,1 -k2,2n \
      | bedtools merge -i - \
      | bedtools intersect -a - -b "${a}" -c \
      | bedtools intersect -a - -b "${b}" -c \
      | awk 'BEGIN{OFS="\t"} ($4 > 0 && $5 > 0) {print $1, $2, $3}' \
      | sort -k1,1 -k2,2n \
      > "${tmp}"
    mv -f "${tmp}" "${out}"
}

# ── untreated ∪ treated, merged ──────────────────────────────────────────────
union_two() {
    local a="$1" b="$2" out="$3"
    local tmp="${out}.tmp.$$"
    cat "${a}" "${b}" \
      | cut -f1-3 \
      | sort -k1,1 -k2,2n \
      | bedtools merge -i - \
      > "${tmp}"
    mv -f "${tmp}" "${out}"
}

MANIFEST="${OUTDIR}/consensus_manifest.tsv"
printf 'assay\tset\tn_peaks\tis_universe\tsource\n' > "${MANIFEST}"

for assay in atac gata1 nfy; do
    case "${assay}" in
        atac)  untr="${ATAC_CONSENSUS_UNTREATED}";  trt="${ATAC_CONSENSUS_TREATED}"  ;;
        gata1) untr="${GATA1_CONSENSUS_UNTREATED}"; trt="${GATA1_CONSENSUS_TREATED}" ;;
        nfy)   untr="${NFY_CONSENSUS_UNTREATED}";   trt="${NFY_CONSENSUS_TREATED}"   ;;
    esac

    adir="${OUTDIR}/${assay}"
    mkdir -p "${adir}"
    log_info "Assay: ${assay^^}"

    untr_bed="${adir}/${assay}_untreated_consensus.bed"
    trt_bed="${adir}/${assay}_treated_consensus.bed"
    int_bed="${adir}/${assay}_intersection.bed"
    uni_bed="${adir}/${assay}_union.bed"
    con_bed="${adir}/${assay}_consensus.bed"

    normalize_peaks "${untr}" "${untr_bed}" "${assay} untreated"
    normalize_peaks "${trt}"  "${trt_bed}"  "${assay} treated"

    if output_is_complete "${int_bed}" 1; then
        log_info "  [skip] intersection exists: $(wc -l < "${int_bed}") peaks"
    else
        log_info "  deriving ${assay} intersection (untreated ∩ treated)"
        intersect_two "${untr_bed}" "${trt_bed}" "${int_bed}"
        log_info "  intersection: $(wc -l < "${int_bed}") peaks"
    fi

    if output_is_complete "${uni_bed}" 1; then
        log_info "  [skip] union exists: $(wc -l < "${uni_bed}") peaks"
    else
        log_info "  deriving ${assay} union (untreated ∪ treated)"
        union_two "${untr_bed}" "${trt_bed}" "${uni_bed}"
        log_info "  union: $(wc -l < "${uni_bed}") peaks"
    fi

    # ── Select THE universe ──────────────────────────────────────────────────
    case "${CONSENSUS_MODE}" in
        treated)      src_bed="${trt_bed}"; src_label="treated"      ;;
        intersection) src_bed="${int_bed}"; src_label="intersection" ;;
        union)        src_bed="${uni_bed}"; src_label="union"        ;;
    esac
    cp -f "${src_bed}" "${con_bed}"      # a real file, never a symlink
    log_info "  ${assay}_consensus.bed := ${src_label} ($(wc -l < "${con_bed}") peaks)"

    for pair in "untreated:${untr_bed}" "treated:${trt_bed}" \
                "intersection:${int_bed}" "union:${uni_bed}"; do
        nm="${pair%%:*}"; pth="${pair#*:}"
        mark="no"
        [[ "${nm}" == "${src_label}" ]] && mark="yes"
        printf '%s\t%s\t%s\t%s\t%s\n' \
            "${assay}" "${nm}" "$(wc -l < "${pth}")" "${mark}" "$(basename "${pth}")" \
            >> "${MANIFEST}"
    done
done

# ── Sanity: the universe must be non-empty and tab-delimited ────────────────
for assay in atac gata1 nfy; do
    con_bed="${OUTDIR}/${assay}/${assay}_consensus.bed"
    require_nonempty "${con_bed}" "${assay} consensus universe"
    if grep -qP '^[^\t]+ ' "${con_bed}" 2>/dev/null; then
        log_error "  ${con_bed} contains space delimiters — HOMER will reject it"
        exit 1
    fi
done

log_info "Consensus manifest:"
column -t -s $'\t' "${MANIFEST}" 2>/dev/null || cat "${MANIFEST}"
log_info "04_consensus_peaks: done"
