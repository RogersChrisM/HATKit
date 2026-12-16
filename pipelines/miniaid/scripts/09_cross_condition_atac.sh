#!/usr/bin/env bash
# =============================================================================
# 09_cross_condition_atac.sh
# miniAID ATAC consensus vs the WT ATAC consensus: overlap and Venn counts.
#
# ── CHANGES (2026-07-17) ────────────────────────────────────────────────────
#  1. KO ARMS REMOVED. This step used to also intersect against KO51/KO56 and
#     emit miniaid_and_ko51/ko56/ko_shared. That comparison is a CROSS-UNIVERSE
#     join: Ch5's consensus and the KO pipeline's consensus are built by
#     different pipelines over different peak universes. Ch7 already does that
#     comparison properly, as a pure consumer of frozen artifacts joined on a
#     master universe. Doing it here as well puts two different numbers for the
#     same claim into one dissertation, and this one would be computed on the
#     CONSENSUS_MODE-dependent universe.
#     WT stays: in Ch5 it is not a comparison, it is the reference landscape
#     the subclasses are defined in, and this panel is system validation.
#  2. LEGACY FALLBACK LADDER REMOVED. The old choose_ref() tried, in order, the
#     config path, then ${WT_DATA_DIR}/ATAC/consensus_gen/wt_atac_consensus.bed,
#     then a single-replicate narrowPeak from samples.tsv — each with only a
#     log_warn. Two problems: the "legacy" filename never existed (the real one
#     is wt_atac_consensus_PEAKS.bed), so that rung could never fire; and the
#     last rung would have silently substituted ONE REPLICATE for a consensus
#     and carried on. The config path is now required or the step fails.
#  3. SAMPLES_TSV no longer needed — only the deleted KO fallback read it.
#
# Args:
#   1: MINIAID_CONSENSUS_DIR   step 04 output
#   2: WT_ATAC_CONSENSUS       absolute path, from pipeline.config
#   3: OUTDIR
#
# Outputs:
#   miniaid_only.bed      miniAID peaks with no WT overlap
#   wt_only.bed           WT peaks with no miniAID overlap
#   miniaid_and_wt.bed    miniAID peaks overlapping WT
#   cross_condition_counts.tsv
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"
module purge &>/dev/null || true

MINIAID_CONSENSUS_DIR="${1:?MINIAID_CONSENSUS_DIR (step 04 output) required}"
WT_ATAC_CONSENSUS="${2:?WT_ATAC_CONSENSUS required}"
OUTDIR="${3:?OUTDIR required}"

mkdir -p "${OUTDIR}"
log_info "09_cross_condition_atac: output → ${OUTDIR}"

load_dependency "${BEDTOOLS_MODULE:-bedtools/2.31.0}" bedtools || exit 1

MINIAID_BED="${MINIAID_CONSENSUS_DIR}/atac/atac_consensus.bed"
require_nonempty "${MINIAID_BED}" "miniAID ATAC consensus"
require_nonempty "${WT_ATAC_CONSENSUS}" "WT ATAC consensus"

# The miniAID side is whatever CONSENSUS_MODE selected in step 04. Say so, so
# the Venn is read against the right universe rather than an assumed one.
log_info "  miniAID: ${MINIAID_BED} ($(wc -l < "${MINIAID_BED}") peaks)"
log_info "           [CONSENSUS_MODE=${CONSENSUS_MODE:-unset}]"
log_info "  WT:      ${WT_ATAC_CONSENSUS} ($(wc -l < "${WT_ATAC_CONSENSUS}") peaks)"

MA_ONLY="${OUTDIR}/miniaid_only.bed"
WT_ONLY="${OUTDIR}/wt_only.bed"
MA_AND_WT="${OUTDIR}/miniaid_and_wt.bed"

log_info "Intersecting miniAID vs WT"
bedtools intersect -a "${MINIAID_BED}" -b "${WT_ATAC_CONSENSUS}" -u \
    | sort -k1,1 -k2,2n > "${MA_AND_WT}.tmp.$$"
mv -f "${MA_AND_WT}.tmp.$$" "${MA_AND_WT}"

bedtools intersect -a "${MINIAID_BED}" -b "${WT_ATAC_CONSENSUS}" -v \
    | sort -k1,1 -k2,2n > "${MA_ONLY}.tmp.$$"
mv -f "${MA_ONLY}.tmp.$$" "${MA_ONLY}"

bedtools intersect -a "${WT_ATAC_CONSENSUS}" -b "${MINIAID_BED}" -v \
    | sort -k1,1 -k2,2n > "${WT_ONLY}.tmp.$$"
mv -f "${WT_ONLY}.tmp.$$" "${WT_ONLY}"

n_ma=$(wc -l < "${MINIAID_BED}")
n_wt=$(wc -l < "${WT_ATAC_CONSENSUS}")
n_both=$(wc -l < "${MA_AND_WT}")
n_ma_only=$(wc -l < "${MA_ONLY}")
n_wt_only=$(wc -l < "${WT_ONLY}")

# Partition check. miniAID peaks must be exactly (overlapping WT) + (not).
# Cheap, and it catches a sort/format problem that would otherwise show up as a
# Venn that quietly does not add up.
if [[ $((n_both + n_ma_only)) -ne "${n_ma}" ]]; then
    log_error "Partition failure: ${n_both} + ${n_ma_only} != ${n_ma} miniAID peaks"
    exit 1
fi

COUNTS="${OUTDIR}/cross_condition_counts.tsv"
{
    printf 'set\tcount\n'
    printf 'miniaid_total\t%s\n'   "${n_ma}"
    printf 'wt_total\t%s\n'        "${n_wt}"
    printf 'miniaid_and_wt\t%s\n'  "${n_both}"
    printf 'miniaid_only\t%s\n'    "${n_ma_only}"
    printf 'wt_only\t%s\n'         "${n_wt_only}"
} > "${COUNTS}"

log_info "Overlap summary:"
log_info "  miniAID total:  ${n_ma}"
log_info "  WT total:       ${n_wt}"
log_info "  shared:         ${n_both} ($(awk "BEGIN{printf \"%.1f\", ${n_both}/${n_ma}*100}")% of miniAID)"
log_info "  miniAID only:   ${n_ma_only}"
log_info "  WT only:        ${n_wt_only}"
log_info "09_cross_condition_atac: done"
