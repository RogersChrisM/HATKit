#!/usr/bin/env bash
# =============================================================================
# 14_motif_enrichment.sh
# HOMER findMotifsGenome.pl on gained and lost ATAC peaks (from step 10),
# against two backgrounds:
#   1. miniAID untreated ATAC consensus  (condition-matched)
#   2. WT ATAC consensus
#
# ── THE FOREGROUND STRIP (2026-07-16) ───────────────────────────────────────
# The previous version passed `-bg atac_untreated_consensus.bed` while the
# target was `atac_gained_peaks.bed` — and gained peaks are DA calls drawn from
# that same ATAC universe. Many of them ARE in the untreated consensus: a
# "gained" peak is one that becomes MORE accessible, not one that appears from
# nothing. So the background contained the foreground, which dilutes every
# enrichment toward the null in proportion to how much of the target sits
# inside the background.
#
# This is the same correction already landed in the WT pipeline's step-06, and
# it is a standing rule of this project: the foreground is ALWAYS stripped from
# the background with `bedtools intersect -v`, and the background must draw
# from the real biological candidate pool rather than a random genome shuffle.
# The rule was applied in one pipeline and not the other.
#
# Both backgrounds are stripped here, and the index records the raw and
# stripped background sizes so the dilution is visible rather than assumed.
#
# ── OTHER FIXES ─────────────────────────────────────────────────────────────
#  * The old script hardcoded ${WT_DATA_DIR}/ATAC/wt_atac_consensus_peaks.bed
#    with its own fallback ladder, ignoring the exported WT_ATAC_CONSENSUS.
#    Step 09's header documents that exact fix ("previously hardcoded
#    consensus_gen/*.bed paths that do not match the config"); step 14 kept the
#    habit. The WT consensus is now an argument.
#  * `findMotifsGenome.pl ... 2>/dev/null || true` swallowed stderr AND forced
#    success; a missing knownResults.txt only warned, so a failed HOMER run
#    left the index pointing at a file that never existed and the step still
#    reported SUCCESS. HOMER exits 0 on crashes, so the check has to be
#    knownResults.txt, and it now aborts.
#  * `-nomotif` disables de novo discovery, yet every index row advertised a
#    denovoResults -> homerResults.html that could not exist. Column removed.
#  * The rerun guard was `[[ -f knownResults.txt ]]` — existence only. A
#    truncated file from an interrupted run was honoured forever.
#
# Args:
#   1: COOCCUPANCY_DIR    step 10 output (atac_gained_peaks.bed, atac_lost_peaks.bed)
#   2: CONSENSUS_DIR      step 04 output (atac/atac_untreated_consensus.bed)
#   3: WT_ATAC_CONSENSUS  absolute path, from pipeline.config
#   4: OUTDIR
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"
module purge &>/dev/null || true

COOCCUPANCY_DIR="${1:?COOCCUPANCY_DIR (step 10 output) required}"
CONSENSUS_DIR="${2:?CONSENSUS_DIR (step 04 output) required}"
WT_ATAC_CONSENSUS="${3:?WT_ATAC_CONSENSUS required}"
OUTDIR="${4:?OUTDIR required}"

GENOME="${HOMER_GENOME:-hg19}"
MOTIF_SIZE="${HOMER_MOTIF_SIZE:-200}"
# This step is submitted via run_step_heavy, so LSF reserves LSF_CORES_HEAVY.
# It previously read LSF_CORES_DEFAULT and passed -p 4 to HOMER, leaving half
# the reservation idle for the whole run.
CORES="${LSF_CORES_HEAVY:-8}"

mkdir -p "${OUTDIR}"
log_info "14_motif_enrichment: output → ${OUTDIR}"

# Verify the script we actually call, not the module basename. `module load
# homer/4.9.1` succeeds on this cluster while contributing NO homer binaries to
# PATH, so a check for `homer` (or for module-load exit status) passes and the
# failure surfaces later, inside HOMER.
load_dependency "${HOMER_MODULE:-homer/4.9.1}" findMotifsGenome.pl || exit 1
load_dependency "${BEDTOOLS_MODULE:-bedtools/2.31.0}" bedtools || exit 1

MINIAID_UNTR_BED="${CONSENSUS_DIR}/atac/atac_untreated_consensus.bed"
require_nonempty "${MINIAID_UNTR_BED}" "miniAID untreated ATAC consensus"
require_nonempty "${WT_ATAC_CONSENSUS}" "WT ATAC consensus"

# ── Contig filter, matching 04b and step 10 ─────────────────────────────────
# WT_ATAC_CONSENSUS is external and unfiltered (56,682 incl. 897 alt-haplotype
# peaks — duplicate chr6/chr17 sequence). The foreground from step 10 is
# canonical-filtered, so an unfiltered background would test canonical targets
# against a background containing duplicated loci. Filter a COPY; never touch
# the external file.
apply_contig_filter() {
    local src="$1" dst="$2" label="$3"
    local mode="${CONTIG_FILTER:-canonical}"
    if [[ "${mode}" == "none" ]]; then
        cp -f "${src}" "${dst}"
        return 0
    fi
    local rx='^chr([0-9]+|X|Y)$'
    [[ "${mode}" == "primary" ]] && rx='^chr([0-9]+|X|Y|M)$'
    awk -v rx="${rx}" 'BEGIN{OFS="\t"} $1 ~ rx {print $1,$2,$3}' "${src}" \
        | sort -k1,1 -k2,2n > "${dst}"
    local n_in n_out n_drop
    n_in=$(wc -l < "${src}"); n_out=$(wc -l < "${dst}"); n_drop=$((n_in - n_out))
    # Verify-and-warn: upstream consensus_peakset.sh now canonicalizes at the
    # chokepoint, so this should be a no-op. Still filters as a fallback, but
    # WARNS loudly on any non-zero removal — a drop here means the upstream mask
    # let something through.
    if [[ "${n_drop}" -gt 0 ]]; then
        log_error "  *** WARNING: contig verify (${mode}) on ${label}: dropped ${n_drop} non-canonical peaks (${n_in} → ${n_out}) that should have been masked upstream by consensus_peakset.sh. Filtered as fallback; investigate the upstream mask."
    else
        log_info "  contig verify (${mode}) on ${label}: OK — all ${n_in} peaks canonical (upstream mask clean)"
    fi
    [[ "${n_out}" -gt 0 ]] || { log_error "  ${label}: empty after contig verify"; return 1; }
}

WT_ATAC_FILTERED="${OUTDIR}/wt_atac_consensus.contig_filtered.bed"
apply_contig_filter "${WT_ATAC_CONSENSUS}" "${WT_ATAC_FILTERED}" "WT ATAC consensus" || exit 1
WT_ATAC_CONSENSUS="${WT_ATAC_FILTERED}"

MINIAID_UNTR_FILTERED="${OUTDIR}/miniaid_untreated.contig_filtered.bed"
apply_contig_filter "${MINIAID_UNTR_BED}" "${MINIAID_UNTR_FILTERED}" "miniAID untreated consensus" || exit 1
MINIAID_UNTR_BED="${MINIAID_UNTR_FILTERED}"

log_info "Backgrounds (before foreground strip):"
log_info "  miniaid_untreated: ${MINIAID_UNTR_BED} ($(wc -l < "${MINIAID_UNTR_BED}") peaks)"
log_info "  wt_atac:           ${WT_ATAC_CONSENSUS} ($(wc -l < "${WT_ATAC_CONSENSUS}") peaks)"

INDEX_FILE="${OUTDIR}/motif_enrichment_index.tsv"
printf 'da_category\tbackground\tresult_dir\tknownResults\tn_target\tn_bg_raw\tn_bg_stripped\tn_bg_removed\n' \
    > "${INDEX_FILE}"

# ── strip_foreground <bg_bed> <target_bed> <out_bed> ─────────────────────────
# Remove any background interval overlapping the foreground. Without this the
# background contains the very peaks being tested.
strip_foreground() {
    local bg="$1" target="$2" out="$3"
    local tmp="${out}.tmp.$$"
    bedtools intersect -v -a "${bg}" -b "${target}" \
      | cut -f1-3 \
      | sort -k1,1 -k2,2n \
      > "${tmp}"
    mv -f "${tmp}" "${out}"
}

# ── run_homer <target> <bg> <outdir> <label> ─────────────────────────────────
run_homer() {
    local target_bed="$1" bg_bed="$2" outdir_run="$3" label="$4"

    # Size/row-aware, not existence-only: a truncated knownResults.txt from an
    # interrupted run must not be certified as complete by a later resume.
    if output_is_complete "${outdir_run}/knownResults.txt" 2; then
        log_info "  [skip] ${label} — knownResults.txt present and non-trivial"
        return 0
    fi

    require_nonempty "${target_bed}" "${label} target BED"
    require_nonempty "${bg_bed}" "${label} background BED"
    mkdir -p "${outdir_run}"

    log_info "  HOMER: ${label}"
    log_info "    target: $(wc -l < "${target_bed}") peaks"
    log_info "    bg:     $(wc -l < "${bg_bed}") peaks (foreground stripped)"

    # -size ${MOTIF_SIZE} re-centres BOTH target and background to a fixed
    # width, so MACS-width differences between the two cannot masquerade as
    # enrichment. Do not remove it.
    # stderr is NOT swallowed and the exit code is NOT forced: HOMER exits 0 on
    # crashes, so the real check is the output file, but hiding stderr as well
    # left nothing to diagnose from.
    findMotifsGenome.pl \
        "${target_bed}" \
        "${GENOME}" \
        "${outdir_run}" \
        -bg "${bg_bed}" \
        -size "${MOTIF_SIZE}" \
        -mask \
        -p "${CORES}" \
        -nomotif || log_warn "  findMotifsGenome.pl returned non-zero for ${label}"

    if ! output_is_complete "${outdir_run}/knownResults.txt" 2; then
        log_error "  ${label}: knownResults.txt missing or empty after HOMER"
        log_error "  HOMER exits 0 on failure — this check is the only signal."
        log_error "  Output dir contains: $(ls "${outdir_run}" 2>/dev/null | tr '\n' ' ')"
        return 1
    fi
    log_info "  done: $(($(wc -l < "${outdir_run}/knownResults.txt") - 1)) motifs"
}

for da_cat in gained lost; do
    target_bed="${COOCCUPANCY_DIR}/atac_${da_cat}_peaks.bed"
    if [[ ! -s "${target_bed}" ]]; then
        log_warn "No ${da_cat} peaks from step 10 — skipping: ${target_bed}"
        continue
    fi
    n_target=$(wc -l < "${target_bed}")

    for bg_name in miniaid_untreated wt_atac; do
        case "${bg_name}" in
            miniaid_untreated) bg_raw="${MINIAID_UNTR_BED}" ;;
            wt_atac)           bg_raw="${WT_ATAC_CONSENSUS}" ;;
        esac

        bg_stripped="${OUTDIR}/bg_${bg_name}_minus_${da_cat}.bed"
        strip_foreground "${bg_raw}" "${target_bed}" "${bg_stripped}"

        n_raw=$(wc -l < "${bg_raw}")
        n_str=$(wc -l < "${bg_stripped}")
        n_rem=$((n_raw - n_str))
        log_info "Background ${bg_name} vs ${da_cat}: ${n_raw} → ${n_str} (removed ${n_rem} overlapping the foreground)"

        if [[ "${n_str}" -lt 1 ]]; then
            log_error "  Background ${bg_name} is empty after stripping ${da_cat}"
            exit 1
        fi
        # If nothing was removed, the target is disjoint from the background —
        # possible, but worth noticing rather than assuming.
        if [[ "${n_rem}" -eq 0 ]]; then
            log_warn "  Nothing removed: ${da_cat} peaks do not overlap the ${bg_name} background at all."
            log_warn "  Check that both sets come from the same peak universe."
        fi

        run_dir="${OUTDIR}/${da_cat}_vs_${bg_name}"
        run_homer "${target_bed}" "${bg_stripped}" "${run_dir}" "${da_cat} vs ${bg_name}"

        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "${da_cat}" "${bg_name}" "${run_dir}" \
            "${run_dir}/knownResults.txt" \
            "${n_target}" "${n_raw}" "${n_str}" "${n_rem}" >> "${INDEX_FILE}"
    done
done

if [[ "$(wc -l < "${INDEX_FILE}")" -lt 2 ]]; then
    log_error "No HOMER runs completed — index has no rows. Step 21 would have nothing to read."
    exit 1
fi

log_info "Motif enrichment index:"
column -t -s $'\t' "${INDEX_FILE}" 2>/dev/null || cat "${INDEX_FILE}"
log_info "14_motif_enrichment: done"
