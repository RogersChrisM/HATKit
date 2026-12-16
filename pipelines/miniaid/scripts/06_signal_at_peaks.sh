#!/usr/bin/env bash
# =============================================================================
# 06_signal_at_peaks.sh
# multiBigwigSummary BED-file: per-sample signal over the consensus universe.
# Feeds step 07 (ATAC PCA).
#
# Includes miniAID (untreated + treated) and the WT reference bigWigs.
# KO rows in samples.tsv are skipped: Ch5 does not compare to the chronic
# system — that is Ch7's job, on a master universe. See the wrapper header.
#
# ── FIXES (2026-07-16) ──────────────────────────────────────────────────────
#  * The rerun guard was `[[ -f "${tab}" ]] && return` — existence only. An
#    OOM-killed multiBigwigSummary leaves a TRUNCATED --outRawCounts table, and
#    that guard honoured it forever: the next --rerun-dir skipped the step and
#    step 07 built a PCA from a partial matrix. Now output_is_complete(), which
#    is row-aware and deletes what it rejects, plus an atomic .tmp -> mv.
#  * The universe is whatever CONSENSUS_MODE selected in step 04. It used to be
#    a symlink to the TREATED per-condition bed while the code said "peaks
#    present in both conditions", so this matrix — and the Fig 1 ATAC PCA built
#    from it — was silently computed over a treated-biased peak set. The mode
#    is now declared, logged, and recorded in step 04's manifest.
#  * Header no longer claims the output is "DESeq2 VST input"; the DESeq2
#    tables are pre-computed upstream and this matrix feeds the PCA only.
#
# Args:
#   1: DATA_DIR
#   2: WT_DATA_DIR
#   3: SAMPLES_TSV
#   4: CONSENSUS_DIR   step 04 output
#   5: OUTDIR
#
# Outputs, per assay in <OUTDIR>/<assay>/:
#   <assay>_signal_at_peaks.npz
#   <assay>_signal_at_peaks.tab    <- step 07 reads this
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"
module purge &>/dev/null || true

DATA_DIR="${1:?DATA_DIR required}"
WT_DATA_DIR="${2:?WT_DATA_DIR required}"
SAMPLES_TSV="${3:?SAMPLES_TSV required}"
CONSENSUS_DIR="${4:?CONSENSUS_DIR (step 04 output) required}"
OUTDIR="${5:?OUTDIR required}"

CORES="${LSF_CORES_HEAVY:-8}"

mkdir -p "${OUTDIR}"
log_info "06_signal_at_peaks: output → ${OUTDIR}"

load_deeptools || exit 1
require_file "${SAMPLES_TSV}" "samples.tsv"

# ── run_assay <ASSAY> ────────────────────────────────────────────────────────
run_assay() {
    local assay="$1"
    local assay_lc="${assay,,}"
    local outdir_assay="${OUTDIR}/${assay_lc}"
    local bed="${CONSENSUS_DIR}/${assay_lc}/${assay_lc}_consensus.bed"
    local npz="${outdir_assay}/${assay_lc}_signal_at_peaks.npz"
    local tab="${outdir_assay}/${assay_lc}_signal_at_peaks.tab"

    mkdir -p "${outdir_assay}"

    # require_file follows symlinks, so a broken link reports as "not found"
    # naming the link rather than its target. Step 04 no longer creates links,
    # but the guard costs nothing.
    require_nonempty "${bed}" "${assay} consensus universe"

    if output_is_complete "${tab}" 2; then
        log_info "  [skip] ${assay}: signal matrix present ($(($(wc -l < "${tab}") - 1)) rows)"
        return 0
    fi

    local bw_list=() lbl_list=()
    local sample_id clone condition replicate a bam bw peaks
    while IFS=$'\t' read -r sample_id clone condition replicate a bam bw peaks; do
        [[ "${sample_id}" =~ ^# ]] && continue
        [[ -z "${sample_id}" ]] && continue
        [[ "${a}" != "${assay}" ]] && continue
        # Ch5 scope: miniAID + WT only.
        [[ "${clone}" == "KO51" || "${clone}" == "KO56" ]] && continue
        [[ "${bw}" == "NA" || -z "${bw}" ]] && continue

        local local_bw
        if [[ "${clone}" == "WT" ]]; then
            local_bw="${WT_DATA_DIR}/${bw}"
        else
            local_bw="${DATA_DIR}/${bw}"
        fi
        if [[ ! -f "${local_bw}" ]]; then
            log_warn "  bigWig missing, skipping ${sample_id}: ${local_bw}"
            continue
        fi
        bw_list+=("${local_bw}")
        lbl_list+=("${clone}_${condition}_r${replicate}")
    done < "${SAMPLES_TSV}"

    if [[ ${#bw_list[@]} -lt 2 ]]; then
        log_warn "  ${assay}: fewer than 2 bigWigs found — skipping"
        return 0
    fi

    log_info "  ${assay}: ${#bw_list[@]} samples over $(wc -l < "${bed}") peaks"
    log_info "    labels: ${lbl_list[*]}"

    # Atomic: deepTools writes to .tmp names, and only a validated table takes
    # the final name. A killed job therefore leaves nothing a resume can trust.
    local npz_tmp="${npz}.tmp.$$" tab_tmp="${tab}.tmp.$$"
    multiBigwigSummary BED-file \
        --BED "${bed}" \
        --bwfiles "${bw_list[@]}" \
        --labels "${lbl_list[@]}" \
        --outFileName "${npz_tmp}" \
        --outRawCounts "${tab_tmp}" \
        --numberOfProcessors "${CORES}"

    local n
    n=$(wc -l < "${tab_tmp}" 2>/dev/null || echo 0)
    if [[ "${n}" -lt 2 ]]; then
        log_error "  ${assay}: multiBigwigSummary produced ${n} lines"
        rm -f "${npz_tmp}" "${tab_tmp}"
        return 1
    fi
    mv -f "${tab_tmp}" "${tab}"
    mv -f "${npz_tmp}" "${npz}"
    log_info "  ${assay}: $((n - 1)) rows → $(basename "${tab}")"
}

for assay in ATAC GATA1 NFY; do
    log_info "Assay: ${assay}"
    run_assay "${assay}"
done

log_info "06_signal_at_peaks: done"
