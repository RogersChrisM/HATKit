#!/usr/bin/env bash
# =============================================================================
# 02_bin_signal.sh
# Genome-wide signal matrices using multiBigwigSummary bins (1kb and 5kb).
# Used for: replicate QC correlation heatmaps (step 03), broad signal comparisons.
# Includes miniAID samples + WT reference bigWigs (from WT_DATA_DIR).
# Runs per-assay: ATAC, GATA1, NFY.
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"
module purge 2>/dev/null || true

DATA_DIR="${1:?DATA_DIR required}"
WT_DATA_DIR="${2:?WT_DATA_DIR required}"
SAMPLES_TSV="${3:?SAMPLES_TSV required}"
OUTDIR="${4:?OUTDIR required}"
CORES="${LSF_CORES_HEAVY:-8}"

mkdir -p "${OUTDIR}"
log_info "02_bin_signal: output → ${OUTDIR}"

load_deeptools || exit 1

# ── Build per-assay bigWig lists from samples.tsv ────────────────────────────
# Include miniAID (untreated + auxin) and WT rows; exclude KO rows (ATAC only
# for KO is handled in step 09 cross-condition, not here)
declare -A BWS LABELS   # keyed by assay

for assay in ATAC GATA1 NFY; do
    BWS["${assay}"]=""
    LABELS["${assay}"]=""
done

while IFS=$'\t' read -r sample_id clone condition replicate assay bam bw peaks; do
    [[ "${sample_id}" =~ ^# ]] && continue
    [[ "${assay}" == "RNA" ]] && continue
    [[ "${bw}" == "NA" || -z "${bw}" ]] && continue
    # Skip KO rows in this step
    [[ "${clone}" == "KO51" || "${clone}" == "KO56" ]] && continue

    local_bw="${DATA_DIR}/${bw}"
    [[ "${clone}" == "WT" ]] && local_bw="${WT_DATA_DIR}/${bw}"

    if [[ ! -f "${local_bw}" ]]; then
        log_warn "bigWig not found, skipping: ${local_bw}"
        continue
    fi

    lbl="${clone}_${condition}_r${replicate}"
    BWS["${assay}"]="${BWS[${assay}]} ${local_bw}"
    LABELS["${assay}"]="${LABELS[${assay}]} ${lbl}"
done < "${SAMPLES_TSV}"

# ── Run multiBigwigSummary for each assay at 1kb and 5kb ─────────────────────
for assay in ATAC GATA1 NFY; do
    bw_list=(${BWS["${assay}"]})
    lbl_list=(${LABELS["${assay}"]})

    if [[ ${#bw_list[@]} -eq 0 ]]; then
        log_warn "No bigWigs found for assay ${assay} — skipping"
        continue
    fi

    log_info "Processing assay: ${assay} (${#bw_list[@]} samples)"

    for binsize in 1000 5000; do
        bin_label="${binsize%000}kb"
        outdir_bin="${OUTDIR}/${assay,,}_${bin_label}"
        mkdir -p "${outdir_bin}"

        npz="${outdir_bin}/${assay,,}_bin${binsize}.npz"
        tab="${outdir_bin}/${assay,,}_bin${binsize}_counts.tab"

        if [[ -f "${tab}" ]]; then
            log_info "  [skip] ${assay} ${bin_label} matrix exists"
            continue
        fi

        log_info "  multiBigwigSummary bins: ${assay} @ ${bin_label}"
        multiBigwigSummary bins \
            --bwfiles         "${bw_list[@]}" \
            --labels          "${lbl_list[@]}" \
            --binSize         "${binsize}" \
            --numberOfProcessors "${CORES}" \
            --outFileName     "${npz}" \
            --outRawCounts    "${tab}"

        log_info "  done: ${tab}"
    done
done

log_info "02_bin_signal: done"
