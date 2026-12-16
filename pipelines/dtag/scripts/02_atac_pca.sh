#!/usr/bin/env bash
# 02_atac_pca.sh — Build signal matrix across all ATAC samples using
#                  deepTools multiBigwigSummary on RPGC-normalized bigWigs,
#                  then call Python for PCA plotting (Fig 1C).
# Uses bigWigs directly — no HOMER tag directories needed.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"

DATA_DIR=""; SAMPLES_TSV=""; ATAC_PEAKS_UNION=""
WT_ATAC_PEAKS=""; GENOME="hg19"; OUTDIR=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --data-dir)         DATA_DIR="$2";         shift 2 ;;
        --samples-tsv)      SAMPLES_TSV="$2";      shift 2 ;;
        # --atac-peaks-union and --genome are accepted for wrapper compatibility
        # but intentionally unused: this step builds its own peak universe inline
        # (below), consistent with KO/miniAID. Kept so the wrapper's args don't
        # trip the "Unknown arg" guard.
        --atac-peaks-union) ATAC_PEAKS_UNION="$2"; shift 2 ;;
        --wt-atac-peaks)    WT_ATAC_PEAKS="$2";    shift 2 ;;
        --genome)           GENOME="$2";            shift 2 ;;
        --outdir)           OUTDIR="$2";            shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done

load_bedtools  || exit 1
load_deeptools || exit 1
load_python    || exit 1

mkdir -p "${OUTDIR}"

# ── Build peak universe: union of all dTAG ATAC consensus peaks + WT ──────────
UNIVERSE="${OUTDIR}/all_atac_peak_universe.bed"
if [[ ! -f "${UNIVERSE}" ]]; then
    log_info "Building peak universe..."
    cat \
        "${DATA_DIR}/ATAC/6f8_0h_atac_consensus_peaks.bed" \
        "${DATA_DIR}/ATAC/6f8_3h_atac_consensus_peaks.bed" \
        "${DATA_DIR}/ATAC/7c4_0h_atac_consensus_peaks.bed" \
        "${DATA_DIR}/ATAC/7c4_3h_atac_consensus_peaks.bed" \
        "${WT_ATAC_PEAKS}" \
    | sort -k1,1 -k2,2n \
    | bedtools merge -i - \
    > "${UNIVERSE}"
    log_info "Peak universe: $(wc -l < "${UNIVERSE}") regions"
fi

# ── Build bigWig list from samples.tsv (ATAC rows, including WT) ──────────────
BWS=()
LABELS=()
while IFS=$'\t' read -r sample_id clone condition replicate assay bam bw peaks; do
    [[ "${sample_id}" =~ ^# ]] && continue
    [[ "${assay}" != "ATAC" ]]  && continue
    [[ "${bw}" == "NA" || -z "${bw}" ]] && continue
    local_bw="${DATA_DIR}/${bw}"
    if [[ ! -f "${local_bw}" ]]; then
        log_warn "bigWig not found, skipping: ${local_bw}"
        continue
    fi
    BWS+=("${local_bw}")
    LABELS+=("${clone}_${condition}_r${replicate}")
done < "${SAMPLES_TSV}"

log_info "ATAC samples for PCA: ${#BWS[@]} (${LABELS[*]})"

# ── multiBigwigSummary on peak universe ───────────────────────────────────────
MATRIX_NPZ="${OUTDIR}/atac_signal_matrix.npz"
COUNT_MATRIX="${OUTDIR}/atac_counts_all_samples.tab"

if [[ ! -f "${COUNT_MATRIX}" ]]; then
    log_info "Running multiBigwigSummary (${#BWS[@]} samples)..."
    multiBigwigSummary BED-file \
        --BED              "${UNIVERSE}" \
        -b                 "${BWS[@]}" \
        --labels           "${LABELS[@]}" \
        --numberOfProcessors 4 \
        --outFileName      "${MATRIX_NPZ}" \
        --outRawCounts     "${COUNT_MATRIX}"
    log_info "Count matrix written: ${COUNT_MATRIX}"
fi

# ── Python PCA plot ────────────────────────────────────────────────────────────
# Use $(which python3) to ensure the module-loaded python is used, not conda
$(which python3) "${SCRIPT_DIR}/02_atac_pca.py" \
    --count-matrix "${COUNT_MATRIX}" \
    --samples-tsv  "${SAMPLES_TSV}" \
    --outdir       "${OUTDIR}"

log_info "02_atac_pca: done"
