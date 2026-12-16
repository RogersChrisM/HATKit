#!/usr/bin/env bash
# 01_merge_bigwigs.sh — average replicate bigWigs into per-clone/condition merged tracks
# Uses deepTools bigwigAverage (2-input mean) — no wiggletools dependency.
# Writes merged_bw_paths.env so downstream steps can source path variables.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"

# ── Args ──────────────────────────────────────────────────────────────────────
DATA_DIR=""; OUTDIR=""; CHROM_SIZES=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --data-dir)    DATA_DIR="$2";    shift 2 ;;
        --outdir)      OUTDIR="$2";      shift 2 ;;
        --chrom-sizes) CHROM_SIZES="$2"; shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done
[[ -z "${DATA_DIR}" || -z "${OUTDIR}" || -z "${CHROM_SIZES}" ]] && {
    echo "Missing required arguments (--data-dir, --outdir, --chrom-sizes)" >&2; exit 1; }

# Load deepTools via module — use load_deeptools from utils.sh
# (avoids using broken conda deeptools if present in PATH)
load_deeptools || exit 1

mkdir -p "${OUTDIR}"

# ── Helper: average exactly 2 bigWigs using bigwigAverage ─────────────────────
merge_bws() {
    local outname="$1"
    local bw1="$2"
    local bw2="$3"
    local out="${OUTDIR}/${outname}"

    if [[ -f "${out}" ]]; then
        log_info "Exists, skipping: ${outname}"; return 0
    fi

    # Verify inputs exist
    local missing=0
    for bw in "${bw1}" "${bw2}"; do
        if [[ ! -f "${bw}" ]]; then
            log_warn "Input bigWig not found: ${bw}"
            missing=1
        fi
    done
    if [[ ${missing} -eq 1 ]]; then
        log_error "Cannot merge ${outname} — input file(s) missing (see above)"
        exit 1
    fi

    log_info "Merging → ${outname}"
    # NOTE: do NOT pipe through `grep ... || true` here — under `set -o pipefail`
    # that masks a bigwigAverage failure and we'd write an env pointing at a
    # missing/partial track. Run directly, then verify the output exists.
    if ! bigwigAverage \
            --bigwigs "${bw1}" "${bw2}" \
            --outFileName "${out}" \
            --outFileFormat bigwig \
            --numberOfProcessors 4; then
        log_error "bigwigAverage failed for ${outname}"
        exit 1
    fi
    if [[ ! -s "${out}" ]]; then
        log_error "bigwigAverage reported success but produced no/empty output: ${out}"
        exit 1
    fi
    log_info "  Done: ${outname}"
}

# ── ATAC — merge replicates per clone/condition ────────────────────────────────
# 0h = DMSO control, 3h = dTAG-13 treated
log_info "=== Merging ATAC bigWigs ==="
merge_bws "6f8_dmso_atac_merged.bw" \
    "${DATA_DIR}/ATAC/3290738_6F8_0h_atac_rep1_S3.all.RPGC.norm.bw" \
    "${DATA_DIR}/ATAC/3290739_6F8_0h_atac_rep2_S4.all.RPGC.norm.bw"
merge_bws "6f8_dtag_atac_merged.bw" \
    "${DATA_DIR}/ATAC/3290744_6F8_3h_atac_rep1_S9.all.RPGC.norm.bw" \
    "${DATA_DIR}/ATAC/3290745_6F8_3h_atac_rep2_S10.all.RPGC.norm.bw"
merge_bws "7c4_dmso_atac_merged.bw" \
    "${DATA_DIR}/ATAC/3290740_7C4_0h_atac_rep1_S5.all.RPGC.norm.bw" \
    "${DATA_DIR}/ATAC/3290741_7C4_0h_atac_rep2_S6.all.RPGC.norm.bw"
merge_bws "7c4_dtag_atac_merged.bw" \
    "${DATA_DIR}/ATAC/3290746_7C4_3h_atac_rep1_S11.all.RPGC.norm.bw" \
    "${DATA_DIR}/ATAC/3290747_7C4_3h_atac_rep2_S12.all.RPGC.norm.bw"

# ── BCL11A CUT&RUN — two biological replicates per condition/clone ─────────────
# rep1 = *_merged.* (two sequencing runs merged at BAM level)
# rep2 = numbered sample (independent biological replicate)
log_info "=== Merging BCL11A bigWigs ==="
merge_bws "6f8_dmso_bcl11a_merged.bw" \
    "${DATA_DIR}/BCL11A/6f8_dmso_merged.all.RPGC.norm.bw" \
    "${DATA_DIR}/BCL11A/3387574_6F8_dmso_1_S5.all.RPGC.norm.bw"
merge_bws "6f8_dtag_bcl11a_merged.bw" \
    "${DATA_DIR}/BCL11A/6f8_dtag_merged.all.RPGC.norm.bw" \
    "${DATA_DIR}/BCL11A/3387575_6F8_treat_1_S6.all.RPGC.norm.bw"
merge_bws "7c4_dmso_bcl11a_merged.bw" \
    "${DATA_DIR}/BCL11A/7c4_dmso_merged.all.RPGC.norm.bw" \
    "${DATA_DIR}/BCL11A/3387572_7C4_dmso_1_S3.all.RPGC.norm.bw"
merge_bws "7c4_dtag_bcl11a_merged.bw" \
    "${DATA_DIR}/BCL11A/7c4_treat_merged.all.RPGC.norm.bw" \
    "${DATA_DIR}/BCL11A/3387579_7C4_treat_2_S10.all.RPGC.norm.bw"

# ── NF-YA ChIP — merge replicates per clone/condition ─────────────────────────
# Use the *_nfya_*.bw files (not the .bw.gz originals)
log_info "=== Merging NF-YA bigWigs ==="
merge_bws "6f8_dmso_nfya_merged.bw" \
    "${DATA_DIR}/NFY/3376197_6F8_dmso_nfya_1_S1229_L006.all.RPGC.norm.bw" \
    "${DATA_DIR}/NFY/3376198_6F8_dmso_nfya_2_S1230_L006.all.RPGC.norm.bw"
merge_bws "6f8_dtag_nfya_merged.bw" \
    "${DATA_DIR}/NFY/3376199_6F8_treat_nfya_1_S1231_L006.all.RPGC.norm.bw" \
    "${DATA_DIR}/NFY/3376200_6F8_treat_nfya_2_S1232_L006.all.RPGC.norm.bw"
merge_bws "7c4_dmso_nfya_merged.bw" \
    "${DATA_DIR}/NFY/3376205_7C4_dmso_nfya_1_S1237_L003.all.RPGC.norm.bw" \
    "${DATA_DIR}/NFY/3376206_7C4_dmso_nfya_2_S1238_L003.all.RPGC.norm.bw"
merge_bws "7c4_dtag_nfya_merged.bw" \
    "${DATA_DIR}/NFY/3376207_7C4_treat_nfya_1_S1239_L003.all.RPGC.norm.bw" \
    "${DATA_DIR}/NFY/3376208_7C4_treat_nfya_2_S1240_L003.all.RPGC.norm.bw"

# ── Write path env for downstream steps ───────────────────────────────────────
ENV_FILE="${OUTDIR}/merged_bw_paths.env"
cat > "${ENV_FILE}" << ENVEOF
# Auto-generated by 01_merge_bigwigs.sh — source before downstream steps
MERGED_6F8_DMSO_ATAC_BW="${OUTDIR}/6f8_dmso_atac_merged.bw"
MERGED_6F8_DTAG_ATAC_BW="${OUTDIR}/6f8_dtag_atac_merged.bw"
MERGED_7C4_DMSO_ATAC_BW="${OUTDIR}/7c4_dmso_atac_merged.bw"
MERGED_7C4_DTAG_ATAC_BW="${OUTDIR}/7c4_dtag_atac_merged.bw"
MERGED_6F8_DMSO_BCL11A_BW="${OUTDIR}/6f8_dmso_bcl11a_merged.bw"
MERGED_6F8_DTAG_BCL11A_BW="${OUTDIR}/6f8_dtag_bcl11a_merged.bw"
MERGED_7C4_DMSO_BCL11A_BW="${OUTDIR}/7c4_dmso_bcl11a_merged.bw"
MERGED_7C4_DTAG_BCL11A_BW="${OUTDIR}/7c4_dtag_bcl11a_merged.bw"
MERGED_6F8_DMSO_NFYA_BW="${OUTDIR}/6f8_dmso_nfya_merged.bw"
MERGED_6F8_DTAG_NFYA_BW="${OUTDIR}/6f8_dtag_nfya_merged.bw"
MERGED_7C4_DMSO_NFYA_BW="${OUTDIR}/7c4_dmso_nfya_merged.bw"
MERGED_7C4_DTAG_NFYA_BW="${OUTDIR}/7c4_dtag_nfya_merged.bw"
ENVEOF

log_info "Wrote path env: ${ENV_FILE}"
log_info "01_merge_bigwigs: done"
