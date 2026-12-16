#!/usr/bin/env bash
# 22_browser_tracks.sh — browser-region step, two modes.
#
# DEFAULT (candidate mode): emit a small, data-driven BED3 of candidate regions
#   (candidate_regions.bed, ~N entries) drawn from this run's strongest BCL11A and
#   ATAC redistribution loci, for visual inspection / hand-curation in the St. Jude
#   private browser. Needs only Python (pandas); does NOT require pyGenomeTracks.
#   Delegates selection to 22_candidate_regions.py.
#
# --generate-tracks: additionally render single-locus pyGenomeTracks snapshots
#   (ATAC/BCL11A/NF-YA, DMSO vs dTAG) at the loci. Loci come from --loci-bed if
#   given (e.g. your curated set), otherwise the freshly generated candidate BED.
#   Requires pyGenomeTracks + step 01's merged_bw_paths.env.
#
# The intended workflow: run the pipeline (default) -> inspect candidate_regions.bed
# in the browser -> curate a loci BED -> set BROWSER_LOCI_BED and re-run this step
# with --generate-tracks if you want rendered PNGs as well.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"

GENERATE_TRACKS=false
RUN_DIR=""; CHROM_SIZES=""; WINDOW=25000; N_CAND=10
CLONES="6f8 7c4"; LFC_THRESH=1.0; PVAL_THRESH=0.05
MERGED_ENV=""; LOCI_BED=""; OUTDIR=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --generate-tracks) GENERATE_TRACKS=true; shift ;;
        --run-dir)      RUN_DIR="$2";      shift 2 ;;
        --chrom-sizes)  CHROM_SIZES="$2";  shift 2 ;;
        --window)       WINDOW="$2";       shift 2 ;;
        --n-candidates) N_CAND="$2";       shift 2 ;;
        --clones)       CLONES="$2";       shift 2 ;;   # space-sep, e.g. "6f8 7c4"
        --lfc-thresh)   LFC_THRESH="$2";   shift 2 ;;
        --pval-thresh)  PVAL_THRESH="$2";  shift 2 ;;
        --merged-env)   MERGED_ENV="$2";   shift 2 ;;
        --loci-bed)     LOCI_BED="$2";     shift 2 ;;
        --outdir)       OUTDIR="$2";       shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done
[[ -z "${OUTDIR}" ]] && { echo "Missing --outdir" >&2; exit 1; }
mkdir -p "${OUTDIR}"

CANDIDATE_BED="${OUTDIR}/candidate_regions.bed"

# ── Produce the candidate-region BED3 ─────────────────────────────────────────
# If the user supplied a curated --loci-bed, re-emit its first 3 columns as the
# canonical BED3 (comments/track lines stripped). Otherwise derive it from the
# run's redistribution outputs via the Python selector.
generate_candidates() {
    if [[ -n "${LOCI_BED}" ]]; then
        [[ -f "${LOCI_BED}" ]] || { log_error "--loci-bed not found: ${LOCI_BED}"; exit 1; }
        log_info "Using supplied --loci-bed; emitting BED3 from ${LOCI_BED}"
        awk 'BEGIN{FS=OFS="\t"} /^#|^track|^browser/ {next} NF>=3 {print $1,$2,$3}' \
            "${LOCI_BED}" > "${CANDIDATE_BED}"
        return 0
    fi
    [[ -z "${RUN_DIR}" || -z "${CHROM_SIZES}" ]] && {
        log_error "candidate mode needs --run-dir and --chrom-sizes (or --loci-bed)"; exit 1; }
    load_python || exit 1
    log_info "Selecting ~${N_CAND} candidate regions (window=${WINDOW}bp, clones=${CLONES})"
    python3 "${SCRIPT_DIR}/22_candidate_regions.py" \
        --run-dir     "${RUN_DIR}" \
        --chrom-sizes "${CHROM_SIZES}" \
        --clones      "${CLONES}" \
        --window      "${WINDOW}" \
        --n           "${N_CAND}" \
        --lfc-thresh  "${LFC_THRESH}" \
        --pval-thresh "${PVAL_THRESH}" \
        --outdir      "${OUTDIR}"
}

generate_candidates
n_regions=$(grep -cvE '^(#|$)' "${CANDIDATE_BED}" || true)
[[ -z "${n_regions}" ]] && n_regions=0
log_info "Candidate regions written: ${CANDIDATE_BED} (${n_regions} regions)"

# ── Default mode stops here ───────────────────────────────────────────────────
if [[ "${GENERATE_TRACKS}" != "true" ]]; then
    log_info "22_browser_tracks: done (candidate mode). Inspect ${CANDIDATE_BED} in the browser."
    log_info "  Re-run with --generate-tracks to also render pyGenomeTracks PNGs."
    exit 0
fi

# ── --generate-tracks: render pyGenomeTracks snapshots ────────────────────────
if ! command -v pyGenomeTracks >/dev/null 2>&1; then
    log_error "pyGenomeTracks not found. Install with: pip install pyGenomeTracks"
    log_error "(Track rendering is optional — candidate_regions.bed is already written.)"
    exit 1
fi
[[ -z "${MERGED_ENV}" ]] && { log_error "--generate-tracks needs --merged-env"; exit 1; }
[[ -f "${MERGED_ENV}" ]] || { log_error "merged_bw_paths.env not found: ${MERGED_ENV}"; exit 1; }
# shellcheck disable=SC1090
source "${MERGED_ENV}"

# Loci to render: curated --loci-bed if given, else the candidate BED.
RENDER_BED="${CANDIDATE_BED}"
[[ -n "${LOCI_BED}" ]] && RENDER_BED="${LOCI_BED}"
[[ -s "${RENDER_BED}" ]] || { log_warn "No regions to render in ${RENDER_BED}; nothing to do."; exit 0; }

# ── Colours per assay ─────────────────────────────────────────────────────────
COL_ATAC="#2C7FB8"; COL_BCL11A="#D6604D"; COL_NFYA="#9E7EC9"

# Build a tracks.ini for one clone (uppercased var suffix, e.g. 6F8)
build_ini() {
    local clone_uc="$1" ini="$2"
    local a_dmso a_dtag b_dmso b_dtag n_dmso n_dtag
    a_dmso="MERGED_${clone_uc}_DMSO_ATAC_BW";   a_dtag="MERGED_${clone_uc}_DTAG_ATAC_BW"
    b_dmso="MERGED_${clone_uc}_DMSO_BCL11A_BW"; b_dtag="MERGED_${clone_uc}_DTAG_BCL11A_BW"
    n_dmso="MERGED_${clone_uc}_DMSO_NFYA_BW";   n_dtag="MERGED_${clone_uc}_DTAG_NFYA_BW"

    : > "${ini}"
    _track() {  # name, file_var, color, overlay(true/false)
        local name="$1" fvar="$2" color="$3" overlay="$4"
        local file="${!fvar:-}"
        [[ -z "${file}" || ! -f "${file}" ]] && { log_warn "  track file missing (${fvar}); skipping"; return; }
        {
            echo "[${name}]"
            echo "file = ${file}"
            echo "title = ${name}"
            echo "height = 3"
            echo "color = ${color}"
            echo "min_value = 0"
            echo "file_type = bigwig"
            [[ "${overlay}" == "true" ]] && echo "overlay_previous = share-y"
            echo ""
        } >> "${ini}"
    }
    _track "ATAC ${clone_uc} DMSO"   "${a_dmso}" "${COL_ATAC}"   false
    _track "ATAC ${clone_uc} dTAG"   "${a_dtag}" "#F4A582"       true
    _track "BCL11A ${clone_uc} DMSO" "${b_dmso}" "${COL_BCL11A}" false
    _track "BCL11A ${clone_uc} dTAG" "${b_dtag}" "#B2182B"       true
    _track "NF-YA ${clone_uc} DMSO"  "${n_dmso}" "${COL_NFYA}"   false
    _track "NF-YA ${clone_uc} dTAG"  "${n_dtag}" "#6A51A3"       true
    { echo "[x-axis]"; echo "where = bottom"; } >> "${ini}"
}

for clone in ${CLONES}; do
    clone_uc="${clone^^}"
    ini="${OUTDIR}/tracks_${clone}.ini"
    log_info "Building track config for ${clone_uc}"
    build_ini "${clone_uc}" "${ini}"

    while IFS=$'\t' read -r chr start end name rest; do
        [[ "${chr}" =~ ^# || -z "${chr}" ]] && continue
        region="${chr}:${start}-${end}"
        safe_name="${name:-${chr}_${start}}"
        out="${OUTDIR}/${clone}_${safe_name}.png"
        log_info "  ${clone_uc} @ ${safe_name} (${region})"
        pyGenomeTracks --tracks "${ini}" --region "${region}" \
            --title "${safe_name} — ${clone_uc}" \
            --outFileName "${out}" 2>"${OUTDIR}/${clone}_${safe_name}.log" \
            || log_warn "pyGenomeTracks failed for ${clone_uc} @ ${safe_name} (check log)"
    done < "${RENDER_BED}"
done

log_info "22_browser_tracks: done (tracks mode). Snapshots + candidate BED in ${OUTDIR}"
