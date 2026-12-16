#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"

CONFIG=""; SAMPLES_TSV=""; STRICT=false
while [[ $# -gt 0 ]]; do
    case "$1" in
        --config)      CONFIG="$2";      shift 2 ;;
        --samples-tsv) SAMPLES_TSV="$2"; shift 2 ;;
        --strict)      STRICT=true;      shift ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done
[[ -z "${CONFIG}" ]] && { echo "Missing --config" >&2; exit 1; }
# shellcheck disable=SC1090
source "${CONFIG}"

N_ERR=0; N_WARN=0
declare -a ERRORS=() WARNINGS=()

_err()  { ERRORS+=("$1");  N_ERR=$((N_ERR+1)); }
_warn() { WARNINGS+=("$1"); N_WARN=$((N_WARN+1)); }

check_file() {
    local name="$1" path="$2" required="${3:-true}"
    if [[ -z "${path}" ]]; then
        [[ "${required}" == "true" ]] && _err "${name}: not set in config" \
                                       || _warn "${name}: not set (optional)"
        return
    fi
    if [[ ! -e "${path}" ]]; then
        [[ "${required}" == "true" ]] && _err "${name}: missing → ${path}" \
                                       || _warn "${name}: missing (optional) → ${path}"
    elif [[ ! -r "${path}" ]]; then
        _err "${name}: not readable → ${path}"
    fi
    return 0
}

check_dir() {
    local name="$1" path="$2"
    [[ -d "${path}" ]] || _err "${name}: directory missing → ${path}"
}

log_info "── Preflight: checking config-referenced inputs ──"

check_file CHROM_SIZES "${CHROM_SIZES:-}"
check_file GENOME_FA   "${GENOME_FA:-}"
check_file BLACKLIST   "${BLACKLIST:-}" false

check_dir  SUBCLASS_DIR    "${SUBCLASS_DIR:-}"
check_file WT_GATA1_PEAKS  "${WT_GATA1_PEAKS:-}"
check_file WT_ATAC_PEAKS   "${WT_ATAC_PEAKS:-}"
check_file WT_ATAC_BW      "${WT_ATAC_BW:-}"
check_file WT_GATA1_BW     "${WT_GATA1_BW:-}" false
check_file WT_NFY_BW       "${WT_NFY_BW:-}"   false

for sc in gata1_only bcl11a_gata1 bcl11a_gata1_nfya gata1_nfya \
          bcl11a_only bcl11a_nfya nfya_only atac_only; do
    check_file "subclass:${sc}" "${SUBCLASS_DIR}/${sc}.bed"
done

check_file MOTIF_BCL11A "${MOTIF_BCL11A:-}" false
check_file MOTIF_GATA1  "${MOTIF_GATA1:-}"  false
check_file MOTIF_NFYA   "${MOTIF_NFYA:-}"   false

for v in ATAC_DIFF_6F8 ATAC_DIFF_7C4 \
         BCL11A_DIFF_6F8 BCL11A_DIFF_7C4 \
         NFY_DIFF_6F8 NFY_DIFF_7C4 \
         RNA_DIFF_6F8 RNA_DIFF_7C4 \
         ATAC_PEAKS_6F8_DMSO ATAC_PEAKS_7C4_DMSO \
         BCL11A_PEAKS_6F8_DMSO BCL11A_PEAKS_7C4_DMSO; do
    check_file "${v}" "${!v:-}"
done

if [[ -n "${SAMPLES_TSV}" && -f "${SAMPLES_TSV}" ]]; then
    log_info "── Preflight: checking samples.tsv per-sample files ──"
    while IFS=$'\t' read -r sid clone cond rep assay bam bw peaks; do
        [[ "${sid}" =~ ^# ]] && continue
        [[ -z "${sid}" ]] && continue
        for col in bw peaks; do
            val="${!col}"
            [[ "${val}" == "NA" || -z "${val}" ]] && continue
            resolved="${val}"
            [[ "${val}" != /* ]] && resolved="${DATA_DIR}/${val}"
            [[ -e "${resolved}" ]] || _warn "sample ${sid} ${col}: missing → ${resolved}"
        done
    done < "${SAMPLES_TSV}"
else
    _warn "samples.tsv not provided or missing — skipping per-sample file checks"
fi

log_info "── Preflight: checking required tools ──"
load_bedtools  || _err  "bedtools could not be loaded"
load_deeptools || _err  "deeptools could not be loaded"
load_python    || _err  "python (with pandas/numpy/matplotlib/sklearn) could not be loaded"
load_dependency "homer" "annotatePeaks.pl" || _err "homer could not be loaded"
command -v fimo >/dev/null 2>&1 || [[ -x "${HOME}/miniconda3/bin/fimo" ]] \
    || _warn "fimo not found (needed only by the FIMO scan step)"
command -v pyGenomeTracks >/dev/null 2>&1 \
    || _warn "pyGenomeTracks not found (needed only by the browser-tracks step)"

echo
log_info "════════════ PREFLIGHT SUMMARY ════════════"
if [[ ${N_WARN} -gt 0 ]]; then
    log_warn "${N_WARN} warning(s):"
    for w in "${WARNINGS[@]}"; do echo "    [warn]  ${w}" >&2; done
fi
if [[ ${N_ERR} -gt 0 ]]; then
    log_error "${N_ERR} error(s):"
    for e in "${ERRORS[@]}"; do echo "    [ERROR] ${e}" >&2; done
    log_error "Preflight FAILED — fix the above before running the pipeline."
    exit 1
fi
if [[ "${STRICT}" == "true" && ${N_WARN} -gt 0 ]]; then
    log_error "Preflight failed under --strict (warnings present)."
    exit 1
fi
log_info "Preflight PASSED${N_WARN:+ (with ${N_WARN} warning(s))}."
log_info "00_preflight: done"
