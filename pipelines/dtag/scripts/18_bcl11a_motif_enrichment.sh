#!/usr/bin/env bash
# 18_bcl11a_motif_enrichment.sh — HOMER findMotifsGenome on gained/lost BCL11A
#   CUT&RUN sites (the parallel to step 15's ATAC analysis). Addresses "what
#   sequence features mark the sites BCL11A moves TO / FROM after GATA1 loss".
#
# Foreground: BCL11A gained/lost sig peaks (from step 10 output).
# Two backgrounds per foreground:
#   1. same-clone DMSO BCL11A consensus peaks (what's special vs baseline binding)
#   2. WT GATA1 consensus peaks (is redistribution GATA1-motif-driven)
# Foreground is stripped from each background (bedtools intersect -v), consistent
# with step 15.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"

GAINED_6F8=""; LOST_6F8=""; GAINED_7C4=""; LOST_7C4=""
BG_DMSO_6F8=""; BG_DMSO_7C4=""; BG_WT_GATA1=""
GENOME="hg19"; THREADS=8; OUTDIR=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --gained-6f8)        GAINED_6F8="$2"; shift 2 ;;
        --lost-6f8)          LOST_6F8="$2";   shift 2 ;;
        --gained-7c4)        GAINED_7C4="$2"; shift 2 ;;
        --lost-7c4)          LOST_7C4="$2";   shift 2 ;;
        --background-dmso-6f8) BG_DMSO_6F8="$2"; shift 2 ;;
        --background-dmso-7c4) BG_DMSO_7C4="$2"; shift 2 ;;
        --background-wt-gata1) BG_WT_GATA1="$2"; shift 2 ;;
        --genome)            GENOME="$2";     shift 2 ;;
        --threads)           THREADS="$2";    shift 2 ;;
        --outdir)            OUTDIR="$2";     shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done

load_dependency "homer" "findMotifsGenome.pl" || exit 1
load_bedtools           || exit 1
mkdir -p "${OUTDIR}"

run_homer() {
    local label="$1" fg_bed="$2" bg_bed="$3"
    local outsubdir="${OUTDIR}/${label}"

    [[ -f "${outsubdir}/knownResults.txt" ]] && { log_info "  Exists, skipping: ${label}"; return 0; }
    [[ -f "${fg_bed}" ]] || { log_warn "foreground BED missing for ${label}: ${fg_bed}"; return 0; }
    [[ -f "${bg_bed}" ]] || { log_warn "background BED missing for ${label}: ${bg_bed}"; return 0; }

    local n_fg; n_fg=$(wc -l < "${fg_bed}")
    if [[ "${n_fg}" -lt 10 ]]; then
        log_warn "Too few foreground peaks (${n_fg}) for ${label}, skipping"
        return 0
    fi

    local bg_stripped="${OUTDIR}/${label}.bg_stripped.bed"
    bedtools intersect -a "${bg_bed}" -b "${fg_bed}" -v > "${bg_stripped}"
    local n_bg; n_bg=$(wc -l < "${bg_stripped}")
    if [[ "${n_bg}" -lt 10 ]]; then
        log_warn "Background for ${label} has ${n_bg} peaks after fg-strip — skipping"
        return 0
    fi

    log_info "  findMotifsGenome: ${label} (fg=${n_fg}, bg=${n_bg})..."
    mkdir -p "${outsubdir}"
    findMotifsGenome.pl \
        "${fg_bed}" "${GENOME}" "${outsubdir}" \
        -bg "${bg_stripped}" \
        -size given -p "${THREADS}" -nomotif \
        2>"${OUTDIR}/${label}.log" \
        || log_warn "HOMER returned non-zero for ${label} (check log)"
    if [[ -s "${outsubdir}/knownResults.txt" ]]; then
        log_info "  Done: ${label}"
    else
        log_warn "No knownResults.txt for ${label} — missing from index (see ${label}.log)"
    fi
}

log_info "BCL11A motif enrichment: 6F8"
run_homer "6f8_bcl11a_gained_dmso_bg"  "${GAINED_6F8}" "${BG_DMSO_6F8}"
run_homer "6f8_bcl11a_gained_gata1_bg" "${GAINED_6F8}" "${BG_WT_GATA1}"
run_homer "6f8_bcl11a_lost_dmso_bg"    "${LOST_6F8}"   "${BG_DMSO_6F8}"
run_homer "6f8_bcl11a_lost_gata1_bg"   "${LOST_6F8}"   "${BG_WT_GATA1}"

log_info "BCL11A motif enrichment: 7C4"
run_homer "7c4_bcl11a_gained_dmso_bg"  "${GAINED_7C4}" "${BG_DMSO_7C4}"
run_homer "7c4_bcl11a_gained_gata1_bg" "${GAINED_7C4}" "${BG_WT_GATA1}"
run_homer "7c4_bcl11a_lost_dmso_bg"    "${LOST_7C4}"   "${BG_DMSO_7C4}"
run_homer "7c4_bcl11a_lost_gata1_bg"   "${LOST_7C4}"   "${BG_WT_GATA1}"

# ── Index of outputs (same schema as step 15, for a shared plotting path) ─────
{
    echo -e "label\tclone\tdirection\tbackground\tknownResults"
    for d in "${OUTDIR}"/*/; do
        label="${d%/}"; label="${label##*/}"
        kr="${d}knownResults.txt"
        [[ -f "${kr}" ]] || continue
        clone="${label%%_*}"
        [[ "${label}" == *gained* ]] && dir="gained" || dir="lost"
        if   [[ "${label}" == *dmso_bg*  ]]; then bg="dmso"
        elif [[ "${label}" == *gata1_bg* ]]; then bg="wt_gata1"
        else bg="unknown"; fi
        echo -e "${label}\t${clone^^}\t${dir}\t${bg}\t${kr}"
    done
} > "${OUTDIR}/motif_enrichment_index.tsv"

log_info "18_bcl11a_motif_enrichment: done. Index: ${OUTDIR}/motif_enrichment_index.tsv"
