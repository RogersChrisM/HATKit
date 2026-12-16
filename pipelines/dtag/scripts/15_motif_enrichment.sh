#!/usr/bin/env bash
# 15_motif_enrichment.sh — HOMER findMotifsGenome.pl on gained/lost ATAC peaks
#
# Run twice per clone per direction (gained/lost):
#   Background 1: WT ATAC consensus peaks
#     → What's special about these sites relative to the WT-accessible baseline?
#   Background 2: DMSO clone consensus peaks
#     → What's special about these sites relative to same-clone open chromatin?
#
# Outputs per clone per direction per background: a HOMER output directory
# containing knownResults.txt (known-motif enrichment only — run uses -nomotif,
# so no de novo homerMotifs are produced).
# The fig_motif step reads knownResults.txt for plotting.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"


ATAC_UP_6F8=""; ATAC_DOWN_6F8=""
ATAC_UP_7C4=""; ATAC_DOWN_7C4=""
BG_WT=""; BG_DMSO_6F8=""; BG_DMSO_7C4=""
GENOME="hg19"; THREADS=8; OUTDIR=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --atac-up-6f8)        ATAC_UP_6F8="$2";   shift 2 ;;
        --atac-down-6f8)      ATAC_DOWN_6F8="$2"; shift 2 ;;
        --atac-up-7c4)        ATAC_UP_7C4="$2";   shift 2 ;;
        --atac-down-7c4)      ATAC_DOWN_7C4="$2"; shift 2 ;;
        --background-wt)      BG_WT="$2";          shift 2 ;;
        --background-dmso-6f8) BG_DMSO_6F8="$2";  shift 2 ;;
        --background-dmso-7c4) BG_DMSO_7C4="$2";  shift 2 ;;
        --genome)             GENOME="$2";         shift 2 ;;
        --threads)            THREADS="$2";        shift 2 ;;
        --outdir)             OUTDIR="$2";         shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done

load_dependency "homer" "findMotifsGenome.pl" || exit 1
load_bedtools           || exit 1   # needed to strip foreground from background
mkdir -p "${OUTDIR}"

# Helper: run findMotifsGenome if output directory doesn't exist
run_homer() {
    local label="$1"      # e.g. "6f8_gained_wt_bg"
    local fg_bed="$2"     # foreground BED
    local bg_bed="$3"     # background BED
    local outsubdir="${OUTDIR}/${label}"

    if [[ -f "${outsubdir}/knownResults.txt" ]]; then
        log_info "  Exists, skipping: ${label}"
        return 0
    fi

    local n_fg; n_fg=$(wc -l < "${fg_bed}")
    if [[ "${n_fg}" -lt 10 ]]; then
        log_info "  [WARN] Too few foreground peaks (${n_fg}) for ${label}, skipping"
        return 0
    fi

    # Strip the foreground from the background so the background is a genuine
    # contrast set (never contains the foreground peaks it is compared against).
    local bg_stripped="${OUTDIR}/${label}.bg_stripped.bed"
    bedtools intersect -a "${bg_bed}" -b "${fg_bed}" -v > "${bg_stripped}"
    local n_bg; n_bg=$(wc -l < "${bg_stripped}")
    if [[ "${n_bg}" -lt 10 ]]; then
        log_warn "Background for ${label} has ${n_bg} peaks after stripping foreground — skipping"
        return 0
    fi

    log_info "  findMotifsGenome: ${label} (fg=${n_fg}, bg=${n_bg} after fg-strip)..."
    mkdir -p "${outsubdir}"
    findMotifsGenome.pl \
        "${fg_bed}" \
        "${GENOME}" \
        "${outsubdir}" \
        -bg "${bg_stripped}" \
        -size given \
        -p "${THREADS}" \
        -nomotif \
        2>"${OUTDIR}/${label}.log" \
        || log_warn "HOMER returned non-zero for ${label} (check log)"
    # HOMER can exit 0 even when it crashes — verify the expected output exists.
    if [[ -s "${outsubdir}/knownResults.txt" ]]; then
        log_info "  Done: ${label}"
    else
        log_warn "No knownResults.txt for ${label} — it will be missing from the index (see ${label}.log)"
    fi
}

# ── 6F8 gained ATAC peaks ─────────────────────────────────────────────────────
log_info "Motif enrichment: 6F8 gained peaks (2 backgrounds)..."
run_homer "6f8_gained_wt_bg"   "${ATAC_UP_6F8}" "${BG_WT}"
run_homer "6f8_gained_dmso_bg" "${ATAC_UP_6F8}" "${BG_DMSO_6F8}"

# ── 6F8 lost ATAC peaks ───────────────────────────────────────────────────────
log_info "Motif enrichment: 6F8 lost peaks (2 backgrounds)..."
run_homer "6f8_lost_wt_bg"   "${ATAC_DOWN_6F8}" "${BG_WT}"
run_homer "6f8_lost_dmso_bg" "${ATAC_DOWN_6F8}" "${BG_DMSO_6F8}"

# ── 7C4 gained ATAC peaks ─────────────────────────────────────────────────────
log_info "Motif enrichment: 7C4 gained peaks (2 backgrounds)..."
run_homer "7c4_gained_wt_bg"   "${ATAC_UP_7C4}" "${BG_WT}"
run_homer "7c4_gained_dmso_bg" "${ATAC_UP_7C4}" "${BG_DMSO_7C4}"

# ── 7C4 lost ATAC peaks ───────────────────────────────────────────────────────
log_info "Motif enrichment: 7C4 lost peaks (2 backgrounds)..."
run_homer "7c4_lost_wt_bg"   "${ATAC_DOWN_7C4}" "${BG_WT}"
run_homer "7c4_lost_dmso_bg" "${ATAC_DOWN_7C4}" "${BG_DMSO_7C4}"

# ── Write index of all outputs ────────────────────────────────────────────────
{
    echo -e "label\tclone\tdirection\tbackground\tknownResults"
    for d in "${OUTDIR}"/*/; do
        label="${d%/}"; label="${label##*/}"
        kr="${d}knownResults.txt"
        [[ -f "${kr}" ]] || continue
        clone="${label%%_*}"
        [[ "${label}" == *gained* ]] && dir="gained" || dir="lost"
        [[ "${label}" == *wt_bg* ]] && bg="wt" || bg="dmso"
        echo -e "${label}\t${clone^^}\t${dir}\t${bg}\t${kr}"
    done
} > "${OUTDIR}/motif_enrichment_index.tsv"

log_info "15_motif_enrichment: done. Index: ${OUTDIR}/motif_enrichment_index.tsv"
