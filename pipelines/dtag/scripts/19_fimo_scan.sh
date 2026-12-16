#!/usr/bin/env bash
# 19_fimo_scan.sh — FIMO scan of the configured motifs (BCL11A / GATA1 / NF-YA)
#   across the redistribution site sets, so the motif content of the sites
#   BCL11A moves to/from can be quantified directly (complements the HOMER
#   enrichment in steps 15/19).
#
# For each site set: bedtools getfasta → fimo (per motif) → count the fraction of
# sites carrying ≥1 motif hit at FIMO_THRESH. Writes one tidy summary table.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"

GENOME_FA=""; FIMO_THRESH="1e-4"; OUTDIR=""
MOTIF_BCL11A=""; MOTIF_GATA1=""; MOTIF_NFYA=""
# site sets (label:path pairs are collected into arrays)
declare -a SITE_LABELS=() SITE_BEDS=()
add_site() { SITE_LABELS+=("$1"); SITE_BEDS+=("$2"); }

while [[ $# -gt 0 ]]; do
    case "$1" in
        --genome-fa)     GENOME_FA="$2";     shift 2 ;;
        --fimo-thresh)   FIMO_THRESH="$2";   shift 2 ;;
        --motif-bcl11a)  MOTIF_BCL11A="$2";  shift 2 ;;
        --motif-gata1)   MOTIF_GATA1="$2";   shift 2 ;;
        --motif-nfya)    MOTIF_NFYA="$2";    shift 2 ;;
        --site)          add_site "${2%%=*}" "${2#*=}"; shift 2 ;;  # --site label=/path.bed
        --outdir)        OUTDIR="$2";        shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done
[[ -z "${GENOME_FA}" || -z "${OUTDIR}" ]] && { echo "Missing --genome-fa/--outdir" >&2; exit 1; }
[[ ${#SITE_BEDS[@]} -eq 0 ]] && { echo "No --site entries given" >&2; exit 1; }

load_bedtools || exit 1

# ── Resolve fimo (prefer PATH, then the known conda location) ─────────────────
FIMO_BIN=""
if command -v fimo >/dev/null 2>&1; then
    FIMO_BIN="$(command -v fimo)"
elif [[ -x "${HOME}/miniconda3/bin/fimo" ]]; then
    FIMO_BIN="${HOME}/miniconda3/bin/fimo"
else
    log_error "fimo not found (PATH or ~/miniconda3/bin/fimo). Cannot run FIMO scan."
    exit 1
fi
log_info "Using fimo: ${FIMO_BIN}"

mkdir -p "${OUTDIR}"

# Motif label:meme pairs (skip any that were not provided)
declare -a MOTIF_LABELS=() MOTIF_MEMES=()
[[ -n "${MOTIF_BCL11A}" ]] && { MOTIF_LABELS+=("BCL11A"); MOTIF_MEMES+=("${MOTIF_BCL11A}"); }
[[ -n "${MOTIF_GATA1}"  ]] && { MOTIF_LABELS+=("GATA1");  MOTIF_MEMES+=("${MOTIF_GATA1}"); }
[[ -n "${MOTIF_NFYA}"   ]] && { MOTIF_LABELS+=("NFYA");   MOTIF_MEMES+=("${MOTIF_NFYA}"); }
[[ ${#MOTIF_MEMES[@]} -eq 0 ]] && { log_error "No motif MEME files provided"; exit 1; }

SUMMARY="${OUTDIR}/fimo_motif_content_summary.tsv"
echo -e "site_set\tmotif\tn_sites\tn_sites_with_motif\tfrac_with_motif\tn_hits_total" > "${SUMMARY}"

for i in "${!SITE_BEDS[@]}"; do
    slabel="${SITE_LABELS[$i]}"
    sbed="${SITE_BEDS[$i]}"
    if [[ ! -f "${sbed}" ]]; then
        log_warn "site BED missing, skipping: ${slabel} → ${sbed}"; continue
    fi
    # grep -c always prints exactly one integer (0 when nothing matches) and may
    # exit 1 on a zero count; the assignment masks that exit under set -e. Do NOT
    # add `|| echo 0` — that appends a second line and corrupts the -lt test.
    n_sites=$(grep -cvE '^(#|$)' "${sbed}" || true)
    [[ -z "${n_sites}" ]] && n_sites=0
    if [[ "${n_sites}" -lt 1 ]]; then
        log_warn "site set ${slabel} is empty, skipping"; continue
    fi

    # Extract sequences (headers are chr:start-end → unique per site)
    fa="${OUTDIR}/${slabel}.fa"
    bedtools getfasta -fi "${GENOME_FA}" -bed "${sbed}" -fo "${fa}"

    for j in "${!MOTIF_MEMES[@]}"; do
        mlabel="${MOTIF_LABELS[$j]}"
        meme="${MOTIF_MEMES[$j]}"
        [[ -f "${meme}" ]] || { log_warn "motif MEME missing: ${meme}"; continue; }
        fdir="${OUTDIR}/${slabel}__${mlabel}"
        log_info "  FIMO: ${slabel} × ${mlabel}"
        "${FIMO_BIN}" --thresh "${FIMO_THRESH}" --oc "${fdir}" --verbosity 1 \
            "${meme}" "${fa}" 2>"${fdir}.log" \
            || log_warn "fimo non-zero for ${slabel} × ${mlabel} (check log)"

        # Parse fimo.tsv — count unique sequences (sites) with ≥1 hit.
        # NOTE: do NOT use pandas comment='#'; FIMO appends comment lines AND the
        # header is not commented. Parse in awk, skipping blank/comment lines.
        local_tsv="${fdir}/fimo.tsv"
        if [[ -s "${local_tsv}" ]]; then
            read -r n_with n_hits < <(
                awk -F'\t' '
                    NR==1 { for(c=1;c<=NF;c++) if($c=="sequence_name") sn=c; next }
                    /^#/ || NF<2 { next }
                    sn && $sn!="" { seen[$sn]=1; hits++ }
                    END { print length(seen)"\t"hits+0 }
                ' "${local_tsv}"
            )
        else
            n_with=0; n_hits=0
        fi
        frac=$(awk -v a="${n_with}" -v b="${n_sites}" 'BEGIN{ printf (b>0)? "%.4f":"NA", a/b }')
        echo -e "${slabel}\t${mlabel}\t${n_sites}\t${n_with}\t${frac}\t${n_hits}" >> "${SUMMARY}"
    done
done

log_info "19_fimo_scan: done. Summary: ${SUMMARY}"
