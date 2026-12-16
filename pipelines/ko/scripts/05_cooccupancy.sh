#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — shared utils from <repo>/lib
# =============================================================================
# 05_cooccupancy.sh
# Intersect KO consensus peaks (ATAC, GATA1, NF-YA) against WT subclass BEDs.
#
# Checkpoint: skips any label whose _vs_subclasses.tsv already exists.
# =============================================================================

set -euo pipefail

source "${HATKIT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}/lib/shell_utils.sh"

load_dependency "bedtools" || { echo "ERROR: bedtools not available" >&2; exit 1; }

OUT="${STEP_OUT_DIR}"
mkdir -p "${OUT}/overlap_beds"

# ── NF-YA partitioning ───────────────────────────────────────────────────────
# Everything is still COMPUTED; only presentation is split.
#   wholly NF-YA (nfya_* labels, GATA1 n NF-YA)  -> nfya/
#   mixed files (KO-vs-WT overlap, *_vs_subclasses) -> main file carries the
#     NF-YA-free rows; nfya/ carries the COMPLETE table (all rows), so the
#     NF-YA view is never truncated.
mkdir -p "${OUT}/nfya" "${OUT}/overlap_beds/nfya"

NFYA_SUBCLASSES=" bcl11a_gata1_nfya bcl11a_nfya gata1_nfya nfya_only "

# PRIMARY (NF-YA-free) subclass list. The full 8-class list is SUBCLASS_ORDER.
declare -a PRIMARY_SUBCLASS_ORDER=(bcl11a_gata1 bcl11a_only gata1_only atac_only)

is_nfya_subclass() { case "${NFYA_SUBCLASSES}" in *" $1 "*) return 0 ;; *) return 1 ;; esac; }
is_nfya_label()    { case "$1" in nfya_*) return 0 ;; *) return 1 ;; esac; }

declare -a SUBCLASS_ORDER=(
    bcl11a_gata1_nfya bcl11a_gata1 bcl11a_nfya gata1_nfya
    bcl11a_only gata1_only nfya_only atac_only
)

declare -A SUBCLASS_BEDS=(
    [bcl11a_gata1_nfya]="${WT_BCL11A_GATA1_NFYA}"
    [bcl11a_gata1]="${WT_BCL11A_GATA1}"
    [bcl11a_nfya]="${WT_BCL11A_NFYA}"
    [gata1_nfya]="${WT_GATA1_NFYA}"
    [bcl11a_only]="${WT_BCL11A_ONLY}"
    [gata1_only]="${WT_GATA1_ONLY}"
    [nfya_only]="${WT_NFYA_ONLY}"
    [atac_only]="${WT_ATAC_ONLY}"
)

# ── KO vs WT consensus overlap ────────────────────────────────────────────────
# Emitted once per output file over an explicit assay list, so the primary and
# _nfya versions are each generated NATIVELY -- never parsed out of the other.
emit_overlap_table() {
    local out_tsv="$1"; shift
    local assays=("$@")

    if [[ -f "${out_tsv}" ]]; then
        echo "  CHECKPOINT: $(basename "${out_tsv}") exists — skipping"
        return 0
    fi
    echo "[$(date '+%H:%M:%S')] KO vs WT consensus overlap (${assays[*]}) -> $(basename "${out_tsv}")..."
    {
        echo -e "assay\tclone\twt_peaks\tko_peaks\toverlap\tpct_ko_in_wt\tpct_wt_in_ko"
        for assay in "${assays[@]}"; do
            for clone in ko51 ko56; do
                case "${assay}_${clone}" in
                    gata1_ko51) ko_bed="${GATA1_KO51_CONSENSUS}" ;;
                    gata1_ko56) ko_bed="${GATA1_KO56_CONSENSUS}" ;;
                    nfya_ko51)  ko_bed="${NFYA_KO51_CONSENSUS}"  ;;
                    nfya_ko56)  ko_bed="${NFYA_KO56_CONSENSUS}"  ;;
                esac
                case "${assay}" in
                    gata1) wt_bed="${WT_GATA1_CONSENSUS}" ;;
                    nfya)  wt_bed="${WT_NFYA_CONSENSUS}"  ;;
                esac
                wt_n="$(wc -l < "${wt_bed}")"
                ko_n="$(wc -l < "${ko_bed}")"
                overlap_n="$(bedtools intersect -a "${ko_bed}" -b "${wt_bed}" -u | wc -l)"
                wt_in_ko="$(bedtools intersect -a "${wt_bed}" -b "${ko_bed}" -u | wc -l)"
                python3 -c "
ko=${ko_n}; wt=${wt_n}; ov=${overlap_n}; wi=${wt_in_ko}
pct_ko = f'{ov/ko*100:.1f}' if ko > 0 else 'NA'
pct_wt = f'{wi/wt*100:.1f}' if wt > 0 else 'NA'
print(f'${assay}\t${clone}\t{wt}\t{ko}\t{ov}\t{pct_ko}\t{pct_wt}')
"
            done
        done
    } > "${out_tsv}"
    echo "  Written: ${out_tsv#${OUT}/}"
    cat "${out_tsv}"
}

# PRIMARY: GATA1 only (NF-YA-free). Secondary _nfya copy: complete table.
emit_overlap_table "${OUT}/ko_vs_wt_consensus_overlap.tsv" gata1
emit_overlap_table "${OUT}/nfya/ko_vs_wt_consensus_overlap_nfya.tsv" gata1 nfya

# ── Per-subclass intersection ─────────────────────────────────────────────────
# Emit one subclass table over an explicit subclass list. Called once per
# output file, so the primary and _nfya versions are each generated NATIVELY --
# never by parsing rows out of the other. Runtime is not a constraint here and
# an independent emission cannot mis-parse.
emit_subclass_table() {
    local label="$1"; local ko_bed="$2"; local out_tsv="$3"; shift 3
    local subclasses=("$@")

    if [[ -f "${out_tsv}" ]]; then
        echo "  CHECKPOINT: $(basename "${out_tsv}") exists — skipping"
        return 0
    fi

    local ko_n
    ko_n="$(wc -l < "${ko_bed}")"
    echo "[$(date '+%H:%M:%S')] ${label}: ${ko_n} KO peaks vs ${#subclasses[@]} subclasses -> $(basename "${out_tsv}")"

    {
        echo -e "subclass\tko_peaks_total\toverlap_n\tpct_overlap"
        for subclass in "${subclasses[@]}"; do
            bed="${SUBCLASS_BEDS[$subclass]}"
            if [[ ! -f "${bed}" ]]; then
                echo -e "${subclass}\t${ko_n}\tNA\tNA"
                continue
            fi
            overlap_n="$(bedtools intersect -a "${ko_bed}" -b "${bed}" -u | wc -l)"
            if is_nfya_subclass "${subclass}"; then
                bed_dir="${OUT}/overlap_beds/nfya"
            else
                bed_dir="${OUT}/overlap_beds"
            fi
            bedtools intersect -a "${ko_bed}" -b "${bed}" -u \
                > "${bed_dir}/${label}_${subclass}.bed"
            python3 -c "
n=${overlap_n}; total=${ko_n}
pct = n/total*100 if total > 0 else 0
print(f'${subclass}\t${ko_n}\t{n}\t{pct:.1f}')
"
        done
    } > "${out_tsv}"
    echo "  Written: ${out_tsv#${OUT}/}"
}

intersect_vs_subclasses() {
    local label="$1"; local ko_bed="$2"
    if is_nfya_label "${label}"; then
        # wholly NF-YA -> single complete table under nfya/
        emit_subclass_table "${label}" "${ko_bed}" \
            "${OUT}/nfya/${label}_vs_subclasses.tsv" "${SUBCLASS_ORDER[@]}"
    else
        # PRIMARY: NF-YA-free. Secondary _nfya copy: complete 8-class table.
        emit_subclass_table "${label}" "${ko_bed}" \
            "${OUT}/${label}_vs_subclasses.tsv" "${PRIMARY_SUBCLASS_ORDER[@]}"
        emit_subclass_table "${label}" "${ko_bed}" \
            "${OUT}/nfya/${label}_vs_subclasses_nfya.tsv" "${SUBCLASS_ORDER[@]}"
    fi
}

intersect_vs_subclasses "atac_ko51"  "${ATAC_KO51_CONSENSUS}"
intersect_vs_subclasses "atac_ko56"  "${ATAC_KO56_CONSENSUS}"
intersect_vs_subclasses "gata1_ko51" "${GATA1_KO51_CONSENSUS}"
intersect_vs_subclasses "gata1_ko56" "${GATA1_KO56_CONSENSUS}"
intersect_vs_subclasses "nfya_ko51"  "${NFYA_KO51_CONSENSUS}"
intersect_vs_subclasses "nfya_ko56"  "${NFYA_KO56_CONSENSUS}"

# ── KO GATA1 ∩ NF-YA co-occupancy ────────────────────────────────────────────
cooc_out="${OUT}/nfya/ko_gata1_nfya_cooccupancy.tsv"   # wholly NF-YA
if [[ -f "${cooc_out}" ]]; then
    echo "  CHECKPOINT: ko_gata1_nfya_cooccupancy.tsv exists — skipping"
else
    echo "[$(date '+%H:%M:%S')] Computing KO GATA1 ∩ NF-YA co-occupancy..."
    {
        echo -e "clone\tgata1_peaks\tnfya_peaks\tcooccupied\tpct_gata1\tpct_nfya"
        for clone in ko51 ko56; do
            case "${clone}" in
                ko51) g="${GATA1_KO51_CONSENSUS}"; n="${NFYA_KO51_CONSENSUS}" ;;
                ko56) g="${GATA1_KO56_CONSENSUS}"; n="${NFYA_KO56_CONSENSUS}" ;;
            esac
            g_n="$(wc -l < "${g}")"
            n_n="$(wc -l < "${n}")"
            co_n="$(bedtools intersect -a "${g}" -b "${n}" -u | wc -l)"
            python3 -c "
g=${g_n}; n=${n_n}; co=${co_n}
pct_g = f'{co/g*100:.1f}' if g > 0 else 'NA'
pct_n = f'{co/n*100:.1f}' if n > 0 else 'NA'
print(f'${clone}\t{g}\t{n}\t{co}\t{pct_g}\t{pct_n}')
"
        done
    } > "${cooc_out}"
    echo "  Written: nfya/ko_gata1_nfya_cooccupancy.tsv"
    cat "${cooc_out}"
fi

echo ""
echo "05_cooccupancy complete. Outputs in ${OUT}"
