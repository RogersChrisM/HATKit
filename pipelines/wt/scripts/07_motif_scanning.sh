#!/usr/bin/env bash
# 07_motif_scanning.sh — FIMO motif scanning per co-occupancy subclass
#
# Scans each subclass BED for occurrences of BCL11A and GATA1 motifs (NF-YA-
#   exclusive partition: NFYA is out of scope, scanned only in the 8-class set)
# using FIMO (MEME suite) at p < FIMO_THRESHOLD (1e-4 per spec).
#
# Strategy: extract sequences from the subclass BED, then run FIMO against
# each motif. One FIMO run per (subclass x motif) combination = 21 runs total.
#
# Inputs (from env): RUN_DIR, WRAPPER_DIR, FIMO_THRESHOLD, HG19_FASTA
#   BCL11A_MOTIF_MEME, GATA1_MOTIF_MEME
# Outputs -> ${RUN_DIR}/07_fimo_hits/
#   <subclass>_<motif>_fimo/fimo.txt    FIMO hit table
#   <subclass>_sequences.fa             extracted sequences (intermediate)
#
# Depends on: 04_cooccupancy_intersections
#
# Revised 2026-06-25: make bedtools getfasta + FIMO best-effort per (subclass,
#   motif); accept either fimo.tsv (MEME >=5) or fimo.txt (older) and count hit
#   rows robustly.

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTS_DIR}/utils.sh"

load_dependency "${MEME_VERSION:-meme}"
load_dependency "${BEDTOOLS_VERSION:-bedtools}"

OUT_DIR="${RUN_DIR}/07_fimo_hits"
mkdir -p "$OUT_DIR"

SUBCLASS_DIR="${RUN_DIR}/04_subclasses"
# 4-class NF-YA-EXCLUSIVE primary set (item-1 collapse). Previously this scanned
# the 8-class NF-YA-inclusive set, but 04 now emits the 4-class set at the top
# level (8-class shelved in 04_subclasses/nfya/). Scanning the 4-class primary
# keeps this arm consistent with 06_motif_enrichment / fig3 / the new steps.
# NOTE the FIMO scan is unchanged (still PWM, both-strand-correct) — only the
# subclass vocabulary changed. atac_only is included as the accessible-but-
# unbound reference, matching 06's treatment.
#
# Motifs: BCL11A and GATA1 ONLY. The NFYA motif is deliberately NOT scanned here
# — this is the NF-YA-EXCLUSIVE partition, so NF-YA is out of scope by
# definition. NF-YA motif participation belongs to the 8-class NF-YA-inclusive
# set (04_subclasses/nfya/), not here; scanning it against exclusive subclasses
# would emit a contradictory NFYA column.
SUBCLASSES=(bcl11a_only gata1_only bcl11a_gata1 atac_only)

# Motif name -> MEME file mapping
declare -A MOTIF_FILES
# Resolve relative motif paths against INVOCATION_DIR
_resolve() { [[ "$1" == /* ]] && echo "$1" || echo "${INVOCATION_DIR}/$1"; }
MOTIF_FILES[BCL11A]="$(_resolve "${BCL11A_MOTIF_MEME}")"
MOTIF_FILES[GATA1]="$(_resolve "${GATA1_MOTIF_MEME}")"

# Validate inputs
for motif in BCL11A GATA1; do
    if [[ ! -f "${MOTIF_FILES[$motif]}" ]]; then
        log_error "Motif file not found for ${motif}: ${MOTIF_FILES[$motif]}"
        exit 1
    fi
done

if [[ ! -f "${HG19_FASTA}" ]]; then
    log_error "hg19 FASTA not found: ${HG19_FASTA}"
    exit 1
fi

FAILED=()

for subclass in "${SUBCLASSES[@]}"; do
    subclass_bed="${SUBCLASS_DIR}/${subclass}.bed"

    if [[ ! -f "$subclass_bed" ]]; then
        log_error "Subclass BED not found: ${subclass_bed}"
        FAILED+=("${subclass}_seq"); continue
    fi

    n_peaks=$(wc -l < "$subclass_bed")
    if [[ "$n_peaks" -eq 0 ]]; then
        log_warn "Skipping ${subclass}: empty BED"
        continue
    fi

    # Extract peak sequences once per subclass
    fa_out="${OUT_DIR}/${subclass}_sequences.fa"
    log_info "--- ${subclass}: extracting sequences (${n_peaks} peaks) ---"

    if ! bedtools getfasta \
        -fi  "${HG19_FASTA}" \
        -bed "$subclass_bed" \
        -fo  "$fa_out" \
        -name; then
        log_error "bedtools getfasta failed for ${subclass}"
        FAILED+=("${subclass}_seq"); continue
    fi

    for motif in BCL11A GATA1; do
        motif_file="${MOTIF_FILES[$motif]}"
        fimo_out_dir="${OUT_DIR}/${subclass}_${motif}_fimo"
        mkdir -p "$fimo_out_dir"

        log_info "  FIMO: ${subclass} x ${motif} (p < ${FIMO_THRESHOLD})"

        if ! fimo \
            --thresh  "${FIMO_THRESHOLD}" \
            --oc      "$fimo_out_dir" \
            --verbosity 1 \
            "$motif_file" \
            "$fa_out"; then
            log_error "    fimo failed for ${subclass} x ${motif}"
            FAILED+=("${subclass}_${motif}"); continue
        fi

        # MEME >=5 writes fimo.tsv; older MEME writes fimo.txt. Accept either.
        if [[ -f "${fimo_out_dir}/fimo.tsv" ]]; then
            fimo_hits="${fimo_out_dir}/fimo.tsv"
        elif [[ -f "${fimo_out_dir}/fimo.txt" ]]; then
            fimo_hits="${fimo_out_dir}/fimo.txt"
        else
            fimo_hits=""
        fi

        if [[ -n "$fimo_hits" ]]; then
            # Count data rows only: drop header (line 1), blank lines, and the
            # trailing '#'-prefixed provenance block that fimo.tsv appends.
            n_hits=$(awk 'NR>1 && $0 !~ /^#/ && NF>0' "$fimo_hits" | wc -l)
            log_info "    Hits: ${n_hits} (${fimo_hits##*/})"
        else
            log_error "    No fimo.tsv/fimo.txt produced for ${subclass} x ${motif}"
            FAILED+=("${subclass}_${motif}")
        fi
    done
done

[[ ${#FAILED[@]} -gt 0 ]] && { log_error "07_motif_scanning failed for: ${FAILED[*]}"; exit 1; }
log_info "07_motif_scanning: complete. Outputs in: ${OUT_DIR}"
