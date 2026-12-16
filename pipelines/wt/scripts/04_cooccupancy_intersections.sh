#!/usr/bin/env bash
# 04_cooccupancy_intersections.sh — build co-occupancy subclass BED files
#
# Starting from the ATAC consensus peaks as the universe, assigns each peak
# to one of seven mutually exclusive subclasses based on overlap with BCL11A,
# GATA1, and NF-Y consensus peaks.
#
# Subclass logic (locked naming from spec):
#   bcl11a_only         ATAC + BCL11A only
#   gata1_only          ATAC + GATA1 only
#   nfya_only           ATAC + NF-Y only
#   bcl11a_gata1        ATAC + BCL11A + GATA1 (not NF-Y)
#   bcl11a_nfya         ATAC + BCL11A + NF-Y (not GATA1)
#   gata1_nfya          ATAC + GATA1 + NF-Y (not BCL11A)
#   bcl11a_gata1_nfya   ATAC + all three TFs
#
# Peaks not overlapping any TF are retained as 'atac_only' (not a named
# subclass in downstream analyses but written for completeness/QC).
#
# Method: bedtools intersect with -u (any overlap) and -v (no overlap) to
# build presence/absence flags, then combine with awk.
#
# Inputs (from env): RUN_DIR, WRAPPER_DIR
# Outputs -> ${RUN_DIR}/04_subclasses/
#   <subclass>.bed   (7 named subclasses + atac_only)
#   subclass_counts.tsv
#
# Depends on: 01_peak_annotation
#
# Revised 2026-06-25: guard column detection; resolve required assays safely so a
#   missing/misnamed assay (esp. NFY vs NFYA) gives a clear error instead of a
#   cryptic set -u "unbound variable" abort; remove dead run_subclass()/var;
#   use OFS="\t" instead of a literal tab in the name-column awk.

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTS_DIR}/utils.sh"

# Revised 2026-06-30: pin bedtools via config and verify it can actually run
# before the (unguarded, set -e) intersects below. Without this, a libstdc++/
# GLIBCXX mismatch makes every intersect fail and can leave empty subclass BEDs
# that make downstream steps (esp. 10) fail cryptically much later.
load_dependency "${BEDTOOLS_VERSION:-bedtools}"
require_tool bedtools --version

OUT_DIR="${RUN_DIR}/04_subclasses"
TMP_DIR="${OUT_DIR}/tmp"
mkdir -p "$OUT_DIR" "$TMP_DIR"

# SAMPLES_TSV exported by wrapper (absolute path)

# Parse peaks paths
declare -A ASSAY_PEAKS
header=$(head -n1 "$SAMPLES_TSV")
# `|| true` so a missing column reports cleanly instead of aborting via set -e.
assay_col=$(echo "$header" | tr '\t' '\n' | grep -n '^assay$'           | cut -d: -f1 || true)
peaks_col=$(echo "$header" | tr '\t' '\n' | grep -n '^consensus_peaks$' | cut -d: -f1 || true)

if [[ -z "$assay_col" || -z "$peaks_col" ]]; then
    log_error "04_cooccupancy_intersections: could not locate 'assay'/'consensus_peaks' columns in samples.tsv"
    log_error "  Header: ${header}"
    exit 1
fi

while IFS=$'\t' read -r -a fields; do
    assay="${fields[$((assay_col - 1))]}"
    peaks="${fields[$((peaks_col - 1))]}"
    [[ "$peaks" != /* ]] && peaks="${INVOCATION_DIR}/${peaks}"
    peaks=$(canonical_peaks_for "$assay" "$peaks")   # canonical-contig universe
    ASSAY_PEAKS["$assay"]="$peaks"
done < <(tail -n +2 "$SAMPLES_TSV")

# Resolve the four required assays. Use :- defaults so a missing/misnamed assay
# (the NFY-vs-NFYA naming is the usual culprit) yields a clear message rather than
# a cryptic "ASSAY_PEAKS[NFY]: unbound variable" abort under set -u.
for label in ATAC BCL11A GATA1 NFY; do
    if [[ -z "${ASSAY_PEAKS[$label]:-}" ]]; then
        log_error "Assay '${label}' not present in samples.tsv (found: ${!ASSAY_PEAKS[*]})."
        log_error "  Note: this step expects the NF-Y assay to be named exactly 'NFY'."
        exit 1
    fi
    if [[ ! -f "${ASSAY_PEAKS[$label]}" ]]; then
        log_error "Required peaks file missing for ${label}: ${ASSAY_PEAKS[$label]}"
        exit 1
    fi
done

ATAC_PEAKS="${ASSAY_PEAKS[ATAC]}"
BCL11A_PEAKS="${ASSAY_PEAKS[BCL11A]}"
GATA1_PEAKS="${ASSAY_PEAKS[GATA1]}"
NFY_PEAKS="${ASSAY_PEAKS[NFY]}"

log_info "ATAC universe  : ${ATAC_PEAKS} ($(wc -l < "$ATAC_PEAKS") peaks)"
log_info "BCL11A peaks   : ${BCL11A_PEAKS} ($(wc -l < "$BCL11A_PEAKS") peaks)"
log_info "GATA1 peaks    : ${GATA1_PEAKS} ($(wc -l < "$GATA1_PEAKS") peaks)"
log_info "NF-Y peaks     : ${NFY_PEAKS} ($(wc -l < "$NFY_PEAKS") peaks)"

# ---------------------------------------------------------------------------
# Step 1: tag each ATAC peak with B/G/N presence flags using bedtools intersect
# Produces a 3-column flag file: peak_line <tab> B <tab> G <tab> N
# We do this by creating per-factor overlap BEDs, then joining by peak coords.
# ---------------------------------------------------------------------------
log_info "Building per-factor overlap flags..."

# For each factor: output ATAC peaks that DO overlap (flag=1) or DON'T (flag=0)
bedtools intersect -a "$ATAC_PEAKS" -b "$BCL11A_PEAKS" -u > "${TMP_DIR}/atac_has_bcl11a.bed"
bedtools intersect -a "$ATAC_PEAKS" -b "$BCL11A_PEAKS" -v > "${TMP_DIR}/atac_no_bcl11a.bed"
bedtools intersect -a "$ATAC_PEAKS" -b "$GATA1_PEAKS"  -u > "${TMP_DIR}/atac_has_gata1.bed"
bedtools intersect -a "$ATAC_PEAKS" -b "$GATA1_PEAKS"  -v > "${TMP_DIR}/atac_no_gata1.bed"
bedtools intersect -a "$ATAC_PEAKS" -b "$NFY_PEAKS"    -u > "${TMP_DIR}/atac_has_nfya.bed"
bedtools intersect -a "$ATAC_PEAKS" -b "$NFY_PEAKS"    -v > "${TMP_DIR}/atac_no_nfya.bed"

# ---------------------------------------------------------------------------
# Step 2: build each subclass by intersecting presence/absence BEDs
# Each subclass = has_X AND has_Y AND no_Z (etc.)
# ---------------------------------------------------------------------------
log_info "Building subclass BEDs..."

# bcl11a_only: has BCL11A, no GATA1, no NF-Y
bedtools intersect \
    -a "${TMP_DIR}/atac_has_bcl11a.bed" \
    -b "${TMP_DIR}/atac_has_gata1.bed" "${TMP_DIR}/atac_has_nfya.bed" \
    -v > "${OUT_DIR}/bcl11a_only.bed"
log_info "  bcl11a_only: $(wc -l < "${OUT_DIR}/bcl11a_only.bed") peaks"

# gata1_only: has GATA1, no BCL11A, no NF-Y
bedtools intersect \
    -a "${TMP_DIR}/atac_has_gata1.bed" \
    -b "${TMP_DIR}/atac_has_bcl11a.bed" "${TMP_DIR}/atac_has_nfya.bed" \
    -v > "${OUT_DIR}/gata1_only.bed"
log_info "  gata1_only: $(wc -l < "${OUT_DIR}/gata1_only.bed") peaks"

# nfya_only: has NF-Y, no BCL11A, no GATA1
bedtools intersect \
    -a "${TMP_DIR}/atac_has_nfya.bed" \
    -b "${TMP_DIR}/atac_has_bcl11a.bed" "${TMP_DIR}/atac_has_gata1.bed" \
    -v > "${OUT_DIR}/nfya_only.bed"
log_info "  nfya_only: $(wc -l < "${OUT_DIR}/nfya_only.bed") peaks"

# bcl11a_gata1: has BCL11A + GATA1, no NF-Y
bedtools intersect \
    -a "${TMP_DIR}/atac_has_bcl11a.bed" \
    -b "${TMP_DIR}/atac_has_gata1.bed" \
    -u \
    | bedtools intersect -a - -b "${TMP_DIR}/atac_has_nfya.bed" -v \
    > "${OUT_DIR}/bcl11a_gata1.bed"
log_info "  bcl11a_gata1: $(wc -l < "${OUT_DIR}/bcl11a_gata1.bed") peaks"

# bcl11a_nfya: has BCL11A + NF-Y, no GATA1
bedtools intersect \
    -a "${TMP_DIR}/atac_has_bcl11a.bed" \
    -b "${TMP_DIR}/atac_has_nfya.bed" \
    -u \
    | bedtools intersect -a - -b "${TMP_DIR}/atac_has_gata1.bed" -v \
    > "${OUT_DIR}/bcl11a_nfya.bed"
log_info "  bcl11a_nfya: $(wc -l < "${OUT_DIR}/bcl11a_nfya.bed") peaks"

# gata1_nfya: has GATA1 + NF-Y, no BCL11A
bedtools intersect \
    -a "${TMP_DIR}/atac_has_gata1.bed" \
    -b "${TMP_DIR}/atac_has_nfya.bed" \
    -u \
    | bedtools intersect -a - -b "${TMP_DIR}/atac_has_bcl11a.bed" -v \
    > "${OUT_DIR}/gata1_nfya.bed"
log_info "  gata1_nfya: $(wc -l < "${OUT_DIR}/gata1_nfya.bed") peaks"

# bcl11a_gata1_nfya: has all three
bedtools intersect \
    -a "${TMP_DIR}/atac_has_bcl11a.bed" \
    -b "${TMP_DIR}/atac_has_gata1.bed" \
    -u \
    | bedtools intersect -a - -b "${TMP_DIR}/atac_has_nfya.bed" -u \
    > "${OUT_DIR}/bcl11a_gata1_nfya.bed"
log_info "  bcl11a_gata1_nfya: $(wc -l < "${OUT_DIR}/bcl11a_gata1_nfya.bed") peaks"

# atac_only: no TF overlap at all (QC/reference)
bedtools intersect \
    -a "$ATAC_PEAKS" \
    -b "$BCL11A_PEAKS" "$GATA1_PEAKS" "$NFY_PEAKS" \
    -v > "${OUT_DIR}/atac_only.bed"
log_info "  atac_only: $(wc -l < "${OUT_DIR}/atac_only.bed") peaks (QC)"

# ---------------------------------------------------------------------------
# Step 3: add name column (chr:start-end) to all subclass BEDs
# Required by bedtools getfasta --name in step 07 (FIMO scanning)
log_info "Adding name column to subclass BEDs..."
for bed in "${OUT_DIR}"/bcl11a_only.bed "${OUT_DIR}"/gata1_only.bed            "${OUT_DIR}"/nfya_only.bed "${OUT_DIR}"/bcl11a_gata1.bed            "${OUT_DIR}"/bcl11a_nfya.bed "${OUT_DIR}"/gata1_nfya.bed            "${OUT_DIR}"/bcl11a_gata1_nfya.bed "${OUT_DIR}"/atac_only.bed; do
    awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $1":"$2"-"$3}' "$bed" > "${bed}.tmp"         && mv "${bed}.tmp" "$bed"
done

# ---------------------------------------------------------------------------
# Step 3b: NF-YA-inclusive / NF-YA-exclusive output separation
# ---------------------------------------------------------------------------
# WT now matches the KO/miniAID output structure: the 4-class NF-YA-EXCLUSIVE
# set is PRIMARY (top level of 04_subclasses/); the 8-class NF-YA-INCLUSIVE
# source is shelved into 04_subclasses/nfya/ with _nfya-suffixed filenames.
# Method: BED-level collapse from the 8-class source (utils.sh::collapse_subclasses
# / collapse_target), matching KO's verified approach — NOT native-dual.
NFYA_DIR="${OUT_DIR}/nfya"
mkdir -p "$NFYA_DIR"

log_info "Shelving 8-class NF-YA-inclusive source to ${NFYA_DIR}/ (_nfya suffix)..."
# Move the 8 source BEDs into nfya/ WITHOUT the suffix first (collapse reads them
# by canonical name), keep an un-suffixed working copy for the collapse input.
SRC8_DIR="${OUT_DIR}/.src8"
mkdir -p "$SRC8_DIR"
for subclass in $WT_FULL_SUBCLASSES; do
    cp "${OUT_DIR}/${subclass}.bed" "${SRC8_DIR}/${subclass}.bed"
    # shelve into nfya/ with a '.nfya.bed' COMPOUND EXTENSION (not a name suffix).
    # A name suffix like <class>_nfya collides: 'bcl11a_gata1' + '_nfya' ==
    # 'bcl11a_gata1_nfya', which is itself a real class. The compound extension
    # keeps the class name intact and unambiguous for every one of the 8 classes.
    mv "${OUT_DIR}/${subclass}.bed" "${NFYA_DIR}/${subclass}.nfya.bed"
done

# Guard: confirm the shelved source really is the 8-class NF-YA-inclusive set.
kind_src="$(classify_subclass_dir "$SRC8_DIR")"
if [[ "$kind_src" != "nfya_inclusive" ]]; then
    log_error "04_cooccupancy: built source classifies as '${kind_src}', expected 'nfya_inclusive'."
    log_error "  All 8 NF-YA-aware BEDs must be present before collapse. Aborting."
    exit 1
fi

log_info "Collapsing to 4-class NF-YA-exclusive set (primary, top level)..."
collapse_subclasses "$SRC8_DIR" "$OUT_DIR" || { log_error "collapse_subclasses failed"; exit 1; }

# Re-add the name column to the collapsed primary BEDs (step 07 getfasta --name).
for subclass in $WT_BG_SUBCLASSES; do
    awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $1":"$2"-"$3}' "${OUT_DIR}/${subclass}.bed" > "${OUT_DIR}/${subclass}.bed.tmp" \
        && mv "${OUT_DIR}/${subclass}.bed.tmp" "${OUT_DIR}/${subclass}.bed"
done

# Guard: confirm the primary top-level dir is now the 4-class NF-YA-exclusive set.
kind_primary="$(classify_subclass_dir "$OUT_DIR")"
if [[ "$kind_primary" != "nfya_exclusive" ]]; then
    log_error "04_cooccupancy: primary dir classifies as '${kind_primary}', expected 'nfya_exclusive'."
    log_error "  Collapse did not produce exactly the 4 NF-YA-free BEDs. Aborting."
    exit 1
fi
rm -rf "$SRC8_DIR"

# ---------------------------------------------------------------------------
# Step 4: subclass counts summary tables (primary 4-class + shelved 8-class)
#         + reconciliation assertion: the 4-class counts MUST equal the sum of
#         their source classes, and the four MUST sum to the ATAC universe.
# ---------------------------------------------------------------------------
COUNTS_TSV="${OUT_DIR}/subclass_counts.tsv"                 # 4-class primary
NFYA_COUNTS_TSV="${NFYA_DIR}/subclass_counts_nfya.tsv"      # 8-class shelved
echo -e "subclass\tpeak_count" > "$COUNTS_TSV"
echo -e "subclass\tpeak_count" > "$NFYA_COUNTS_TSV"

total_atac=$(wc -l < "$ATAC_PEAKS")

# 8-class shelved counts (read from nfya/ with the .nfya.bed compound extension)
declare -A N8=()
for subclass in $WT_FULL_SUBCLASSES; do
    n=$(wc -l < "${NFYA_DIR}/${subclass}.nfya.bed")
    N8["$subclass"]=$n
    echo -e "${subclass}\t${n}" >> "$NFYA_COUNTS_TSV"
done

# 4-class primary counts
declare -A N4=()
assigned=0
for subclass in $WT_BG_SUBCLASSES; do
    n=$(wc -l < "${OUT_DIR}/${subclass}.bed")
    N4["$subclass"]=$n
    echo -e "${subclass}\t${n}" >> "$COUNTS_TSV"
    [[ "$subclass" != "atac_only" ]] && (( assigned += n ))
done

echo -e "TOTAL_ATAC\t${total_atac}" >> "$COUNTS_TSV"
echo -e "TOTAL_ASSIGNED\t${assigned}" >> "$COUNTS_TSV"

# --- reconciliation: collapse correctness, fail loudly on any mismatch --------
log_info "Reconciling collapse (4-class == sum of source classes)..."
exp_bcl11a_gata1=$(( N8[bcl11a_gata1] + N8[bcl11a_gata1_nfya] ))
exp_bcl11a_only=$((  N8[bcl11a_only]  + N8[bcl11a_nfya] ))
exp_gata1_only=$((   N8[gata1_only]   + N8[gata1_nfya] ))
exp_atac_only=$((    N8[atac_only]    + N8[nfya_only] ))
recon_fail=0
check_collapse() {  # name  expected  actual
    if [[ "$2" -ne "$3" ]]; then
        log_error "  RECONCILE FAIL: ${1} collapsed=${3} but source-sum=${2}"
        recon_fail=1
    else
        log_info "  ${1}: ${3} (= source sum ${2}) OK"
    fi
}
check_collapse bcl11a_gata1 "$exp_bcl11a_gata1" "${N4[bcl11a_gata1]}"
check_collapse bcl11a_only  "$exp_bcl11a_only"  "${N4[bcl11a_only]}"
check_collapse gata1_only   "$exp_gata1_only"   "${N4[gata1_only]}"
check_collapse atac_only    "$exp_atac_only"    "${N4[atac_only]}"

sum4=$(( N4[bcl11a_gata1] + N4[bcl11a_only] + N4[gata1_only] + N4[atac_only] ))
if [[ "$sum4" -ne "$total_atac" ]]; then
    log_error "  RECONCILE FAIL: 4-class sum=${sum4} != TOTAL_ATAC=${total_atac}"
    recon_fail=1
else
    log_info "  4-class universe sum=${sum4} == TOTAL_ATAC OK"
fi
if [[ "$recon_fail" -ne 0 ]]; then
    log_error "04_cooccupancy: collapse reconciliation FAILED — see above. Aborting."
    exit 1
fi

log_info "Subclass counts (4-class NF-YA-exclusive, primary):"
cat "$COUNTS_TSV" | while IFS=$'\t' read -r sc n; do
    log_info "  ${sc}: ${n}"
done

# Clean up temp files
rm -rf "$TMP_DIR"

log_info "04_cooccupancy_intersections: complete."
log_info "  Primary (4-class NF-YA-exclusive): ${OUT_DIR}/{bcl11a_only,gata1_only,bcl11a_gata1,atac_only}.bed"
log_info "  Shelved (8-class NF-YA-inclusive): ${NFYA_DIR}/*_nfya.bed"
