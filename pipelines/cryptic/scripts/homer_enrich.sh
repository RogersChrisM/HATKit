#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — HOMER preparsed cache under HATKIT_CACHE_DIR
# =============================================================================
# HOMER known-motif enrichment  —  cryptic BCL11A (pipeline step)
# -----------------------------------------------------------------------------
# Foregrounds come from the CERTIFIED funnel (funnel_recompute), so the HOMER
# occupancy partition can never drift from the funnel again:
#     unoccupied (occupancy-null) = survivors_vs_union.bed   (104)
#     occupied                    = occupied_vs_union.bed     (61)
#     104 + 61 = 165  (disjoint; funnel_recompute already asserts this)
#
# Two foregrounds x three backgrounds = 6 runs; builds SUMMARY_bcl11a_gata.tsv,
# which feeds 06_sx (S6.x) and 06_sy (Fig 6.5 A+B). HOMER PWM scanning is
# both-strand by default, so the literal both-strand motif fix does NOT apply.
#
# Env (exported by run_cryptic.sh): FG_UNOCC FG_OCC BG_OPEN GENOME HG19_HOME
#                                   HOMER_OUTDIR SUMMARY_OUT [SIZE THREADS MOTIF_DB]
# =============================================================================
set -euo pipefail

FG_UNOCC="${FG_UNOCC:?set FG_UNOCC (survivors_vs_union.bed, 104)}"
FG_OCC="${FG_OCC:?set FG_OCC (occupied_vs_union.bed, 61)}"
BG_OPEN="${BG_OPEN:?set BG_OPEN (wt_atac_union_peaks.bed)}"
GENOME="${GENOME:?set GENOME (hg19.fa or 'hg19')}"
OUTROOT="${HOMER_OUTDIR:?set HOMER_OUTDIR}"
SUMMARY_OUT="${SUMMARY_OUT:?set SUMMARY_OUT (where 06_sx/06_sy will read it)}"
SIZE="${SIZE:-200}"
THREADS="${THREADS:-4}"
MOTIF_DB="${MOTIF_DB:-}"              # "" = HOMER full known library (lets GATA + BCL11A surface)

command -v findMotifsGenome.pl >/dev/null || { echo "ERROR: findMotifsGenome.pl not on PATH"; exit 1; }
command -v bedtools            >/dev/null || { echo "ERROR: bedtools not on PATH"; exit 1; }

mkdir -p "$OUTROOT/prep"

COMMON=(-size "$SIZE" -p "$THREADS" -nomotif)
[ -n "$MOTIF_DB" ] && COMMON+=(-mknown "$MOTIF_DB")
if [ -f "$GENOME" ]; then
    PRE="${HOMER_PREPARSED:-${HATKIT_CACHE_DIR:-$HOME}/.homer_preparsed_hg19_size${SIZE}}"
    mkdir -p "$PRE"; COMMON+=(-preparsedDir "$PRE")
fi

# normalize to 6-col BED with unique deterministic IDs (HOMER needs a col-4 id; strand '.')
prep_bed () {
    awk 'BEGIN{OFS="\t"} /^#/||/^track/||/^browser/{next}
         {print $1,$2,$3,$1"_"$2"_"$3"_"NR,0,"."}' "$1" > "$2"
    echo "  prepped $(basename "$2"): $(wc -l < "$2") regions"
}
echo "== preparing BED inputs =="
prep_bed "$FG_UNOCC" "$OUTROOT/prep/fg_unocc.bed"
prep_bed "$FG_OCC"   "$OUTROOT/prep/fg_occ.bed"
prep_bed "$BG_OPEN"  "$OUTROOT/prep/open.bed"

# guardrail: unocc/occ disjoint (funnel already asserts, re-check on coordinates)
ov=$(bedtools intersect -u -a "$OUTROOT/prep/fg_unocc.bed" -b "$OUTROOT/prep/fg_occ.bed" | wc -l)
[ "$ov" -ne 0 ] && echo "WARN: unocc/occ coordinate overlap = $ov (expected 0)"

# for vs_open, remove any foreground region from the open background
bedtools intersect -v -a "$OUTROOT/prep/open.bed" -b "$OUTROOT/prep/fg_unocc.bed" > "$OUTROOT/prep/open_minus_unocc.bed"
bedtools intersect -v -a "$OUTROOT/prep/open.bed" -b "$OUTROOT/prep/fg_occ.bed"   > "$OUTROOT/prep/open_minus_occ.bed"
echo "  open\\unocc: $(wc -l < "$OUTROOT/prep/open_minus_unocc.bed") | open\\occ: $(wc -l < "$OUTROOT/prep/open_minus_occ.bed")"

run_homer () {
    local fg="$1" bg="$2" tag="$3"; local out="$OUTROOT/$tag"; mkdir -p "$out"
    echo "== HOMER: $tag =="
    if [ -z "$bg" ]; then findMotifsGenome.pl "$fg" "$GENOME" "$out" "${COMMON[@]}"
    else                  findMotifsGenome.pl "$fg" "$GENOME" "$out" "${COMMON[@]}" -bg "$bg"; fi
}

run_homer "$OUTROOT/prep/fg_unocc.bed" ""                                   "unocc_vs_genome"
run_homer "$OUTROOT/prep/fg_unocc.bed" "$OUTROOT/prep/open_minus_unocc.bed" "unocc_vs_open"
run_homer "$OUTROOT/prep/fg_unocc.bed" "$OUTROOT/prep/fg_occ.bed"           "unocc_vs_occ"
run_homer "$OUTROOT/prep/fg_occ.bed"   ""                                   "occ_vs_genome"
run_homer "$OUTROOT/prep/fg_occ.bed"   "$OUTROOT/prep/open_minus_occ.bed"   "occ_vs_open"
run_homer "$OUTROOT/prep/fg_occ.bed"   "$OUTROOT/prep/fg_unocc.bed"         "occ_vs_unocc"

# knownResults.txt cols: 1 name 2 consensus 3 P 4 logP 5 q 6 #tgt 7 %tgt 8 #bg 9 %bg
printf "run\tmotif\tconsensus\tP\tlogP\tq_benj\tpct_target\tpct_bg\n" > "$SUMMARY_OUT"
for d in "$OUTROOT"/*/ ; do
    kr="$d/knownResults.txt"; [ -f "$kr" ] || continue
    tag=$(basename "$d")
    awk -v tag="$tag" 'BEGIN{FS=OFS="\t"}
         NR>1 && (toupper($1) ~ /BCL11|CTIP|GATA/) {print tag,$1,$2,$3,$4,$5,$7,$9}' "$kr" >> "$SUMMARY_OUT"
done

echo "DONE. HOMER runs in $OUTROOT ; summary -> $SUMMARY_OUT"
if ! grep -qiE "bcl11|ctip" "$SUMMARY_OUT"; then
    echo "WARN: no BCL11A/CTIP row in summary — HOMER's default library lacks a usable"
    echo "      BCL11A model. Set MOTIF_DB to a curated .motif and rerun."
fi
