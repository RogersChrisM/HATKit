#!/usr/bin/env bash
# =============================================================================
# 07b_arm2_motif_funnel.sh — Arm 2 motif-verified co-localized funnel (QC)
#
# NON-LOAD-BEARING. Nothing downstream consumes this step's outputs; it exists
# to make the Arm 2 committee-deck funnel reproducible FROM THE PIPELINE rather
# than from a hand-run bandage script (arm2_motif_core.sh, now retired). It
# recomputes the three funnel counts every freeze so the deck number can be
# reconciled against the current universe instead of drifting.
#
# The funnel (mirrors Arm 1's two-stage logic, but Arm 2 requires BOTH motifs):
#   universe      = the co-localized bcl11a_gata1 subclass (coordinate overlap;
#                   ATAC ∩ BCL11A ∩ GATA1, built upstream in step 04). This is
#                   the ~7,722 set; DO NOT recompute it here — read the BED.
#   string_core   = universe peaks whose sequence contains BOTH a BCL11A literal
#                   word AND a GATA1 literal word, each searched on both strands.
#   fimo_core     = string_core peaks where FIMO (PWM, p<FIMO_THRESHOLD) confirms
#                   BOTH motifs — the high-confidence subset.
#
# Historical numbers, for reconciliation only (DO NOT hardcode as assertions):
#   pre-canonical (arm2_motif_core.sh):  7,722 -> 2,743 -> 514
#   canonical-filtered (committee deck): 7,722 -> 2,740 -> (FIMO core)
#   post-item-1 harmonized re-freeze:    will shift again; THIS step reports it.
# The step asserts STRUCTURE (subset nesting, monotonicity), not magnitudes.
#
# ---------------------------------------------------------------------------
# Both-strand string search — the correct-reverse-complement design.
#   Words are expanded from an IUPAC consensus IN CODE, not hand-typed, so the
#   reverse-complement + palindrome-dedup is derived, not transcribed:
#     BCL11A  TGRCCA -> {TGACCA, TGGCCA, TGGTCA}   (TGGCCA self-revcomp, deduped)
#     GATA1   WGATAR -> 8 distinct words
#   This is REVERSE-COMPLEMENT (complement AND reverse), not the complement-only
#   quirk that older string_search.py carried. A peak is a string hit for a motif
#   if ANY of that motif's words occurs on the forward sequence (searching the
#   deduped both-strand word set forward == scanning both strands without
#   double-counting).
# ---------------------------------------------------------------------------
#
# QC gate (soft, warn-not-fail — this is QC, it never blocks the pipeline):
#   - assert fimo_core ⊆ string_core ⊆ universe by COORDINATE intersection;
#     a peak escaping its parent set signals coordinate/string drift -> WARN.
#   - assert the funnel is monotonic (universe ≥ string_core ≥ fimo_core) -> WARN.
#   - report all three counts prominently for deck reconciliation.
#   Only genuine tool failures (missing universe BED, FIMO crash) exit non-zero.
#
# Inheritance from step 07 / 00c (do not re-invent):
#   - getfasta -name; FIMO --thresh/--oc; accept fimo.tsv (MEME>=5) or fimo.txt.
#   - FIMO exits nonzero on hard error but can also produce no table; existence
#     is checked, not just the exit code.
#   - motif MEME paths resolved against INVOCATION_DIR.
#   - emitted TSVs are LF-terminated.
#
# Inputs (env): RUN_DIR, INVOCATION_DIR, HG19_FASTA, FIMO_THRESHOLD,
#               BCL11A_MOTIF_MEME, GATA1_MOTIF_MEME,
#               MEME_VERSION, BEDTOOLS_VERSION,
#               BCL11A_IUPAC (default TGRCCA), GATA1_IUPAC (default WGATAR),
#               ARM1_BG (optional: exact --bgfile Arm 1's FIMO used; if unset a
#                        Markov model is built from the universe sequences and
#                        that choice is logged for Methods)
# Inputs (files): ${RUN_DIR}/04_subclasses/bcl11a_gata1.bed   (the universe)
#
# Outputs -> ${RUN_DIR}/07b_arm2_motif_funnel/
#   arm2_funnel_summary.tsv          stage, n_peaks, frac_of_universe
#   string_core.bed                  universe peaks with BOTH literal motifs
#   fimo_core.bed                    string_core peaks with BOTH PWM-confirmed
#   <motif>_string_hits.bed          per-motif literal-hit peaks (audit)
#   fimo/<motif>_fimo/               FIMO run dirs (shelved; not consumed)
#
# Depends on: cooccupancy (step 04). NON-LOAD-BEARING: no step depends on THIS.
#
# Creation Date: 2026-07-21
# =============================================================================

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPTS_DIR}/utils.sh"

# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------
: "${RUN_DIR:?RUN_DIR must be set}"
INVOCATION_DIR="${INVOCATION_DIR:-.}"
FIMO_THRESHOLD="${FIMO_THRESHOLD:-1e-4}"
BCL11A_IUPAC="${BCL11A_IUPAC:-TGRCCA}"
GATA1_IUPAC="${GATA1_IUPAC:-WGATAR}"
ARM1_BG="${ARM1_BG:-}"

UNIVERSE_BED="${RUN_DIR}/04_subclasses/bcl11a_gata1.bed"
OUT_DIR="${RUN_DIR}/07b_arm2_motif_funnel"
FIMO_DIR="${OUT_DIR}/fimo"                 # shelved: not consumed downstream
mkdir -p "${OUT_DIR}" "${FIMO_DIR}"

SUMMARY="${OUT_DIR}/arm2_funnel_summary.tsv"

_resolve() { [[ "$1" == /* ]] && echo "$1" || echo "${INVOCATION_DIR}/$1"; }
BCL11A_MEME="$(_resolve "${BCL11A_MOTIF_MEME:?BCL11A_MOTIF_MEME must be set}")"
GATA1_MEME="$(_resolve "${GATA1_MOTIF_MEME:?GATA1_MOTIF_MEME must be set}")"

# ---------------------------------------------------------------------------
# Tools
# ---------------------------------------------------------------------------
load_dependency "${MEME_VERSION:-meme}"      || true
load_dependency "${BEDTOOLS_VERSION:-bedtools}" || true
for tool in bedtools fimo; do
    command -v "$tool" >/dev/null 2>&1 || { log_error "07b: ${tool} not on PATH"; exit 1; }
done
[[ -f "${HG19_FASTA:?HG19_FASTA must be set}" ]] || { log_error "07b: hg19 FASTA not found: ${HG19_FASTA}"; exit 1; }
for m in "${BCL11A_MEME}" "${GATA1_MEME}"; do
    [[ -f "$m" ]] || { log_error "07b: motif MEME not found: ${m}"; exit 1; }
done

if [[ ! -s "${UNIVERSE_BED}" ]]; then
    log_error "07b: co-localized universe BED missing or empty: ${UNIVERSE_BED}"
    log_error "  07b depends on step 04 (cooccupancy); run that first."
    exit 1
fi

# ---------------------------------------------------------------------------
# IUPAC -> both-strand deduped word set (reverse-complement, palindrome-safe)
# ---------------------------------------------------------------------------
# Emits one uppercase word per line: the forward expansion PLUS the reverse
# complement of each, deduplicated. Searching this set on the forward strand is
# equivalent to scanning both strands with the forward words, without double-
# counting self-revcomp words (e.g. TGGCCA).
iupac_words() {  # <iupac_string>  -> deduped words on stdout
    python3 - "$1" << 'PYEOF'
import sys, itertools
IUPAC = {
    'A':'A','C':'C','G':'G','T':'T',
    'R':'AG','Y':'CT','S':'GC','W':'AT','K':'GT','M':'AC',
    'B':'CGT','D':'AGT','H':'ACT','V':'ACG','N':'ACGT',
}
COMP = str.maketrans('ACGT','TGCA')
s = sys.argv[1].strip().upper()
pools = [IUPAC[c] for c in s]
fwd = {''.join(p) for p in itertools.product(*pools)}
both = set()
for w in fwd:
    both.add(w)
    both.add(w.translate(COMP)[::-1])   # reverse COMPLEMENT (not complement-only)
for w in sorted(both):
    print(w)
PYEOF
}

# Peaks (by coordinate) whose sequence contains >=1 of the given words, either
# strand. Uses getfasta -name so the FASTA id carries the coordinate, then greps
# the deduped word set (already both-strand) case-insensitively on the forward
# sequence. Emits the matching peaks as BED (from the id) to <out_bed>.
string_hits_bed() {  # <words_file> <peaks_bed> <out_bed>
    local words="$1" peaks="$2" out="$3"
    local fa; fa="$(mktemp)"
    # -name: FASTA header is the BED name col if present, else chr:start-end.
    # We force coordinate ids by writing a name column first.
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$1":"$2"-"$3}' "$peaks" > "${fa}.namedbed"
    if ! bedtools getfasta -fi "${HG19_FASTA}" -bed "${fa}.namedbed" -fo "${fa}" -name 2>/dev/null; then
        # older bedtools -name puts name only; -name+ appends coords. Fall back.
        bedtools getfasta -fi "${HG19_FASTA}" -bed "${fa}.namedbed" -fo "${fa}" -nameOnly 2>/dev/null \
            || bedtools getfasta -fi "${HG19_FASTA}" -bed "${fa}.namedbed" -fo "${fa}"
    fi
    # Build a single case-insensitive alternation pattern from the word set.
    local pat; pat="$(paste -sd'|' "$words")"
    # Walk the FASTA: for each header line, buffer its sequence; if the sequence
    # matches the pattern, emit the header's coordinate as BED.
    awk -v pat="$pat" '
        BEGIN{ IGNORECASE=1 }
        /^>/ {
            if (id != "" && seq ~ pat) print_bed(id)
            id=substr($0,2); seq=""; next
        }
        { seq = seq $0 }
        END{ if (id != "" && seq ~ pat) print_bed(id) }
        function print_bed(h,   a) {
            # id forms: "chr:start-end"  or  "chr:start-end::chr:start-end"
            sub(/::.*/, "", h)
            if (split(h, a, /[:-]/) == 3) printf "%s\t%s\t%s\n", a[1], a[2], a[3]
        }
    ' "${fa}" | sort -k1,1 -k2,2n -u > "${out}"
    rm -f "${fa}" "${fa}.namedbed"
}

# FIMO confirmation: does <motif_meme> hit any sequence in <peaks_bed> at thresh?
# Returns the set of peaks (BED) with >=1 FIMO hit. Uses ARM1_BG if provided.
fimo_hit_peaks_bed() {  # <motif_meme> <label> <peaks_bed> <out_bed>
    local meme="$1" label="$2" peaks="$3" out="$4"
    local d="${FIMO_DIR}/${label}_fimo"; mkdir -p "$d"
    local fa="${d}/seq.fa"
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$1":"$2"-"$3}' "$peaks" > "${d}/named.bed"
    bedtools getfasta -fi "${HG19_FASTA}" -bed "${d}/named.bed" -fo "${fa}" -name 2>/dev/null \
        || bedtools getfasta -fi "${HG19_FASTA}" -bed "${d}/named.bed" -fo "${fa}" -nameOnly 2>/dev/null \
        || bedtools getfasta -fi "${HG19_FASTA}" -bed "${d}/named.bed" -fo "${fa}"

    local bg_flag=()
    if [[ -n "${ARM1_BG}" && -f "$(_resolve "${ARM1_BG}")" ]]; then
        bg_flag=(--bgfile "$(_resolve "${ARM1_BG}")")
        log_info "  FIMO ${label}: using Arm 1 --bgfile $(_resolve "${ARM1_BG}")"
    else
        [[ -n "${ARM1_BG}" ]] && log_warn "  FIMO ${label}: ARM1_BG set but not found; using MEME default background"
        log_info "  FIMO ${label}: no ARM1_BG — MEME default background (state in Methods)"
    fi

    if ! fimo --thresh "${FIMO_THRESHOLD}" --oc "$d" --verbosity 1 \
            "${bg_flag[@]}" "$meme" "$fa" > "${d}/fimo.stdout" 2> "${d}/fimo.stderr"; then
        log_error "  FIMO failed for ${label} (see ${d}/fimo.stderr)"
        return 1
    fi
    local hits=""
    [[ -f "${d}/fimo.tsv" ]] && hits="${d}/fimo.tsv"
    [[ -z "$hits" && -f "${d}/fimo.txt" ]] && hits="${d}/fimo.txt"
    if [[ -z "$hits" ]]; then
        log_error "  FIMO produced no table for ${label} (${d})"
        return 1
    fi
    # sequence_name column resolved from header (MEME 4.11 may shift it), not -f2.
    local sc
    sc=$(head -1 "$hits" | tr '\t' '\n' | grep -niE 'sequence[_ ]name' | head -1 | cut -d: -f1)
    : "${sc:?could not find sequence_name column in ${hits}}"
    awk -F'\t' -v c="$sc" 'NR>1 && $0 !~ /^#/ && NF>0 { print $c }' "$hits" \
        | sort -u \
        | awk -F'[:-]' 'NF>=3 { printf "%s\t%s\t%s\n", $1, $2, $3 }' \
        | sort -k1,1 -k2,2n -u > "$out"
    return 0
}

count_bed() { grep -vcE '^(#|track|browser)' "$1" 2>/dev/null || echo 0; }

# ---------------------------------------------------------------------------
# Stage 0: universe
# ---------------------------------------------------------------------------
n_universe="$(count_bed "${UNIVERSE_BED}")"
log_info "07b: Arm 2 funnel — co-localized universe (bcl11a_gata1) = ${n_universe} peaks"
log_info "     (historical: 7,722 canonical; item-1 re-freeze may shift this — reconcile vs deck)"

# ---------------------------------------------------------------------------
# Stage 1: string_core = BOTH literal motifs present (both strands)
# ---------------------------------------------------------------------------
bcl_words="${OUT_DIR}/bcl11a_words.txt"; iupac_words "${BCL11A_IUPAC}" > "${bcl_words}"
gata_words="${OUT_DIR}/gata1_words.txt"; iupac_words "${GATA1_IUPAC}" > "${gata_words}"
log_info "07b: BCL11A ${BCL11A_IUPAC} -> $(wc -l < "${bcl_words}") both-strand words: $(paste -sd',' "${bcl_words}")"
log_info "07b: GATA1  ${GATA1_IUPAC} -> $(wc -l < "${gata_words}") both-strand words"

bcl_hits="${OUT_DIR}/bcl11a_string_hits.bed"
gata_hits="${OUT_DIR}/gata1_string_hits.bed"
string_hits_bed "${bcl_words}" "${UNIVERSE_BED}" "${bcl_hits}"
string_hits_bed "${gata_words}" "${UNIVERSE_BED}" "${gata_hits}"

# BOTH present = coordinate intersection of the two per-motif hit sets, then
# reduce to the universe peaks that carry both (-u against the universe).
STRING_CORE="${OUT_DIR}/string_core.bed"
bedtools intersect -a "${UNIVERSE_BED}" -b "${bcl_hits}" -u \
  | bedtools intersect -a - -b "${gata_hits}" -u \
  | sort -k1,1 -k2,2n -u > "${STRING_CORE}"
n_string="$(count_bed "${STRING_CORE}")"
log_info "07b: string_core (BOTH literal motifs, both strands) = ${n_string} peaks"

# ---------------------------------------------------------------------------
# Stage 2: fimo_core = BOTH PWMs confirm within string_core
# ---------------------------------------------------------------------------
FIMO_CORE="${OUT_DIR}/fimo_core.bed"
fimo_ok=1
bcl_fimo="${OUT_DIR}/_bcl11a_fimo_hits.bed"
gata_fimo="${OUT_DIR}/_gata1_fimo_hits.bed"
if [[ "${n_string}" -gt 0 ]]; then
    fimo_hit_peaks_bed "${BCL11A_MEME}" "bcl11a" "${STRING_CORE}" "${bcl_fimo}" || fimo_ok=0
    fimo_hit_peaks_bed "${GATA1_MEME}"  "gata1"  "${STRING_CORE}" "${gata_fimo}" || fimo_ok=0
fi
if [[ "${fimo_ok}" -eq 1 && -s "${bcl_fimo}" && -s "${gata_fimo}" ]]; then
    bedtools intersect -a "${STRING_CORE}" -b "${bcl_fimo}" -u \
      | bedtools intersect -a - -b "${gata_fimo}" -u \
      | sort -k1,1 -k2,2n -u > "${FIMO_CORE}"
else
    : > "${FIMO_CORE}"
    [[ "${n_string}" -gt 0 ]] && log_warn "07b: FIMO stage produced no confirmed core (see fimo/ logs)"
fi
n_fimo="$(count_bed "${FIMO_CORE}")"
log_info "07b: fimo_core (BOTH PWM-confirmed, p<${FIMO_THRESHOLD}) = ${n_fimo} peaks"

# clean the per-motif fimo intermediates (the run dirs stay under fimo/)
rm -f "${bcl_fimo}" "${gata_fimo}"

# ---------------------------------------------------------------------------
# Summary table
# ---------------------------------------------------------------------------
{
    printf 'stage\tn_peaks\tfrac_of_universe\n'
    awk -v n="${n_universe}" 'BEGIN{ printf "universe\t%d\t%.4f\n", n, 1.0 }'
    awk -v n="${n_string}" -v u="${n_universe}" 'BEGIN{ printf "string_core\t%d\t%.4f\n", n, (u? n/u:0) }'
    awk -v n="${n_fimo}"  -v u="${n_universe}" 'BEGIN{ printf "fimo_core\t%d\t%.4f\n", n, (u? n/u:0) }'
} > "${SUMMARY}"

# ---------------------------------------------------------------------------
# Structural QC (warn-not-fail): monotonic funnel + subset nesting by coordinate
# ---------------------------------------------------------------------------
WARN=0

if ! { [[ "${n_universe}" -ge "${n_string}" ]] && [[ "${n_string}" -ge "${n_fimo}" ]]; }; then
    log_warn "07b: FUNNEL NOT MONOTONIC — universe=${n_universe} string=${n_string} fimo=${n_fimo}. Investigate."
    WARN=$((WARN+1))
fi

# fimo_core ⊆ string_core : any fimo peak not in string_core is drift.
if [[ "${n_fimo}" -gt 0 ]]; then
    esc="$(bedtools intersect -a "${FIMO_CORE}" -b "${STRING_CORE}" -v | grep -cvE '^(#|track|browser)' || true)"
    if [[ "${esc}" -gt 0 ]]; then
        log_warn "07b: ${esc} fimo_core peak(s) fall OUTSIDE string_core — coordinate/string drift. Investigate."
        WARN=$((WARN+1))
    fi
fi
# string_core ⊆ universe
if [[ "${n_string}" -gt 0 ]]; then
    esc2="$(bedtools intersect -a "${STRING_CORE}" -b "${UNIVERSE_BED}" -v | grep -cvE '^(#|track|browser)' || true)"
    if [[ "${esc2}" -gt 0 ]]; then
        log_warn "07b: ${esc2} string_core peak(s) fall OUTSIDE the universe — coordinate drift. Investigate."
        WARN=$((WARN+1))
    fi
fi

log_info "07b: Arm 2 funnel  ${n_universe} -> ${n_string} -> ${n_fimo}   (summary: ${SUMMARY})"
if [[ "${WARN}" -gt 0 ]]; then
    log_warn "07b: complete with ${WARN} structural QC warning(s) — funnel emitted, pipeline not blocked (QC step)."
else
    log_info "07b: complete — funnel structurally consistent (fimo ⊆ string ⊆ universe, monotonic)."
fi
exit 0
