#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — shared utils from <repo>/lib
# =============================================================================
# 20_perm_enrichment.sh
# GC+length-matched shuffle enrichment of the canonical KO-gained set (step 17)
# against (a) collapsed WT histone marks (step 18) and (b) WT subclass BEDs.
#
# Reuses slop_sweep_shuffle_v3.sh (= the cryptic-paper v2 + an optional INCL
# candidate-pool flag, otherwise byte-identical). Runs each query/target pair
# under TWO nulls:
#   genome    : genome-wide shuffle (INCL unset) — parity with cryptic/miniAID
#   candidate : shuffle restricted to WT ATAC consensus (INCL=WT_ATAC_CONSENSUS)
#               — "enriched vs other accessible regions?" (no-peak != closed)
#
# KO-only. Nothing here touches miniAID.
#
# NF-YA PARTITION (fixed)
#   The subclass analysis now runs TWICE, per the rule that every analysis is
#   emitted both with and without NF-YA so either can go in the thesis:
#     primary  WT_SUBCLASS_BG_DIR  4-class BCL11A x GATA1  -> ${OUT}/
#     nfya     WT_SUBCLASS_DIR     8-class NF-YA-aware     -> ${OUT}/nfya/
#   Previously only WT_SUBCLASS_DIR was run, so subclass_genome_null.tsv and
#   subclass_candidate_null.tsv landed in the PRIMARY output carrying the four
#   NF-YA subclasses, and no NF-YA-free version existed at all.
#
#   Marks are NOT duplicated: the mark BEDs have no NF-YA dimension and the
#   query has none either, so there is nothing to partition.
#
# BACKGROUND-SATURATION DIAGNOSTIC (new) — READ THIS BEFORE THE SUBCLASS FOLDS
#   The subclass BEDs PARTITION the WT ATAC consensus, which is exactly the
#   candidate null's INCL pool. So every shuffled null region lands in some
#   subclass by construction (~1.0 overlaps/region), while only ~58% of gained
#   peaks overlap any subclass at all — they are GAINED, so ~42% of them are not
#   in the WT ATAC universe. Every subclass is therefore dragged toward
#   "depleted" by the background choice alone, not by subclass preference:
#   observed folds ran 0.18-0.64 with p=1.0, which reads as depletion and is not.
#
#   What survives is the RELATIVE ordering: gata1_only sat at 1.016 against a
#   mean of 0.420 for every other subclass (2.4x), i.e. gains concentrate at
#   GATA1-only elements and away from every BCL11A-bound subclass.
#
#   The marks candidate null does NOT have this problem (mark BEDs are
#   genome-wide, not a partition of the INCL pool) and its folds are directly
#   readable.
#
#   Rather than silently emit uninterpretable folds, each candidate-null run now
#   measures what fraction of the INCL background its targets cover versus what
#   fraction of the query they cover, and says so. This is a WARNING, not a
#   redesign: choosing a valid background for the subclass question (restrict
#   the query to gained peaks already inside WT ATAC? use the WT+KO union?) is a
#   scientific decision, not a scripting one.
#
# Inputs (env via pipeline.config + prior steps):
#   GAINED_SET            ${RUN_DIR}/17_gained_set/gained_set.bed
#   MARK_COLLAPSED_DIR    ${RUN_DIR}/18_chromatin_context/marks_collapsed
#   WT_SUBCLASS_DIR       8-class subclass BEDs (read by step 17, not here)
#   WT_SUBCLASS_BG_DIR    OPTIONAL override for the 4-class collapsed subclass
#                         BEDs. Leave UNSET: step 17 derives them in-run into
#                         <17_gained_set>/_collapsed_subclasses/.
#   WT_ATAC_CONSENSUS, HG19_CHROM_SIZES, HG19_FASTA, HG19_BLACKLIST
#   SCRIPT_DIR (exported by wrapper)   -> scripts/slop_sweep_shuffle_v3.sh
#   PERM_NITER (default 1000), PERM_OVERSAMPLE (default 30)
#
# Outputs (to STEP_OUT_DIR):
#   marks_genome_null.tsv           marks_candidate_null.tsv
#   subclass_genome_null.tsv        subclass_candidate_null.tsv          (4-class)
#
# CANONICAL CONTIGS
#   Both subclass schemes come from step 17, which drops non-standard contigs
#   (1,087 of the WT ATAC consensus's 56,682; ~893 are chr6/chr17 alternate
#   haplotypes, i.e. duplicate sequence of the primary chromosomes). The chapter
#   cites the canonical 55,595. NOTE that WT_ATAC_CONSENSUS (the candidate-null
#   INCL pool) and gained_set.bed are NOT filtered here -- see step 17's header.
#   nfya/subclass_genome_null_nfya.tsv
#   nfya/subclass_candidate_null_nfya.tsv                                (8-class)
#   <name>_intersections/           observed intersections per run (from v3)
# =============================================================================

set -euo pipefail

source "${HATKIT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}/lib/shell_utils.sh"
load_dependency "bedtools" || { echo "ERROR: bedtools not available" >&2; exit 1; }

# Fail with the variable name and the file that sets it, not "unbound variable".
: "${STEP_OUT_DIR:?STEP_OUT_DIR must be set (exported by the wrapper)}"
: "${WT_ATAC_CONSENSUS:?WT_ATAC_CONSENSUS must be set (pipeline.config)}"
: "${WT_SUBCLASS_DIR:?WT_SUBCLASS_DIR must be set (pipeline.config)}"
: "${HG19_CHROM_SIZES:?HG19_CHROM_SIZES must be set (pipeline.config)}"
: "${HG19_FASTA:?HG19_FASTA must be set (pipeline.config)}"
: "${HG19_BLACKLIST:?HG19_BLACKLIST must be set (pipeline.config)}"

OUT="${STEP_OUT_DIR}"
mkdir -p "${OUT}"

RUN_DIR="${RUN_DIR:-.}"
GAINED_SET="${GAINED_SET:-${RUN_DIR}/17_gained_set/gained_set.bed}"
MARK_COLLAPSED_DIR="${MARK_COLLAPSED_DIR:-${RUN_DIR}/18_chromatin_context/marks_collapsed}"
SHUFFLE="${SHUFFLE_SCRIPT:-${HATKIT_ROOT}/lib/slop_sweep_shuffle_v3.sh}"

NITER="${PERM_NITER:-1000}"
OVERSAMPLE="${PERM_OVERSAMPLE:-30}"

if [[ ! -s "${GAINED_SET}" ]]; then
    echo "ERROR: gained_set.bed not found or empty: ${GAINED_SET} (run step 17 first)" >&2
    exit 1
fi
if [[ ! -f "${SHUFFLE}" ]]; then
    echo "ERROR: shuffle script not found: ${SHUFFLE}" >&2
    exit 1
fi

# The NF-YA-free 4-class subclass BEDs. Only the 8-class set exists on disk;
# step 17 derives the 4-class union from it INSIDE the run, so a run is
# self-contained and cannot pick up an external artifact of a different vintage
# than the 8-class set it must agree with. WT_SUBCLASS_BG_DIR overrides.
if [[ -n "${WT_SUBCLASS_BG_DIR:-}" ]]; then
    SUB_DIR="${WT_SUBCLASS_BG_DIR}"
    SUB_SRC="WT_SUBCLASS_BG_DIR override"
else
    SUB_DIR="$(dirname "${GAINED_SET}")/_collapsed_subclasses"
    SUB_SRC="built by step 17"
fi
# 8-class, ALSO canonical-filtered by step 17. Previously this read
# WT_SUBCLASS_DIR raw, so the NF-YA enrichment shuffled against BEDs still
# carrying the 1,087 non-standard contigs (~893 of them chr6/chr17 alternate
# haplotypes = duplicate sequence of the primary chromosomes). The primary and
# NF-YA runs would then have been over different universes.
SUB_NFYA_DIR="$(dirname "${GAINED_SET}")/_subclasses_nfya"

require_subclass_bg() {
    local why=""
    if [[ ! -e "${SUB_DIR}" ]]; then
        why="path does not exist"
    elif [[ ! -d "${SUB_DIR}" ]]; then
        why="exists but is not a directory"
    else
        local missing=() c
        for c in bcl11a_gata1 bcl11a_only gata1_only atac_only; do
            [[ -s "${SUB_DIR}/${c}.bed" ]] || missing+=("${c}.bed")
        done
        if [[ "${#missing[@]}" -eq 0 ]]; then
            # The 8-class canonical set must exist too, or the NF-YA run would
            # silently fall back to raw WT_SUBCLASS_DIR and shuffle against a
            # different universe than the primary run.
            local m8=()
            for c in bcl11a_gata1 bcl11a_gata1_nfya bcl11a_only bcl11a_nfya \
                     gata1_only gata1_nfya atac_only nfya_only; do
                [[ -s "${SUB_NFYA_DIR}/${c}.bed" ]] || m8+=("${c}.bed")
            done
            if [[ "${#m8[@]}" -gt 0 ]]; then
                echo "ERROR: 8-class canonical subclass BEDs missing from:" >&2
                echo "         ${SUB_NFYA_DIR}" >&2
                echo "       missing: ${m8[*]}" >&2
                echo "       Step 17 emits these alongside _collapsed_subclasses/. If the" >&2
                echo "       directory is absent entirely, step 17 predates the canonical" >&2
                echo "       filter — reset gained_set to PENDING and re-run it." >&2
                exit 1
            fi
            return 0
        fi
        why="missing expected 4-class BED(s): ${missing[*]}"
    fi

    echo "ERROR: collapsed 4-class subclass BEDs unusable (${SUB_SRC}): ${why}" >&2
    echo "         ${SUB_DIR}" >&2
    local parent; parent="$(dirname "${SUB_DIR}")"
    if [[ -d "${SUB_DIR}" ]]; then
        echo "       contains: $(ls -1 "${SUB_DIR}" 2>/dev/null | tr '\n' ' ')" >&2
    elif [[ -d "${parent}" ]]; then
        echo "       ${parent} contains: $(ls -1 "${parent}" 2>/dev/null | tr '\n' ' ')" >&2
    fi
    echo "" >&2
    if [[ -n "${WT_SUBCLASS_BG_DIR:-}" ]]; then
        echo "       WT_SUBCLASS_BG_DIR is set in pipeline.config and is overriding the" >&2
        echo "       in-pipeline build. Either point it at a valid 4-class directory or" >&2
        echo "       UNSET it, in which case step 17 builds the collapse from" >&2
        echo "       WT_SUBCLASS_DIR into <17_gained_set>/_collapsed_subclasses." >&2
    else
        echo "       Step 17 builds these by unioning the 8-class BEDs in WT_SUBCLASS_DIR" >&2
        echo "       (bcl11a_gata1 u bcl11a_gata1_nfya, etc). Run step 17 first." >&2
        echo "       If step 17 already succeeded, it predates the collapse builder --" >&2
        echo "       reset gained_set to PENDING in pipeline_state.json and re-run it." >&2
    fi
    exit 1
}
require_subclass_bg
echo "subclass BEDs (4-class, ${SUB_SRC}): ${SUB_DIR}"

# ── Background-saturation diagnostic ─────────────────────────────────────────
# Only meaningful for the candidate null, where INCL bounds the shuffle. If the
# targets cover essentially all of the INCL pool, the null cannot miss and every
# fold is compressed toward the query's own coverage of that pool.
check_saturation() {
    local label="$1" markdir="$2" incl="$3"
    [[ -n "${incl}" && -s "${incl}" ]] || return 0

    local merged; merged="$(mktemp)"
    cat "${markdir}"/*.bed 2>/dev/null | cut -f1-3 | sort -k1,1 -k2,2n \
        | bedtools merge -i - > "${merged}"

    local n_bg n_bg_hit n_q n_q_hit
    n_bg="$(wc -l < "${incl}")"
    n_bg_hit="$(bedtools intersect -u -a "${incl}" -b "${merged}" | wc -l)"
    n_q="$(wc -l < "${GAINED_SET}")"
    n_q_hit="$(bedtools intersect -u -a "${GAINED_SET}" -b "${merged}" | wc -l)"
    rm -f "${merged}"

    python3 - "${label}" "${n_bg}" "${n_bg_hit}" "${n_q}" "${n_q_hit}" <<'PYEOF'
import sys
label, n_bg, n_bg_hit, n_q, n_q_hit = sys.argv[1], *map(int, sys.argv[2:6])
bg = n_bg_hit / n_bg if n_bg else 0.0
q  = n_q_hit  / n_q  if n_q  else 0.0
print(f"  coverage: targets hit {n_bg_hit}/{n_bg} ({bg:.1%}) of the shuffle background, "
      f"{n_q_hit}/{n_q} ({q:.1%}) of the query")
if bg >= 0.95 and (bg - q) >= 0.20:
    print("  WARNING: the targets PARTITION the candidate-null background — a shuffled", file=sys.stderr)
    print(f"           region lands in a target {bg:.0%} of the time, but only {q:.0%} of query", file=sys.stderr)
    print("           regions are in any target. Every target is forced toward 'depleted'", file=sys.stderr)
    print("           by the background choice alone. The fold column is NOT readable as", file=sys.stderr)
    print("           enrichment/depletion here — only the RELATIVE ordering across targets", file=sys.stderr)
    print("           is. Pick a background the query is actually drawn from before quoting", file=sys.stderr)
    print("           these folds.", file=sys.stderr)
PYEOF
}

# ── Enrichment runner: query × target-dir × null ─────────────────────────────
# $1 label  $2 target MARKDIR  $3 null (genome|candidate)  $4 outdir  $5 suffix
run_enrichment() {
    local label="$1" markdir="$2" null="$3" outdir="$4" suffix="${5:-}"
    mkdir -p "${outdir}"
    local out_tsv="${outdir}/${label}_${null}_null${suffix}.tsv"

    # -s not -f: a zero-byte file from a killed job must not checkpoint as done.
    if [[ -s "${out_tsv}" ]]; then
        echo "  CHECKPOINT: $(basename "${out_tsv}") exists — skipping"
        return 0
    fi
    if [[ ! -d "${markdir}" ]] || ! ls "${markdir}"/*.bed >/dev/null 2>&1; then
        echo "  SKIP ${label}${suffix} (${null}): no *.bed in ${markdir}"
        return 0
    fi

    local incl=""
    [[ "${null}" == "candidate" ]] && incl="${WT_ATAC_CONSENSUS}"

    echo "[$(date '+%H:%M:%S')] ${label}${suffix} × ${null} null  (n_iter=${NITER})"
    echo "  targets: ${markdir}  ($(ls "${markdir}"/*.bed | wc -l) bed files)"
    [[ "${null}" == "candidate" ]] && check_saturation "${label}${suffix}" "${markdir}" "${incl}"

    MARKDIR="${markdir}" \
    PATTERN='*.bed' \
    GENOME="${HG19_CHROM_SIZES}" \
    FASTA="${HG19_FASTA}" \
    BLACKLIST="${HG19_BLACKLIST}" \
    INCL="${incl}" \
    INTDIR="${outdir}/${label}_${null}_intersections${suffix}" \
        bash "${SHUFFLE}" "${GAINED_SET}" "${out_tsv}" "${NITER}" "${OVERSAMPLE}"

    [[ -s "${out_tsv}" ]] || { echo "ERROR: ${SHUFFLE} exited 0 but wrote no rows to ${out_tsv}" >&2
                              exit 1; }
    echo "  Written: ${out_tsv}"
}

# ── Marks: collapsed WT histone marks from step 18 ───────────────────────────
# One run each: the mark BEDs carry no NF-YA dimension, so there is nothing to
# partition. These are the folds that ARE directly readable.
echo "=== Mark enrichment ==="
run_enrichment "marks" "${MARK_COLLAPSED_DIR}" "genome"    "${OUT}"
run_enrichment "marks" "${MARK_COLLAPSED_DIR}" "candidate" "${OUT}"

# ── Subclasses: PRIMARY (4-class, NF-YA-free) ────────────────────────────────
echo ""
echo "=== Subclass enrichment — PRIMARY (BCL11A × GATA1, 4-class) ==="
run_enrichment "subclass" "${SUB_DIR}" "genome"    "${OUT}"
run_enrichment "subclass" "${SUB_DIR}" "candidate" "${OUT}"

# ── Subclasses: NF-YA-inclusive (8-class) ────────────────────────────────────
echo ""
echo "=== Subclass enrichment — NF-YA-inclusive (8-class) [nfya/] ==="
run_enrichment "subclass" "${SUB_NFYA_DIR}" "genome"    "${OUT}/nfya" "_nfya"
run_enrichment "subclass" "${SUB_NFYA_DIR}" "candidate" "${OUT}/nfya" "_nfya"

echo ""
echo "20_perm_enrichment complete. Outputs in ${OUT}"
echo "  Read the ext=0 rows for direct overlap; p=one-sided empirical, fdr=BH within extension."
echo "  marks_candidate_null.tsv folds are directly readable."
echo "  subclass_*_candidate_null*.tsv: see the coverage/WARNING lines above — the"
echo "  subclass BEDs partition the candidate background, so read RELATIVE ordering"
echo "  across subclasses, not the fold values themselves."
