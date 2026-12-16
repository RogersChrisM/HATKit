#!/usr/bin/env bash
# =============================================================================
# Script:      00c_selfmotif_qc.sh
# Author:      Christopher M. Rogers (https://github.com/RogersChrisM/)
# Pipeline:    WT / Chapter 3
# Step:        00c  (runs after 00_canonical_peaks, before 01_peak_annotation)
#
# Description:
#   Per-assay SELF-MOTIF QC. For each assay, runs HOMER known-motif enrichment
#   on that assay's FULL consensus peak set (the replicate-intersection BED from
#   00_canonical_peaks) against a randomized-genome background, then asks a
#   single QC question:
#
#       "Is <X>'s own motif enriched in <X>'s occupancy consensus?"
#
#   This is deliberately NOT step 06. Step 06 partitions the ATAC universe into
#   co-occupancy subclasses and tests each against TWO backgrounds (genome-random
#   for QC, accessible-chromatin for the publishable result, foreground stripped).
#   This step is the upstream sanity gate that must pass BEFORE any of that is
#   meaningful: take each assay's whole consensus, unpartitioned, and confirm the
#   naive genome-random enrichment recovers the expected motif. It answers
#   "is this occupancy set what it claims to be", not "what is specifically
#   enriched relative to open chromatin".
#
#   Because the question is occupancy-vs-genome, the ONLY background here is
#   HOMER's randomized genome (-size given, no -bg). There is no foreground strip
#   (no subclass/background overlap to remove) and no accessible-chromatin
#   contrast — adding either would duplicate step 06 and change the question.
#
# Expected outcomes (what a healthy freeze looks like):
#   GATA1 consensus  -> GATA family top-ranked            (autonomous; must pass)
#   NFYA  consensus  -> NFY(CCAAT) strongly enriched      (autonomous; must pass)
#   ATAC  consensus  -> open-chromatin vocabulary
#                       (CTCF / AP-1 / GATA in erythroid) (context set, not a factor)
#   BCL11A consensus -> BCL11A motif NEAR-NULL            (EXPECTED: non-autonomous
#                       recruitment — see step 16 autonomy analysis; a strong
#                       BCL11A self-motif here would be the surprise, not its
#                       absence)
#
#   The BCL11A expectation is exactly why this step WARNS and never fails: a
#   self-recovery gate that aborted on non-recovery would abort every run on the
#   one factor whose non-recovery is a headline result.
#
# QC gate (soft): for each assay flagged AUTONOMOUS in the recovery map, warn
#   loudly if its own motif is not enriched at SELF_QC_LOGP_WARN. ATAC and BCL11A
#   are flagged NON_AUTONOMOUS and are reported, never warned on. Nothing here
#   ever exits non-zero on a biological result; only genuine tool failures
#   (missing input, HOMER crash) abort.
#
# Inheritance / conventions carried over from step 06 (do not re-invent):
#   - module load attempted before PATH fallback (avoid conda GLIBCXX shadowing).
#   - findMotifsGenome.pl with -size given -nomotif (known-library enrichment is
#     HOMER's DEFAULT; -nomotif only suppresses de novo. Do NOT add a bare
#     -mknown: it requires a motif-file argument and silently breaks the call.)
#   - HOMER exits 0 even on divide-by-zero; knownResults.txt existence is checked
#     after every run rather than trusting the exit code.
#   - Self-motif detection keys on HOMER's STAMPED names, incl. the NF-YA alias
#     fix: match 'NFY(CCAAT)' / 'NFY' — never the 'NF-Y' hyphen form, which
#     silently fails to match and renders blank (the step-06 figure bug).
#   - Absolute paths only in sourced config; '~' does not expand when sourced.
#   - Emitted TSVs are LF-terminated.
#
# Usage:
#   Invoked by run_wt_pipeline.sh as step 'selfmotif_qc'. Standalone:
#     RUN_DIR=wt_YYYY-MM-DD_HHMMSS \
#     source config/pipeline.config && bash scripts/00c_selfmotif_qc.sh
#
# Inputs (env, from pipeline.config / run wrapper):
#   RUN_DIR              run directory (contains 00_canonical_peaks/)
#   GENOME               HOMER genome tag (e.g. hg19)
#   HOMER_PREPARSED_DIR  HOMER preparsed dir (avoids re-preparse per run)
#   HOMER_VERSION        module name for HOMER (PATH fallback if unset)
#   HOMER_SIZE           region size mode (default: given)
#   SELF_QC_LOGP_WARN    ln(P) threshold for the soft autonomous-recovery gate
#                        (default: -10; HOMER logP is natural log, more negative
#                        = more enriched)
#   NFY_ENABLED          "true"/"false" — include NFYA (gated like the rest of
#                        the pipeline; default true)
#   THREADS              HOMER -p (default 4)
#
# Inputs (files):
#   ${RUN_DIR}/00_canonical_peaks/<assay>_consensus_canonical.bed
#       assay in: atac, bcl11a, gata1, nfya   (nfya optional)
#
# Outputs -> ${RUN_DIR}/00c_selfmotif_qc/
#   <assay>/knownResults.txt                 raw HOMER output per assay
#   <assay>/homerResults*  (suppressed; -nomotif)
#   self_motif_qc.tsv                        one row per assay: rank/logP/%tgt/%bg
#                                            of its own motif + PASS/WARN/REPORT
#   self_motif_qc_topmotifs.tsv              top-5 motifs per assay (orientation)
#   00c_selfmotif_qc.log  (via the wrapper's per-step log redirection)
#
# Depends on: canonical_peaks (00)
#
# Creation Date: 2026-07-14
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/utils.sh"

# ---------------------------------------------------------------------------
# Config block (env overrides secondary) — mirrors step 06 layout
# ---------------------------------------------------------------------------
: "${RUN_DIR:?RUN_DIR must be set}"
GENOME="${GENOME:-hg19}"
HOMER_SIZE="${HOMER_SIZE:-given}"
SELF_QC_LOGP_WARN="${SELF_QC_LOGP_WARN:--10}"
NFY_ENABLED="${NFY_ENABLED:-true}"
THREADS="${THREADS:-4}"
HOMER_PREPARSED_DIR="${HOMER_PREPARSED_DIR:-}"

CANON_DIR="${RUN_DIR}/00_canonical_peaks"
OUT_DIR="${RUN_DIR}/00c_selfmotif_qc"
mkdir -p "${OUT_DIR}"

QC_TSV="${OUT_DIR}/self_motif_qc.tsv"
TOP_TSV="${OUT_DIR}/self_motif_qc_topmotifs.tsv"

# ---------------------------------------------------------------------------
# Assay -> (consensus bed prefix, self-motif regex, autonomy class)
#
# self-motif regex matches HOMER's STAMPED knownResults name. Case-insensitive.
# NOTE the NF-YA alias: match 'NFY' (as in 'NFY(CCAAT)/Promoter/Homer'), NEVER
# 'NF-Y' — the hyphen form is what silently blanked the step-06 figure.
#
# autonomy class:
#   AUTONOMOUS      -> soft-gated: warn if self-motif not enriched past threshold
#   NON_AUTONOMOUS  -> reported only, never warned (BCL11A: null is the result)
#   CONTEXT         -> ATAC: characterizes the background set, not a factor;
#                      reported, never warned
# ---------------------------------------------------------------------------
declare -a ASSAYS=()
declare -A SELF_RE=()
declare -A CLASS=()
declare -A REQUIRED=()
declare -A BED_ALIASES=()

# name  self_motif_regex  class(AUTONOMOUS|NON_AUTONOMOUS|CONTEXT)
#   required(REQUIRED|OPTIONAL)  bed_aliases(space-separated filename stems tried
#   in order against <stem>_consensus_canonical.bed)
# NOTE regex: use [(] and [)] not \( \) — the backslash form triggers
#   "awk: escape sequence treated as plain" warnings in the parser below.
register_assay() {  # name regex class required bed_aliases
    ASSAYS+=("$1"); SELF_RE["$1"]="$2"; CLASS["$1"]="$3"
    REQUIRED["$1"]="$4"; BED_ALIASES["$1"]="$5"
}

# atac has no single "own" motif; its self pattern is a diagnostic (CTCF) purely
# so the table has a populated reference row. It is CONTEXT, never gated.
#
# bed_aliases: 00b names the consensus BED from the samples.tsv assay LABEL,
# lowercased. NF-YA is labeled "NFY" there, so its file is nfy_consensus_*.bed —
# but this script's assay key is "nfya" (matching the motif vars / subclass
# vocabulary). Try both stems so the label/key mismatch can't cause a miss.
register_assay "atac"   'CTCF[(]Zf[)]'                "CONTEXT"        "REQUIRED" "atac"
register_assay "bcl11a" 'Bcl11a[(]Zf[)]|BCL11A'       "NON_AUTONOMOUS" "REQUIRED" "bcl11a"
register_assay "gata1"  'Gata1[(]Zf[)]|GATA'          "AUTONOMOUS"     "REQUIRED" "gata1"
# NF-YA is OPTIONAL: not every WT freeze includes it. Missing -> skip, not abort.
if [[ "${NFY_ENABLED:-auto}" != "false" ]]; then
    register_assay "nfya" 'NFY[(]CCAAT[)]|(^|[^-])NFY' "AUTONOMOUS"    "OPTIONAL" "nfy nfya"
fi

# ---------------------------------------------------------------------------
# Tool loading — utils.sh::load_dependency takes a MODULE NAME (one arg, not a
# tool name) and no-ops cleanly when there is no 'module' system (e.g. --local
# on a workstation). So we do not treat a load failure as fatal here: attempt
# the load, then verify the actual binary and fail on THAT, with a message that
# points at the real problem.
# ---------------------------------------------------------------------------
load_dependency "${HOMER_VERSION:-homer}" || true
if ! command -v findMotifsGenome.pl >/dev/null 2>&1; then
    echo "[00c][ERROR] HOMER (findMotifsGenome.pl) not on PATH after attempting to load module '${HOMER_VERSION:-homer}'." >&2
    echo "[00c][ERROR]   Set HOMER_VERSION in pipeline.config to a loadable module, or put HOMER on PATH." >&2
    exit 1
fi

PREPARSE_FLAG=()
if [[ -n "${HOMER_PREPARSED_DIR}" ]]; then
    mkdir -p "${HOMER_PREPARSED_DIR}"
    PREPARSE_FLAG=(-preparsedDir "${HOMER_PREPARSED_DIR}")
fi

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# Robust integer increment under set -e (bare (( )) returns 1 when result is 0).
incr() { local n="$1"; printf '%d' "$(( n + 1 ))"; }

# Pull the best (lowest-p, i.e. first-encountered since HOMER sorts ascending)
# row whose motif name matches a regex. Emits: rank<TAB>logP<TAB>%tgt<TAB>%bg
# <TAB>name  — or nothing if no match. Reads knownResults.txt (skips header).
#
# HOMER knownResults.txt columns (1-based):
#   1 Motif Name  3 P-value  4 log(P-value)  7 %Target  9 %Background
best_self_row() {
    local kr="$1" re="$2"
    awk -F'\t' -v re="$re" '
        NR==1 { next }                              # header
        {
            name=$1
            if (name ~ re) {
                # first match wins (file is p-sorted ascending); print and stop
                printf "%d\t%s\t%s\t%s\t%s\n", NR-1, $4, $7, $9, $1
                exit
            }
        }
    ' "$kr"
}

top5() {  # kr assay -> append 5 rows to TOP_TSV
    local kr="$1" assay="$2"
    awk -F'\t' -v a="$assay" '
        NR==1 { next }
        NR>=2 && NR<=6 {
            printf "%s\t%d\t%s\t%s\t%s\t%s\n", a, NR-1, $1, $4, $7, $9
        }
    ' "$kr" >> "${TOP_TSV}"
}

# ---------------------------------------------------------------------------
# Headers (LF-terminated)
# ---------------------------------------------------------------------------
printf 'assay\tclass\tconsensus_n_peaks\tself_motif\tself_rank\tself_logP\tself_pct_target\tself_pct_bg\tqc_status\n' > "${QC_TSV}"
printf 'assay\trank\tmotif\tlogP\tpct_target\tpct_bg\n' > "${TOP_TSV}"

WARN_COUNT=0

# ---------------------------------------------------------------------------
# Per-assay HOMER + QC
# ---------------------------------------------------------------------------
for assay in "${ASSAYS[@]}"; do
    aout="${OUT_DIR}/${assay}"
    cls="${CLASS[$assay]}"
    mkdir -p "${aout}"

    # Resolve the consensus BED across candidate filename stems (label vs key).
    bed=""
    for stem in ${BED_ALIASES[$assay]}; do
        cand="${CANON_DIR}/${stem}_consensus_canonical.bed"
        if [[ -s "${cand}" ]]; then bed="${cand}"; break; fi
    done

    if [[ -z "${bed}" ]]; then
        if [[ "${REQUIRED[$assay]}" == "OPTIONAL" ]]; then
            echo "[00c] ${assay}: consensus BED absent (tried: ${BED_ALIASES[$assay]}) — OPTIONAL assay, skipping." \
                 "(NF-YA is not part of every WT freeze; expected, not an error.)"
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
                "${assay}" "${cls}" "0" "SKIPPED_NO_INPUT" "NA" "NA" "NA" "NA" "SKIPPED" >> "${QC_TSV}"
            continue
        fi
        echo "[00c][ERROR] consensus BED missing for REQUIRED assay '${assay}' (tried: ${BED_ALIASES[$assay]}) in ${CANON_DIR}" >&2
        echo "[00c][ERROR]   00c depends on 00_canonical_peaks (00b); run that first." >&2
        exit 1
    fi

    n_peaks="$(grep -vcE '^(#|track|browser)' "${bed}" || true)"
    echo "[00c] ${assay}: HOMER self-motif QC on ${n_peaks} consensus peaks (class=${cls})"
    echo "[00c]   background = randomized genome (-size ${HOMER_SIZE}); no foreground strip (by design)"

    # Clear any prior-run knownResults.txt FIRST. HOMER exits 0 even when it
    # crashes and writes nothing; if a stale file from a previous run survived,
    # the existence check below would silently pass on it (the checkpoint-on-
    # partial-output failure mode). Removing it means the check can only ever
    # see output produced by THIS invocation.
    rm -f "${aout}/knownResults.txt"

    # findMotifsGenome.pl: known-motif enrichment only, randomized-genome
    # background (no -bg), de novo suppressed. -size given: use each peak's own
    # width.
    #
    # NOTE: do NOT pass -mknown here. -mknown <file> means "check THESE specific
    # motifs" and REQUIRES a motif-file argument; passing it bare makes HOMER
    # consume the next token (-p) as the filename, mis-parse the rest, print
    # usage, and exit 0 with no output. Built-in known-library enrichment is
    # HOMER's DEFAULT (it runs unless -noknown is given), so -nomotif alone
    # yields exactly the known-only run we want.
    set +e
    findMotifsGenome.pl \
        "${bed}" "${GENOME}" "${aout}" \
        -size "${HOMER_SIZE}" \
        -nomotif \
        -p "${THREADS}" \
        "${PREPARSE_FLAG[@]}" \
        > "${aout}/homer.stdout.log" 2> "${aout}/homer.stderr.log"
    homer_rc=$?
    set -e

    kr="${aout}/knownResults.txt"
    # HOMER exits 0 even on divide-by-zero; trust the file, not the code.
    if [[ ! -s "${kr}" ]]; then
        echo "[00c][ERROR] ${assay}: HOMER produced no knownResults.txt (rc=${homer_rc})." >&2
        echo "[00c][ERROR]   This is a TOOL failure, not a QC result. See ${aout}/homer.stderr.log" >&2
        exit 1
    fi
    if [[ "${homer_rc}" -ne 0 ]]; then
        echo "[00c][WARN] ${assay}: HOMER rc=${homer_rc} but knownResults.txt exists; proceeding." >&2
    fi

    top5 "${kr}" "${assay}"

    # Self-motif recovery
    row="$(best_self_row "${kr}" "${SELF_RE[$assay]}" || true)"
    if [[ -z "${row}" ]]; then
        self_motif="NOT_FOUND"; self_rank="NA"; self_logP="NA"
        self_tgt="NA"; self_bg="NA"; found=0
    else
        IFS=$'\t' read -r self_rank self_logP self_tgt self_bg self_motif <<< "${row}"
        found=1
    fi

    # ---- soft QC gate -------------------------------------------------------
    # Only AUTONOMOUS assays are gated. Comparison is numeric on ln(P); more
    # negative than SELF_QC_LOGP_WARN = enriched = PASS.
    qc_status="REPORT"
    case "${cls}" in
        AUTONOMOUS)
            if [[ "${found}" -eq 1 ]] && awk -v v="${self_logP}" -v t="${SELF_QC_LOGP_WARN}" \
                    'BEGIN{ exit !(v+0 <= t+0) }'; then
                qc_status="PASS"
            else
                qc_status="WARN"
                WARN_COUNT="$(incr "${WARN_COUNT}")"
                echo "[00c][WARN] =====================================================" >&2
                echo "[00c][WARN] SELF-MOTIF QC: ${assay} (AUTONOMOUS) did not recover its own motif." >&2
                if [[ "${found}" -eq 1 ]]; then
                    echo "[00c][WARN]   best self-match: ${self_motif}" >&2
                    echo "[00c][WARN]   rank=${self_rank} logP=${self_logP} (%tgt=${self_tgt} %bg=${self_bg})" >&2
                    echo "[00c][WARN]   threshold logP <= ${SELF_QC_LOGP_WARN} not met." >&2
                else
                    echo "[00c][WARN]   self-motif regex matched NO row in knownResults.txt." >&2
                    echo "[00c][WARN]   check the stamped motif name / alias regex for ${assay}." >&2
                fi
                echo "[00c][WARN]   ${assay} occupancy consensus may be over-called, mislabeled," >&2
                echo "[00c][WARN]   or the wrong file. Inspect before trusting downstream steps." >&2
                echo "[00c][WARN] =====================================================" >&2
            fi
            ;;
        NON_AUTONOMOUS)
            qc_status="REPORT_NONAUTO"
            echo "[00c] ${assay}: NON_AUTONOMOUS — self-motif reported, not gated." \
                 "best=${self_motif} rank=${self_rank} logP=${self_logP}" \
                 "(a null here is expected; see step 16)"
            ;;
        CONTEXT)
            qc_status="REPORT_CONTEXT"
            echo "[00c] ${assay}: CONTEXT set — reference motif reported, not gated." \
                 "best=${self_motif} rank=${self_rank} logP=${self_logP}"
            ;;
    esac

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${assay}" "${cls}" "${n_peaks}" "${self_motif}" "${self_rank}" \
        "${self_logP}" "${self_tgt}" "${self_bg}" "${qc_status}" >> "${QC_TSV}"
done

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo "[00c] self-motif QC table: ${QC_TSV}"
echo "[00c] top-motif orientation table: ${TOP_TSV}"
if [[ "${WARN_COUNT}" -gt 0 ]]; then
    echo "[00c] COMPLETE with ${WARN_COUNT} autonomous-recovery WARNING(S) — see log above." >&2
    echo "[00c] (warnings do not fail the pipeline; this is a soft QC gate by design)"
else
    echo "[00c] COMPLETE — all autonomous assays recovered their own motif."
fi
exit 0
