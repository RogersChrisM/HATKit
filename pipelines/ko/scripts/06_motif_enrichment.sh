#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — shared utils from <repo>/lib
# =============================================================================
# 06_motif_enrichment.sh
# HOMER findMotifsGenome.pl on gained/lost peaks for ATAC, GATA1, NF-YA.
# Two backgrounds: WT ATAC consensus and KO ATAC consensus.
#
# Checkpoint: skips any condition whose knownResults.txt already exists.
# =============================================================================

set -euo pipefail

source "${HATKIT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}/lib/shell_utils.sh"

load_dependency "homer" || { echo "ERROR: homer not available" >&2; exit 1; }

OUT="${STEP_OUT_DIR}"
# NF-YA partitioning: nfya_* contrasts are wholly NF-YA -> ${OUT}/nfya/
mkdir -p "${OUT}/nfya"
contrast_out_dir() { case "$1" in nfya_*) printf '%s\n' "${OUT}/nfya" ;; *) printf '%s\n' "${OUT}" ;; esac; }
mkdir -p "${OUT}/bg_wt_atac" "${OUT}/bg_ko_atac" \
         "${OUT}/nfya/bg_wt_atac" "${OUT}/nfya/bg_ko_atac"

GENOME="${HOMER_GENOME:-hg19}"
CORES="${LSF_CORES_DEFAULT:-4}"

# Minimum foreground peaks for a HOMER known-motif enrichment to mean anything.
#
# The old gate was 10, which let nfya_ko51_gained (30 peaks) and
# nfya_ko56_gained (57) through to findMotifsGenome.pl. With N foreground
# sequences the "% of Target Sequences with Motif" column has granularity
# 100/N: at N=30 a single peak moves it 3.3 points, so an enrichment of "16.7%
# vs 9.1% background" is five peaks. Against ~430 known vertebrate motifs that
# is ~14 tests per peak. No configuration of 30 peaks yields a trustworthy
# enrichment, and a foreground that small is also the likeliest to make HOMER
# emit an empty knownResults.txt -- i.e. the contrast most able to take the
# whole step down with it.
#
# 200 gives 0.5-point granularity on the target column. Set lower deliberately
# and with a reason, not by default.
HOMER_MIN_PEAKS="${HOMER_MIN_PEAKS:-200}"

# ── Extract BED from HATKit TSV ───────────────────────────────────────────────
tsv_to_bed() {
    local tsv="$1" out="$2"
    python3 - << PYEOF
import pandas as pd
df = pd.read_csv("${tsv}", sep="\t")
cols = list(df.columns)
if "chrom" in cols:
    coord_cols = ["chrom","start","end"]
elif "Chr" in cols:
    coord_cols = ["Chr","Start","End"]
else:
    coord_cols = cols[:3]
bed = df[coord_cols].copy()
bed.columns = ["chrom","start","end"]
bed["name"]   = [f"peak_{i}" for i in range(len(bed))]
bed["score"]  = 0
bed["strand"] = "."
bed.to_csv("${out}", sep="\t", header=False, index=False)
print(f"  {len(bed)} peaks → ${out}")
PYEOF
}

# ── HOMER enrichment with checkpoint ─────────────────────────────────────────
run_homer() {
    local label="$1"
    local input_bed="$2"
    local bg_bed="$3"
    local out_dir="$4"

    # Checkpoint: skip if knownResults.txt already exists
    if [[ -f "${out_dir}/knownResults.txt" ]]; then
        echo "  CHECKPOINT: ${label} ($(basename ${out_dir})) complete — skipping"
        return 0
    fi

    if [[ ! -f "${input_bed}" ]]; then
        echo "  SKIP ${label}: input not found"
        return 0
    fi

    local n_input
    n_input="$(wc -l < "${input_bed}")"
    if [[ "${n_input}" -lt "${HOMER_MIN_PEAKS}" ]]; then
        echo "  SKIP ${label} ($(basename ${out_dir})): ${n_input} peaks <" \
             "HOMER_MIN_PEAKS=${HOMER_MIN_PEAKS} -- foreground too small for a" \
             "meaningful known-motif enrichment (1 peak = $(awk -v n="${n_input}" \
             'BEGIN{printf "%.1f", 100/n}') percentage points)"
        SKIPPED+=("${label} [$(basename ${out_dir})] n=${n_input}")
        return 0
    fi

    echo "[$(date '+%H:%M:%S')] ${label} ($(basename ${out_dir})): ${n_input} peaks..."
    mkdir -p "${out_dir}"

    findMotifsGenome.pl \
        "${input_bed}" \
        "${GENOME}" \
        "${out_dir}" \
        -bg "${bg_bed}" \
        -p "${CORES}" \
        -size given \
        -nomotif \
        -mset vertebrates \
        2>&1 | tail -5

    # HOMER exits 0 even on divide-by-zero / internal crashes, so a non-zero
    # exit code is NOT a reliable failure signal. Verify the expected output
    # actually exists before declaring success.
    if [[ ! -s "${out_dir}/knownResults.txt" ]]; then
        echo "  ERROR: ${label} ($(basename ${out_dir})): findMotifsGenome.pl" \
             "returned 0 but knownResults.txt is missing/empty — treating as failure." >&2
        return 1
    fi

    echo "  Done: ${out_dir}"
}

# run_homer returns 1 on a real failure. Under `set -e` a bare call would abort
# the whole step on the FIRST bad contrast, discarding every contrast that had
# already succeeded -- 11 good HOMER runs thrown away because the 12th (usually
# a small NF-YA set) crashed. Collect failures instead and fail once, at the
# end, having done all the work that could be done.
FAILED=()
SKIPPED=()
try_homer() {
    local label="$1" tag="$4"
    if run_homer "$@"; then
        return 0
    fi
    FAILED+=("${label} [${tag}]")
    return 0
}

# ── Prepare temp BED files ────────────────────────────────────────────────────
TMPDIR_BEDS="$(mktemp -d)"
trap "rm -rf ${TMPDIR_BEDS}" EXIT

echo "[$(date '+%H:%M:%S')] Converting HATKit TSVs to BED format..."

declare -A INPUT_TSVS=(
    [atac_ko51_gained]="${ATAC_KO51_UP}"
    [atac_ko51_lost]="${ATAC_KO51_DOWN}"
    [atac_ko56_gained]="${ATAC_KO56_UP}"
    [atac_ko56_lost]="${ATAC_KO56_DOWN}"
    [gata1_ko51_gained]="${GATA1_KO51_UP}"
    [gata1_ko51_lost]="${GATA1_KO51_DOWN}"
    [gata1_ko56_gained]="${GATA1_KO56_UP}"
    [gata1_ko56_lost]="${GATA1_KO56_DOWN}"
    [nfya_ko51_gained]="${NFYA_KO51_UP}"
    [nfya_ko51_lost]="${NFYA_KO51_DOWN}"
    [nfya_ko56_gained]="${NFYA_KO56_UP}"
    [nfya_ko56_lost]="${NFYA_KO56_DOWN}"
)

declare -A INPUT_BEDS=()
for label in "${!INPUT_TSVS[@]}"; do
    tsv="${INPUT_TSVS[$label]}"
    bed="${TMPDIR_BEDS}/${label}.bed"
    # Checkpoint: if the HOMER output already exists we still need the BED
    # for any background that hasn't run yet — always convert
    if [[ -f "${tsv}" ]]; then
        tsv_to_bed "${tsv}" "${bed}"
        INPUT_BEDS[$label]="${bed}"
    else
        echo "  WARNING: ${tsv} not found — skipping ${label}"
    fi
done

WT_ATAC_BG="${WT_ATAC_CONSENSUS}"
KO51_ATAC_BG="${ATAC_KO51_CONSENSUS}"
KO56_ATAC_BG="${ATAC_KO56_CONSENSUS}"

# ── WT ATAC background ────────────────────────────────────────────────────────
echo ""
echo "=== Background: WT ATAC consensus ==="
for label in atac_ko51_gained atac_ko51_lost atac_ko56_gained atac_ko56_lost \
             gata1_ko51_gained gata1_ko51_lost gata1_ko56_gained gata1_ko56_lost \
             nfya_ko51_gained nfya_ko51_lost nfya_ko56_gained nfya_ko56_lost; do
    [[ -v INPUT_BEDS[$label] ]] || continue
    try_homer \
        "${label}" \
        "${INPUT_BEDS[$label]}" \
        "${WT_ATAC_BG}" \
        "$(contrast_out_dir "${label}")/bg_wt_atac/${label}"
done

# ── KO ATAC background ────────────────────────────────────────────────────────
echo ""
echo "=== Background: KO ATAC consensus ==="
for label in atac_ko51_gained atac_ko51_lost atac_ko56_gained atac_ko56_lost \
             gata1_ko51_gained gata1_ko51_lost gata1_ko56_gained gata1_ko56_lost \
             nfya_ko51_gained nfya_ko51_lost nfya_ko56_gained nfya_ko56_lost; do
    [[ -v INPUT_BEDS[$label] ]] || continue
    if [[ "${label}" == *ko51* ]]; then
        bg="${KO51_ATAC_BG}"
    else
        bg="${KO56_ATAC_BG}"
    fi
    try_homer \
        "${label}" \
        "${INPUT_BEDS[$label]}" \
        "${bg}" \
        "$(contrast_out_dir "${label}")/bg_ko_atac/${label}"
done

# ── Summary ───────────────────────────────────────────────────────────────────
# Count what actually landed on disk rather than inferring it from control flow.
# NF-YA lives under ${OUT}/nfya/ (contrast_out_dir), so count both roots -- and
# note that step 14 must search both roots too, or these runs are computed and
# then silently discarded at parse time.
echo ""
n_known=$(find "${OUT}" -name knownResults.txt -size +0c 2>/dev/null | wc -l)
n_primary=$(find "${OUT}" -path "${OUT}/nfya" -prune -o -name knownResults.txt -size +0c -print 2>/dev/null | wc -l)
n_nfya=$(find "${OUT}/nfya" -name knownResults.txt -size +0c 2>/dev/null | wc -l)
echo "06_motif_enrichment: ${n_known} non-empty knownResults.txt "\
     "(${n_primary} primary, ${n_nfya} under nfya/)"

if (( ${#SKIPPED[@]} > 0 )); then
    echo ""
    echo "SKIPPED ${#SKIPPED[@]} contrast(s) below HOMER_MIN_PEAKS=${HOMER_MIN_PEAKS}:"
    for sk in ${SKIPPED[@]+"${SKIPPED[@]}"}; do
        echo "    ${sk}"
    done
    echo "  These are not failures: the foreground is too small for the result to"
    echo "  mean anything. Step 14 will report the corresponding assay as absent."
fi

if (( ${#FAILED[@]} > 0 )); then
    echo "" >&2
    echo "ERROR: ${#FAILED[@]} contrast(s) failed:" >&2
    for f in ${FAILED[@]+"${FAILED[@]}"}; do
        echo "    ${f}" >&2
    done
    echo "  Contrasts that succeeded were kept; rerun to resume from the" \
         "checkpoint." >&2
    exit 1
fi

if (( n_known == 0 )); then
    echo "ERROR: no knownResults.txt produced anywhere -- nothing for step 14" \
         "to read." >&2
    exit 1
fi

echo "06_motif_enrichment complete. Outputs in ${OUT}"
