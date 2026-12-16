#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — shared utils from <repo>/lib
# =============================================================================
# 15_bin_signal.sh
# deepTools multiBigwigSummary bins — genome-wide signal matrices.
# Consumed by step 03 (replicate QC) as the universe-free primary panel.
#
# PERSISTENT CACHE
#   Genome-wide bins depend only on (bigWigs, blacklist, bin size) — none of
#   which change between pipeline runs. Computing them per dated run dir wastes
#   hours. Outputs are therefore cached in BINS_CACHE_DIR (outside the run dir,
#   same precedent as 00_merge_bigwigs.sh) and symlinked into STEP_OUT_DIR so
#   the run dir stays self-describing and step 03's paths work unchanged.
#
#   Staleness: each cached .tab carries a .inputs manifest (bigWig paths+sizes,
#   blacklist, bin size). If the manifest no longer matches, the cache entry is
#   recomputed automatically. To force a full rebuild, delete BINS_CACHE_DIR.
#
# CACHE INTEGRITY (fixed)
#   multiBigwigSummary streams --outRawCounts, so a job killed mid-write leaves
#   a NON-EMPTY partial .tab. The manifest is only moved into place on success,
#   which correctly handles CHANGED inputs -- but for UNCHANGED inputs (the
#   entire point of the cache) the old manifest still matches, and the old
#   `[[ -s "${cache_tab}" ]]` test only rejects a ZERO-byte file. So a truncated
#   matrix scored a CACHE HIT, step 03 consumed it, and nothing errored -- on
#   that run and on every subsequent run, because the cache lives outside the
#   run dir. Both .tab and .npz are now written to .tmp and moved into place
#   only after multiBigwigSummary exits 0; a killed job leaves the cache
#   untouched.
#
# PRE-FLIGHT
#   All bigWigs are checked for existence before ANY binning starts. A missing
#   path used to surface as a multiBigwigSummary failure after the job had been
#   queued and had begun reading; now it fails in seconds, listing every
#   missing file rather than only the first.
#
# BIN SIZES
#   BIN_SIZES (default "5000") is space-separated. Step 03 reads only the
#   QC_BIN_KB size (default 5kb). The previous hard-coded "1000 5000" computed
#   ~3.1M-bin 1kb matrices that nothing consumed; set BIN_SIZES="1000 5000" if
#   you want them back.
#
# NOTE FOR FREEZE
#   The run dir holds SYMLINKS into a mutable shared cache. If the cache is
#   later rebuilt (inputs changed, or BINS_CACHE_DIR deleted), previously
#   completed run dirs will silently resolve to the new matrices. Copy, don't
#   link, if a run dir must be immutable.
# =============================================================================

set -euo pipefail

source "${HATKIT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}/lib/shell_utils.sh"

# ── Required configuration ───────────────────────────────────────────────────
# Under `set -u` an unset var aborts with "DEEPTOOLS_BIN: unbound variable" and
# no indication of which file was supposed to set it. Fail with the name and the
# fix instead.
: "${STEP_OUT_DIR:?STEP_OUT_DIR must be set (exported by the wrapper)}"
: "${DEEPTOOLS_BIN:?DEEPTOOLS_BIN must be set (pipeline.config)}"
: "${HG19_BLACKLIST:?HG19_BLACKLIST must be set (pipeline.config)}"

require_vars() {
    local v missing=0
    for v in "$@"; do
        if [[ -z "${!v:-}" ]]; then
            echo "ERROR: ${v} is not set (pipeline.config)" >&2
            missing=$((missing + 1))
        fi
    done
    [[ "${missing}" -eq 0 ]]
}

# Names first, values second: require_vars must run BEFORE any array is built
# from them, or `set -u` aborts during the array construction it is meant to
# guard.
ATAC_BW_VARS=(ATAC_KO51_BW_1 ATAC_KO51_BW_2 ATAC_KO56_BW_1 ATAC_KO56_BW_2
              WT_ATAC_BW_1 WT_ATAC_BW_2)
GATA1_BW_VARS=(GATA1_KO51_BW_1 GATA1_KO51_BW_2 GATA1_KO56_BW_1 GATA1_KO56_BW_2
               WT_GATA1_BW_1 WT_GATA1_BW_2)
NFYA_BW_VARS=(NFYA_KO51_BW_1 NFYA_KO51_BW_2 NFYA_KO56_BW_1 NFYA_KO56_BW_2
              WT_NFYA_BW_1 WT_NFYA_BW_2)

require_vars "${ATAC_BW_VARS[@]}" "${GATA1_BW_VARS[@]}" "${NFYA_BW_VARS[@]}" || {
    echo "ERROR: one or more bigWig paths are unset; refusing to start." >&2
    exit 1
}

deref() {   # var names -> values, in order
    local v
    for v in "$@"; do printf '%s\n' "${!v}"; done
}
mapfile -t ATAC_BWS  < <(deref "${ATAC_BW_VARS[@]}")
mapfile -t GATA1_BWS < <(deref "${GATA1_BW_VARS[@]}")
mapfile -t NFYA_BWS  < <(deref "${NFYA_BW_VARS[@]}")

# ── Pre-flight: every input must exist BEFORE any binning starts ─────────────
preflight() {
    local f missing=0
    for f in "$@"; do
        if [[ ! -s "${f}" ]]; then
            echo "  MISSING or empty: ${f}" >&2
            missing=$((missing + 1))
        fi
    done
    [[ "${missing}" -eq 0 ]]
}

echo "Pre-flight: checking $(( ${#ATAC_BWS[@]} + ${#GATA1_BWS[@]} + ${#NFYA_BWS[@]} )) bigWigs + blacklist..."
if ! preflight "${ATAC_BWS[@]}" "${GATA1_BWS[@]}" "${NFYA_BWS[@]}" "${HG19_BLACKLIST}"; then
    echo "ERROR: inputs missing (listed above). Refusing to start — a genome-wide" >&2
    echo "       binning job would otherwise fail only after being queued." >&2
    exit 1
fi
echo "  all inputs present"

# ── Tooling ──────────────────────────────────────────────────────────────────
module load deeptools/3.5.6 >/dev/null 2>&1 || true
export PATH="${DEEPTOOLS_BIN}:${PATH}"
if ! command -v multiBigwigSummary &>/dev/null; then
    echo "ERROR: multiBigwigSummary not found at ${DEEPTOOLS_BIN}" >&2
    exit 1
fi
echo "multiBigwigSummary: $(command -v multiBigwigSummary)"

OUT="${STEP_OUT_DIR}"
mkdir -p "${OUT}"

CACHE="${BINS_CACHE_DIR:-${DATA_ROOT:?DATA_ROOT must be set if BINS_CACHE_DIR is not}/genome_bins_cache}"
mkdir -p "${CACHE}"
echo "bins cache: ${CACHE}"

CORES="${LSF_CORES_DEFAULT:-4}"
BIN_SIZES="${BIN_SIZES:-5000}"
echo "bin sizes: ${BIN_SIZES}"

# Any .tmp left behind by a killed job is removed rather than inherited.
declare -a TMP_FILES=()
cleanup() {
    if [[ "${#TMP_FILES[@]}" -gt 0 ]]; then
        rm -f "${TMP_FILES[@]}" 2>/dev/null || true
    fi
}
trap cleanup EXIT

# ── Input manifest (cache-staleness key) ─────────────────────────────────────
make_manifest() {
    local binsize="$1" bl="$2"; shift 2
    echo "binsize=${binsize}"
    echo "blacklist=${bl}:$(stat -c %s "${bl}" 2>/dev/null || echo NA)"
    local f
    for f in "$@"; do
        printf '%s\t%s\n' "${f}" "$(stat -c %s "${f}" 2>/dev/null || echo NA)"
    done
}

# ── Bin signal with persistent cache ─────────────────────────────────────────
bin_signal() {
    local label="$1" binsize="$2"; shift 2
    local bigwigs=("$@")

    local bin_kb=$((binsize / 1000))
    local base="${label}_bins_${bin_kb}kb"
    local cache_tab="${CACHE}/${base}.tab"
    local cache_npz="${CACHE}/${base}.npz"
    local cache_man="${CACHE}/${base}.inputs"
    local tmp_man="${CACHE}/.${base}.inputs.new"

    make_manifest "${binsize}" "${HG19_BLACKLIST}" "${bigwigs[@]}" > "${tmp_man}"

    local reuse=0
    if [[ -s "${cache_tab}" && -f "${cache_man}" ]]; then
        if cmp -s "${cache_man}" "${tmp_man}"; then
            reuse=1
        else
            echo "  CACHE STALE: ${base} inputs changed — recomputing"
        fi
    fi

    if [[ "${reuse}" -eq 1 ]]; then
        echo "  CACHE HIT: ${base} — reusing $(wc -l < "${cache_tab}") rows from ${CACHE}"
        rm -f "${tmp_man}"
    else
        local n_bw="${#bigwigs[@]}"
        local tmp_tab="${cache_tab}.tmp.$$"
        local tmp_npz="${cache_npz}.tmp.$$"
        TMP_FILES+=("${tmp_tab}" "${tmp_npz}" "${tmp_man}")
        rm -f "${tmp_tab}" "${tmp_npz}"

        echo "[$(date '+%H:%M:%S')] ${label} bins ${bin_kb}kb (${n_bw} bigWigs) — computing..."
        multiBigwigSummary bins \
            --bwfiles "${bigwigs[@]}" \
            --outFileName "${tmp_npz}" \
            --outRawCounts "${tmp_tab}" \
            --binSize "${binsize}" \
            --blackListFileName "${HG19_BLACKLIST}" \
            --numberOfProcessors "${CORES}" \
            --verbose

        # multiBigwigSummary can exit 0 having written nothing useful; and the
        # column count is a cheap check that the matrix matches the manifest it
        # is about to be keyed on (3 coordinate cols + one per bigWig).
        if [[ ! -s "${tmp_tab}" ]]; then
            echo "ERROR: ${label} ${bin_kb}kb — multiBigwigSummary exited 0 but wrote no rows" >&2
            exit 1
        fi
        local n_col
        n_col="$(head -1 "${tmp_tab}" | awk -F'\t' '{print NF}')"
        if [[ "${n_col}" -ne $((n_bw + 3)) ]]; then
            echo "ERROR: ${label} ${bin_kb}kb — header has ${n_col} columns, expected $((n_bw + 3))" >&2
            echo "       (3 coordinate columns + ${n_bw} bigWigs)" >&2
            exit 1
        fi

        # Publish atomically: within one filesystem mv is a rename, so the cache
        # never contains a partially written matrix. The manifest moves LAST --
        # if anything below fails, the entry stays stale and is recomputed.
        mv -f "${tmp_tab}" "${cache_tab}"
        [[ -s "${tmp_npz}" ]] && mv -f "${tmp_npz}" "${cache_npz}"
        mv -f "${tmp_man}" "${cache_man}"
        echo "  Cached: ${cache_tab} ($(wc -l < "${cache_tab}") rows, ${n_col} cols)"
    fi

    # Expose in the run dir. NF-YA-inclusive links go to ${OUT}/nfya/ so the
    # run dir matches the rest of the pipeline; the CACHE stays flat because it
    # is a shared cross-pipeline artifact, not a chapter deliverable.
    local link_dir="${OUT}"
    if [[ "${label}" == "nfya" ]]; then
        link_dir="${OUT}/nfya"
        mkdir -p "${link_dir}"
    fi
    ln -sfn "${cache_tab}" "${link_dir}/${base}.tab"
    [[ -f "${cache_npz}" ]] && ln -sfn "${cache_npz}" "${link_dir}/${base}.npz"
    echo "  Linked: ${link_dir}/${base}.tab -> cache"
}

# ── ATAC ──────────────────────────────────────────────────────────────────────
for binsize in ${BIN_SIZES}; do
    bin_signal "atac" "${binsize}" "${ATAC_BWS[@]}"
done

# ── GATA1 ─────────────────────────────────────────────────────────────────────
for binsize in ${BIN_SIZES}; do
    bin_signal "gata1" "${binsize}" "${GATA1_BWS[@]}"
done

# ── NF-YA ─────────────────────────────────────────────────────────────────────
for binsize in ${BIN_SIZES}; do
    bin_signal "nfya" "${binsize}" "${NFYA_BWS[@]}"
done

echo ""
echo "15_bin_signal complete. Cache: ${CACHE}  |  Links: ${OUT}"
