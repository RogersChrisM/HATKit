#!/usr/bin/env bash
# =============================================================================
# 05_peak_annotation.sh
# HOMER annotatePeaks.pl on the step 04 consensus sets.
#
# ── THE POISONED RESUME (2026-07-16) ────────────────────────────────────────
# The previous version opened its output redirect BEFORE HOMER ran:
#
#     annotatePeaks.pl ... > "${outtsv}"
#
# so a HOMER failure still created the file — empty. The row check caught that
# and returned 1, the step FAILED, and that part worked. But the rerun guard at
# the top of the function was:
#
#     [[ -f "${outtsv}" ]] && { log_info "[skip] ... exists"; return 0; }
#
# existence only. So on `--rerun-dir latest` the 0-byte file was honoured and
# the step reported SUCCESS with an EMPTY atac_consensus_annotation.tsv — which
# is exactly the file steps 17 and 18 read. Reproduced: HOMER fails, step
# FAILS, fix HOMER, resume -> SUCCESS, annotation still 0 bytes.
#
# Every write is now atomic: HOMER writes to <out>.tmp, the row count is
# checked, and only then does it become <out>. A partial file cannot be
# observed as complete because it never has the final name. The rerun guard is
# output_is_complete(), which is size- and row-aware and deletes what it
# rejects.
#
# ── HOMER_TSS_DIST (2026-07-16) ─────────────────────────────────────────────
# The old header claimed "Applies 1kb TSS proximal/distal classification
# (dissertation-wide convention)". It did not: annotatePeaks.pl was called with
# no TSS-distance argument, and HOMER has no such flag — its built-in
# promoter-TSS window is -1000/+100 and ASYMMETRIC. HOMER_TSS_DIST was
# exported, documented, and read by nothing.
#
# The convention is now real and applied in ONE place: this script appends an
# `is_proximal` column thresholded on |Distance to TSS| <= HOMER_TSS_DIST.
# Steps 17/18/19 read that column instead of each re-deriving it.
#
# Args:
#   1: CONSENSUS_DIR   step 04 output
#   2: OUTDIR
#   3: GENOME          (hg19)
#
# Outputs, per assay in <OUTDIR>/<assay>/:
#   <assay>_consensus_annotation.tsv     the CONSENSUS_MODE universe
#   <assay>_untreated_annotation.tsv
#   <assay>_treated_annotation.tsv
#   <assay>_union_annotation.tsv         now actually produced — the old bypass
#                                        never created <assay>_union.bed, so
#                                        this block silently no-opped forever
#   <assay>_*_annStats.txt
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"
module purge &>/dev/null || true

CONSENSUS_DIR="${1:?CONSENSUS_DIR (step 04 output) required}"
OUTDIR="${2:?OUTDIR required}"
GENOME="${3:-${HOMER_GENOME:-hg19}}"
# annotatePeaks.pl takes -cpu. Without it the step reserved LSF_CORES_DEFAULT
# and ran single-threaded through four annotations per assay.
CORES="${LSF_CORES_DEFAULT:-4}"
TSS_DIST="${HOMER_TSS_DIST:-1000}"

mkdir -p "${OUTDIR}"
log_info "05_peak_annotation: output → ${OUTDIR}"
log_info "  genome: ${GENOME}"
log_info "  proximal/distal threshold: |Distance to TSS| <= ${TSS_DIST} bp"

# Verify the script we call. `module load homer` puts annotatePeaks.pl in PATH
# at /hpcf/apps/homer/install/4.9.1/bin — checking for a `homer` binary instead
# would pass on an install whose perl scripts are missing or whose config.txt
# has no hg19.
load_dependency "${HOMER_MODULE:-homer/4.9.1}" annotatePeaks.pl || exit 1

# ── annotate_peaks <bed> <outtsv> <label> ────────────────────────────────────
annotate_peaks() {
    local bed="$1" outtsv="$2" label="$3"

    # Row-aware, not existence-only. This is the guard that used to certify
    # 0-byte files.
    if output_is_complete "${outtsv}" 2; then
        log_info "  [skip] ${label}: $(($(wc -l < "${outtsv}") - 1)) annotated peaks"
        return 0
    fi

    require_nonempty "${bed}" "${label} BED"

    # Space-delimited BEDs are silently refused by annotatePeaks. The WT
    # pipeline lost time to exactly this.
    if grep -qP '^[^\t]+ ' "${bed}" 2>/dev/null; then
        log_error "  ${label}: BED contains space delimiters — annotatePeaks will refuse it"
        return 1
    fi

    local tmp="${outtsv}.tmp.$$"
    local stats="${outtsv%.tsv}_annStats.txt"

    log_info "  annotating ${label} ($(wc -l < "${bed}") peaks)"
    # Write to .tmp. HOMER exits 0 on crashes, so the exit code proves nothing
    # and the row count is the real check; writing to the final name first is
    # what made a failure survivable as "complete".
    annotatePeaks.pl "${bed}" "${GENOME}" -annStats "${stats}" -cpu "${CORES}" > "${tmp}" \
        || log_warn "  annotatePeaks.pl returned non-zero for ${label}"

    local n
    n=$(wc -l < "${tmp}" 2>/dev/null || echo 0)
    if [[ "${n}" -lt 2 ]]; then
        log_error "  ${label}: annotatePeaks produced ${n} lines (need header + >=1 row)"
        log_error "  HOMER exits 0 on failure — the row count is the only signal."
        rm -f "${tmp}"
        return 1
    fi

    # ── Apply the TSS convention, in one place, for the whole pipeline ───────
    # annotatePeaks has no flag for this; its promoter-TSS call is -1000/+100
    # and asymmetric. The symmetric +/-TSS_DIST rule is ours, so it is derived
    # here rather than in each of 17/18/19.
    local tmp2="${outtsv}.tmp2.$$"
    TSS_DIST="${TSS_DIST}" python3 - "${tmp}" "${tmp2}" <<'PYEOF'
import os, sys
src, dst = sys.argv[1], sys.argv[2]
thr = int(os.environ["TSS_DIST"])
with open(src) as fh:
    lines = fh.read().rstrip("\n").split("\n")
hdr = lines[0].split("\t")
# HOMER labels this column "Distance to TSS"; be tolerant of case/spacing.
idx = next((i for i, c in enumerate(hdr)
            if "distance to tss" in c.lower().strip()), None)
if idx is None:
    sys.exit("no 'Distance to TSS' column in annotatePeaks output; "
             f"got {hdr[:10]}")
out = ["\t".join(hdr + ["is_proximal"])]
n_prox = 0
for line in lines[1:]:
    if not line.strip():
        continue
    f = line.split("\t")
    try:
        prox = 1 if abs(float(f[idx])) <= thr else 0
    except (ValueError, IndexError):
        prox = ""
    n_prox += (prox == 1)
    out.append("\t".join(f + [str(prox)]))
with open(dst, "w") as fh:
    fh.write("\n".join(out) + "\n")
print(f"    is_proximal (|dTSS| <= {thr}): {n_prox}/{len(out)-1} peaks",
      file=sys.stderr)
PYEOF

    if [[ ! -s "${tmp2}" ]]; then
        log_error "  ${label}: failed to append is_proximal"
        rm -f "${tmp}" "${tmp2}"
        return 1
    fi

    mv -f "${tmp2}" "${outtsv}"
    rm -f "${tmp}"
    log_info "  ${label}: $(($(wc -l < "${outtsv}") - 1)) annotated peaks → $(basename "${outtsv}")"
}

for assay in atac gata1 nfy; do
    adir="${CONSENSUS_DIR}/${assay}"
    odir="${OUTDIR}/${assay}"
    mkdir -p "${odir}"
    log_info "Assay: ${assay^^}"

    # The CONSENSUS_MODE universe — what steps 06/07/09/15 also use.
    annotate_peaks "${adir}/${assay}_consensus.bed" \
                   "${odir}/${assay}_consensus_annotation.tsv" \
                   "${assay^^} consensus"

    for cond in untreated treated; do
        annotate_peaks "${adir}/${assay}_${cond}_consensus.bed" \
                       "${odir}/${assay}_${cond}_annotation.tsv" \
                       "${assay^^} ${cond}"
    done

    # Union: produced by step 04 now. Under the old symlink bypass this file
    # never existed and the block was guarded by [[ -f ]], so it silently did
    # nothing on every run for the life of the pipeline.
    union_bed="${adir}/${assay}_union.bed"
    if [[ -s "${union_bed}" ]]; then
        annotate_peaks "${union_bed}" \
                       "${odir}/${assay}_union_annotation.tsv" \
                       "${assay^^} union"
    else
        log_warn "  ${assay^^} union BED not found — step 04 should have made it: ${union_bed}"
    fi
done

log_info "05_peak_annotation: done"
