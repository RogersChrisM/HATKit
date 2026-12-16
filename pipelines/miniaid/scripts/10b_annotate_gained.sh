#!/usr/bin/env bash
# =============================================================================
# 10b_annotate_gained.sh — HOMER annotatePeaks.pl on the GAINED ATAC set.
#
# WHY THIS STEP EXISTS
#   Step 05 annotates the four consensus universes (consensus / treated / union
#   / untreated), but the gained set is produced by step 10, which runs AFTER
#   05 — so the gained peaks never get annotated, and there is no source for
#   the distal fraction the 5.5 "~96% distal" sentence cites. This step fills
#   that gap using the SAME annotatePeaks call and the SAME symmetric-TSS
#   convention as step 05, so the gained annotation is directly comparable to
#   the consensus annotations (same tool, same flags, same proximal rule).
#
#   It is intentionally a thin mirror of step 05's annotate_peaks(): the call
#   and the TSS logic are byte-identical, kept here rather than sourced because
#   step 05 runs its work at top level and cannot be sourced for its functions
#   alone. If step 05's annotate_peaks changes, change it here too.
#
# INPUT / OUTPUT
#   argv 1: COOCCUPANCY_DIR   step 10 output (contains atac_gained_peaks.bed)
#   argv 2: OUTDIR            this step's output dir
#   argv 3: GENOME            hg19 (default)
#
#   Outputs in <OUTDIR>/:
#     atac_gained_annotation.tsv   annotated gained peaks + is_proximal column
#     atac_gained_annStats.txt     HOMER's genomic-annotation breakdown
#                                  (the distal/intron/intergenic fractions)
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"
module purge &>/dev/null || true

COOCCUPANCY_DIR="${1:?COOCCUPANCY_DIR (step 10 output) required}"
OUTDIR="${2:?OUTDIR required}"
GENOME="${3:-${HOMER_GENOME:-hg19}}"
CORES="${LSF_CORES_DEFAULT:-4}"
TSS_DIST="${HOMER_TSS_DIST:-1000}"

mkdir -p "${OUTDIR}"
log_info "10b_annotate_gained: output → ${OUTDIR}"
log_info "  genome: ${GENOME}"
log_info "  proximal/distal threshold: |Distance to TSS| <= ${TSS_DIST} bp"

load_dependency "${HOMER_MODULE:-homer/4.9.1}" annotatePeaks.pl || exit 1

GAINED_BED="${COOCCUPANCY_DIR}/atac_gained_peaks.bed"
require_file "${GAINED_BED}" "gained ATAC peaks (step 10)"

# ── annotate_peaks <bed> <outtsv> <label> ── mirror of step 05 ────────────────
annotate_peaks() {
    local bed="$1" outtsv="$2" label="$3"

    # annotatePeaks silently refuses space-delimited BEDs (same guard as 05).
    if grep -qP '^\S+ ' "${bed}" 2>/dev/null; then
        log_error "  ${label}: BED contains space delimiters — annotatePeaks will refuse it"
        return 1
    fi

    local tmp="${outtsv}.tmp.$$"
    local stats="${outtsv%.tsv}_annStats.txt"

    log_info "  annotating ${label} ($(wc -l < "${bed}") peaks)"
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

    # Symmetric +/-TSS_DIST proximal rule (annotatePeaks' own is asymmetric).
    local tmp2="${outtsv}.tmp2.$$"
    TSS_DIST="${TSS_DIST}" python3 - "${tmp}" "${tmp2}" <<'PYEOF'
import os, sys
src, dst = sys.argv[1], sys.argv[2]
thr = int(os.environ["TSS_DIST"])
with open(src) as fh:
    lines = fh.read().rstrip("\n").split("\n")
hdr = lines[0].split("\t")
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

annotate_peaks "${GAINED_BED}" \
               "${OUTDIR}/atac_gained_annotation.tsv" \
               "ATAC gained"

# ── Distal-fraction summary, so 5.5 cites a file, not a hand count ────────────
# annStats gives the genomic-annotation breakdown; the is_proximal column gives
# the symmetric-TSS distal fraction. Emit a one-line summary of the latter.
python3 - "${OUTDIR}/atac_gained_annotation.tsv" "${OUTDIR}/atac_gained_distal_summary.tsv" <<'PYEOF'
import sys, csv
src, dst = sys.argv[1], sys.argv[2]
with open(src) as fh:
    rows = list(csv.reader(fh, delimiter="\t"))
hdr, data = rows[0], rows[1:]
pidx = hdr.index("is_proximal")
n = len(data)
prox = sum(1 for r in data if r[pidx] == "1")
distal = n - prox
with open(dst, "w") as fh:
    fh.write("set\tn_peaks\tn_proximal\tn_distal\tpct_distal\n")
    fh.write(f"atac_gained\t{n}\t{prox}\t{distal}\t{100*distal/n:.1f}\n")
print(f"  distal fraction: {distal}/{n} ({100*distal/n:.1f}%) → atac_gained_distal_summary.tsv")
PYEOF

log_info "10b_annotate_gained: done"
