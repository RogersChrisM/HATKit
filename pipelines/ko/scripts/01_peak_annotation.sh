#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — shared utils from <repo>/lib
# =============================================================================
# 01_peak_annotation.sh
# HOMER annotatePeaks.pl on all KO consensus peaks (ATAC, GATA1, NF-YA)
# for KO51 and KO56.
#
# Checkpoint: skips any label whose _annotated.tsv already exists.
# =============================================================================

set -euo pipefail

source "${HATKIT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}/lib/shell_utils.sh"

load_dependency "homer" || { echo "ERROR: homer not available" >&2; exit 1; }

OUT="${STEP_OUT_DIR}"
mkdir -p "${OUT}"

GENOME="${HOMER_GENOME:-hg19}"

# ── Checkpoint helper ─────────────────────────────────────────────────────────
checkpoint() {
    local label="$1" expected="$2"
    if [[ -f "${expected}" ]]; then
        echo "  CHECKPOINT: ${label} already complete — skipping"
        return 0  # skip
    fi
    return 1  # run
}

# ── Annotate function ─────────────────────────────────────────────────────────
annotate_peaks() {
    local label="$1"
    local bed="$2"
    local out_tsv="${OUT}/${label}_annotated.tsv"

    checkpoint "${label}" "${out_tsv}" && return 0

    echo "[$(date '+%H:%M:%S')] Annotating ${label} ($(wc -l < "${bed}") peaks)..."

    annotatePeaks.pl \
        "${bed}" \
        "${GENOME}" \
        -annStats "${OUT}/${label}_annot_stats.txt" \
        > "${out_tsv}"

    echo "  Written: ${out_tsv}"

    python3 - << PYEOF
import pandas as pd

df = pd.read_csv("${out_tsv}", sep="\t", low_memory=False)

annot_col = None
# HOMER's per-peak annotation column is named exactly "Annotation". Match it
# exactly and SKIP the first column (PeakID), whose header embeds the full
# command and can spuriously contain the substring "annotation" via the output
# path (e.g. ".../01_peak_annotation/..."). Fall back to positional col 7.
for col in df.columns[1:]:
    if str(col).strip().lower() == "annotation":
        annot_col = col
        break
if annot_col is None:
    for col in df.columns[1:]:
        if "annotation" in str(col).lower():
            annot_col = col
            break
if annot_col is None:
    annot_col = df.columns[7] if len(df.columns) > 7 else df.columns[-1]

def broad_cat(a):
    if pd.isna(a): return "Distal"
    a = str(a).lower()
    if "promoter" in a or "tss" in a: return "Promoter"
    if any(x in a for x in ["exon","intron","utr","coding"]): return "Intragenic"
    return "Distal"

df["broad_category"] = df[annot_col].apply(broad_cat)
summary = df["broad_category"].value_counts().reset_index()
summary.columns = ["category", "count"]
summary["pct"] = (summary["count"] / summary["count"].sum() * 100).round(2)
summary["label"] = "${label}"
summary.to_csv("${OUT}/${label}_annot_summary.tsv", sep="\t", index=False)
print(f"  Summary ({df.shape[0]} peaks):")
for _, row in summary.iterrows():
    print(f"    {row['category']:<12} {row['count']:>6}  ({row['pct']:.1f}%)")
PYEOF
}

# ── Run all combinations ──────────────────────────────────────────────────────
annotate_peaks "atac_ko51"  "${ATAC_KO51_CONSENSUS}"
annotate_peaks "atac_ko56"  "${ATAC_KO56_CONSENSUS}"
annotate_peaks "gata1_ko51" "${GATA1_KO51_CONSENSUS}"
annotate_peaks "gata1_ko56" "${GATA1_KO56_CONSENSUS}"
annotate_peaks "nfya_ko51"  "${NFYA_KO51_CONSENSUS}"
annotate_peaks "nfya_ko56"  "${NFYA_KO56_CONSENSUS}"

echo ""
echo "01_peak_annotation complete. Outputs in ${OUT}"
