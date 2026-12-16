#!/usr/bin/env bash
# =============================================================================
# 05_subclass_accessibility.sh — per-subclass ATAC accessibility panel (§3.5)
#
# Splits ATAC signal by the 4-class NF-YA-EXCLUSIVE co-occupancy subclasses and
# emits (a) a four-line metaplot and (b) per-subclass signal distributions with
# medians. This is the accessibility read that shows the subclasses are ordered
# by openness (bcl11a_gata1 > gata1_only > bcl11a_only > atac_only, expected
# medians ~46.9 / 34.2 / 15.5 / 8.6 — TARGETS to reproduce, not hardcoded).
#
# Method: ONE computeMatrix reference-point call passing all four subclass BEDs
# as separate --regionsFileName inputs, so deepTools labels them as region
# GROUPS in a single matrix. plotProfile --perGroup then draws the four-line
# metaplot directly; the same matrix is parsed for per-group per-region mean
# signal -> distributions + medians. Using deepTools' native multi-region-group
# matrix avoids any coordinate-join between a precomputed matrix and the BEDs.
#
# Uses the SAME ATAC merged bigWig and matrix geometry as 03_metaplots_heatmaps
# (refpoint center, ±2kb, binSize 10) so this panel is directly comparable to
# the whole-universe metaplot there.
#
# Inputs (from env): RUN_DIR, SAMPLES_TSV, INVOCATION_DIR, DEEPTOOLS_VERSION,
#                    LSF_CORES_DEFAULT
#   ATAC merged bigWig: <bw_dir>/atac_merged.bw  (bw_dir from samples.tsv 'bw')
#   4-class BEDs: ${RUN_DIR}/04_subclasses/{bcl11a_gata1,gata1_only,bcl11a_only,atac_only}.bed
#
# Outputs -> ${RUN_DIR}/05_subclass_accessibility/
#   subclass_atac_matrix.gz            multi-group computeMatrix output
#   subclass_atac_metaplot.png/.svg    four-line metaplot (plotProfile --perGroup)
#   subclass_atac_distributions.png/.svg  per-subclass violin/box of per-region mean
#   subclass_atac_medians.tsv          subclass, n_regions, median, mean, q25, q75
#
# Depends on: 00_merge_bigwigs, 04_cooccupancy_intersections (the 4-class BEDs)
# NON-LOAD-BEARING (figure/QC output; nothing downstream consumes it).
#
# Creation Date: 2026-08-03
# =============================================================================

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPTS_DIR}/utils.sh"
command -v module &>/dev/null && module purge
load_dependency "${DEEPTOOLS_VERSION:-deeptools/3.5.4}"

OUT_DIR="${RUN_DIR}/05_subclass_accessibility"
mkdir -p "$OUT_DIR"

SUBCLASS_DIR="${RUN_DIR}/04_subclasses"
# Order = expected openness (most to least). plotProfile/label order follows this.
# Accessibility-descending order (matches the distribution figure + prose):
# anchor > BCL11A-only > GATA1-only > ATAC-only.
SUBCLASSES=(bcl11a_gata1 bcl11a_only gata1_only atac_only)
SUBCLASS_LABELS=("BCL11A+GATA1" "BCL11A only" "GATA1 only" "ATAC only")

# ---------------------------------------------------------------------------
# Resolve the ATAC merged bigWig (same convention as 03_metaplots_heatmaps).
# ---------------------------------------------------------------------------
header=$(head -n1 "$SAMPLES_TSV")
assay_col=$(echo "$header" | tr '\t' '\n' | grep -n '^assay$' | cut -d: -f1 || true)
bw_col=$(echo "$header"    | tr '\t' '\n' | grep -n '^bw$'    | cut -d: -f1 || true)
if [[ -z "$assay_col" || -z "$bw_col" ]]; then
    log_error "05_subclass_accessibility: could not locate 'assay'/'bw' columns in samples.tsv"
    exit 1
fi

ATAC_MERGED_BW=""
while IFS=$'\t' read -r -a fields; do
    assay="${fields[$((assay_col - 1))]}"
    bw="${fields[$((bw_col - 1))]}"
    if [[ "$assay" == "ATAC" ]]; then
        [[ "$bw" != /* ]] && bw="${INVOCATION_DIR}/${bw}"
        ATAC_MERGED_BW="$(dirname "$bw")/atac_merged.bw"
        break
    fi
done < <(tail -n +2 "$SAMPLES_TSV")

if [[ -z "$ATAC_MERGED_BW" || ! -f "$ATAC_MERGED_BW" ]]; then
    log_error "05_subclass_accessibility: ATAC merged bigWig not found: ${ATAC_MERGED_BW}"
    log_error "  Run step 00 (--merge-bigwigs) first."
    exit 1
fi
log_info "ATAC merged bigWig: ${ATAC_MERGED_BW}"

# ---------------------------------------------------------------------------
# Verify the 4-class BEDs exist (item-1 primary output). Guard against being
# pointed at the 8-class set (which would silently produce the wrong panel).
# ---------------------------------------------------------------------------
REGION_ARGS=()
LABEL_ARGS=()
for i in "${!SUBCLASSES[@]}"; do
    sc="${SUBCLASSES[$i]}"
    bed="${SUBCLASS_DIR}/${sc}.bed"
    if [[ ! -s "$bed" ]]; then
        log_error "05_subclass_accessibility: 4-class BED missing/empty: ${bed}"
        log_error "  This step consumes the 4-class NF-YA-exclusive PRIMARY set from step 04."
        exit 1
    fi
    REGION_ARGS+=("$bed")
    LABEL_ARGS+=("${SUBCLASS_LABELS[$i]}")
done
# If nfya-aware BEDs are present at top level, step 04 didn't collapse — abort.
if classify_subclass_dir "$SUBCLASS_DIR" 2>/dev/null | grep -q nfya_inclusive; then
    log_error "05_subclass_accessibility: ${SUBCLASS_DIR} classifies as NF-YA-INCLUSIVE (8-class)."
    log_error "  Expected the 4-class NF-YA-exclusive primary set. Did step 04 collapse run?"
    exit 1
fi

REF_POINT_WINDOW=2000
BINSIZE=10
MATRIX="${OUT_DIR}/subclass_atac_matrix.gz"

# ---------------------------------------------------------------------------
# One multi-region-group computeMatrix: all four subclass BEDs, ATAC signal.
# ---------------------------------------------------------------------------
log_info "computeMatrix (reference-point) over 4 subclass BEDs..."
if ! computeMatrix reference-point \
    --referencePoint center \
    --scoreFileName "$ATAC_MERGED_BW" \
    --regionsFileName "${REGION_ARGS[@]}" \
    --beforeRegionStartLength "$REF_POINT_WINDOW" \
    --afterRegionStartLength  "$REF_POINT_WINDOW" \
    --binSize "$BINSIZE" \
    --samplesLabel "ATAC" \
    --skipZeros \
    -p "${LSF_CORES_DEFAULT:-4}" \
    -o "$MATRIX"; then
    log_error "05_subclass_accessibility: computeMatrix failed"
    rm -f "$MATRIX"
    exit 1
fi

# ---------------------------------------------------------------------------
# Four-line metaplot (plotProfile groups the four region sets).
# ---------------------------------------------------------------------------
# SHARED Y-AXIS across all four panels. This is the same assay (ATAC) shown over
# four region sets, so the panels MUST be on a common y-scale or the visual
# ranking is meaningless: without --yMax each --perGroup panel autoscales to its
# own data, which lets GATA1-only/ATAC-only appear as tall as the co-bound panel
# even though their windowed-mean medians are a third of it. (Contrast the 3.4
# anchor metaplot, where ATAC/BCL11A/GATA1 are DIFFERENT assays and correctly
# keep independent axes.) yMax is set with headroom above the tallest panel
# (co-bound center ~80); yMin pinned at 0 so bar heights are directly comparable.
METAPLOT_YMAX="${METAPLOT_YMAX:-90}"
log_info "plotProfile (four-line metaplot, shared y-axis 0..${METAPLOT_YMAX})..."
plotProfile \
    --matrixFile "$MATRIX" \
    -o "${OUT_DIR}/subclass_atac_metaplot.png" \
    --perGroup \
    --yMin 0 --yMax "$METAPLOT_YMAX" \
    --plotTitle "ATAC accessibility by co-occupancy subclass (WT HUDEP2)" \
    --regionsLabel "${LABEL_ARGS[@]}" \
    --refPointLabel center \
    || { log_error "plotProfile (png) failed"; exit 1; }
plotProfile \
    --matrixFile "$MATRIX" \
    -o "${OUT_DIR}/subclass_atac_metaplot.svg" \
    --perGroup \
    --yMin 0 --yMax "$METAPLOT_YMAX" \
    --regionsLabel "${LABEL_ARGS[@]}" \
    --refPointLabel center \
    || { log_error "plotProfile (svg) failed"; exit 1; }

# ---------------------------------------------------------------------------
# Per-subclass distributions + medians, parsed from the matrix.
# deepTools matrix gz: line 1 is a '@{...}' JSON header carrying group_boundaries
# and group_labels; data rows are 6 BED-ish cols (chrom start end name score
# strand) then the per-bin score columns. Per-region mean = mean of the score
# columns (cols 7..end), NaN-skipping. group_boundaries partition the rows.
# ---------------------------------------------------------------------------
log_info "Parsing matrix for per-subclass distributions..."
python3 - "$MATRIX" "$OUT_DIR" "$BINSIZE" "${LABEL_ARGS[@]}" << 'PYEOF'
import sys, gzip, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

matrix_path, out_dir = sys.argv[1], sys.argv[2]
BINSIZE_BP = int(sys.argv[3])
# argv[4:] = readable labels in the SAME ORDER as the BEDs were passed to
# computeMatrix. deepTools 3.5.4 computeMatrix has no --regionsLabel, so the
# matrix group_labels are the BED basenames (bcl11a_gata1, ...); we remap them
# to the readable labels by position. Falls back to the raw group_labels if the
# count doesn't match (defensive: never silently mislabel).
READABLE_LABELS = sys.argv[4:] if len(sys.argv) > 4 else []

with gzip.open(matrix_path, "rt") as fh:
    header_line = fh.readline()
    assert header_line.startswith("@"), "not a deepTools matrix (no @ header)"
    meta = json.loads(header_line[1:])
    # group_boundaries: row indices delimiting each region group (len = n_groups+1)
    bounds = meta["group_boundaries"]
    labels = meta["group_labels"]
    # Remap filename-derived group_labels to readable labels by position, iff the
    # counts match; otherwise keep the raw labels (never silently mislabel).
    if READABLE_LABELS and len(READABLE_LABELS) == len(labels):
        print("[05] remapping group_labels %s -> %s" % (labels, READABLE_LABELS))
        labels = READABLE_LABELS
    elif READABLE_LABELS:
        print("[05] WARN: %d readable labels but %d matrix groups; keeping raw labels"
              % (len(READABLE_LABELS), len(labels)))
    # read the data rows (no header); first 6 cols are BED-ish, rest are scores
    df = pd.read_csv(fh, sep="\t", header=None)

score = df.iloc[:, 6:].apply(pd.to_numeric, errors="coerce")
# Per-region signal is the mean over a CENTER +/-250 bp window, NOT the full
# +/-2 kb matrix. The locked 3.5 prose (medians 46.9/34.2/15.5/8.6) is defined
# as "mean ATAC signal in a 500 bp window"; averaging the full +/-2 kb dilutes
# every value with ~4 kb of background flank and deflates the medians. The
# matrix is +/-{win} bp at {bs} bp/bin, so the center bin is at index
# n_bins//2 and +/-250 bp is +/-(250//bs) bins around it.
n_score_cols = score.shape[1]
bs = BINSIZE_BP
# Exact window definition (deterministic, so figure and prose match to the
# decimal): center bin = n_score_cols//2, take (250//bs) bins on EACH side,
# i.e. a symmetric 500 bp window = (2 * 250//bs) bins. At bs=10 over a +/-2 kb
# matrix (400 cols) this is cols 175:225 = 50 bins = exactly 500 bp, and yields
# anchor median 46.8 (NOT 46.9 -- the 0.1 came from a 51-bin off-by-one in the
# earlier hand calc; the artifact value 46.8 is canonical, cite it in 3.5).
center = n_score_cols // 2
half = 250 // bs                       # bins per side for +/-250 bp
lo_c = max(0, center - half)
hi_c = min(n_score_cols, center + half)
center_win = score.iloc[:, lo_c:hi_c]
per_region_mean = center_win.mean(axis=1, skipna=True).to_numpy()
print("[05] distribution metric: center +/-250 bp = matrix cols %d:%d of %d "
      "(%d bins, %d bp, bin %d bp)"
      % (lo_c, hi_c, n_score_cols, hi_c - lo_c, (hi_c - lo_c) * bs, bs))

# Partition per-region means by group boundaries into each subclass.
rows = []
dist_data = []
dist_labels = []
for gi, label in enumerate(labels):
    lo, hi = bounds[gi], bounds[gi + 1]
    vals = per_region_mean[lo:hi]
    vals = vals[~np.isnan(vals)]
    if vals.size == 0:
        continue
    rows.append({
        "subclass": label,
        "n_regions": int(vals.size),
        "median": float(np.median(vals)),
        "mean": float(np.mean(vals)),
        "q25": float(np.percentile(vals, 25)),
        "q75": float(np.percentile(vals, 75)),
    })
    dist_data.append(vals)
    dist_labels.append(label)

med = pd.DataFrame(rows)
med.to_csv(f"{out_dir}/subclass_atac_medians.tsv", sep="\t", index=False)
print("per-subclass ATAC signal medians:")
for r in rows:
    print(f"  {r['subclass']:16s} n={r['n_regions']:6d}  median={r['median']:.2f}  "
          f"mean={r['mean']:.2f}  IQR=[{r['q25']:.2f},{r['q75']:.2f}]")

# Distribution figure: violin with median overlaid.
# Okabe-Ito class palette (must match the Ch3 palette in 13_plotting.py:
# co-occupied reddish-purple, BCL11A-only blue, GATA1-only vermillion, ATAC grey)
colors = {"BCL11A+GATA1": "#CC79A7", "GATA1 only": "#D55E00",
          "BCL11A only": "#0072B2", "ATAC only": "#999999"}
fig, ax = plt.subplots(figsize=(6, 4))
parts = ax.violinplot(dist_data, showmedians=True, showextrema=False)
for i, pc in enumerate(parts["bodies"]):
    pc.set_facecolor(colors.get(dist_labels[i], "#888888"))
    pc.set_alpha(0.8)
if "cmedians" in parts:
    parts["cmedians"].set_color("black")
ax.set_xticks(range(1, len(dist_labels) + 1))
ax.set_xticklabels(dist_labels, rotation=25, ha="right", fontsize=9)
ax.set_ylabel("Per-region mean ATAC signal (±2kb)", fontsize=10)
ax.set_title("ATAC accessibility distribution by subclass\nWT HUDEP2", fontsize=11)
ax.spines[["top", "right"]].set_visible(False)
# annotate medians
for i, r in enumerate(rows):
    ax.text(i + 1, r["median"], f"{r['median']:.1f}",
            ha="center", va="bottom", fontsize=8, fontweight="bold")
plt.tight_layout()
for ext in ("png", "svg"):
    fig.savefig(f"{out_dir}/subclass_atac_distributions.{ext}", dpi=150, bbox_inches="tight")
plt.close(fig)
print("wrote distributions + medians TSV")
PYEOF

log_info "05_subclass_accessibility: complete. Outputs in: ${OUT_DIR}"
