#!/usr/bin/env bash
# 14_sample_qc.sh — sample-level QC: replicate correlation, PCA, fingerprint
#
# Establishes that the WT data are high quality and that replicates are
# reproducible — the foundation the rest of the thesis rests on. Three standard
# deepTools QC views computed over ALL assays and replicates:
#   1. multiBigwigSummary over genome-wide bins -> sample x sample matrix
#   2. plotCorrelation (Spearman + Pearson heatmaps) + plotPCA
#   3. plotFingerprint over the BAMs (ChIP/ATAC enrichment quality + JSD)
#
# Per-REPLICATE (not merged) bigWigs are used so replicate structure is visible.
#
# Inputs (from env): RUN_DIR, SAMPLES_TSV, INVOCATION_DIR, HG19_BLACKLIST,
#                    LSF_CORES_DEFAULT
#   Optional: QC_BIN_SIZE (genome bin size for correlation/PCA; default 10000)
# Outputs -> ${RUN_DIR}/14_sample_qc/
#   multibw_genome_<bin>.npz
#   sample_correlation_spearman.png/.svg  (+ _spearman.tsv matrix)
#   sample_correlation_pearson.png/.svg   (+ _pearson.tsv matrix)
#   sample_pca.png/.svg                    (+ sample_pca.tsv)
#   fingerprint.png  (+ fingerprint_metrics.tsv)
#
# Depends on: (none — independent QC; intended to run first)
# First version: 2026-06-25

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTS_DIR}/utils.sh"
# Guard so a workstation without environment-modules doesn't abort under set -e.
command -v module &>/dev/null && module purge
load_dependency "${DEEPTOOLS_VERSION:-deeptools/3.5.4}"

OUT_DIR="${RUN_DIR}/14_sample_qc"
mkdir -p "$OUT_DIR"

# Genome-bin size for correlation/PCA (10kb is standard for genome-wide QC).
QC_BIN_SIZE="${QC_BIN_SIZE:-10000}"

# ---------------------------------------------------------------------------
# Parse samples.tsv: collect per-replicate bigWigs, BAMs, and labels
# ---------------------------------------------------------------------------
header=$(head -n1 "$SAMPLES_TSV")
# `|| true` so a missing column reports cleanly instead of aborting via set -e.
assay_col=$(echo "$header" | tr '\t' '\n' | grep -n '^assay$'     | cut -d: -f1 || true)
rep_col=$(echo "$header"   | tr '\t' '\n' | grep -n '^replicate$' | cut -d: -f1 || true)
bw_col=$(echo "$header"    | tr '\t' '\n' | grep -n '^bw$'        | cut -d: -f1 || true)
bam_col=$(echo "$header"   | tr '\t' '\n' | grep -n '^bam$'       | cut -d: -f1 || true)

if [[ -z "$assay_col" || -z "$rep_col" || -z "$bw_col" || -z "$bam_col" ]]; then
    log_error "14_sample_qc: could not locate required columns (assay, replicate, bw, bam) in samples.tsv"
    log_error "  Header: ${header}"
    exit 1
fi

BW_FILES=();  BW_LABELS=()
BAM_FILES=(); BAM_LABELS=()

# Per-assay groupings (item 9): PCA + fingerprint are ALSO produced per assay,
# and NF-YA is routed to a supplement/ subdir rather than pooled into the main
# QC. Keys are assay labels; values are space-separated file lists.
declare -A ASSAY_BW=()
declare -A ASSAY_BW_LABELS=()
declare -A ASSAY_BAM=()
declare -A ASSAY_BAM_LABELS=()
ASSAYS_SEEN=()

# NF-YA in the MAIN pooled QC: NF-YA is excluded thesis-wide from results and
# figures, so for consistency it is DROPPED from the main PCA/fingerprint by
# default — a committee that has internalized "NF-YA is out of scope" would stop
# on seeing NFY_rep1/rep2 in a QC panel. Set QC_KEEP_NFYA=1 to re-include it (it
# is then captioned as sequencing-QC-only, not analyzed). NF-YA always remains in
# the per-assay supplement regardless.
QC_KEEP_NFYA="${QC_KEEP_NFYA:-0}"
QC_DROP_NFYA=$(( QC_KEEP_NFYA == 1 ? 0 : 1 ))
NFYA_IN_MAIN=0

while IFS=$'\t' read -r -a fields; do
    assay="${fields[$((assay_col - 1))]}"
    rep="${fields[$((rep_col - 1))]}"
    bw="${fields[$((bw_col - 1))]}"
    bam="${fields[$((bam_col - 1))]}"
    [[ "$bw"  != /* ]] && bw="${INVOCATION_DIR}/${bw}"
    [[ "$bam" != /* ]] && bam="${INVOCATION_DIR}/${bam}"
    label="${assay}_rep${rep}"

    # is this an NF-YA sample? (case-insensitive match on assay)
    is_nfya=0
    shopt -s nocasematch
    if [[ "$assay" == *nfy* || "$assay" == *nf-ya* ]]; then is_nfya=1; fi
    shopt -u nocasematch

    # track assay order once
    if [[ -z "${ASSAY_BW[$assay]:-}${ASSAY_BAM[$assay]:-}" ]]; then
        ASSAYS_SEEN+=("$assay")
    fi

    # Per-assay grouping ALWAYS captures NF-YA (supplement uses it).
    if [[ -f "$bw" ]]; then
        ASSAY_BW["$assay"]+="${bw} "
        ASSAY_BW_LABELS["$assay"]+="${label} "
    fi
    if [[ -f "$bam" ]]; then
        ASSAY_BAM["$assay"]+="${bam} "
        ASSAY_BAM_LABELS["$assay"]+="${label} "
    fi

    # Main pooled plot: skip NF-YA if QC_DROP_NFYA=1; otherwise include + note.
    if [[ "$is_nfya" -eq 1 && "$QC_DROP_NFYA" -eq 1 ]]; then
        log_info "Excluding NF-YA from main pooled QC (QC_DROP_NFYA=1): ${label}"
        continue
    fi
    if [[ "$is_nfya" -eq 1 ]]; then NFYA_IN_MAIN=1; fi

    if [[ -f "$bw" ]]; then
        BW_FILES+=("$bw"); BW_LABELS+=("$label")
    else
        log_warn "bigWig missing, excluding from correlation/PCA: ${label} (${bw})"
    fi
    if [[ -f "$bam" ]]; then
        BAM_FILES+=("$bam"); BAM_LABELS+=("$label")
    else
        log_warn "BAM missing, excluding from fingerprint: ${label} (${bam})"
    fi
done < <(tail -n +2 "$SAMPLES_TSV")

if [[ ${#BW_FILES[@]} -lt 2 ]]; then
    log_error "14_sample_qc: need >=2 bigWigs for correlation/PCA; found ${#BW_FILES[@]}"
    exit 1
fi

# Optional blacklist exclusion (applied to both summary and fingerprint)
BL_ARGS=()
if [[ -n "${HG19_BLACKLIST:-}" && -f "${HG19_BLACKLIST}" ]]; then
    BL_ARGS=(--blackListFileName "${HG19_BLACKLIST}")
fi

# ---------------------------------------------------------------------------
# 1. multiBigwigSummary over genome-wide bins (essential — fail fast if it dies)
# ---------------------------------------------------------------------------
npz="${OUT_DIR}/multibw_genome_${QC_BIN_SIZE}.npz"
log_info "multiBigwigSummary bins (${QC_BIN_SIZE}bp) over ${#BW_FILES[@]} bigWigs"
if ! multiBigwigSummary bins \
    --binSize "$QC_BIN_SIZE" \
    -b "${BW_FILES[@]}" \
    --labels "${BW_LABELS[@]}" \
    ${BL_ARGS[@]+"${BL_ARGS[@]}"} \
    -o "$npz" \
    -p "${LSF_CORES_DEFAULT:-4}"; then
    log_error "14_sample_qc: multiBigwigSummary failed — cannot compute correlation/PCA"
    exit 1
fi

QC_FAIL=0

# ---------------------------------------------------------------------------
# 2. Correlation heatmaps (Spearman is the headline; Pearson as a check)
# ---------------------------------------------------------------------------
for method in spearman pearson; do
    log_info "plotCorrelation (${method})"
    if plotCorrelation \
        --corData     "$npz" \
        --corMethod   "$method" \
        --whatToPlot  heatmap \
        --skipZeros \
        --plotNumbers \
        --colorMap    RdYlBu_r \
        --plotTitle   "WT sample correlation (${method})" \
        --outFileCorMatrix "${OUT_DIR}/sample_correlation_${method}.tsv" \
        -o "${OUT_DIR}/sample_correlation_${method}.png"; then
        plotCorrelation --corData "$npz" --corMethod "$method" --whatToPlot heatmap \
            --skipZeros --colorMap RdYlBu_r \
            -o "${OUT_DIR}/sample_correlation_${method}.svg" || true
    else
        log_error "plotCorrelation (${method}) failed"; QC_FAIL=1
    fi
done

# ---------------------------------------------------------------------------
# NF-YA note for titles (only when NF-YA is in the main pooled plot)
if [[ "$NFYA_IN_MAIN" -eq 1 ]]; then
    NFYA_NOTE=" (NF-YA shown for dataset QC only; excluded from analysis)"
else
    NFYA_NOTE=""
fi

# 3. PCA
# ---------------------------------------------------------------------------
# plotPCA is used ONLY to (a) emit the coordinate table the grouped replot needs
# and (b) keep a raw diagnostic PNG. Its own rendering can't be controlled
# (fixed rainbow colours, fixed marker draw order that buries small points like
# ATAC_rep1), so it is written as sample_pca_raw.png — NOT the figure to
# assemble from. The canonical, ETD-compliant PCA is sample_pca.png, produced by
# the grouped replot below (Okabe-Ito, replicate-paired, small points on top).
log_info "plotPCA (raw diagnostic + coordinate table)"
if plotPCA \
    --corData "$npz" \
    --plotTitle "WT sample PCA (raw deepTools; see sample_pca.png)${NFYA_NOTE}" \
    --outFileNameData "${OUT_DIR}/sample_pca.tsv" \
    -o "${OUT_DIR}/sample_pca_raw.png"; then
    plotPCA --corData "$npz" -o "${OUT_DIR}/sample_pca_raw.svg" || true
else
    log_error "plotPCA failed"; QC_FAIL=1
fi

# Custom PCA replot: one COLOUR per assay, one MARKER per replicate, so the two
# replicates of an assay read as a pair rather than two unrelated points.
# plotPCA itself gives every sample a distinct colour with no grouping control,
# so we re-render from its coordinate table (sample_pca.tsv). deepTools writes
# components as rows and samples as columns; we detect the sample columns by
# matching the known BW_LABELS, so orientation/þheader quirks don't break it.
log_info "PCA replot (grouped by assay colour, replicate marker)"
PCA_TSV="${OUT_DIR}/sample_pca.tsv"
if [[ -f "$PCA_TSV" ]]; then
    # pass the ordered sample labels so the replot maps columns -> assay/rep
    PCA_LABELS="${BW_LABELS[*]}"
    PCA_LABELS="$PCA_LABELS" python3 - "$PCA_TSV" "${OUT_DIR}" "$NFYA_NOTE" << 'PYEOF' || log_warn "PCA replot skipped (non-fatal)"
import sys, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as path_effects
_LBL_FX = [path_effects.withStroke(linewidth=2.0, foreground="white")]

pca_tsv, out_dir, nfya_note = sys.argv[1], sys.argv[2], sys.argv[3]
labels = os.environ.get("PCA_LABELS", "").split()
if not labels:
    print("[14] PCA replot: no labels passed; skipping"); sys.exit(0)

# Read the deepTools PCA table. Robust to the two common layouts:
#   (A) rows = components, cols = samples  (header: 'Component' then sample names)
#   (B) rows = samples,    cols = components
# We locate PC1/PC2 per sample by matching sample labels wherever they appear.
rows = []
with open(pca_tsv) as fh:
    for line in fh:
        line = line.rstrip("\n")
        if not line:
            continue
        rows.append(line.split("\t"))

# strip surrounding quotes deepTools sometimes adds
def clean(x): return x.strip().strip("'").strip('"')
rows = [[clean(c) for c in r] for r in rows]

coords = {}   # label -> (pc1, pc2)

# Layout A: first row is header with sample names in columns 1..N; subsequent
# rows begin with a component index (1,2,...) then per-sample values.
header = rows[0]
sample_cols = {}
for j, name in enumerate(header):
    if name in labels:
        sample_cols[name] = j
if sample_cols:
    # find the rows for component 1 and 2 (first column is the component id)
    comp_rows = {}
    for r in rows[1:]:
        cid = r[0].strip()
        if cid in ("1", "2", "PC1", "PC2", "1.0", "2.0"):
            key = "1" if cid in ("1", "PC1", "1.0") else "2"
            comp_rows[key] = r
    if "1" in comp_rows and "2" in comp_rows:
        for name, j in sample_cols.items():
            try:
                coords[name] = (float(comp_rows["1"][j]), float(comp_rows["2"][j]))
            except (IndexError, ValueError):
                pass

# Layout B fallback: rows begin with a sample label, then PC values in cols 1,2.
if not coords:
    for r in rows:
        if r and r[0] in labels and len(r) >= 3:
            try:
                coords[r[0]] = (float(r[1]), float(r[2]))
            except ValueError:
                pass

if not coords:
    print("[14] PCA replot: could not parse coordinates; leaving plotPCA output as-is")
    sys.exit(0)

# assay = label up to '_rep'; replicate = the rep token
def split_label(lbl):
    if "_rep" in lbl:
        assay, rep = lbl.rsplit("_rep", 1)
        return assay, rep
    return lbl, "1"

assays = []
for lbl in labels:
    a, _ = split_label(lbl)
    if a not in assays:
        assays.append(a)

# stable colour per assay, marker per replicate
# Assay colours: map to the Ch3 class palette where the assay corresponds to a
# class (BCL11A -> blue, GATA1 -> vermillion, ATAC -> grey), so the PCA is
# consistent with fig1/fig3 and colourblind-safe. Anything else falls back to
# remaining Okabe-Ito hues.
CH3_ASSAY = {"BCL11A": "#0072B2", "GATA1": "#D55E00", "ATAC": "#009E73"}
# (ATAC given green here, not grey, so it stays visible against white; grey is
#  reserved for null/background elsewhere and would be low-contrast as a marker.)
fallback = ["#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000"]
assay_color = {}
fb = 0
for a in assays:
    key = a.upper()
    matched = next((v for k, v in CH3_ASSAY.items() if key.startswith(k)), None)
    if matched is None:
        matched = fallback[fb % len(fallback)]; fb += 1
    assay_color[a] = matched
rep_marker = {"1": "o", "2": "^", "3": "s"}   # rep1 circle, rep2 triangle, ...

fig, ax = plt.subplots(figsize=(5.2, 4.6))

# Draw order matters: when two points share nearly the same PC coordinates (e.g.
# tight replicate pairs), a later-drawn opaque marker fully hides the earlier one
# and a sample appears "missing". Fix three ways: (1) draw points on top that are
# most likely to be occluded — put ATAC last so it renders above the others, and
# in general reverse the assay order so the first-listed assay ends up on top;
# (2) give each successive point a higher zorder; (3) slight transparency + white
# rim so an underlying marker still shows through. Marker size is also reduced a
# touch so a covered point peeks out.
def _draw_priority(lbl):
    a, _ = split_label(lbl)
    # higher priority (drawn later -> on top) for ATAC and any small/clustered set
    return 1 if a.upper().startswith("ATAC") else 0

draw_labels = [l for l in labels if l in coords]
# Surface any sample that has no parsed coordinates — that is a genuinely missing
# point (not merely occluded), which the draw-order fix below cannot recover.
missing = [l for l in labels if l not in coords]
if missing:
    print("[14] PCA replot WARNING: no coordinates for %s — these will not plot. "
          "Check they are in the multiBigwigSummary matrix (sample_pca.tsv)." % missing)
# stable within-assay order, but ATAC-first assays pushed to the END (drawn last)
draw_labels.sort(key=_draw_priority)

z = 3
for lbl in draw_labels:
    a, rep = split_label(lbl)
    x, y = coords[lbl]
    ax.scatter(x, y, c=assay_color[a], marker=rep_marker.get(rep, "o"),
               s=70, edgecolors="white", linewidths=1.0, alpha=0.9, zorder=z)
    ann = ax.annotate(lbl, (x, y), fontsize=7, xytext=(4, 4),
                      textcoords="offset points", color="#333333", zorder=z + 1)
    ann.set_path_effects(_LBL_FX)
    z += 2   # each later point sits above the previous, so none is fully buried

# legends: one for assay colour, one for replicate marker
from matplotlib.lines import Line2D
assay_handles = [Line2D([0], [0], marker="o", linestyle="", markersize=8,
                        markerfacecolor=assay_color[a], markeredgecolor="white",
                        label=a) for a in assays]
rep_handles = [Line2D([0], [0], marker=m, linestyle="", markersize=8,
                      markerfacecolor="#888888", markeredgecolor="white",
                      label=f"rep{r}") for r, m in rep_marker.items() if r in ("1", "2")]
leg1 = ax.legend(handles=assay_handles, title="assay",
                 loc="upper left", bbox_to_anchor=(1.02, 1.0),
                 fontsize=8, title_fontsize=8, frameon=True)
ax.add_artist(leg1)
ax.legend(handles=rep_handles, title="replicate",
          loc="upper left", bbox_to_anchor=(1.02, 0.62),
          fontsize=8, title_fontsize=8, frameon=True)

ax.set_xlabel("PC1", fontsize=10)
ax.set_ylabel("PC2", fontsize=10)
ax.set_title("WT sample PCA — grouped by assay" + nfya_note, fontsize=10)
ax.spines[["top", "right"]].set_visible(False)
# a little margin so edge points/labels aren't clipped when samples cluster
ax.margins(0.12)
plt.tight_layout()
for ext in ("png", "svg"):
    # canonical PCA figure (the one to assemble from)
    fig.savefig(os.path.join(out_dir, f"sample_pca.{ext}"), dpi=150, bbox_inches="tight")
    # also keep the _grouped name for backward compatibility with any references
    fig.savefig(os.path.join(out_dir, f"sample_pca_grouped.{ext}"), dpi=150, bbox_inches="tight")
print("[14] PCA replot: wrote sample_pca.png/.svg (canonical) + sample_pca_grouped.png/.svg (%d points)" % len(coords))
PYEOF
else
    log_warn "sample_pca.tsv not found — skipping grouped PCA replot"
fi

# ---------------------------------------------------------------------------
# 4. Fingerprint — ChIP/ATAC enrichment quality (requires indexed BAMs)
# ---------------------------------------------------------------------------
if [[ ${#BAM_FILES[@]} -ge 1 ]]; then
    log_info "plotFingerprint over ${#BAM_FILES[@]} BAMs"
    if ! plotFingerprint \
        -b "${BAM_FILES[@]}" \
        --labels "${BAM_LABELS[@]}" \
        ${BL_ARGS[@]+"${BL_ARGS[@]}"} \
        --plotTitle "WT fingerprint${NFYA_NOTE}" \
        --outQualityMetrics "${OUT_DIR}/fingerprint_metrics.tsv" \
        -p "${LSF_CORES_DEFAULT:-4}" \
        -o "${OUT_DIR}/fingerprint.png"; then
        log_error "plotFingerprint failed (are BAMs indexed? .bai required)"; QC_FAIL=1
    fi
else
    log_warn "No BAMs available — skipping fingerprint"
fi

# ---------------------------------------------------------------------------
# 5. Per-assay PCA + fingerprint (item 9). Replicate structure is clearest
#    WITHIN an assay; the pooled views above mix assays. NF-YA is routed to a
#    supplement/ subdir (dataset QC only — it is housed/quarantined for the
#    NF-YA analyses, so it should not sit in the main QC panel alongside the
#    core assays). The main §3.2 ATAC replicate concordance is already emitted
#    by the Spearman correlation above.
# ---------------------------------------------------------------------------
NFY_ASSAY_LABEL="${NFY_ASSAY_LABEL:-NFY}"     # samples.tsv label for NF-YA
PERASSAY_DIR="${OUT_DIR}/per_assay"
SUPP_DIR="${OUT_DIR}/supplement"
mkdir -p "$PERASSAY_DIR" "$SUPP_DIR"

for assay in "${ASSAYS_SEEN[@]}"; do
    # destination: NF-YA -> supplement/, everything else -> per_assay/
    if [[ "$assay" == "$NFY_ASSAY_LABEL" ]]; then
        dest="$SUPP_DIR"; tag="supplement"
    else
        dest="$PERASSAY_DIR"; tag="per-assay"
    fi
    a_lower=$(echo "$assay" | tr '[:upper:]' '[:lower:]')

    # --- per-assay PCA (needs >=2 replicate bigWigs for this assay) ---
    read -r -a a_bw <<< "${ASSAY_BW[$assay]:-}"
    read -r -a a_bwl <<< "${ASSAY_BW_LABELS[$assay]:-}"
    if [[ ${#a_bw[@]} -ge 2 ]]; then
        a_npz="${dest}/${a_lower}_multibw_${QC_BIN_SIZE}.npz"
        if multiBigwigSummary bins --binSize "$QC_BIN_SIZE" \
                -b "${a_bw[@]}" --labels "${a_bwl[@]}" \
                ${BL_ARGS[@]+"${BL_ARGS[@]}"} \
                -o "$a_npz" -p "${LSF_CORES_DEFAULT:-4}"; then
            if plotPCA --corData "$a_npz" \
                    --plotTitle "${assay} replicate PCA (${tag})" \
                    --outFileNameData "${dest}/${a_lower}_pca.tsv" \
                    -o "${dest}/${a_lower}_pca.png"; then
                plotPCA --corData "$a_npz" -o "${dest}/${a_lower}_pca.svg" || true
            else
                log_error "per-assay plotPCA failed for ${assay}"; QC_FAIL=1
            fi
            # per-assay correlation too (replicate concordance within the assay)
            plotCorrelation --corData "$a_npz" --corMethod spearman \
                --whatToPlot heatmap --skipZeros --plotNumbers --colorMap RdYlBu_r \
                --plotTitle "${assay} replicate correlation (${tag})" \
                --outFileCorMatrix "${dest}/${a_lower}_correlation_spearman.tsv" \
                -o "${dest}/${a_lower}_correlation_spearman.png" || true
        else
            log_warn "per-assay multiBigwigSummary failed for ${assay} — skipping its PCA"
        fi
    else
        log_warn "Assay ${assay}: <2 replicate bigWigs (${#a_bw[@]}) — skipping per-assay PCA"
    fi

    # --- per-assay fingerprint ---
    read -r -a a_bam <<< "${ASSAY_BAM[$assay]:-}"
    read -r -a a_baml <<< "${ASSAY_BAM_LABELS[$assay]:-}"
    if [[ ${#a_bam[@]} -ge 1 ]]; then
        if ! plotFingerprint -b "${a_bam[@]}" --labels "${a_baml[@]}" \
                ${BL_ARGS[@]+"${BL_ARGS[@]}"} \
                --plotTitle "${assay} fingerprint (${tag})" \
                --outQualityMetrics "${dest}/${a_lower}_fingerprint_metrics.tsv" \
                -p "${LSF_CORES_DEFAULT:-4}" \
                -o "${dest}/${a_lower}_fingerprint.png"; then
            log_warn "per-assay plotFingerprint failed for ${assay} (BAMs indexed?)"
        fi
    fi
done
log_info "Per-assay QC: core assays -> ${PERASSAY_DIR}, NF-YA -> ${SUPP_DIR}"

[[ $QC_FAIL -ne 0 ]] && { log_error "14_sample_qc: one or more QC plots failed"; exit 1; }
log_info "14_sample_qc: complete. Outputs in: ${OUT_DIR}"
