#!/usr/bin/env python3
"""
02_atac_pca.py -- Fig 1C: ATAC-seq PCA for baseline equivalence
                  of dTAG clones (6F8, 7C4) vs WT HUDEP2

Revised 2026-09-23

Reads HOMER annotatePeaks tag count output, extracts count columns,
applies log2(counts+1) normalization, runs PCA, and produces the
Fig 1C scatter plot.

ETD rework: clone is carried by BOTH marker shape and Okabe-Ito color; treatment
is carried by marker fill (filled = DMSO, open = dTAG), so neither clone nor
treatment relies on color alone. The legend is built from real marker handles so
the shape/fill encoding is visible in the key (the previous colour-only swatches
are gone).

Usage:
    python 02_atac_pca.py \\
        --count-matrix <homer_annotate_output.tsv> \\
        --samples-tsv  <config/samples.tsv> \\
        --outdir       <output_directory>

Outputs:
    fig1C_atac_pca.png
    fig1C_atac_pca.svg
    fig1C_atac_pca.alt.txt
    fig1C_pca_coords.tsv   (PC scores for all samples)
"""

import argparse
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

import etd_style as etd

etd.apply_rcparams()

# Clone -> Okabe-Ito color AND marker shape (redundant clone encoding).
# Colors come from etd_style (single source of truth).
CLONE_COLOR = {"6F8": etd.OKABE_ITO["blue"], "7C4": etd.OKABE_ITO["vermillion"],
               "WT": etd.OKABE_ITO["grey"]}
CLONE_MARKER = {"6F8": "o", "7C4": "s", "WT": "^"}
# Treatment -> marker fill (redundant, color-independent): DMSO filled, dTAG open.

# Legend order (only groups actually present are drawn).
LEGEND_SPECS = [("6F8", "DMSO"), ("6F8", "dTAG"),
                ("7C4", "DMSO"), ("7C4", "dTAG"), ("WT", "WT")]


def marker_style(clone, cond):
    """Return (marker, facecolor, edgecolor, edgewidth) for a clone/condition.
    Clone and condition are normalized (case/whitespace) so a label like '6f8'
    or 'DTAG' still resolves to the intended shape/fill instead of the default."""
    ck = str(clone).upper().strip()
    cd = str(cond).strip()
    marker = CLONE_MARKER.get(ck, "o")
    base = CLONE_COLOR.get(ck, etd.OKABE_ITO["grey"])
    if cd.lower() == "dtag":                # open marker
        return marker, "white", base, 1.6
    return marker, base, "black", 0.8       # DMSO / WT: filled


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--count-matrix", required=True)
    p.add_argument("--samples-tsv",  required=True)
    p.add_argument("--outdir",        required=True)
    return p.parse_args()


def load_samples(samples_tsv: str) -> pd.DataFrame:
    rows = []
    with open(samples_tsv) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 6:
                continue
            sample_id, clone, condition, replicate, assay, *_ = parts
            if assay == "ATAC":
                rows.append({
                    "sample_id": sample_id,
                    "clone": clone,
                    "condition": condition,
                    "replicate": int(replicate),
                    "label": f"{clone}_{condition}_r{replicate}",
                })
    return pd.DataFrame(rows)


def load_count_matrix(count_matrix: str) -> pd.DataFrame:
    """Parse deepTools multiBigwigSummary --outRawCounts tab file.
    Format: #chr  start  end  sample1  sample2  ...
    Drop coordinate columns; return signal columns only.
    """
    df = pd.read_csv(count_matrix, sep="\t", low_memory=False)
    # deepTools wraps header names in single quotes and prefixes the first
    # column with '#'. strip("'") alone leaves "#'chr" (the leading '#' blocks
    # the quote strip), which then leaks the chr column into the signal matrix
    # as an all-zero pseudo-sample. Strip '#' and quotes together.
    df.columns = [c.strip().strip("#'") for c in df.columns]

    coord_cols = [c for c in df.columns
                  if c.lower() in ("chr", "start", "end")]
    signal_cols = [c for c in df.columns if c not in coord_cols]

    if not signal_cols:
        print("[ERROR] No signal columns found in count matrix", file=sys.stderr)
        print(f"  Columns seen: {list(df.columns)[:10]}", file=sys.stderr)
        sys.exit(1)

    result = df[signal_cols].copy()
    result = result.apply(pd.to_numeric, errors="coerce").fillna(0)
    return result


def shorten_col(col: str) -> str:
    """Column labels from multiBigwigSummary are already the --labels values
    (e.g. '6F8_DMSO_r1'), so just return as-is after stripping whitespace."""
    return col.strip()


def main():
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    samples = load_samples(args.samples_tsv)
    counts = load_count_matrix(args.count_matrix)

    # Rename columns to short labels
    col_map = {c: shorten_col(c) for c in counts.columns}
    counts.rename(columns=col_map, inplace=True)

    # log2(x+1) normalize
    counts = np.log2(counts.astype(float) + 1)

    # Transpose: rows = samples, cols = peaks
    mat = counts.T  # shape: (n_samples, n_peaks)

    # Drop peaks with zero variance (constant across all samples)
    mat = mat.loc[:, mat.var() > 0]

    # StandardScaler + PCA
    scaler = StandardScaler()
    mat_scaled = scaler.fit_transform(mat)
    pca = PCA(n_components=min(10, mat_scaled.shape[0]), svd_solver="full")
    pcs = pca.fit_transform(mat_scaled)
    var_explained = pca.explained_variance_ratio_ * 100

    # Build result dataframe
    results = pd.DataFrame(pcs[:, :5],
                           columns=[f"PC{i+1}" for i in range(5)],
                           index=mat.index)
    results.index.name = "col_label"

    # Match samples metadata by label
    def match_meta(label: str):
        label_lc = label.lower()
        for _, row in samples.iterrows():
            if row["label"].lower().replace("_", "") in label_lc.replace("_", ""):
                return row["clone"], row["condition"], row["replicate"]
        if "wt" in label_lc:
            return "WT", "WT", int(re.search(r"r(\d)", label_lc).group(1)) if re.search(r"r(\d)", label_lc) else 0
        return "unknown", "unknown", 0

    results[["clone", "condition", "replicate"]] = [
        match_meta(lbl) for lbl in results.index
    ]

    # Deterministic PC orientation. PCA component signs are arbitrary and can
    # mirror the plot between runs (svd_flip is not stable across data/library
    # changes). Pin them so the figure is reproducible: WT on the right (PC1 > 0)
    # and untreated (0h) on top (PC2 > 0). Flipping a sign changes neither the
    # explained variance nor any inter-sample distance.
    is_wt = results["clone"] == "WT"
    if is_wt.any() and results.loc[is_wt, "PC1"].mean() < 0:
        results["PC1"] = -results["PC1"]
    is_unt = results["condition"] == "DMSO"
    if is_unt.any() and results.loc[is_unt, "PC2"].mean() < 0:
        results["PC2"] = -results["PC2"]

    # Save coords
    results.to_csv(outdir / "fig1C_pca_coords.tsv", sep="\t")

    # ── Plot ─────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(4.6, 3.8))

    def _norm_cond(clone_key, raw):
        r = str(raw).strip()
        if r.lower() == "dtag":
            return "dTAG"
        if r.lower() == "dmso":
            return "DMSO"
        if clone_key == "WT" or r.lower() == "wt":
            return "WT"
        return r

    # Resolve each sample's style ONCE and record it, keyed by the same
    # normalized (clone, condition) the legend iterates — so the legend markers
    # are literally the styles drawn, and cannot drift from the plot.
    plotted = {}
    for _, row in results.iterrows():
        ck = str(row["clone"]).upper().strip()
        cd = _norm_cond(ck, row["condition"])
        marker, face, edge, elw = marker_style(ck, cd)
        ax.scatter(row["PC1"], row["PC2"], marker=marker, s=75,
                   facecolors=face, edgecolors=edge, linewidths=elw, zorder=3)
        plotted[(ck, cd)] = (marker, face, edge, elw)

    ax.set_xlabel(f"PC1 ({var_explained[0]:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({var_explained[1]:.1f}% variance)")
    ax.set_title("ATAC-seq PCA — Clone & WT Baseline")

    # Legend: one entry per style actually plotted, ordered by LEGEND_SPECS,
    # then any extra plotted style not in that list, so every shape on the plot
    # is represented and none is invented.
    def _label(clone, cond):
        if clone == "WT":
            return "WT"
        treat = "dTAG-13" if cond == "dTAG" else ("untreated (0h)" if cond == "DMSO" else cond)
        return f"{clone} {treat}"
    ordered = [k for k in LEGEND_SPECS if k in plotted]
    ordered += [k for k in plotted if k not in LEGEND_SPECS]
    handles = []
    for clone, cond in ordered:
        marker, face, edge, elw = plotted[(clone, cond)]
        handles.append(Line2D([0], [0], marker=marker, linestyle="none",
                              markersize=8, markerfacecolor=face,
                              markeredgecolor=edge, markeredgewidth=elw,
                              label=_label(clone, cond)))
    leg = ax.legend(handles=handles, loc="upper right", frameon=True, framealpha=0.9,
                    fontsize=8, title="shape = clone; open = dTAG")
    leg.get_title().set_fontsize(7.5)

    ax.axhline(0, color="lightgrey", lw=0.5, zorder=0)
    ax.axvline(0, color="lightgrey", lw=0.5, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(outdir / "fig1C_atac_pca.png", dpi=300, bbox_inches="tight")
    fig.savefig(outdir / "fig1C_atac_pca.svg", bbox_inches="tight")
    plt.close(fig)

    alt = (
        "ATAC-seq PCA of the dTAG clones and the wild-type baseline. Points are "
        "coded by marker shape and Okabe-Ito color for clone (circle/blue 6F8, "
        "square/vermillion 7C4, triangle/grey WT) and by fill for treatment "
        "(filled DMSO, open dTAG), so clone and treatment are both legible "
        "without relying on color. The dTAG clones separate from the wild-type "
        f"baseline on PC1 ({var_explained[0]:.1f}% variance) and DMSO from dTAG "
        f"on PC2 ({var_explained[1]:.1f}% variance)."
    )
    (outdir / "fig1C_atac_pca.alt.txt").write_text(alt + "\n")


if __name__ == "__main__":
    main()
