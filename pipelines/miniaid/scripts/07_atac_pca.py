#!/usr/bin/env python3
"""
07_atac_pca.py
ATAC-seq PCA from multiBigwigSummary signal matrix.
Generates three versions:
  atac_pca_full.pdf       — all 6 samples (miniAID untreated/treated + WT)
  atac_pca_miniaid.pdf    — miniAID only (4 samples, no WT)
  atac_pca_wt_ref.pdf     — miniAID samples full-size + WT as small reference markers

Fix (2026-06-08): Added miniAID-only and WT-reference versions.
Fix (2026-06-21): Capture '#'-prefixed header line correctly (was being skipped,
                  causing float values to be read as sample names and all conditions
                  to fall through to 'unknown'). Strip redundant WT_WT_ -> WT_ prefix.
"""

import argparse
import os
import sys
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


# Okabe-Ito colorblind-safe condition palette. Markers (below) already vary by
# shape, so colour + shape give redundant encoding that survives greyscale/CVD.
CONDITION_COLORS = {
    "untreated": "#0072B2",   # blue
    "treated":   "#D55E00",   # vermillion
    "WT":        "#000000",   # black (reference)
    "KO":        "#CC79A7",   # reddish purple
    "unknown":   "#999999",   # grey
}
CONDITION_MARKERS = {
    "untreated": "o",
    "treated":   "s",
    "WT":        "^",
    "KO":        "D",
    "unknown":   "x",
}


def parse_args():
    p = argparse.ArgumentParser(description="ATAC-seq PCA")
    p.add_argument("--signal-matrix", required=True,
                   help="deepTools multiBigwigSummary tab output")
    p.add_argument("--samples-tsv",   required=True)
    p.add_argument("--outdir",        required=True)
    return p.parse_args()


def parse_condition(col: str) -> str:
    cl = col.lower()
    for cond in ("untreated", "treated", "wt", "ko"):
        if cond in cl:
            return {"wt": "WT", "ko": "KO"}.get(cond, cond)
    return "unknown"


def clean_sample_name(name: str) -> str:
    """Strip redundant leading 'WT_' prefix from WT sample names (e.g. WT_WT_r1 → WT_r1)."""
    import re
    return re.sub(r'^(WT_){2,}', 'WT_', name)


def load_signal_matrix(path: str) -> pd.DataFrame:
    """Load deepTools multiBigwigSummary tab output.
    The header row begins with '#' — capture it rather than skipping it.
    Strips quote/hash from column names, cleans redundant WT_ prefixes,
    drops chr/start/end coordinate columns (iloc[:,3:]).
    """
    rows, header = [], None
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                if header is None:
                    # The real header IS the first '#' line
                    header = [c.lstrip("#").strip().strip("'") for c in parts]
                continue  # skip all '#' lines (including the header once captured)
            if header is None:
                # Fallback: file has no '#' header line
                header = [c.strip().strip("'") for c in parts]
                continue
            rows.append(parts)
    if not rows:
        sys.exit(f"ERROR: no data rows in {path}")
    df = pd.DataFrame(rows, columns=header)
    # Skip coordinate columns and clean sample names
    sig = df.iloc[:, 3:].apply(pd.to_numeric, errors="coerce")
    sig = sig.dropna(axis=0, how="any")
    sig.columns = [clean_sample_name(c) for c in sig.columns]
    print(f"  Signal matrix: {sig.shape[0]} bins × {sig.shape[1]} samples")
    print(f"  Samples: {list(sig.columns)}")
    return sig


def run_pca(mat: pd.DataFrame) -> tuple:
    """Returns (pca_obj, coords_array, sample_names)."""
    sample_names = list(mat.columns)
    X = mat.T.values
    X_scaled = StandardScaler().fit_transform(X)
    n_comp = min(X_scaled.shape[0], X_scaled.shape[1], 10)
    pca = PCA(n_components=n_comp)
    coords = pca.fit_transform(X_scaled)
    return pca, coords, sample_names


def build_pca_df(pca, coords, sample_names):
    return pd.DataFrame({
        "sample":    sample_names,
        "condition": [parse_condition(s) for s in sample_names],
        "PC1":       coords[:, 0],
        "PC2":       coords[:, 1] if coords.shape[1] > 1 else [0] * len(sample_names),
    })


def _legend_handles(conditions):
    return [
        mlines.Line2D([0], [0], marker=CONDITION_MARKERS.get(c, "o"),
                      color="w", markerfacecolor=CONDITION_COLORS.get(c, "#888"),
                      markersize=8, label=c)
        for c in sorted(conditions)
    ]


def plot_pca(pca_df, var_pct, outpath, title, wt_ref=False):
    """
    wt_ref=True: plot WT samples as small hollow markers to serve as reference,
    miniAID samples as normal full markers.
    """
    fig, ax = plt.subplots(figsize=(5, 4))

    for cond, grp in pca_df.groupby("condition"):
        color  = CONDITION_COLORS.get(cond, "#888888")
        marker = CONDITION_MARKERS.get(cond, "o")
        is_wt  = (cond == "WT")

        if wt_ref and is_wt:
            # Small hollow markers for WT reference
            ax.scatter(grp["PC1"], grp["PC2"],
                       facecolors="none", edgecolors=color,
                       marker=marker, s=50, linewidths=1.2,
                       zorder=2, label=f"{cond} (ref)", alpha=0.7)
        else:
            ax.scatter(grp["PC1"], grp["PC2"],
                       c=color, marker=marker, s=80, zorder=3, label=cond)

        for _, row in grp.iterrows():
            ax.annotate(row["sample"],
                        (row["PC1"], row["PC2"]),
                        textcoords="offset points", xytext=(6, 4),
                        fontsize=6, color="#333333")

    ax.set_xlabel(f"PC1 ({var_pct[0]:.1f}% variance)", fontsize=10)
    ax.set_ylabel(f"PC2 ({var_pct[1]:.1f}% variance)" if len(var_pct) > 1 else "PC2",
                  fontsize=10)
    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.axhline(0, color="#dddddd", lw=0.5, zorder=0)
    ax.axvline(0, color="#dddddd", lw=0.5, zorder=0)

    # Symmetric axes: equal range on both axes, centred on origin
    pc_all  = np.concatenate([pca_df["PC1"].values, pca_df["PC2"].values])
    max_abs = np.max(np.abs(pc_all))
    pad     = max_abs * 0.15
    lim     = max_abs + pad
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)

    handles = _legend_handles(pca_df["condition"].unique())
    ax.legend(handles=handles, title="Condition", title_fontsize=8,
              fontsize=8, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)

    plt.tight_layout()
    plt.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outpath}")


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    print("Loading signal matrix...")
    mat = load_signal_matrix(args.signal_matrix)

    # ── Version 1: Full 6-sample PCA ─────────────────────────────────────
    pca_full, coords_full, names_full = run_pca(mat)
    pca_df_full = build_pca_df(pca_full, coords_full, names_full)
    var_full = pca_full.explained_variance_ratio_ * 100

    plot_pca(pca_df_full, var_full,
             os.path.join(args.outdir, "atac_pca.pdf"),
             "ATAC PCA — miniAID vs WT")

    # Save coords (used by step 22 QC summary)
    pca_df_full.to_csv(
        os.path.join(args.outdir, "atac_pca_coords.tsv"), sep="\t", index=False)

    # ── Version 2: miniAID-only PCA ───────────────────────────────────────
    miniaid_cols = [c for c in mat.columns
                    if parse_condition(c) in ("untreated", "treated")]
    if len(miniaid_cols) >= 2:
        mat_mini = mat[miniaid_cols]
        pca_mini, coords_mini, names_mini = run_pca(mat_mini)
        pca_df_mini = build_pca_df(pca_mini, coords_mini, names_mini)
        var_mini = pca_mini.explained_variance_ratio_ * 100
        plot_pca(pca_df_mini, var_mini,
                 os.path.join(args.outdir, "atac_pca_miniaid_only.pdf"),
                 "ATAC PCA — miniAID (untreated vs treated)")
    else:
        print("  WARNING: fewer than 2 miniAID sample columns found; "
              "skipping miniAID-only PCA")

    # ── Version 3: WT as reference markers ────────────────────────────────
    # Re-use full PCA coordinates but render WT as hollow reference markers
    plot_pca(pca_df_full, var_full,
             os.path.join(args.outdir, "atac_pca_wt_ref.pdf"),
             "ATAC PCA — miniAID vs WT (WT as reference)",
             wt_ref=True)

    print("07_atac_pca: done")


if __name__ == "__main__":
    main()
