#!/usr/bin/env python3
"""
08_rna_pca.py
RNA-seq PCA from pre-computed TPM or VST count matrix.
Outputs PCA plot for Fig 1 QC panel.

Accepts tab-separated or comma-separated files (auto-detected).
Genes as rows, samples as columns.

Color/marker conventions match step 07 ATAC PCA for visual consistency.

Fix (2026-06-08): Filter non-sample metadata columns (pval, qval, logFC,
num_aggregated_transcripts, treatment_mean, control_mean) before PCA.
Sample columns are identified as those containing a condition keyword
(treated, untreated, WT, KO) — not statistical or summary columns.
"""

import argparse
import os
import re
import sys
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


# Okabe-Ito colorblind-safe condition palette, matching step 07 ATAC PCA.
# Markers vary by shape (below) for redundant encoding.
CONDITION_COLORS = {
    "untreated": "#0072B2",   # blue
    "treated":   "#D55E00",   # vermillion
    "WT":        "#000000",   # black (reference)
    "KO":        "#CC79A7",   # reddish purple
}
CONDITION_MARKERS = {
    "untreated": "o",
    "treated":   "s",
    "WT":        "^",
    "KO":        "D",
}

# Column names that are metadata/statistics, never sample signal
_META_PATTERNS = re.compile(
    r"^(pval|qval|p[\-_]value|q[\-_]value|fdr|padj|adj[\._]p|"
    r"logfc|log2fc|log[\-_]?fold|fold[\-_]change|"
    r"num_aggregated|treatment_mean|control_mean|"
    r"base_?mean|lfcse|stat|gene_?name|gene_?id|entrez|"
    r"mean|sd|var|cv)$",
    re.IGNORECASE
)


def parse_args():
    p = argparse.ArgumentParser(description="RNA-seq PCA")
    p.add_argument("--vst-matrix",  required=True,
                   help="Count/TPM/VST matrix (genes x samples, TSV or CSV)")
    p.add_argument("--samples-tsv", required=True)
    p.add_argument("--outdir",      required=True)
    p.add_argument("--top-genes",   type=int, default=2000,
                   help="Number of top-variance genes to use for PCA")
    return p.parse_args()


def parse_condition(col: str) -> str:
    """Infer condition label from column name."""
    cl = col.lower()
    for cond in ("untreated", "treated", "wt", "ko"):
        if cond in cl:
            return {"wt": "WT", "ko": "KO"}.get(cond, cond)
    return "unknown"


def is_sample_column(col: str) -> bool:
    """
    Return True if a column looks like a biological sample rather than
    a metadata / statistics column.

    Strategy:
    1. Reject columns matching known metadata patterns.
    2. Accept columns containing a condition keyword (treated/untreated/WT/KO).
    3. Reject anything else (includes logFC, pval, means, etc.).
    """
    if _META_PATTERNS.match(col.strip()):
        return False
    cl = col.lower()
    for keyword in ("treated", "untreated", "_wt", "wt_", "_ko", "ko_",
                    "sample", "rep", "_r1", "_r2", "_r3"):
        if keyword in cl:
            return True
    return False


def load_matrix(path: str) -> pd.DataFrame:
    """
    Auto-detect separator and load expression matrix.
    Strips leading # from column names.
    Returns matrix with only biological sample columns retained.
    """
    with open(path) as fh:
        first_line = fh.readline()
    sep = "\t" if "\t" in first_line else ","

    df = pd.read_csv(path, sep=sep, index_col=0)
    df.columns = [c.lstrip("#").strip() for c in df.columns]

    print(f"  Raw matrix: {df.shape[0]} genes × {df.shape[1]} columns")

    # Filter to sample columns only
    sample_cols = [c for c in df.columns if is_sample_column(c)]
    dropped = [c for c in df.columns if c not in sample_cols]
    if dropped:
        print(f"  Dropped non-sample columns: {dropped}")

    if not sample_cols:
        # Fallback: keep all numeric columns and warn
        print("  WARNING: no sample columns identified by keyword matching; "
              "keeping all numeric columns", file=sys.stderr)
        df = df.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all")
    else:
        df = df[sample_cols]

    print(f"  Sample matrix: {df.shape[0]} genes × {df.shape[1]} samples")
    return df


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    print("Loading RNA matrix...")
    mat = load_matrix(args.vst_matrix)

    if mat.shape[1] == 0:
        sys.exit("ERROR: No sample columns found in matrix.")

    mat = mat.apply(pd.to_numeric, errors="coerce")
    mat = mat.dropna(axis=1, how="all")

    # Clip negative values (can occur in RSEM/Salmon TPM due to normalisation)
    mat = mat.clip(lower=0)
    mat = np.log2(mat + 1)
    mat = mat.replace([np.inf, -np.inf], np.nan)
    mat = mat.dropna(axis=0, how="any")

    if mat.shape[0] < 2:
        sys.exit(f"ERROR: Only {mat.shape[0]} genes remaining after filtering.")

    # Select top-variance genes
    n_genes = min(args.top_genes, mat.shape[0])
    variances = mat.var(axis=1)
    top_genes = variances.nlargest(n_genes).index
    mat = mat.loc[top_genes]
    print(f"  Using top {n_genes} variable genes for PCA")

    # PCA (samples as rows)
    X = mat.T.values
    X_scaled = StandardScaler().fit_transform(X)
    n_components = min(X_scaled.shape[0], X_scaled.shape[1], 10)
    pca = PCA(n_components=n_components)
    coords = pca.fit_transform(X_scaled)

    sample_names = list(mat.columns)
    conditions   = [parse_condition(s) for s in sample_names]

    pca_df = pd.DataFrame({
        "sample":    sample_names,
        "condition": conditions,
        "PC1":       coords[:, 0],
        "PC2":       coords[:, 1] if coords.shape[1] > 1 else [0] * len(sample_names),
    })

    # ── Plot ──────────────────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(5, 4))
    for cond, grp in pca_df.groupby("condition"):
        color  = CONDITION_COLORS.get(cond, "#888888")
        marker = CONDITION_MARKERS.get(cond, "o")
        ax.scatter(grp["PC1"], grp["PC2"],
                   c=color, marker=marker, s=80, zorder=3, label=cond)
        for _, row in grp.iterrows():
            ax.annotate(row["sample"],
                        (row["PC1"], row["PC2"]),
                        textcoords="offset points", xytext=(6, 4),
                        fontsize=6, color="#333333")

    # Square off axis limits so PC1 and PC2 show the same data range
    pc_all = np.concatenate([pca_df["PC1"].values, pca_df["PC2"].values])
    max_abs = np.max(np.abs(pc_all))
    pad = max_abs * 0.15          # 15 % breathing room
    lim = max_abs + pad
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)

    var_pct = pca.explained_variance_ratio_ * 100
    ax.set_xlabel(f"PC1 ({var_pct[0]:.1f}% variance)", fontsize=10)
    ax.set_ylabel(f"PC2 ({var_pct[1]:.1f}% variance)" if len(var_pct) > 1 else "PC2",
                  fontsize=10)
    ax.set_title("RNA-seq PCA — miniAID", fontsize=11, fontweight="bold")
    ax.axhline(0, color="#dddddd", lw=0.5, zorder=0)
    ax.axvline(0, color="#dddddd", lw=0.5, zorder=0)

    # Legend
    from matplotlib.lines import Line2D
    handles = [
        Line2D([0], [0], marker=CONDITION_MARKERS.get(c, "o"),
               color="w", markerfacecolor=CONDITION_COLORS.get(c, "#888"),
               markersize=8, label=c)
        for c in sorted(pca_df["condition"].unique())
    ]
    ax.legend(handles=handles, title="Condition", title_fontsize=8,
              fontsize=8, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)

    plt.tight_layout()
    out_pdf = os.path.join(args.outdir, "rna_pca.pdf")
    plt.savefig(out_pdf, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out_pdf}")

    # Save coords
    out_tsv = os.path.join(args.outdir, "rna_pca_coords.tsv")
    pca_df.to_csv(out_tsv, sep="\t", index=False)
    print(f"  Saved: {out_tsv}")
    print("08_rna_pca: done")


if __name__ == "__main__":
    main()
