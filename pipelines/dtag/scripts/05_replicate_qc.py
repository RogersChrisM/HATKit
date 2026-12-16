#!/usr/bin/env python3
"""
05_replicate_qc.py — Replicate correlation heatmaps from multiBigwigSummary
                     signal matrices (step 04 output). Supplemental S1.

Produces per-assay Pearson and Spearman correlation heatmaps. Samples are
grouped by clone and condition in the heatmap ordering.

Usage:
    python 05_replicate_qc.py \\
        --signal-dir <04_signal_at_peaks/> \\
        --samples-tsv <config/samples.tsv> \\
        --outdir      <output_directory>

Outputs:
    atac_pearson_heatmap.png/svg
    atac_spearman_heatmap.png/svg
    bcl11a_pearson_heatmap.png/svg
    bcl11a_spearman_heatmap.png/svg
    nfya_pearson_heatmap.png/svg
    nfya_spearman_heatmap.png/svg
    replicate_qc_summary.tsv   (all pairwise r values)
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

matplotlib.rcParams.update({
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7,
    "figure.dpi": 300, "savefig.dpi": 300,
    "font.family": "sans-serif",
})

# Sample ordering for heatmap: group by clone, then condition, then replicate
SAMPLE_ORDER_KEY = {
    "6F8_DMSO": 0, "6F8_dTAG": 1,
    "7C4_DMSO": 2, "7C4_dTAG": 3,
}


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--signal-dir",  required=True)
    p.add_argument("--samples-tsv", required=True)
    p.add_argument("--outdir",      required=True)
    return p.parse_args()


def load_matrix(tab_path: str) -> pd.DataFrame:
    """Load multiBigwigSummary --outRawCounts tab file.

    Do NOT pass comment="#": the deepTools header line starts with
    "#'chr'\\t'start'\\t..." so comment="#" would drop the header entirely and
    promote the first data row to column names, corrupting the correlations.
    Instead read normally and strip the '#'/quotes off the header names.
    """
    df = pd.read_csv(tab_path, sep="\t")
    df.columns = [c.strip().strip("#'") for c in df.columns]
    # Drop coordinate columns (chr, start, end)
    coord_cols = [c for c in df.columns if c.lower() in ("chr", "start", "end")]
    df = df.drop(columns=coord_cols, errors="ignore")
    df = df.select_dtypes(include=[np.number])
    df = df.dropna(how="all")
    return df


def sort_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Sort columns by clone > condition > replicate."""
    def sort_key(col):
        col_up = col.upper()
        for k, v in SAMPLE_ORDER_KEY.items():
            if k.replace("_", "").upper() in col_up.replace("_", "").upper():
                return (v, col)
        return (99, col)
    sorted_cols = sorted(df.columns, key=sort_key)
    return df[sorted_cols]


def correlation_heatmap(ax, df: pd.DataFrame, method: str, title: str,
                        cmap="RdYlBu_r"):
    """Draw a correlation heatmap on ax."""
    if method == "pearson":
        corr = df.corr(method="pearson")
    else:
        corr = df.corr(method="spearman")

    n = len(corr)
    im = ax.imshow(corr.values, cmap=cmap, vmin=0.7, vmax=1.0, aspect="auto")

    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(corr.columns, rotation=45, ha="right", fontsize=6)
    ax.set_yticklabels(corr.index, fontsize=6)

    # Annotate cells
    for i in range(n):
        for j in range(n):
            val = corr.values[i, j]
            color = "white" if val < 0.85 else "black"
            ax.text(j, i, f"{val:.2f}", ha="center", va="center",
                    fontsize=5, color=color)

    plt.colorbar(im, ax=ax, fraction=0.03, pad=0.02,
                 label=f"{method.capitalize()} r")
    ax.set_title(f"{title}\n({method.capitalize()} correlation)", fontsize=8)
    return corr


def main():
    args = parse_args()
    signal_dir = Path(args.signal_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    assays = {
        "ATAC":   signal_dir / "atac_signal_matrix.tab",
        "BCL11A": signal_dir / "bcl11a_signal_matrix.tab",
        "NFY":    signal_dir / "nfya_signal_matrix.tab",
    }

    all_corr_rows = []

    for assay, tab_path in assays.items():
        if not tab_path.exists():
            print(f"[WARN] Signal matrix not found, skipping: {tab_path}",
                  file=sys.stderr)
            continue

        df = load_matrix(str(tab_path))
        df = sort_columns(df)

        if df.shape[1] < 2:
            print(f"[WARN] {assay}: fewer than 2 samples, skipping", file=sys.stderr)
            continue

        for method in ("pearson", "spearman"):
            fig, ax = plt.subplots(figsize=(max(4.0, df.shape[1]*0.6),
                                            max(3.5, df.shape[1]*0.6)))
            corr = correlation_heatmap(ax, df, method,
                                       title=f"{assay} CUT&RUN/ChIP/ATAC")
            plt.tight_layout()
            stem = f"{assay.lower()}_{method}_heatmap"
            fig.savefig(outdir / f"{stem}.png", dpi=300, bbox_inches="tight")
            fig.savefig(outdir / f"{stem}.svg", bbox_inches="tight")
            plt.close(fig)

            # Collect lower-triangle pairs for summary
            cols = list(corr.columns)
            for i in range(len(cols)):
                for j in range(i + 1, len(cols)):
                    all_corr_rows.append({
                        "assay": assay,
                        "method": method,
                        "sample_A": cols[i],
                        "sample_B": cols[j],
                        "r": round(corr.values[i, j], 4),
                    })

        log_msg = f"  {assay}: {df.shape[1]} samples, {df.shape[0]:,} peaks"
        print(f"[INFO]{log_msg}")

    # Summary TSV
    if all_corr_rows:
        pd.DataFrame(all_corr_rows).to_csv(
            outdir / "replicate_qc_summary.tsv", sep="\t", index=False)

    print("[INFO] 05_replicate_qc: done")


if __name__ == "__main__":
    main()
