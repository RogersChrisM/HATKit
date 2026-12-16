#!/usr/bin/env python3
"""
03_replicate_qc.py
Replicate QC: Pearson and Spearman correlation heatmaps from 1kb bin signal
matrices produced by step 02. Generates one heatmap per assay per correlation
method. Also assembles a per-sample summary table.

Outputs:
    <OUTDIR>/<assay>_pearson_heatmap.pdf
    <OUTDIR>/<assay>_spearman_heatmap.pdf
    <OUTDIR>/replicate_correlation_summary.tsv

Fix: heatmap title now reflects the actual --binsize argument instead of a
hardcoded "1kb bins" label.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import spearmanr


# ── Dependency check ──────────────────────────────────────────────────────────
for pkg in ("numpy", "pandas", "matplotlib", "seaborn", "scipy"):
    try:
        __import__(pkg)
    except ImportError:
        sys.exit(f"ERROR: Python package '{pkg}' not found.")


def parse_args():
    p = argparse.ArgumentParser(description="Replicate QC correlation heatmaps")
    p.add_argument("--bin-signal-dir", required=True,
                   help="Output directory from step 02 (contains atac_1kb/, gata1_1kb/, nfy_1kb/)")
    p.add_argument("--outdir", required=True)
    p.add_argument("--assays", nargs="+", default=["atac", "gata1", "nfy"],
                   help="Assays to process (lower-case)")
    p.add_argument("--binsize", default="1kb",
                   help="Bin size label to use (1kb or 5kb)")
    p.add_argument("--frip-tsv", default=None,
                   help="Optional TSV with FRiP scores (sample_id, frip)")
    return p.parse_args()


def load_bin_matrix(path: str) -> pd.DataFrame:
    """
    Load a deepTools multiBigwigSummary raw counts .tab file.
    deepTools writes the header as '#'chr'\t'start'\t'end'\tsample1\t...'
    — column names are wrapped in single quotes and the first column is
    prefixed with #. Strip both before using as column names.
    Do NOT use comment="#" in read_csv as that skips the header entirely.
    Returns DataFrame indexed by 'chr:start-end' with sample columns only.
    """
    df = pd.read_csv(path, sep="\t")
    # Strip leading #, surrounding single quotes, and whitespace from all column names
    df.columns = [c.lstrip("#").strip().strip("'") for c in df.columns]

    coord_cols = ["chr", "start", "end"]
    sample_cols = [c for c in df.columns if c not in coord_cols]

    if "chr" not in df.columns:
        raise ValueError(
            f"Could not find 'chr' column in {path}. "
            f"Columns found: {list(df.columns)}"
        )

    df.index = df["chr"].astype(str) + ":" + \
               df["start"].astype(str) + "-" + \
               df["end"].astype(str)

    return df[sample_cols].dropna()


def plot_heatmap(corr_df: pd.DataFrame, method: str, assay: str, outpath: str,
                 binsize: str = "1kb"):
    n = len(corr_df)
    figsize = max(6, n * 0.8)
    fig, ax = plt.subplots(figsize=(figsize, figsize * 0.85))

    sns.heatmap(
        corr_df,
        ax=ax,
        annot=True,
        fmt=".2f",
        cmap="RdYlBu_r",
        vmin=0.8,
        vmax=1.0,
        linewidths=0.5,
        annot_kws={"size": 8},
        square=True,
        cbar_kws={"label": f"{method.capitalize()} r"},
    )

    ax.set_title(f"{assay.upper()} — {method.capitalize()} correlation ({binsize} bins)",
                 fontsize=11, fontweight="bold", pad=12)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=8)
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=8)

    plt.tight_layout()
    plt.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outpath}")


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    all_corrs = []

    for assay in args.assays:
        bin_num = "1000" if args.binsize == "1kb" else "5000"
        tab_path = os.path.join(
            args.bin_signal_dir,
            f"{assay}_{args.binsize}",
            f"{assay}_bin{bin_num}_counts.tab"
        )

        if not os.path.exists(tab_path):
            print(f"WARNING: bin matrix not found for {assay}: {tab_path}", file=sys.stderr)
            continue

        print(f"Loading {assay} matrix: {tab_path}")
        try:
            mat = load_bin_matrix(tab_path)
        except Exception as e:
            print(f"ERROR loading {assay} matrix: {e}", file=sys.stderr)
            continue

        # Drop all-zero rows and rows with any NaN
        mat = mat.loc[(mat != 0).any(axis=1)].dropna()
        print(f"  {mat.shape[0]} bins × {mat.shape[1]} samples")

        if mat.shape[1] < 2:
            print(f"  WARNING: fewer than 2 samples for {assay} — skipping correlation")
            continue

        # ── Pearson ───────────────────────────────────────────────────────────
        pearson_corr = mat.corr(method="pearson")
        plot_heatmap(
            pearson_corr, "pearson", assay,
            os.path.join(args.outdir, f"{assay}_pearson_heatmap.pdf"),
            binsize=args.binsize
        )

        # ── Spearman ──────────────────────────────────────────────────────────
        rho, _ = spearmanr(mat.values)
        if mat.shape[1] == 2:
            rho = np.array([[1.0, rho], [rho, 1.0]])
        spearman_df = pd.DataFrame(rho, index=mat.columns, columns=mat.columns)
        plot_heatmap(
            spearman_df, "spearman", assay,
            os.path.join(args.outdir, f"{assay}_spearman_heatmap.pdf"),
            binsize=args.binsize
        )

        # ── Collect summary rows ───────────────────────────────────────────────
        cols = list(mat.columns)
        for i, s1 in enumerate(cols):
            for j, s2 in enumerate(cols):
                if j >= i:
                    continue
                all_corrs.append({
                    "assay": assay.upper(),
                    "sample_1": s1,
                    "sample_2": s2,
                    "pearson_r": round(float(pearson_corr.loc[s1, s2]), 4),
                    "spearman_r": round(float(spearman_df.loc[s1, s2]), 4),
                })

    # ── Write summary TSV ──────────────────────────────────────────────────────
    if all_corrs:
        summary_df = pd.DataFrame(all_corrs)
        out_tsv = os.path.join(args.outdir, "replicate_correlation_summary.tsv")
        summary_df.to_csv(out_tsv, sep="\t", index=False)
        print(f"Correlation summary: {out_tsv}")

    print("03_replicate_qc: done")


if __name__ == "__main__":
    main()
