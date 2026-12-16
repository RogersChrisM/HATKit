#!/usr/bin/env python3
"""
03_rna_pca.py -- Fig 1D: RNA-seq PCA per clone (6F8 and 7C4)

Reads the combined TPM CSV files (one per clone), extracts TPM columns for
all samples (DMSO r1, DMSO r2, dTAG r1, dTAG r2), applies log2(TPM+1)
transformation, runs PCA, and produces per-clone PCA plots plus a combined
panel for Fig 1D.

Usage:
    python 03_rna_pca.py \\
        --diff-6f8  <6f8_dtag_vs_dmso.gene.final.combined.tpm.csv> \\
        --diff-7c4  <7c4_dtag_vs_dmso.gene.final.combined.tpm.csv> \\
        --outdir    <output_directory>

Outputs:
    fig1D_rna_pca_6f8.png/svg
    fig1D_rna_pca_7c4.png/svg
    fig1D_rna_pca_combined.png/svg
    fig1D_rna_pca_coords.tsv
"""

import argparse
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

matplotlib.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "figure.dpi": 300, "savefig.dpi": 300,
    "font.family": "sans-serif",
})

# Condition colours — consistent with other Chapter 6 figures
COND_COLORS = {"DMSO": "#4393C3", "dTAG": "#D6604D"}
CLONE_MARKERS = {"6F8": "o", "7C4": "s"}


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--diff-6f8", required=True,
                   help="Combined TPM CSV for 6F8 (dtag vs dmso)")
    p.add_argument("--diff-7c4", required=True,
                   help="Combined TPM CSV for 7C4 (dtag vs dmso)")
    p.add_argument("--outdir",   required=True)
    return p.parse_args()


def detect_sample_cols(df: pd.DataFrame):
    """
    Find sample count/TPM columns and detect condition + replicate.
    Handles multiple naming conventions:
      - X6f8_dmso_1, X6f8_dtag_1  (R-prefixed, this dataset)
      - dmso_1_tpm, dtag_1_tpm
      - 6f8_dmso_rep1, etc.
    Returns list of (col_name, condition, replicate) tuples.
    """
    samples = []
    # Non-data columns to skip
    skip = {"target_id", "pval", "qval", "ext_gene", "gene_id", "gene_name",
            "num_aggregated_transcripts", "x", "basemean", "lfcse",
            "stat", "log2foldchange", "padj", "p_value", "lfc"}
    for c in df.columns:
        cl = c.lower().lstrip("x")   # strip R-style leading X
        # Skip metadata columns
        if cl in skip or any(s in cl for s in ["pval", "qval", "gene", "transcript",
                                                 "aggregat", "basemean", "lfcse",
                                                 "log2fold", "padj"]):
            continue
        # Must look like a sample column — contain dmso/dtag/treat/0h/3h
        # AND end with a digit (replicate number) to exclude summary cols like
        # treatment_mean, control_mean, logFC etc.
        if not any(kw in cl for kw in ["dmso", "dtag", "0h", "3h",
                                        "untreated", "notreat"]):
            continue
        # Must end with a digit to be a per-sample column
        if not re.search(r"\d$", cl):
            continue
        # Detect condition
        if any(kw in cl for kw in ["dmso", "0h", "notreat", "untreated"]):
            cond = "DMSO"
        elif any(kw in cl for kw in ["dtag", "treat", "3h"]):
            cond = "dTAG"
        else:
            continue
        # Detect replicate number — take last digit in column name
        rep_m = re.search(r"(\d+)\s*$", cl.rstrip("_"))
        rep = int(rep_m.group(1)) if rep_m else 1
        samples.append((c, cond, rep))
    return samples


def run_pca_for_clone(csv_path: str, clone: str):
    """Load TPM CSV, extract sample columns, return PCA result dict."""
    df = pd.read_csv(csv_path)
    df.columns = [c.strip() for c in df.columns]

    sample_info = detect_sample_cols(df)
    if len(sample_info) < 2:
        print(f"[WARN] Could not identify ≥2 TPM columns in {csv_path}", file=sys.stderr)
        print(f"  Columns: {list(df.columns)[:10]}", file=sys.stderr)
        return None

    tpm_cols = [s[0] for s in sample_info]
    mat = df[tpm_cols].copy().fillna(0)

    # Filter to expressed genes: TPM > 1 in at least one sample
    expressed = (mat > 1).any(axis=1)
    mat = mat[expressed]

    # log2(TPM + 1)
    mat = np.log2(mat + 1)

    # Transpose: rows = samples
    mat_t = mat.T.values

    scaler = StandardScaler()
    mat_scaled = scaler.fit_transform(mat_t)

    pca = PCA(n_components=min(4, len(sample_info)))
    pcs = pca.fit_transform(mat_scaled)
    var = pca.explained_variance_ratio_ * 100

    result = {
        "clone": clone,
        "pcs": pcs,
        "var": var,
        "samples": sample_info,
        "n_genes": int(expressed.sum()),
    }
    return result


def plot_clone_pca(ax, result, clone):
    if result is None:
        ax.text(0.5, 0.5, f"{clone}: insufficient data",
                transform=ax.transAxes, ha="center")
        return

    pcs = result["pcs"]
    var = result["var"]
    samples = result["samples"]

    for i, (col, cond, rep) in enumerate(samples):
        color  = COND_COLORS.get(cond, "#888888")
        marker = CLONE_MARKERS.get(clone, "o")
        ax.scatter(pcs[i, 0], pcs[i, 1],
                   c=color, marker=marker, s=80,
                   edgecolors="white", linewidths=0.6, zorder=3)
        ax.annotate(f"{cond} r{rep}",
                    (pcs[i, 0], pcs[i, 1]),
                    xytext=(5, 5), textcoords="offset points",
                    fontsize=7, color="#333333")

    ax.set_xlabel(f"PC1 ({var[0]:.1f}%)")
    ax.set_ylabel(f"PC2 ({var[1]:.1f}%)")
    ax.set_title(f"RNA-seq PCA — Clone {clone}\n"
                 f"(n={result['n_genes']:,} expressed genes)")
    ax.axhline(0, color="lightgrey", lw=0.5, zorder=0)
    ax.axvline(0, color="lightgrey", lw=0.5, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def main():
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    res6 = run_pca_for_clone(args.diff_6f8, "6F8")
    res7 = run_pca_for_clone(args.diff_7c4, "7C4")

    # ── Per-clone panels ──────────────────────────────────────
    for res, clone in [(res6, "6F8"), (res7, "7C4")]:
        fig, ax = plt.subplots(figsize=(4.0, 3.5))
        plot_clone_pca(ax, res, clone)
        # Legend
        legend_handles = [
            mpatches.Patch(facecolor=COND_COLORS["DMSO"], label="DMSO"),
            mpatches.Patch(facecolor=COND_COLORS["dTAG"], label="dTAG-13"),
        ]
        ax.legend(handles=legend_handles, fontsize=7, frameon=False)
        plt.tight_layout()
        tag = clone.lower()
        fig.savefig(outdir / f"fig1D_rna_pca_{tag}.png", dpi=300, bbox_inches="tight")
        fig.savefig(outdir / f"fig1D_rna_pca_{tag}.svg", bbox_inches="tight")
        plt.close(fig)

    # ── Combined panel (side by side) ─────────────────────────
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.5))
    plot_clone_pca(axes[0], res6, "6F8")
    plot_clone_pca(axes[1], res7, "7C4")
    for ax in axes:
        ax.legend(
            handles=[mpatches.Patch(facecolor=COND_COLORS[c], label=c)
                     for c in ("DMSO", "dTAG")],
            fontsize=7, frameon=False
        )
    plt.tight_layout(w_pad=1.5)
    fig.savefig(outdir / "fig1D_rna_pca_combined.png", dpi=300, bbox_inches="tight")
    fig.savefig(outdir / "fig1D_rna_pca_combined.svg", bbox_inches="tight")
    plt.close(fig)

    # ── Coords TSV ────────────────────────────────────────────
    rows = []
    for res, clone in [(res6, "6F8"), (res7, "7C4")]:
        if res is None:
            continue
        for i, (col, cond, rep) in enumerate(res["samples"]):
            rows.append({
                "clone": clone, "condition": cond, "replicate": rep,
                "PC1": res["pcs"][i, 0], "PC2": res["pcs"][i, 1],
                "PC1_var": res["var"][0], "PC2_var": res["var"][1],
            })
    pd.DataFrame(rows).to_csv(outdir / "fig1D_rna_pca_coords.tsv",
                               sep="\t", index=False)
    print("[INFO] 03_rna_pca: done")


if __name__ == "__main__":
    main()
