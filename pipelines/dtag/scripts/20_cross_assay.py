#!/usr/bin/env python3
"""
20_cross_assay.py — Fig 7: cross-assay integration.

Tests the regulatory model directly by linking chromatin changes to expression
changes at the same genes, rather than presenting the assays in parallel.

For each clone:
  - link ATAC DA peaks to their HOMER-assigned nearest gene, attach that gene's
    RNA log2FC, and correlate ATAC log2FC vs RNA log2FC (all / promoter-proximal
    / distal).
  - do the same for BCL11A sites if a BCL11A annotated file is supplied.

Panels:
  A) ATAC log2FC vs RNA log2FC scatter (per clone), Spearman + Pearson reported
  B) BCL11A log2FC vs RNA log2FC scatter (per clone), if available
  C) correlation summary bar across clones / assays / distance classes

Usage:
    python 20_cross_assay.py \\
        --atac-annot-6f8 <07_.../6f8_da_peaks_annotated_with_stats.tsv> \\
        --atac-annot-7c4 <07_.../7c4_da_peaks_annotated_with_stats.tsv> \\
        --rna-diff-6f8   <6f8_rna_diff.csv> --rna-diff-7c4 <7c4_rna_diff.csv> \\
        [--bcl11a-annot-6f8 <10_.../6f8_bcl11a_sig_annotated.tsv>] \\
        [--bcl11a-annot-7c4 <10_.../7c4_bcl11a_sig_annotated.tsv>] \\
        --promoter-tss 2000 --lfc-thresh 1.0 --pval-thresh 0.05 \\
        --outdir <output_dir>

Outputs:
    fig7A_atac_rna_scatter.png/svg
    fig7B_bcl11a_rna_scatter.png/svg   (if BCL11A annot supplied)
    fig7C_crossassay_corr_bar.png/svg
    atac_rna_linked_summary.tsv
    atac_rna_linked_6F8.tsv / _7C4.tsv   (per-peak linked tables)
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
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif",
})
CLONE_COLORS = {"6F8": "#4393C3", "7C4": "#74ADD1"}


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--atac-annot-6f8", required=True)
    p.add_argument("--atac-annot-7c4", required=True)
    p.add_argument("--rna-diff-6f8",   required=True)
    p.add_argument("--rna-diff-7c4",   required=True)
    p.add_argument("--bcl11a-annot-6f8", default="")
    p.add_argument("--bcl11a-annot-7c4", default="")
    # BCL11A HOMER-DESeq2 diff tables — used to recover per-peak log2FC for the
    # BCL11A<->RNA panel (the annotated sig table has gene names but no LFC).
    p.add_argument("--bcl11a-diff-6f8", default="")
    p.add_argument("--bcl11a-diff-7c4", default="")
    p.add_argument("--promoter-tss", type=int,   default=2000)
    p.add_argument("--lfc-thresh",   type=float, default=1.0)
    p.add_argument("--pval-thresh",  type=float, default=0.05)
    p.add_argument("--outdir",       required=True)
    return p.parse_args()


def _find(cols, *needles):
    """First column whose lowercased name contains any needle."""
    for c in cols:
        cl = str(c).lower()
        if "cmd=" in cl:            # skip HOMER command-string column
            continue
        if any(n in cl for n in needles):
            return c
    return None


def load_annot(path: str) -> pd.DataFrame:
    """HOMER-annotated DA table: gene name, distance to TSS, log2FC, pvalue."""
    df = pd.read_csv(path, sep="\t", low_memory=False)
    df.columns = [str(c).strip() for c in df.columns]
    gene = _find(df.columns, "gene name", "gene_name")
    dist = _find(df.columns, "distance to tss", "dist_tss", "distance")
    lfc  = _find(df.columns, "logfc", "log2foldchange", "log2fc", "log2 fold", "fold change", "lfc")
    pval = _find(df.columns, "pvalue", "p-value", "p.value")
    if gene is None or lfc is None:
        raise ValueError(f"{path}: need gene-name and log2FC columns; have {list(df.columns)[:12]}")
    out = pd.DataFrame({
        "gene":  df[gene].astype(str).str.upper().str.strip(),
        "peak_lfc": pd.to_numeric(df[lfc], errors="coerce"),
    })
    out["dist_tss"] = pd.to_numeric(df[dist], errors="coerce") if dist else np.nan
    out["peak_pval"] = pd.to_numeric(df[pval], errors="coerce") if pval else np.nan
    return out.dropna(subset=["gene", "peak_lfc"])


def load_bcl11a_linked(annot_path: str, diff_path: str) -> pd.DataFrame:
    """BCL11A HOMER-annotated sig peaks carry a gene name but NOT log2FC
    (annotatePeaks output). Recover LFC by joining the HOMER-DESeq2 diff table on
    PeakID: annotatePeaks preserves the BED name (== the diff PeakID) in its first
    column. Returns the load_annot schema: gene, peak_lfc, dist_tss, peak_pval."""
    an = pd.read_csv(annot_path, sep="\t", low_memory=False)
    an.columns = [str(c).strip() for c in an.columns]
    pid_a = an.columns[0]
    gene = _find(an.columns, "gene name", "gene_name")
    dist = _find(an.columns, "distance to tss", "dist_tss", "distance")
    if gene is None:
        raise ValueError(f"{annot_path}: no gene-name column; have {list(an.columns)[:12]}")
    di = pd.read_csv(diff_path, sep="\t", low_memory=False)
    di.columns = [str(c).strip() for c in di.columns]
    pid_d = di.columns[0]
    lfc = _find(di.columns, "logfc", "log2foldchange", "log2fold", "log2fc", "log2 fold", "fold change", "lfc")
    pval = next((c for c in di.columns
                 if ("pvalue" in c.lower() or "p-value" in c.lower() or "p.value" in c.lower())
                 and "adj" not in c.lower() and "fdr" not in c.lower()
                 and "cmd=" not in c.lower()), None)
    if lfc is None:
        raise ValueError(f"{diff_path}: no log2FC column; have {list(di.columns)[:12]}")
    a_ren = {pid_a: "PeakID", gene: "gene"}
    if dist:
        a_ren[dist] = "dist_tss"
    d_ren = {pid_d: "PeakID", lfc: "peak_lfc"}
    if pval:
        d_ren[pval] = "peak_pval"
    a2 = an[list(a_ren)].rename(columns=a_ren)
    d2 = di[list(d_ren)].rename(columns=d_ren)
    a2["PeakID"] = a2["PeakID"].astype(str)
    d2["PeakID"] = d2["PeakID"].astype(str)
    m = a2.merge(d2, on="PeakID", how="inner")
    out = pd.DataFrame({
        "gene": m["gene"].astype(str).str.upper().str.strip(),
        "peak_lfc": pd.to_numeric(m["peak_lfc"], errors="coerce"),
    })
    out["dist_tss"] = pd.to_numeric(m["dist_tss"], errors="coerce") if "dist_tss" in m else np.nan
    out["peak_pval"] = pd.to_numeric(m["peak_pval"], errors="coerce") if "peak_pval" in m else np.nan
    return out.dropna(subset=["gene", "peak_lfc"])


def load_rna(path: str) -> pd.DataFrame:
    """RNA diff table → gene, rna_lfc (per gene)."""
    df = pd.read_csv(path, sep=None, engine="python")  # handle csv or tsv
    df.columns = [str(c).strip() for c in df.columns]
    gene = _find(df.columns, "ext_gene", "gene_name", "genename", "symbol", "gene")
    lfc  = _find(df.columns, "log2fold", "logfc", "log2fc", "lfc", "beta")
    if gene is None or lfc is None:
        raise ValueError(f"{path}: need gene + LFC columns; have {list(df.columns)[:12]}")
    out = pd.DataFrame({
        "gene": df[gene].astype(str).str.upper().str.strip(),
        "rna_lfc": pd.to_numeric(df[lfc], errors="coerce"),
    }).dropna()
    # one value per gene (largest |LFC| if duplicated transcripts/rows)
    out = out.reindex(out["rna_lfc"].abs().sort_values(ascending=False).index)
    return out.drop_duplicates("gene", keep="first")


def link(annot: pd.DataFrame, rna: pd.DataFrame) -> pd.DataFrame:
    m = annot.merge(rna, on="gene", how="inner")
    return m


def corr_stats(x, y):
    if len(x) < 3:
        return dict(n=len(x), pearson_r=np.nan, pearson_p=np.nan,
                    spearman_r=np.nan, spearman_p=np.nan)
    pr, pp = stats.pearsonr(x, y)
    sr, sp = stats.spearmanr(x, y)
    return dict(n=len(x), pearson_r=pr, pearson_p=pp, spearman_r=sr, spearman_p=sp)


def scatter_panel(ax, linked, clone, assay_label, promoter_tss):
    if linked.empty:
        ax.text(0.5, 0.5, f"{clone}: no linked peaks", transform=ax.transAxes, ha="center")
        return corr_stats([], [])
    x = linked["peak_lfc"].values
    y = linked["rna_lfc"].values
    prox = linked["dist_tss"].abs() <= promoter_tss
    ax.scatter(x[~prox.values], y[~prox.values], s=6, color="#CCCCCC", alpha=0.5,
               rasterized=True, label="distal")
    ax.scatter(x[prox.values], y[prox.values], s=8, color=CLONE_COLORS.get(clone, "#4393C3"),
               alpha=0.75, rasterized=True, label="proximal")
    st = corr_stats(x, y)
    if not np.isnan(st["spearman_r"]):
        slope, intercept, *_ = stats.linregress(x, y)
        xl = np.linspace(np.nanmin(x), np.nanmax(x), 100)
        ax.plot(xl, slope * xl + intercept, color="grey", lw=0.8, ls="--")
        ax.text(0.04, 0.92,
                f"ρ={st['spearman_r']:.2f} (p={st['spearman_p']:.1e})\nn={st['n']}",
                transform=ax.transAxes, fontsize=7, va="top")
    ax.axhline(0, color="lightgrey", lw=0.5); ax.axvline(0, color="lightgrey", lw=0.5)
    ax.set_xlabel(f"{assay_label} log₂FC (dTAG/DMSO)")
    ax.set_ylabel("RNA log₂FC (dTAG/DMSO)")
    ax.set_title(f"Clone {clone}: {assay_label} ↔ RNA")
    ax.legend(fontsize=6, frameon=False, loc="lower right")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    return st


def main():
    args = parse_args()
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)

    rna = {"6F8": load_rna(args.rna_diff_6f8), "7C4": load_rna(args.rna_diff_7c4)}
    atac_annot = {"6F8": load_annot(args.atac_annot_6f8),
                  "7C4": load_annot(args.atac_annot_7c4)}

    summary_rows = []

    # ── Panel A: ATAC ↔ RNA ───────────────────────────────────
    fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    for ax, clone in zip(axes, ["6F8", "7C4"]):
        linked = link(atac_annot[clone], rna[clone])
        linked.to_csv(outdir / f"atac_rna_linked_{clone}.tsv", sep="\t", index=False)
        st = scatter_panel(ax, linked, clone, "ATAC", args.promoter_tss)
        for cls, mask in [("all", np.ones(len(linked), bool)),
                          ("proximal", (linked["dist_tss"].abs() <= args.promoter_tss).values if len(linked) else np.array([], bool)),
                          ("distal",   (linked["dist_tss"].abs() >  args.promoter_tss).values if len(linked) else np.array([], bool))]:
            sub = linked[mask]
            s = corr_stats(sub["peak_lfc"].values, sub["rna_lfc"].values)
            summary_rows.append({"assay": "ATAC", "clone": clone, "class": cls, **s})
    plt.tight_layout()
    fig.savefig(outdir / "fig7A_atac_rna_scatter.png", dpi=300, bbox_inches="tight")
    fig.savefig(outdir / "fig7A_atac_rna_scatter.svg", bbox_inches="tight")
    plt.close(fig)

    # ── Panel B: BCL11A ↔ RNA (optional) ──────────────────────
    bcl_paths = {"6F8": args.bcl11a_annot_6f8, "7C4": args.bcl11a_annot_7c4}
    bcl_diffs = {"6F8": args.bcl11a_diff_6f8, "7C4": args.bcl11a_diff_7c4}
    if all(bcl_paths.values()):
        try:
            bcl_annot = {}
            for _c in ("6F8", "7C4"):
                if bcl_diffs[_c]:
                    bcl_annot[_c] = load_bcl11a_linked(bcl_paths[_c], bcl_diffs[_c])
                else:
                    bcl_annot[_c] = load_annot(bcl_paths[_c])
            fig, axes = plt.subplots(1, 2, figsize=(9, 4))
            for ax, clone in zip(axes, ["6F8", "7C4"]):
                linked = link(bcl_annot[clone], rna[clone])
                st = scatter_panel(ax, linked, clone, "BCL11A", args.promoter_tss)
                summary_rows.append({"assay": "BCL11A", "clone": clone, "class": "all", **st})
            plt.tight_layout()
            fig.savefig(outdir / "fig7B_bcl11a_rna_scatter.png", dpi=300, bbox_inches="tight")
            fig.savefig(outdir / "fig7B_bcl11a_rna_scatter.svg", bbox_inches="tight")
            plt.close(fig)
        except Exception as e:
            print(f"[WARN] BCL11A↔RNA panel skipped: {e}", file=sys.stderr)

    # ── Panel C: correlation summary bar ──────────────────────
    summ = pd.DataFrame(summary_rows)
    summ.to_csv(outdir / "atac_rna_linked_summary.tsv", sep="\t", index=False)
    if not summ.empty:
        fig, ax = plt.subplots(figsize=(6, 3.5))
        plot_df = summ.copy()
        plot_df["group"] = plot_df["assay"] + "\n" + plot_df["clone"] + "\n" + plot_df["class"]
        ax.bar(range(len(plot_df)), plot_df["spearman_r"].fillna(0),
               color=["#4393C3" if "6F8" in g else "#74ADD1" for g in plot_df["group"]])
        ax.set_xticks(range(len(plot_df)))
        ax.set_xticklabels(plot_df["group"], fontsize=5.5, rotation=0)
        ax.axhline(0, color="black", lw=0.8)
        ax.set_ylabel("Spearman ρ (peak LFC vs RNA LFC)")
        ax.set_title("Cross-assay coupling")
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        plt.tight_layout()
        fig.savefig(outdir / "fig7C_crossassay_corr_bar.png", dpi=300, bbox_inches="tight")
        fig.savefig(outdir / "fig7C_crossassay_corr_bar.svg", bbox_inches="tight")
        plt.close(fig)

    print("[INFO] 20_cross_assay: done")


if __name__ == "__main__":
    main()
