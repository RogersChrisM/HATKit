#!/usr/bin/env python3
"""
12_bin_analyses.py — genome-wide bin signal distributions and peak/non-peak comparison

For each assay and bin resolution (1kb, 5kb):
  1. Load bin signal matrices from step 11
  2. Flag bins that overlap consensus peaks vs. non-peak bins
  3. Compute signal distributions for peak vs. non-peak bins
  4. Generate distribution plots and summary statistics

Inputs (env): RUN_DIR, WRAPPER_DIR
    ${RUN_DIR}/11_bins/<assay>_bins_<res>_signal.tab
    consensus peak BEDs from samples.tsv (via WRAPPER_DIR)

Outputs -> ${RUN_DIR}/12_bin_analyses/
    <assay>_<res>_bin_stats.tsv          per-bin with peak/non-peak flag
    <assay>_<res>_peak_vs_nonpeak.tsv    summary stats table
    <assay>_<res>_signal_distribution.png/.svg

Depends on: 11_genome_bins

Revised 2026-06-25: derive bin resolutions from config (BIN_SIZES_STR); fix
signal-matrix loading (the '#'-prefixed header was swallowed by comment='#',
dropping the first bin); vectorize peak-overlap flagging (the per-bin Python
loop is intractable at ~3M 1kb bins); make the plot seaborn-version robust and
wrap it so a plotting error can't discard the data tables.
"""

import os
import sys
import logging
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

logging.basicConfig(
    level=logging.DEBUG if os.environ.get("VERBOSE", "false") == "true" else logging.INFO,
    format="[%(asctime)s] [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%dT%H:%M:%S",
)
log = logging.getLogger(__name__)

RUN_DIR     = Path(os.environ["RUN_DIR"])
INVOCATION_DIR = Path(os.environ["INVOCATION_DIR"])   # pipeline install dir (for reference)
SAMPLES_TSV = Path(os.environ["SAMPLES_TSV"])   # absolute path exported by wrapper
BIN_DIR     = RUN_DIR / "11_bins"
OUT_DIR     = RUN_DIR / "12_bin_analyses"
OUT_DIR.mkdir(parents=True, exist_ok=True)

def _bin_label(n: int) -> str:
    return f"{n // 1000}kb" if n % 1000 == 0 else f"{n}bp"

# Match the bin sizes used by step 11 (config BIN_SIZES, exported as BIN_SIZES_STR).
_bin_sizes_str = os.environ.get("BIN_SIZES_STR", "1000 5000")
BIN_RESOLUTIONS = [_bin_label(int(x)) for x in _bin_sizes_str.split()]
ASSAYS = ["ATAC", "BCL11A", "GATA1", "NFY"]

# ---------------------------------------------------------------------------
# Parse consensus peak paths from samples.tsv
# ---------------------------------------------------------------------------
samples = pd.read_csv(SAMPLES_TSV, sep="\t")
samples["consensus_peaks"] = samples["consensus_peaks"].apply(
    lambda p: str(INVOCATION_DIR / p) if not p.startswith("/") else p
)
peaks_map = dict(zip(
    samples["assay"],
    samples.drop_duplicates("assay")["consensus_peaks"]
))

# ---------------------------------------------------------------------------
# Overlap helper: flag bins overlapping peaks using pandas interval logic.
# For correctness we use a chromosome-by-chromosome approach to avoid
# cross-chrom false overlaps, without requiring bedtools at runtime.
# ---------------------------------------------------------------------------
def load_bed(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", header=None, comment="#",
                     usecols=[0, 1, 2], names=["chr", "start", "end"])
    return df

def flag_peak_bins(bins_df: pd.DataFrame, peaks_path: str) -> pd.Series:
    """Return boolean Series: True if a bin overlaps any peak.

    Vectorized per chromosome. For sorted peak starts S and ends E, the number of
    peaks overlapping a bin [b0, b1) is  #{S < b1} - #{E <= b0}  (an identity that
    holds for any interval set). This replaces a per-bin Python loop, which is
    intractable at ~3M genome-wide 1kb bins.
    """
    peaks = load_bed(peaks_path)
    pg = {}
    for chrom, grp in peaks.groupby("chr"):
        pg[chrom] = (np.sort(grp["start"].values), np.sort(grp["end"].values))

    result = np.zeros(len(bins_df), dtype=bool)
    starts = bins_df["start"].values
    ends   = bins_df["end"].values
    for chrom, pos in bins_df.groupby("chr").indices.items():
        if chrom not in pg:
            continue
        S, E = pg[chrom]
        started = np.searchsorted(S, ends[pos],   side="left")    # #{start <  b1}
        ended   = np.searchsorted(E, starts[pos], side="right")   # #{end   <= b0}
        result[pos] = (started - ended) > 0
    return pd.Series(result, index=bins_df.index)

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
for assay in ASSAYS:
    assay_lower = assay.lower()
    peaks_path = peaks_map.get(assay)

    if not peaks_path or not Path(peaks_path).exists():
        log.warning("Peaks file not found for %s — skipping", assay)
        continue

    for res in BIN_RESOLUTIONS:
        tab_path = BIN_DIR / f"{assay_lower}_bins_{res}_signal.tab"
        if not tab_path.exists():
            log.warning("Signal matrix not found: %s — skipping", tab_path)
            continue

        log.info("Processing %s x %s", assay, res)

        # Load signal matrix. multiBigwigSummary --outRawCounts writes a
        # '#'-prefixed header; comment='#' + header=0 would swallow it and drop
        # the first bin, so read headerless and name columns from the width.
        sig = pd.read_csv(tab_path, sep="\t", comment="#", header=None)
        n_signal = sig.shape[1] - 3
        if n_signal < 1:
            log.warning("  %s has no signal columns — skipping", tab_path)
            continue
        sig.columns = ["chr", "start", "end"] + [f"signal_rep{i + 1}" for i in range(n_signal)]
        signal_cols = [c for c in sig.columns if c.startswith("signal_rep")]
        sig["start"] = pd.to_numeric(sig["start"], errors="coerce")
        sig["end"]   = pd.to_numeric(sig["end"], errors="coerce")
        for c in signal_cols:
            sig[c] = pd.to_numeric(sig[c], errors="coerce")
        sig = sig.dropna(subset=["start", "end"]).reset_index(drop=True)
        sig["start"] = sig["start"].astype(int)
        sig["end"]   = sig["end"].astype(int)
        sig["mean_signal"] = sig[signal_cols].mean(axis=1)

        # Flag peak-overlapping bins
        log.info("  Flagging peak-overlapping bins...")
        sig["in_peak"] = flag_peak_bins(sig, peaks_path)
        n_peak = sig["in_peak"].sum()
        n_nonpeak = (~sig["in_peak"]).sum()
        log.info("  Peak bins: %d  Non-peak bins: %d", n_peak, n_nonpeak)

        # Write per-bin stats
        stats_out = OUT_DIR / f"{assay_lower}_{res}_bin_stats.tsv"
        sig.to_csv(stats_out, sep="\t", index=False)

        # Summary comparison table
        summary = (
            sig.groupby("in_peak")["mean_signal"]
            .agg(n="count", mean="mean", median="median", std="std",
                 q25=lambda x: x.quantile(0.25), q75=lambda x: x.quantile(0.75))
            .reset_index()
        )
        summary["category"] = summary["in_peak"].map({True: "peak", False: "non_peak"})
        summary_out = OUT_DIR / f"{assay_lower}_{res}_peak_vs_nonpeak.tsv"
        summary.to_csv(summary_out, sep="\t", index=False)
        log.info("  Summary: %s", summary_out)

        # Plot: signal distribution — peak vs non-peak (supplementary; wrapped so
        # a seaborn/matplotlib version issue can't discard the data tables above).
        try:
            fig, ax = plt.subplots(figsize=(7, 4))
            plot_df = sig[["mean_signal", "in_peak"]].copy()
            plot_df["category"] = plot_df["in_peak"].map({True: "Peak bins", False: "Non-peak bins"})

            # Log1p transform for visualization (signal is right-skewed)
            plot_df["log1p_signal"] = np.log1p(plot_df["mean_signal"].clip(lower=0))

            sns.violinplot(
                data=plot_df, x="category", y="log1p_signal",
                hue="category", dodge=False,
                palette={"Peak bins": "#2166ac", "Non-peak bins": "#d1e5f0"},
                inner="box", cut=0, ax=ax,
            )
            if ax.legend_ is not None:
                ax.legend_.remove()
            ax.set_xlabel("")
            ax.set_ylabel(f"log1p({assay} RPGC signal)", fontsize=10)
            ax.set_title(f"{assay} signal: peak vs. non-peak bins ({res})\nWT HUDEP2", fontsize=11)
            plt.tight_layout()

            for ext in ("png", "svg"):
                fig.savefig(OUT_DIR / f"{assay_lower}_{res}_signal_distribution.{ext}", dpi=150)
            plt.close(fig)
            log.info("  Plots saved.")
        except Exception as e:
            log.warning("  Plotting failed (%s: %s) — data tables were still written",
                        type(e).__name__, e)

log.info("12_bin_analyses: complete. Outputs in: %s", OUT_DIR)
