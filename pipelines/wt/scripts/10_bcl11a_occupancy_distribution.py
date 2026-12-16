#!/usr/bin/env python3
"""
10_bcl11a_occupancy_distribution.py — BCL11A signal distribution across subclasses

Universe: the MECE ATAC co-occupancy partition from step 04. Each ATAC peak is
in exactly one subclass, so per-subclass counts match step 04 exactly and the
old first-match assignment ambiguity is gone. BCL11A mean signal is attached to
each ATAC subclass peak with `bedtools map` — the mean BCL11A signal of the
BCL11A peak(s) overlapping that ATAC peak — giving exactly one value per ATAC
peak with no re-introduced ambiguity. Only BCL11A-containing subclasses are
analysed (the others carry no BCL11A occupancy to distribute).

Trade-off vs the old BCL11A-peak universe: signal is organised on ATAC
coordinates rather than BCL11A summits — a minor, uniform SNR cost that does not
bias the across-subclass comparison, and every downstream figure now sits on one
universe shared with steps 04/06/15.

Inputs (env): RUN_DIR, VERBOSE, BEDTOOLS_VERSION
Inputs (files): 02_signal_matrices/bcl11a_signal_matrix.tab   (BCL11A signal @ BCL11A peaks)
                04_subclasses/<subclass>.bed                  (MECE ATAC partition)
Outputs -> ${RUN_DIR}/10_occupancy_distribution/
    bcl11a_per_peak_signal.tsv
    bcl11a_subclass_summary.tsv
    bcl11a_occupancy_distribution.png/.svg

Depends on: 02_signal_at_peaks, 04_cooccupancy_intersections

First version: 2026-06-24
Revised 2026-06-25: fix signal-matrix loading (the '#'-prefixed header was being
  swallowed by comment='#', dropping the first peak); robust violin; wrap plotting.
Revised 2026-06-30: real bedtools preflight (require_bedtools) + fail-fast.
Revised 2026-07-10: switch the analysis universe from BCL11A peaks (first-match
  assignment) to the MECE ATAC subclass partition from step 04, and attach BCL11A
  mean signal per ATAC peak via `bedtools map`. Per-subclass counts now match
  step 04 and the assignment ambiguity is eliminated.
"""

import os
import sys
import logging
import subprocess
import tempfile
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

RUN_DIR      = Path(os.environ["RUN_DIR"])
SIGNAL_DIR   = RUN_DIR / "02_signal_matrices"
SUBCLASS_DIR = RUN_DIR / "04_subclasses"
OUT_DIR      = RUN_DIR / "10_occupancy_distribution"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# BCL11A-containing subclasses only: the others carry no BCL11A occupancy to
# distribute. This is the set whose counts appear in the occupancy figure.
BCL11A_SUBCLASSES = ["bcl11a_only", "bcl11a_gata1", "bcl11a_nfya", "bcl11a_gata1_nfya"]

# ---------------------------------------------------------------------------
# bedtools preflight — bedtools map is required below to attach BCL11A signal
# ---------------------------------------------------------------------------
def _bedtools_runs():
    """Return (ok, stderr). bedtools on PATH is not enough — it must execute."""
    import shutil
    if not shutil.which("bedtools"):
        return False, "bedtools not found on PATH"
    r = subprocess.run(["bedtools", "--version"], capture_output=True, text=True)
    return r.returncode == 0, r.stderr.strip()

def require_bedtools():
    """Verify bedtools can actually run before we depend on it.

    'which bedtools' succeeding says nothing about whether it can start: under
    --local, module loads from earlier steps accumulate in one shell, and an
    older gcc can shadow the libstdc++ bedtools needs (e.g. GLIBCXX_3.4.29),
    so bedtools is on PATH but aborts at load time. If the direct call fails we
    try one clean `module load ${BEDTOOLS_VERSION}` in a fresh login shell and
    adopt its PATH/LD_LIBRARY_PATH to escape the polluted environment. If it
    still can't run, we fail fast here with the real error instead of silently
    producing an empty result and dying with a misleading message later.
    First version: 2026-06-30
    """
    ok, err = _bedtools_runs()
    if ok:
        return
    module = os.environ.get("BEDTOOLS_VERSION", "bedtools")
    log.warning("bedtools present but not runnable in the inherited environment; "
                "trying a clean 'module load %s'", module)
    probe = subprocess.run(
        f'source /etc/profile.d/modules.sh 2>/dev/null && module purge 2>/dev/null && '
        f'module load {module} 2>/dev/null && '
        f'echo "PATH=$PATH" && echo "LD_LIBRARY_PATH=${{LD_LIBRARY_PATH:-}}"',
        shell=True, executable="/bin/bash", capture_output=True, text=True)
    for line in probe.stdout.splitlines():
        if line.startswith("PATH="):
            os.environ["PATH"] = line[len("PATH="):]
        elif line.startswith("LD_LIBRARY_PATH="):
            os.environ["LD_LIBRARY_PATH"] = line[len("LD_LIBRARY_PATH="):]
    ok2, err2 = _bedtools_runs()
    if ok2:
        log.info("bedtools ready after clean module load")
        return
    log.error("bedtools cannot execute (required to attach BCL11A signal via bedtools map).")
    log.error("  Runtime error: %s", (err2 or err or "unknown")[:300])
    log.error("  This is a library/module mismatch, NOT a data problem. bedtools needs a")
    log.error("  libstdc++ with a recent GLIBCXX (e.g. GLIBCXX_3.4.29 from gcc >= 11.1).")
    log.error("  Under --local, an earlier step likely loaded an older gcc that shadows it.")
    log.error("  Set BEDTOOLS_VERSION in pipeline.config to a module that runs on this node,")
    log.error("  or fix the module environment, then rerun this step.")
    sys.exit(1)

# Fail fast if bedtools can't run — before the signal-matrix load and mapping.
require_bedtools()

# ---------------------------------------------------------------------------
# Load BCL11A signal matrix (BCL11A signal at BCL11A peaks, from step 02)
# ---------------------------------------------------------------------------
bcl11a_tab = SIGNAL_DIR / "bcl11a_signal_matrix.tab"
if not bcl11a_tab.exists():
    log.error("BCL11A signal matrix not found: %s", bcl11a_tab)
    sys.exit(1)

log.info("Loading BCL11A signal matrix: %s", bcl11a_tab)
# multiBigwigSummary --outRawCounts writes a header line prefixed with '#'
# (e.g. #'chr'\t'start'\t'end'\t'BCL11A_rep1'\t...). Using comment='#' WITH
# header=0 would swallow that header line and promote the first data row to the
# header — silently dropping the first peak. Read headerless instead and name
# columns from the width.
signal_df = pd.read_csv(bcl11a_tab, sep="\t", comment="#", header=None)
n_signal = signal_df.shape[1] - 3
if n_signal < 1:
    log.error("Signal matrix %s has no signal columns (shape=%s)", bcl11a_tab, signal_df.shape)
    sys.exit(1)
signal_df.columns = ["chr", "start", "end"] + [f"signal_rep{i + 1}" for i in range(n_signal)]
signal_cols = [c for c in signal_df.columns if c.startswith("signal_rep")]

# Coerce coords/signal to numeric and drop any stray non-numeric row (robust to
# deepTools writing the header without a '#' prefix on some versions).
signal_df["start"] = pd.to_numeric(signal_df["start"], errors="coerce")
signal_df["end"]   = pd.to_numeric(signal_df["end"], errors="coerce")
for c in signal_cols:
    signal_df[c] = pd.to_numeric(signal_df[c], errors="coerce")
_before = len(signal_df)
signal_df = signal_df.dropna(subset=["start", "end"]).reset_index(drop=True)
if len(signal_df) < _before:
    log.debug("Dropped %d non-numeric row(s) before parsing", _before - len(signal_df))
signal_df["start"] = signal_df["start"].astype(int)
signal_df["end"]   = signal_df["end"].astype(int)
signal_df["mean_signal"] = signal_df[signal_cols].mean(axis=1)
log.info("  %d BCL11A peaks loaded (%d signal columns)", len(signal_df), n_signal)

# Write BCL11A signal as a position-sorted BED4 (chr,start,end,mean_signal) so
# bedtools map can attach it to the ATAC subclass peaks.
bcl11a_sig_bed = Path(tempfile.mkstemp(suffix="_bcl11a_signal.bed")[1])
_unsorted = Path(tempfile.mkstemp(suffix="_bcl11a_signal_unsorted.bed")[1])
signal_df[["chr", "start", "end", "mean_signal"]].to_csv(
    _unsorted, sep="\t", header=False, index=False)
subprocess.run(f"sort -k1,1 -k2,2n {_unsorted} > {bcl11a_sig_bed}",
               shell=True, check=True)
os.unlink(_unsorted)

# ---------------------------------------------------------------------------
# Build the analysis universe: the MECE ATAC subclass partition (step 04),
# with BCL11A mean signal mapped onto each ATAC peak.
# ---------------------------------------------------------------------------
def map_bcl11a_signal(subclass_bed, signal_bed):
    """Return one row per ATAC subclass peak (count preserved), with BCL11A mean
    signal from bedtools map (mean of overlapping BCL11A peaks; NaN if none)."""
    sorted_bed = Path(tempfile.mkstemp(suffix="_subclass_sorted.bed")[1])
    # map requires position-sorted -a; sort the same way the signal BED was sorted
    subprocess.run(f"sort -k1,1 -k2,2n {subclass_bed} > {sorted_bed}",
                   shell=True, check=True)
    res = subprocess.run(
        ["bedtools", "map", "-a", str(sorted_bed), "-b", str(signal_bed),
         "-c", "4", "-o", "mean"],
        capture_output=True, text=True)
    os.unlink(sorted_bed)
    if res.returncode != 0:
        log.warning("bedtools map failed for %s (rc=%d): %s",
                    subclass_bed, res.returncode, res.stderr.strip()[:200])
        return None
    rows = []
    for line in res.stdout.splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 4:
            continue
        chrom, start, end = f[0], int(f[1]), int(f[2])
        val = f[-1]                       # bedtools map appends the aggregate
        sig = float(val) if val not in (".", "") else np.nan
        rows.append((f"{chrom}:{start}-{end}", chrom, start, end, sig))
    return pd.DataFrame(rows, columns=["peak_id", "chr", "start", "end",
                                       "bcl11a_mean_signal"])

frames = []
for sc in BCL11A_SUBCLASSES:
    sc_bed = SUBCLASS_DIR / f"{sc}.bed"
    if not sc_bed.exists():
        log.warning("Subclass BED not found (skipping): %s", sc_bed)
        continue
    df_sc = map_bcl11a_signal(sc_bed, bcl11a_sig_bed)
    if df_sc is None or df_sc.empty:
        log.warning("No peaks mapped for %s", sc)
        continue
    df_sc["subclass"] = sc
    n_total = len(df_sc)
    n_sig = int(df_sc["bcl11a_mean_signal"].notna().sum())
    log.info("  %-18s %6d ATAC peaks (%d with overlapping BCL11A signal)",
             sc, n_total, n_sig)
    if n_sig < n_total:
        log.warning("  %s: %d/%d peaks had no overlapping BCL11A peak (NaN signal)",
                    sc, n_total - n_sig, n_total)
    frames.append(df_sc)

os.unlink(bcl11a_sig_bed)

if not frames:
    log.error("No BCL11A subclass peaks found. Check that step 04 wrote non-empty")
    log.error("  BEDs in %s for: %s", SUBCLASS_DIR, ", ".join(BCL11A_SUBCLASSES))
    sys.exit(1)

universe = pd.concat(frames, ignore_index=True)
log.info("Universe: %d ATAC peaks across %d BCL11A subclasses (counts match step 04)",
         len(universe), universe["subclass"].nunique())

# ---------------------------------------------------------------------------
# Write per-peak signal table
# ---------------------------------------------------------------------------
per_peak_out = OUT_DIR / "bcl11a_per_peak_signal.tsv"
universe[["peak_id", "chr", "start", "end", "bcl11a_mean_signal", "subclass"]] \
    .to_csv(per_peak_out, sep="\t", index=False)
log.info("Per-peak signal table: %s", per_peak_out)

# ---------------------------------------------------------------------------
# Subclass summary stats  (n_peaks = ATAC-peak count = step 04 count)
# ---------------------------------------------------------------------------
summary = (
    universe.groupby("subclass")
    .agg(
        n_peaks=("peak_id", "size"),
        n_with_signal=("bcl11a_mean_signal", "count"),
        mean=("bcl11a_mean_signal", "mean"),
        median=("bcl11a_mean_signal", "median"),
        std=("bcl11a_mean_signal", "std"),
        q25=("bcl11a_mean_signal", lambda x: x.quantile(0.25)),
        q75=("bcl11a_mean_signal", lambda x: x.quantile(0.75)),
    )
    .reset_index()
)
summary_out = OUT_DIR / "bcl11a_subclass_summary.tsv"
summary.to_csv(summary_out, sep="\t", index=False)
log.info("Summary table: %s", summary_out)
log.info("\n%s", summary.to_string(index=False))

# ---------------------------------------------------------------------------
# Plot: violin per subclass ordered by median signal
# ---------------------------------------------------------------------------
plot_df = universe.dropna(subset=["bcl11a_mean_signal"]).copy()
plot_df = plot_df[plot_df["subclass"].isin(BCL11A_SUBCLASSES)]

# Plotting is wrapped so a seaborn/matplotlib version incompatibility cannot
# discard the data tables written above (the figure is supplementary).
try:
    order = (
        plot_df.groupby("subclass")["bcl11a_mean_signal"]
        .median()
        .sort_values(ascending=False)
        .index.tolist()
    )

    fig, ax = plt.subplots(figsize=(10, 5))
    # Pass hue=x with a removed legend: seaborn >=0.14 errors on `palette`
    # without `hue`, and this form is accepted by 0.12+.
    sns.violinplot(
        data=plot_df,
        x="subclass", y="bcl11a_mean_signal",
        order=order,
        hue="subclass",
        dodge=False,
        inner="box",
        palette="muted",
        ax=ax,
        cut=0,
    )
    if ax.legend_ is not None:
        ax.legend_.remove()
    ax.set_xlabel("Co-occupancy subclass (ATAC universe)", fontsize=11)
    ax.set_ylabel("BCL11A RPGC signal (mean replicates)", fontsize=11)
    ax.set_title("BCL11A occupancy distribution by co-occupancy subclass\nWT HUDEP2", fontsize=12)
    # plt.setp on existing tick labels avoids the FixedFormatter warning that
    # set_xticklabels() raises.
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right", fontsize=9)
    plt.tight_layout()

    for ext in ("png", "svg"):
        out_path = OUT_DIR / f"bcl11a_occupancy_distribution.{ext}"
        fig.savefig(out_path, dpi=150)
        log.info("Saved: %s", out_path)

    plt.close(fig)
except Exception as e:
    log.warning("Plotting failed (%s: %s) — data tables were still written",
                type(e).__name__, e)
log.info("10_bcl11a_occupancy_distribution: complete. Outputs in: %s", OUT_DIR)
