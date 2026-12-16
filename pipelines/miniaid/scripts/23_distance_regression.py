#!/usr/bin/env python3
"""
23_distance_regression.py
BCL11A-miniAID Chapter 5 — Figure 6: Distance regression analysis

Investigates whether inter-motif spacing between BCL11A, GATA1, and NF-YA
predicts the magnitude of chromatin change upon BCL11A depletion.

Three peak universes are analysed in parallel:
  - atac_consensus  : full WT ATAC consensus (all accessible sites)
  - atac_all_da     : all DA peaks (gained + lost)
  - atac_gained     : gained peaks only (most mechanistically focused)

Three option groups for WT context (options 1-3 from design discussion):
  1. WT BCL11A CUT&RUN signal at each peak as regression covariate
  2. WT ATAC baseline accessibility as regression covariate
  3. WT co-occupancy subclass as stratification variable (colour/facet)

Outputs per universe (in {outdir}/{universe}/):
  Panel A  : BCL11A-GATA1 inter-motif distance vs ATAC LFC
             (scatter + OLS regression, coloured by WT subclass)
  Panel B  : BCL11A-NFYA and GATA1-NFYA distance vs ATAC LFC
  Panel C  : GATA1-ChIP LFC vs ATAC LFC at co-occupied peaks
             (direct mechanistic validation)
  Panel D  : Motif strand orientation (same/opposite) at gained vs stable
  Panel E  : WT BCL11A signal vs ATAC LFC (covariate option 1)
  Panel F  : WT ATAC baseline vs ATAC LFC (covariate option 2)
  Tables   : distance_pairs.tsv, regression_summary.tsv

Usage:
  python3 23_distance_regression.py \
    --fimo-dir           <RUN_DIR>/15_fimo_scan \
    --deseq2-atac        <path/to/atac_deseq2.tsv> \
    --deseq2-gata1       <path/to/gata1_deseq2.tsv> \
    --wt-subclass-dir    <WT_DATA_DIR>/subclasses \
    --wt-bcl11a-bw       rep1.bw rep2.bw \
    --wt-atac-consensus  <WT_DATA_DIR>/ATAC/wt_atac_consensus_peaks.bed \
    --genome-sizes       ~/hg19.chrom.sizes \
    --lfc-thresh         1.0 \
    --pval-thresh        0.05 \
    --outdir             <RUN_DIR>/23_distance_regression

Dependencies:
  python/3.9.9, pandas, numpy, matplotlib, seaborn, scipy
  deeptools (multiBigwigSummary) available via DEEPTOOLS_BIN env var or PATH
  bedtools available in PATH
"""

import argparse
import os
import subprocess
import sys
import tempfile
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import (
    detect_lfc_col as _utils_lfc,
    detect_pval_col as _utils_pval,
    verify_contigs_df,
    pval_mode,
)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
from scipy import stats
from scipy.stats import spearmanr

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

UNIVERSES = ["atac_consensus", "atac_all_da", "atac_gained"]

MOTIFS = ["bcl11a", "gata1", "nfya"]

PAIRS = [
    ("bcl11a", "gata1"),
    ("bcl11a", "nfya"),
    ("gata1",  "nfya"),
]

SUBCLASS_COLORS = {
    # Locked Ch3 Okabe-Ito palette (matches utils.SUBCLASS_COLORS and every
    # other Ch5 figure). co-localized purple / bcl11a blue / gata1 vermillion /
    # atac+unassigned grey. NF-YA classes (supplement) take remaining hues.
    "bcl11a_gata1_nfya": "#000000",   # black      (supplement only)
    "bcl11a_gata1":      "#CC79A7",   # reddish purple
    "bcl11a_nfya":       "#56B4E9",   # sky        (supplement only)
    "gata1_nfya":        "#E69F00",   # orange     (supplement only)
    "bcl11a_only":       "#0072B2",   # blue
    "gata1_only":        "#D55E00",   # vermillion
    "nfya_only":         "#009E73",   # green      (supplement only)
    "atac_only":         "#999999",   # grey
    "unassigned":        "#999999",   # grey (unbound)
}

# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(
        description="Distance regression: inter-motif spacing vs ATAC LFC"
    )
    p.add_argument("--fimo-dir",          required=True,
                   help="Step 15 fimo_scan output directory")
    p.add_argument("--deseq2-atac",       required=True,
                   help="ATAC DESeq2 TSV (HOMER-annotated)")
    p.add_argument("--deseq2-gata1",      required=True,
                   help="GATA1 ChIP DESeq2 TSV (HOMER-annotated)")
    p.add_argument("--wt-subclass-dir",   required=True,
                   help="Directory containing WT co-occupancy subclass BEDs")
    p.add_argument("--wt-bcl11a-bw",     nargs="+", required=True,
                   help="WT BCL11A CUT&RUN bigWig(s) — one or two replicates")
    p.add_argument("--wt-atac-consensus", required=True,
                   help="WT ATAC consensus BED (for baseline signal)")
    p.add_argument("--genome-sizes",      required=True,
                   help="hg19.chrom.sizes")
    p.add_argument("--bedtools-module",  default="",
                   help="HPC module name for bedtools (e.g. bedtools/2.31.0). "
                        "Loaded before any bedtools subprocess to override conda.")
    p.add_argument("--deeptools-module", default="",
                   help="HPC module name for deeptools (e.g. deeptools/3.5.6). "
                        "Loaded before multiBigwigSummary to override conda.")
    p.add_argument("--lfc-thresh",  type=float, default=1.0)
    p.add_argument("--pval-thresh", type=float, default=0.05)
    p.add_argument("--outdir",      required=True)
    return p.parse_args()

# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------

def require_file(path, label=""):
    if not os.path.isfile(path):
        sys.exit(f"ERROR: required file not found{' (' + label + ')' if label else ''}: {path}")

def require_dir(path, label=""):
    if not os.path.isdir(path):
        sys.exit(f"ERROR: required directory not found{' (' + label + ')' if label else ''}: {path}")


def load_tool_module(module_name: str, test_bin: str) -> bool:
    """
    Load an HPC environment module and prepend its bin directory to PATH.

    Mirrors the load_dependency logic in utils.sh:
      - Always attempts 'module load' first to prefer the HPC-linked binary
        over any conda-installed binary that may be shadowing PATH.
      - Conda binaries are compiled against specific glibc versions that may
        not be present on all cluster nodes (GLIBCXX mismatch).
      - After module load, walks PATH skipping conda/miniconda directories,
        and verifies the binary actually executes without error.

    Args:
        module_name: HPC module string, e.g. "bedtools/2.31.0"
        test_bin:    Binary name to verify after loading, e.g. "bedtools"

    Returns True on success, False if module load failed or binary not found.
    Falls back gracefully — caller decides whether failure is fatal.
    """
    if not module_name:
        return False

    # Run 'module load' in a subshell and capture the resulting PATH.
    # 'module' is a shell function, so we must invoke via bash -i or
    # source the module init script explicitly.
    module_init = "/usr/share/lmod/lmod/init/bash"
    if not os.path.exists(module_init):
        module_init = "/usr/local/lmod/lmod/init/bash"  # alternate location

    if not os.path.exists(module_init):
        print(f"  WARNING: cannot find lmod init script — skipping module load for {module_name}",
              file=sys.stderr)
        return False

    cmd = f"source {module_init} && module load {module_name} 2>/dev/null && echo $PATH"
    result = subprocess.run(
        ["bash", "-c", cmd],
        capture_output=True, text=True
    )
    if result.returncode != 0 or not result.stdout.strip():
        print(f"  WARNING: module load {module_name} failed", file=sys.stderr)
        return False

    new_path = result.stdout.strip()

    # Walk PATH entries, skip conda/miniconda dirs, test the binary
    for entry in new_path.split(":"):
        if not entry:
            continue
        if "conda" in entry.lower() or "miniconda" in entry.lower():
            continue
        candidate = os.path.join(entry, test_bin)
        if os.path.isfile(candidate) and os.access(candidate, os.X_OK):
            # Verify it actually runs (catches GLIBCXX issues)
            test = subprocess.run([candidate, "--version"],
                                   capture_output=True, text=True)
            if test.returncode == 0:
                # Prepend this directory to the live PATH so subprocesses pick it up
                os.environ["PATH"] = entry + ":" + os.environ.get("PATH", "")
                print(f"  Loaded {module_name}: using {candidate}")
                return True

    print(f"  WARNING: module load {module_name} succeeded but {test_bin} not found "
          f"in non-conda PATH entries", file=sys.stderr)
    return False


def _detect_pval_col(columns, adjusted=False):
    """Delegate to utils.detect_pval_col so 23 selects the SAME p-column as
    step 10. adjusted=True -> FDR/adj; adjusted=False -> nominal. The old local
    version ALWAYS returned nominal, so ATAC DA calls here (PVAL_MODE_ATAC=fdr)
    silently used a different p-value than the rest of the pipeline."""
    return _utils_pval(columns, adjusted=adjusted)


def _detect_lfc_col(columns):
    """Delegate to utils.detect_lfc_col, which recognises logFC (no space) as
    well as HOMER's 'bg vs. target Log2 Fold Change'. The old 'fold change'
    substring missed logFC entirely."""
    return _utils_lfc(columns)


def load_deseq2(path: str, assay: str = "atac") -> pd.DataFrame:
    """
    Load a HOMER-annotated DESeq2 TSV.
    Handles '#'-prefixed header lines and flexible column naming.
    Returns a DataFrame with normalised columns:
      chr, start, end, peak_id, lfc, pval, dist_to_tss (if present)
    """
    require_file(path)
    rows = []
    header = None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                if header is None:
                    header = line.lstrip("#").rstrip("\n").split("\t")
            else:
                rows.append(line.rstrip("\n").split("\t"))
    if header is None:
        sys.exit(f"ERROR: no header found in {path}")
    df = pd.DataFrame(rows, columns=header)

    # p-value mode is per-assay, matching step 10: ATAC=FDR, GATA1/NFYA=nominal.
    _mode = pval_mode(assay)
    lfc_col  = _detect_lfc_col(df.columns)
    pval_col = _detect_pval_col(df.columns, adjusted=(_mode == "fdr"))

    if lfc_col is None:
        print(f"  ERROR: could not identify fold-change column in {path}", file=sys.stderr)
        print(f"  Available columns: {list(df.columns)}", file=sys.stderr)
        sys.exit(1)
    if pval_col is None:
        print(f"  ERROR: could not identify p-value column in {path}", file=sys.stderr)
        print(f"  Available columns: {list(df.columns)}", file=sys.stderr)
        sys.exit(1)

    rename = {lfc_col: "lfc", pval_col: "pval"}

    for c in df.columns:
        cl = c.lower().strip()
        if cl in ("chr", "chrom"):
            rename[c] = "chr"
        elif cl == "start":
            rename[c] = "start"
        elif cl == "end":
            rename[c] = "end"
        elif "dist" in cl and "tss" in cl:
            rename[c] = "dist_to_tss"
        elif "gene name" in cl or cl == "gene_name":
            rename[c] = "gene_name"

    df = df.rename(columns=rename)

    for col in ("lfc", "pval"):
        df[col] = pd.to_numeric(df[col], errors="coerce")

    for col in ("start", "end"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce").astype("Int64")

    if {"chr", "start", "end"}.issubset(df.columns):
        # Canonical spelling chrom_start_end (0-based start), matching step
        # 10/15. 23's joins are all within-frame so this is cosmetic, but it
        # keeps ids consistent with the rest of the pipeline.
        df["peak_id"] = (df["chr"].astype(str) + "_" +
                         (df["start"].astype("Int64") - 1).astype(str) + "_" +
                         df["end"].astype(str))

    # Contig filter, matching step 10 and 04b. Without it 23's universe carries
    # the ~207 haplotype/random peaks step 10 dropped, so the two steps would
    # describe slightly different peak sets.
    # Verify-and-warn, matching 04b and 10. The upstream consensus mask should
    # already have canonicalized this universe; verify still filters as a
    # fallback but warns if it has to act. Safer than a hard filter here, which
    # would be the one place that silently drops without warning.
    if {"chr", "start", "end"}.issubset(df.columns):
        df = verify_contigs_df(df, chrom_col="chr", label=f"{assay} peaks")

    n_before = len(df)
    df = df.dropna(subset=["lfc", "pval"])
    n_dropped = n_before - len(df)
    if n_dropped > 0:
        print(f"  NOTE: dropped {n_dropped} rows with NA lfc/pval from {os.path.basename(path)}",
              file=sys.stderr)

    print(f"  Detected columns: lfc={repr(lfc_col)}, pval={repr(pval_col)}")
    return df


def load_fimo(path: str) -> pd.DataFrame:
    """
    Load a fimo.tsv produced by FIMO scanning in genomic-coordinate mode.
    sequence_name = chromosome (e.g. 'chr4'), start/stop are 1-based genomic.
    Returns BED-style 0-based half-open intervals with motif centre.
    """
    require_file(path)
    rows = []
    with open(path) as fh:
        header = None
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                continue
            rows.append(parts)
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows, columns=header)
    df.columns = [c.lstrip("#").strip().lower() for c in df.columns]

    # fimo.txt (older MEME) and fimo.tsv differ in header spelling. Detect by
    # alias rather than assume, so 23 reads whichever step 15 produced.
    def _find(*names):
        for n in names:
            if n in df.columns:
                return n
        return None

    c_seq = _find("sequence_name", "sequence name")
    c_beg = _find("start")
    c_end = _find("stop", "end")
    c_str = _find("strand")
    if not all((c_seq, c_beg, c_end)):
        print(f"  WARNING: {os.path.basename(path)} has unexpected FIMO columns "
              f"{list(df.columns)[:8]} — no hits loaded", file=sys.stderr)
        return pd.DataFrame()

    df = df.rename(columns={c_seq: "seqname", c_beg: "off_start",
                            c_end: "off_end",
                            **({c_str: "strand"} if c_str else {})})
    if "strand" not in df.columns:
        df["strand"] = "."

    # ── COORDINATE RECOVERY ──────────────────────────────────────────────────
    # Step 15 runs FIMO on getfasta-extracted peak sequences named by peak_id
    # (chrom_pstart_pend), WITHOUT --parse-genomic-coord. So sequence_name is
    # the peak_id and start/stop are 1-based OFFSETS WITHIN the peak, not genomic
    # positions. The previous loader treated them as genomic, which made every
    # coordinate wrong and every downstream intersect/ distance empty.
    #
    # Recover genomic coordinates from the peak_id embedded in the name:
    #   genomic_start = peak_start + (offset_start - 1)      # offset is 1-based
    #   genomic_end   = peak_start + offset_end
    # peak_id is chrom_pstart_pend where pstart is 0-based (utils convention),
    # so peak_start = pstart.
    parts = df["seqname"].astype(str).str.rsplit("_", n=2, expand=True)
    if parts.shape[1] != 3:
        print(f"  WARNING: FIMO sequence_name not chrom_start_end in "
              f"{os.path.basename(path)} (e.g. {df['seqname'].iloc[0]!r}). "
              f"If FIMO ran with --parse-genomic-coord, coordinates are already "
              f"genomic and this recovery is wrong — check step 15.",
              file=sys.stderr)
        return pd.DataFrame()
    df["chrom"] = parts[0]
    peak_start = pd.to_numeric(parts[1], errors="coerce")
    off_start = pd.to_numeric(df["off_start"], errors="coerce")
    off_end = pd.to_numeric(df["off_end"], errors="coerce")
    df = df.assign(peak_start=peak_start, off_start=off_start, off_end=off_end)
    df = df.dropna(subset=["peak_start", "off_start", "off_end"])

    # 0-based half-open genomic interval of the motif hit.
    df["fimo_start"] = (df["peak_start"] + df["off_start"] - 1).astype(int)
    df["fimo_end"]   = (df["peak_start"] + df["off_end"]).astype(int)
    df["motif_center"] = (df["fimo_start"] + df["fimo_end"]) / 2
    # peak_id carried through so assignment can use it directly (no re-intersect
    # needed — the hit already knows its peak).
    df["peak_id"] = df["chrom"] + "_" + df["peak_start"].astype(int).astype(str) \
                    + "_" + parts[2]
    return df[["chrom", "fimo_start", "fimo_end", "motif_center", "strand",
               "peak_id"]].copy()


def load_subclass_beds(subclass_dir: str) -> dict:
    """
    Scan the subclass directory and return {subclass_name: absolute_path_to_bed}.
    Subclass assignment is done via bedtools intersect (assign_subclass_by_intersect),
    which is robust to coordinate system differences (BED 0-based vs HOMER 1-based).
    """
    require_dir(subclass_dir)
    subclasses = {}
    for fname in sorted(os.listdir(subclass_dir)):
        if not fname.endswith(".bed"):
            continue
        name = fname.replace(".bed", "")
        subclasses[name] = os.path.join(subclass_dir, fname)
    return subclasses
# ---------------------------------------------------------------------------
# bedtools intersect helpers
# ---------------------------------------------------------------------------

def assign_fimo_to_peaks(fimo_df: pd.DataFrame,
                          peaks_df: pd.DataFrame) -> pd.DataFrame:
    """
    Assign each FIMO hit to the universe peak it falls within, by GENOMIC
    COORDINATE overlap.

    Why coordinate overlap and not the peak_id string: FIMO scanned step 15's
    scan-set BED (e.g. the merged ATAC consensus), whose peak coordinates are
    NOT byte-identical to the DESeq2 table's peaks for the same locus (one is
    bedtools-merged, the other is the user_peak set). So a peak_id string match
    silently drops most hits — which is exactly why atac_consensus came out
    empty and the pair counts collapsed to a handful. load_fimo has already
    recovered true genomic coordinates from the peak-relative FIMO output, so a
    spatial intersect is now correct and is the right join across the two peak
    universes.
    """
    if fimo_df.empty or peaks_df.empty:
        return pd.DataFrame()
    if not {"chrom", "fimo_start", "fimo_end"}.issubset(fimo_df.columns):
        return pd.DataFrame()

    fimo_reset = fimo_df.reset_index(drop=True).copy()
    # load_fimo carries a peak_id recovered from sequence_name; drop it so the
    # coordinate-assigned peak_id (from the universe intersect) is the only one.
    # Keeping both produces a duplicate 'peak_id' column that breaks groupby.
    if "peak_id" in fimo_reset.columns:
        fimo_reset = fimo_reset.drop(columns=["peak_id"])
    fimo_reset["_idx"] = fimo_reset.index.astype(str)

    with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as fa:
        fimo_reset[["chrom", "fimo_start", "fimo_end", "_idx"]].sort_values(
            ["chrom", "fimo_start"]).to_csv(fa, sep="\t", header=False, index=False)
        path_a = fa.name
    with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as fb:
        pk = peaks_df.copy()
        pk["start"] = pk["start"].astype(int)
        pk["end"] = pk["end"].astype(int)
        pk[["chr", "start", "end", "peak_id"]].sort_values(
            ["chr", "start"]).to_csv(fb, sep="\t", header=False, index=False)
        path_b = fb.name

    try:
        # -wa -wb: keep the FIMO hit AND the peak it hit, so we learn peak_id.
        result = subprocess.run(
            ["bedtools", "intersect", "-a", path_a, "-b", path_b, "-wa", "-wb"],
            capture_output=True, text=True)
        if result.returncode != 0:
            print(f"  WARNING: bedtools intersect failed in assign_fimo_to_peaks: "
                  f"{result.stderr.strip()[:200]}", file=sys.stderr)
            return pd.DataFrame()
        if not result.stdout.strip():
            return pd.DataFrame()
        out = pd.read_csv(
            pd.io.common.StringIO(result.stdout), sep="\t", header=None,
            names=["chrom", "fimo_start", "fimo_end", "_idx",
                   "pk_chr", "pk_start", "pk_end", "hit_peak_id"])
        out["_idx"] = out["_idx"].astype(str)
        merged = out[["_idx", "hit_peak_id"]].merge(fimo_reset, on="_idx", how="left")
        merged = merged.rename(columns={"hit_peak_id": "peak_id"}).drop(columns=["_idx"])
        return merged
    finally:
        os.unlink(path_a)
        os.unlink(path_b)

# ---------------------------------------------------------------------------
# Distance computation
# ---------------------------------------------------------------------------

def compute_inter_motif_distances(assigned: dict) -> pd.DataFrame:
    """
    For each (motifA, motifB) pair and each peak that has hits for both:
      - minimum inter-motif distance across all hit pairs
      - strand orientation of the closest pair (same / opposite)
      - number of hits per motif per peak
    Returns a long-form DataFrame with one row per peak x pair.
    """
    records = []
    for motif_a, motif_b in PAIRS:
        df_a = assigned.get(motif_a, pd.DataFrame())
        df_b = assigned.get(motif_b, pd.DataFrame())
        if df_a.empty or df_b.empty:
            continue

        peaks_a = df_a.groupby("peak_id")
        peaks_b = df_b.groupby("peak_id")
        shared_peaks = set(peaks_a.groups.keys()) & set(peaks_b.groups.keys())

        for peak_id in shared_peaks:
            hits_a = peaks_a.get_group(peak_id)
            hits_b = peaks_b.get_group(peak_id)

            min_dist = np.inf
            closest_strand_a = None
            closest_strand_b = None

            for _, row_a in hits_a.iterrows():
                for _, row_b in hits_b.iterrows():
                    d = abs(row_a["motif_center"] - row_b["motif_center"])
                    if d < min_dist:
                        min_dist = d
                        closest_strand_a = row_a.get("strand", ".")
                        closest_strand_b = row_b.get("strand", ".")

            orientation = "same" if closest_strand_a == closest_strand_b else "opposite"

            records.append({
                "peak_id":     peak_id,
                "pair":        f"{motif_a}_{motif_b}",
                "motif_a":     motif_a,
                "motif_b":     motif_b,
                "min_dist_bp": min_dist,
                "orientation": orientation,
                "n_hits_a":    len(hits_a),
                "n_hits_b":    len(hits_b),
            })

    return pd.DataFrame(records)

# ---------------------------------------------------------------------------
# WT signal via multiBigwigSummary
# ---------------------------------------------------------------------------

def run_multibigwigsummary(bw_paths: list, bed_path: str,
                            out_npz: str, out_tab: str,
                            deeptools_bin: str = "") -> pd.DataFrame:
    """
    Run deeptools multiBigwigSummary BED-file mode over bed_path.
    Returns a DataFrame with columns: peak_id, mean_signal.
    """
    exe = os.path.join(deeptools_bin, "multiBigwigSummary") if deeptools_bin else "multiBigwigSummary"
    cmd = [
        exe, "BED-file",
        "--BED",          bed_path,
        "-b",             ] + bw_paths + [
        "--outFileName",  out_npz,
        "--outRawCounts", out_tab,
        "--numberOfProcessors", "4",
    ]
    print(f"  Running: {' '.join(cmd)}", flush=True)
    try:
        result = subprocess.run(cmd, capture_output=True, text=True)
    except FileNotFoundError:
        print(f"  multiBigwigSummary not found on PATH — WT-signal panel will "
              f"be skipped. Load the deeptools module (--deeptools-module) or "
              f"export DEEPTOOLS_BIN.", file=sys.stderr)
        return pd.DataFrame()
    if result.returncode != 0:
        print(f"  WARNING: multiBigwigSummary failed:\n{result.stderr}",
              file=sys.stderr)
        return pd.DataFrame()

    rows = []
    header = None
    with open(out_tab) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                continue
            rows.append(parts)
    if not rows:
        return pd.DataFrame()

    df = pd.DataFrame(rows, columns=header)
    # deeptools --outRawCounts: col 0=chr, 1=start, 2=end, rest=signal per bw
    # iloc[:,3:] skips coordinate cols per pipeline convention
    coord_cols = df.iloc[:, :3].copy()
    coord_cols.columns = ["chr", "start", "end"]
    sig_cols = df.iloc[:, 3:].apply(pd.to_numeric, errors="coerce")
    coord_cols["mean_signal"] = sig_cols.mean(axis=1)
    coord_cols["start"] = pd.to_numeric(coord_cols["start"], errors="coerce").astype("Int64")
    coord_cols["end"]   = pd.to_numeric(coord_cols["end"],   errors="coerce").astype("Int64")
    coord_cols["peak_id"] = (coord_cols["chr"].astype(str) + ":" +
                              coord_cols["start"].astype(str) + "-" +
                              coord_cols["end"].astype(str))
    return coord_cols[["peak_id", "mean_signal"]].dropna()

# ---------------------------------------------------------------------------
# Subclass assignment
# ---------------------------------------------------------------------------

# Subclass priority: most specific wins when a peak overlaps multiple BEDs.
# Iterate least-to-most specific so the last write wins.
SUBCLASS_PRIORITY = [
    "atac_only",
    "nfya_only",
    "gata1_only",
    "bcl11a_only",
    "gata1_nfya",
    "bcl11a_nfya",
    "bcl11a_gata1",
    "bcl11a_gata1_nfya",
]


def assign_subclass_by_intersect(peaks_df: pd.DataFrame,
                                  subclass_paths: dict) -> pd.Series:
    """
    Assign each peak in peaks_df to its most specific WT co-occupancy subclass
    using bedtools intersect.

    Robust to coordinate system differences (BED 0-based vs HOMER 1-based)
    because bedtools operates on coordinates directly rather than string IDs.

    peaks_df must have columns: chr, start, end, peak_id
      where start/end are the HOMER 1-based integers from load_deseq2.
    subclass_paths: {subclass_name: path_to_bed} from load_subclass_beds.

    Returns a Series indexed like peaks_df with subclass label per peak.
    """
    result = pd.Series("unassigned", index=peaks_df.index, dtype=str)

    if peaks_df.empty or not subclass_paths:
        return result

    # Write query peaks to a temp BED.
    # Convert HOMER 1-based start back to 0-based for bedtools;
    # end is the same in both systems.
    peaks_bed = peaks_df.copy()
    peaks_bed["bed_start"] = peaks_bed["start"].astype(int) - 1
    peaks_bed["bed_end"]   = peaks_bed["end"].astype(int)

    with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as fq:
        # col 4 = peak_id used to join result back to peaks_df
        peaks_bed[["chr", "bed_start", "bed_end", "peak_id"]].to_csv(
            fq, sep="\t", header=False, index=False)
        query_path = fq.name

    try:
        # Iterate in priority order (least → most specific); last write wins
        for subclass in SUBCLASS_PRIORITY:
            if subclass not in subclass_paths:
                continue
            subclass_bed = subclass_paths[subclass]
            if not os.path.isfile(subclass_bed):
                continue

            try:
                res = subprocess.run(
                    ["bedtools", "intersect",
                     "-a", query_path,
                     "-b", subclass_bed,
                     "-wa", "-u"],   # -u: report each query peak once
                    capture_output=True, text=True, check=True
                )
            except subprocess.CalledProcessError as e:
                print(f"  WARNING: bedtools intersect failed for {subclass}: {e.stderr}",
                      file=sys.stderr)
                continue

            if not res.stdout.strip():
                continue

            hits = pd.read_csv(
                pd.io.common.StringIO(res.stdout),
                sep="\t", header=None,
                names=["chr", "bed_start", "bed_end", "peak_id"]
            )
            overlapping_ids = set(hits["peak_id"].astype(str))
            mask = peaks_bed["peak_id"].isin(overlapping_ids)
            result[peaks_bed.index[mask]] = subclass

        n_classified = (result != "unassigned").sum()
        print(f"  Subclass assignment: {n_classified}/{len(peaks_df)} peaks classified ")
        return result

    finally:
        if os.path.exists(query_path):
            os.unlink(query_path)

# ---------------------------------------------------------------------------
# Plotting helpers
# ---------------------------------------------------------------------------

def panel_distance_vs_lfc(dist_df: pd.DataFrame, lfc_df: pd.DataFrame,
                           pair: tuple, subclass_col: str,
                           outpath: str, title_suffix: str = ""):
    """Panel A/B: scatter of min_dist_bp vs ATAC LFC, coloured by WT subclass."""
    motif_a, motif_b = pair
    pair_key = f"{motif_a}_{motif_b}"

    sub = dist_df[dist_df["pair"] == pair_key].copy()
    if sub.empty:
        print(f"  SKIP panel_distance_vs_lfc ({pair_key}): no peaks", file=sys.stderr)
        return

    merged = sub.merge(lfc_df[["peak_id", "lfc", subclass_col]],
                       on="peak_id", how="inner")
    merged = merged[np.isfinite(merged["min_dist_bp"]) &
                    np.isfinite(merged["lfc"])].copy()
    if len(merged) < 5:
        print(f"  SKIP panel_distance_vs_lfc ({pair_key}): < 5 peaks after merge",
              file=sys.stderr)
        return

    fig, ax = plt.subplots(figsize=(5, 4))
    for subclass, grp in merged.groupby(subclass_col):
        color = SUBCLASS_COLORS.get(subclass, "#aaaaaa")
        ax.scatter(grp["min_dist_bp"], grp["lfc"],
                   c=color, s=12, alpha=0.5, linewidths=0, label=subclass)

    x = merged["min_dist_bp"].values.astype(float)
    y = merged["lfc"].values.astype(float)
    slope, intercept, r, p_lr, _ = stats.linregress(x, y)
    x_line = np.linspace(x.min(), x.max(), 200)
    ax.plot(x_line, slope * x_line + intercept,
            color="#333333", lw=1.5, ls="--", zorder=5)

    sr, sp = spearmanr(x, y)
    p_str = f"{sp:.2e}" if sp < 0.001 else f"{sp:.3f}"
    ax.text(0.97, 0.97,
            f"rho = {sr:.2f}\np = {p_str}\nn = {len(merged)}",
            transform=ax.transAxes, ha="right", va="top",
            fontsize=7, family="monospace",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.8))

    ax.axhline(0, color="#aaaaaa", lw=0.8, ls=":")
    ax.set_xlabel(f"Min {motif_a.upper()}-{motif_b.upper()} distance (bp)", fontsize=9)
    ax.set_ylabel("ATAC log2FC (treated / untreated)", fontsize=9)
    ax.set_title(f"{motif_a.upper()}-{motif_b.upper()} spacing vs chromatin change"
                 + (f"\n{title_suffix}" if title_suffix else ""),
                 fontsize=9, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)

    handles = [mpatches.Patch(color=SUBCLASS_COLORS.get(s, "#aaaaaa"), label=s)
               for s in merged[subclass_col].unique()]
    ax.legend(handles=handles, fontsize=6, loc="lower right",
              framealpha=0.7, ncol=1)

    plt.tight_layout()
    plt.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outpath}")


def panel_gata1_vs_atac_lfc(atac_deseq2: pd.DataFrame,
                              gata1_deseq2: pd.DataFrame,
                              subclass_paths: dict,
                              outpath: str,
                              lfc_thresh: float = None,
                              pval_thresh: float = None,
                              title_suffix: str = "",
                              xlim_tight: bool = False):
    """
    Panel C: GATA1-ChIP LFC vs ATAC LFC at spatially co-occupied peaks.

    ATAC and GATA1 ChIP peaks have different coordinates so a peak_id
    string join produces zero matches. Instead we use bedtools intersect
    to find ATAC peaks that overlap a GATA1 ChIP peak, then plot the
    ATAC LFC (x) vs GATA1 LFC (y) for each overlapping pair.
    Subclass labels come from the ATAC peak via bedtools intersect
    against the subclass BEDs (same approach as assign_subclass_by_intersect).
    """
    # Build BED DataFrames with 0-based coords for bedtools
    def _to_bed(df):
        d = df[["chr", "start", "end", "peak_id", "lfc"]].copy()
        d["start"] = d["start"].astype(int) - 1   # HOMER 1-based -> 0-based
        d["end"]   = d["end"].astype(int)
        return d.dropna(subset=["lfc"])

    atac_bed  = _to_bed(atac_deseq2)
    gata1_bed = _to_bed(gata1_deseq2)

    if atac_bed.empty or gata1_bed.empty:
        print("  SKIP panelC: empty ATAC or GATA1 DESeq2 table", file=sys.stderr)
        return

    with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as fa:
        atac_bed[["chr", "start", "end", "peak_id", "lfc"]].to_csv(
            fa, sep="\t", header=False, index=False)
        path_a = fa.name
    with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as fb:
        gata1_bed[["chr", "start", "end", "peak_id", "lfc"]].to_csv(
            fb, sep="\t", header=False, index=False)
        path_b = fb.name

    try:
        result = subprocess.run(
            ["bedtools", "intersect",
             "-a", path_a, "-b", path_b,
             "-wa", "-wb"],
            capture_output=True, text=True, check=True
        )
    except subprocess.CalledProcessError as e:
        print(f"  SKIP panelC: bedtools failed: {e.stderr}", file=sys.stderr)
        return
    finally:
        os.unlink(path_a)
        os.unlink(path_b)

    if not result.stdout.strip():
        print("  SKIP panelC: no ATAC-GATA1 overlapping peaks", file=sys.stderr)
        return

    hits = pd.read_csv(
        pd.io.common.StringIO(result.stdout),
        sep="\t", header=None,
        names=["atac_chr", "atac_start", "atac_end", "atac_peak_id", "atac_lfc",
               "g1_chr",   "g1_start",   "g1_end",   "g1_peak_id",   "g1_lfc"]
    )
    hits["atac_lfc"] = pd.to_numeric(hits["atac_lfc"], errors="coerce")
    hits["g1_lfc"]   = pd.to_numeric(hits["g1_lfc"],   errors="coerce")
    hits = hits.dropna(subset=["atac_lfc", "g1_lfc"])

    # Optionally restrict ATAC side to gained peaks only
    if lfc_thresh is not None and pval_thresh is not None:
        hits = hits[hits["atac_lfc"] >= lfc_thresh].copy()
        # pval not available after intersect — filter was applied upstream
        # via the atac_deseq2 input; no further filter needed here

    if len(hits) < 5:
        print(f"  SKIP panelC: only {len(hits)} overlapping peaks (< 5)", file=sys.stderr)
        return

    # Assign subclass to each ATAC peak via intersect
    atac_peaks_for_subclass = pd.DataFrame({
        "chr":     hits["atac_chr"],
        "start":   hits["atac_start"].astype(int) + 1,  # back to HOMER 1-based
        "end":     hits["atac_end"].astype(int),
        "peak_id": hits["atac_peak_id"],
    }).drop_duplicates("peak_id").reset_index(drop=True)
    subclass_series = assign_subclass_by_intersect(atac_peaks_for_subclass, subclass_paths)
    subclass_map = dict(zip(atac_peaks_for_subclass["peak_id"], subclass_series.values))
    hits["subclass"] = hits["atac_peak_id"].map(subclass_map).fillna("unassigned")

    print(f"  Panel C: {len(hits)} ATAC-GATA1 overlapping peak pairs")

    fig, ax = plt.subplots(figsize=(4.5, 4))
    # Plot background (grey) subclasses first so colored dots appear on top
    BG_SUBCLASSES = {"unassigned", "atac_only"}
    plot_order = (
        [s for s in hits["subclass"].unique() if s in BG_SUBCLASSES] +
        [s for s in SUBCLASS_PRIORITY if s in hits["subclass"].unique()
         and s not in BG_SUBCLASSES]
    )
    # Marker shape per subclass = redundant non-colour cue (ETD rule: colour is
    # never the sole carrier). Shapes match the class palette roles.
    _SUBCLASS_MARKER = {
        "bcl11a_gata1": "D",   # diamond (co-localized)
        "bcl11a_only":  "^",   # triangle
        "gata1_only":   "s",   # square
        "atac_only":    "o",   # circle
        "unassigned":   ".",   # dot
    }
    for subclass in plot_order:
        grp = hits[hits["subclass"] == subclass]
        color = SUBCLASS_COLORS.get(subclass, "#aaaaaa")
        marker = _SUBCLASS_MARKER.get(subclass, "o")
        ax.scatter(grp["atac_lfc"], grp["g1_lfc"],
                   c=color, s=18, alpha=0.6, linewidths=0,
                   marker=marker, label=subclass)

    x = hits["atac_lfc"].values.astype(float)
    y = hits["g1_lfc"].values.astype(float)
    slope, intercept, *_ = stats.linregress(x, y)
    x_line = np.linspace(x.min(), x.max(), 200)
    ax.plot(x_line, slope * x_line + intercept,
            color="#333333", lw=1.5, ls="--", zorder=5)

    sr, sp = spearmanr(x, y)
    p_str = f"{sp:.2e}" if sp < 0.001 else f"{sp:.3f}"
    ax.text(0.97, 0.97,
            f"rho = {sr:.2f}\np = {p_str}\nn = {len(hits)}",
            transform=ax.transAxes, ha="right", va="top",
            fontsize=7, family="monospace",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.8))

    ax.axhline(0, color="#aaaaaa", lw=0.8, ls=":")
    ax.axvline(0, color="#aaaaaa", lw=0.8, ls=":")
    if xlim_tight:
        # Pad the data range by 5% on each side; avoids wasted whitespace
        # when the x range doesn't start near zero (e.g. gained-only subset)
        x_pad = (x.max() - x.min()) * 0.05
        ax.set_xlim(x.min() - x_pad, x.max() + x_pad)
    ax.set_xlabel("ATAC log2FC (treated / untreated)", fontsize=9)
    ax.set_ylabel("GATA1 ChIP log2FC (treated / untreated)", fontsize=9)
    suffix_str = f"\n{title_suffix}" if title_suffix else ""
    ax.set_title(f"GATA1 redistribution vs chromatin change\n(spatially co-occupied peaks){suffix_str}",
                 fontsize=9, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)

    handles = [mlines.Line2D([], [], color=SUBCLASS_COLORS.get(s, "#aaaaaa"),
                             marker=_SUBCLASS_MARKER.get(s, "o"), linestyle="none",
                             markersize=6, label=s)
               for s in hits["subclass"].unique()]
    ax.legend(handles=handles, fontsize=6, loc="upper left", framealpha=0.7)

    plt.tight_layout()
    plt.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outpath}")

    # ── Item 3: emit the decoupling test to a TSV ────────────────────────────
    # panelC IS the GATA1-LFC-vs-ATAC-LFC decoupling test (distinct from the
    # motif-distance regression_summary.tsv). The PDF carried the numbers only
    # as an on-plot annotation; write them to a file so 5.6 can cite the
    # coefficient, p, and n from a source rather than reading them off a figure.
    # linregress.rvalue is Pearson r; r**2 is variance explained. Spearman
    # (sr, sp) is the rank correlation shown on the plot.
    _lr = stats.linregress(x, y)
    stats_path = outpath.replace(".pdf", "_stats.tsv")
    rows = [{
        "subset":           "all_overlapping",
        "n":                len(hits),
        "spearman_rho":     f"{sr:.6f}",
        "spearman_p":       f"{sp:.6e}",
        "pearson_r":        f"{_lr.rvalue:.6f}",
        "pearson_r2":       f"{_lr.rvalue**2:.6f}",
        "linreg_slope":     f"{_lr.slope:.6e}",
        "linreg_intercept": f"{_lr.intercept:.6e}",
        "linreg_p":         f"{_lr.pvalue:.6e}",
    }]
    for scl, grp in hits.groupby("subclass"):
        if len(grp) < 5:
            continue
        gx = grp["atac_lfc"].values.astype(float)
        gy = grp["g1_lfc"].values.astype(float)
        gsr, gsp = spearmanr(gx, gy)
        glr = stats.linregress(gx, gy)
        rows.append({
            "subset":           scl,
            "n":                len(grp),
            "spearman_rho":     f"{gsr:.6f}",
            "spearman_p":       f"{gsp:.6e}",
            "pearson_r":        f"{glr.rvalue:.6f}",
            "pearson_r2":       f"{glr.rvalue**2:.6f}",
            "linreg_slope":     f"{glr.slope:.6e}",
            "linreg_intercept": f"{glr.intercept:.6e}",
            "linreg_p":         f"{glr.pvalue:.6e}",
        })
    pd.DataFrame(rows).to_csv(stats_path, sep="\t", index=False)
    print(f"  Saved: {stats_path}  ({len(rows)} rows: overall + per-subclass)")


def panel_strand_orientation(dist_df: pd.DataFrame, lfc_df: pd.DataFrame,
                              lfc_thresh: float, pval_thresh: float,
                              outpath: str, title_suffix: str = ""):
    """Panel D: fraction of same-strand orientation at gained vs stable peaks."""
    gained_ids = set(lfc_df[(lfc_df["lfc"] >= lfc_thresh) &
                             (lfc_df["pval"] <= pval_thresh)]["peak_id"])
    stable_ids = set(lfc_df[~((lfc_df["lfc"].abs() >= lfc_thresh) &
                               (lfc_df["pval"] <= pval_thresh))]["peak_id"])

    records = []
    for pair_key in dist_df["pair"].unique():
        sub = dist_df[dist_df["pair"] == pair_key]
        for group_label, group_ids in [("gained", gained_ids),
                                        ("stable", stable_ids)]:
            grp = sub[sub["peak_id"].isin(group_ids)]
            if grp.empty:
                continue
            n_same  = (grp["orientation"] == "same").sum()
            n_total = len(grp)
            records.append({
                "pair":      pair_key,
                "group":     group_label,
                "frac_same": n_same / n_total,
                "n_total":   n_total,
            })
    if not records:
        return

    df_plot = pd.DataFrame(records)
    pairs_present = df_plot["pair"].unique()
    n_pairs = len(pairs_present)
    fig, axes = plt.subplots(1, n_pairs, figsize=(3.5 * n_pairs, 3.5), sharey=True)
    if n_pairs == 1:
        axes = [axes]

    for ax, pair_key in zip(axes, pairs_present):
        sub = df_plot[df_plot["pair"] == pair_key]
        groups = ["gained", "stable"]
        fracs  = [float(sub[sub["group"] == g]["frac_same"].values[0])
                  if g in sub["group"].values else 0.0
                  for g in groups]
        ns = [int(sub[sub["group"] == g]["n_total"].values[0])
              if g in sub["group"].values else 0
              for g in groups]
        colors = ["#d6604d", "#999999"]
        bars = ax.bar(groups, fracs, color=colors, edgecolor="white", width=0.5)
        for bar, n in zip(bars, ns):
            ax.text(bar.get_x() + bar.get_width() / 2,
                    bar.get_height() + 0.01,
                    f"n={n}", ha="center", va="bottom", fontsize=7)
        ax.set_ylim(0, 1.15)
        ax.set_ylabel("Fraction same-strand pairs", fontsize=8)
        ax.set_title(pair_key.replace("_", "-").upper(), fontsize=9, fontweight="bold")
        ax.axhline(0.5, color="#aaaaaa", lw=0.8, ls="--")
        ax.spines[["top", "right"]].set_visible(False)

    if title_suffix:
        fig.suptitle(title_suffix, fontsize=8, y=1.02)
    plt.tight_layout()
    plt.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outpath}")


def panel_wt_signal_vs_lfc(signal_df: pd.DataFrame, lfc_df: pd.DataFrame,
                            signal_label: str, subclass_col: str,
                            outpath: str, title_suffix: str = ""):
    """Panel E/F: WT signal (BCL11A or ATAC baseline) vs miniAID ATAC LFC."""
    merged = lfc_df[["peak_id", "lfc", subclass_col]].merge(
        signal_df[["peak_id", "mean_signal"]],
        on="peak_id", how="inner"
    )
    merged = merged[np.isfinite(merged["lfc"]) &
                    np.isfinite(merged["mean_signal"])].copy()
    if len(merged) < 5:
        print(f"  SKIP panel_wt_signal_vs_lfc ({signal_label}): < 5 peaks",
              file=sys.stderr)
        return

    fig, ax = plt.subplots(figsize=(4.5, 4))
    for subclass, grp in merged.groupby(subclass_col):
        color = SUBCLASS_COLORS.get(subclass, "#aaaaaa")
        ax.scatter(grp["mean_signal"], grp["lfc"],
                   c=color, s=12, alpha=0.5, linewidths=0)

    x = merged["mean_signal"].values.astype(float)
    y = merged["lfc"].values.astype(float)
    slope, intercept, *_ = stats.linregress(x, y)
    x_line = np.linspace(x.min(), x.max(), 200)
    ax.plot(x_line, slope * x_line + intercept,
            color="#333333", lw=1.5, ls="--", zorder=5)

    sr, sp = spearmanr(x, y)
    p_str = f"{sp:.2e}" if sp < 0.001 else f"{sp:.3f}"
    ax.text(0.97, 0.97,
            f"rho = {sr:.2f}\np = {p_str}\nn = {len(merged)}",
            transform=ax.transAxes, ha="right", va="top",
            fontsize=7, family="monospace",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.8))

    ax.axhline(0, color="#aaaaaa", lw=0.8, ls=":")
    ax.set_xlabel(f"WT {signal_label} signal (RPGC mean)", fontsize=9)
    ax.set_ylabel("ATAC log2FC (treated / untreated)", fontsize=9)
    ax.set_title(f"WT {signal_label} vs chromatin change" +
                 (f"\n{title_suffix}" if title_suffix else ""),
                 fontsize=9, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)

    handles = [mpatches.Patch(color=SUBCLASS_COLORS.get(s, "#aaaaaa"), label=s)
               for s in merged[subclass_col].unique()]
    ax.legend(handles=handles, fontsize=6, loc="upper right", framealpha=0.7)

    plt.tight_layout()
    plt.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outpath}")


def write_regression_summary(dist_df: pd.DataFrame, lfc_df: pd.DataFrame,
                               outpath: str):
    """Write a TSV of Spearman r, p, n for each motif pair."""
    rows = []
    for pair_key in dist_df["pair"].unique():
        sub = dist_df[dist_df["pair"] == pair_key].merge(
            lfc_df[["peak_id", "lfc"]], on="peak_id", how="inner")
        sub = sub[np.isfinite(sub["min_dist_bp"]) & np.isfinite(sub["lfc"])]
        if len(sub) < 5:
            continue
        x = sub["min_dist_bp"].values.astype(float)
        y = sub["lfc"].values.astype(float)
        sr, sp = spearmanr(x, y)
        slope, intercept, lr, lp, _ = stats.linregress(x, y)
        rows.append({
            "pair":         pair_key,
            "n_peaks":      len(sub),
            "spearman_r":   round(sr, 4),
            "spearman_p":   sp,
            "linreg_slope": round(slope, 6),
            "linreg_r2":    round(lr**2, 4),
            "linreg_p":     lp,
        })
    pd.DataFrame(rows).to_csv(outpath, sep="\t", index=False)
    print(f"  Saved: {outpath}")

# ---------------------------------------------------------------------------
# Per-universe processing
# ---------------------------------------------------------------------------

def process_universe(universe: str, args,
                     subclass_dict: dict,
                     wt_bcl11a_signal: pd.DataFrame,
                     wt_atac_signal: pd.DataFrame,
                     atac_deseq2: pd.DataFrame,
                     gata1_deseq2: pd.DataFrame):
    print(f"\n{'='*60}", flush=True)
    print(f"Universe: {universe}", flush=True)
    print(f"{'='*60}", flush=True)

    outdir = os.path.join(args.outdir, universe)
    os.makedirs(outdir, exist_ok=True)

    # Load FIMO hits for this universe.
    # Step 15 writes fimo.txt (older MEME) OR fimo.tsv, controlled by
    # FIMO_OUT_NAMES with fimo.txt FIRST. Hardcoding "fimo.tsv" here found
    # nothing when step 15 produced fimo.txt — which is exactly why the distance
    # panels and the atac_all_da / atac_gained universes came out empty even
    # though the ATAC/GATA1 panels (which don't use FIMO) were fine. Honour the
    # same name list, newest-first, and report which file was actually read.
    fimo_names = os.environ.get("FIMO_OUT_NAMES", "fimo.txt fimo.tsv").split()
    fimo_data = {}
    for motif in MOTIFS:
        run_dir = os.path.join(args.fimo_dir, f"{universe}_{motif}")
        fimo_path = None
        for _name in fimo_names:
            cand = os.path.join(run_dir, _name)
            if os.path.isfile(cand) and os.path.getsize(cand) > 0:
                fimo_path = cand
                break
        if fimo_path is None:
            tried = ", ".join(fimo_names)
            print(f"  WARNING: no FIMO output ({tried}) in {run_dir}",
                  file=sys.stderr)
            fimo_data[motif] = pd.DataFrame()
            continue
        fimo_data[motif] = load_fimo(fimo_path)
        print(f"  Loaded {len(fimo_data[motif])} {motif} hits "
              f"from {os.path.basename(fimo_path)}")

    # Build peak set for this universe from ATAC DESeq2
    if universe == "atac_consensus":
        peaks_df = atac_deseq2[["chr", "start", "end", "peak_id"]].drop_duplicates()
    elif universe == "atac_all_da":
        peaks_df = atac_deseq2[
            (atac_deseq2["lfc"].abs() >= args.lfc_thresh) &
            (atac_deseq2["pval"] <= args.pval_thresh)
        ][["chr", "start", "end", "peak_id"]].drop_duplicates()
    elif universe == "atac_gained":
        peaks_df = atac_deseq2[
            (atac_deseq2["lfc"] >= args.lfc_thresh) &
            (atac_deseq2["pval"] <= args.pval_thresh)
        ][["chr", "start", "end", "peak_id"]].drop_duplicates()
    else:
        print(f"  ERROR: unknown universe {universe}", file=sys.stderr)
        return

    # Convert start/end to plain int for bedtools
    peaks_df = peaks_df.copy()
    peaks_df["start"] = peaks_df["start"].astype(int)
    peaks_df["end"]   = peaks_df["end"].astype(int)

    print(f"  Peak universe size: {len(peaks_df)}")
    if peaks_df.empty:
        print(f"  SKIP {universe}: no peaks", file=sys.stderr)
        return

    # Assign FIMO hits to peaks
    assigned = {}
    for motif, fimo_df in fimo_data.items():
        if fimo_df.empty:
            assigned[motif] = pd.DataFrame()
            continue
        hit_peaks = assign_fimo_to_peaks(fimo_df, peaks_df)
        assigned[motif] = hit_peaks
        print(f"  {motif}: {len(hit_peaks)} hits assigned to peaks")

    # Compute inter-motif distances
    print("  Computing inter-motif distances...", flush=True)
    dist_df = compute_inter_motif_distances(assigned)
    print(f"  Distance pairs computed: {len(dist_df)}")

    if dist_df.empty:
        print(f"  SKIP {universe}: no distance pairs computed", file=sys.stderr)
        return

    # Assign WT subclasses to ATAC peaks
    lfc_df = atac_deseq2[["peak_id", "lfc", "pval"]].copy()
    # Assign WT subclasses via bedtools intersect — robust to coordinate
    # system differences between BED (0-based) and HOMER DESeq2 (1-based).
    lfc_df = atac_deseq2[["chr", "start", "end", "peak_id", "lfc", "pval"]].copy()
    lfc_df["start"] = lfc_df["start"].astype(int)
    lfc_df["end"]   = lfc_df["end"].astype(int)
    lfc_df["subclass"] = assign_subclass_by_intersect(lfc_df, subclass_dict)

    # Write tables
    dist_out = os.path.join(outdir, "distance_pairs.tsv")
    dist_df.merge(lfc_df, on="peak_id", how="left").to_csv(
        dist_out, sep="\t", index=False)
    print(f"  Saved: {dist_out}")

    reg_out = os.path.join(outdir, "regression_summary.tsv")
    write_regression_summary(dist_df, lfc_df, reg_out)

    # Panel A: BCL11A-GATA1 distance vs LFC
    panel_distance_vs_lfc(
        dist_df, lfc_df, pair=("bcl11a", "gata1"), subclass_col="subclass",
        outpath=os.path.join(outdir, "panelA_bcl11a_gata1_dist_vs_lfc.pdf"),
        title_suffix=universe.replace("_", " "),
    )

    # Panel B: secondary TF pairs
    for motif_a, motif_b in [("bcl11a", "nfya"), ("gata1", "nfya")]:
        panel_distance_vs_lfc(
            dist_df, lfc_df, pair=(motif_a, motif_b), subclass_col="subclass",
            outpath=os.path.join(outdir,
                f"panelB_{motif_a}_{motif_b}_dist_vs_lfc.pdf"),
            title_suffix=universe.replace("_", " "),
        )

    # Panel D: strand orientation
    panel_strand_orientation(
        dist_df, lfc_df,
        lfc_thresh=args.lfc_thresh, pval_thresh=args.pval_thresh,
        outpath=os.path.join(outdir, "panelD_strand_orientation.pdf"),
        title_suffix=universe.replace("_", " "),
    )

    # Panel E: WT BCL11A signal vs ATAC LFC
    if not wt_bcl11a_signal.empty:
        panel_wt_signal_vs_lfc(
            wt_bcl11a_signal, lfc_df,
            signal_label="BCL11A CUT&RUN", subclass_col="subclass",
            outpath=os.path.join(outdir, "panelE_wt_bcl11a_signal_vs_lfc.pdf"),
            title_suffix=universe.replace("_", " "),
        )

    # Panel F: WT ATAC baseline vs ATAC LFC
    if not wt_atac_signal.empty:
        panel_wt_signal_vs_lfc(
            wt_atac_signal, lfc_df,
            signal_label="ATAC baseline", subclass_col="subclass",
            outpath=os.path.join(outdir, "panelF_wt_atac_baseline_vs_lfc.pdf"),
            title_suffix=universe.replace("_", " "),
        )

    print(f"  Universe {universe}: done")

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    require_dir(args.fimo_dir,        "fimo-dir")
    require_file(args.deseq2_atac,    "deseq2-atac")
    require_file(args.deseq2_gata1,   "deseq2-gata1")
    require_dir(args.wt_subclass_dir, "wt-subclass-dir")
    require_file(args.wt_atac_consensus, "wt-atac-consensus")
    require_file(args.genome_sizes,   "genome-sizes")
    for bw in args.wt_bcl11a_bw:
        require_file(bw, f"wt-bcl11a-bw ({bw})")

    print("=== 23_distance_regression.py ===", flush=True)
    print(f"Output directory: {args.outdir}", flush=True)

    # Load HPC modules to override conda-shadowed binaries.
    # bedtools: conda version may have GLIBCXX mismatches on some nodes.
    # deeptools: uses a dedicated conda env under DEEPTOOLS_BIN, but the
    #            module load ensures the correct LD_LIBRARY_PATH is set.
    print("\nLoading tool modules...", flush=True)
    if args.bedtools_module:
        if not load_tool_module(args.bedtools_module, "bedtools"):
            print("  WARNING: bedtools module load failed — will attempt conda fallback",
                  file=sys.stderr)
    else:
        print("  --bedtools-module not set; using bedtools from PATH (may be conda)")

    if args.deeptools_module:
        if not load_tool_module(args.deeptools_module, "multiBigwigSummary"):
            print("  WARNING: deeptools module load failed — will use DEEPTOOLS_BIN if set",
                  file=sys.stderr)
    else:
        print("  --deeptools-module not set; using deeptools from DEEPTOOLS_BIN/PATH")

    # Load DESeq2 tables
    print("\nLoading DESeq2 tables...", flush=True)
    atac_deseq2  = load_deseq2(args.deseq2_atac, assay="atac")
    gata1_deseq2 = load_deseq2(args.deseq2_gata1, assay="gata1")
    print(f"  ATAC DESeq2:  {len(atac_deseq2)} peaks")
    print(f"  GATA1 DESeq2: {len(gata1_deseq2)} peaks")

    # Load WT subclass BEDs
    print("\nLoading WT subclass BEDs...", flush=True)
    subclass_dict = load_subclass_beds(args.wt_subclass_dir)
    print(f"  Found {len(subclass_dict)} subclass BEDs: {sorted(subclass_dict.keys())}")

    # Build DA peak BED for signal extraction
    da_bed_path = os.path.join(args.outdir, "_tmp_da_peaks.bed")
    da_peaks = atac_deseq2[
        (atac_deseq2["lfc"].abs() >= args.lfc_thresh) &
        (atac_deseq2["pval"] <= args.pval_thresh)
    ][["chr", "start", "end"]].drop_duplicates()
    da_peaks = da_peaks.copy()
    da_peaks["start"] = da_peaks["start"].astype(int)
    da_peaks["end"]   = da_peaks["end"].astype(int)
    da_peaks.to_csv(da_bed_path, sep="\t", header=False, index=False)

    deeptools_bin = os.environ.get("DEEPTOOLS_BIN", "")

    # WT BCL11A signal
    print("\nComputing WT BCL11A CUT&RUN signal...", flush=True)
    bcl11a_npz_da = os.path.join(args.outdir, "wt_bcl11a_signal_da.npz")
    bcl11a_tab_da = os.path.join(args.outdir, "wt_bcl11a_signal_da.tab")
    wt_bcl11a_signal_da = run_multibigwigsummary(
        args.wt_bcl11a_bw, da_bed_path,
        bcl11a_npz_da, bcl11a_tab_da, deeptools_bin
    )
    bcl11a_npz_c = os.path.join(args.outdir, "wt_bcl11a_signal_consensus.npz")
    bcl11a_tab_c = os.path.join(args.outdir, "wt_bcl11a_signal_consensus.tab")
    wt_bcl11a_signal_cons = run_multibigwigsummary(
        args.wt_bcl11a_bw, args.wt_atac_consensus,
        bcl11a_npz_c, bcl11a_tab_c, deeptools_bin
    )

    # WT ATAC baseline signal — auto-discover bigWigs alongside consensus BED
    print("\nComputing WT ATAC baseline signal...", flush=True)
    wt_atac_dir = os.path.dirname(os.path.abspath(args.wt_atac_consensus))
    wt_atac_bws = sorted([
        os.path.join(wt_atac_dir, f)
        for f in os.listdir(wt_atac_dir)
        if f.endswith(".all.RPGC.norm.bw")
    ]) if os.path.isdir(wt_atac_dir) else []
    if wt_atac_bws:
        print(f"  Found WT ATAC bigWigs: {[os.path.basename(b) for b in wt_atac_bws]}")
        atac_npz_da = os.path.join(args.outdir, "wt_atac_baseline_da.npz")
        atac_tab_da = os.path.join(args.outdir, "wt_atac_baseline_da.tab")
        wt_atac_signal_da = run_multibigwigsummary(
            wt_atac_bws, da_bed_path,
            atac_npz_da, atac_tab_da, deeptools_bin
        )
        atac_npz_c = os.path.join(args.outdir, "wt_atac_baseline_consensus.npz")
        atac_tab_c = os.path.join(args.outdir, "wt_atac_baseline_consensus.tab")
        wt_atac_signal_cons = run_multibigwigsummary(
            wt_atac_bws, args.wt_atac_consensus,
            atac_npz_c, atac_tab_c, deeptools_bin
        )
    else:
        print("  WARNING: no WT ATAC bigWigs found in same dir as consensus BED"
              " — Panel F will be skipped", file=sys.stderr)
        wt_atac_signal_da   = pd.DataFrame()
        wt_atac_signal_cons = pd.DataFrame()

    # Clean up temp BED
    if os.path.exists(da_bed_path):
        os.unlink(da_bed_path)

    # Signal map per universe
    signal_map = {
        "atac_consensus": (wt_bcl11a_signal_cons, wt_atac_signal_cons),
        "atac_all_da":    (wt_bcl11a_signal_da,   wt_atac_signal_da),
        "atac_gained":    (wt_bcl11a_signal_da,   wt_atac_signal_da),
    }

    for universe in UNIVERSES:
        wt_bcl11a_sig, wt_atac_sig = signal_map[universe]
        process_universe(
            universe=universe,
            args=args,
            subclass_dict=subclass_dict,
            wt_bcl11a_signal=wt_bcl11a_sig,
            wt_atac_signal=wt_atac_sig,
            atac_deseq2=atac_deseq2,
            gata1_deseq2=gata1_deseq2,
        )


    # Panel C: GATA1-ChIP LFC vs ATAC LFC at spatially co-occupied peaks.
    # Run once at top level — this is an assay-pair comparison, not
    # universe-specific. ATAC and GATA1 peaks have different coordinates
    # so we use bedtools intersect rather than peak_id string matching.
    print("\nGenerating Panel C (GATA1 vs ATAC LFC)...", flush=True)

    # Full universe: all ATAC peaks overlapping any GATA1 ChIP peak
    panel_gata1_vs_atac_lfc(
        atac_deseq2=atac_deseq2,
        gata1_deseq2=gata1_deseq2,
        subclass_paths=subclass_dict,
        outpath=os.path.join(args.outdir, "panelC_gata1_lfc_vs_atac_lfc_full.pdf"),
        title_suffix="all ATAC peaks",
    )

    # Gained-only: restrict ATAC side to gained DA peaks
    # Filters atac_deseq2 to LFC >= thresh before bedtools intersect
    atac_gained = atac_deseq2[
        (atac_deseq2["lfc"] >= args.lfc_thresh) &
        (atac_deseq2["pval"] <= args.pval_thresh)
    ].copy()
    panel_gata1_vs_atac_lfc(
        atac_deseq2=atac_gained,
        gata1_deseq2=gata1_deseq2,
        subclass_paths=subclass_dict,
        outpath=os.path.join(args.outdir, "panelC_gata1_lfc_vs_atac_lfc_gained.pdf"),
        title_suffix="gained ATAC peaks only",
        xlim_tight=True,
    )

    # Note on atac_gained vs atac_all_da identity:
    # If the FIMO scan was run on the gained-only peak set, all peaks in that
    # set that have co-occurring motifs will also be in the all_da set
    # (since all gained peaks are DA by definition). The two universes will
    # produce identical distance plots when virtually all DA peaks with
    # co-occurring motifs are gained rather than lost — which is itself
    # biologically meaningful (BCL11A-GATA1 co-occupied sites are predominantly
    # gained upon BCL11A depletion, consistent with competitive repression).

    print("\n=== 23_distance_regression.py: complete ===", flush=True)


if __name__ == "__main__":
    main()
