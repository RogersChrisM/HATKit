#!/usr/bin/env python3
"""
fig5B_metaplot.py -- Standalone metaplot of WT BCL11A CUT&RUN signal at
                     canonical, cryptic, and random-background regions.

Carved out of fig5_cryptic.py (Panel 5B). The cryptic region set is supplied
directly via --cryptic-bed, so a broader cryptic set can be swapped in without
re-running the upstream funnel filtering. Canonical and background groups are
preserved.

Pipeline:
  1. Build a random accessible background from the ATAC consensus peak set(s),
     excluding any region that OVERLAPS a cryptic or canonical peak (plus any
     additional --exclude-bed sets).
  2. (optional) Subsample canonical peaks to a fixed n for group-size balance.
  3. computeMatrix (reference-point, peak center) of the WT BCL11A CUT&RUN
     bigWig over: canonical | cryptic | background.
  4. Plot three overlapping mean +/- SEM profiles.
  5. Write the per-group mean/SEM profiles to TSV for replotting.

Region-set order is fixed (canonical, cryptic, background) so colors/labels
in the matrix line up with the plot.

Usage:
  python fig5B_metaplot.py \
    --cryptic-bed        <cryptic.bed> \
    --canonical-peaks    <BCL11A_wt_consensus.bed> \
    --atac-consensus     <untreated_atac_consensus.bed> \
    --bcl11a-bw          <BCL11A_wt_consensus.bw> \
    --outdir             <output_directory> \
    [--exclude-bed  <treated_consensus.bed> <gained_peaks.bed> ...] \
    [--exclude-slop          0]     # bp padding on exclusion intervals \
    [--n-random-bg        5000] \
    [--subsample-canonical   0]     # 0 = use all canonical peaks \
    [--heatmap-window     2000] \
    [--bin-size           None]     # None = computeMatrix default \
    [--skip-zeros]                  # off by default (see note) \
    [--ymin               None]     # e.g. 0 to anchor the y-axis at zero \
    [--threads           max/2] \
    [--deeptools-module  deeptools/3.5.4]   # "" to skip module load \
    [--no-title]

Outputs (in --outdir):
  fig5B_bg_random.bed              <- random background regions
  fig5B_canonical_subN.bed         <- only if --subsample-canonical > 0
  fig5B_matrix.gz                  <- computeMatrix output (3 region sets)
  fig5B_metaplot.png               <- overlapping CUT&RUN metaplot
  fig5B_metaplot_profiles.tsv      <- per-group mean/SEM profiles

Background composition:
  The background pool should normally be the UNTREATED (control) ATAC consensus
  only. Treated consensus contains depletion-gained sites -- including
  BCL11A-repressed regions that did not survive the cryptic-set filters -- which
  would seed the null with the very biology the panel is testing. Untreated-only
  regions are open despite BCL11A being present, i.e. by construction not
  BCL11A-repressed, which is the intended null.

  Note this is an ACCESSIBILITY-MATCHED background, not a neutral-genome
  background: open chromatin carries elevated CUT&RUN signal on its own, so a
  modest center bump in the background trace is expected and is not evidence of
  contamination.

Exclusion semantics:
  Exclusion is by coordinate OVERLAP (BED half-open), not exact-coordinate
  match. Peak boundaries are not shared across assay coordinate spaces, so an
  exact-tuple match silently fails to exclude anything and lets canonical
  BCL11A sites leak into the background. Per-file drop counts are reported so
  the exclusion can be verified empirically rather than assumed.

Note on --skip-zeros:
  computeMatrix --skipZeros drops regions whose signal is zero across all bins.
  With a single CUT&RUN bigWig this preferentially removes flat cryptic/background
  regions -- i.e. exactly the regions whose flatness is the point of this panel --
  and biases their group means upward. It is therefore OFF by default here, unlike
  the original Panel 5B heatmap. Enable it only if you have a specific reason.
"""

# First version created: 2026-06-23
# Revised: overlap-based exclusion; untreated-only background guidance

import argparse
import bisect
import gzip
import json
import os
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Global style
matplotlib.rcParams.update({
    "font.size":        8,
    "axes.titlesize":   8,
    "axes.labelsize":   8,
    "xtick.labelsize":  7,
    "ytick.labelsize":  7,
    "legend.fontsize":  7,
    "figure.dpi":     300,
    "savefig.dpi":    300,
})

# bigWig / bigBed magic numbers (little- and big-endian), used to catch a
# binary track file passed where a BED was expected.
_BINARY_MAGIC = (
    b"\x26\xfc\x8f\x88", b"\x88\x8f\xfc\x26",   # bigWig
    b"\x87\x89\xf2\xeb", b"\xeb\xf2\x89\x87",   # bigBed
    b"\x1f\x8b",                                 # gzip
)


# =============================================================================
# Helpers
# =============================================================================

def info(msg): print(f"[INFO] {msg}")
def warn(msg): print(f"[WARNING] {msg}", file=sys.stderr)
def die(msg):  print(f"[ERROR] {msg}", file=sys.stderr); sys.exit(1)


def run_cmd(label, cmd):
    """Run a shell command via subprocess, die on failure."""
    info(f"Running {label}...")
    info(f"  Command: {cmd}")
    result = subprocess.run(
        cmd, shell=True, executable="/bin/bash",
        capture_output=True, text=True,
    )
    if result.stdout:
        print(result.stdout)
    if result.stderr:
        print(result.stderr, file=sys.stderr)
    if result.returncode != 0:
        die(f"{label} failed with exit code {result.returncode}.")
    info(f"{label} complete.")


def deeptools_prefix(module: str) -> str:
    """Return 'module load <module> && ' or '' if module is empty."""
    return f"module load {module} && " if module else ""


def assert_text_bed(path: str, flag: str) -> None:
    """
    Fail early and legibly if a binary track file (bigWig/bigBed/gzip) is passed
    where a plain-text BED is expected.
    """
    with open(path, "rb") as fh:
        head = fh.read(4)
    for magic in _BINARY_MAGIC:
        if head.startswith(magic):
            die(f"{flag}: {path} looks like a binary track file "
                f"(bigWig/bigBed/gzip), not a text BED. "
                f"This flag wants a peak BED file.")


def _read_bed_intervals(path):
    """Yield (chrom, start, end, raw_line) for valid BED3+ rows."""
    with open(path) as f:
        for line in f:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            try:
                yield parts[0], int(parts[1]), int(parts[2]), line
            except ValueError:
                continue


# =============================================================================
# Coordinate-overlap exclusion
# =============================================================================

def build_interval_index(bed_files, slop: int = 0):
    """
    Build a per-chromosome index of merged, sorted intervals from one or more
    BED files, optionally padded by `slop` bp on each side.

    Returns {chrom: (starts_list, ends_list)} with non-overlapping intervals
    sorted by start, suitable for bisect-based overlap queries.
    """
    raw = {}
    for bf in bed_files:
        if not bf or not os.path.isfile(bf):
            continue
        for chrom, start, end, _ in _read_bed_intervals(bf):
            s = max(0, start - slop)
            e = end + slop
            raw.setdefault(chrom, []).append((s, e))

    index = {}
    for chrom, ivs in raw.items():
        ivs.sort()
        merged = []
        cur_s, cur_e = ivs[0]
        for s, e in ivs[1:]:
            if s <= cur_e:                 # touching or overlapping -> merge
                cur_e = max(cur_e, e)
            else:
                merged.append((cur_s, cur_e))
                cur_s, cur_e = s, e
        merged.append((cur_s, cur_e))
        index[chrom] = ([m[0] for m in merged], [m[1] for m in merged])
    return index


def overlaps_index(index, chrom: str, start: int, end: int) -> bool:
    """
    True if [start, end) overlaps any interval in the index for `chrom`.
    Intervals in the index are merged and sorted, so only the last interval
    starting at or before `end` can overlap.
    """
    entry = index.get(chrom)
    if not entry:
        return False
    starts, ends = entry
    # bisect_left (not _right): an interval starting exactly at `end` does not
    # overlap under half-open BED semantics.
    i = bisect.bisect_left(starts, end) - 1
    return i >= 0 and ends[i] > start


# =============================================================================
# Region-set construction
# =============================================================================

def subsample_peaks(input_bed: str, outpath: str,
                    n_sample: int, seed: int = 42) -> str:
    """
    Randomly subsample peaks from a BED file to n_sample rows. Useful only if
    you want the canonical group size to match background; for a metaplot the
    full canonical set generally gives a more robust mean.
    Returns path to output BED file.
    """
    peaks = [raw for _, _, _, raw in _read_bed_intervals(input_bed)]
    rng = np.random.default_rng(seed)
    n = min(n_sample, len(peaks))
    idx = rng.choice(len(peaks), n, replace=False)
    with open(outpath, "w") as f:
        for i in idx:
            f.write(peaks[i])
    info(f"  Subsampled {n} of {len(peaks)} canonical peaks -> {outpath}")
    return outpath


def generate_random_background(atac_consensus_files, exclude_specs, outpath: str,
                               n_random: int = 5000, slop: int = 0,
                               seed: int = 42) -> str:
    """
    Sample random accessible regions from the ATAC consensus peak set(s),
    excluding any region that OVERLAPS an interval in the exclusion sets.

    atac_consensus_files : list of BED paths (pooled, de-duplicated)
    exclude_specs        : list of (label, bed_path) pairs; each is applied and
                           its individual drop count reported

    Returns path to output BED file.
    """
    info("Generating random background regions from ATAC consensus...")

    # Pool + dedupe consensus intervals
    peaks, seen = [], set()
    for cf in atac_consensus_files:
        for chrom, start, end, _ in _read_bed_intervals(cf):
            key = (chrom, start, end)
            if key not in seen:
                seen.add(key)
                peaks.append(key)
    info(f"  Pooled {len(peaks)} unique consensus intervals "
         f"from {len(atac_consensus_files)} file(s).")

    if not peaks:
        die("ATAC consensus pool is empty -- check the --atac-consensus files.")

    # Report per-exclusion-set drop counts, then apply all of them together.
    # Counts are reported independently so overlapping exclusion sets do not
    # mask one another; they will not sum to the combined total.
    for label, bed in exclude_specs:
        if not bed or not os.path.isfile(bed):
            warn(f"  Exclusion set '{label}' not found ({bed}) -- skipped.")
            continue
        idx = build_interval_index([bed], slop=slop)
        n_hit = sum(1 for c, s, e in peaks if overlaps_index(idx, c, s, e))
        pct = 100.0 * n_hit / len(peaks)
        info(f"  Exclusion '{label}': {n_hit} consensus intervals overlap "
             f"({pct:.2f}% of pool)")
        if n_hit == 0:
            warn(f"  Exclusion '{label}' removed nothing. Check chromosome "
                 f"naming (chr1 vs 1) and that this is the intended file.")

    combined = build_interval_index([b for _, b in exclude_specs], slop=slop)
    eligible = [p for p in peaks if not overlaps_index(combined, *p)]
    info(f"  Eligible after all exclusions: {len(eligible)} "
         f"({len(peaks) - len(eligible)} removed)")

    if not eligible:
        die("No eligible background regions after exclusion. "
            "Check ATAC consensus / exclusion BED coordinates.")
    if len(eligible) < n_random:
        warn(f"  Only {len(eligible)} eligible regions available; "
             f"requested {n_random}.")

    rng = np.random.default_rng(seed)
    n_sample = min(n_random, len(eligible))
    idx = rng.choice(len(eligible), n_sample, replace=False)
    sampled = sorted(eligible[i] for i in idx)

    with open(outpath, "w") as f:
        for chrom, start, end in sampled:
            f.write(f"{chrom}\t{start}\t{end}\t.\t0\t.\n")

    info(f"  Sampled {n_sample} background regions -> {outpath}")
    return outpath


# =============================================================================
# computeMatrix
# =============================================================================

def run_compute_matrix(bcl11a_bw: str, region_beds, matrix_path: str,
                       window: int = 2000, bin_size=None, skip_zeros: bool = False,
                       threads: str = "max/2",
                       deeptools_module: str = "deeptools/3.5.4") -> None:
    """
    computeMatrix reference-point (peak center) of the WT BCL11A CUT&RUN bigWig
    over the ordered list of region BEDs (canonical, cryptic, background).
    """
    bin_arg  = f"  --binSize {bin_size}" if bin_size else ""
    zero_arg = "  --skipZeros" if skip_zeros else ""
    regions  = " ".join(region_beds)

    compute_cmd = (
        f"{deeptools_prefix(deeptools_module)}"
        f"computeMatrix reference-point"
        f"  --referencePoint center"
        f"  -S {bcl11a_bw}"
        f"  -R {regions}"
        f"  -b {window} -a {window}"
        f"{bin_arg}"
        f"{zero_arg}"
        f"  -o {matrix_path}"
        f"  -p {threads}"
    )
    run_cmd("computeMatrix (Panel 5B)", compute_cmd)


# =============================================================================
# Metaplot
# =============================================================================

def plot_metaplot_from_matrix(matrix_path: str, png_path: str, tsv_path: str,
                              region_labels, window: int = 2000,
                              ymin=None, show_title: bool = True) -> None:
    """
    Read the computeMatrix output and plot WT BCL11A CUT&RUN signal as
    overlapping mean +/- SEM lines, one per region group, in matrix order.
    Also writes the per-group profiles to TSV.
    """
    if not os.path.isfile(matrix_path):
        warn(f"Matrix not found: {matrix_path} -- skipping metaplot.")
        return

    # Style per region group (order: canonical, cryptic, background)
    pos_colors = ["#0072B2", "#D55E00", "#999999", "#CC79A7"]  # Okabe-Ito
    pos_lws    = [2.0, 1.8, 1.2, 1.0]
    # ETD: color is never the sole carrier. cryptic (dashed) vs background (dotted)
    # must separate the two near-overlapping curves that are the load-bearing contrast.
    pos_styles = ["-", "--", ":", "-."]

    info(f"  Reading matrix: {matrix_path}")
    with gzip.open(matrix_path, "rt") as f:
        header_line = f.readline().strip()
        if not header_line.startswith("@"):
            die(f"Unexpected matrix format in {matrix_path}")
        header = json.loads(header_line[1:])

        rows = []
        for line in f:
            parts = line.rstrip("\n").split("\t")
            values = parts[6:]  # cols 0-5 are BED fields; signal starts at 6
            rows.append([float(v) if v != "nan" else np.nan for v in values])

    mat = np.array(rows, dtype=float)
    n_samples = len(header.get("sample_labels", [1])) or 1
    n_bins = mat.shape[1] // n_samples
    x = np.linspace(-window / 1000.0, window / 1000.0, n_bins)

    # Single bigWig (BCL11A CUT&RUN); multiple region groups
    group_boundaries = header.get("group_boundaries", [0, mat.shape[0]])
    group_labels_hdr = header.get("group_labels", [])

    fig, ax = plt.subplots(figsize=(4.5, 4.44))

    tsv_cols = {"position_kb": x}
    for i in range(len(group_boundaries) - 1):
        start, end = group_boundaries[i], group_boundaries[i + 1]
        group_mat = mat[start:end, :n_bins]

        mean_profile = np.nanmean(group_mat, axis=0)
        sem_profile = (np.nanstd(group_mat, axis=0) /
                       np.sqrt(np.sum(~np.isnan(group_mat), axis=0).clip(min=1)))

        color = pos_colors[i] if i < len(pos_colors) else "#888888"
        lw    = pos_lws[i] if i < len(pos_lws) else 1.2
        style = pos_styles[i] if i < len(pos_styles) else "-"
        # Prefer caller-supplied labels, fall back to matrix header
        if i < len(region_labels):
            base_label = region_labels[i]
        elif i < len(group_labels_hdr):
            base_label = group_labels_hdr[i]
        else:
            base_label = f"Group {i + 1}"

        ax.plot(x, mean_profile, color=color, linewidth=lw, linestyle=style,
                label=f"{base_label} (n={end - start})", zorder=3)
        ax.fill_between(x, mean_profile - sem_profile, mean_profile + sem_profile,
                        color=color, alpha=0.15, zorder=2)

        safe = base_label.lower().replace(" ", "_")
        tsv_cols[f"{safe}_mean"] = mean_profile
        tsv_cols[f"{safe}_sem"]  = sem_profile

    ax.axvline(0, linestyle="--", color="black", linewidth=0.8, zorder=1)
    ax.set_xlabel("Distance from peak center (kb)", fontsize=8)
    ax.set_ylabel("WT BCL11A CUT&RUN mean signal", fontsize=8)
    ax.set_xlim(-window / 1000.0, window / 1000.0)
    if ymin is not None:
        ax.set_ylim(bottom=ymin)
    ax.legend(frameon=False, fontsize=7, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)

    if show_title:
        ax.set_title(
            "WT BCL11A CUT&RUN signal at canonical, cryptic and background sites",
            fontsize=8,
        )

    plt.tight_layout()
    plt.savefig(png_path, dpi=300)
    plt.close(fig)
    info(f"Saved CUT&RUN metaplot -> {png_path}")

    # Write profiles for replotting
    with open(tsv_path, "w") as f:
        f.write("\t".join(tsv_cols.keys()) + "\n")
        for r in range(n_bins):
            f.write("\t".join(f"{tsv_cols[k][r]:.6g}" for k in tsv_cols) + "\n")
    info(f"Saved metaplot profiles -> {tsv_path}")


# =============================================================================
# Argument parsing
# =============================================================================

def parse_args():
    ap = argparse.ArgumentParser(
        description="Standalone Figure 5B metaplot: WT BCL11A CUT&RUN at "
                    "canonical, cryptic, and random-background regions."
    )
    # Required
    ap.add_argument("--cryptic-bed", default=os.environ.get("CRYPTIC_BED"),
                    help="Cryptic BCL11A peaks BED used to build the metaplot "
                         "(env: CRYPTIC_BED)")
    ap.add_argument("--canonical-peaks", required=True,
                    help="WT BCL11A CUT&RUN consensus peaks BED (canonical group)")
    ap.add_argument("--atac-consensus", required=True, nargs="+",
                    help="ATAC consensus peak BED(s) to pool for the random "
                         "background. Normally the UNTREATED consensus only.")
    ap.add_argument("--bcl11a-bw", required=True,
                    help="WT BCL11A CUT&RUN mean bigWig (signal track)")

    # Background exclusion
    ap.add_argument("--exclude-bed", nargs="+", default=[],
                    help="Additional BED(s) whose overlapping regions are removed "
                         "from the background pool (e.g. treated consensus, "
                         "all ATAC-gained peaks)")
    ap.add_argument("--exclude-slop", type=int, default=0,
                    help="Pad exclusion intervals by this many bp on each side "
                         "before testing overlap (default: 0)")

    # Region-set sizing
    ap.add_argument("--n-random-bg", type=int, default=5000,
                    help="Number of random background regions (default: 5000)")
    ap.add_argument("--subsample-canonical", type=int, default=0,
                    help="Subsample canonical peaks to this n; 0 = use all "
                         "(default: 0)")
    ap.add_argument("--seed", type=int, default=42,
                    help="RNG seed for background/canonical sampling (default: 42)")
    ap.add_argument("--chrom-sizes", default=os.environ.get("HG19_CHROM_SIZES"),
                    help="genome sizes for the WT-closed empty-floor shuffle")
    ap.add_argument("--blacklist", default=os.environ.get("HG19_BLACKLIST"),
                    help="blacklist to exclude from the empty-floor shuffle")
    ap.add_argument("--no-empty-floor", action="store_true", default=False,
                    help="skip the 4th (WT-closed empty floor) trace")

    # computeMatrix / plotting
    ap.add_argument("--heatmap-window", type=int, default=2000,
                    help="Bases up/downstream of peak center (default: 2000)")
    ap.add_argument("--bin-size", type=int, default=None,
                    help="computeMatrix --binSize; default uses deeptools default")
    ap.add_argument("--skip-zeros", action="store_true", default=False,
                    help="Pass --skipZeros to computeMatrix (off by default; "
                         "see header note)")
    ap.add_argument("--ymin", type=float, default=None,
                    help="Anchor the y-axis at this value (e.g. 0); "
                         "default autoscales")
    ap.add_argument("--threads", default="max/2",
                    help="computeMatrix -p value (default: max/2)")
    ap.add_argument("--deeptools-module", default="deeptools/3.5.4",
                    help="Lmod module to load; empty string skips module load")
    ap.add_argument("--no-title", action="store_true", default=False)

    ap.add_argument("--outdir", default="fig5B_output")
    return ap.parse_args()


# =============================================================================
# Main
# =============================================================================

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # Validate inputs
    for label, path in [
        ("--cryptic-bed",     args.cryptic_bed),
        ("--canonical-peaks", args.canonical_peaks),
        ("--bcl11a-bw",       args.bcl11a_bw),
    ]:
        if not os.path.isfile(path):
            die(f"{label}: file not found: {path}")
    assert_text_bed(args.cryptic_bed, "--cryptic-bed")
    assert_text_bed(args.canonical_peaks, "--canonical-peaks")

    for cf in args.atac_consensus:
        if not os.path.isfile(cf):
            die(f"--atac-consensus: file not found: {cf}")
        assert_text_bed(cf, "--atac-consensus")
    for xf in args.exclude_bed:
        if not os.path.isfile(xf):
            die(f"--exclude-bed: file not found: {xf}")
        assert_text_bed(xf, "--exclude-bed")

    if len(args.atac_consensus) > 1:
        warn("More than one --atac-consensus file supplied. The background "
             "should normally be the untreated consensus only; pooling in the "
             "treated consensus seeds the null with depletion-gained sites.")

    # 1. Random background (overlap-based exclusion)
    exclude_specs = [("cryptic", args.cryptic_bed),
                     ("canonical", args.canonical_peaks)]
    exclude_specs += [(f"user:{os.path.basename(x)}", x) for x in args.exclude_bed]

    bg_bed = generate_random_background(
        atac_consensus_files = args.atac_consensus,
        exclude_specs        = exclude_specs,
        outpath              = os.path.join(args.outdir, "fig5B_bg_random.bed"),
        n_random             = args.n_random_bg,
        slop                 = args.exclude_slop,
        seed                 = args.seed,
    )

    # 2. Canonical (subsample only if requested)
    if args.subsample_canonical and args.subsample_canonical > 0:
        canonical_bed = subsample_peaks(
            input_bed = args.canonical_peaks,
            outpath   = os.path.join(
                args.outdir, f"fig5B_canonical_sub{args.subsample_canonical}.bed"),
            n_sample  = args.subsample_canonical,
            seed      = args.seed,
        )
    else:
        canonical_bed = args.canonical_peaks
        info("Using all canonical peaks (no subsampling).")

    # 2b. WT-closed empty floor: shuffle the background into chromatin OUTSIDE the
    #     accessible consensus + blacklist -> a flat "empty" baseline (docx ~1.14).
    #     Written to a shared path so step 05b reuses the identical floor.
    floor_bed = None
    if not args.no_empty_floor:
        if not args.chrom_sizes:
            warn("--chrom-sizes not set; skipping empty-floor trace.")
        else:
            floor_bed = os.path.join(args.outdir, "fig5B_empty_floor.bed")
            excl = floor_bed + ".excl"
            with open(excl, "w") as fh:
                for b in list(args.atac_consensus) + ([args.blacklist] if args.blacklist else []):
                    subprocess.run(["cut", "-f1-3", b], stdout=fh, check=True)
            run_cmd("empty-floor shuffle (WT-closed)",
                    f"bedtools shuffle -i {bg_bed} -g {args.chrom_sizes} "
                    f"-excl {excl} -noOverlapping -seed {args.seed} "
                    f"| sort -k1,1 -k2,2n > {floor_bed}")
            os.remove(excl)
            info(f"Empty floor: {sum(1 for _ in open(floor_bed))} WT-closed regions")

    # 3. computeMatrix over canonical | cryptic | background [| empty floor]
    region_beds   = [canonical_bed, args.cryptic_bed, bg_bed]
    region_labels = ["Canonical", "Cryptic", "Background"]
    if floor_bed:
        region_beds.append(floor_bed)
        region_labels.append("Empty floor")
    matrix_path   = os.path.join(args.outdir, "fig5B_matrix.gz")

    run_compute_matrix(
        bcl11a_bw        = args.bcl11a_bw,
        region_beds      = region_beds,
        matrix_path      = matrix_path,
        window           = args.heatmap_window,
        bin_size         = args.bin_size,
        skip_zeros       = args.skip_zeros,
        threads          = args.threads,
        deeptools_module = args.deeptools_module,
    )

    # 4. + 5. Metaplot + profiles TSV
    plot_metaplot_from_matrix(
        matrix_path   = matrix_path,
        png_path      = os.path.join(args.outdir, "fig5B_metaplot.png"),
        tsv_path      = os.path.join(args.outdir, "fig5B_metaplot_profiles.tsv"),
        region_labels = region_labels,
        window        = args.heatmap_window,
        ymin          = args.ymin,
        show_title    = not args.no_title,
    )

    print("\n" + "=" * 56)
    print("Figure 5B metaplot complete.")
    print(f"  Output directory : {args.outdir}/")
    print("  fig5B_bg_random.bed")
    print("  fig5B_matrix.gz")
    print("  fig5B_metaplot.png")
    print("  fig5B_metaplot_profiles.tsv")
    print("=" * 56)


if __name__ == "__main__":
    main()
