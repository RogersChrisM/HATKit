#!/usr/bin/env python3
"""
annotate_chrombpnet.py

For each region in a chromBPNet *_500bp_delta.json:
  1. Writes a TSV matrix (4 rows x N cols, rows = A/C/G/T, cols = positions)
  2. Generates a PDF plot of the observed-base ISM delta with motif hits shaded
  3. Writes a BED file of all motif occurrences across all regions

Usage:
    python3 annotate_chrombpnet.py \\
        --json treated_14_atac_up_500bp_delta.json \\
        --outdir out_treated_14 \\
        --motif "TG[AG]CCA"

    # Process multiple JSONs in one go:
    for f in *_500bp_delta.json; do
        python3 annotate_chrombpnet.py --json "$f" --outdir "${f%.json}_annotated"
    done
"""

import argparse
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--json",
                   default=os.environ.get("TREATED_JSON_89"), required=False,
                   help="Path to *_500bp_delta.json produced by chromBPNet ISM")
    p.add_argument("--outdir", required=True,
                   help="Output directory (created if absent)")
    p.add_argument("--motif", default="TG[AG]CCA",
                   help="Regex motif to highlight (default: TG[AG]CCA = BCL11A)")
    p.add_argument("--both-strands", action="store_true",
                   help="Also scan reverse complement for motif hits")
    p.add_argument("--no-tsv", action="store_true",
                   help="Skip TSV matrix output")
    p.add_argument("--no-pdf", action="store_true",
                   help="Skip PDF plot output")
    p.add_argument("--no-bed", action="store_true",
                   help="Skip BED output")
    p.add_argument("--figwidth", type=float, default=14.0,
                   help="Figure width in inches (default: 14)")
    p.add_argument("--figheight", type=float, default=3.0,
                   help="Figure height in inches (default: 3)")
    return p.parse_args()

# ---------------------------------------------------------------------------
# Sequence utilities
# ---------------------------------------------------------------------------

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")

def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]

def find_motif_hits(seq: str, motif_re, both_strands: bool = True):
    """
    Return list of (start, end, strand) for all non-overlapping motif hits.
    Coordinates are 0-based, half-open [start, end).
    """
    hits = []
    for m in motif_re.finditer(seq):
        hits.append((m.start(), m.end(), "+"))
    if both_strands:
        rc = revcomp(seq)
        rc_len = len(rc)
        for m in motif_re.finditer(rc):
            # Convert RC coords back to forward strand coords
            fwd_end   = rc_len - m.start()
            fwd_start = rc_len - m.end()
            hits.append((fwd_start, fwd_end, "-"))
    return sorted(hits, key=lambda x: x[0])

# ---------------------------------------------------------------------------
# Matrix extraction
# ---------------------------------------------------------------------------

BASES = ["A", "C", "G", "T"]

def build_matrix(val: dict) -> np.ndarray:
    """
    Build a 4 x N numpy array from the mutant dict.
    Row order: A, C, G, T.
    """
    arrays = [np.array(val["mutant"][b], dtype=float) for b in BASES]
    return np.vstack(arrays)          # shape (4, N)

def observed_track(seq: str, matrix: np.ndarray) -> np.ndarray:
    """
    Extract the ISM delta for the *observed* base at each position.
    This is what chromBPNet would store in the per-base bigWig track.
    """
    base_idx = {b: i for i, b in enumerate(BASES)}
    track = np.zeros(matrix.shape[1])
    for pos, base in enumerate(seq.upper()):
        if base in base_idx:
            track[pos] = matrix[base_idx[base], pos]
        # N or other ambiguous bases stay 0
    return track

# ---------------------------------------------------------------------------
# TSV writer
# ---------------------------------------------------------------------------

def _chunked_seq_header(seq: str, region_key: str, chunk: int = 50) -> str:
    """
    Build two comment lines for the TSV header:
      # region: chr7:28203535-28204035
      # ref: AAAAG...TATTAC TGGCC...        (sequence chunked every `chunk` bases)
      #      0               50              (ruler showing chunk start positions)

    These lines are pure comments (prefix '#') so pd.read_csv(..., comment='#')
    ignores them cleanly. The data matrix below is left completely raw.
    """
    seq = seq.upper()
    n = len(seq)

    # Build chunked sequence string
    chunks = [seq[i:i + chunk] for i in range(0, n, chunk)]
    seq_line = " ".join(chunks)

    # Build ruler: position label left-justified within each chunk-width field
    # Each chunk occupies `chunk` chars + 1 space separator
    ruler_parts = []
    for i, c in enumerate(chunks):
        label = str(i * chunk)
        # Pad label to width of this chunk (last chunk may be shorter)
        field_width = len(c)
        ruler_parts.append(label.ljust(field_width))
    ruler_line = " ".join(ruler_parts)

    lines = [
        f"# region: {region_key}",
        f"# ref: {seq_line}",
        f"#      {ruler_line}",
    ]
    return "\n".join(lines) + "\n"


def write_tsv(matrix: np.ndarray, seq: str, region_key: str,
              outpath: Path, chunk: int = 50):
    """
    Write a TSV matrix (4 x N, rows = A/C/G/T, cols = positions).

    Format:
      - Comment header: region key, chunked reference sequence, position ruler
      - Column header row: 'base' + tab-separated position indices
      - Data rows: one per base (A, C, G, T), raw floats, no extra characters
    
    Load cleanly in pandas with:
      pd.read_csv('file.tsv', sep='\\t', comment='#', index_col=0)
    """
    n = matrix.shape[1]
    with open(outpath, "w") as fh:
        # Comment header — chunked sequence + ruler for manual inspection
        fh.write(_chunked_seq_header(seq, region_key, chunk=chunk))
        # Column header
        fh.write("base\t" + "\t".join(str(i) for i in range(n)) + "\n")
        # Data rows — raw floats only, no extra characters
        for i, b in enumerate(BASES):
            row = "\t".join(f"{v:.6f}" for v in matrix[i])
            fh.write(f"{b}\t{row}\n")

# ---------------------------------------------------------------------------
# Plot helpers
# ---------------------------------------------------------------------------

MOTIF_COLORS = {"+": "#E63946", "-": "#457B9D"}   # red fwd, blue rev
BASE_COLORS  = {"A": "#1f77b4", "C": "#ff7f0e", "G": "#2ca02c", "T": "#d62728"}

def _x_ticks(ax, n, genomic_positions, chrom, tick_step=10):
    """Shared x-axis: position index + reference base label every tick_step bp."""
    tick_idx = np.arange(0, n, tick_step)
    ax.set_xticks(tick_idx + 1)          # 1-based like the notebook
    ax.set_xticklabels(
        [f"{genomic_positions[i]:,}" for i in tick_idx],
        rotation=90, fontsize=6
    )
    ax.set_xlabel(f"{chrom} position", fontsize=8)
    ax.set_xlim(1, n)

def _shade_motifs(ax, hits, motif, legend_handles):
    """Shade motif hit windows and collect legend entries. x is 1-based."""
    for (hit_start, hit_end, strand) in hits:
        fc = MOTIF_COLORS[strand]
        # +1 because scatter x is 1-based
        ax.axvspan(hit_start + 0.5, hit_end + 0.5,
                   alpha=0.22, color=fc, linewidth=0)
        ax.axvline(hit_start + 0.5, color=fc, linewidth=0.7, alpha=0.8)
        ax.axvline(hit_end   + 0.5, color=fc, linewidth=0.7, alpha=0.8)
        label = f"{motif} ({strand})"
        if label not in legend_handles:
            legend_handles[label] = mpatches.Patch(color=fc, alpha=0.5, label=label)

def _scatter_all_bases(ax, seq, matrix, n):
    """
    Plot all 4 ACGT ISM delta series as scatter points.
    Values are negated so that UP = increased accessibility on mutation,
    DOWN = decreased accessibility on mutation.
    (Raw scores are WT - mutant; negating gives mutant - WT.)
    """
    x = np.arange(1, n + 1)
    for i, b in enumerate(BASES):
        ax.scatter(x, -matrix[i], s=8, label=b,
                   color=BASE_COLORS[b], alpha=0.7, linewidths=0)
    ax.axhline(0, linestyle="--", linewidth=0.8, color="black", alpha=0.6)

# ---------------------------------------------------------------------------
# Plot v1 — scatter (matches notebook style) + motif shading
# ---------------------------------------------------------------------------

def plot_region(region_key: str, seq: str, matrix: np.ndarray,
                hits: list, motif: str,
                outpath: Path, figwidth: float, figheight: float):
    """
    All-4-base scatter plot of ISM deltas with motif positions shaded.
    Matches the style of the original notebook comparison plots.
    """
    n = matrix.shape[1]
    chrom, coords = region_key.split(":")
    start, end    = (int(x) for x in coords.split("-"))
    genomic_positions = np.linspace(start, end, n, endpoint=False, dtype=int)

    fig, ax = plt.subplots(figsize=(figwidth, figheight))

    _scatter_all_bases(ax, seq, matrix, n)

    legend_handles = {}
    _shade_motifs(ax, hits, motif, legend_handles)

    _x_ticks(ax, n, genomic_positions, chrom)

    ax.set_ylabel("Δ accessibility on mutation\n(mutant − WT)", fontsize=8)
    ax.set_title(f"{region_key}  |  motif: {motif}  |  WT pred = {float(0):.3f}",
                 fontsize=8)
    ax.tick_params(axis="y", labelsize=7)

    # Merge base legend + motif legend
    base_handles = [mpatches.Patch(color=BASE_COLORS[b], label=b) for b in BASES]
    motif_handles = list(legend_handles.values())
    ax.legend(handles=base_handles + motif_handles,
              fontsize=7, loc="upper right", ncol=4, framealpha=0.7)

    fig.tight_layout()
    fig.savefig(outpath, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Plot v2 — scatter on top + 4×N matrix heatmap aligned underneath
# ---------------------------------------------------------------------------

def plot_region_with_matrix(region_key: str, seq: str, matrix: np.ndarray,
                            hits: list, motif: str, wt_pred: float,
                            outpath: Path, figwidth: float):
    """
    Two-panel figure:
      Top    — all-4-base scatter of ISM deltas (mutant-WT), motif shading
      Bottom — 4 × N heatmap aligned to the same x-axis
               red = increased accessibility on mutation (mutant > WT)
               blue = decreased accessibility on mutation (mutant < WT)

    Uses pcolormesh (not imshow) for the heatmap so x-coordinates are shared
    exactly with the scatter without any extent/xlim mismatch.
    """
    n = matrix.shape[1]
    chrom, coords = region_key.split(":")
    start, end    = (int(x) for x in coords.split("-"))
    genomic_positions = np.linspace(start, end, n, endpoint=False, dtype=int)

    # Negate once here — both panels use this consistently
    # raw matrix = WT - mutant; negated = mutant - WT
    # positive (red/up) = increased accessibility on mutation
    plot_matrix = -matrix   # shape 4 x N

    fig, (ax_top, ax_bot) = plt.subplots(
        nrows=2, ncols=1,
        figsize=(figwidth, figwidth * 0.28),
        gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05},
        sharex=True,
        constrained_layout=True
    )

    # --- Top: scatter ---
    # x = 1-based position index (1..n)
    x = np.arange(1, n + 1)
    for i, b in enumerate(BASES):
        ax_top.scatter(x, plot_matrix[i], s=8, label=b,
                       color=BASE_COLORS[b], alpha=0.7, linewidths=0)
    ax_top.axhline(0, linestyle="--", linewidth=0.8, color="black", alpha=0.6)

    legend_handles = {}
    _shade_motifs(ax_top, hits, motif, legend_handles)

    ax_top.set_ylabel("Δ accessibility on mutation\n(mutant − WT)", fontsize=8)
    ax_top.set_title(
        f"{region_key}  |  motif: {motif}  |  WT pred = {wt_pred:.4f}",
        fontsize=8)
    ax_top.tick_params(axis="y", labelsize=7)

    base_handles  = [mpatches.Patch(color=BASE_COLORS[b], label=b) for b in BASES]
    motif_handles = list(legend_handles.values())
    ax_top.legend(handles=base_handles + motif_handles,
                  fontsize=7, loc="upper right", ncol=4, framealpha=0.7)

    # --- Bottom: heatmap via pcolormesh ---
    # pcolormesh takes cell *edges* not centres, so edges are x-0.5 to x+0.5
    # for x in 1..n, meaning edges run from 0.5 to n+0.5
    # y edges: 0 (top of A row) to 4 (bottom of T row)
    x_edges = np.arange(0.5, n + 1.5)   # length n+1
    y_edges = np.arange(0, 5)            # length 5: [0,1,2,3,4]

    vmax = np.nanmax(np.abs(plot_matrix))
    if vmax == 0:
        vmax = 1.0

    mesh = ax_bot.pcolormesh(
        x_edges, y_edges, plot_matrix,
        cmap="RdBu_r",
        vmin=-vmax, vmax=vmax,
        shading="flat"
    )

    # Motif shading on heatmap — same 1-based x coords as scatter
    for (hit_start, hit_end, strand) in hits:
        fc = MOTIF_COLORS[strand]
        ax_bot.axvspan(hit_start + 0.5, hit_end + 0.5,
                       alpha=0.22, color=fc, linewidth=0)
        ax_bot.axvline(hit_start + 0.5, color=fc, linewidth=0.7, alpha=0.8)
        ax_bot.axvline(hit_end   + 0.5, color=fc, linewidth=0.7, alpha=0.8)

    # y-axis: ACGT labels at row centres (0.5, 1.5, 2.5, 3.5)
    ax_bot.set_yticks([0.5, 1.5, 2.5, 3.5])
    ax_bot.set_yticklabels(BASES, fontsize=8, fontweight="bold")
    ax_bot.set_ylim(4, 0)   # A at top, T at bottom

    # x-axis ticks — shared with scatter via sharex=True
    tick_step = 10
    tick_idx  = np.arange(0, n, tick_step)
    tick_pos  = tick_idx + 1    # 1-based centres
    ax_bot.set_xticks(tick_pos)
    ax_bot.set_xticklabels(
        [f"{genomic_positions[i]:,}\n{seq[i].upper()}" for i in tick_idx],
        rotation=90, fontsize=5.5
    )
    ax_bot.set_xlabel(f"{chrom} position  (base label = reference allele)", fontsize=8)

    # shared xlim — set on bottom panel, propagates to top via sharex
    ax_bot.set_xlim(0.5, n + 0.5)

    # Colorbar — attached to figure not ax_bot, so it doesn't steal
    # horizontal space from the heatmap panel and cause compression
    cbar = fig.colorbar(mesh, ax=[ax_top, ax_bot],
                        orientation="vertical",
                        shrink=0.4, aspect=15, pad=0.01)
    cbar.set_label("mutant − WT\n(+red = ↑ access.)", fontsize=6)
    cbar.ax.tick_params(labelsize=6)

    fig.savefig(outpath, dpi=150)
    plt.close(fig)

# ---------------------------------------------------------------------------
# BED writer
# ---------------------------------------------------------------------------

def write_bed_record(fh, region_key: str, hit_start: int, hit_end: int,
                     strand: str, motif: str, score: float):
    chrom, coords = region_key.split(":")
    reg_start = int(coords.split("-")[0])
    abs_start = reg_start + hit_start
    abs_end   = reg_start + hit_end
    name = motif.replace("[AG]", "R")   # BED-safe name
    fh.write(f"{chrom}\t{abs_start}\t{abs_end}\t{name}\t{score:.4f}\t{strand}\n")

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    args = parse_args()

    # Compile motif
    try:
        motif_re = re.compile(args.motif, re.IGNORECASE)
    except re.error as e:
        sys.exit(f"Invalid motif regex '{args.motif}': {e}")

    # Load JSON
    json_path = Path(args.json)
    if not json_path.exists():
        sys.exit(f"JSON not found: {json_path}")

    print(f"Loading {json_path} ...")
    with open(json_path) as fh:
        data = json.load(fh)

    n_regions = len(data)
    print(f"  {n_regions} regions found")

    # Output directory
    outdir = Path(args.outdir)
    tsv_dir      = outdir / "matrices"
    pdf_dir      = outdir / "plots"
    pdf_matrix_dir = outdir / "plots_with_matrix"
    if not args.no_tsv:
        tsv_dir.mkdir(parents=True, exist_ok=True)
    if not args.no_pdf:
        pdf_dir.mkdir(parents=True, exist_ok=True)
        pdf_matrix_dir.mkdir(parents=True, exist_ok=True)
    outdir.mkdir(parents=True, exist_ok=True)

    # BED file
    bed_path = outdir / f"{json_path.stem}__{args.motif.replace('[AG]','R')}_hits.bed"
    bed_fh = None if args.no_bed else open(bed_path, "w")
    if bed_fh:
        bed_fh.write(f"# chromBPNet ISM motif scan | motif: {args.motif} | source: {json_path.name}\n")
        bed_fh.write("# chrom\tstart\tend\tname\tscore\tstrand\n")

    # Process each region
    total_hits = 0
    for i, (region_key, val) in enumerate(data.items()):
        if (i + 1) % 10 == 0 or i == 0:
            print(f"  [{i+1}/{n_regions}] {region_key}")

        seq     = val["sequence"]
        wt_pred = float(val["prediction"])
        matrix  = build_matrix(val)
        hits    = find_motif_hits(seq, motif_re, both_strands=args.both_strands)
        total_hits += len(hits)

        # Safe filename from region key  chr7:28203535-28204035 -> chr7_28203535-28204035
        safe_name = region_key.replace(":", "_")

        # TSV
        if not args.no_tsv:
            tsv_path = tsv_dir / f"{safe_name}.tsv"
            write_tsv(matrix, seq, region_key, tsv_path)

        # PDF v1 — scatter only (matches notebook style)
        if not args.no_pdf:
            pdf_path = pdf_dir / f"{safe_name}.pdf"
            plot_region(
                region_key=region_key,
                seq=seq,
                matrix=matrix,
                hits=hits,
                motif=args.motif,
                outpath=pdf_path,
                figwidth=args.figwidth,
                figheight=args.figheight,
            )
            # PDF v2 — scatter + aligned matrix heatmap underneath
            pdf_matrix_path = pdf_matrix_dir / f"{safe_name}.pdf"
            plot_region_with_matrix(
                region_key=region_key,
                seq=seq,
                matrix=matrix,
                hits=hits,
                motif=args.motif,
                wt_pred=wt_pred,
                outpath=pdf_matrix_path,
                figwidth=args.figwidth,
            )

        # BED
        if bed_fh:
            track = observed_track(seq, matrix)
            for (hit_start, hit_end, strand) in hits:
                window_score = float(np.mean(np.abs(track[hit_start:hit_end])))
                write_bed_record(bed_fh, region_key, hit_start, hit_end,
                                 strand, args.motif, window_score)

    if bed_fh:
        bed_fh.close()

    print(f"\nDone.")
    print(f"  Regions processed : {n_regions}")
    print(f"  Motif hits found  : {total_hits}  (motif: {args.motif}, both_strands={args.both_strands})")
    if not args.no_tsv:
        print(f"  TSV matrices         : {tsv_dir}/")
    if not args.no_pdf:
        print(f"  PDF plots (scatter)  : {pdf_dir}/")
        print(f"  PDF plots (+ matrix) : {pdf_matrix_dir}/")
    if not args.no_bed:
        print(f"  BED file             : {bed_path}")

if __name__ == "__main__":
    main()
