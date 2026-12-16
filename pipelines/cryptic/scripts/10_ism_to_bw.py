#!/usr/bin/env python3
"""
ism_to_bigwig.py

Convert a chromBPNet ISM 500bp delta JSON to bigWig tracks.

TRACK TYPES (all produced by default, toggle with --no-* flags):

  Per-base (A/C/G/T):
    <prefix>.A.bw / .C.bw / .G.bw / .T.bw
    One track per nucleotide. Value = ISM delta for that base at each position.

  Max-effect:
    <prefix>.maxeffect.bw
    At each position: the signed ISM delta of whichever non-WT base has the
    highest |mutant − WT|. Retains directionality. Color = not applicable
    (single track; color in browser by condition).

  Sum of non-WT bases:
    <prefix>.sum_nonWT.bw
    At each position: sum of ISM deltas across all non-WT bases.
    Cumulative signal — weights positions with stronger total mutability.

  Sum of max-effect:
    <prefix>.sum_maxeffect.bw
    At each position: sum of the max |effect| base delta across all overlapping
    regions (not mean). Gives cumulative max-effect signal genome-wide.

SIGN CONVENTION
  Raw JSON stores (WT − mutant). Use --flip-sign to negate → (mutant − WT):
    positive = mutating to this base INCREASES accessibility
    negative = mutating to this base DECREASES accessibility
  Recommended for visualization alongside publication figures.

COLOR CONVENTION (for genome browser sessions)
  Treated:   red   (#BB544B)
  Untreated: blue  (#4A7FB5)
  Set these manually in IGV/UCSC after loading.

Usage:
    # All track types, flipped sign (recommended):
    python3 ism_to_bigwig.py \\
        --input   treated_14_atac_up_500bp_delta.json \\
        --chrom-sizes ../hg19/hg19.chrom.sizes \\
        --out-prefix  bw_flipped/treated_14 \\
        --flip-sign

    # Loop both conditions (v2 outputs into bw_v2/):
    for condition in treated untreated; do
        python3 ism_to_bigwig_v2.py \\
            --input   ${condition}_14_atac_up_500bp_delta.json \\
            --chrom-sizes ../hg19/hg19.chrom.sizes \\
            --out-prefix  bw_v2/${condition}_14 \\
            --flip-sign
    done
"""

import argparse
import json
import os
from collections import defaultdict

import numpy as np
import pyBigWig

BASES = ["A", "C", "G", "T"]

# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--input",        required=True,
                   help="Input *_500bp_delta.json file")
    p.add_argument("--chrom-sizes",  required=True,
                   help="Chromosome sizes file (e.g. hg19.chrom.sizes)")
    p.add_argument("--out-prefix",   required=True,
                   help="Output prefix; files written as <prefix>.<type>.bw")
    p.add_argument("--overlap-mode", choices=["mean", "sum", "last"],
                   default="mean",
                   help="How to handle overlapping regions at the same position "
                        "for per-base and max-effect tracks (default: mean). "
                        "Note: sum_nonWT and sum_maxeffect always use sum.")
    p.add_argument("--flip-sign",    action="store_true",
                   help="Negate all scores: positive = increased accessibility "
                        "on mutation (mutant − WT). Recommended.")
    p.add_argument("--no-per-base",       action="store_true",
                   help="Skip per-base A/C/G/T tracks")
    p.add_argument("--no-maxeffect",      action="store_true",
                   help="Skip max-effect track")
    p.add_argument("--no-sum-nonwt",      action="store_true",
                   help="Skip sum-of-non-WT track")
    p.add_argument("--no-sum-maxeffect",  action="store_true",
                   help="Skip sum-of-max-effect track")
    return p.parse_args()

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def load_chrom_sizes(path):
    chrom_sizes    = []
    chrom_to_size  = {}
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            chrom, size = line.rstrip("\n").split()[:2]
            size = int(size)
            chrom_sizes.append((chrom, size))
            chrom_to_size[chrom] = size
    return chrom_sizes, chrom_to_size


def parse_region_key(region_key):
    chrom, coords = region_key.split(":")
    start, end    = coords.split("-")
    return chrom, int(start), int(end)


def get_matrix(info, flip_sign):
    """
    Returns 4 x N matrix of ISM deltas, negated if flip_sign.
    Row order: A, C, G, T.
    """
    mat = np.vstack([np.asarray(info["mutant"][b], dtype=float) for b in BASES])
    if flip_sign:
        mat = -mat
    return mat


def get_nonwt_mask(seq, n):
    """
    Returns a 4 x N boolean array where True = this base is NOT the WT base
    at this position. WT base entries should be ignored in non-WT scoring.
    """
    base_idx = {b: i for i, b in enumerate(BASES)}
    mask = np.ones((4, n), dtype=bool)
    for pos, base in enumerate(seq.upper()):
        if base in base_idx:
            mask[base_idx[base], pos] = False   # mask out WT base
    return mask

# ---------------------------------------------------------------------------
# Track builders
# ---------------------------------------------------------------------------

def build_per_base_track(data, chrom_to_size, base, flip_sign, overlap_mode):
    """Single-base ISM delta track (existing behaviour)."""
    base_idx_in_bases = BASES.index(base)
    sums   = defaultdict(lambda: defaultdict(float))
    counts = defaultdict(lambda: defaultdict(int))
    last   = defaultdict(dict)

    for region_key, info in data.items():
        chrom, start, end = parse_region_key(region_key)
        if chrom not in chrom_to_size:
            continue
        mat = get_matrix(info, flip_sign)
        arr = mat[base_idx_in_bases]
        if len(arr) != (end - start):
            continue
        chrom_size = chrom_to_size[chrom]
        for i, val in enumerate(arr):
            if np.isnan(val):
                continue
            gpos = start + i
            if gpos < 0 or gpos >= chrom_size:
                continue
            if overlap_mode in ("mean", "sum"):
                sums[chrom][gpos]   += val
                counts[chrom][gpos] += 1
            else:
                last[chrom][gpos] = val

    if overlap_mode == "last":
        return last
    track = defaultdict(dict)
    for chrom in sums:
        for pos in sums[chrom]:
            track[chrom][pos] = (sums[chrom][pos] / counts[chrom][pos]
                                 if overlap_mode == "mean"
                                 else sums[chrom][pos])
    return track


def build_maxeffect_track(data, chrom_to_size, flip_sign, overlap_mode):
    """
    At each position: signed ISM delta of the non-WT base with highest |delta|.
    Overlapping regions combined by overlap_mode (mean/sum/last).
    """
    sums   = defaultdict(lambda: defaultdict(float))
    counts = defaultdict(lambda: defaultdict(int))
    last   = defaultdict(dict)

    for region_key, info in data.items():
        chrom, start, end = parse_region_key(region_key)
        if chrom not in chrom_to_size:
            continue
        seq = info["sequence"]
        mat = get_matrix(info, flip_sign)   # 4 x N, sign-corrected
        n   = mat.shape[1]
        if n != (end - start):
            continue
        nonwt = get_nonwt_mask(seq, n)      # 4 x N, True = non-WT base
        chrom_size = chrom_to_size[chrom]

        for i in range(n):
            col      = mat[:, i]
            col_nonwt = col.copy()
            col_nonwt[~nonwt[:, i]] = np.nan   # mask WT base
            if np.all(np.isnan(col_nonwt)):
                continue
            # Index of non-WT base with highest |delta|
            abs_col = np.where(nonwt[:, i], np.abs(col), -np.inf)
            best    = int(np.argmax(abs_col))
            val     = float(col[best])          # signed value
            if np.isnan(val):
                continue
            gpos = start + i
            if gpos < 0 or gpos >= chrom_size:
                continue
            if overlap_mode in ("mean", "sum"):
                sums[chrom][gpos]   += val
                counts[chrom][gpos] += 1
            else:
                last[chrom][gpos] = val

    if overlap_mode == "last":
        return last
    track = defaultdict(dict)
    for chrom in sums:
        for pos in sums[chrom]:
            track[chrom][pos] = (sums[chrom][pos] / counts[chrom][pos]
                                 if overlap_mode == "mean"
                                 else sums[chrom][pos])
    return track


def build_sum_nonwt_track(data, chrom_to_size, flip_sign):
    """
    At each position: sum of ISM deltas across all non-WT bases, then summed
    across all overlapping regions. Always uses sum (not mean) across regions
    for a true cumulative signal.
    """
    sums = defaultdict(lambda: defaultdict(float))

    for region_key, info in data.items():
        chrom, start, end = parse_region_key(region_key)
        if chrom not in chrom_to_size:
            continue
        seq = info["sequence"]
        mat = get_matrix(info, flip_sign)
        n   = mat.shape[1]
        if n != (end - start):
            continue
        nonwt      = get_nonwt_mask(seq, n)
        chrom_size = chrom_to_size[chrom]

        for i in range(n):
            # Sum of all non-WT base deltas at this position
            col_nonwt = mat[:, i][nonwt[:, i]]
            if len(col_nonwt) == 0:
                continue
            val = float(np.nansum(col_nonwt))
            gpos = start + i
            if gpos < 0 or gpos >= chrom_size:
                continue
            sums[chrom][gpos] += val

    track = defaultdict(dict)
    for chrom in sums:
        for pos in sums[chrom]:
            track[chrom][pos] = sums[chrom][pos]
    return track


def build_sum_maxeffect_track(data, chrom_to_size, flip_sign):
    """
    At each position: signed delta of the max |effect| non-WT base, summed
    across all overlapping regions. Always uses sum across regions.
    """
    sums = defaultdict(lambda: defaultdict(float))

    for region_key, info in data.items():
        chrom, start, end = parse_region_key(region_key)
        if chrom not in chrom_to_size:
            continue
        seq = info["sequence"]
        mat = get_matrix(info, flip_sign)
        n   = mat.shape[1]
        if n != (end - start):
            continue
        nonwt      = get_nonwt_mask(seq, n)
        chrom_size = chrom_to_size[chrom]

        for i in range(n):
            abs_col = np.where(nonwt[:, i], np.abs(mat[:, i]), -np.inf)
            if np.all(abs_col == -np.inf):
                continue
            best = int(np.argmax(abs_col))
            val  = float(mat[best, i])
            if np.isnan(val):
                continue
            gpos = start + i
            if gpos < 0 or gpos >= chrom_size:
                continue
            sums[chrom][gpos] += val

    track = defaultdict(dict)
    for chrom in sums:
        for pos in sums[chrom]:
            track[chrom][pos] = sums[chrom][pos]
    return track

# ---------------------------------------------------------------------------
# bigWig writer
# ---------------------------------------------------------------------------

def write_bigwig(out_path, chrom_sizes, track):
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    bw = pyBigWig.open(out_path, "w")
    bw.addHeader(chrom_sizes)
    for chrom, _size in chrom_sizes:
        if chrom not in track or not track[chrom]:
            continue
        positions = sorted(track[chrom].keys())
        bw.addEntries(
            [chrom] * len(positions),
            positions,
            ends=[p + 1 for p in positions],
            values=[float(track[chrom][p]) for p in positions]
        )
    bw.close()

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    args = parse_args()

    print(f"Loading {args.input} ...")
    with open(args.input) as f:
        data = json.load(f)
    print(f"  {len(data)} regions")

    chrom_sizes, chrom_to_size = load_chrom_sizes(args.chrom_sizes)

    sign_note = ("mutant − WT  [up = increased accessibility]"
                 if args.flip_sign else
                 "WT − mutant  [up = decreased accessibility]")
    print(f"Sign convention : {sign_note}")
    print(f"Overlap mode    : {args.overlap_mode}")
    print()

    out_files = []

    # --- Per-base tracks ---
    if not args.no_per_base:
        for base in BASES:
            out_path = f"{args.out_prefix}.{base}.bw"
            print(f"  Building {base} track → {out_path}")
            track = build_per_base_track(data, chrom_to_size, base,
                                         args.flip_sign, args.overlap_mode)
            write_bigwig(out_path, chrom_sizes, track)
            out_files.append(out_path)

    # --- Max-effect track ---
    if not args.no_maxeffect:
        out_path = f"{args.out_prefix}.maxeffect.bw"
        print(f"  Building max-effect track → {out_path}")
        track = build_maxeffect_track(data, chrom_to_size,
                                      args.flip_sign, args.overlap_mode)
        write_bigwig(out_path, chrom_sizes, track)
        out_files.append(out_path)

    # --- Sum of non-WT track ---
    if not args.no_sum_nonwt:
        out_path = f"{args.out_prefix}.sum_nonWT.bw"
        print(f"  Building sum-of-non-WT track → {out_path}")
        track = build_sum_nonwt_track(data, chrom_to_size, args.flip_sign)
        write_bigwig(out_path, chrom_sizes, track)
        out_files.append(out_path)

    # --- Sum of max-effect track ---
    if not args.no_sum_maxeffect:
        out_path = f"{args.out_prefix}.sum_maxeffect.bw"
        print(f"  Building sum-of-max-effect track → {out_path}")
        track = build_sum_maxeffect_track(data, chrom_to_size, args.flip_sign)
        write_bigwig(out_path, chrom_sizes, track)
        out_files.append(out_path)

    print(f"\nDone. {len(out_files)} bigWig(s) written:")
    for f in out_files:
        print(f"  {f}")
    print()
    print("Browser color convention (set manually in IGV/UCSC):")
    print("  Treated   → red   (#BB544B)")
    print("  Untreated → blue  (#4A7FB5)")
    if args.flip_sign:
        print("\nSign: scores negated — positive = increased accessibility on mutation.")
    else:
        print("\nSign: raw WT − mutant — positive = decreased accessibility on mutation.")


if __name__ == "__main__":
    main()
