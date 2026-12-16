#!/usr/bin/env python3
"""
04b_build_subclasses.py
Build the WT co-occupancy subclass BEDs that every subclass-consuming step
(10, 11, 12, 13, 17, 18, 19) assigns against.

── WHY THIS STEP EXISTS (2026-07-17) ────────────────────────────────────────
Ch5 never built these. It consumed wt_comparison/subclasses/, which was
produced elsewhere, was stale, and had no NF-YA-exclusive counterpart —
so every step collapsed the 4-class set locally on every run, with a warning,
and nothing in the chapter could be compared to Ch4 with confidence.

Now Ch5 builds both natively from the WT consensus peaks it already has.

WHAT IT DOES
  Each WT ATAC consensus peak is classified by which of BCL11A / GATA1 / NF-YA
  overlap it. The eight classes are the eight subsets of {B,G,N}, so the
  decomposition is MECE by construction — verified at runtime, not assumed.

  Then the 8-class set collapses to the 4-class NF-YA-exclusive set by
  dropping NF-YA from the label:
      bcl11a_gata1  <- bcl11a_gata1  + bcl11a_gata1_nfya
      bcl11a_only   <- bcl11a_only   + bcl11a_nfya
      gata1_only    <- gata1_only    + gata1_nfya
      atac_only     <- atac_only     + nfya_only
  Verified against the KO pipeline's own collapse_manifest.tsv: identical
  groupings, identical class set, and the same decision NOT to bedtools merge
  (its manifest shows n_regions_in == n_regions_out throughout).

CONTIG FILTER
  The KO pipeline's BEDs decompose 56,682 peaks; the chapter cites 55,595.
  The 1,087 difference is entirely non-canonical contigs — 897 of them chr6/
  chr17 ALT haplotypes, which are duplicate sequence, i.e. the same MHC loci
  counted up to seven times. CONTIG_FILTER="canonical" drops all 1,087
  and reproduces 55,595 exactly. Removing haplotypes ALONE leaves 55,785.

  This rule must match the KO pipeline's exactly or the two chapters' subclass
  sets diverge, and neither pipeline could detect it: both directories would be
  internally consistent and both would classify as nfya_inclusive.

Outputs (<OUTDIR>/):
  subclasses/        8 BEDs, NF-YA-INCLUSIVE  (the SOURCE set)
    subclass_counts.tsv
  subclasses_bg/     4 BEDs, NF-YA-EXCLUSIVE  (collapsed FROM the source)
    collapse_manifest.tsv     same shape as the KO pipeline's
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from utils import (
    BG_SUBCLASS_HIERARCHY,
    COLLAPSE_MAP,
    FULL_SUBCLASS_HIERARCHY,
    build_collapsed_subclass_beds,
    build_subclass_beds,
    classify_subclass_dir,
)


def parse_args():
    p = argparse.ArgumentParser(description="Build WT co-occupancy subclass BEDs")
    p.add_argument("--atac-consensus", required=True, help="WT ATAC consensus (the universe)")
    p.add_argument("--bcl11a-consensus", required=True)
    p.add_argument("--gata1-consensus", required=True)
    p.add_argument("--nfy-consensus", required=True)
    p.add_argument("--contig-filter", default=os.environ.get("CONTIG_FILTER", "canonical"),
                   choices=["canonical", "primary", "none"])
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    print(f"04b_build_subclasses: output -> {args.outdir}")
    print(f"  contig filter: {args.contig_filter}")

    src_dir = os.path.join(args.outdir, "subclasses")
    bg_dir = os.path.join(args.outdir, "subclasses_bg")

    # ── 8-class NF-YA-INCLUSIVE source ───────────────────────────────────────
    print("\nBuilding 8-class NF-YA-INCLUSIVE set (subclasses/)")
    build_subclass_beds(
        atac_bed=args.atac_consensus,
        tf_beds={"bcl11a": args.bcl11a_consensus,
                 "gata1": args.gata1_consensus,
                 "nfya": args.nfy_consensus},
        out_dir=src_dir,
        contig_filter=args.contig_filter,
    )

    kind, _ = classify_subclass_dir(src_dir)
    if kind != "nfya_inclusive":
        sys.exit(f"ERROR: built set classifies as {kind!r}, expected "
                 f"'nfya_inclusive'. All 8 BEDs must be present.")

    # ── 4-class NF-YA-EXCLUSIVE collapse ─────────────────────────────────────
    print("\nCollapsing to 4-class NF-YA-EXCLUSIVE set (subclasses_bg/)")
    build_collapsed_subclass_beds(src_dir, bg_dir)

    kind, _ = classify_subclass_dir(bg_dir)
    if kind != "nfya_exclusive":
        sys.exit(f"ERROR: collapsed set classifies as {kind!r}, expected "
                 f"'nfya_exclusive'.")

    # ── Manifest, matching the KO pipeline's shape ───────────────────────────
    def n_rows(d, cls):
        p = os.path.join(d, f"{cls}.bed")
        return sum(1 for l in open(p) if l.strip()) if os.path.exists(p) else 0

    def bp(d, cls):
        p = os.path.join(d, f"{cls}.bed")
        t = 0
        if os.path.exists(p):
            for l in open(p):
                if not l.strip():
                    continue
                f = l.split("\t")
                t += int(f[2]) - int(f[1])
        return t

    man = os.path.join(bg_dir, "collapse_manifest.tsv")
    cols = ["collapsed_class", "sources", "n_regions_in", "n_regions_out", "bp"] + \
           [f"n_{c}" for c in FULL_SUBCLASS_HIERARCHY]
    with open(man, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for dst in BG_SUBCLASS_HIERARCHY:
            srcs = COLLAPSE_MAP[dst]
            n_in = sum(n_rows(src_dir, c) for c in srcs)
            n_out = n_rows(bg_dir, dst)
            row = [dst, ",".join(srcs), str(n_in), str(n_out), str(bp(bg_dir, dst))]
            row += [str(n_rows(src_dir, c)) if c in srcs else "" for c in FULL_SUBCLASS_HIERARCHY]
            fh.write("\t".join(row) + "\n")
            # concat+sort, no merge: in must equal out. If it does not, someone
            # has introduced a bedtools merge and the two chapters no longer
            # collapse identically.
            if n_in != n_out:
                sys.exit(f"ERROR: {dst} collapse changed the region count "
                         f"({n_in} -> {n_out}). The collapse must be a pure "
                         f"concatenation; the KO pipeline's manifest shows "
                         f"n_regions_in == n_regions_out throughout.")

    total_8 = sum(n_rows(src_dir, c) for c in FULL_SUBCLASS_HIERARCHY)
    total_4 = sum(n_rows(bg_dir, c) for c in BG_SUBCLASS_HIERARCHY)
    print(f"\n  8-class total: {total_8}")
    print(f"  4-class total: {total_4}")
    if total_8 != total_4:
        sys.exit(f"ERROR: collapse lost or gained peaks ({total_8} -> {total_4})")

    print(f"\n  subclasses/    {src_dir}")
    print(f"  subclasses_bg/ {bg_dir}")
    print(f"  manifest       {man}")
    print("\n04b_build_subclasses: done")


if __name__ == "__main__":
    main()
