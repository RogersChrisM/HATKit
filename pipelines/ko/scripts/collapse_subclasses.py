#!/usr/bin/env python3
"""
collapse_subclasses.py
Derive the NF-YA-FREE 4-class WT subclass BEDs from the 8-class set.

HANDOVER NOTE (KO <-> miniAID)
    Share THIS CODE, not the output. Each pipeline calls it in-run and writes to
    its OWN run dir. The collapse is deterministic -- a pure union + sort + merge
    over the same 8 input BEDs -- so both pipelines produce BYTE-IDENTICAL files
    by construction. Verify with:
        md5sum <ko_run>/17_gained_set/_collapsed_subclasses/*.bed
        md5sum <miniaid_run>/<step>/_collapsed_subclasses/*.bed

    Do NOT have one pipeline read the other's _collapsed_subclasses/. That binds
    a chapter to a dated run dir of another chapter, and whichever run happens to
    be "latest" silently decides what the other chapter analysed. That is exactly
    how the WT_SUBCLASS_BG_DIR -> wt_comparison/subclasses_bg dead path happened.

WHAT IS AND IS NOT CREATED HERE
    8-class  wt_comparison/subclasses/   <- written by the WT PIPELINE. Read-only
                                           to KO and miniAID. Canonical source.
    4-class  <run>/<step>/_collapsed_subclasses/  <- written by THIS, per run.

THE COLLAPSE
    Each 8-class label is a (BCL11A, GATA1, NF-YA) triple. The 4-class scheme is
    the same partition with the NF-YA axis dropped:
        bcl11a_gata1 = bcl11a_gata1 u bcl11a_gata1_nfya      (1,1,.)
        bcl11a_only  = bcl11a_only  u bcl11a_nfya            (1,0,.)
        gata1_only   = gata1_only   u gata1_nfya             (0,1,.)
        atac_only    = atac_only    u nfya_only              (0,0,.)

    The 8 classes partition the WT ATAC universe, so the 4 do too. That is
    asserted on total bp: a union of DISJOINT sets conserves bp exactly. If bp is
    lost to overlap the inputs are not a partition, and this refuses rather than
    emitting a 4-class set that silently disagrees with the 8-class one.

USAGE
    from collapse_subclasses import collapse_subclasses
    collapse_subclasses(wt_subclass_dir, os.path.join(OUT, "_collapsed_subclasses"))

    or standalone:
    python3 collapse_subclasses.py --in <wt_comparison/subclasses> --out <dir>
"""

import os
import sys

COLLAPSE_MAP = {
    "bcl11a_gata1": ["bcl11a_gata1", "bcl11a_gata1_nfya"],
    "bcl11a_only":  ["bcl11a_only",  "bcl11a_nfya"],
    "gata1_only":   ["gata1_only",   "gata1_nfya"],
    "atac_only":    ["atac_only",    "nfya_only"],
}


def read_bed(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            out.append((f[0], int(f[1]), int(f[2])))
    return out


def concat_sort(ivs):
    """
    Sort + drop EXACT duplicate intervals. Deliberately NO bedtools merge, to
    match the miniAID pipeline's frozen build_collapsed_subclass_beds() so Ch4
    and Ch5 collapse byte-identically.

    The 8 subclass BEDs partition the WT ATAC consensus, and MACS2 peaks are
    disjoint by construction (a peak is called because a valley separates it from
    its neighbour), so distinct universe peaks never sit bookended with a zero-bp
    gap. bedtools merge only fuses overlapping/abutting intervals, so on this
    input merge and no-merge produce identical region sets. no-merge is the
    stricter, fail-safe convention: it conserves BOTH region count and bp (both
    assertable), and if a future caller/consensus change ever made peaks abut it
    keeps genuinely distinct elements distinct rather than silently fusing them.
    """
    out, seen = [], set()
    for c, s, e in sorted(ivs):
        key = (c, s, e)
        if key not in seen:
            seen.add(key)
            out.append((c, s, e))
    return out


def collapse_subclasses(wt_dir, out_dir, verbose=True):
    """Write the 4-class BEDs + collapse_manifest.tsv. Returns the manifest rows."""
    os.makedirs(out_dir, exist_ok=True)
    rows, bp_in, bp_out = [], 0, 0

    for tgt, srcs in COLLAPSE_MAP.items():
        ivs, n_src = [], {}
        for s in srcs:
            p = os.path.join(wt_dir, f"{s}.bed")
            if not os.path.exists(p):
                sys.exit(f"ERROR: 8-class BED missing: {p}\n"
                         f"       The 4-class collapse needs all 8. dir={wt_dir}")
            r = read_bed(p)
            n_src[s] = len(r)
            ivs.extend(r)
        pre_n  = len(ivs)
        pre_bp = sum(e - s for _, s, e in ivs)
        mg = concat_sort(ivs)
        post_n  = len(mg)
        post_bp = sum(e - s for _, s, e in mg)
        if post_n != pre_n or post_bp != pre_bp:
            sys.exit(f"ERROR: collapsing {srcs} -> {tgt} not disjoint — "
                     f"{pre_n - post_n} duplicate region(s), {pre_bp - post_bp} bp lost.\n"
                     f"       The 8-class BEDs are supposed to partition the WT ATAC "
                     f"universe;\n       a duplicate interval across classes means they do "
                     f"not.")
        with open(os.path.join(out_dir, f"{tgt}.bed"), "w") as fh:
            for c, s2, e in mg:
                fh.write(f"{c}\t{s2}\t{e}\n")
        bp_in += pre_bp
        bp_out += post_bp
        rows.append({"collapsed_class": tgt, "sources": ",".join(srcs),
                     "n_regions_in": sum(n_src.values()), "n_regions_out": post_n,
                     "bp": post_bp, **{f"n_{k}": v for k, v in n_src.items()}})
        if verbose:
            print(f"    {tgt:<14} "
                  f"{' + '.join(f'{k}({v})' for k, v in n_src.items()):<44}"
                  f" -> {post_n} regions, {post_bp:,} bp")

    import pandas as pd
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "collapse_manifest.tsv"),
                              sep="\t", index=False)
    if verbose:
        print(f"  -> {out_dir}")
        print(f"  total bp conserved across the collapse: {bp_in:,} -> {bp_out:,}")
    return rows


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="wt_dir", required=True,
                    help="8-class subclass BED dir (wt_comparison/subclasses)")
    ap.add_argument("--out", dest="out_dir", required=True,
                    help="output dir for the 4-class BEDs")
    a = ap.parse_args()
    print(f"Collapsing 8-class -> 4-class\n  in : {a.wt_dir}\n  out: {a.out_dir}")
    collapse_subclasses(a.wt_dir, a.out_dir)
