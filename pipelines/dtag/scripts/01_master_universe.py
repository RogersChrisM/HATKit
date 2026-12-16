#!/usr/bin/env python3
"""
01_master_universe.py
Build the master universe: the coordinate union of every per-system differential
locus, merged into non-overlapping intervals, each with a master_id and the set
of source sets that contributed it.

This is the ONLY place cross-system loci are unioned. Everything downstream
overlays onto this universe by coordinate (bedtools/overlaps_any), never by
matching peak-id strings across systems.

CONTRIBUTING SETS (system-level; dTAG is currently 6F8, repointable to concordant)
    ko_gained     KO_GAINED_SET     curated two-clone-concordant gained (Ch4)
    miniaid_up    MINIAID_UP        acute BCL11A loss, opens
    miniaid_down  MINIAID_DOWN      acute BCL11A loss, closes
    dtag_up       DTAG_GAINED       acute GATA1 loss, opens   (repointable to dtag_concordant)
    dtag_down     DTAG_LOST         acute GATA1 loss, closes  (reciprocity signal)

    KO has no curated LOST set (Ch4 curated gained only); KO-lost is deferred.

OUTPUTS (into <run>/01_universe/)
    master_universe.bed    chrom start end master_id           (coordinate key)
    master_universe.tsv    master_id chrom start end width n_sources provenance
    universe_summary.tsv   per-source contribution + universe totals
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import io_common as io

# (env_var, source_tag) -- the sets that define the universe
CONTRIBUTORS = [
    ("KO_GAINED_SET", "ko_gained"),
    ("KO_LOST",       "ko_lost"),
    ("MINIAID_UP",    "miniaid_up"),
    ("MINIAID_DOWN",  "miniaid_down"),
    ("DTAG_GAINED",   "dtag_up"),
    ("DTAG_LOST",     "dtag_down"),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nfy", action="store_true")
    args = ap.parse_args()

    canonical = set(os.environ.get("CANONICAL_CHROMS", "").split())

    print("Integrative step 01: master universe")
    print("-" * 70)

    all_regions = []
    per_source = {}
    for env_var, tag in CONTRIBUTORS:
        path = io.get_env(env_var, required=True)
        enc = io.coord_encoding(path)
        regions = io.parse_de_tsv(path, src=tag)
        kept, dropped = io.canonical_split(regions, canonical)
        per_source[tag] = len(kept)
        if dropped:
            print(f"  [WARN] {tag}: dropped {len(dropped)} non-canonical-contig regions")
        print(f"  {tag:<13} {len(kept):>7} regions   ({enc:<8} {os.path.basename(path)})")
        all_regions.extend(kept)

    print(f"\n  pooled input regions: {len(all_regions)}")

    merged = io.merge_with_provenance(all_regions)
    merged.sort(key=lambda m: (m["chrom"], m["start"], m["end"]))
    print(f"  merged universe loci: {len(merged)}")

    # ---- write outputs ----
    bed_path = os.path.join(args.out, "master_universe.bed")
    tsv_path = os.path.join(args.out, "master_universe.tsv")
    with open(bed_path, "w") as bed, open(tsv_path, "w") as tsv:
        tsv.write("master_id\tchrom\tstart\tend\twidth\tn_sources\tprovenance\n")
        for m in merged:
            mid = io.master_id(m["chrom"], m["start"], m["end"])
            prov = ",".join(sorted(m["sources"])) if m["sources"] else "none"
            width = m["end"] - m["start"]
            bed.write(f"{m['chrom']}\t{m['start']}\t{m['end']}\t{mid}\n")
            tsv.write(f"{mid}\t{m['chrom']}\t{m['start']}\t{m['end']}\t{width}"
                      f"\t{len(m['sources'])}\t{prov}\n")

    # ---- summary: per-source contribution + how many universe loci carry each ----
    universe_by_source = {tag: 0 for _, tag in CONTRIBUTORS}
    n_multi = 0
    for m in merged:
        if len(m["sources"]) > 1:
            n_multi += 1
        for s in m["sources"]:
            universe_by_source[s] += 1

    sum_path = os.path.join(args.out, "universe_summary.tsv")
    with open(sum_path, "w") as fh:
        fh.write("metric\tvalue\n")
        fh.write(f"universe_loci\t{len(merged)}\n")
        fh.write(f"multi_source_loci\t{n_multi}\n")
        for _, tag in CONTRIBUTORS:
            fh.write(f"input_regions.{tag}\t{per_source[tag]}\n")
        for _, tag in CONTRIBUTORS:
            fh.write(f"universe_loci_with.{tag}\t{universe_by_source[tag]}\n")

    print("\n  universe loci carrying each source:")
    for _, tag in CONTRIBUTORS:
        print(f"    {tag:<13} {universe_by_source[tag]:>7}")
    print(f"    multi-source  {n_multi:>7}")

    print(f"\n  -> {bed_path}")
    print(f"  -> {tsv_path}")
    print(f"  -> {sum_path}")
    print("\n01_master_universe: done")


if __name__ == "__main__":
    main()
