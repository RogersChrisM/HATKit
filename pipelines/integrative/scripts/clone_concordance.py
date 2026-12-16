#!/usr/bin/env python3
"""
clone_concordance.py
Two-clone concordance for any system: diagnostic AND builder. Generalizes the
KO-style reproducible-set logic used for both dTAG (6F8/7C4) and KO (KO51/KO56).

DIAGNOSTIC (default): report coordinate concordance between two clones'
directional DE sets (gained = up_regulated, lost = down_regulated), the KO way
(coordinate overlap, == `bedtools intersect -u`), both directions of anchoring.

BUILDER (--write DIR): emit the concordant set(s). ANCHORED on clone A (pass the
primary/more-reliable clone as A) and FILTERED by a clone-B partner: keep clone-A
peaks that reproduce in clone B, carrying A's coordinates and A's log2FC/padj.
The other clone is a yes/no reproducibility gate, never an averaged magnitude --
this avoids the cross-clone log2FC averaging that displaced the KO GATA1-fate
call (clone zero-points can differ by library/IP efficiency).

    <label>_concordant_gained.tsv/.bed
    <label>_concordant_lost.tsv/.bed

USAGE
    # dTAG (both directions), primary clone 6F8
    python3 clone_concordance.py --a-label 6F8 --b-label 7C4 --label dtag \
        --a-up 6f8_up --a-down 6f8_down --b-up 7c4_up --b-down 7c4_down --write DIR
    # KO lost only (gained is the curated 17_gained_set), primary clone KO51
    python3 clone_concordance.py --a-label KO51 --b-label KO56 --label ko \
        --a-up ko51_up --a-down ko51_down --b-up ko56_up --b-down ko56_down \
        --directions lost --write DIR
"""

import argparse
import os
import sys
from collections import defaultdict

COORD = {"chrom": ["chrom", "chr", "seqnames"], "start": ["start", "chromstart"],
         "end": ["end", "stop", "chromend"]}
ID = ["peak_id", "peakid", "name", "peak", "id"]
LFC = ["log2foldchange", "log2fc", "logfc", "fold change", "foldchange"]
PVAL = ["padj", "fdr", "qvalue", "q_value", "pvalue", "pval", "p_value"]


def _find(low, names):
    for n in names:
        if n in low:
            return low.index(n)
    return None


def parse_de(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        low = [c.strip().lower() for c in header]
        ci, si, ei = _find(low, COORD["chrom"]), _find(low, COORD["start"]), _find(low, COORD["end"])
        idi, li, pi = _find(low, ID), _find(low, LFC), _find(low, PVAL)
        for ln, line in enumerate(fh, start=2):
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if ci is not None and si is not None and ei is not None:
                chrom, start, end = f[ci], int(float(f[si])), int(float(f[ei]))
            elif idi is not None:
                p = f[idi].rsplit("_", 2)
                if len(p) != 3:
                    sys.exit(f"ERROR: cannot parse coords from id '{f[idi]}' ({path} line {ln})")
                chrom, start, end = p[0], int(p[1]), int(p[2])
            else:
                sys.exit(f"ERROR: no coord or id columns in {path}\n       header={header}")
            lfc = f[li] if (li is not None and li < len(f)) else ""
            pval = f[pi] if (pi is not None and pi < len(f)) else ""
            rows.append({"chrom": chrom, "start": start, "end": end, "lfc": lfc, "pval": pval})
    return rows


def index_of(rows):
    by = defaultdict(list)
    for r in rows:
        by[r["chrom"]].append((r["start"], r["end"]))
    for c in by:
        by[c].sort()
    return by


def overlapping(A, B_rows, slop=0):
    idx = index_of(B_rows)
    out = []
    for r in A:
        s2, e2 = r["start"] - slop, r["end"] + slop
        for bs, be in idx.get(r["chrom"], ()):
            if bs <= e2 and be >= s2:
                out.append(r)
                break
    return out


def pct(a, b):
    return f"{(100.0 * a / b):.1f}%" if b else "n/a"


def report(direction, A, B, la, lb, slop):
    c0 = overlapping(A, B, 0)
    c0r = overlapping(B, A, 0)
    cs = overlapping(A, B, slop)
    print(f"\n{direction}")
    print(f"  {la} peaks                   : {len(A)}")
    print(f"  {lb} peaks                   : {len(B)}")
    print(f"  concordant, {la} in {lb}     : {len(c0)}   ({pct(len(c0), len(A))} of {la})")
    print(f"  concordant, {lb} in {la}     : {len(c0r)}  ({pct(len(c0r), len(B))} of {lb})")
    print(f"  concordant, {la} in {lb} +/-{slop}bp : {len(cs)}   ({pct(len(cs), len(A))} of {la})")


def write_set(rows, out_dir, name):
    tsv, bed = os.path.join(out_dir, f"{name}.tsv"), os.path.join(out_dir, f"{name}.bed")
    with open(tsv, "w") as t, open(bed, "w") as b:
        t.write("chrom\tstart\tend\tlog2FoldChange\tpadj\n")
        for r in sorted(rows, key=lambda r: (r["chrom"], r["start"], r["end"])):
            pid = f"{r['chrom']}_{r['start']}_{r['end']}"
            t.write(f"{r['chrom']}\t{r['start']}\t{r['end']}\t{r['lfc']}\t{r['pval']}\n")
            b.write(f"{r['chrom']}\t{r['start']}\t{r['end']}\t{pid}\n")
    print(f"    wrote {len(rows):>5}  -> {os.path.basename(tsv)} / .bed")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--a-up", dest="a_up", required=True)
    ap.add_argument("--a-down", dest="a_down", required=True)
    ap.add_argument("--b-up", dest="b_up", required=True)
    ap.add_argument("--b-down", dest="b_down", required=True)
    ap.add_argument("--a-label", default="cloneA")
    ap.add_argument("--b-label", default="cloneB")
    ap.add_argument("--label", default="concordant", help="output filename prefix")
    ap.add_argument("--directions", choices=["both", "gained", "lost"], default="both")
    ap.add_argument("--anchor", choices=["a", "b"], default="a",
                    help="which clone's coords/log2FC the concordant set carries")
    ap.add_argument("--slop", type=int, default=250)
    ap.add_argument("--build-slop", type=int, default=0)
    ap.add_argument("--write", metavar="DIR", default=None)
    a = ap.parse_args()

    au, ad = parse_de(a.a_up), parse_de(a.a_down)
    bu, bd = parse_de(a.b_up), parse_de(a.b_down)

    print(f"Two-clone concordance: {a.a_label} (anchor={a.anchor=='a'}) vs {a.b_label}")
    print("KO peak-level clone concordance was ~26% -- use that as the yardstick.")
    if a.directions in ("both", "gained"):
        report("GAINED (up_regulated)", au, bu, a.a_label, a.b_label, a.slop)
    if a.directions in ("both", "lost"):
        report("LOST (down_regulated)", ad, bd, a.a_label, a.b_label, a.slop)

    if a.write:
        os.makedirs(a.write, exist_ok=True)
        anchor_up, other_up = (au, bu) if a.anchor == "a" else (bu, au)
        anchor_dn, other_dn = (ad, bd) if a.anchor == "a" else (bd, ad)
        print(f"\nBuilding concordant sets (anchor={a.a_label if a.anchor=='a' else a.b_label}, "
              f"overlap +/-{a.build_slop}bp)")
        if a.directions in ("both", "gained"):
            write_set(overlapping(anchor_up, other_up, a.build_slop), a.write, f"{a.label}_concordant_gained")
        if a.directions in ("both", "lost"):
            write_set(overlapping(anchor_dn, other_dn, a.build_slop), a.write, f"{a.label}_concordant_lost")
        print(f"  -> {a.write}")


if __name__ == "__main__":
    main()
