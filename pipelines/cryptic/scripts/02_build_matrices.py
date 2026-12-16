#!/usr/bin/env python3
"""
02_build_matrices.py  —  cryptic-site x database accessibility matrices.

The overlap hub. Takes the frozen cryptic BED and one directory per database
(each *.bed inside = one cell type) and, per cell-type bed, runs:

    bedtools intersect -wa -u -a CRYPTIC -b CELLTYPE

emitting the cryptic records that overlap. Builds, from the full cryptic index:
    <db>_matrix.tsv    rows = chr:start-end, cols = cell types, 0/1
    master_matrix.tsv  rows = chr:start-end, cols = databases, 0/1  (OR per db)
Audit beds (the labeled overlapping records) go to {db_dir}/cryptic_intersect/.

Config (wrapper exports; --flags override for standalone use):
    CRYPTIC_BED          -> --cryptic
    DB_DIRS              -> --dirs   (space-separated)
    OVERLAP_MATRIX_DIR   -> --outdir

Fold-in of build_accessibility_matrices.py: reads os.environ, renamed to the
NN_ convention, and no longer carries a hardcoded peak count — the matrix index
is whatever the cryptic bed contains (89), asserted at step 90.

Deps: pandas, numpy, bedtools on PATH.
"""
import argparse
import glob
import os
import subprocess

import pandas as pd


def read_cryptic_ids(path):
    """Ordered chr:start-end ids for every cryptic site (the matrix index)."""
    ids = []
    with open(path) as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith(("#", "track", "browser")):
                continue
            f = ln.rstrip("\n").split("\t")
            ids.append(f"{f[0]}:{f[1]}-{f[2]}")
    if len(ids) != len(set(ids)):
        raise SystemExit("cryptic bed has duplicate coordinates; dedupe first")
    return ids


def intersect_hits(cryptic, ctbed):
    """bedtools intersect -wa -u; return overlapping cryptic BED3 lines."""
    out = subprocess.run(
        ["bedtools", "intersect", "-wa", "-u", "-a", cryptic, "-b", ctbed],
        capture_output=True, text=True, check=True).stdout.splitlines()
    return [ln for ln in out if ln.strip()]


def process_dir(cryptic, cryptic_ids, d):
    # DB label = directory basename, but skip a trailing genome-build component:
    # ENTEx beds live in .../entex/hg19, so a bare basename would mislabel the DB
    # 'hg19'. This label becomes the master-matrix column and the fig3d bar.
    dirname = os.path.basename(os.path.normpath(d))
    if dirname.lower() in ("hg19", "hg38", "hg38tohg19", "beds"):
        dirname = os.path.basename(os.path.dirname(os.path.normpath(d)))
    audit = os.path.join(d, "cryptic_intersect")
    os.makedirs(audit, exist_ok=True)
    beds = sorted(glob.glob(os.path.join(d, "*.bed")))   # non-recursive
    if not beds:
        raise SystemExit(f"[{dirname}] no *.bed in {d}")

    cols, idset = {}, set(cryptic_ids)
    for b in beds:
        label = os.path.splitext(os.path.basename(b))[0]
        hits = intersect_hits(cryptic, b)
        with open(os.path.join(audit, f"{label}.bed"), "w") as out:
            for ln in hits:
                f = ln.rstrip("\n").split("\t")
                out.write(f"{f[0]}\t{f[1]}\t{f[2]}\t{label}\n")
        hit_ids = {f"{l.split(chr(9))[0]}:{l.split(chr(9))[1]}-{l.split(chr(9))[2]}"
                   for l in hits}
        unknown = hit_ids - idset
        if unknown:
            raise SystemExit(f"[{dirname}/{label}] intersect produced ids absent "
                             f"from cryptic index (e.g. {next(iter(unknown))})")
        cols[label] = [1 if cid in hit_ids else 0 for cid in cryptic_ids]
        print(f"  [{dirname}] {label}: {sum(cols[label])}/{len(cryptic_ids)} accessible")

    df = pd.DataFrame(cols, index=cryptic_ids)
    df.index.name = "location"
    return dirname, df


def main():
    ap = argparse.ArgumentParser(description="cryptic x database accessibility matrices")
    ap.add_argument("--cryptic", default=os.environ.get("CRYPTIC_BED"),
                    help="frozen cryptic BED3 (env: CRYPTIC_BED)")
    ap.add_argument("--dirs", nargs="+",
                    default=(os.environ.get("DB_DIRS", "").split() or None),
                    help="one directory per database (env: DB_DIRS, space-separated)")
    ap.add_argument("--outdir", default=os.environ.get("OVERLAP_MATRIX_DIR", "matrices"),
                    help="output dir (env: OVERLAP_MATRIX_DIR)")
    a = ap.parse_args()
    if not a.cryptic or not a.dirs:
        ap.error("need --cryptic and --dirs (or CRYPTIC_BED / DB_DIRS in env)")
    os.makedirs(a.outdir, exist_ok=True)

    cryptic_ids = read_cryptic_ids(a.cryptic)
    print(f"cryptic index: {len(cryptic_ids)} sites")

    master = {}
    for d in a.dirs:
        dirname, df = process_dir(a.cryptic, cryptic_ids, d)
        df.to_csv(os.path.join(a.outdir, f"{dirname}_matrix.tsv"), sep="\t")
        print(f"wrote {dirname}_matrix.tsv  ({df.shape[0]} sites x {df.shape[1]} cell types)")
        master[dirname] = (df.sum(axis=1) > 0).astype(int).values

    master_df = pd.DataFrame(master, index=cryptic_ids)
    master_df.index.name = "location"
    master_df.to_csv(os.path.join(a.outdir, "master_matrix.tsv"), sep="\t")
    print(f"wrote master_matrix.tsv  ({master_df.shape[0]} sites x {master_df.shape[1]} databases)")


if __name__ == "__main__":
    main()
