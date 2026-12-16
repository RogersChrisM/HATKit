#!/usr/bin/env python3
"""
FileName: data_manifest.py

Author: Christopher M. Rogers (https://github.com/RogersChrisM/)

Description:
    Record, or verify, the exact input files a pipeline ran on: relative path,
    size and MD5 of each. Paths are stored relative to --base, so a manifest stays
    valid wherever the data is mounted. Stdlib only, so it also runs on macOS.

Params:
    --base (required)  : directory paths are recorded relative to.
    --samples          : samples.tsv; adds it and every path in its --cols columns.
    --cols             : samples.tsv path columns. Default bam,bw,consensus_peaks.
    --verify MANIFEST  : re-hash every listed file; exit 1 on any missing or changed.
    FILE ...           : extra files, relative to --base (globs expanded by the shell).

Script Requirements:
    Python 3 standard library

Associated Package:
    HATKit

First version: 2026-11-06
Revised 2026-12-04: header and docstrings in the HATKit house style

Usage:
    python3 tools/data_manifest.py --base . --samples samples.tsv MOTIFS/* > manifests/wt_data.tsv
    python3 tools/data_manifest.py --base "$HATKIT_REF_DIR" \\
        hg19.fa hg19.chrom.sizes hg19.blacklist.bed > manifests/hg19_ref.tsv
    python3 tools/data_manifest.py --verify manifests/wt_data.tsv --base /path/to/wt/data_final
"""
import argparse
import csv
import hashlib
import os
import sys


def md5(path, bufsize=1 << 20):
    """
    MD5 of a file, read in chunks.

    Params:
        - path (str): file.
        - bufsize (int): read size in bytes. Default 1 MiB.

    Returns:
        - digest (str): hex MD5.
    """
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(bufsize), b""):
            h.update(chunk)
    return h.hexdigest()


def rel_to_base(path, base):
    """
    Express a path relative to --base; refuse paths outside it.

    Params:
        - path (str): absolute, or relative to base.
        - base (str): manifest base directory.

    Returns:
        - rel (str): path relative to base.
    """
    full = path if os.path.isabs(path) else os.path.join(base, path)
    full = os.path.realpath(full)
    rel = os.path.relpath(full, os.path.realpath(base))
    if rel.startswith(".."):
        sys.exit(f"ERROR: {path} is outside --base {base}; give it its own manifest")
    return rel


def paths_from_samples(tsv, cols):
    """
    Collect the file paths listed in a samples.tsv.

    Params:
        - tsv (str): samples.tsv.
        - cols (list of str): columns holding paths.

    Returns:
        - paths (list of str): every non-empty path, in row order.
    """
    with open(tsv) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    missing = [c for c in cols if rows and c not in rows[0]]
    if missing:
        sys.exit(f"ERROR: {tsv} lacks column(s): {', '.join(missing)}")
    return [r[c] for r in rows for c in cols if r.get(c)]


def record(args):
    """
    Write a manifest to stdout.

    Params:
        - args (argparse.Namespace): parsed arguments.

    Function Calls:
        - paths_from_samples(), rel_to_base(), md5().

    Results:
        - stdout: relpath, size, md5 per file; progress on stderr.
    """
    base = args.base
    paths = []
    if args.samples:
        paths.append(args.samples)
        paths += paths_from_samples(os.path.join(base, args.samples)
                                    if not os.path.isabs(args.samples) else args.samples,
                                    args.cols.split(","))
    paths += args.files
    seen = set()
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(["relpath", "size", "md5"])
    for p in paths:
        rel = rel_to_base(p, base)
        if rel in seen:
            continue
        seen.add(rel)
        full = os.path.join(base, rel)
        if not os.path.isfile(full):
            sys.exit(f"ERROR: not a file: {full}")
        print(f"hashing {rel}", file=sys.stderr)
        out.writerow([rel, os.path.getsize(full), md5(full)])


def verify(args):
    """
    Check every file in a manifest.

    Params:
        - args (argparse.Namespace): parsed arguments.

    Function Calls:
        - md5().

    Results:
        - stdout: OK / MISSING / SIZE_DIFFERS / MD5_DIFFERS per file; exits 1 on any mismatch.
    """
    bad = 0
    with open(args.verify) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for r in rows:
        full = os.path.join(args.base, r["relpath"])
        if not os.path.isfile(full):
            status = "MISSING"
        elif os.path.getsize(full) != int(r["size"]):
            status = "SIZE_DIFFERS"
        elif md5(full) != r["md5"]:
            status = "MD5_DIFFERS"
        else:
            status = "OK"
        bad += status != "OK"
        print(f"{status}\t{r['relpath']}")
    print(f"{len(rows) - bad}/{len(rows)} files match", file=sys.stderr)
    sys.exit(1 if bad else 0)


def main():
    """
    Parse arguments and record or verify.

    Function Calls:
        - record(), verify().
    """
    ap = argparse.ArgumentParser(description="Record or verify the input files a pipeline ran on.")
    ap.add_argument("--base", required=True, help="directory paths are recorded relative to")
    ap.add_argument("--samples", help="samples.tsv whose path columns are included")
    ap.add_argument("--cols", default="bam,bw,consensus_peaks", help="samples.tsv path columns")
    ap.add_argument("--verify", metavar="MANIFEST", help="check files against a manifest")
    ap.add_argument("files", nargs="*", help="extra files, relative to --base")
    args = ap.parse_args()
    verify(args) if args.verify else record(args)


if __name__ == "__main__":
    main()
