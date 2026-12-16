#!/usr/bin/env python3
"""
FileName: compare_runs.py

Author: Christopher M. Rogers (https://github.com/RogersChrisM/)

Description:
    Compare a new pipeline run against a frozen reference run: the v1.0
    acceptance test. Every data output of the reference run must exist in the new
    run and match it. Text outputs that differ byte-wise are re-compared field by
    field, so float formatting (1e-6 relative tolerance) and absolute path prefixes
    do not count. .gz files are compared decompressed. Skipped: logs, run state,
    images/html (they embed timestamps) and --skip-dir folders.

Params:
    REF_RUN, NEW_RUN (required) : reference and new run directories.
    --alias OLD=NEW             : path prefix rewritten before comparing.
    --rtol                      : relative tolerance for numbers. Default 1e-6.
    --skip-dir NAME             : folder name to skip. Default 13_figures.

Script Requirements:
    Python 3 standard library

Associated Package:
    HATKit

First version: 2026-11-06
Revised 2026-12-04: header and docstrings in the HATKit house style

Usage:
    python3 tools/compare_runs.py REF_RUN NEW_RUN --alias /research_jude/rgs01_jude=//research/rgs02
    Exit 0 if nothing is MISSING or DIFF.
"""
import argparse
import gzip
import hashlib
import math
import os
import sys

SKIP_EXT = {".png", ".pdf", ".svg", ".html", ".log", ".out", ".err"}
SKIP_NAMES = {"pipeline_state.json", "run.log"}
TEXT_EXT = {".tsv", ".txt", ".bed", ".csv", ".tab", ".narrowpeak", ".json", ".meme",
            ".motif", ".motifs", ".gz", ""}


def md5(path):
    """
    MD5 of a file, read in chunks.

    Params:
        - path (str): file.

    Returns:
        - digest (str): hex MD5.
    """
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def opener(path):
    """
    Open a text file, decompressing .gz transparently.

    Params:
        - path (str): file.

    Returns:
        - handle (file object): text-mode handle.
    """
    return gzip.open(path, "rt", errors="replace") if path.endswith(".gz") \
        else open(path, errors="replace")


def fields_equal(a, b, rtol):
    """
    Compare two fields as numbers when both parse, else as strings.

    Params:
        - a, b (str): field values.
        - rtol (float): relative tolerance.

    Returns:
        - equal (bool): True if equal within tolerance (NaN equals NaN).
    """
    if a == b:
        return True
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False
    if math.isnan(x) and math.isnan(y):
        return True
    return math.isclose(x, y, rel_tol=rtol, abs_tol=1e-12)


def text_compare(ref, new, subs, rtol):
    """
    Compare two text files line by line and field by field.

    Params:
        - ref, new (str): files.
        - subs (list of tuple): (old, new) prefixes replaced in both lines.
        - rtol (float): relative tolerance.

    Function Calls:
        - opener(), fields_equal().

    Returns:
        - diff (tuple | None): None if equivalent, else (line number, ref line, new line).
    """
    with opener(ref) as fa, opener(new) as fb:
        n = 0
        while True:
            la, lb = fa.readline(), fb.readline()
            n += 1
            if not la and not lb:
                return None
            for old, rep in subs:
                la = la.replace(old, rep)
                lb = lb.replace(old, rep)
            if la == lb:
                continue
            ta, tb = la.rstrip("\n").split("\t"), lb.rstrip("\n").split("\t")
            if len(ta) != len(tb) or not all(fields_equal(x, y, rtol) for x, y in zip(ta, tb)):
                return n, la.rstrip()[:160], lb.rstrip()[:160]


def walk(root, skip_dirs):
    """
    List the comparable files under a run directory.

    Params:
        - root (str): run directory.
        - skip_dirs (set of str): folder names to skip (logs is always skipped).

    Returns:
        - paths (generator of str): paths relative to root.
    """
    for d, dirs, files in os.walk(root):
        dirs[:] = [x for x in dirs if x not in skip_dirs and x != "logs"]
        for f in files:
            if f in SKIP_NAMES or os.path.splitext(f)[1].lower() in SKIP_EXT:
                continue
            yield os.path.relpath(os.path.join(d, f), root)


def main():
    """
    Compare every reference file and report MISSING / DIFF.

    Function Calls:
        - walk(), md5(), text_compare().

    Results:
        - stdout: one line per MISSING or DIFF file; summary on stderr; exit 1 on any.
    """
    ap = argparse.ArgumentParser(description="Compare a new pipeline run against a frozen reference run.")
    ap.add_argument("ref")
    ap.add_argument("new")
    ap.add_argument("--alias", action="append", default=[], metavar="OLD=NEW")
    ap.add_argument("--rtol", type=float, default=1e-6)
    ap.add_argument("--skip-dir", action="append", default=None, metavar="NAME")
    args = ap.parse_args()
    skip_dirs = set(args.skip_dir or ["13_figures"])

    ref, new = os.path.abspath(args.ref), os.path.abspath(args.new)
    subs = [tuple(a.split("=", 1)) for a in args.alias]
    subs += [(ref, "<RUN>"), (new, "<RUN>")]

    counts = {"SAME": 0, "EQUIV": 0, "DIFF": 0, "MISSING": 0}
    ref_files = sorted(walk(ref, skip_dirs))
    for rel in ref_files:
        a, b = os.path.join(ref, rel), os.path.join(new, rel)
        if not os.path.isfile(b):
            status, detail = "MISSING", ""
        elif md5(a) == md5(b):
            status, detail = "SAME", ""
        elif os.path.splitext(rel.lower().replace(".gz", ""))[1] in TEXT_EXT:
            d = text_compare(a, b, subs, args.rtol)
            status = "EQUIV" if d is None else "DIFF"
            detail = "" if d is None else f"line {d[0]}\n    ref: {d[1]}\n    new: {d[2]}"
        else:
            status, detail = "DIFF", "binary"
        counts[status] += 1
        if status in ("DIFF", "MISSING"):
            print(f"{status}\t{rel}" + (f"\t{detail}" if detail else ""))

    extra = sorted(set(walk(new, skip_dirs)) - set(ref_files))
    print(f"\n{len(ref_files)} reference files: " +
          ", ".join(f"{k} {v}" for k, v in counts.items()) +
          f"; {len(extra)} files only in new run", file=sys.stderr)
    sys.exit(1 if counts["DIFF"] or counts["MISSING"] else 0)


if __name__ == "__main__":
    main()
