#!/usr/bin/env python3
"""
anchor_registry.py
C1 -- the durable guard against stale headline numbers propagating from a
pipeline nobody re-ran. Recomputes every Chapter-7 anchor number from the FROZEN
artifacts and asserts it against a committed baseline (anchors.tsv).

WHY THIS IS AN ASSERT, NOT A WARN (unlike 00's count drift):
    00 warns on count drift because pinning a biological expectation (55,595) is
    the skew we avoid -- the data decides the number. This tool is different: it
    asserts that the number the DISCUSSION CITES still equals what the frozen
    artifacts actually contain. A mismatch means either the prose is stale or a
    frozen input changed without the numbers being refreshed -- exactly the
    failure that put 6,015 / 94 / 52 / 894 into a chapter after an un-rerun
    pipeline. On --check a mismatch is a hard fail (red CI); to accept a genuine
    change you re-run --write and commit the new anchors.tsv, which makes the
    change an explicit, reviewed act rather than a silent drift.

ANCHORS (each recomputed from a frozen source; all values are recomputed, never
hardcoded here -- the baseline lives in anchors.tsv):
    master_universe_loci   rows of <run>/01_universe/master_universe.bed
    competition            model_class==competition in 02_membership/class_counts.tsv
    <class>                any other model_class row in class_counts.tsv (emitted for all)
    dtag_gained            data rows of $DTAG_GAINED
    dtag_lost              data rows of $DTAG_LOST
    miniaid_gained         data rows of $MINIAID_UP
    ko_gained              data rows of $KO_GAINED_SET
    wt_canonical_total     total regions across the 8 WT subclass BEDs ($WT_SUBCLASS_DIR)

USAGE
    # record/update the baseline after an intentional re-freeze:
    anchor_registry.py --run-dir <run> --write   [--anchors anchors.tsv]
    # assert (CI): recompute and compare to the committed baseline:
    anchor_registry.py --run-dir <run> --check   [--anchors anchors.tsv]

Dependency-free (stdlib only). --check exits non-zero on any mismatch/missing.
"""

import argparse
import os
import sys


def data_rows(path):
    """Count non-comment, non-blank lines minus a header if the first such line
    looks like a header (has no digit in a coord-ish field). Conservative: we
    count all non-comment/non-blank lines, then subtract 1 if the first one is a
    header. BED files have no header; TSVs do."""
    if not path or not os.path.exists(path):
        return None
    lines = []
    with open(path) as fh:
        for ln in fh:
            if ln.strip() and not ln.startswith(("#", "track", "browser")):
                lines.append(ln)
    if not lines:
        return 0
    first = lines[0].split("\t")
    # header heuristic: a header's 2nd/3rd field is non-numeric (start/end are ints in data)
    def _is_int(x):
        try:
            int(x); return True
        except ValueError:
            return False
    has_header = len(first) >= 3 and not (_is_int(first[1].strip()) and _is_int(first[2].strip()))
    return len(lines) - (1 if has_header else 0)


def bed_rows(path):
    """Count BED rows (no header)."""
    if not path or not os.path.exists(path):
        return None
    n = 0
    with open(path) as fh:
        for ln in fh:
            if ln.strip() and not ln.startswith(("#", "track", "browser")):
                n += 1
    return n


def class_counts(path):
    """model_class -> n from class_counts.tsv (header: model_class<TAB>n)."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    with open(path) as fh:
        header = fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 2:
                try:
                    out[f[0]] = int(f[1])
                except ValueError:
                    pass
    return out


def wt_canonical_total(subclass_dir):
    if not subclass_dir or not os.path.isdir(subclass_dir):
        return None
    total = 0
    for f in os.listdir(subclass_dir):
        if f.endswith(".bed"):
            total += bed_rows(os.path.join(subclass_dir, f)) or 0
    return total


def compute_anchors(run_dir):
    """Recompute every anchor from frozen artifacts. Returns {name: value}."""
    a = {}
    # universe
    a["master_universe_loci"] = bed_rows(os.path.join(run_dir, "01_universe", "master_universe.bed"))
    # model classes (emit every class present, so new classes are caught too)
    cc = class_counts(os.path.join(run_dir, "02_membership", "class_counts.tsv"))
    for cls, n in cc.items():
        a[f"class.{cls}"] = n
    # per-system frozen sets (from env, the same vars 00/steps consume)
    a["dtag_gained"] = data_rows(os.environ.get("DTAG_GAINED", ""))
    a["dtag_lost"] = data_rows(os.environ.get("DTAG_LOST", ""))
    a["miniaid_gained"] = data_rows(os.environ.get("MINIAID_UP", ""))
    a["ko_gained"] = data_rows(os.environ.get("KO_GAINED_SET", ""))
    a["wt_canonical_total"] = wt_canonical_total(os.environ.get("WT_SUBCLASS_DIR", ""))
    # drop anchors we couldn't compute (source absent) so --write records only real ones
    return {k: v for k, v in a.items() if v is not None}


def read_anchors(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        header = fh.readline()
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 2:
                try:
                    out[f[0]] = int(f[1])
                except ValueError:
                    pass
    return out


def write_anchors(path, anchors):
    with open(path, "w") as fh:
        fh.write("anchor\tvalue\n")
        for k in sorted(anchors):
            fh.write(f"{k}\t{anchors[k]}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--anchors", default=None,
                    help="baseline file (default: <run-dir>/anchors.tsv)")
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true", help="record/update the baseline")
    mode.add_argument("--check", action="store_true", help="assert against the baseline (CI)")
    args = ap.parse_args()

    anchors_path = args.anchors or os.path.join(args.run_dir, "anchors.tsv")
    current = compute_anchors(args.run_dir)

    if args.write:
        write_anchors(anchors_path, current)
        print(f"anchor_registry: wrote {len(current)} anchors -> {anchors_path}")
        for k in sorted(current):
            print(f"  {k:<28} {current[k]}")
        return 0

    # --check
    baseline = read_anchors(anchors_path)
    if not baseline:
        print(f"anchor_registry: no baseline at {anchors_path} -- run --write first "
              f"(after an intentional re-freeze).", file=sys.stderr)
        return 2

    mism, missing, added = [], [], []
    for k in sorted(set(baseline) | set(current)):
        b, c = baseline.get(k), current.get(k)
        if b is None:
            added.append((k, c))
        elif c is None:
            missing.append((k, b))
        elif b != c:
            mism.append((k, b, c))

    print(f"anchor_registry --check  ({len(current)} recomputed vs {len(baseline)} baseline)")
    for k, b, c in mism:
        print(f"  [DRIFT] {k}: baseline={b}  recomputed={c}")
    for k, b in missing:
        print(f"  [MISSING] {k}: baseline={b}, not recomputable now (frozen source gone?)")
    for k, c in added:
        print(f"  [NEW] {k}={c} not in baseline (new class/anchor since --write)")

    if mism or missing or added:
        print("\nanchor_registry: FAILED -- headline numbers disagree with the committed "
              "baseline. If this change is intentional, re-run with --write and commit "
              "anchors.tsv; otherwise a stale input or un-rerun pipeline is in play.")
        return 1

    print("anchor_registry: OK -- every anchor matches the committed baseline.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
