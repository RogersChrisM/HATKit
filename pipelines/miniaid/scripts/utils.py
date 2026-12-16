#!/usr/bin/env python3
"""
utils.py — shared Python utilities for the BCL11A-miniAID (Ch5) pipeline.

Created 2026-07-17. Ch5 previously had NO utils.py: every step hand-rolled its
own subclass assignment, HOMER column detection, and coordinate handling. That
is why the class vocabulary drifted into four mutually incompatible spellings
across steps 10/11/12/13/17/18/19, why step 10 wrote HOMER 1-based coordinates
straight into BED files, and why steps 16/18/20 detect DESeq2 columns with
three different rule sets.

═══════════════════════════════════════════════════════════════════════════════
 SUBCLASS SCHEMA — read this before touching anything below
═══════════════════════════════════════════════════════════════════════════════

There are TWO WT subclass file sets and they are NOT interchangeable:

  subclasses/     NF-YA-INCLUSIVE, 8 BEDs. The SOURCE set.
  subclasses_bg/  NF-YA-EXCLUSIVE, 4 BEDs. Collapsed FROM the source, frozen by
                  make_collapsed_subclasses.py so Ch3/Ch4/Ch5 collapse
                  IDENTICALLY.

The collapse is exactly "drop the NF-YA dimension" — verified against the KO
session's published counts, which reproduce to the peak:

    atac_only    644 = atac_only    536 + nfya_only         108
    gata1_only  1151 = gata1_only   968 + gata1_nfya        183
    bcl11a_only  173 = bcl11a_only  143 + bcl11a_nfya        30
    bcl11a_gata1 372 = bcl11a_gata1 262 + bcl11a_gata1_nfya 110

THE TRAP: BG_SUBCLASS_HIERARCHY is a strict SUBSET of FULL_SUBCLASS_HIERARCHY,
so every filename in subclasses_bg/ is also a legal filename in subclasses/.
A name-only check CANNOT tell the two sets apart, and a zero-BED guard will not
fire because four of eight are present. Both directions are silent corruptions:

  * scheme=full pointed at the collapsed set
      -> four BEDs "missing", genuine bcl11a_gata1_nfya peaks relabelled
         bcl11a_gata1.
  * BG_DIR pointed at the 8-class set
      -> assignment runs against UN-collapsed BEDs and every triple-positive
         silently vanishes from bcl11a_gata1.

The ONLY evidence a directory is the NF-YA-inclusive source is the presence of
the four NF-YA-aware names. That is NFYA_AWARE_SUBCLASSES, and
classify_subclass_dir() is the only sanctioned way to identify a directory.

OUTPUT CONVENTION: the PRIMARY (NF-YA-exclusive, 4-class) result goes in the
step directory; the NF-YA-inclusive (8-class) view goes in an nfya/ subdir with
_nfya-suffixed filenames. Both are generated NATIVELY via independent BED-level
assignment — never by relabeling one from the other. Use assign_subclass_dual()
and nfya_outdir().
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

import pandas as pd


# ═══════════════════════════════════════════════════════════════════════════
#  Subclass vocabulary — LOCKED. Do not spell these any other way.
# ═══════════════════════════════════════════════════════════════════════════
# Ordered least- to most-specific: later entries win when a peak overlaps more
# than one class BED.
FULL_SUBCLASS_HIERARCHY = [
    "atac_only",
    "nfya_only",
    "gata1_only",
    "bcl11a_only",
    "gata1_nfya",
    "bcl11a_nfya",
    "bcl11a_gata1",
    "bcl11a_gata1_nfya",
]

BG_SUBCLASS_HIERARCHY = [
    "atac_only",
    "gata1_only",
    "bcl11a_only",
    "bcl11a_gata1",
]

# The only discriminator between the two file sets (see module docstring).
NFYA_AWARE_SUBCLASSES = [c for c in FULL_SUBCLASS_HIERARCHY
                         if c not in BG_SUBCLASS_HIERARCHY]

UNASSIGNED = "unassigned"

# How the 8-class set collapses to the 4-class set. Verified arithmetically
# against the KO session's counts (see module docstring).
COLLAPSE_MAP = {
    "atac_only":    ["atac_only", "nfya_only"],
    "gata1_only":   ["gata1_only", "gata1_nfya"],
    "bcl11a_only":  ["bcl11a_only", "bcl11a_nfya"],
    "bcl11a_gata1": ["bcl11a_gata1", "bcl11a_gata1_nfya"],
}

# ---------------------------------------------------------------------------
# SINGLE SOURCE OF TRUTH for class colours across every Ch5 figure, matching the
# Ch3 (WT) locked palette so the co-occupancy classes read identically chapter-
# to-chapter. Okabe-Ito (colorblind-safe):
#   co-occupied (bcl11a_gata1) -> reddish purple  #CC79A7
#   BCL11A only                -> blue            #0072B2
#   GATA1 only                 -> vermillion      #D55E00
#   ATAC only (unbound)        -> grey            #999999
# NF-YA classes (supplement only) take the remaining Okabe-Ito hues.
# Every categorical use MUST also carry a redundant non-colour cue (hatch,
# marker, or direct label) so figures survive greyscale / CVD.
SUBCLASS_COLORS = {
    "bcl11a_gata1_nfya": "#000000",   # black      (supplement only)
    "bcl11a_gata1":      "#CC79A7",   # reddish purple
    "bcl11a_nfya":       "#56B4E9",   # sky        (supplement only)
    "gata1_nfya":        "#E69F00",   # orange     (supplement only)
    "bcl11a_only":       "#0072B2",   # blue
    "gata1_only":        "#D55E00",   # vermillion
    "nfya_only":         "#009E73",   # green      (supplement only)
    "atac_only":         "#999999",   # grey
    UNASSIGNED:          "#999999",   # grey (same as atac_only; unbound)
}

SUBCLASS_LABELS = {
    "bcl11a_gata1_nfya": "BCL11A+\nGATA1+\nNF-YA",
    "bcl11a_gata1":      "BCL11A+\nGATA1",
    "bcl11a_nfya":       "BCL11A+\nNF-YA",
    "gata1_nfya":        "GATA1+\nNF-YA",
    "bcl11a_only":       "BCL11A\nonly",
    "gata1_only":        "GATA1\nonly",
    "nfya_only":         "NF-YA\nonly",
    "atac_only":         "ATAC\nonly",
    UNASSIGNED:          "unassigned",
}

SCHEME_BG   = "bcl11a_gata1"   # 4-class, NF-YA-exclusive  (PRIMARY)
SCHEME_FULL = "full"           # 8-class, NF-YA-inclusive


def hierarchy_for(scheme: str):
    if scheme == SCHEME_BG:
        return list(BG_SUBCLASS_HIERARCHY)
    if scheme == SCHEME_FULL:
        return list(FULL_SUBCLASS_HIERARCHY)
    raise ValueError(f"unknown scheme {scheme!r}; expected "
                     f"{SCHEME_BG!r} or {SCHEME_FULL!r}")


def main_subclasses_for(scheme: str):
    """BCL11A-containing classes, for primary figure panels."""
    if scheme == SCHEME_BG:
        return ["bcl11a_gata1", "bcl11a_only"]
    if scheme == SCHEME_FULL:
        return ["bcl11a_gata1_nfya", "bcl11a_gata1", "bcl11a_nfya", "bcl11a_only"]
    raise ValueError(f"unknown scheme {scheme!r}")


def env_scheme() -> str:
    """PRIMARY scheme, from SUBCLASS_SCHEME. Defaults to NF-YA-exclusive."""
    return os.environ.get("SUBCLASS_SCHEME", SCHEME_BG)


def other_scheme(scheme: str) -> str:
    return SCHEME_FULL if scheme == SCHEME_BG else SCHEME_BG


# ═══════════════════════════════════════════════════════════════════════════
#  Directory classification and resolution
# ═══════════════════════════════════════════════════════════════════════════

def classify_subclass_dir(d: str):
    """
    Identify which WT subclass file set a directory holds.

    Returns (kind, present) where kind is one of:
        'nfya_inclusive'  all 8 BEDs            -> subclasses/
        'nfya_exclusive'  exactly the 4 BEDs    -> subclasses_bg/
        'partial'         some BEDs, matching neither set exactly
        'none'            no recognised BEDs, or not a directory
    """
    if not d or not os.path.isdir(d):
        return "none", set()
    present = {c for c in FULL_SUBCLASS_HIERARCHY
               if os.path.exists(os.path.join(d, f"{c}.bed"))}
    if not present:
        return "none", present
    if present == set(FULL_SUBCLASS_HIERARCHY):
        return "nfya_inclusive", present
    if present == set(BG_SUBCLASS_HIERARCHY):
        return "nfya_exclusive", present
    return "partial", present


def wt_subclass_dir(explicit: str = "") -> str:
    """
    Directory holding the 8 NF-YA-INCLUSIVE WT subclass BEDs (subclasses/).

    This is the SOURCE set. scheme='full' assigns against it directly, and the
    4-class collapse derives FROM it. It is NOT interchangeable with the
    collapsed set, whose four filenames are all legal 8-class names — so this
    resolver requires the NF-YA-aware BEDs and rejects the collapsed set by
    name, loudly, rather than silently doing the wrong thing.

    Resolution order, first NF-YA-inclusive hit wins:
        1. `explicit` argument
        2. $WT_SUBCLASS_FULL_DIR   (exported by the wrapper)
        3. $WT_DATA_DIR/subclasses
    """
    candidates = [(explicit, "explicit argument"),
                  (os.environ.get("WT_SUBCLASS_FULL_DIR", ""), "$WT_SUBCLASS_FULL_DIR"),
                  (os.path.join(os.environ.get("WT_DATA_DIR", ""), "subclasses"),
                   "$WT_DATA_DIR/subclasses")]
    candidates = [(c, src) for c, src in candidates if c]
    tried = []
    for cand, src in candidates:
        kind, present = classify_subclass_dir(cand)
        tried.append((cand, kind, present))
        if kind == "nfya_inclusive":
            return cand
        # Fall through to the next candidate, but SAY SO. Silently correcting an
        # explicitly-set path means a wrong config never surfaces — and the two
        # file sets are exactly the case where "wrong" is invisible by name.
        why = {
            "nfya_exclusive": "holds the NF-YA-EXCLUSIVE collapsed 4-class set, "
                              "not the 8-class source",
            "partial":        f"partial set; missing "
                              f"{', '.join(sorted(set(FULL_SUBCLASS_HIERARCHY) - present))}",
            "none":           "no subclass BEDs found",
        }[kind]
        print(f"  WARNING: rejecting {src} ({cand}) — {why}", file=sys.stderr)

    lines = ["Could not resolve the NF-YA-INCLUSIVE WT subclass directory.",
             f"Required BEDs ({len(FULL_SUBCLASS_HIERARCHY)}): "
             f"{', '.join(c + '.bed' for c in FULL_SUBCLASS_HIERARCHY)}"]
    for cand, kind, present in tried:
        if kind == "nfya_exclusive":
            lines.append(
                f"  REJECTED {cand}\n"
                f"    -> holds exactly the 4 collapsed BEDs. That is the "
                f"NF-YA-EXCLUSIVE set (subclasses_bg/), not the 8-class source.\n"
                f"    -> every name in it is also a legal 8-class name, which is "
                f"why this check is by NF-YA-aware name and not by count.")
        elif kind == "partial":
            missing = sorted(set(FULL_SUBCLASS_HIERARCHY) - present)
            lines.append(f"  REJECTED {cand}\n"
                         f"    -> partial set; missing: {', '.join(missing)}")
        else:
            lines.append(f"  REJECTED {cand}  -> no subclass BEDs found")
    raise FileNotFoundError("\n".join(lines))


def _manifest_for(src_dir: str, names) -> dict:
    """size+mtime fingerprint of the source BEDs, for staleness detection."""
    man = {}
    for n in names:
        p = os.path.join(src_dir, f"{n}.bed")
        st = os.stat(p)
        man[n] = {"size": st.st_size, "mtime": int(st.st_mtime)}
    man["_src"] = os.path.realpath(src_dir)
    return man


# ── Contig filtering ─────────────────────────────────────────────────────────
CANONICAL_CONTIG_RE = re.compile(r"^chr([0-9]+|X|Y)$")
PRIMARY_CONTIG_RE   = re.compile(r"^chr([0-9]+|X|Y|M)$")


def contig_filter_re(mode: str):
    """Regex a contig must match to survive, or None for 'none'."""
    if mode in ("", "none"):
        return None
    if mode == "canonical":
        return CANONICAL_CONTIG_RE
    if mode == "primary":
        return PRIMARY_CONTIG_RE
    raise ValueError(f"CONTIG_FILTER must be canonical|primary|none, "
                     f"got {mode!r}")


def filter_contigs_df(df, mode: str = None, chrom_col: str = "chrom",
                      label: str = "peaks", verbose: bool = True):
    """
    Drop rows on non-canonical contigs, and SAY how many.

    Must be applied consistently with the subclass build. If the subclasses are
    canonical-only and the DA peaks are not, every DA peak on an alt haplotype
    falls into `unassigned` — which then means two different things at once.
    """
    if mode is None:
        mode = os.environ.get("CONTIG_FILTER", "canonical")
    rx = contig_filter_re(mode)
    if rx is None:
        if verbose:
            print(f"  contig filter: none — {label} kept as-is ({len(df)})")
        return df
    keep = df[chrom_col].astype(str).str.match(rx)
    dropped = df[~keep]
    if len(dropped) and verbose:
        by = dropped[chrom_col].value_counts()
        print(f"  contig filter ({mode}): dropped {len(dropped)}/{len(df)} {label}")
        for c, n in by.head(5).items():
            print(f"    {c}: {n}")
        if len(by) > 5:
            print(f"    ... and {len(by) - 5} more contigs")
    elif verbose:
        print(f"  contig filter ({mode}): all {len(df)} {label} on canonical contigs")
    return df[keep].copy()


def verify_contigs_df(df, mode: str = None, chrom_col: str = "chrom",
                      label: str = "peaks", verbose: bool = True):
    """
    Verify-and-warn contig check, for use DOWNSTREAM of the upstream consensus
    mask (consensus_peakset.sh now canonicalizes at the chokepoint).

    Canonicalization used to happen here, in each consumer. Now the universe
    arrives already masked, so this is a safety assert, not the source of truth:
    it filters as a FALLBACK (so a stray non-canonical peak can never leak
    through to become a phantom `unassigned`), but it also WARNS loudly on any
    non-zero removal — because a non-zero removal means the upstream mask and
    this consumer disagree, which is exactly the divergence that silently
    corrupts subclass assignment.

    The fallback-filter behaviour is identical to filter_contigs_df, so 04b and
    10 (and any other consumer) stay mutually consistent by construction: they
    call the same code on the same rule. The only difference from
    filter_contigs_df is the WARNING when it has to act.
    """
    if mode is None:
        mode = os.environ.get("CONTIG_FILTER", "canonical")
    rx = contig_filter_re(mode)
    if rx is None:
        if verbose:
            print(f"  contig verify: mode=none — {label} not checked ({len(df)})")
        return df
    keep = df[chrom_col].astype(str).str.match(rx)
    n_bad = int((~keep).sum())
    if n_bad == 0:
        if verbose:
            print(f"  contig verify ({mode}): OK — all {len(df)} {label} "
                  f"canonical (upstream mask clean)")
        return df  # nothing to do; return as-is so identity is preserved
    # Non-zero removal: the upstream mask should have handled these. Shout, but
    # still filter so downstream assignment stays safe.
    by = df.loc[~keep, chrom_col].value_counts()
    print(f"  *** WARNING: contig verify ({mode}): {n_bad}/{len(df)} {label} on "
          f"NON-CANONICAL contigs — these should have been dropped upstream by "
          f"consensus_peakset.sh. Filtering as a fallback; investigate the "
          f"upstream mask.", file=sys.stderr)
    for c, n in by.head(5).items():
        print(f"      {c}: {n}", file=sys.stderr)
    if len(by) > 5:
        print(f"      ... and {len(by) - 5} more contigs", file=sys.stderr)
    return df[keep].copy()
# ═══════════════════════════════════════════════════════════════════════════

def _bedtools() -> str:
    """Path to a bedtools binary that is NOT the conda one.

    A conda-compiled bedtools links against a newer libstdc++ than the GCC
    runtime on the compute nodes provides, so calling it yields:
        bedtools: .../libstdc++.so.6: version `GLIBCXX_3.4.29' not found
    This is the exact GLIBCXX-shadowing hazard the bash steps avoid by doing
    `module load bedtools` first. 04b is python, so it cannot module-load
    itself; instead the wrapper loads the module before calling this script and
    exports BEDTOOLS_BIN, and here we:
      1. honour BEDTOOLS_BIN if it is set and not under a conda/miniconda path;
      2. otherwise walk PATH and take the first bedtools NOT under conda;
      3. only then fall back to a bare `bedtools`, so the error is legible.
    """
    def _is_conda(path: str) -> bool:
        low = path.lower()
        return "conda" in low or "miniconda" in low or "anaconda" in low

    b = os.environ.get("BEDTOOLS_BIN", "")
    if b:
        cand = b if os.path.basename(b) == "bedtools" else os.path.join(b, "bedtools")
        if os.path.exists(cand) and not _is_conda(cand):
            return cand

    for d in os.environ.get("PATH", "").split(os.pathsep):
        if not d or _is_conda(d):
            continue
        cand = os.path.join(d, "bedtools")
        if os.path.exists(cand) and os.access(cand, os.X_OK):
            return cand

    # Last resort: bare name. Whatever it resolves to, the caller now captures
    # stderr, so a GLIBCXX error will be reported rather than swallowed.
    return "bedtools"


def _normalize_bed3(src: str, dst: str):
    """Write src to dst as clean, chrom-sorted BED3.

    Drops header/comment/track lines and CRLF, keeps the first three columns,
    and sorts by (chrom, start) so an intersect against another normalised file
    shares sort order. This is the defensive normalisation step 04 applies to
    its consensus inputs; 04b needs the same, since these TF beds come straight
    from an external consensus tool and may carry narrowPeak columns.
    """
    rows = []
    with open(src) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line or line.startswith(("#", "track", "browser")):
                continue
            f = line.split("\t")
            if len(f) < 3:
                continue
            try:
                int(f[1]); int(f[2])
            except ValueError:
                continue
            rows.append((f[0], int(f[1]), int(f[2])))
    rows.sort(key=lambda r: (r[0], r[1]))
    with open(dst, "w") as fh:
        for c, s_, e in rows:
            fh.write(f"{c}\t{s_}\t{e}\n")


def build_subclass_beds(atac_bed: str, tf_beds: dict, out_dir: str,
                        contig_filter: str = "canonical",
                        verbose: bool = True) -> str:
    """
    Build the 8-class NF-YA-INCLUSIVE subclass BEDs from WT consensus peaks.

    Each WT ATAC peak is classified by WHICH of BCL11A / GATA1 / NF-YA overlap
    it. The eight classes are the eight subsets of {B, G, N}, so the result is
    MECE by construction: every ATAC peak lands in exactly one class and no
    peak lands in two.

    tf_beds: {"bcl11a": path, "gata1": path, "nfya": path}

    contig_filter is a VERIFY-AND-WARN check applied to the ATAC universe before
    classification. Upstream consensus_peakset.sh now canonicalizes at the
    chokepoint, so the universe should already be clean; this still drops any
    stray non-canonical peak as a fallback (so a leaked peak can't distort the
    MECE classification), but WARNS loudly on any non-zero removal — a non-zero
    drop means the upstream mask and this build disagree. Kept identical in rule
    to step 10's verify so 04b and 10 stay mutually consistent.
    """
    os.makedirs(out_dir, exist_ok=True)
    rx = contig_filter_re(contig_filter)

    peaks, dropped = [], 0
    dropped_contigs = {}
    with open(atac_bed) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            if rx and not rx.match(f[0]):
                dropped += 1
                dropped_contigs[f[0]] = dropped_contigs.get(f[0], 0) + 1
                continue
            peaks.append((f[0], int(f[1]), int(f[2])))
    if not peaks:
        raise ValueError(f"No peaks survived in {atac_bed} "
                         f"(contig_filter={contig_filter!r})")
    if dropped and verbose:
        # Non-zero removal: the upstream mask should have handled these.
        top = sorted(dropped_contigs.items(), key=lambda kv: -kv[1])[:5]
        print(f"  *** WARNING: build_subclass_beds verify ({contig_filter}): "
              f"{dropped} non-canonical peaks in {os.path.basename(atac_bed)} "
              f"— these should have been dropped upstream by "
              f"consensus_peakset.sh. Dropping as a fallback; investigate the "
              f"upstream mask.", file=sys.stderr)
        for c, n in top:
            print(f"      {c}: {n}", file=sys.stderr)
        print(f"  ATAC universe: {len(peaks)} peaks after fallback filter",
              file=sys.stderr)
    elif verbose:
        print(f"  ATAC universe: {len(peaks)} peaks "
              f"(contig verify {contig_filter}: OK, upstream mask clean)")

    # Universe BED, sorted, for the intersects.
    uni = os.path.join(out_dir, "_atac_universe.bed")
    peaks.sort(key=lambda r: (r[0], r[1]))
    with open(uni, "w") as fh:
        for i, (c, s_, e) in enumerate(peaks):
            fh.write(f"{c}\t{s_}\t{e}\tu{i}\n")

    # One intersect per TF: which universe peaks does it touch?
    # Each TF bed is first normalised to clean, chrom-sorted BED3 — headers,
    # CRLF line endings and extra narrowPeak columns all removed — so the
    # intersect cannot fail on a formatting quirk in an external file, and -a
    # and -b share a sort order.
    hits = {}
    for tf, bed in tf_beds.items():
        if not os.path.isfile(bed):
            raise FileNotFoundError(f"{tf} consensus BED not found: {bed}")
        clean = os.path.join(out_dir, f"_{tf}.clean.bed")
        _normalize_bed3(bed, clean)
        res = subprocess.run(
            [_bedtools(), "intersect", "-a", uni, "-b", clean, "-u"],
            capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(
                f"bedtools intersect failed for {tf} (exit {res.returncode}).\n"
                f"  a (universe): {uni}\n"
                f"  b ({tf}):     {bed}\n  b (normalised): {clean}\n"
                f"  stderr: {res.stderr.strip()[:500]}\n"
                f"  Most common causes: the -b file is not chrom-sorted the same\n"
                f"  way as -a, has a non-BED/ headerline, or has different chrom\n"
                f"  naming (chr1 vs 1). Check with: head -3 {bed}")
        ids = {l.split("\t")[3] for l in res.stdout.splitlines() if l.strip()}
        hits[tf] = ids
        os.unlink(clean)
        if verbose:
            print(f"    {tf:<8} overlaps {len(ids)}/{len(peaks)} ATAC peaks")

    # Name each of the 8 subsets of {bcl11a, gata1, nfya} with the LOCKED
    # vocabulary. nfya_only/atac_only included -- both are real classes and
    # both were previously assigned but never plotted.
    def class_of(pid):
        b = pid in hits["bcl11a"]
        g = pid in hits["gata1"]
        n = pid in hits["nfya"]
        if b and g and n: return "bcl11a_gata1_nfya"
        if b and g:       return "bcl11a_gata1"
        if b and n:       return "bcl11a_nfya"
        if g and n:       return "gata1_nfya"
        if b:             return "bcl11a_only"
        if g:             return "gata1_only"
        if n:             return "nfya_only"
        return "atac_only"

    by_class = {c: [] for c in FULL_SUBCLASS_HIERARCHY}
    for i, (c, s_, e) in enumerate(peaks):
        by_class[class_of(f"u{i}")].append((c, s_, e))

    counts = {}
    for cls in FULL_SUBCLASS_HIERARCHY:
        rows = sorted(by_class[cls], key=lambda r: (r[0], r[1]))
        with open(os.path.join(out_dir, f"{cls}.bed"), "w") as fh:
            for c, s_, e in rows:
                fh.write(f"{c}\t{s_}\t{e}\n")
        counts[cls] = len(rows)

    # MECE check. Cheap, and it is the one property the whole scheme rests on.
    total = sum(counts.values())
    if total != len(peaks):
        raise RuntimeError(f"Subclass build is not MECE: {total} assigned vs "
                           f"{len(peaks)} ATAC peaks")

    with open(os.path.join(out_dir, "subclass_counts.tsv"), "w") as fh:
        fh.write("subclass\tn_peaks\tpct\n")
        for cls in FULL_SUBCLASS_HIERARCHY:
            fh.write(f"{cls}\t{counts[cls]}\t{counts[cls]/total*100:.2f}\n")
        fh.write(f"TOTAL\t{total}\t100.00\n")
    os.unlink(uni)

    if verbose:
        print(f"  8-class decomposition of {total} peaks (MECE verified):")
        for cls in FULL_SUBCLASS_HIERARCHY:
            print(f"    {cls:<22}{counts[cls]:>8}")
    return out_dir


def build_collapsed_subclass_beds(src_dir: str, cache_dir: str,
                                  verbose: bool = True) -> str:
    """
    Derive the 4-class NF-YA-exclusive BEDs from the 8-class source by dropping
    the NF-YA dimension (COLLAPSE_MAP), into cache_dir.

    Writes a .inputs manifest so a stale cache is detected and rebuilt rather
    than silently reused — the source subclasses/ set is itself regenerated from
    time to time, and a cache keyed only on existence would outlive it.
    """
    kind, _ = classify_subclass_dir(src_dir)
    if kind != "nfya_inclusive":
        raise ValueError(
            f"cannot collapse from {src_dir}: classified as {kind!r}, need "
            f"'nfya_inclusive'. The collapse must derive FROM the 8-class source.")

    os.makedirs(cache_dir, exist_ok=True)
    manifest_path = os.path.join(cache_dir, ".inputs")
    manifest = _manifest_for(src_dir, FULL_SUBCLASS_HIERARCHY)

    if os.path.exists(manifest_path):
        try:
            with open(manifest_path) as fh:
                old = json.load(fh)
        except Exception:
            old = None
        if old == manifest and classify_subclass_dir(cache_dir)[0] == "nfya_exclusive":
            if verbose:
                print(f"  collapsed subclasses: cache current ({cache_dir})")
            return cache_dir
        if verbose and old is not None:
            print("  collapsed subclasses: source BEDs changed — rebuilding cache",
                  file=sys.stderr)

    for tgt, srcs in COLLAPSE_MAP.items():
        rows = []
        for s in srcs:
            p = os.path.join(src_dir, f"{s}.bed")
            with open(p) as fh:
                for line in fh:
                    if line.startswith("#") or not line.strip():
                        continue
                    f = line.rstrip("\n").split("\t")
                    if len(f) >= 3:
                        rows.append((f[0], int(f[1]), int(f[2])))
        rows.sort(key=lambda r: (r[0], r[1]))
        out = os.path.join(cache_dir, f"{tgt}.bed")
        with open(out, "w") as fh:
            for c, s_, e in rows:
                fh.write(f"{c}\t{s_}\t{e}\n")
        if verbose:
            print(f"  collapsed {tgt}: {len(rows)} regions "
                  f"({' + '.join(srcs)})")

    with open(manifest_path, "w") as fh:
        json.dump(manifest, fh, indent=2)
    return cache_dir


def _default_cache_dir() -> str:
    """
    Where a locally-built collapse lives.

    WT_SUBCLASS_CACHE_DIR (exported by the wrapper, one per RUN) IS the cache
    directory — it is used as-is, not joined onto. All seven subclass-consuming
    steps then share a single collapse instead of each rebuilding its own copy
    inside its own step directory. The collapse is deterministic, so seven
    copies would agree — but they would also be seven artifacts that LOOK
    independent, and the entire point of freezing the collapse is that there is
    exactly one of it.

    Falls back to STEP_OUT_DIR/_collapsed_subclasses for standalone invocation.
    """
    d = os.environ.get("WT_SUBCLASS_CACHE_DIR", "").strip()
    if d:
        return d
    return os.path.join(os.environ.get("STEP_OUT_DIR", "."),
                        "_collapsed_subclasses")


def resolve_subclass_dir(scheme: str, src_dir: str = "",
                         cache_dir: str = "", verbose: bool = True) -> str:
    """
    Directory of subclass BEDs to assign against for `scheme`.

    scheme='full' -> the NF-YA-inclusive source.
    scheme='bcl11a_gata1' -> the frozen NF-YA-exclusive set if WT_SUBCLASS_BG_DIR
        is set and valid, otherwise a locally-built collapse (with a warning).

    The frozen dir is validated symmetrically: if WT_SUBCLASS_BG_DIR points at
    the 8-class set, assignment would run against un-collapsed BEDs and every
    triple-positive would silently vanish from bcl11a_gata1. That raises.
    """
    src = src_dir or wt_subclass_dir()
    if scheme == SCHEME_FULL:
        return src
    if scheme != SCHEME_BG:
        raise ValueError(f"unknown scheme {scheme!r}")

    frozen = os.environ.get("WT_SUBCLASS_BG_DIR", "").strip()
    if frozen:
        kind, present = classify_subclass_dir(frozen)
        if kind == "nfya_exclusive":
            if verbose:
                print(f"  collapsed subclasses: using frozen {frozen}")
            return frozen
        if kind == "nfya_inclusive":
            raise ValueError(
                f"WT_SUBCLASS_BG_DIR={frozen} holds the NF-YA-INCLUSIVE 8-class "
                f"set, not the collapsed 4-class set. Assigning the primary "
                f"scheme against un-collapsed BEDs would silently drop every "
                f"bcl11a_gata1_nfya region from bcl11a_gata1. Point it at "
                f"subclasses_bg/ or unset it to collapse locally.")
        raise ValueError(
            f"WT_SUBCLASS_BG_DIR={frozen} is not a usable collapsed set "
            f"(classified {kind!r}; found: {sorted(present) or 'nothing'}).")

    cache = cache_dir or _default_cache_dir()
    if verbose:
        print("  WARNING: WT_SUBCLASS_BG_DIR unset — collapsing locally. "
              "Ch3/Ch4/Ch5 must collapse IDENTICALLY for any subclass result to "
              "be comparable across chapters; freeze the collapse in the WT "
              "pipeline before citing these numbers.", file=sys.stderr)
    return build_collapsed_subclass_beds(src, cache, verbose=verbose)


def nfya_outdir(outdir: str) -> str:
    """
    Subdir for NF-YA-INCLUSIVE output. Convention: the primary NF-YA-exclusive
    result stays in the step dir; the 8-class view goes here with _nfya-suffixed
    filenames.
    """
    d = os.path.join(outdir, "nfya")
    os.makedirs(d, exist_ok=True)
    return d


def nfya_name(fname: str) -> str:
    """foo.pdf -> foo_nfya.pdf"""
    stem, ext = os.path.splitext(fname)
    return f"{stem}_nfya{ext}"


# ═══════════════════════════════════════════════════════════════════════════
#  Subclass assignment
# ═══════════════════════════════════════════════════════════════════════════

def _assign_one(peaks: pd.DataFrame, subclass_dir: str, scheme: str,
                verbose: bool = True) -> pd.Series:
    """
    Assign each row of `peaks` (chrom/start/end, 0-BASED) to a class by spatial
    intersect against the BEDs in `subclass_dir`, walking the hierarchy least-
    to most-specific so the most specific overlap wins.

    Hard-stops on missing BEDs. Warn-and-skip was how a wrong directory produced
    an all-'unassigned' column, blank figure panels, and a SUCCESS.
    """
    hierarchy = hierarchy_for(scheme)
    missing = [c for c in hierarchy
               if not os.path.exists(os.path.join(subclass_dir, f"{c}.bed"))]
    if missing:
        msg = (f"subclass BEDs missing from {subclass_dir} for scheme={scheme!r}: "
               f"{', '.join(missing)}")
        if scheme == SCHEME_FULL and set(missing) == set(NFYA_AWARE_SUBCLASSES):
            msg += ("\n  -> those are exactly the four NF-YA-aware classes. This "
                    "directory is the NF-YA-EXCLUSIVE collapsed set, not the "
                    "8-class source.")
        raise FileNotFoundError(msg)

    out = pd.Series([UNASSIGNED] * len(peaks), index=peaks.index, dtype=object)

    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as fh:
        q = peaks.loc[:, ["chrom", "start", "end"]].copy()
        q["_idx"] = range(len(q))
        q.to_csv(fh, sep="\t", header=False, index=False)
        qpath = fh.name

    try:
        for cls in hierarchy:
            bed = os.path.join(subclass_dir, f"{cls}.bed")
            res = subprocess.run(
                [_bedtools(), "intersect", "-a", qpath, "-b", bed, "-u", "-wa"],
                capture_output=True, text=True, check=True)
            if not res.stdout.strip():
                continue
            hit_idx = [int(l.split("\t")[3])
                       for l in res.stdout.rstrip("\n").split("\n") if l]
            out.iloc[hit_idx] = cls
    finally:
        if os.path.exists(qpath):
            os.unlink(qpath)

    if verbose:
        n = int((out != UNASSIGNED).sum())
        print(f"  scheme={scheme}: {n}/{len(out)} peaks assigned")
    return out


def assign_subclass_dual(peaks: pd.DataFrame,
                         src_dir: str = "",
                         outdir_for_cache: str = "",
                         verbose: bool = True) -> pd.DataFrame:
    """
    Emit BOTH schemes in one pass as INDEPENDENT BED-level assignments:

        subclass        4-class NF-YA-exclusive  (PRIMARY)
        subclass_nfya   8-class NF-YA-inclusive  (supplement)

    Never derived by relabeling one from the other. The two hierarchies have
    different priority orders, so relabeling is not guaranteed to agree with a
    native assignment even though the class sets nest.

    `peaks` must carry chrom/start/end in 0-BASED BED coordinates. If your
    source is a HOMER table, run homer_to_bed() first.
    """
    required = {"chrom", "start", "end"}
    if not required.issubset(peaks.columns):
        raise ValueError(f"peaks needs {sorted(required)}; got {list(peaks.columns)}")

    src = src_dir or wt_subclass_dir()
    cache = (os.path.join(outdir_for_cache, "_collapsed_subclasses")
             if outdir_for_cache else _default_cache_dir())

    bg_dir   = resolve_subclass_dir(SCHEME_BG, src_dir=src,
                                    cache_dir=cache, verbose=verbose)
    full_dir = resolve_subclass_dir(SCHEME_FULL, src_dir=src, verbose=verbose)

    out = peaks.copy()
    out["subclass"]      = _assign_one(peaks, bg_dir,   SCHEME_BG,   verbose)
    out["subclass_nfya"] = _assign_one(peaks, full_dir, SCHEME_FULL, verbose)
    return out


# ═══════════════════════════════════════════════════════════════════════════
#  HOMER / DESeq2 loading
# ═══════════════════════════════════════════════════════════════════════════
# One implementation. Steps 10/16/17/18/19/20/23 each had their own, and they
# disagreed: some matched "pval", some only "p-value"/"pvalue". Step 16 applied
# the ATAC convention to the RNA file, found neither logFC nor pval, and
# silently dropped to a TPM fallback — Fig 2's volcano and DEG heatmap never
# existed.

_LFC_PATTERNS  = ["fold change", "log2foldchange", "logfc", "log2fc"]
_PVAL_PATTERNS = ["p-value", "pvalue", "pval", "p_value"]
_ADJ_PATTERNS  = ["adj", "fdr", "q-value", "qvalue", "qval", "padj"]


def is_sample_column(col: str,
                     conditions=("treated", "untreated", "wt", "ko")) -> bool:
    """
    True if a column looks like a biological sample, not a statistic.

    Rejects on ANY statistical token appearing anywhere in the name, THEN
    requires a condition keyword (or an _r<N> replicate suffix). This ordering
    matters: 'logFC_treated_vs_untreated', 'treatment_mean' and
    'treated_vs_untreated_pval' all contain a condition keyword but are NOT
    samples, and a keyword-first test would accept them.
    """
    cl = str(col).lower().strip()
    stat_tokens = ("pval", "p-value", "pvalue", "qval", "q-value", "padj",
                   "fdr", "adj", "logfc", "log2fc", "foldchange", "fold_change",
                   "fold change", "lfc", "basemean", "base_mean", "_mean",
                   "mean_", "stat", "lfcse", "num_aggregated", "gene_name",
                   "gene_id", "geneid", "entrez", "_sd", "_var", "_cv")
    if any(t in cl for t in stat_tokens):
        return False
    if cl in ("mean", "sd", "var", "cv", "stat"):
        return False
    import re as _re
    return any(k in cl for k in conditions) or bool(_re.search(r"_r[0-9]+$", cl))


def detect_lfc_col(columns):
    """
    HOMER's first column embeds the full command string, which contains
    '-log2fold' — so a bare 'log2' match hits the PeakID column. Match the
    result-column phrasing first, then fall back to compact spellings.
    """
    cols = list(columns)
    for c in cols:
        if "fold change" in c.lower():
            return c
    for c in cols:
        cl = c.lower().strip()
        if cl in ("logfc", "log2fc", "log2foldchange", "log2_fold_change"):
            return c
    for c in cols:
        cl = c.lower()
        if "log" in cl and "fold" in cl and "cmd=" not in cl:
            return c
    return None


def detect_pval_col(columns, adjusted: bool = False):
    """adjusted=False -> nominal p; adjusted=True -> FDR/adjusted."""
    cols = list(columns)
    for c in cols:
        cl = c.lower().strip()
        if "cmd=" in cl:
            continue
        is_adj = any(a in cl for a in _ADJ_PATTERNS)
        if adjusted != is_adj:
            continue
        if any(p in cl for p in _PVAL_PATTERNS):
            return c
        if adjusted and cl in ("padj", "qval", "qvalue", "q-value", "fdr"):
            return c
    return None


# ── Per-assay p-value mode ───────────────────────────────────────────────────
# A single global PVAL_MODE was wrong. The threshold is a per-assay biological
# decision in this chapter:
#
#   ATAC          FDR. The canonical cryptic funnel is FDR-defined.
#   GATA1, NF-YA  NOMINAL p, and this is not a shortcut. At a 2h depletion with
#                 no timecourse, the q-defined GATA1/NF-YA regions contain no
#                 differential signal at all — an FDR threshold returns an empty
#                 set, so the violins would be blank and the step would still
#                 report SUCCESS. Nominal p is the correct choice here and the
#                 chapter states the deviation explicitly. Do NOT "fix" this to
#                 FDR for consistency; consistency is what makes it wrong.
#   ATAC, when directly compared against GATA1/NF-YA occupancy
#                 NOMINAL, so both sides of the comparison share a threshold.
#                 Used by step 23 (distance regression), which reads the ATAC
#                 and GATA1 tables together. Standalone ATAC analyses stay FDR.

_ASSAY_PVAL_ENV = {
    "atac":        "PVAL_MODE_ATAC",
    "gata1":       "PVAL_MODE_GATA1",
    "nfya":        "PVAL_MODE_NFYA",
    "nfy":         "PVAL_MODE_NFYA",
    "atac_xassay": "PVAL_MODE_ATAC_XASSAY",
}
_ASSAY_PVAL_DEFAULT = {
    "atac":        "fdr",
    "gata1":       "nominal",
    "nfya":        "nominal",
    "nfy":         "nominal",
    "atac_xassay": "nominal",
}


def pval_mode(assay: str) -> str:
    """
    p-value mode for `assay`.

    assay='atac_xassay' selects the ATAC mode to use when ATAC LFC is being
    compared directly against GATA1/NF-YA occupancy, rather than standalone.
    """
    key = str(assay).lower()
    if key not in _ASSAY_PVAL_ENV:
        raise ValueError(f"pval_mode: unknown assay {assay!r}; "
                         f"expected one of {sorted(_ASSAY_PVAL_ENV)}")
    m = os.environ.get(_ASSAY_PVAL_ENV[key], _ASSAY_PVAL_DEFAULT[key])
    if m not in ("nominal", "fdr"):
        raise ValueError(f"{_ASSAY_PVAL_ENV[key]} must be nominal|fdr, got {m!r}")
    return m


def load_homer_deseq2(path: str, assay: str, verbose: bool = True) -> pd.DataFrame:
    """
    Load a HOMER-annotated DESeq2 table.

    Normalises to: chrom, start, end (HOMER 1-based, UNCONVERTED — call
    homer_to_bed() before any bedtools use), lfc, pval, plus gene_name /
    dist_to_tss / annotation when present.

    `assay` selects the p-value column via pval_mode(): 'atac' -> FDR,
    'gata1'/'nfya' -> nominal, 'atac_xassay' -> nominal (ATAC vs occupancy).
    It is REQUIRED — there is no safe default when the correct threshold
    differs per assay, and a wrong one here yields empty sets, not errors.
    """
    with open(path) as fh:
        first = fh.readline()
    sep = "\t" if "\t" in first else ","
    df = pd.read_csv(path, sep=sep, low_memory=False)
    df.columns = [c.lstrip("#").strip() for c in df.columns]

    mode = pval_mode(assay)
    lfc_col  = detect_lfc_col(df.columns)
    pval_col = detect_pval_col(df.columns, adjusted=(mode == "fdr"))

    if lfc_col is None:
        raise ValueError(f"no fold-change column in {path}\n  columns: {list(df.columns)}")
    if pval_col is None:
        raise ValueError(
            f"no {'adjusted ' if mode == 'fdr' else 'nominal '}p-value column in "
            f"{path} (PVAL_MODE={mode})\n  columns: {list(df.columns)}")

    rename = {lfc_col: "lfc", pval_col: "pval"}
    for c in df.columns:
        cl = c.lower().strip()
        if cl in ("chr", "chrom"):
            rename[c] = "chrom"
        elif cl == "start":
            rename[c] = "start"
        elif cl == "end":
            rename[c] = "end"
        elif cl in ("gene name", "gene_name", "genename"):
            rename[c] = "gene_name"
        elif "dist" in cl and "tss" in cl:
            rename[c] = "dist_to_tss"
        elif "annotation" in cl and "detailed" not in cl:
            rename[c] = "annotation"
    df = df.rename(columns=rename)

    for c in ("lfc", "pval"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    for c in ("start", "end", "dist_to_tss"):
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")

    df = df.dropna(subset=["lfc", "pval"])

    # Sign correction for the miniAID GATA1 table (see GATA1_LFC_SIGN in
    # pipeline.config): that table was generated with -t noTreat -b treat, so its
    # LFC is log2(untreated/treated), inverted vs every other table. Multiply by
    # the configured sign (default 1 = no change) to restore treated/untreated.
    # Only GATA1 is affected; the flag is ignored for other assays. Rev 2026-09-21.
    if assay == "gata1":
        try:
            sign = float(os.environ.get("GATA1_LFC_SIGN", "1"))
        except ValueError:
            sign = 1.0
        if sign != 1.0:
            df["lfc"] = df["lfc"] * sign
            if verbose:
                print(f"  GATA1 LFC sign-corrected x{sign:g} "
                      f"(config GATA1_LFC_SIGN; table generated -t noTreat -b treat)")

    if verbose:
        print(f"  {os.path.basename(path)}: {len(df)} rows  "
              f"[lfc={lfc_col!r}  pval={pval_col!r}  mode={mode}]")
    return df


def peak_id_from_coords(df, chrom_col: str = "chrom",
                        start_col: str = "start", end_col: str = "end"):
    """
    THE canonical peak_id spelling: chrom_start_end, from 0-BASED coordinates.

    This exists because the spelling was the bug. Step 15's normalize_bed
    emitted chrom_start_end; step 20 parsed chr:start-end; the spatial join
    produced an empty BED, the string-merge fallback matched zero rows, and
    Fig 5 rendered as three "No data" placeholders. Step 15's changelog
    described the id as "coordinate-recoverable so step 20 can rebuild a BED" —
    both halves were written in good faith and disagreed on a separator.

    Call this AFTER homer_to_bed(). An id built from HOMER's 1-based starts
    will not match one step 15 regenerates from a 0-based BED, and the
    mismatch is exactly 1 — small enough to look like a coincidence and big
    enough to match nothing.
    """
    return (df[chrom_col].astype(str) + "_" +
            df[start_col].astype(str) + "_" +
            df[end_col].astype(str))


def parse_peak_id(pid):
    """Inverse of peak_id_from_coords. Returns (chrom, start, end) or None.

    chrom may itself contain underscores (chr6_ssto_hap7 etc. in hg19), so
    anchor on the LAST two underscore-separated integer fields rather than
    splitting naively.
    """
    m = re.match(r"^(.+)_([0-9]+)_([0-9]+)$", str(pid))
    if not m:
        return None
    return m.group(1), int(m.group(2)), int(m.group(3))


def homer_to_bed(df: pd.DataFrame) -> pd.DataFrame:
    """
    HOMER peak tables are 1-based inclusive; BED is 0-based half-open.

    Step 10 wrote HOMER Start straight into BED files with no conversion, so
    every getfasta in step 15 pulled sequence one base off-register. Every
    coordinate leaving a HOMER table goes through here.
    """
    out = df.copy()
    out["start"] = out["start"].astype("int64") - 1
    out["end"] = out["end"].astype("int64")
    return out


def call_da(df: pd.DataFrame, lfc_thresh: float, pval_thresh: float):
    """Returns (gained_mask, lost_mask). Sign convention: positive lfc = gained."""
    gained = (df["lfc"] >= lfc_thresh) & (df["pval"] <= pval_thresh)
    lost   = (df["lfc"] <= -lfc_thresh) & (df["pval"] <= pval_thresh)
    return gained, lost


def assert_gained_count(n_gained: int, n_lost: int, verbose: bool = True):
    """
    Guard against an inverted LFC sign convention.

    The ATAC column is named "bg vs. target Log2 Fold Change" — the name does
    not say which condition is the numerator. If the sign is inverted, gained
    and lost swap and the entire chapter inverts silently. Set
    EXPECTED_GAINED_ATAC (166 for the canonical set) to turn this into an
    assertion instead of a hope.
    """
    if verbose:
        print(f"  DA calls: gained={n_gained}  lost={n_lost}")
    expected = os.environ.get("EXPECTED_GAINED_ATAC", "").strip()
    if not expected:
        print("  WARNING: EXPECTED_GAINED_ATAC unset — LFC sign NOT asserted. "
              "If gained/lost look swapped, the sign convention is inverted.",
              file=sys.stderr)
        return
    exp = float(expected)
    tol = float(os.environ.get("EXPECTED_GAINED_TOLERANCE", "0.25"))
    lo, hi = exp * (1 - tol), exp * (1 + tol)
    if not (lo <= n_gained <= hi):
        raise SystemExit(
            f"LFC SIGN GUARD FAILED: gained={n_gained}, expected ~{exp:g} "
            f"(tolerance +/-{tol:.0%} -> [{lo:.0f}, {hi:.0f}]).\n"
            f"  lost={n_lost}. If lost is close to {exp:g}, the LFC sign "
            f"convention is INVERTED and gained/lost are swapped.\n"
            f"  Check which condition is the numerator in the "
            f"'bg vs. target Log2 Fold Change' column before going further.")
    if verbose:
        print(f"  LFC sign guard passed (expected ~{exp:g})")


# ═══════════════════════════════════════════════════════════════════════════
#  FIMO
# ═══════════════════════════════════════════════════════════════════════════

def fimo_out_names():
    """
    This cluster's MEME suite writes fimo.txt; newer ones write fimo.tsv. The WT
    pipeline hit this in May 2026. Step 15 was hardcoded to fimo.tsv in both its
    skip guard and its aggregator, so every scan looked missing and the presence
    matrix came out all-zero while the step reported SUCCESS.
    """
    return os.environ.get("FIMO_OUT_NAMES", "fimo.txt fimo.tsv").split()


def find_fimo_output(run_dir: str):
    """First existing FIMO table in run_dir, or None."""
    for name in fimo_out_names():
        p = os.path.join(run_dir, name)
        if os.path.exists(p) and os.path.getsize(p) > 0:
            return p
    return None


def load_fimo(path: str) -> pd.DataFrame:
    """Read a FIMO table, tolerating both the '#'-commented and plain headers."""
    with open(path) as fh:
        lines = [l for l in fh if not l.startswith("#") and l.strip()]
    if not lines:
        return pd.DataFrame()
    from io import StringIO
    df = pd.read_csv(StringIO("".join(lines)), sep="\t")
    df.columns = [c.lstrip("#").strip() for c in df.columns]
    return df


# ═══════════════════════════════════════════════════════════════════════════
#  Misc
# ═══════════════════════════════════════════════════════════════════════════

def require_file(path: str, label: str = "file"):
    if os.path.islink(path) and not os.path.exists(path):
        sys.exit(f"ERROR: {label} is a broken symlink: {path} -> {os.readlink(path)}")
    if not os.path.isfile(path):
        sys.exit(f"ERROR: {label} not found: {path}")
    return path


def require_nonempty(path: str, label: str = "file"):
    require_file(path, label)
    if os.path.getsize(path) == 0:
        sys.exit(f"ERROR: {label} is empty: {path}")
    return path


def atomic_write_tsv(df: pd.DataFrame, path: str, **kwargs):
    """
    Write via .tmp + rename so a crash mid-write cannot leave a truncated file
    that a later rerun's existence check treats as complete.
    """
    tmp = f"{path}.tmp.{os.getpid()}"
    df.to_csv(tmp, sep="\t", **kwargs)
    os.replace(tmp, path)
    return path
