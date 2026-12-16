#!/usr/bin/env python3
"""
io_common.py
Shared I/O and coordinate operations for the integrative pipeline's Python steps.

The "coordinate joins only, never peak-id string joins across systems" rule
lives HERE and only here: every step parses DE TSVs, merges, and overlaps
through these functions, so there is one place to audit it.

DE TSV parsing is tolerant of two encodings, auto-detected from the header:
    - explicit chrom/start/end columns, or
    - a peak-id column holding chr_start_end.
Stats columns (log2FC, p/padj) are detected when present.
"""

import os
from collections import defaultdict

CHROM_ALIASES = ["chrom", "chr", "seqnames"]
START_ALIASES = ["start", "chromstart"]
END_ALIASES = ["end", "stop", "chromend"]
ID_ALIASES = ["peak_id", "peakid", "name", "peak", "id"]
LFC_ALIASES = ["log2foldchange", "log2fc", "logfc", "fold change", "foldchange"]
PVAL_ALIASES = ["padj", "fdr", "qvalue", "q_value", "pvalue", "pval", "p_value"]


class Region:
    __slots__ = ("chrom", "start", "end", "lfc", "pval", "src")

    def __init__(self, chrom, start, end, lfc=None, pval=None, src=None):
        self.chrom = chrom
        self.start = int(start)
        self.end = int(end)
        self.lfc = lfc
        self.pval = pval
        self.src = src

    def key(self):
        return (self.chrom, self.start, self.end)


def _find(low, names):
    for n in names:
        if n in low:
            return low.index(n)
    return None


def parse_de_tsv(path, src=None, want_stats=False):
    """Return list[Region]. Coords from chrom/start/end or a chr_start_end id."""
    out = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        low = [c.strip().lower() for c in header]
        ci, si, ei = _find(low, CHROM_ALIASES), _find(low, START_ALIASES), _find(low, END_ALIASES)
        idi = _find(low, ID_ALIASES)
        li = _find(low, LFC_ALIASES) if want_stats else None
        pi = _find(low, PVAL_ALIASES) if want_stats else None
        for ln, line in enumerate(fh, start=2):
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if ci is not None and si is not None and ei is not None:
                chrom, start, end = f[ci], int(float(f[si])), int(float(f[ei]))
            elif idi is not None:
                parts = f[idi].rsplit("_", 2)
                if len(parts) != 3:
                    raise SystemExit(f"ERROR: cannot parse coords from id '{f[idi]}' "
                                     f"({path} line {ln})")
                chrom, start, end = parts[0], int(parts[1]), int(parts[2])
            else:
                raise SystemExit(f"ERROR: no coord or id columns in {path}\n"
                                 f"       header={header}")
            lfc = float(f[li]) if (li is not None and f[li] not in ("", "NA", "NaN")) else None
            pval = float(f[pi]) if (pi is not None and f[pi] not in ("", "NA", "NaN")) else None
            out.append(Region(chrom, start, end, lfc, pval, src))
    return out


def coord_encoding(path):
    """Report how a DE TSV encodes coordinates (for logging): 'coords' | 'peak_id' | 'unknown'."""
    with open(path) as fh:
        low = [c.strip().lower() for c in fh.readline().rstrip("\n").split("\t")]
    if all(_find(low, a) is not None for a in (CHROM_ALIASES, START_ALIASES, END_ALIASES)):
        return "coords"
    if _find(low, ID_ALIASES) is not None:
        return "peak_id"
    return "unknown"


def read_bed(path):
    """Return list[Region] from a BED (chrom,start,end,...)."""
    out = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            out.append(Region(f[0], int(f[1]), int(f[2])))
    return out


def canonical_split(regions, canonical):
    """Return (kept, dropped) partition on a canonical-chrom set. Empty set => keep all."""
    if not canonical:
        return list(regions), []
    kept = [r for r in regions if r.chrom in canonical]
    dropped = [r for r in regions if r.chrom not in canonical]
    return kept, dropped


def merge_with_provenance(regions):
    """
    sort + merge overlapping/bookended intervals across a mixed-source list.
    Returns list of dicts: {chrom,start,end,sources(set)}. Sources are unioned
    from every input Region.src that lands in the merged interval.
    """
    by_chrom = defaultdict(list)
    for r in regions:
        by_chrom[r.chrom].append(r)
    merged = []
    for chrom in sorted(by_chrom):
        rs = sorted(by_chrom[chrom], key=lambda r: (r.start, r.end))
        cur = None
        for r in rs:
            if cur and r.start <= cur["end"]:
                cur["end"] = max(cur["end"], r.end)
                if r.src:
                    cur["sources"].add(r.src)
            else:
                if cur:
                    merged.append(cur)
                cur = {"chrom": chrom, "start": r.start, "end": r.end,
                       "sources": ({r.src} if r.src else set())}
        if cur:
            merged.append(cur)
    return merged


def build_index(regions):
    """Chrom -> sorted list of (start, end) for overlap queries."""
    by = defaultdict(list)
    for r in regions:
        by[r.chrom].append((r.start, r.end))
    for c in by:
        by[c].sort()
    return by


def overlaps_any(chrom, start, end, index, slop=0):
    """True if [start,end] (+/- slop) overlaps any interval in index[chrom]."""
    s2, e2 = start - slop, end + slop
    for bs, be in index.get(chrom, ()):
        if bs <= e2 and be >= s2:
            return True
        if bs > e2:
            break
    return False


def master_id(chrom, start, end):
    return f"{chrom}_{start}_{end}"


def build_stat_index(regions):
    """chrom -> start-sorted list of (start, end, lfc) for signed-overlay queries."""
    by = defaultdict(list)
    for r in regions:
        by[r.chrom].append((r.start, r.end, r.lfc))
    for c in by:
        by[c].sort()
    return by


def overlap_best_lfc(chrom, start, end, idx, slop=0):
    """
    Coordinate overlay for one universe locus against one DE set.
    Returns (is_member, lfc) where lfc is from the overlapping DE region with the
    largest |log2FC| (strongest signal), or None if the set carried no lfc.
    Intervals are start-sorted, so we stop once a start passes the query end.
    """
    s2, e2 = start - slop, end + slop
    member = False
    best = None
    for bs, be, lfc in idx.get(chrom, ()):
        if bs > e2:
            break
        if be >= s2:
            member = True
            if lfc is not None and (best is None or abs(lfc) > abs(best)):
                best = lfc
    return member, best


def get_env(name, required=False, default=""):
    v = os.environ.get(name, default)
    if required and not v:
        raise SystemExit(f"ERROR: required env var {name} is unset "
                         f"(should be exported from pipeline.config)")
    return v
