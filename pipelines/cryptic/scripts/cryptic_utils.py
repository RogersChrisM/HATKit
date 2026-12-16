#!/usr/bin/env python3
"""
cryptic_utils.py — coordinate / ISM-window helpers shared across pipeline steps.

Steps import it via:
    import os, sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import cryptic_utils as cu

Single home for the region<->peak conventions the pipeline repeats: BED parsing,
JSON region-key parsing, the "window center-contains a peak" coverage rule, and
effective_span (raw-peak trim capped at the 500bp window).
"""


def norm_chrom(c):
    """Strip a leading 'chr' so chr18 and 18 compare equal."""
    return c[3:] if c.startswith("chr") else c


def parse_key(key):
    """'chrN:start-end' -> (chrom, start, end)."""
    chrom, coords = key.split(":")
    s, e = coords.split("-")
    return chrom, int(s), int(e)


def read_bed_peaks(path):
    """BED3+ -> list of (chrom, start, end). Whitespace-split, comments skipped."""
    peaks = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            if len(f) < 3:
                continue
            try:
                peaks.append((f[0], int(f[1]), int(f[2])))
            except ValueError:
                continue
    return peaks


def peaks_by_chrom(path):
    """BED3+ -> {chrom: sorted [(start, end), ...]}."""
    by = {}
    for (c, s, e) in read_bed_peaks(path):
        by.setdefault(c, []).append((s, e))
    for c in by:
        by[c].sort()
    return by


def read_cryptic_ids(path):
    """Ordered 'chr:start-end' ids for a BED; raises on duplicate coordinates."""
    ids = [f"{c}:{s}-{e}" for (c, s, e) in read_bed_peaks(path)]
    if len(ids) != len(set(ids)):
        raise ValueError("bed has duplicate coordinates; dedupe first")
    return ids


def windows_by_chrom(keys):
    """iterable of JSON region keys -> {chrom: [(win_start, win_end), ...]}."""
    wbc = {}
    for k in keys:
        try:
            c, s, e = parse_key(k)
        except ValueError:
            continue
        wbc.setdefault(c, []).append((s, e))
    return wbc


def window_covers_center(wbc, chrom, center):
    """True if any window on chrom center-contains `center`."""
    return any(ws <= center < we for (ws, we) in wbc.get(chrom, []))


def effective_span(region_key, pbc, win_len=None):
    """
    Window-relative [start, end) to restrict a Panel-D full track to, from the
    real called-peak span:
      peak <= window -> real peak within window (trim flanks)
      peak  > window -> full window (ISM only exists there)
      no peak / no bed -> full window
    Returns (rel_start, rel_end).
    """
    chrom, ws, we = parse_key(region_key)
    wlen = win_len if win_len is not None else (we - ws)
    if not pbc:
        return 0, wlen
    peaks = pbc.get(chrom)
    if peaks is None:
        for k in pbc:
            if norm_chrom(k) == norm_chrom(chrom):
                peaks = pbc[k]; break
    if not peaks:
        return 0, wlen
    best = None
    for (ps, pe) in peaks:
        if ws <= (ps + pe) // 2 < we:
            best = (ps, pe); break
    if best is None:
        return 0, wlen
    ps, pe = best
    rs = max(0, max(ps, ws) - ws)
    re = min(wlen, min(pe, we) - ws)
    return (0, wlen) if rs >= re else (rs, re)
