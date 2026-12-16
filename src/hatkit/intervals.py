"""
FileName: intervals.py

Author: Christopher M. Rogers (https://github.com/RogersChrisM/)

Description:
    Interval I/O and coordinate conventions, collected from the per-pipeline
    copies in v1.0 (miniAID utils.py, integrative io_common.py, KO utils.py):
      * BED is 0-based half-open; HOMER peak tables are 1-based inclusive.
        Everything leaving a HOMER table goes through homer_to_bed().
      * The one peak-id spelling is chrom_start_end on 0-based coordinates.

Script Requirements:
    pandas

Associated Package:
    HATKit

First version: 2026-11-10
Revised 2026-12-04: header and docstrings in the HATKit house style

Usage:
    from hatkit.intervals import read_bed, write_bed, OverlapIndex
"""

from __future__ import annotations

import bisect
import re
from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path

import pandas as pd

BED3 = ["chrom", "start", "end"]
_PEAK_ID = re.compile(r"^(.+)_([0-9]+)_([0-9]+)$")


def read_bed(path: str | Path, extra_cols: Iterable[str] = ()) -> pd.DataFrame:
    """
    Read a BED file, skipping blank, '#', 'track' and 'browser' lines.

    Params:
        - path (str | Path): BED file.
        - extra_cols (iterable of str): names for columns after the first three.

    Returns:
        - df (pd.DataFrame): chrom, start, end (int64) plus the named extra columns.
    """
    names = BED3 + list(extra_cols)
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\r\n").split("\t")
            rows.append(f[: len(names)])
    df = pd.DataFrame(rows, columns=names[: max((len(r) for r in rows), default=3)])
    df["start"] = df["start"].astype("int64")
    df["end"] = df["end"].astype("int64")
    return df


def write_bed(df: pd.DataFrame, path: str | Path, cols: Iterable[str] = BED3) -> None:
    """
    Write selected columns as a headerless, coordinate-sorted BED.

    Params:
        - df (pd.DataFrame): intervals.
        - path (str | Path): output file.
        - cols (iterable of str): columns to write. Default chrom, start, end.

    Results:
        - path (file): the BED file.
    """
    out = df[list(cols)].sort_values(["chrom", "start", "end"])
    out.to_csv(path, sep="\t", header=False, index=False)


def homer_to_bed(df: pd.DataFrame) -> pd.DataFrame:
    """
    Convert HOMER 1-based inclusive coordinates to BED 0-based half-open.

    Params:
        - df (pd.DataFrame): table with start and end from a HOMER peak file.

    Returns:
        - df (pd.DataFrame): copy with start shifted down by one.
    """
    out = df.copy()
    out["start"] = out["start"].astype("int64") - 1
    out["end"] = out["end"].astype("int64")
    return out


def peak_id(df: pd.DataFrame) -> pd.Series:
    """
    Build the canonical chrom_start_end id from 0-based coordinates. Call it
    after homer_to_bed(): an id from HOMER's 1-based start is off by one and
    matches nothing.

    Params:
        - df (pd.DataFrame): table with chrom, start, end.

    Returns:
        - ids (pd.Series): one id per row.
    """
    return df["chrom"].astype(str) + "_" + df["start"].astype(str) + "_" + df["end"].astype(str)


def parse_peak_id(pid: str) -> tuple[str, int, int] | None:
    """
    Inverse of peak_id(). Anchors on the last two integer fields, so contigs
    containing underscores (chr6_ssto_hap7) parse correctly.

    Params:
        - pid (str): a chrom_start_end id.

    Returns:
        - coords (tuple | None): (chrom, start, end), or None if pid does not parse.
    """
    m = _PEAK_ID.match(str(pid))
    if not m:
        return None
    return m.group(1), int(m.group(2)), int(m.group(3))


class OverlapIndex:
    """
    Sorted per-chromosome index answering "does this interval hit anything",
    from integrative io_common.build_index / overlaps_any. Intervals are BED
    half-open; slop widens the query on both sides.

    Params:
        - df (pd.DataFrame): reference intervals (chrom, start, end).
    """

    def __init__(self, df: pd.DataFrame):
        by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
        for c, s, e in df[BED3].itertuples(index=False):
            by_chrom[str(c)].append((int(s), int(e)))
        self._starts: dict[str, list[int]] = {}
        self._ends: dict[str, list[int]] = {}
        self._max_len: dict[str, int] = {}
        for c, ivs in by_chrom.items():
            ivs.sort()
            self._starts[c] = [s for s, _ in ivs]
            self._ends[c] = [e for _, e in ivs]
            self._max_len[c] = max(e - s for s, e in ivs)

    def overlaps(self, chrom: str, start: int, end: int, slop: int = 0) -> bool:
        """
        Test one query interval against the index.

        Params:
            - chrom (str), start (int), end (int): the query, BED convention.
            - slop (int): bases added to both sides of the query. Default 0.

        Returns:
            - hit (bool): True if any reference interval overlaps.
        """
        starts = self._starts.get(chrom)
        if not starts:
            return False
        qs, qe = start - slop, end + slop
        hi = bisect.bisect_left(starts, qe)  # starts < qe
        lo = bisect.bisect_left(starts, qs - self._max_len[chrom])
        ends = self._ends[chrom]
        return any(ends[i] > qs for i in range(lo, hi))

    def mask(self, df: pd.DataFrame, slop: int = 0) -> pd.Series:
        """
        Test every row of a table against the index.

        Params:
            - df (pd.DataFrame): query intervals (chrom, start, end).
            - slop (int): bases added to both sides of each query. Default 0.

        Function Calls:
            - overlaps(): per-row test.

        Returns:
            - mask (pd.Series): True where the row overlaps the index.
        """
        return pd.Series(
            [
                self.overlaps(str(c), int(s), int(e), slop)
                for c, s, e in df[BED3].itertuples(index=False)
            ],
            index=df.index,
        )
