"""
FileName: genome.py

Author: Christopher M. Rogers (https://github.com/RogersChrisM/)

Description:
    Contig filtering: one rule for which contigs survive, applied the same way
    everywhere. In v1.0 this lived in miniAID utils.py (regex), integrative
    io_common.py (explicit set) and WT 00b_canonical_peaks.sh (awk), and the
    copies had to be kept in step by hand. A peak set filtered one way and a
    subclass set filtered another sends alt-haplotype peaks to "unassigned".

Script Requirements:
    pandas

Associated Package:
    HATKit

First version: 2026-11-10
Revised 2026-12-04: header and docstrings in the HATKit house style

Usage:
    from hatkit.genome import filter_contigs
    peaks = filter_contigs(peaks, mode="canonical")
"""

from __future__ import annotations

import logging
import re

import pandas as pd

log = logging.getLogger(__name__)

CONTIG_PATTERNS = {
    "canonical": re.compile(r"^chr([0-9]+|X|Y)$"),  # autosomes + X/Y
    "primary": re.compile(r"^chr([0-9]+|X|Y|M)$"),  # canonical + chrM
}
MODES = ("canonical", "primary", "none")


def contig_pattern(mode: str) -> re.Pattern | None:
    """
    Look up the regex a contig name must match to be kept.

    Params:
        - mode (str): 'canonical' (chr1-22, X, Y), 'primary' (canonical + chrM)
          or 'none' (keep everything).

    Returns:
        - pattern (re.Pattern | None): compiled regex, or None for mode 'none'.
    """
    if mode == "none":
        return None
    try:
        return CONTIG_PATTERNS[mode]
    except KeyError:
        raise ValueError(f"contig mode must be one of {MODES}, got {mode!r}") from None


def keep_mask(chroms: pd.Series, mode: str = "canonical") -> pd.Series:
    """
    Mark which contig names survive a filter mode.

    Params:
        - chroms (pd.Series): contig names.
        - mode (str): filter mode, see contig_pattern(). Default 'canonical'.

    Function Calls:
        - contig_pattern(): regex for the mode.

    Returns:
        - mask (pd.Series): True where the contig is kept.
    """
    rx = contig_pattern(mode)
    if rx is None:
        return pd.Series(True, index=chroms.index)
    return chroms.astype(str).str.match(rx)


def filter_contigs(
    df: pd.DataFrame,
    mode: str = "canonical",
    chrom_col: str = "chrom",
    label: str = "peaks",
    expect_clean: bool = False,
) -> pd.DataFrame:
    """
    Drop rows on contigs outside a filter mode and log how many went.

    Params:
        - df (pd.DataFrame): table with a contig column.
        - mode (str): filter mode, see contig_pattern(). Default 'canonical'.
        - chrom_col (str): name of the contig column. Default 'chrom'.
        - label (str): what the rows are, for the log message. Default 'peaks'.
        - expect_clean (bool): the set was already filtered upstream, so any
          removal is logged as a WARNING because the upstream filter and this
          consumer disagree (v1.0: verify_contigs_df). Default False.

    Function Calls:
        - keep_mask(): which rows survive.

    Returns:
        - df (pd.DataFrame): the kept rows; the input itself if nothing was dropped.
    """
    keep = keep_mask(df[chrom_col], mode)
    n_drop = int((~keep).sum())
    if n_drop == 0:
        log.info("contigs (%s): all %d %s kept", mode, len(df), label)
        return df
    top = df.loc[~keep, chrom_col].value_counts().head(5).to_dict()
    level = logging.WARNING if expect_clean else logging.INFO
    log.log(level, "contigs (%s): dropped %d/%d %s %s", mode, n_drop, len(df), label, top)
    return df[keep].copy()
