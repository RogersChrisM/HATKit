"""
FileName: de.py

Author: Christopher M. Rogers (https://github.com/RogersChrisM/)

Description:
    Differential-peak tables: HOMER getDiffExpression / DESeq2 output and the
    derived up/down TSVs. Merges three v1.0 readers into one (miniAID
    load_homer_deseq2, KO load_homer, integrative parse_de_tsv). What differed
    between them is now an argument instead of a separate copy:
      * which p-value column counts (pval='nominal'|'fdr'; v1.0 read PVAL_MODE_*),
      * a sign flip for tables generated with -t/-b swapped (lfc_sign; v1.0
        read GATA1_LFC_SIGN),
      * coordinates from chrom/start/end columns or recovered from a peak id.

Script Requirements:
    pandas

Associated Package:
    HATKit

First version: 2026-11-10
Revised 2026-12-04: header and docstrings in the HATKit house style

Usage:
    from hatkit.de import load_de_table, call_da
    df = load_de_table("atac_diff.tsv", pval="fdr")
    df["call"] = call_da(df, lfc=1.0, pval=0.05)
"""

from __future__ import annotations

import logging
import re
from pathlib import Path

import pandas as pd

from .intervals import homer_to_bed, parse_peak_id

log = logging.getLogger(__name__)

PVAL_TOKENS = ("p-value", "pvalue", "pval", "p_value")
ADJ_TOKENS = ("adj", "fdr", "q-value", "qvalue", "qval", "padj")
STAT_TOKENS = (
    "pval", "p-value", "pvalue", "qval", "q-value", "padj", "fdr", "adj", "logfc", "log2fc",
    "foldchange", "fold_change", "fold change", "lfc", "basemean", "base_mean", "_mean",
    "mean_", "stat", "lfcse", "num_aggregated", "gene_name", "gene_id", "geneid", "entrez",
    "_sd", "_var", "_cv",
)  # fmt: skip
_RENAME = {
    "chr": "chrom", "chrom": "chrom", "start": "start", "end": "end",
    "gene name": "gene_name", "gene_name": "gene_name", "genename": "gene_name",
}  # fmt: skip
_ID_COLS = ("peakid", "peak_id", "id", "name")


def is_sample_column(col: str, conditions=("treated", "untreated", "wt", "ko")) -> bool:
    """
    Decide whether a column holds per-sample values rather than a statistic.
    Statistic tokens are rejected first, because 'logFC_treated_vs_untreated'
    contains a condition keyword but is not a sample.

    Params:
        - col (str): column name.
        - conditions (tuple of str): condition keywords that mark a sample.

    Returns:
        - is_sample (bool): True for a sample column.
    """
    cl = str(col).lower().strip()
    if any(t in cl for t in STAT_TOKENS) or cl in ("mean", "sd", "var", "cv", "stat"):
        return False
    return any(k in cl for k in conditions) or bool(re.search(r"_r[0-9]+$", cl))


def detect_lfc_col(columns) -> str | None:
    """
    Find the fold-change column. HOMER's first column embeds the command line
    (containing '-log2fold'), so result phrasing is matched before compact names.

    Params:
        - columns (iterable of str): column names.

    Returns:
        - name (str | None): the fold-change column, or None.
    """
    cols = list(columns)
    for c in cols:
        if "fold change" in c.lower():
            return c
    for c in cols:
        if c.lower().strip() in ("logfc", "log2fc", "log2foldchange", "log2_fold_change"):
            return c
    for c in cols:
        cl = c.lower()
        if "log" in cl and "fold" in cl and "cmd=" not in cl:
            return c
    return None


def detect_pval_col(columns, adjusted: bool = False) -> str | None:
    """
    Find the nominal or the adjusted p-value column.

    Params:
        - columns (iterable of str): column names.
        - adjusted (bool): False for the nominal p-value, True for FDR/adjusted.

    Returns:
        - name (str | None): the p-value column, or None.
    """
    for c in columns:
        cl = c.lower().strip()
        if "cmd=" in cl:
            continue
        if adjusted != any(a in cl for a in ADJ_TOKENS):
            continue
        if any(p in cl for p in PVAL_TOKENS):
            return c
        if adjusted and cl in ("padj", "qval", "qvalue", "q-value", "fdr"):
            return c
    return None


def load_de_table(
    path: str | Path,
    pval: str = "nominal",
    lfc_sign: float = 1.0,
    coords: str = "homer",
) -> pd.DataFrame:
    """
    Load a differential table into chrom/start/end/lfc/pval, plus gene_name,
    dist_to_tss and annotation when present, with coordinates in BED convention.

    Params:
        - path (str | Path): tab- or comma-separated table.
        - pval (str): 'nominal' or 'fdr', the p-value column to use. Required in
          spirit: the right choice differs per assay, and a wrong one yields
          empty sets rather than errors.
        - lfc_sign (float): multiply fold changes by this; -1 for tables made
          with treatment and background swapped. Default 1.
        - coords (str): 'homer' (1-based starts, converted) or 'bed' (already
          0-based). Without chrom/start/end columns, coordinates come from a
          chrom_start_end peak id, which is 0-based by definition.

    Function Calls:
        - detect_lfc_col(), detect_pval_col(): find the statistic columns.
        - parse_peak_id(): coordinates from a peak id when columns are missing.
        - homer_to_bed(): 1-based to 0-based conversion.

    Returns:
        - df (pd.DataFrame): one row per region with numeric lfc and pval.
    """
    if pval not in ("nominal", "fdr"):
        raise ValueError(f"pval must be 'nominal' or 'fdr', got {pval!r}")
    if coords not in ("homer", "bed"):
        raise ValueError(f"coords must be 'homer' or 'bed', got {coords!r}")
    with open(path) as fh:
        sep = "\t" if "\t" in fh.readline() else ","
    df = pd.read_csv(path, sep=sep, low_memory=False)
    df.columns = [str(c).lstrip("#").strip() for c in df.columns]

    lfc_col = detect_lfc_col(df.columns)
    p_col = detect_pval_col(df.columns, adjusted=(pval == "fdr"))
    if lfc_col is None:
        raise ValueError(f"{path}: no fold-change column in {list(df.columns)}")
    if p_col is None:
        raise ValueError(f"{path}: no {pval} p-value column in {list(df.columns)}")

    rename = {lfc_col: "lfc", p_col: "pval"}
    for c in df.columns:
        cl = c.lower().strip()
        if cl in _RENAME:
            rename[c] = _RENAME[cl]
        elif "dist" in cl and "tss" in cl:
            rename[c] = "dist_to_tss"
        elif "annotation" in cl and "detailed" not in cl:
            rename[c] = "annotation"
    df = df.rename(columns=rename)

    have_coords = {"chrom", "start", "end"} <= set(df.columns)
    if not have_coords:
        id_col = next((c for c in df.columns if c.lower() in _ID_COLS), None)
        parsed = df[id_col].map(parse_peak_id) if id_col else None
        if parsed is None or parsed.isna().any():
            raise ValueError(f"{path}: no chrom/start/end columns and no parsable peak id")
        df[["chrom", "start", "end"]] = pd.DataFrame(parsed.tolist(), index=df.index)

    for c in ("lfc", "pval", "start", "end", "dist_to_tss"):
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["lfc", "pval", "start", "end"])
    if have_coords and coords == "homer":
        df = homer_to_bed(df)
    else:
        df["start"] = df["start"].astype("int64")
        df["end"] = df["end"].astype("int64")
    if lfc_sign != 1.0:
        df["lfc"] = df["lfc"] * lfc_sign
    log.info("%s: %d rows [lfc=%r pval=%r (%s)]", Path(path).name, len(df), lfc_col, p_col, pval)
    return df


def call_da(df: pd.DataFrame, lfc: float, pval: float) -> pd.Series:
    """
    Label each row gained, lost or not significant. Positive fold change = gained.

    Params:
        - df (pd.DataFrame): table from load_de_table().
        - lfc (float): absolute log2 fold-change cutoff.
        - pval (float): p-value cutoff (on whichever column was loaded).

    Returns:
        - calls (pd.Series): 'gained', 'lost' or 'ns' per row.
    """
    sig = df["pval"] <= pval
    out = pd.Series("ns", index=df.index)
    out[sig & (df["lfc"] >= lfc)] = "gained"
    out[sig & (df["lfc"] <= -lfc)] = "lost"
    return out
