"""
FileName: test_core.py

Author: Christopher M. Rogers (https://github.com/RogersChrisM/)

Description:
    Tests for hatkit.genome, intervals, de, stats and the CLI, on small
    synthetic tables in tests/data/.

Script Requirements:
    pytest, pandas, numpy

Associated Package:
    HATKit

First version: 2026-11-10
Revised 2026-12-04: header and docstrings in the HATKit house style

Usage:
    pytest tests/test_core.py
"""

import logging
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from hatkit import cli, de, genome, intervals, stats

DATA = Path(__file__).parent / "data"


def bed(rows):
    """
    Build a BED3 DataFrame from (chrom, start, end) tuples.

    Params:
        - rows (list of tuple): intervals.

    Returns:
        - df (pd.DataFrame): chrom, start, end.
    """
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


# --- genome --------------------------------------------------------------------
def test_contig_modes():
    """
    canonical, primary and none keep the right contigs; unknown modes fail.
    """
    df = bed([("chr1", 0, 10), ("chrX", 0, 10), ("chrM", 0, 10), ("chrUn_gl000220", 0, 10)])
    assert genome.filter_contigs(df, "canonical")["chrom"].tolist() == ["chr1", "chrX"]
    assert genome.filter_contigs(df, "primary")["chrom"].tolist() == ["chr1", "chrX", "chrM"]
    assert len(genome.filter_contigs(df, "none")) == 4
    with pytest.raises(ValueError):
        genome.filter_contigs(df, "all")


def test_expect_clean_warns(caplog):
    """
    Dropping rows from a set expected to be clean logs a WARNING.
    """
    df = bed([("chr1", 0, 10), ("chr6_ssto_hap7", 0, 10)])
    with caplog.at_level(logging.INFO):
        genome.filter_contigs(df, "canonical", expect_clean=True)
    assert any(r.levelno == logging.WARNING for r in caplog.records)


# --- intervals -----------------------------------------------------------------
def test_peak_id_roundtrip_with_underscore_contig():
    """
    peak_id() and parse_peak_id() round-trip, including contigs with underscores.
    """
    df = bed([("chr6_ssto_hap7", 100, 200), ("chr1", 5, 9)])
    ids = intervals.peak_id(df)
    parsed = [intervals.parse_peak_id(i) for i in ids]
    assert parsed == [("chr6_ssto_hap7", 100, 200), ("chr1", 5, 9)]
    assert intervals.parse_peak_id("not_a_peak") is None


def test_homer_to_bed_shifts_start_only():
    """
    HOMER to BED conversion moves start down by one and leaves end alone.
    """
    out = intervals.homer_to_bed(bed([("chr1", 101, 200)]))
    assert (out["start"].iloc[0], out["end"].iloc[0]) == (100, 200)


def test_read_write_bed(tmp_path):
    """
    read_bed() skips header lines; write_bed() writes sorted BED3.
    """
    p = tmp_path / "x.bed"
    p.write_text("track name=x\n#c\nchr2\t5\t9\tn1\nchr1\t1\t3\tn2\n")
    df = intervals.read_bed(p, extra_cols=["name"])
    assert df["name"].tolist() == ["n1", "n2"]
    intervals.write_bed(df, tmp_path / "y.bed")
    assert (tmp_path / "y.bed").read_text().splitlines()[0] == "chr1\t1\t3"


def test_overlap_index_matches_brute_force():
    """
    OverlapIndex agrees with a brute-force overlap test, with and without slop.
    """
    r = np.random.default_rng(0)
    ref = bed(
        [
            ("chr1", int(s), int(s + w))
            for s, w in zip(r.integers(0, 10_000, 300), r.integers(1, 400, 300), strict=True)
        ]
    )
    q = bed(
        [
            ("chr1", int(s), int(s + w))
            for s, w in zip(r.integers(0, 10_000, 500), r.integers(1, 50, 500), strict=True)
        ]
    )
    idx = intervals.OverlapIndex(ref)
    for slop in (0, 25):
        brute = [
            bool(((ref.start < e + slop) & (ref.end > s - slop)).any())
            for _, s, e in q.itertuples(index=False)
        ]
        assert idx.mask(q, slop).tolist() == brute
    assert not idx.overlaps("chr2", 0, 10)


def test_overlap_half_open():
    """
    Abutting intervals do not overlap (half-open coordinates).
    """
    idx = intervals.OverlapIndex(bed([("chr1", 10, 20)]))
    assert not idx.overlaps("chr1", 20, 30)  # abutting is not overlapping
    assert idx.overlaps("chr1", 19, 30)


# --- differential tables ---------------------------------------------------------
def test_column_detection_skips_homer_cmd_column():
    """
    Fold-change and p-value detection ignore HOMER's command-line column.
    """
    cols = pd.read_csv(DATA / "homer_deseq2.tsv", sep="\t", nrows=0).columns
    assert de.detect_lfc_col(cols) == "treated vs. untreated Log2 Fold Change"
    assert de.detect_pval_col(cols) == "treated vs. untreated p-value"
    assert de.detect_pval_col(cols, adjusted=True) == "treated vs. untreated adj. p-value"


def test_is_sample_column():
    """
    Sample columns are told apart from statistic columns.
    """
    assert de.is_sample_column("treated_r1")
    assert not de.is_sample_column("logFC_treated_vs_untreated")
    assert not de.is_sample_column("Chr")


def test_load_homer_table():
    """
    A HOMER DESeq2 table loads with BED coordinates, either p-value and a sign flip.
    """
    df = de.load_de_table(DATA / "homer_deseq2.tsv", pval="nominal")
    assert df.loc[0, ["chrom", "start", "end"]].tolist() == ["chr1", 100, 200]  # 1-based -> BED
    assert df.loc[0, "gene_name"] == "GATA1" and df.loc[0, "dist_to_tss"] == -50
    assert de.load_de_table(DATA / "homer_deseq2.tsv", pval="fdr").loc[0, "pval"] == 0.01
    flipped = de.load_de_table(DATA / "homer_deseq2.tsv", pval="nominal", lfc_sign=-1)
    assert flipped.loc[0, "lfc"] == -2.5


def test_load_peak_id_table():
    """
    A table without coordinate columns gets them from its peak ids.
    """
    df = de.load_de_table(DATA / "peakid_de.tsv", pval="fdr")
    assert df[["chrom", "start", "end"]].values.tolist() == [
        ["chr6_ssto_hap7", 100, 200],
        ["chr3", 500, 700],
    ]
    assert df["pval"].tolist() == [0.04, 0.002]


def test_load_rejects_bad_args():
    """
    An unknown p-value mode is rejected.
    """
    with pytest.raises(ValueError):
        de.load_de_table(DATA / "homer_deseq2.tsv", pval="adjusted")


def test_call_da():
    """
    Rows are called gained, lost or ns from the fold-change and p-value cutoffs.
    """
    df = de.load_de_table(DATA / "homer_deseq2.tsv", pval="nominal")
    assert de.call_da(df, lfc=1.0, pval=0.05).tolist() == [
        "gained",
        "lost",
        "ns",
        "gained",
        "gained",
    ]


# --- stats ---------------------------------------------------------------------
def test_bh_fdr_known_values():
    """
    BH adjustment matches hand-computed values; NaNs pass through.
    """
    p = [0.01, 0.04, 0.03, 0.005, np.nan]
    expected = [0.02, 0.04, 0.04, 0.02, np.nan]
    np.testing.assert_allclose(stats.bh_fdr(p), expected, equal_nan=True)


def test_empirical_p():
    """
    Permutation p-values use the +1 correction in both directions.
    """
    assert stats.empirical_p(5, [1, 2, 6, 7]) == 3 / 5
    assert stats.empirical_p(0, [1, 2, 3], alternative="less") == 1 / 4


def test_rng_requires_seed():
    """
    rng() refuses a missing seed and is reproducible with one.
    """
    with pytest.raises(ValueError):
        stats.rng(None)
    assert stats.rng(1).integers(0, 100) == stats.rng(1).integers(0, 100)


# --- CLI -----------------------------------------------------------------------
def test_cli_da(tmp_path, capsys):
    """
    'hatkit da' writes gained/lost BEDs and counts, after contig filtering.
    """
    rc = cli.main(
        [
            "da",
            str(DATA / "homer_deseq2.tsv"),
            "--outdir",
            str(tmp_path),
            "--pval",
            "nominal",
            "--prefix",
            "x",
        ]
    )
    assert rc == 0
    counts = pd.read_csv(tmp_path / "x_counts.tsv", sep="\t", index_col=0)["n"]
    assert counts.to_dict() == {"gained": 2, "lost": 1, "ns": 1}  # chrUn row filtered
    assert (tmp_path / "x_gained.bed").read_text().splitlines()[0] == "chr1\t100\t200"
