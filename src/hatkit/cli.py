"""
FileName: cli.py

Author: Christopher M. Rogers (https://github.com/RogersChrisM/)

Description:
    Command-line entry point for the HATKit library: hatkit <command> ...

Params:
    da <table>       call gained/lost peaks from a differential table
        --outdir (required)  : output directory.
        --pval (required)    : nominal | fdr, the p-value column to threshold.
        --pval-max           : p-value cutoff. Default 0.05.
        --lfc                : absolute log2 fold-change cutoff. Default 1.
        --lfc-sign           : -1 for tables made with treatment/background swapped.
        --coords             : homer | bed coordinate convention. Default homer.
        --contigs            : canonical | primary | none. Default canonical.
        --prefix             : output file prefix. Default da.
    contigs <bed>    keep only canonical/primary contigs
        --out (required)     : output BED.
        --mode               : canonical | primary | none. Default canonical.
    -v, --verbose    log progress.

Script Requirements:
    pandas, numpy

Associated Package:
    HATKit

First version: 2026-11-10
Revised 2026-12-04: header and docstrings in the HATKit house style

Usage:
    hatkit da atac_diff.tsv --pval fdr --lfc 1 --outdir da/ --prefix atac
    hatkit contigs peaks.bed --mode canonical --out peaks.canonical.bed
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from . import __version__
from .de import call_da, load_de_table
from .genome import MODES, filter_contigs
from .intervals import read_bed, write_bed


def _cmd_da(a: argparse.Namespace) -> int:
    """
    Run 'hatkit da'.

    Params:
        - a (argparse.Namespace): parsed arguments.

    Function Calls:
        - load_de_table(), filter_contigs(), call_da(), write_bed().

    Returns:
        - status (int): 0 on success.

    Results:
        - <prefix>_gained.bed, <prefix>_lost.bed (file): called regions.
        - <prefix>_counts.tsv (file): gained / lost / ns counts.
    """
    df = load_de_table(a.table, pval=a.pval, lfc_sign=a.lfc_sign, coords=a.coords)
    df = filter_contigs(df, a.contigs, label="DE rows")
    df["call"] = call_da(df, a.lfc, a.pval_max)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    for label in ("gained", "lost"):
        write_bed(df[df["call"] == label], out / f"{a.prefix}_{label}.bed")
    counts = df["call"].value_counts().reindex(["gained", "lost", "ns"], fill_value=0)
    counts.rename_axis("call").rename("n").to_csv(out / f"{a.prefix}_counts.tsv", sep="\t")
    print(counts.to_string())
    return 0


def _cmd_contigs(a: argparse.Namespace) -> int:
    """
    Run 'hatkit contigs'.

    Params:
        - a (argparse.Namespace): parsed arguments.

    Function Calls:
        - read_bed(), filter_contigs(), write_bed().

    Returns:
        - status (int): 0 on success.

    Results:
        - --out (file): the filtered BED.
    """
    df = read_bed(a.bed)
    write_bed(filter_contigs(df, a.mode, label=Path(a.bed).name), a.out)
    return 0


def build_parser() -> argparse.ArgumentParser:
    """
    Build the argument parser for all subcommands.

    Returns:
        - parser (argparse.ArgumentParser): the configured parser.
    """
    p = argparse.ArgumentParser(prog="hatkit", description="HATKit command-line tools")
    p.add_argument("--version", action="version", version=f"hatkit {__version__}")
    p.add_argument("-v", "--verbose", action="store_true")
    sub = p.add_subparsers(dest="command", required=True)

    d = sub.add_parser("da", help="call gained/lost peaks from a differential table")
    d.add_argument("table")
    d.add_argument("--outdir", required=True)
    d.add_argument("--prefix", default="da")
    d.add_argument(
        "--pval",
        choices=("nominal", "fdr"),
        required=True,
        help="which p-value column to threshold (no default: it differs per assay)",
    )
    d.add_argument("--pval-max", type=float, default=0.05)
    d.add_argument("--lfc", type=float, default=1.0, help="absolute log2 fold-change cutoff")
    d.add_argument(
        "--lfc-sign",
        type=float,
        default=1.0,
        help="-1 for tables generated with treatment/background swapped",
    )
    d.add_argument("--coords", choices=("homer", "bed"), default="homer")
    d.add_argument("--contigs", choices=MODES, default="canonical")
    d.set_defaults(func=_cmd_da)

    c = sub.add_parser("contigs", help="keep only canonical/primary contigs in a BED")
    c.add_argument("bed")
    c.add_argument("--out", required=True)
    c.add_argument("--mode", choices=MODES, default="canonical")
    c.set_defaults(func=_cmd_contigs)
    return p


def main(argv: list[str] | None = None) -> int:
    """
    Parse arguments, set up logging and run the chosen subcommand.

    Params:
        - argv (list of str | None): arguments; None reads sys.argv.

    Function Calls:
        - build_parser(): argument definitions.

    Returns:
        - status (int): the subcommand's exit status.
    """
    a = build_parser().parse_args(argv)
    logging.basicConfig(
        level=logging.INFO if a.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    return a.func(a)


if __name__ == "__main__":
    sys.exit(main())
