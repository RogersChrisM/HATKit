#!/usr/bin/env python3
# =============================================================================
# 10c_gata1_fdr_summary.py — source the GATA1 FDR-null claim.
#
# WHY THIS STEP EXISTS
#   Chapter 5.6 states the GATA1 differential-occupancy analysis is FDR-null:
#   no region passes q <= 0.05. That was established by inspecting the
#   UNFILTERED DESeq2 output before any fold-change filtering — but the pipeline
#   emits no file behind the claim (the by-class summary in step 18 carries no
#   significance, and the config's GATA1 table is the .fc5 PREFILTERED set). A
#   reader cannot verify "0 of N at q<=0.05" from a prefiltered table, because
#   the prefilter already removed the non-significant regions. This step emits
#   the count from the UNFILTERED table so the null is sourced, not asserted.
#
# CRITICAL GUARD
#   Running this on a fold-change-prefiltered table (e.g. *.fc5.tsv) would give
#   a MEANINGLESS count: the denominator has already been filtered, so "0 pass
#   FDR" would be an artifact of the prefilter, not the finding. The step
#   therefore REFUSES to run if the input looks prefiltered (every row already
#   exceeds a |LFC| floor) and tells you to point it at the unfiltered table.
#
# INPUT / OUTPUT
#   --deseq2-gata1-unfiltered  the UNFILTERED GATA1 DESeq2 table (NOT .fc5).
#                              Default: the config path with '.fc5' stripped.
#   --q-thresh                 FDR threshold (default 0.05).
#   --outdir                   output dir.
#
#   Emits gata1_da_fdr_summary.tsv:
#     n_regions, n_q05 (expected 0), min_q, min_q_region, and the q threshold.
# =============================================================================
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import pandas as pd

from utils import detect_lfc_col, detect_pval_col


def parse_args():
    p = argparse.ArgumentParser(description="GATA1 FDR-null summary")
    p.add_argument("--deseq2-gata1-unfiltered", required=True,
                   help="UNFILTERED GATA1 DESeq2 table (NOT the .fc5 prefiltered "
                        "set). The FDR-null cannot be sourced from a prefiltered "
                        "table.")
    p.add_argument("--q-thresh", type=float, default=0.05)
    p.add_argument("--prefilter-lfc-floor", type=float, default=1.0,
                   help="If EVERY region exceeds this |LFC|, the table looks "
                        "prefiltered and the step refuses to run.")
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    path = args.deseq2_gata1_unfiltered
    if not os.path.isfile(path):
        sys.exit(f"ERROR: GATA1 unfiltered DESeq2 table not found: {path}\n"
                 f"  Point --deseq2-gata1-unfiltered at the non-.fc5 table.")
    if ".fc5" in os.path.basename(path):
        sys.exit(f"ERROR: this looks like the fc5 PREFILTERED table:\n  {path}\n"
                 f"  The FDR-null must be counted on the UNFILTERED table, or "
                 f"'0 pass FDR' is an artifact of the prefilter. Point this at "
                 f"the non-.fc5 DESeq2 output.")

    df = pd.read_csv(path, sep="\t")
    df.columns = [c.lstrip("#").strip() for c in df.columns]

    lfc_col = detect_lfc_col(df.columns)
    # We want the ADJUSTED (FDR/q) column specifically for the null claim.
    q_col = detect_pval_col(df.columns, adjusted=True)
    if lfc_col is None:
        sys.exit(f"no fold-change column in {path}\n  columns: {list(df.columns)}")
    if q_col is None:
        sys.exit(f"no adjusted/q-value column in {path}\n  columns: {list(df.columns)}\n"
                 f"  The FDR-null needs a q column; a table with only nominal p "
                 f"cannot source it.")

    df[lfc_col] = pd.to_numeric(df[lfc_col], errors="coerce")
    df[q_col]   = pd.to_numeric(df[q_col],   errors="coerce")
    df = df.dropna(subset=[q_col])
    n = len(df)
    if n == 0:
        sys.exit("no regions with a usable q-value after parsing")

    # ── Prefilter guard ──────────────────────────────────────────────────────
    # If every region already exceeds the |LFC| floor, this is a prefiltered
    # table and the count is meaningless. Refuse.
    lfc_ok = df[lfc_col].abs()
    frac_over = (lfc_ok >= args.prefilter_lfc_floor).mean()
    if frac_over > 0.99:
        sys.exit(
            f"ERROR: {frac_over:.1%} of regions exceed |LFC| >= "
            f"{args.prefilter_lfc_floor} — this table looks PREFILTERED by fold "
            f"change, so 'n at q<={args.q_thresh}' would be an artifact of the "
            f"prefilter, not the finding. Point --deseq2-gata1-unfiltered at the "
            f"UNFILTERED DESeq2 output.")

    n_sig = int((df[q_col] <= args.q_thresh).sum())
    min_q = float(df[q_col].min())
    min_q_row = df.loc[df[q_col].idxmin()]
    # Best-effort region label for the min-q region.
    region = None
    for c in ("chr", "Chr", "chrom", "PeakID", "peak_id"):
        if c in df.columns:
            region = str(min_q_row[c])
            break

    out = os.path.join(args.outdir, "gata1_da_fdr_summary.tsv")
    with open(out, "w") as fh:
        fh.write("metric\tvalue\n")
        fh.write(f"source_table\t{os.path.basename(path)}\n")
        fh.write(f"q_threshold\t{args.q_thresh}\n")
        fh.write(f"n_regions\t{n}\n")
        fh.write(f"n_pass_fdr\t{n_sig}\n")
        fh.write(f"min_q\t{min_q:.6g}\n")
        if region is not None:
            fh.write(f"min_q_region\t{region}\n")
        fh.write(f"fdr_null\t{'yes' if n_sig == 0 else 'NO'}\n")

    verdict = ("FDR-NULL confirmed: no region passes"
               if n_sig == 0 else
               f"NOT null: {n_sig} region(s) pass")
    print(f"  GATA1 FDR at q<={args.q_thresh}: {verdict} "
          f"(n={n}, min_q={min_q:.3g}) → gata1_da_fdr_summary.tsv")
    if n_sig != 0:
        print(f"  *** NOTE: {n_sig} regions pass FDR — this CONTRADICTS the "
              f"stated FDR-null. Re-check before citing 5.6.", file=sys.stderr)


if __name__ == "__main__":
    main()
