#!/usr/bin/env python3
"""
signal_summary.py
Quantify the step-06 signal matrix so the acute-vs-chronic question is read from
numbers, not a metaplot. For every model_class (group) x condition (sample) it
reports the mean center-window ATAC signal, then forms the two contrasts that
decide the fork for the competition class:

    acute   = miniAID_treated / miniAID_untreated
    chronic = mean(KO51,KO56) / WT

If the competition loci gain signal chronically (KO>WT) but NOT acutely
(treated~=untreated), the dissociation is biological -- competition is a slow /
secondary process. If they also rise acutely (even sub-threshold, below the
165-peak FDR cut), the acute machinery does touch them and the reciprocity miss
was a power/timescale effect.

Reads the computeMatrix .gz directly (JSON header line, then BED6 + value matrix;
value columns located via the header's sample_boundaries, so metadata-column count
is inferred rather than assumed).

USAGE
    python3 signal_summary.py --matrix <run>/06_aggregate/matrix.gz \
                              --out <run>/06_aggregate/signal_summary.tsv
"""

import argparse
import gzip
import json
import sys

import numpy as np
import pandas as pd


def load_matrix(path):
    with gzip.open(path, "rt") as fh:
        head = fh.readline()
    meta = json.loads(head[1:] if head.startswith("@") else head)
    df = pd.read_csv(path, sep="\t", skiprows=1, header=None)
    samples = [s for s in meta["sample_labels"]]
    groups = [g[:-4] if g.endswith(".bed") else g for g in meta["group_labels"]]
    sb = meta["sample_boundaries"]   # indices into the VALUE matrix (len n_samples+1)
    gb = meta["group_boundaries"]    # row indices (len n_groups+1)
    n_value_cols = sb[-1]
    meta_cols = df.shape[1] - n_value_cols   # BED6 normally = 6; inferred to be safe
    if meta_cols < 0:
        sys.exit(f"ERROR: matrix has {df.shape[1]} cols but header expects "
                 f">= {n_value_cols} value cols")
    values = df.iloc[:, meta_cols:].to_numpy(dtype=float)
    return samples, groups, sb, gb, values


def center_slice(nbins, frac=0.34):
    c = nbins // 2
    half = max(1, int(nbins * frac / 2))
    return slice(max(0, c - half), min(nbins, c + half + 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--matrix", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--center-frac", type=float, default=0.34,
                    help="fraction of bins around the reference point to average")
    args = ap.parse_args()

    samples, groups, sb, gb, values = load_matrix(args.matrix)
    print(f"matrix: {len(groups)} classes x {len(samples)} conditions")

    rows = []
    for gi, g in enumerate(groups):
        r0, r1 = gb[gi], gb[gi + 1]
        n_loci = r1 - r0
        for si, s in enumerate(samples):
            c0, c1 = sb[si], sb[si + 1]
            block = values[r0:r1, c0:c1]
            cs = center_slice(c1 - c0, args.center_frac)
            with np.errstate(invalid="ignore"):
                mean = float(np.nanmean(block[:, cs])) if block.size else float("nan")
            rows.append((g, s, n_loci, mean))

    long = pd.DataFrame(rows, columns=["model_class", "condition", "n_loci", "mean_signal"])
    piv = long.pivot(index="model_class", columns="condition", values="mean_signal")
    nloci = long.groupby("model_class")["n_loci"].first()
    piv = piv.reindex(nloci.sort_values(ascending=False).index)   # biggest classes first

    long.to_csv(args.out, sep="\t", index=False)
    piv_out = args.out.replace(".tsv", "_matrix.tsv")
    piv.to_csv(piv_out, sep="\t")

    pd.set_option("display.width", 200, "display.max_columns", 40,
                  "display.float_format", lambda v: f"{v:7.3f}")
    print("\nmean center-window signal (model_class x condition):")
    print(piv.assign(n_loci=nloci.reindex(piv.index)).to_string())

    # ---- the fork: contrasts for competition (and its neighbours) -------------
    def ratio(cls, a, b):
        try:
            va, vb = piv.loc[cls, a], piv.loc[cls, b]
            return va / vb if vb else float("nan")
        except KeyError:
            return float("nan")

    def mean_of(cls, cols):
        vals = [piv.loc[cls, c] for c in cols if c in piv.columns]
        return float(np.nanmean(vals)) if vals else float("nan")

    ko_cols = [c for c in piv.columns if c.upper().startswith("KO")]
    print("\nfork contrasts (acute = treated/untreated, chronic = mean(KO)/WT):")
    print(f"  {'model_class':<20} {'n':>5} {'acute':>8} {'chronic':>8}")
    for cls in ["competition", "bcl11a_direct", "gata1_dependent",
                "bcl11a_acute_only", "bcl11a_chronic_only"]:
        if cls not in piv.index:
            continue
        acute = ratio(cls, "miniAID_treated", "miniAID_untreated")
        chronic = (mean_of(cls, ko_cols) / piv.loc[cls, "WT"]
                   if "WT" in piv.columns and ko_cols else float("nan"))
        print(f"  {cls:<20} {int(nloci[cls]):>5} {acute:>8.3f} {chronic:>8.3f}")

    print(f"\n  -> {args.out}")
    print(f"  -> {piv_out}")
    print("\nRead: competition with chronic>1 but acute~=1 => dissociation is biological "
          "(slow/secondary). acute>1 too => acute machinery touches them (power/timescale).")


if __name__ == "__main__":
    main()
