#!/usr/bin/env python3
# =============================================================================
# cryptic_accessibility_placement.py  —  Fig 6.2-A compute step.
#
# Place cryptic loci on the WT ATAC signal continuum: quantify per-base mean WT
# ATAC signal at three region sets on the SAME track and anchor the cryptic set
# between a CALLED-peak threshold (low tail of the WT ATAC union = the caller's
# effective threshold) and an EMPTY-FLOOR reference (WT-closed background).
#
# Pipeline-wired: paths come from the wrapper's env (with --flag overrides). It
# writes per-locus + summary AND dumps the raw signal vectors + anchors so
# 06_placement_plot.py can render Fig 6.2-A (ETD) without re-running deepTools.
#
# Guardrails (unchanged from the frozen analysis; median 3.45 must reproduce):
#   * PARENTAL WT ATAC bigwig, not the untreated degron clone (leak inflates it).
#   * Per-base MEAN (multiBigwigSummary default) — width does not confound.
#   * CALLED = the WT ATAC union; its lower edge IS the calling threshold.
#   * THRESH_PCTILE=5 on the large union is robust to single-replicate tail noise.
#   * Bin names avoid "closed"/"inaccessible" on purpose.
#
# Prereq: deepTools (multiBigwigSummary) + bedtools on PATH (load before running).
# =============================================================================
import argparse
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd

MAIN_CHROM = r"^chr([1-9]|1[0-9]|2[0-2]|X)$"


def have(tool):
    from shutil import which
    return which(tool) is not None


def generate_floor(union_peaks, gained_bed, blacklist, chromsizes, out_bed,
                   n, width, seed, outdir):
    """Random genomic intervals open NOWHERE in WT ATAC, off gained + blacklist."""
    for f in (union_peaks, gained_bed, blacklist, chromsizes):
        if not os.path.exists(f):
            sys.exit(f"ERROR: floor generation needs missing input: {f}")
    tmp = os.path.join(outdir, "_tmp"); os.makedirs(tmp, exist_ok=True)
    chroms = os.path.join(tmp, "floor_chroms.sizes")
    excl   = os.path.join(tmp, "floor_excl.bed")
    templ  = os.path.join(tmp, "floor_template.bed")
    with open(chromsizes) as fi, open(chroms, "w") as fo:
        for line in fi:
            if re.match(MAIN_CHROM, line.split("\t")[0]):
                fo.write(line)
    cmd_excl = (
        f"cat {union_peaks!r} {gained_bed!r} {blacklist!r} | cut -f1-3 "
        f"| awk '$1 ~ /{MAIN_CHROM}/' | sort -k1,1 -k2,2n | bedtools merge > {excl!r}"
    )
    subprocess.run(["bash", "-c", cmd_excl], check=True)
    with open(templ, "w") as fo:
        for i in range(n):
            fo.write(f"chr1\t0\t{width}\tf{i}\n")
    cmd_shuf = (
        f"bedtools shuffle -i {templ!r} -g {chroms!r} -excl {excl!r} "
        f"-noOverlapping -seed {seed} | sort -k1,1 -k2,2n > {out_bed!r}"
    )
    subprocess.run(["bash", "-c", cmd_shuf], check=True)
    got = sum(1 for _ in open(out_bed))
    print(f"  generated floor: {out_bed} ({got} regions; requested {n})")
    if got < n:
        print(f"  NOTE: placed {got} < {n} (tight space); still fine as a floor sample.")


def quantify(bed, bw, threads, tmp_tab, label):
    """Per-base mean signal of `bw` over each region in `bed`."""
    for f in (bed, bw):
        if not os.path.exists(f):
            sys.exit(f"ERROR: missing input: {f}")
    npz = os.path.splitext(tmp_tab)[0] + ".npz"   # deepTools needs -o even for --outRawCounts
    subprocess.run(
        ["multiBigwigSummary", "BED-file", "-b", bw, "--BED", bed,
         "-o", npz, "--outRawCounts", tmp_tab, "-p", str(threads)],
        check=True,
    )
    df = pd.read_csv(tmp_tab, sep="\t", header=None, skiprows=1,
                     usecols=[0, 1, 2, 3], names=["chr", "start", "end", "signal"])
    n_nan = int(df["signal"].isna().sum())
    if n_nan:
        print(f"  [{label}] {n_nan}/{len(df)} regions had no bigwig data -> treated as 0")
    df["signal"] = df["signal"].fillna(0.0)
    df["set"] = label
    print(f"  [{label}] {len(df)} regions, median signal = {df['signal'].median():.4g}")
    return df


def pct_rank(dist, values):
    s = np.sort(np.asarray(dist, dtype=float))
    idx = np.searchsorted(s, np.asarray(values, dtype=float), side="right")
    return 100.0 * idx / len(s)


def place_and_bin(cryptic, called, floor, thresh_pctile, floor_hi_pctile):
    called_sig = called["signal"].to_numpy()
    floor_sig  = floor["signal"].to_numpy()
    eff_threshold = float(np.percentile(called_sig, thresh_pctile))
    floor_hi      = float(np.percentile(floor_sig, floor_hi_pctile))
    floor_median  = float(np.median(floor_sig))
    refs = {
        "effective_threshold": eff_threshold, "thresh_pctile": thresh_pctile,
        "floor_hi": floor_hi, "floor_hi_pctile": floor_hi_pctile,
        "floor_median": floor_median, "called_median": float(np.median(called_sig)),
        "called_q1": float(np.percentile(called_sig, 25)),
        "n_called": len(called_sig), "n_floor": len(floor_sig),
    }
    if eff_threshold <= floor_hi:
        print("  *** WARN: effective threshold <= floor upper bound. Called peaks and the")
        print("      empty floor are NOT separable on this track. Check the floor set, the")
        print("      bigwig, or the reference (parental vs clone) before trusting the bins.")
    c = cryptic.copy()
    sig = c["signal"].to_numpy()
    c["dist_below_threshold"]  = sig - eff_threshold
    c["pct_within_called"]     = pct_rank(called_sig, sig)
    c["ratio_to_floor_median"] = np.where(floor_median > 0, sig / floor_median, np.nan)
    c["pct_within_floor"]      = pct_rank(floor_sig, sig)
    at_or_above = sig >= eff_threshold
    near_floor  = sig <= floor_hi
    c["bin"] = np.where(at_or_above, "at_or_above_call_threshold",
                np.where(near_floor,  "near_empty_floor", "graded_low"))
    return c, refs


def main():
    env = os.environ.get
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--wt-bw",       default=env("WT_ATAC_BW"),
                    help="PARENTAL WT ATAC bigwig (NOT the untreated clone)")
    ap.add_argument("--cryptic",     default=env("CRYPTIC_BED"))
    ap.add_argument("--called",      default=env("WT_ATAC_UNION"),
                    help="WT ATAC union peaks (the 'called' regime; n=75,387)")
    ap.add_argument("--gained",      default=env("GAINED_165_BED"))
    ap.add_argument("--blacklist",   default=env("HG19_BLACKLIST"))
    ap.add_argument("--chrom-sizes", default=env("HG19_CHROM_SIZES"))
    ap.add_argument("--floor-bed",   default=None,
                    help="existing empty-floor bed; if omitted, one is generated")
    ap.add_argument("--floor-n",     type=int, default=5000)
    ap.add_argument("--floor-width", type=int, default=300)
    ap.add_argument("--floor-seed",  type=int, default=7)
    ap.add_argument("--threads",     type=int, default=4)
    ap.add_argument("--thresh-pctile",   type=float, default=5.0)
    ap.add_argument("--floor-hi-pctile", type=float, default=95.0)
    ap.add_argument("--outdir", default=os.path.join(env("DATA", "."), "placement"))
    a = ap.parse_args()

    for name, v in [("--wt-bw", a.wt_bw), ("--cryptic", a.cryptic), ("--called", a.called)]:
        if not v:
            ap.error(f"missing {name} (set the flag or its env var)")
    if not have("multiBigwigSummary"):
        sys.exit("ERROR: multiBigwigSummary not on PATH — load deeptools first.")

    os.makedirs(a.outdir, exist_ok=True)
    tmp = os.path.join(a.outdir, "_tmp"); os.makedirs(tmp, exist_ok=True)

    floor_bed = a.floor_bed or os.path.join(a.outdir, "empty_floor.bed")
    if not a.floor_bed:
        if not have("bedtools"):
            sys.exit("ERROR: bedtools not on PATH (needed to generate the floor).")
        print("== generating empty floor ==")
        generate_floor(a.called, a.gained, a.blacklist, a.chrom_sizes,
                       floor_bed, a.floor_n, a.floor_width, a.floor_seed, a.outdir)
    elif not os.path.exists(floor_bed):
        sys.exit(f"ERROR: --floor-bed given but not found: {floor_bed}")

    print("== quantifying WT ATAC signal over the three region sets ==")
    called  = quantify(a.called,  a.wt_bw, a.threads, os.path.join(tmp, "called.tab"),  "called")
    floor   = quantify(floor_bed, a.wt_bw, a.threads, os.path.join(tmp, "floor.tab"),   "floor")
    cryptic = quantify(a.cryptic, a.wt_bw, a.threads, os.path.join(tmp, "cryptic.tab"), "cryptic")

    print("== placing cryptic loci ==")
    c, refs = place_and_bin(called=called, floor=floor, cryptic=cryptic,
                            thresh_pctile=a.thresh_pctile, floor_hi_pctile=a.floor_hi_pctile)

    # --- persist raw signal vectors + anchors so Fig 6.2-A can be re-rendered (ETD)
    #     without deepTools. No computation here; just saving what's in memory. ---
    called[["signal"]].to_csv(os.path.join(a.outdir, "called_signal.tsv"), sep="\t", index=False)
    floor[["signal"]].to_csv(os.path.join(a.outdir, "floor_signal.tsv"), sep="\t", index=False)
    cryptic[["signal"]].to_csv(os.path.join(a.outdir, "cryptic_signal.tsv"), sep="\t", index=False)
    pd.Series(refs).to_csv(os.path.join(a.outdir, "placement_anchors.tsv"), sep="\t", header=False)

    per_locus = os.path.join(a.outdir, "cryptic_placement_per_locus.tsv")
    c.to_csv(per_locus, sep="\t", index=False)
    tail = c[c["bin"] == "near_empty_floor"][["chr", "start", "end"]]
    tail_bed = os.path.join(a.outdir, "cryptic_near_empty_floor.bed")
    tail.to_csv(tail_bed, sep="\t", header=False, index=False)

    n = len(c)
    counts = c["bin"].value_counts().reindex(
        ["at_or_above_call_threshold", "graded_low", "near_empty_floor"], fill_value=0)
    summ = os.path.join(a.outdir, "cryptic_placement_summary.txt")
    with open(summ, "w") as fh:
        fh.write("Cryptic WT-accessibility placement\n==================================\n")
        fh.write(f"cryptic set: {a.cryptic}  (n={n})\n")
        fh.write(f"WT ATAC bigwig: {a.wt_bw}\ncalled anchor : {a.called}\n")
        fh.write(f"floor         : {floor_bed}\n\n")
        fh.write("Reference anchors (WT ATAC per-base mean signal):\n")
        fh.write(f"  effective calling threshold (p{refs['thresh_pctile']:g} of called) = {refs['effective_threshold']:.4g}\n")
        fh.write(f"  called-peak Q1 / median = {refs['called_q1']:.4g} / {refs['called_median']:.4g}\n")
        fh.write(f"  empty-floor median / upper (p{refs['floor_hi_pctile']:g}) = {refs['floor_median']:.4g} / {refs['floor_hi']:.4g}\n\n")
        fh.write("Bin counts (fraction of cryptic set):\n")
        for name, k in counts.items():
            fh.write(f"  {name:32s} {k:5d}  ({100.0*k/n:5.1f}%)\n")
    with open(summ) as fh:
        print("\n" + fh.read())

    print(f"DONE. Outputs in: {a.outdir}")
    print(f"  signal vectors : called_signal.tsv / floor_signal.tsv / cryptic_signal.tsv")
    print(f"  anchors        : placement_anchors.tsv   (-> 06_placement_plot.py)")
    print(f"  per-locus      : {per_locus}")
    print(f"  summary        : {summ}")


if __name__ == "__main__":
    main()
