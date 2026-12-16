#!/usr/bin/env python3
"""
05b_atac_matrix.py  —  ATAC signal (3 conditions) over 4 region sets.

One computeMatrix (reference-point, peak center, +/-2kb) of THREE ATAC bigWigs
over FOUR region sets, reduced to fold-over-flank per (track, set). Feeds:
  6.3 dose-response  : WT < untreated < treated fold-over-flank over the 89
                       (frozen anchors 1.63 / 3.40 / 7.93 -- this step must
                        reproduce them; a mismatch means the fold window differs)
  6.6 normalization  : the WT-ATAC column across all four sets, to pair with the
                       CUT&RUN metaplot (CUT&RUN per unit WT accessibility)

Region sets (order fixed):  cryptic | canonical | background | empty_floor
Tracks (order fixed):       WT (parental) | untreated | treated

GUARDRAILS (both from the frozen-analysis notes):
  * the WT column MUST be the parental wt_atac bigWig, not the untreated clone,
    or the dose-response bottom rung collapses. Pass --wt-bw = WT_ATAC_BW.
  * fold-over-flank ONLY; never compare absolute signal across tracks -- the
    three bigWigs are on different scales.

Reuses step 05's fig5B_bg_random.bed (shared background) and generates the
WT-closed empty floor (bedtools shuffle, excluding accessible + blacklist) if it
is not already present, so both figures cite the same two control sets.
"""
import argparse
import gzip
import json
import os
import subprocess
import sys

import numpy as np


def run(cmd, shell=False):
    subprocess.run(cmd, shell=shell, check=True,
                   executable="/bin/bash" if shell else None)


def sh(cmd):
    return subprocess.run(cmd, shell=True, executable="/bin/bash",
                          capture_output=True, text=True, check=True).stdout


def make_empty_floor(template_bed, chrom_sizes, excl_beds, out_bed, seed=0):
    """WT-closed floor: shuffle a template into chromatin outside the accessible
    consensus + blacklist. Preserves widths (bedtools shuffle keeps interval len)."""
    excl = out_bed + ".excl.tmp"
    with open(excl, "w") as fh:
        for b in excl_beds:
            subprocess.run(["cut", "-f1-3", b], stdout=fh, check=True)
    s = sh(f"bedtools shuffle -i {template_bed} -g {chrom_sizes} "
           f"-excl {excl} -noOverlapping -seed {seed} | sort -k1,1 -k2,2n")
    with open(out_bed, "w") as fh:
        fh.write(s)
    os.remove(excl)


def compute_matrix(bws, beds, out_gz, window, deeptools_module, threads="max/2"):
    pref = ""
    if deeptools_module:
        pref = (f"if command -v module >/dev/null 2>&1; then module load {deeptools_module} "
                f"2>/dev/null || true; fi; ")
    run(pref +
        f"computeMatrix reference-point --referencePoint center "
        f"-S {' '.join(bws)} -R {' '.join(beds)} "
        f"-b {window} -a {window} -o {out_gz} -p {threads}", shell=True)


def parse_matrix(gz):
    with gzip.open(gz, "rt") as f:
        header = json.loads(f.readline().strip()[1:])
        rows = [[float(v) if v != "nan" else np.nan
                 for v in ln.rstrip("\n").split("\t")[6:]]
                for ln in f]
    mat = np.array(rows, float)
    samples = header["sample_labels"]
    gb = header["group_boundaries"]
    gl = header.get("group_labels", [f"group{i}" for i in range(len(gb) - 1)])
    n_bins = mat.shape[1] // len(samples)
    return mat, samples, gb, gl, n_bins


def fold_over_flank(profile, x, center_kb, flank_kb):
    c = np.nanmean(profile[np.abs(x) <= center_kb])
    f = np.nanmean(profile[np.abs(x) >= flank_kb])
    return c, f, (c / f if f and not np.isnan(f) else np.nan)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cryptic",   default=os.environ.get("CRYPTIC_BED"))
    ap.add_argument("--canonical", default=os.environ.get("WT_CUTRUN_CONSENSUS"))
    ap.add_argument("--bg-random", required=True, help="step 05's fig5B_bg_random.bed")
    ap.add_argument("--empty-floor", default=None, help="WT-closed floor bed (made if absent)")
    ap.add_argument("--wt-bw",        default=os.environ.get("WT_ATAC_BW"),
                    help="PARENTAL WT ATAC bigWig (NOT the untreated clone)")
    ap.add_argument("--untreated-bw", default=os.environ.get("UNTREATED_ATAC_BW"))
    ap.add_argument("--treated-bw",   default=os.environ.get("TREATED_ATAC_BW"))
    ap.add_argument("--accessible",   default=os.environ.get("UNTREATED_ATAC_CONSENSUS"),
                    help="accessible set to EXCLUDE when building the closed floor")
    ap.add_argument("--chrom-sizes",  default=os.environ.get("HG19_CHROM_SIZES"))
    ap.add_argument("--blacklist",    default=os.environ.get("HG19_BLACKLIST"))
    ap.add_argument("--window", type=int, default=2000)
    ap.add_argument("--center-kb", type=float, default=0.15,
                    help="center half-window (kb); 0.15 reproduces the frozen "
                         "1.63/3.40/7.93 cryptic anchors")
    ap.add_argument("--flank-kb",  type=float, default=1.5,  help="flank starts at |x|>= this (kb)")
    ap.add_argument("--deeptools-module", default=os.environ.get("DEEPTOOLS_MODULE", "deeptools/3.5.6"))
    ap.add_argument("--outdir", default=os.path.join(os.environ.get("FIG", "."), "fig6_atac_matrix"))
    # frozen anchors for the self-check (cryptic set)
    ap.add_argument("--anchor-wt", type=float, default=1.63)
    ap.add_argument("--anchor-untreated", type=float, default=3.40)
    ap.add_argument("--anchor-treated", type=float, default=7.93)
    ap.add_argument("--anchor-tol", type=float, default=0.15, help="relative tolerance")
    a = ap.parse_args()
    for name, v in [("--cryptic", a.cryptic), ("--canonical", a.canonical),
                    ("--wt-bw", a.wt_bw), ("--untreated-bw", a.untreated_bw),
                    ("--treated-bw", a.treated_bw), ("--chrom-sizes", a.chrom_sizes),
                    ("--blacklist", a.blacklist), ("--accessible", a.accessible)]:
        if not v:
            ap.error(f"missing {name}")
    os.makedirs(a.outdir, exist_ok=True)

    # empty floor: reuse if given/present, else build (width template = bg_random)
    floor = a.empty_floor or os.path.join(a.outdir, "wt_closed_empty_floor.bed")
    if not os.path.isfile(floor):
        print(f"[atac] building WT-closed empty floor -> {floor}")
        make_empty_floor(a.bg_random, a.chrom_sizes, [a.accessible, a.blacklist], floor)
    print(f"[atac] empty floor: {sum(1 for _ in open(floor))} regions")

    beds = [a.cryptic, a.canonical, a.bg_random, floor]
    set_labels = ["cryptic", "canonical", "background", "empty_floor"]
    bws = [a.wt_bw, a.untreated_bw, a.treated_bw]
    trk_labels = ["WT", "untreated", "treated"]

    mat_gz = os.path.join(a.outdir, "atac_matrix.gz")
    print(f"[atac] computeMatrix: {len(bws)} tracks x {len(beds)} sets, +/-{a.window}bp")
    compute_matrix(bws, beds, mat_gz, a.window, a.deeptools_module)

    mat, samples, gb, gl, n_bins = parse_matrix(mat_gz)
    x = np.linspace(-a.window / 1000.0, a.window / 1000.0, n_bins)
    if len(gb) - 1 != len(beds):
        print(f"[atac] WARN: matrix has {len(gb)-1} groups, expected {len(beds)}")

    # fold-over-flank per (set, track); also dump per-(set,track) profiles
    fold_rows = []
    prof = {"position_kb": x}
    for gi in range(len(gb) - 1):
        r0, r1 = gb[gi], gb[gi + 1]
        sname = set_labels[gi] if gi < len(set_labels) else gl[gi]
        for si in range(len(samples)):
            sub = mat[r0:r1, si * n_bins:(si + 1) * n_bins]
            profile = np.nanmean(sub, axis=0)
            tname = trk_labels[si] if si < len(trk_labels) else samples[si]
            c, f, fold = fold_over_flank(profile, x, a.center_kb, a.flank_kb)
            fold_rows.append((sname, tname, r1 - r0, c, f, fold))
            prof[f"{sname}__{tname}"] = profile

    # write fold table
    fold_tsv = os.path.join(a.outdir, "atac_fold_over_flank.tsv")
    with open(fold_tsv, "w") as fh:
        fh.write("region_set\ttrack\tn\tcenter\tflank\tfold_over_flank\n")
        for sname, tname, n, c, f, fold in fold_rows:
            fh.write(f"{sname}\t{tname}\t{n}\t{c:.4f}\t{f:.4f}\t{fold:.4f}\n")
    # write profiles for re-deriving fold under any window without re-running
    prof_tsv = os.path.join(a.outdir, "atac_profiles.tsv")
    with open(prof_tsv, "w") as fh:
        keys = list(prof)
        fh.write("\t".join(keys) + "\n")
        for i in range(len(x)):
            fh.write("\t".join(f"{prof[k][i]:.5f}" for k in keys) + "\n")
    print(f"[atac] wrote {fold_tsv} and {prof_tsv}")

    # --- self-check vs frozen anchors (cryptic dose-response) ---------------
    cry = {t: fold for s, t, n, c, f, fold in fold_rows if s == "cryptic"}
    print(f"[atac] cryptic dose-response fold-over-flank "
          f"(center<={a.center_kb}kb / flank>={a.flank_kb}kb):")
    checks = [("WT", a.anchor_wt), ("untreated", a.anchor_untreated), ("treated", a.anchor_treated)]
    ok = True
    for t, anchor in checks:
        got = cry.get(t, float("nan"))
        rel = abs(got - anchor) / anchor if anchor else float("inf")
        flag = "OK" if rel <= a.anchor_tol else "MISMATCH"
        if flag != "OK":
            ok = False
        print(f"       {t:10} {got:6.2f}  (anchor {anchor:.2f})  [{flag}]")
    if not ok:
        print("[atac] NOTE: cryptic folds differ from anchors -> the fold window "
              "(--center-kb/--flank-kb) likely differs from the frozen analysis. "
              "Adjust those from atac_profiles.tsv (no computeMatrix re-run needed) "
              "until WT/untreated/treated land on 1.63/3.40/7.93, then trust the "
              "canonical/background/floor columns.")
    else:
        print("[atac] anchors reproduced -> fold window correct; wider matrix trustworthy.")


if __name__ == "__main__":
    main()
