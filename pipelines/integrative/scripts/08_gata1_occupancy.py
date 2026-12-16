#!/usr/bin/env python3
# Revised 2026-11-10: HATKit v1.0 — miniAID GATA1 table resolved under THESIS (was the pre-migration mount)
# Revised 2026-09-22 (no sign flip on count LFC; value_source recorded)
"""
08_gata1_occupancy.py
The occupancy pillar. Does GATA1 physically gain at the competition loci when
BCL11A leaves? -- the test that separates competition from compensatory
GATA1-dependent enhancers. Runs GATA1 ChIP over the class BEDs step 06 already
wrote and reads out two things:

  DECISIVE (acute, offset-free):
    competition GATA1  miniAID_treated / miniAID_untreated. Same clone, so this
    is a clean 2h occupancy fold-change. Compensation cannot redistribute GATA1
    genome-wide in 2h, so a gain here is fast redistribution -- competition-like,
    secondary contribution excluded on kinetic grounds. Flat => slow/none, not
    separable from compensation.

  CHRONIC (KO, offset-cancelled):
    KO GATA1 carries a per-clone IP-efficiency offset that scales EVERY class's
    KO/WT by the same factor, so it cancels in a ratio-of-folds rather than
    needing correction. Competition's KO/WT is read AGAINST a GATA1-independent
    control's KO/WT (bcl11a_chronic_only; and gata1_dependent). Per clone, never
    averaged. >1 => GATA1 gains at competition beyond the global offset.

No dTAG GATA1 (GATA1 is the degron target there): WT / KO51 / KO56 / miniAID only.

Pipeline step: config env is exported by the wrapper and deeptools is loaded by
the wrapper's load_deeptools before this step, exactly as for step 06. If the
BW_GATA1_* conditions are unset, this step SKIPS with success so freeze still
runs.

CONDITIONS (config env; space-separated lists rep-averaged on the fly):
    BW_GATA1_WT  BW_GATA1_KO51  BW_GATA1_KO56
    BW_GATA1_MINIAID_UNTREATED  BW_GATA1_MINIAID_TREATED
The acute miniAID GATA1 per-locus value (S7.5B) is the count-derived LFC =
log2((mean treat +1)/(mean noTreat +1)) from MINIAID_GATA1_HOMER_TABLE's normalized
tag columns. NO sign flip: the -t noTreat -b treat swap affects only getDiffExpression's
Log2 Ratio column, while these tag columns are sample-labelled, so treat/noTreat is
already oriented and matches S5.4B element for element. Joined to the class BEDs
by coordinate overlap. The table path is HARDCODED below (not an env var). This
replaces the bigwig treated/untreated ratio for the redistribution test only;
Panel-A / mean-signal outputs are unchanged.

OUTPUTS (into <run>/08_gata1_occupancy/)
    gata1_matrix.gz, gata1_signal_summary.tsv, gata1_signal_matrix.tsv
"""

import argparse
import os
import subprocess
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from signal_summary import load_matrix, center_slice  # reuse the validated parser
import etd_figs

CONDITIONS = [
    ("WT", "BW_GATA1_WT"),
    ("KO51", "BW_GATA1_KO51"),
    ("KO56", "BW_GATA1_KO56"),
    ("miniAID_untreated", "BW_GATA1_MINIAID_UNTREATED"),
    ("miniAID_treated", "BW_GATA1_MINIAID_TREATED"),
]
CONTROLS = ["bcl11a_chronic_only", "gata1_dependent"]

# miniAID GATA1 HOMER normalized-tag table -- HARDCODED source for the S7.5B
# count-derived LFC = log2((mean treat + 1)/(mean noTreat + 1)). NO sign flip: the
# -t/-b swap affects only HOMER's Log2 Ratio column; these tag columns are sample-
# labelled and already oriented. Fixed path under the thesis root (THESIS, from
# pipeline.config) -- not separately configurable.
MINIAID_GATA1_HOMER_TABLE = os.path.join(
    os.environ["THESIS"],
    "acute_perturbation/data_final/miniAID/GATA1/"
    "14_treat_vs_noTreat_homer_deseq2.user_peak.tsv"
)
UP = DOWN = 2000


def tool(name):
    d = os.environ.get("DEEPTOOLS_BIN", "").strip()
    if d and os.path.exists(os.path.join(d, name)):
        return os.path.join(d, name)
    from shutil import which
    return which(name) or name


def resolve(out):
    """Return ordered [(label, bigwig)]; None if GATA1 not configured (skip)."""
    values = {var: os.environ.get(var, "").strip() for _, var in CONDITIONS}
    if not any(values.values()):
        return None
    os.makedirs(os.path.join(out, "_avg_bw"), exist_ok=True)
    labels, paths = [], []
    for label, var in CONDITIONS:
        val = values[var]
        if not val:
            sys.exit(f"ERROR: {var} unset but other GATA1 conditions are set -- all "
                     f"5 (WT, KO51, KO56, miniAID untreated/treated) are required")
        bws = [b for b in val.split() if b]
        missing = [b for b in bws if not os.path.exists(b)]
        if missing:
            sys.exit(f"ERROR: {label}: missing bigwig(s) {missing}")
        if len(bws) == 1:
            labels.append(label); paths.append(bws[0])
        else:
            avg = os.path.join(out, "_avg_bw", f"gata1_{label}.bw")
            if os.path.exists(avg) and os.path.getsize(avg) > 0:
                print(f"  reusing existing gata1_{label}.bw")
                labels.append(label); paths.append(avg)
                continue
            print(f"  averaging {len(bws)} reps -> gata1_{label}.bw")
            if subprocess.run([tool("bigwigAverage"), "-b", *bws, "-o", avg]).returncode:
                sys.exit(f"ERROR: bigwigAverage failed for {label}")
            labels.append(label); paths.append(avg)
    return labels, paths


def build_matrix(run_dir, out, labels, paths):
    beds_dir = os.path.join(run_dir, "06_aggregate", "class_beds")
    if not os.path.isdir(beds_dir):
        sys.exit(f"ERROR: {beds_dir} not found -- run the aggregate step first")
    bed_labels = sorted(f[:-4] for f in os.listdir(beds_dir) if f.endswith(".bed"))
    beds = [os.path.join(beds_dir, f"{m}.bed") for m in bed_labels]
    matrix = os.path.join(out, "gata1_matrix.gz")
    cm = [tool("computeMatrix"), "reference-point", "--referencePoint", "center",
          "-a", str(DOWN), "-b", str(UP), "-R", *beds, "-S", *paths,
          "--samplesLabel", *labels, "--missingDataAsZero", "-o", matrix]
    print(f"  computeMatrix: {len(beds)} classes x {len(paths)} GATA1 tracks")
    if subprocess.run(cm).returncode:
        sys.exit("ERROR: computeMatrix failed")
    return matrix


def summarize(matrix, frac=0.34):
    samples, groups, sb, gb, values = load_matrix(matrix)
    rows = []
    for gi, g in enumerate(groups):
        r0, r1 = gb[gi], gb[gi + 1]
        for si, s in enumerate(samples):
            c0, c1 = sb[si], sb[si + 1]
            block = values[r0:r1, c0:c1]
            cs = center_slice(c1 - c0, frac)
            with np.errstate(invalid="ignore"):
                m = float(np.nanmean(block[:, cs])) if block.size else float("nan")
            rows.append((g, s, r1 - r0, m))
    long = pd.DataFrame(rows, columns=["model_class", "condition", "n_loci", "mean_gata1"])
    piv = long.pivot(index="model_class", columns="condition", values="mean_gata1")
    nloci = long.groupby("model_class")["n_loci"].first()
    return long, piv, nloci


def _tidy_counts(raw, bed, labels, tidy):
    """multiBigwigSummary --outRawCounts -> tidy TSV with master_id (BED col 4)."""
    id_map = {}
    with open(bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4:
                id_map[(f[0], f[1], f[2])] = f[3]
    with open(raw) as fh, open(tidy, "w") as o:
        fh.readline()  # drop quoted #header
        o.write("master_id\tchrom\tstart\tend\t" + "\t".join(labels) + "\n")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            chrom = f[0]
            s, e = f[1].split(".")[0], f[2].split(".")[0]
            mid = id_map.get((chrom, s, e)) or id_map.get((chrom, f[1], f[2])) or "."
            o.write(f"{mid}\t{chrom}\t{s}\t{e}\t" + "\t".join(f[3:]) + "\n")


def class_beds_map(run_dir):
    beds_dir = os.path.join(run_dir, "06_aggregate", "class_beds")
    if not os.path.isdir(beds_dir):
        sys.exit(f"ERROR: {beds_dir} not found -- run the aggregate step first")
    return {f[:-4]: os.path.join(beds_dir, f)
            for f in os.listdir(beds_dir) if f.endswith(".bed")}



def _homer_countlfc(homer_table):
    """miniAID GATA1 HOMER normalized-tag table -> {chrom: [(bed_start, bed_end,
    lfc)]}. count-LFC = log2((mean_treat+1)/(mean_noTreat+1)), NO sign flip: the -t/-b
    swap affects only HOMER's Log2 Ratio column, not these sample-labelled tag columns
    (matches S5.4B). HOMER Start is 1-based -> BED 0-based (start-1).
    Treated cols matched by 'treat_' prefix, untreated by 'noTreat_'."""
    import math
    peaks = {}
    with open(homer_table) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        low = [h.strip().lower() for h in header]

        def col(name):
            return low.index(name) if name in low else None
        ic, isx, iex = col("chr"), col("start"), col("end")
        tcols = [i for i, h in enumerate(header) if h.startswith("treat_")]
        ncols = [i for i, h in enumerate(header) if h.startswith("noTreat_")]
        if None in (ic, isx, iex) or not tcols or not ncols:
            sys.exit(f"ERROR: {homer_table}: need Chr/Start/End + treat_/noTreat_ columns")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            try:
                mt = sum(float(f[i]) for i in tcols) / len(tcols)
                mn = sum(float(f[i]) for i in ncols) / len(ncols)
                lfc = math.log2((mt + 1) / (mn + 1))   # sample-labelled cols: no flip
                chrom = f[ic]; bs = int(f[isx]) - 1; be = int(f[iex])   # 1-based -> BED
            except (ValueError, IndexError):
                continue
            peaks.setdefault(chrom, []).append((bs, be, lfc))
    return peaks


def _add_countlfc(tidy_path, peaks):
    """Append miniAID_countLFC to a per-locus table: the best-overlapping (max bp)
    GATA1 peak's count-LFC per locus; '.' where no GATA1 peak overlaps."""
    lines = open(tidy_path).read().splitlines()
    ci = {c: i for i, c in enumerate(lines[0].split("\t"))}
    out = [lines[0] + "\tminiAID_countLFC"]
    for ln in lines[1:]:
        f = ln.split("\t")
        try:
            chrom, s, e = f[ci["chrom"]], int(f[ci["start"]]), int(f[ci["end"]])
        except (ValueError, KeyError, IndexError):
            out.append(ln + "\t."); continue
        best, bov = None, 0
        for ps, pe, lfc in peaks.get(chrom, []):
            ov = min(e, pe) - max(s, ps)
            if ov > bov:
                bov, best = ov, lfc
        out.append(ln + "\t" + (f"{best:.6f}" if best is not None else "."))
    open(tidy_path, "w").write("\n".join(out) + "\n")


def per_locus_gata1(class_beds, conds, out, homer_peaks=None):
    """Per-region GATA1 signal across conditions (multiBigwigSummary BED-file), one
    TSV per class in per_locus_gata1/. Feeds the redistribution-dispersion test."""
    labels = [l for l, _ in conds]
    bigwigs = [b for _, b in conds]
    sig_dir = os.path.join(out, "per_locus_gata1")
    os.makedirs(sig_dir, exist_ok=True)
    written = {}
    for mc in sorted(class_beds):
        bed = class_beds[mc]
        if os.path.getsize(bed) == 0:
            continue
        raw = os.path.join(sig_dir, f"_{mc}.raw.tsv")
        npz = os.path.join(sig_dir, f"_{mc}.npz")
        cmd = [tool("multiBigwigSummary"), "BED-file", "--BED", bed, "-b", *bigwigs,
               "--labels", *labels, "--outRawCounts", raw, "-o", npz]
        if subprocess.run(cmd).returncode != 0:
            print(f"  [WARN] multiBigwigSummary failed for {mc} -- skipping")
            continue
        tidy = os.path.join(sig_dir, f"{mc}_gata1_signal.tsv")
        _tidy_counts(raw, bed, labels, tidy)
        if homer_peaks is not None:
            _add_countlfc(tidy, homer_peaks)
        for f in (raw, npz):
            if os.path.exists(f):
                os.remove(f)
        written[mc] = tidy
    print(f"  per-locus GATA1: {len(written)} class tables -> {sig_dir}/<class>_gata1_signal.tsv")
    return written


def _acute_source(path):
    """Which quantity feeds S7.5B: 'countLFC' (HOMER normalized tag columns -- the
    documented source) or 'bigwig_ratio' (fallback when the count column is absent)."""
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
    return "countLFC" if "miniAID_countLFC" in h else "bigwig_ratio"


def _acute_values(path):
    """Per-locus acute GATA1 LFC values (list). Prefer the count-derived
    miniAID_countLFC column (HOMER normalized tags, -t/-b corrected); fall back to
    log2(bigwig treated/untreated). Dispersion is invariant to a global per-condition
    offset, so this is a clean per-locus read even where the mean is not."""
    import math
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ci = {c: i for i, c in enumerate(h)}
        use_count = "miniAID_countLFC" in ci
        if not use_count and ("miniAID_treated" not in ci or "miniAID_untreated" not in ci):
            return []
        vals = []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            try:
                if use_count:                      # count-derived LFC (HOMER tags, corrected)
                    v = f[ci["miniAID_countLFC"]]
                    if v != ".":
                        vals.append(float(v))
                else:                              # fallback: bigwig treated/untreated ratio
                    t = float(f[ci["miniAID_treated"]]); u = float(f[ci["miniAID_untreated"]])
                    if t > 0 and u > 0:
                        vals.append(math.log2(t / u))
            except (ValueError, IndexError, KeyError):
                continue
    return vals


def _acute_dispersion(path):
    """(n, mean, sd, iqr) of the per-locus acute GATA1 LFC, or None if <3 loci."""
    vals = _acute_values(path)
    if len(vals) < 3:
        return None
    n = len(vals); mean = sum(vals) / n
    sd = (sum((x - mean) ** 2 for x in vals) / n) ** 0.5
    s = sorted(vals); iqr = s[(3 * n) // 4] - s[n // 4]
    return n, mean, sd, iqr


def _brown_forsythe(vt, vm, n_perm=20000, seed=0):
    """Brown-Forsythe test of equal dispersion (Levene centered on the median): the
    F-test on absolute deviations from each group's median. Uses scipy.stats.levene
    (center='median') for the exact F-based p; falls back to a permutation p on the
    SAME statistic (median abs-deviation difference, n_perm relabelings) if scipy is
    absent -- the two agree to ~1e-3. Two-sided. Returns (sd_ratio, bf_p, method): the
    SD ratio is the reported effect size, bf_p the test. (nan, nan, 'none') if numpy
    is missing or a group has < 3 loci."""
    try:
        import numpy as np
    except ImportError:
        return float("nan"), float("nan"), "none"
    vt = np.asarray(vt, float); vm = np.asarray(vm, float)
    if len(vt) < 3 or len(vm) < 3:
        return float("nan"), float("nan"), "none"
    sd = lambda x: x.std(ddof=0)
    ratio = sd(vt) / sd(vm) if sd(vm) else float("nan")
    try:
        from scipy.stats import levene
        _, p = levene(vt, vm, center="median")
        return ratio, float(p), "scipy"
    except Exception:
        zt = np.abs(vt - np.median(vt)); zm = np.abs(vm - np.median(vm)); nt = len(vt)
        obs = abs(zt.mean() - zm.mean())
        pooled = np.concatenate([zt, zm]); rng = np.random.default_rng(seed); ge = 0
        for _ in range(n_perm):
            p = rng.permutation(pooled)
            if abs(p[:nt].mean() - p[nt:].mean()) >= obs:
                ge += 1
        return ratio, (ge + 1) / (n_perm + 1), "perm"




def redistribution_summary(per_locus, out, target="competition", matched="gata1_dependent"):
    """Does GATA1 move at the antagonistic class more than at an occupancy-matched
    GATA1-bound class? Compares DISPERSION (SD/IQR of per-locus acute log2FC), not
    the mean -- the mean cannot separate 'static' from 'redistributes, nets to zero'.
    This is the direct test of the 'does not redistribute at these elements' claim."""
    outp = os.path.join(out, "gata1_redistribution.tsv")
    res = {}
    with open(outp, "w") as fh:
        fh.write("model_class\tn\tacute_log2fc_mean\tacute_log2fc_sd\tacute_log2fc_iqr\tvalue_source\n")
        for mc, path in sorted(per_locus.items()):
            d = _acute_dispersion(path)
            if d:
                fh.write(f"{mc}\t{d[0]}\t{d[1]:.4f}\t{d[2]:.4f}\t{d[3]:.4f}\t{_acute_source(path)}\n")
                res[mc] = d
    print("\n" + "=" * 70)
    print("REDISTRIBUTION TEST -- per-locus acute GATA1 dispersion at the antagonistic class")
    print("=" * 70)
    if target in res and matched in res:
        nt, _, sdt, iqrt = res[target]
        nm, _, sdm, iqrm = res[matched]
        src = _acute_source(per_locus[target])
        print(f"  per-locus acute GATA1 source: {src}")
        if src != "countLFC":
            print("  [WARN] these are BIGWIG RATIOS, not count-derived tag LFC -- S7.5B's "
                  "caption and Section 2.6 describe tag counts. Check MINIAID_GATA1_HOMER_TABLE.")
        ratio, pval, meth = _brown_forsythe(_acute_values(per_locus[target]),
                                             _acute_values(per_locus[matched]))
        mlbl = {"scipy": "scipy F-based", "perm": "permutation", "none": "n/a"}.get(meth, meth)
        print(f"  {target:<16} SD={sdt:.3f}  IQR={iqrt:.3f}  (n={nt})")
        print(f"  {matched:<16} SD={sdm:.3f}  IQR={iqrm:.3f}  (n={nm})  [occupancy-matched]")
        print(f"  dispersion ratio {target}/{matched} = {ratio:.2f}"
              f"   Brown-Forsythe p = {pval:.4f} ({mlbl}, two-sided)")
        print("  read: p NOT significant => dispersion does not differ; GATA1 movement at")
        print("        antagonistic elements is no greater than at matched elements;")
        print("        p significant (ratio>1) => antagonistic IS more dispersed -- revise the claim.")
        testp = os.path.join(out, "gata1_dispersion_test.tsv")
        with open(testp, "w") as fh:
            fh.write("target\tmatched\tn_target\tn_matched\tsd_target\tsd_matched\t"
                     "sd_ratio\tbrown_forsythe_p\tmethod\tvalue_source\n")
            fh.write(f"{target}\t{matched}\t{nt}\t{nm}\t{sdt:.4f}\t{sdm:.4f}\t"
                     f"{ratio:.4f}\t{pval:.4f}\t{meth}\t{src}\n")
        print(f"  -> {testp}")
    else:
        print(f"  [WARN] need both '{target}' and '{matched}' per-locus tables to compare")
    print(f"  -> {outp}")
    return outp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nfy", action="store_true")
    ap.add_argument("--target", default="competition")
    ap.add_argument("--center-frac", type=float, default=0.34)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    print("Integrative step 08: GATA1 occupancy (WT / KO / miniAID)")
    print("-" * 70)

    resolved = resolve(args.out)
    if resolved is None:
        print("  no GATA1 bigwigs configured (BW_GATA1_* unset) -- skipping.")
        print("  (set BW_GATA1_WT / BW_GATA1_KO51 / ... in pipeline.config to enable)")
        print("\n08_gata1_occupancy: done (skipped, no GATA1 bigwigs)")
        return
    labels, paths = resolved
    matrix = os.path.join(args.out, "gata1_matrix.gz")
    if os.path.exists(matrix) and os.path.getsize(matrix) > 0:
        print("  reusing existing gata1_matrix.gz (delete it to force a fresh matrix)")
    else:
        matrix = build_matrix(args.run_dir, args.out, labels, paths)
    long, piv, nloci = summarize(matrix, args.center_frac)

    long.to_csv(os.path.join(args.out, "gata1_signal_summary.tsv"), sep="\t", index=False)
    piv.to_csv(os.path.join(args.out, "gata1_signal_matrix.tsv"), sep="\t")

    order = [c for c in ["WT", "KO51", "KO56", "miniAID_untreated", "miniAID_treated"]
             if c in piv.columns]
    piv = piv.reindex(columns=order)
    pd.set_option("display.width", 200)
    pd.set_option("display.float_format", lambda v: f"{v:7.3f}")
    print("\nmean center-window GATA1 signal (model_class x condition):")
    print(piv.assign(n=nloci.reindex(piv.index)).to_string())

    tgt = args.target
    if tgt not in piv.index:
        print(f"\n  WARNING: '{tgt}' not among classes; contrasts skipped.")
        print(f"\n  -> {matrix}")
        return

    def fold(cls, num, den):
        try:
            return piv.loc[cls, num] / piv.loc[cls, den]
        except (KeyError, ZeroDivisionError):
            return float("nan")

    print("\n" + "=" * 70)
    print(f"DECISIVE -- acute GATA1 at '{tgt}' (miniAID treated/untreated, offset-free)")
    print("=" * 70)
    ac = fold(tgt, "miniAID_treated", "miniAID_untreated")
    print(f"  {tgt:<22} acute GATA1 fold = {ac:.3f}")
    for c in CONTROLS:
        if c in piv.index:
            print(f"    control {c:<20} acute = {fold(c,'miniAID_treated','miniAID_untreated'):.3f}")
    print("  read: >~1.2 => GATA1 arrives in 2h (fast redistribution, compensation "
          "excluded on kinetics); ~1.0 => slow/none, not separable from compensation.")

    print("\n" + "=" * 70)
    print(f"CHRONIC -- KO GATA1 at '{tgt}', offset-cancelled vs controls (per clone)")
    print("=" * 70)
    for clone in [c for c in ("KO51", "KO56") if c in piv.columns]:
        comp_fold = fold(tgt, clone, "WT")
        print(f"  {clone}: {tgt} KO/WT = {comp_fold:.3f}")
        for c in CONTROLS:
            if c in piv.index:
                cf = fold(c, clone, "WT")
                ratio = comp_fold / cf if cf else float("nan")
                verdict = ("gain > control" if ratio > 1.1
                           else "~control" if ratio > 0.9 else "< control")
                print(f"      vs {c:<20} ratio = {ratio:.3f}   ({verdict})")
    print("  read: ratio>1 => GATA1 gains at competition beyond the global IP offset.")

    # per-locus GATA1 + the redistribution (dispersion) test -- the direct test of
    # 'does not redistribute at these elements'
    class_beds = class_beds_map(args.run_dir)
    homer_tbl = MINIAID_GATA1_HOMER_TABLE          # hardcoded at top of file
    homer_peaks = None
    if os.path.exists(homer_tbl):
        homer_peaks = _homer_countlfc(homer_tbl)
        print(f"  miniAID GATA1 count-LFC from HOMER tags: {homer_tbl}")
    else:
        print(f"  [WARN] HOMER table not found: {homer_tbl} -- using bigwig ratio")
    per_locus = per_locus_gata1(class_beds, list(zip(labels, paths)), args.out, homer_peaks)
    redistribution_summary(per_locus, args.out)
    etd_figs.render_fig_S7_5(args.run_dir, args.out)

    print(f"\n  -> {os.path.join(args.out, 'gata1_signal_summary.tsv')}")
    print(f"  -> {matrix}")
    print("\n08_gata1_occupancy: done")


if __name__ == "__main__":
    main()
