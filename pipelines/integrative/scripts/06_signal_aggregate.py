#!/usr/bin/env python3
"""
06_signal_aggregate.py
ATAC signal across every perturbation, aggregated over the model-class-partitioned
universe loci -- the figure that shows each class's accessibility responding (or
not) to chronic BCL11A loss, acute BCL11A loss, and acute GATA1 loss.

Partitions the universe into one BED per model_class, then runs deeptools
computeMatrix (reference-point, center) over those BEDs against one averaged
bigwig per condition, and renders a heatmap + profile.

CONDITIONS  (config env; each var is a space-separated bigwig list -- one path
= a merged track, several = per-rep tracks that get bigwigAverage'd on the fly)
    BW_WT  BW_KO51  BW_KO56
    BW_MINIAID_UNTREATED  BW_MINIAID_TREATED
    BW_DTAG_6F8_0H  BW_DTAG_6F8_3H  BW_DTAG_7C4_0H  BW_DTAG_7C4_3H

If NO condition bigwig is set, this step logs and exits SUCCESS (0) so the full
run still reaches the freeze -- the aggregation figure is a fill-in, not a gate.

deeptools is resolved from DEEPTOOLS_BIN (dir) if set, else PATH.

OUTPUTS (into <run>/06_aggregate/)
    class_beds/<model_class>.bed
    matrix.gz, signal_heatmap.png, signal_profile.png   (when bigwigs present)
"""

import argparse
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import io_common as io
import etd_figs  # noqa: F401

CONDITIONS = [
    ("WT", "BW_WT"), ("KO51", "BW_KO51"), ("KO56", "BW_KO56"),
    ("miniAID_untreated", "BW_MINIAID_UNTREATED"), ("miniAID_treated", "BW_MINIAID_TREATED"),
    ("dTAG_6F8_0h", "BW_DTAG_6F8_0H"), ("dTAG_6F8_3h", "BW_DTAG_6F8_3H"),
    ("dTAG_7C4_0h", "BW_DTAG_7C4_0H"), ("dTAG_7C4_3h", "BW_DTAG_7C4_3H"),
]
UPSTREAM = 2000
DOWNSTREAM = 2000


def tool(name):
    d = os.environ.get("DEEPTOOLS_BIN", "").strip()
    if d and os.path.exists(os.path.join(d, name)):
        return os.path.join(d, name)
    from shutil import which
    return which(name) or name


def partition_classes(run_dir, out):
    """Write one BED per model_class from the membership matrix. Returns {class: path}."""
    mpath = os.path.join(run_dir, "02_membership", "membership_matrix.tsv")
    if not os.path.exists(mpath):
        sys.exit(f"ERROR: membership matrix not found: {mpath}")
    beds_dir = os.path.join(out, "class_beds")
    os.makedirs(beds_dir, exist_ok=True)
    from collections import defaultdict
    rows = defaultdict(list)
    with open(mpath) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        col = {c: i for i, c in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[col["model_class"]]].append(
                (f[col["chrom"]], f[col["start"]], f[col["end"]], f[col["master_id"]]))
    paths = {}
    for mc, recs in rows.items():
        p = os.path.join(beds_dir, f"{mc}.bed")
        with open(p, "w") as fh:
            for c, s, e, mid in sorted(recs, key=lambda r: (r[0], int(r[1]))):
                fh.write(f"{c}\t{s}\t{e}\t{mid}\n")
        paths[mc] = p
    return paths


def resolve_conditions(out):
    """Return ordered [(label, bigwig_path)]. Averages multi-bigwig conditions."""
    resolved = []
    tmp = os.path.join(out, "_avg_bw")
    for label, var in CONDITIONS:
        val = os.environ.get(var, "").strip()
        if not val:
            continue
        bws = [b for b in val.split() if b]
        missing = [b for b in bws if not os.path.exists(b)]
        if missing:
            print(f"  [WARN] {label}: missing bigwig(s) {missing} -- skipping condition")
            continue
        if len(bws) == 1:
            resolved.append((label, bws[0]))
        else:
            os.makedirs(tmp, exist_ok=True)
            avg = os.path.join(tmp, f"{label}.bw")
            if os.path.exists(avg) and os.path.getsize(avg) > 0:
                print(f"  reusing existing {label}.bw")
                resolved.append((label, avg))
                continue
            print(f"  averaging {len(bws)} reps -> {label}.bw")
            rc = subprocess.run([tool("bigwigAverage"), "-b", *bws, "-o", avg]).returncode
            if rc != 0:
                print(f"  [WARN] bigwigAverage failed for {label} -- skipping")
                continue
            resolved.append((label, avg))
    return resolved


def per_locus_signal(class_beds, conds, out):
    """Per-region raw ATAC signal across conditions via multiBigwigSummary BED-file,
    one tidy TSV per class in per_locus_signal/. This is the per-locus view the
    metaplot collapses to a mean -- it lets you see the DISTRIBUTION across a class
    (resident-and-static vs a responsive subset), which the class mean cannot.
    Restrict with PER_LOCUS_CLASSES="competition ..."; default is every class."""
    labels = [l for l, _ in conds]
    bigwigs = [b for _, b in conds]
    sig_dir = os.path.join(out, "per_locus_signal")
    os.makedirs(sig_dir, exist_ok=True)
    only = set(os.environ.get("PER_LOCUS_CLASSES", "").split())   # empty = all
    written = 0
    for mc in sorted(class_beds):
        if only and mc not in only:
            continue
        bed = class_beds[mc]
        if os.path.getsize(bed) == 0:
            continue
        raw = os.path.join(sig_dir, f"_{mc}.raw.tsv")
        npz = os.path.join(sig_dir, f"_{mc}.npz")
        cmd = [tool("multiBigwigSummary"), "BED-file", "--BED", bed,
               "-b", *bigwigs, "--labels", *labels,
               "--outRawCounts", raw, "-o", npz]
        if subprocess.run(cmd).returncode != 0:
            print(f"  [WARN] multiBigwigSummary failed for {mc} -- skipping")
            continue
        _tidy_counts(raw, bed, labels, os.path.join(sig_dir, f"{mc}_atac_signal.tsv"))
        for f in (raw, npz):
            if os.path.exists(f):
                os.remove(f)
        written += 1
    print(f"  per-locus signal: {written} class tables -> {sig_dir}/<class>_atac_signal.tsv")


def _tidy_counts(raw, bed, labels, tidy):
    """Clean multiBigwigSummary --outRawCounts: drop the quoted #header and attach
    master_id by coordinate join to the class BED (col 4)."""
    id_map = {}
    with open(bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4:
                id_map[(f[0], f[1], f[2])] = f[3]
    with open(raw) as fh, open(tidy, "w") as o:
        fh.readline()  # discard #'chr' 'start' 'end' 'label'... header
        o.write("master_id\tchrom\tstart\tend\t" + "\t".join(labels) + "\n")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            chrom = f[0]
            s, e = f[1].split(".")[0], f[2].split(".")[0]   # coords may come as floats
            mid = id_map.get((chrom, s, e)) or id_map.get((chrom, f[1], f[2])) or "."
            o.write(f"{mid}\t{chrom}\t{s}\t{e}\t" + "\t".join(f[3:]) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nfy", action="store_true")
    args = ap.parse_args()

    print("Integrative step 06: signal aggregation")
    print("-" * 70)

    class_beds = partition_classes(args.run_dir, args.out)
    print(f"  partitioned universe into {len(class_beds)} class BEDs")

    conds = resolve_conditions(args.out)
    if not conds:
        print("  no condition bigwigs configured (BW_* unset) -- skipping aggregation.")
        print("  (set BW_WT / BW_KO51 / ... in pipeline.config to enable)")
        print("\n06_signal_aggregate: done (skipped, no bigwigs)")
        return

    labels = [l for l, _ in conds]
    bigwigs = [b for _, b in conds]
    bed_labels = sorted(class_beds)
    beds = [class_beds[m] for m in bed_labels]

    matrix = os.path.join(args.out, "matrix.gz")
    if os.path.exists(matrix) and os.path.getsize(matrix) > 0:
        print(f"  reusing existing matrix.gz (delete it to force a fresh metaplot)")
    else:
        cm = [tool("computeMatrix"), "reference-point", "--referencePoint", "center",
              "-a", str(DOWNSTREAM), "-b", str(UPSTREAM), "-R", *beds, "-S", *bigwigs,
              "--samplesLabel", *labels, "--missingDataAsZero", "-o", matrix]
        print(f"  computeMatrix over {len(beds)} classes x {len(bigwigs)} conditions")
        if subprocess.run(cm).returncode != 0:
            sys.exit("ERROR: computeMatrix failed")

        heat = os.path.join(args.out, "signal_heatmap.png")
        prof = os.path.join(args.out, "signal_profile.png")
        subprocess.run([tool("plotHeatmap"), "-m", matrix, "-o", heat,
                        "--regionsLabel", *bed_labels])
        subprocess.run([tool("plotProfile"), "-m", matrix, "-o", prof,
                        "--regionsLabel", *bed_labels, "--perGroup"])
        print(f"  -> {matrix}")

    # per-locus raw signal (the distribution the metaplot collapses)
    per_locus_signal(class_beds, conds, args.out)

    etd_figs.render_fig_S7_4(args.run_dir, args.out)

    print("\n06_signal_aggregate: done")


if __name__ == "__main__":
    main()
