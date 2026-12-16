#!/usr/bin/env python3
"""
03_wt_context.py
Lay the WT regulatory landscape onto the master universe: which BCL11A x GATA1
subclass each locus sits in, and how the model classes distribute across those
subclasses.

SUBCLASS SOURCE -- consumed directly (WT pipeline pre-collapses it)
    The WT pipeline now emits the collapsed NF-YA-free 4-class set at the top
    level of WT_SUBCLASS_DIR. NF-YA is dropped from the thesis, so this step reads
    those four BEDs (bcl11a_gata1, bcl11a_only, gata1_only, atac_only) as-is; any
    nfya/ subdir is ignored. No in-run collapse, no WT_SUBCLASS_BG_DIR.

ASSIGNMENT
    A universe locus is assigned the subclass it overlaps by the MOST bp
    (universe intervals are merged and can span >1 WT peak). Loci overlapping no
    WT accessible peak get subclass 'none' -- an informative category, since a
    large share of perturbation-gained sites fall outside WT-accessible chromatin.
    multi_subclass flags loci that touch more than one subclass.

OPTIONAL (warn-if-unset; not required to run)
    WT_CHROMHMM   overlay a coarse ChromHMM state per locus
    (marks overlay deferred until we wire WT_MARKS_DIR)

OUTPUTS (into <run>/03_wt_context/)
    universe_wt_context.tsv    master_id, subclass, multi_subclass, [chromhmm]
    subclass_by_class.tsv      model_class x subclass counts
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import io_common as io
import etd_figs

FOUR_CLASS = ["bcl11a_gata1", "bcl11a_only", "gata1_only", "atac_only"]


def load_membership(run_dir):
    path = os.path.join(run_dir, "02_membership", "membership_matrix.tsv")
    if not os.path.exists(path):
        sys.exit(f"ERROR: membership matrix not found: {path} (run 'membership' first)")
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        col = {c: i for i, c in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows.append({"master_id": f[col["master_id"]], "chrom": f[col["chrom"]],
                         "start": int(f[col["start"]]), "end": int(f[col["end"]]),
                         "model_class": f[col["model_class"]]})
    return rows


def build_subclass_index(subclass_dir, classes):
    """chrom -> list of (start, end, subclass_name), from a dir of <class>.bed."""
    from collections import defaultdict
    idx = defaultdict(list)
    for name in classes:
        p = os.path.join(subclass_dir, f"{name}.bed")
        if not os.path.exists(p):
            sys.exit(f"ERROR: subclass BED missing: {p}")
        for r in io.read_bed(p):
            idx[r.chrom].append((r.start, r.end, name))
    for c in idx:
        idx[c].sort()
    return idx


def assign_subclass(chrom, start, end, idx):
    """Return (subclass, multi_flag). Argmax overlap bp; 'none' if no overlap."""
    bp = {}
    for bs, be, name in idx.get(chrom, ()):
        if bs > end:
            break
        ov = min(end, be) - max(start, bs)
        if ov > 0:
            bp[name] = bp.get(name, 0) + ov
    if not bp:
        return "none", 0
    best = max(bp, key=bp.get)
    return best, (1 if len(bp) > 1 else 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nfy", action="store_true")
    args = ap.parse_args()

    print("Integrative step 03: WT context")
    print("-" * 70)

    wt_dir = io.get_env("WT_SUBCLASS_DIR", required=True)

    # ---- read the 4-class WT subclasses directly ----
    # The WT pipeline now emits the collapsed NF-YA-free 4-class set at the top
    # level of WT_SUBCLASS_DIR (NF-YA is dropped from the thesis; any nfya/ subdir
    # is ignored). No in-run collapse -- consume the frozen 4-class BEDs as-is.
    print(f"  reading 4-class WT subclasses from {wt_dir}")
    idx4 = build_subclass_index(wt_dir, FOUR_CLASS)

    # ---- optional ChromHMM ----
    chromhmm_path = os.environ.get("WT_CHROMHMM", "").strip()
    idx_hmm = None
    if chromhmm_path and os.path.exists(chromhmm_path):
        from collections import defaultdict
        idx_hmm = defaultdict(list)
        for r in io.read_bed(chromhmm_path):
            idx_hmm[r.chrom].append((r.start, r.end, "state"))  # placeholder label
        for c in idx_hmm:
            idx_hmm[c].sort()
        print(f"  ChromHMM overlay: {chromhmm_path}")
    else:
        print("  ChromHMM overlay: (unset/absent -- skipped)")

    loci = load_membership(args.run_dir)
    print(f"  universe loci: {len(loci)}")

    # ---- assign + cross-tab ----
    from collections import defaultdict
    ctab = defaultdict(lambda: defaultdict(int))   # model_class -> subclass -> n
    out_rows = []
    header = ["master_id", "subclass", "multi_subclass"]

    for locus in loci:
        sub, multi = assign_subclass(locus["chrom"], locus["start"], locus["end"], idx4)
        ctab[locus["model_class"]][sub] += 1
        row = [locus["master_id"], sub, str(multi)]
        out_rows.append(row)

    ctx_path = os.path.join(args.out, "universe_wt_context.tsv")
    with open(ctx_path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in out_rows:
            fh.write("\t".join(r) + "\n")

    # ---- subclass_by_class cross-tab ----
    all_subs = ["bcl11a_gata1", "bcl11a_only", "gata1_only", "atac_only", "none"]
    xt_path = os.path.join(args.out, "subclass_by_class.tsv")
    with open(xt_path, "w") as fh:
        fh.write("model_class\t" + "\t".join(all_subs) + "\ttotal\n")
        for mc in sorted(ctab, key=lambda k: -sum(ctab[k].values())):
            counts = [ctab[mc].get(s, 0) for s in all_subs]
            fh.write(f"{mc}\t" + "\t".join(map(str, counts)) + f"\t{sum(counts)}\n")

    print("\n  subclass composition by model class:")
    print("    " + f"{'model_class':<22}" + "".join(f"{s:>13}" for s in all_subs))
    for mc in sorted(ctab, key=lambda k: -sum(ctab[k].values())):
        counts = [ctab[mc].get(s, 0) for s in all_subs]
        print("    " + f"{mc:<22}" + "".join(f"{c:>13}" for c in counts))

    print(f"\n  -> {ctx_path}")
    print(f"  -> {xt_path}")
    etd_figs.render_fig_S7_3(args.run_dir, args.out)
    print("\n03_wt_context: done")


if __name__ == "__main__":
    main()
