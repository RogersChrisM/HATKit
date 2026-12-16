#!/usr/bin/env python3
"""
02_membership_matrix.py
Overlay every system's membership + signed log2FC onto the master universe, then
collapse the three perturbation axes into a model class.

SIGNED OVERLAY -- the anti-scramble discipline
    Each locus's columns are computed together as we iterate the universe once,
    via a coordinate query (io_common.overlap_best_lfc) against each DE set.
    There is no positional column assignment across separately-ordered frames --
    that is the bug that scrambled every LFC in the July build. A locus that
    matches nothing in a set gets member=0, lfc=NA for that set.

THE THREE AXES  (KO chronic now symmetric: curated GAINED set + concordant LOST)
    axis_chronic  +1 opens (ko_gained) / -1 closes (ko_lost) chronic BCL11A loss  {-1,0,+1}
    axis_acute    +1 opens / -1 closes on acute BCL11A loss (miniAID)   {-1,0,+1}
    axis_gata1    +1 opens / -1 closes on acute GATA1 loss (dTAG)       {-1,0,+1}

MODEL CLASSES  (PROPOSED truth table -- confirm/adjust the biology)
    competition        BCL11A opens (chronic or acute) AND GATA1 closes
                       -> BCL11A restrains an element GATA1 activates
    cooperation        BCL11A closes (acute) AND GATA1 closes
                       -> both maintain the open state; lose either -> closes
    co_repression      BCL11A opens AND GATA1 opens
                       -> both restrain; lose either -> opens
    gata1_dependent    no BCL11A response, GATA1 responds
    bcl11a_direct      opens chronic AND acute, no GATA1 response
    bcl11a_acute_only  opens acute, not chronic (compensated over time)
    bcl11a_chronic_only opens chronic, not acute (indirect / secondary)
    bcl11a_closes_only BCL11A closes acutely, no GATA1 response
    other              everything else (incl. contradictory-direction loci)

    A `direction_conflict` flag marks loci whose chronic and acute BCL11A signs
    disagree, or that are called both up and down in one system -- surfaced
    regardless of class so they can be inspected, not silently bucketed.

OUTPUTS (into <run>/02_membership/)
    membership_matrix.tsv   one row per universe locus, all columns above
    class_counts.tsv        model_class -> n
    axis_counts.tsv         (chronic,acute,gata1) triple -> n
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import io_common as io

# (env_var, column_base)
SETS = [
    ("KO_GAINED_SET", "ko_gained"),
    ("KO_LOST",       "ko_lost"),
    ("MINIAID_UP",    "miniaid_up"),
    ("MINIAID_DOWN",  "miniaid_down"),
    ("DTAG_GAINED",   "dtag_gained"),
    ("DTAG_LOST",     "dtag_lost"),
]


def classify(chronic, acute, gata1):
    bcl11a_opens = (chronic == 1) or (acute == 1)
    bcl11a_closes = (chronic == -1) or (acute == -1)
    if bcl11a_opens and gata1 == -1:
        return "competition"
    if bcl11a_closes and gata1 == -1:
        return "cooperation"
    if bcl11a_opens and gata1 == 1:
        return "co_repression"
    if chronic == 0 and acute == 0 and gata1 != 0:
        return "gata1_dependent"
    if gata1 == 0:
        if chronic == 1 and acute == 1:
            return "bcl11a_direct"
        if acute == 1 and chronic == 0:
            return "bcl11a_acute_only"
        if chronic == 1 and acute == 0:
            return "bcl11a_chronic_only"
        if chronic == -1 or acute == -1:
            return "bcl11a_closes_only"
    return "other"


def load_universe(run_dir):
    path = os.path.join(run_dir, "01_universe", "master_universe.tsv")
    if not os.path.exists(path):
        sys.exit(f"ERROR: universe not found: {path} (run step 'universe' first)")
    loci = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        col = {c: i for i, c in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            loci.append({
                "master_id": f[col["master_id"]],
                "chrom": f[col["chrom"]],
                "start": int(f[col["start"]]),
                "end": int(f[col["end"]]),
                "provenance": f[col["provenance"]],
            })
    return loci


def fmt_lfc(v):
    return "NA" if v is None else f"{v:.4f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nfy", action="store_true")
    args = ap.parse_args()

    print("Integrative step 02: membership matrix + model class")
    print("-" * 70)

    loci = load_universe(args.run_dir)
    print(f"  universe loci: {len(loci)}")

    # build one stat-index per DE set
    indexes = {}
    for env_var, base in SETS:
        path = io.get_env(env_var, required=True)
        regions = io.parse_de_tsv(path, src=base, want_stats=True)
        indexes[base] = io.build_stat_index(regions)
        print(f"  {base:<13} {len(regions):>7} regions indexed")

    rows = []
    class_counts, axis_counts = {}, {}
    n_conflict = 0

    for locus in loci:
        c, s, e = locus["chrom"], locus["start"], locus["end"]
        mem = {}
        for _, base in SETS:
            member, lfc = io.overlap_best_lfc(c, s, e, indexes[base])
            mem[base] = (1 if member else 0, lfc)

        # ---- axes ----
        kg, kl = mem["ko_gained"][0], mem["ko_lost"][0]
        up_a, dn_a = mem["miniaid_up"][0], mem["miniaid_down"][0]
        up_g, dn_g = mem["dtag_gained"][0], mem["dtag_lost"][0]
        chronic = 1 if kg and not kl else (-1 if kl and not kg else 0)
        acute = 1 if up_a and not dn_a else (-1 if dn_a and not up_a else 0)
        gata1 = 1 if up_g and not dn_g else (-1 if dn_g and not up_g else 0)

        conflict = 0
        if (kg and kl) or (up_a and dn_a) or (up_g and dn_g):
            conflict = 1  # a system called the same locus both directions
        if (chronic == 1 and acute == -1) or (chronic == -1 and acute == 1):
            conflict = 1  # chronic and acute BCL11A signs disagree
        n_conflict += conflict

        model_class = classify(chronic, acute, gata1)
        class_counts[model_class] = class_counts.get(model_class, 0) + 1
        triple = f"({chronic},{acute},{gata1})"
        axis_counts[triple] = axis_counts.get(triple, 0) + 1

        rows.append([
            locus["master_id"], c, str(s), str(e), locus["provenance"],
            str(mem["ko_gained"][0]), fmt_lfc(mem["ko_gained"][1]),
            str(mem["ko_lost"][0]), fmt_lfc(mem["ko_lost"][1]),
            str(mem["miniaid_up"][0]), fmt_lfc(mem["miniaid_up"][1]),
            str(mem["miniaid_down"][0]), fmt_lfc(mem["miniaid_down"][1]),
            str(mem["dtag_gained"][0]), fmt_lfc(mem["dtag_gained"][1]),
            str(mem["dtag_lost"][0]), fmt_lfc(mem["dtag_lost"][1]),
            str(chronic), str(acute), str(gata1), str(conflict), model_class,
        ])

    header = ["master_id", "chrom", "start", "end", "provenance",
              "ko_gained", "ko_gained_lfc", "ko_lost", "ko_lost_lfc",
              "miniaid_up", "miniaid_up_lfc", "miniaid_down", "miniaid_down_lfc",
              "dtag_gained", "dtag_gained_lfc", "dtag_lost", "dtag_lost_lfc",
              "axis_chronic", "axis_acute", "axis_gata1",
              "direction_conflict", "model_class"]

    mpath = os.path.join(args.out, "membership_matrix.tsv")
    with open(mpath, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    with open(os.path.join(args.out, "class_counts.tsv"), "w") as fh:
        fh.write("model_class\tn\n")
        for k in sorted(class_counts, key=lambda k: -class_counts[k]):
            fh.write(f"{k}\t{class_counts[k]}\n")

    with open(os.path.join(args.out, "axis_counts.tsv"), "w") as fh:
        fh.write("chronic_acute_gata1\tn\n")
        for k in sorted(axis_counts, key=lambda k: -axis_counts[k]):
            fh.write(f"{k}\t{axis_counts[k]}\n")

    print("\n  model class distribution:")
    for k in sorted(class_counts, key=lambda k: -class_counts[k]):
        print(f"    {k:<22} {class_counts[k]:>7}")
    print(f"  direction_conflict loci: {n_conflict}")
    print(f"\n  -> {mpath}")
    print("\n02_membership_matrix: done")


if __name__ == "__main__":
    main()
