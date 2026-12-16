#!/usr/bin/env python3
"""
04_acute_chronic.py
The BCL11A axis on its own: how the chronic (KO) and acute (miniAID) responses
agree. This is the direct/compensated/secondary distinction that the chapter
leans on, separate from the full three-system model class.

Reads the membership matrix and cross-tabulates axis_chronic x axis_acute over
loci with any BCL11A response (either axis != 0), then buckets them:

    direct        same sign both timescales (opens chronic+acute, or closes both)
    acute_only    acute response, no chronic  -> compensated / transient by KO
    chronic_only  chronic response, no acute  -> indirect / secondary / delayed
    discordant    chronic and acute disagree in sign

Also reports the concordance rate: of loci with an acute BCL11A response, what
fraction still show it chronically (direct / (direct + acute_only)) -- how much
of the acute response persists rather than being compensated.

OUTPUTS (into <run>/04_concordance/)
    acute_chronic_contingency.tsv   3x3 counts (chronic in rows, acute in cols)
    acute_chronic_categories.tsv    bucket -> n
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import io_common as io  # noqa: F401  (kept for a uniform step interface)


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
            rows.append((int(f[col["axis_chronic"]]), int(f[col["axis_acute"]])))
    return rows


def bucket(chronic, acute):
    if chronic == 0 and acute == 0:
        return None  # not a BCL11A locus
    if chronic != 0 and acute != 0:
        return "direct" if chronic == acute else "discordant"
    if acute != 0:
        return "acute_only"
    return "chronic_only"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nfy", action="store_true")
    args = ap.parse_args()

    print("Integrative step 04: BCL11A acute vs chronic concordance")
    print("-" * 70)

    pairs = load_membership(args.run_dir)

    # 3x3 contingency: rows chronic in {-1,0,1}, cols acute in {-1,0,1}
    levels = [-1, 0, 1]
    cont = {(c, a): 0 for c in levels for a in levels}
    cats = {"direct": 0, "acute_only": 0, "chronic_only": 0, "discordant": 0}

    for chronic, acute in pairs:
        cont[(chronic, acute)] += 1
        b = bucket(chronic, acute)
        if b:
            cats[b] += 1

    cont_path = os.path.join(args.out, "acute_chronic_contingency.tsv")
    with open(cont_path, "w") as fh:
        fh.write("chronic\\acute\t" + "\t".join(f"acute_{a}" for a in levels) + "\n")
        for c in levels:
            fh.write(f"chronic_{c}\t" + "\t".join(str(cont[(c, a)]) for a in levels) + "\n")

    cat_path = os.path.join(args.out, "acute_chronic_categories.tsv")
    with open(cat_path, "w") as fh:
        fh.write("category\tn\n")
        for k in ("direct", "acute_only", "chronic_only", "discordant"):
            fh.write(f"{k}\t{cats[k]}\n")

    acute_total = cats["direct"] + cats["acute_only"]
    persist = (cats["direct"] / acute_total) if acute_total else 0.0

    print("  contingency (chronic rows x acute cols):")
    print("    " + f"{'':<12}" + "".join(f"{'acute='+str(a):>10}" for a in levels))
    for c in levels:
        print("    " + f"{'chronic='+str(c):<12}" + "".join(f"{cont[(c, a)]:>10}" for a in levels))
    print("\n  categories:")
    for k in ("direct", "acute_only", "chronic_only", "discordant"):
        print(f"    {k:<14} {cats[k]:>7}")
    print(f"\n  acute-response persistence (direct / acute-responding): {persist:.1%}")
    print(f"    ({cats['direct']} of {acute_total} acute BCL11A responses also register chronically)")
    print(f"\n  -> {cont_path}")
    print(f"  -> {cat_path}")
    print("\n04_acute_chronic: done")


if __name__ == "__main__":
    main()
