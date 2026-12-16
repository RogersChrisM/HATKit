#!/usr/bin/env python3
"""
10_class_concordance.py
Are BCL11A/GATA1-OCCUPIED KO gains more two-clone reproducible than UNBOUND gains?

The second internal compensation control, orthogonal to step 09. KO51 and KO56
were derived independently. STOCHASTIC compensation -- clone-idiosyncratic
secondary remodeling -- would land on DIFFERENT elements in the two clones, so it
is clone-DISCORDANT. Direct restraint (and any deterministic response) is clone-
CONCORDANT. So we partition each clone's RAW gained set by WT occupancy (the same
partition step 09 uses) and ask, per partition, what fraction of one clone's peaks
is reproduced in the other:

    co_bound      BCL11A + GATA1 in WT   (competition-like)
    bcl11a_bound  BCL11A, no GATA1
    gata1_bound   GATA1, no BCL11A
    unbound       neither (atac_only / nfya_only / unassigned)   <-- COMPENSATION PROXY
    unassigned    peaks outside the WT accessible universe

    THE READ:  reproducibility(co_bound) >> reproducibility(unbound)
        => co-bound gains are clone-reproducible while unbound gains are not,
           i.e. the unbound bulk behaves like stochastic compensation and the
           co-bound class does not. Corroborates step 09 from an independent axis.

WHAT THIS EXCLUDES (state it plainly in the chapter):
    Only STOCHASTIC compensation. A DETERMINISTIC compensation loop that both
    clones reliably trigger would also be concordant, so high co_bound
    concordance is "consistent with direct/deterministic restraint," NOT proof of
    direct. Step 09 (occupancy-anchoring) + step 10 (clone-concordance) together
    corner compensation to "deterministic AND occupancy-coupled" -- the residual
    that needs wet-lab (intermediate-timepoint or rescue).

ROBUSTNESS TO CLONE ASYMMETRY:
    KO51 is the more sensitive clone (it anchors the curated sets). Anchored
    reproducibility (fraction of clone-A peaks reproduced in clone-B) is depressed
    globally when B is less sensitive -- but that global factor is CONSTANT across
    partitions, so the co_bound-vs-unbound CONTRAST cancels it. Reported both
    anchor directions; the contrast is the load-bearing quantity, not the absolute
    rate.

NOTE: this reads RAW PER-CLONE up/down sets (ko51/ko56 *_regulated.tsv), NOT the
curated two-clone-concordant KO_GAINED_SET (which is already all-concordant by
construction and would answer nothing here).

Reuses step 09's partition (load_subclass_groups / partition_foreground) and step
05's parse/overlap machinery VERBATIM via importlib. Neither is modified.

OUTPUTS (into <run>/10_class_concordance/)
    class_concordance.tsv
        arm  partition  n_ko51  n_ko56  ko51_in_ko56  ko56_in_ko51
        ko51_hit  ko51_miss  ko56_hit  ko56_miss
"""

import argparse
import importlib.util
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import io_common as io  # noqa: E402


def _load(name, filename):
    path = os.path.join(HERE, filename)
    if not os.path.exists(path):
        raise FileNotFoundError(f"required sibling step not found: {path}")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---- Fisher exact, one-sided right tail (dependency-free) --------------------
def _lnfac(n):
    return math.lgamma(n + 1)


def _lnp_table(a, b, c, d):
    n = a + b + c + d
    return (_lnfac(a + b) + _lnfac(c + d) + _lnfac(a + c) + _lnfac(b + d)
            - _lnfac(n) - _lnfac(a) - _lnfac(b) - _lnfac(c) - _lnfac(d))


def fisher_right(a, b, c, d):
    """P(count in cell a as large or larger | fixed margins). One-sided enrichment
    of reproducibility in the first row (co_bound) vs the second (unbound)."""
    r1, r2, c1 = a + b, c + d, a + c
    hi = min(r1, c1)
    total = 0.0
    for x in range(a, hi + 1):
        aa, bb, cc, dd = x, r1 - x, c1 - x, r2 - (c1 - x)
        if bb < 0 or cc < 0 or dd < 0:
            continue
        total += math.exp(_lnp_table(aa, bb, cc, dd))
    return min(1.0, total)


def repro(anchor, other, r05):
    """(hit, total) -- anchor regions overlapping any 'other' region."""
    if not anchor:
        return 0, 0
    hit = len(r05.anchored_intersect(anchor, other))
    return hit, len(anchor)


def rate(hit, total):
    return (hit / total) if total else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nfy", action="store_true")
    args = ap.parse_args()

    r05 = _load("recip05", "05_reciprocity_null.py")
    r09 = _load("recip09", "09_reciprocity_by_class.py")

    print("Integrative step 10: two-clone concordance BY OCCUPANCY CLASS")
    print("  excludes STOCHASTIC compensation (see header for what it does NOT exclude)")
    print("-" * 78)

    wt_dir = io.get_env("WT_SUBCLASS_DIR", required=True)
    ko51_up = io.get_env("KO51_ATAC_UP", required=True)
    ko56_up = io.get_env("KO56_ATAC_UP", required=True)
    ko51_down = os.environ.get("KO51_ATAC_DOWN", "").strip()
    ko56_down = os.environ.get("KO56_ATAC_DOWN", "").strip()

    groups = r09.load_subclass_groups(wt_dir)
    print("  WT occupancy groups (union bp):")
    for grp in r09.GROUP_PRIORITY:
        gu = groups.get(grp, [])
        bp = sum(e - s for _, s, e in gu)
        print(f"    {grp:<13} {len(gu):>7} regions  {bp:>12,} bp"
              + ("" if gu else "   (absent)"))

    arms = [("gained", ko51_up, ko56_up)]
    if ko51_down and ko56_down:
        arms.append(("lost", ko51_down, ko56_down))
    else:
        print("  lost arm skipped (KO51_ATAC_DOWN / KO56_ATAC_DOWN unset)")

    out_path = os.path.join(args.out, "class_concordance.tsv")
    summary = {}  # (arm, partition) -> dict of counts/rates
    with open(out_path, "w") as fh:
        fh.write("arm\tpartition\tn_ko51\tn_ko56\tko51_in_ko56\tko56_in_ko51"
                 "\tko51_hit\tko51_miss\tko56_hit\tko56_miss\n")

        for arm, a_path, b_path in arms:
            A = r05.parse_merged(a_path)   # KO51 (anchor / more sensitive)
            B = r05.parse_merged(b_path)   # KO56
            print(f"\n  {arm}: KO51 n={len(A)}   KO56 n={len(B)}")
            if not A or not B:
                print("    one clone empty -- arm skipped")
                for grp in r09.GROUP_PRIORITY + ["unassigned"]:
                    fh.write(f"{arm}\t{grp}\t{len(A)}\t{len(B)}\tNA\tNA\tNA\tNA\tNA\tNA\n")
                continue

            partsA = r09.partition_foreground(A, groups, r05)
            partsB = r09.partition_foreground(B, groups, r05)

            for grp in r09.GROUP_PRIORITY + ["unassigned"]:
                pA, pB = partsA.get(grp, []), partsB.get(grp, [])
                a_hit, a_tot = repro(pA, B, r05)   # KO51 peaks reproduced in KO56
                b_hit, b_tot = repro(pB, A, r05)   # KO56 peaks reproduced in KO51
                a_miss, b_miss = a_tot - a_hit, b_tot - b_hit
                fh.write(f"{arm}\t{grp}\t{a_tot}\t{b_tot}"
                         f"\t{rate(a_hit, a_tot):.3f}\t{rate(b_hit, b_tot):.3f}"
                         f"\t{a_hit}\t{a_miss}\t{b_hit}\t{b_miss}\n")
                summary[(arm, grp)] = dict(a_hit=a_hit, a_miss=a_miss, a_tot=a_tot,
                                           b_hit=b_hit, b_miss=b_miss, b_tot=b_tot)
                print(f"    {grp:<13} KO51->KO56 {rate(a_hit, a_tot):.3f} "
                      f"({a_hit}/{a_tot})   KO56->KO51 {rate(b_hit, b_tot):.3f} "
                      f"({b_hit}/{b_tot})")

    # ---- headline: co_bound vs unbound reproducibility (gained arm) -----------
    print("\n" + "-" * 78)
    print("  HEADLINE (gained arm) -- clone-reproducibility contrast:")
    co = summary.get(("gained", "co_bound"))
    ub = summary.get(("gained", "unbound"))
    if co and ub and co["a_tot"] and ub["a_tot"]:
        co_r = rate(co["a_hit"], co["a_tot"])
        ub_r = rate(ub["a_hit"], ub["a_tot"])
        # 2x2: rows co_bound/unbound, cols reproduced/not (KO51-anchored)
        p_a = fisher_right(co["a_hit"], co["a_miss"], ub["a_hit"], ub["a_miss"])
        p_b = fisher_right(co["b_hit"], co["b_miss"], ub["b_hit"], ub["b_miss"])
        print(f"    co_bound  reproducibility (KO51->KO56): {co_r:.3f} ({co['a_hit']}/{co['a_tot']})")
        print(f"    unbound   reproducibility (KO51->KO56): {ub_r:.3f} ({ub['a_hit']}/{ub['a_tot']})")
        print(f"    Fisher one-sided (co_bound > unbound): KO51-anchored p={p_a:.4g}   "
              f"KO56-anchored p={p_b:.4g}")
        if co_r > ub_r and max(p_a, p_b) <= 0.05:
            print("    => co-bound gains are more clone-reproducible than unbound gains in")
            print("       BOTH anchor directions. Unbound behaves like stochastic compensation;")
            print("       co_bound does not. Consistent with direct/deterministic restraint;")
            print("       excludes stochastic compensation at co-bound loci. (Deterministic +")
            print("       occupancy-coupled compensation is not excluded -- wet-lab residual.)")
        elif co_r > ub_r:
            print("    => co-bound trends more reproducible than unbound, but not significant in")
            print("       both anchor directions; report as a trend, do not lean on it alone.")
        else:
            print("    => co-bound is NOT more reproducible than unbound on this run; the")
            print("       stochastic-compensation exclusion does not hold. Inspect the table.")
    else:
        print("    co_bound or unbound partition empty in the gained arm; no contrast.")

    print(f"\n  -> {out_path}")
    print("\n10_class_concordance: done")


if __name__ == "__main__":
    main()
