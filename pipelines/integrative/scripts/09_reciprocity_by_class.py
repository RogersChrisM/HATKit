#!/usr/bin/env python3
"""
09_reciprocity_by_class.py
Is the chronic reciprocity (KO-gained <-> dTAG-lost) a property of BCL11A/GATA1-
OCCUPIED chromatin, or a generic property of chronic KO gains?

Step 05 asks whether reciprocity EXISTS. This step asks WHERE it lives, and in
doing so builds the internal compensation control the whole-set test cannot.

THE LOGIC
    Chronic BCL11A loss cannot be separated from compensation on kinetics alone:
    miniAID is flat at the competition loci (below the noise floor), so the acute
    anchor is exhausted. But compensation -- cell-state drift, secondary TF
    programs -- is OCCUPANCY-AGNOSTIC. It has no reason to concentrate on the
    elements BCL11A actually binds. Direct restraint is occupancy-ANCHORED. So we
    partition the CHRONIC foreground by WT TF occupancy and re-run step 05's
    identical reciprocity null per partition:

        co_bound      BCL11A + GATA1 in WT   (competition-like; direct-restraint prediction)
        bcl11a_bound  BCL11A, no GATA1
        gata1_bound   GATA1, no BCL11A       (GATA1-dependence without BCL11A occupancy)
        unbound       neither: atac_only / nfya_only / unassigned   <-- COMPENSATION PROXY
        unassigned    KO-gained peaks OUTSIDE the WT accessible universe

    THE READ that separates direct-ish from compensation:
        fold >> 1 at co_bound  AND  ~1 (ns) at unbound
        => reciprocity is occupancy-anchored, NOT a generic chronic-gain / cell-
           state property. This does NOT resolve slow-direct vs compensation
           (kinetics can't, and no computation on the frozen data can). It excludes
           the OCCUPANCY-AGNOSTIC flavor of compensation -- the dominant one -- and
           moves the claim from "not separable from compensation" to "concentrated
           on occupied elements in a way generic compensation does not predict."

    Only the CHRONIC arm is partitioned. miniAID is acute and carries no
    compensation question, so it is not decomposed here; this is a KO-side test by
    construction.

TWO BACKGROUNDS per partition (they answer different questions):
    accessible  shuffle within the whole WT ATAC universe (== step 05's accessible
                pool, byte-identical). Cross-partition comparability -- the
                co_bound-vs-unbound HEADLINE.
    class_self  shuffle within the partition's OWN subclass space. Controls the
                subclass baseline: is it the KO-GAINED co-bound peaks SPECIFICALLY,
                or co-bound elements in general, that sit on dTAG-lost? Significant
                against BOTH backgrounds is the strongest statement.

DIRECTIONS (mirror step 05):
    forward  KO-gained  vs  dTAG-lost   (BCL11A-represses / GATA1-activates)  PRIMARY
    reverse  KO-lost    vs  dTAG-gained (mirror; dTAG-gained ~52, underpowered)

Reuses step 05's PoolSampler / run_test / parse_merged / anchored_intersect /
load_accessible_pool VERBATIM via importlib. Step 05 is not modified.

OUTPUTS (into <run>/09_reciprocity_class/)
    reciprocity_by_class.tsv
        direction  partition  background  n_fg  n_tg  observed
        null_mean  null_sd  fold  z  emp_p
"""

import argparse
import importlib.util
import os
import random
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import io_common as io
import etd_figs  # noqa: E402

SEED = int(os.environ.get("RECIP_SEED", "0"))

# Occupancy-partition priority for MECE assignment: richest occupancy wins, so a
# KO-gained peak sitting on a BCL11A+GATA1 element is called co_bound even if it
# also grazes a neighbouring single-factor element.
GROUP_PRIORITY = ["co_bound", "bcl11a_bound", "gata1_bound", "unbound"]


def load_step05():
    """Load 05_reciprocity_null.py as a module (its digit-leading name can't be
    imported normally). Single source of truth for the null machinery."""
    path = os.path.join(HERE, "05_reciprocity_null.py")
    if not os.path.exists(path):
        raise FileNotFoundError(f"step 05 not found next to this step: {path}")
    spec = importlib.util.spec_from_file_location("recip05", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def classify_subclass(basename):
    """Occupancy group from a WT subclass BED filename. NF-YA is ignored on
    purpose: the compensation-relevant axis is BCL11A/GATA1 occupancy, and NF-YA
    is quarantined, so nfya_only -> unbound, bcl11a_nfya -> bcl11a_bound,
    bcl11a_gata1_nfya -> co_bound. --nfy therefore does not change this partition."""
    n = basename.lower()
    has_b = "bcl11a" in n
    has_g = "gata1" in n
    if has_b and has_g:
        return "co_bound"
    if has_b:
        return "bcl11a_bound"
    if has_g:
        return "gata1_bound"
    return "unbound"


def load_subclass_groups(wt_dir):
    """{group -> merged [(chrom,start,end)]} occupancy union from the WT subclass BEDs."""
    raw = defaultdict(list)
    for f in sorted(os.listdir(wt_dir)):
        if not f.endswith(".bed"):
            continue
        grp = classify_subclass(f)
        for r in io.read_bed(os.path.join(wt_dir, f)):
            raw[grp].append(io.Region(r.chrom, r.start, r.end, src="p"))
    groups = {}
    for grp, regs in raw.items():
        merged = io.merge_with_provenance(regs)
        groups[grp] = [(m["chrom"], m["start"], m["end"]) for m in merged]
    return groups


def partition_foreground(fg, groups, mod):
    """MECE priority assignment of foreground regions to occupancy groups.
    Returns {partition -> [regions]} including 'unassigned' (outside all groups)."""
    remaining = list(fg)
    out = {}
    for grp in GROUP_PRIORITY:
        gu = groups.get(grp, [])
        if not gu or not remaining:
            out[grp] = []
            continue
        hit = set(mod.anchored_intersect(remaining, gu))
        out[grp] = [r for r in remaining if r in hit]
        remaining = [r for r in remaining if r not in hit]
    out["unassigned"] = remaining
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nfy", action="store_true")
    args = ap.parse_args()

    mod = load_step05()
    # Allow raising permutation resolution for the small partitions without
    # touching step 05's default (min emp_p = 1/(N+1)). Mutates the loaded
    # module's global in THIS process only.
    n_perm = int(os.environ.get("RECIP_BYCLASS_N_PERM", str(mod.N_PERM)))
    mod.N_PERM = n_perm

    print("Integrative step 09: reciprocity BY OCCUPANCY CLASS (internal compensation control)")
    print(f"  permutations: {n_perm}   seed: {SEED}")
    print("  chronic foreground only -- miniAID (acute) carries no compensation question")
    print("-" * 78)

    ko_gained = io.get_env("KO_GAINED_SET", required=True)
    ko_lost = io.get_env("KO_LOST", required=True)
    dtag_gained = io.get_env("DTAG_GAINED", required=True)
    dtag_lost = io.get_env("DTAG_LOST", required=True)
    wt_dir = io.get_env("WT_SUBCLASS_DIR", required=True)

    # WT occupancy partition + backgrounds
    groups = load_subclass_groups(wt_dir)
    print("  WT occupancy groups (union bp):")
    for grp in GROUP_PRIORITY:
        gu = groups.get(grp, [])
        bp = sum(e - s for _, s, e in gu)
        print(f"    {grp:<13} {len(gu):>7} regions  {bp:>12,} bp"
              + ("" if gu else "   (absent)"))

    acc_pool = mod.PoolSampler(mod.load_accessible_pool(wt_dir))
    print(f"  accessible pool: {len(acc_pool.flat)} intervals ({acc_pool.total:,} bp)")
    self_pools = {grp: mod.PoolSampler(groups[grp]) for grp in GROUP_PRIORITY if groups.get(grp)}

    directions = [
        ("forward", ko_gained, dtag_lost,   "KO-gained", "dTAG-lost"),
        ("reverse", ko_lost,   dtag_gained, "KO-lost",   "dTAG-gained"),
    ]

    out_path = os.path.join(args.out, "reciprocity_by_class.tsv")
    folds = {}  # (direction, partition, background) -> (fold, p) for the summary
    with open(out_path, "w") as fh:
        fh.write("direction\tpartition\tbackground\tn_fg\tn_tg\tobserved"
                 "\tnull_mean\tnull_sd\tfold\tz\temp_p\n")

        for dname, fpath, tpath, flab, tlab in directions:
            fg = mod.parse_merged(fpath)
            tg = mod.parse_merged(tpath)
            print(f"\n  {dname}: {flab} (n={len(fg)}) partitioned vs {tlab} (tg={len(tg)})")

            if not fg or not tg:
                print(f"    foreground or target empty -- direction skipped")
                for grp in GROUP_PRIORITY + ["unassigned"]:
                    fh.write(f"{dname}\t{grp}\tNA\t{len(fg)}\t{len(tg)}\tNA\tNA\tNA\tNA\tNA\tNA\n")
                continue

            parts = partition_foreground(fg, groups, mod)
            for grp in GROUP_PRIORITY + ["unassigned"]:
                pfg = parts.get(grp, [])
                # backgrounds available for this partition
                bgs = [("accessible", acc_pool)]
                if grp in self_pools:  # 'unassigned' has no self pool
                    bgs.append(("class_self", self_pools[grp]))

                if not pfg:
                    for bname, _ in bgs:
                        fh.write(f"{dname}\t{grp}\t{bname}\t0\t{len(tg)}\tNA\tNA\tNA\tNA\tNA\tNA\n")
                    print(f"    {grp:<13} empty")
                    continue

                for bname, pool in bgs:
                    rng = random.Random(SEED)
                    obs, mean, sd, fold, z, p = mod.run_test(pfg, tg, pool, rng)
                    fh.write(f"{dname}\t{grp}\t{bname}\t{len(pfg)}\t{len(tg)}"
                             f"\t{obs}\t{mean:.2f}\t{sd:.2f}\t{fold:.3f}\t{z:.2f}\t{p:.4g}\n")
                    folds[(dname, grp, bname)] = (fold, p, len(pfg))
                    print(f"    {grp:<13} {bname:<11} n={len(pfg):<5} obs={obs:<5} "
                          f"null={mean:.1f}+/-{sd:.1f}  fold={fold:.2f}  p={p:.4g}")

    # ---- headline: is forward reciprocity occupancy-anchored? -----------------
    print("\n" + "-" * 78)
    print("  HEADLINE (forward, accessible background) -- occupancy anchoring:")

    def _fmt(key):
        if key not in folds:
            return "n/a"
        fold, p, n = folds[key]
        return f"fold={fold:.2f}, p={p:.4g}, n={n}"

    co = folds.get(("forward", "co_bound", "accessible"))
    ub = folds.get(("forward", "unbound", "accessible"))
    print(f"    co_bound  (competition-like)  : {_fmt(('forward','co_bound','accessible'))}")
    print(f"    unbound   (compensation proxy): {_fmt(('forward','unbound','accessible'))}")
    co_self = folds.get(("forward", "co_bound", "class_self"))
    if co_self:
        print(f"    co_bound  (vs own subclass)   : {_fmt(('forward','co_bound','class_self'))}")

    if co and ub:
        co_f, co_p, _ = co
        ub_f, ub_p, _ = ub
        anchored = (co_f > ub_f) and (co_p <= 0.05) and (ub_p > 0.05)
        specific = bool(co_self and co_self[1] <= 0.05)
        if anchored and specific:
            print("    => reciprocity is occupancy-anchored AND KO-gained-specific within the")
            print("       co-bound class; the unbound (compensation-proxy) partition does not")
            print("       reciprocate. Consistent with occupancy-anchored restraint, and")
            print("       inconsistent with the occupancy-agnostic flavor of compensation.")
            print("       (Slow-direct vs residual compensation remains unresolved -- wet-lab.)")
        elif anchored:
            print("    => reciprocity is occupancy-anchored (co-bound enriched, unbound not),")
            print("       but not clearly KO-gained-specific vs the co-bound baseline. Argues")
            print("       against occupancy-agnostic compensation; weaker on within-class.")
        else:
            print("    => reciprocity is NOT cleanly occupancy-anchored on this run. The")
            print("       unbound partition is not a clean negative control here; do not lean")
            print("       on the occupancy-anchoring argument without inspecting the table.")
    else:
        print("    => co_bound or unbound partition empty; cannot form the headline contrast.")

    print(f"\n  -> {out_path}")
    etd_figs.render_fig_7_6(args.run_dir, args.out)
    print("\n09_reciprocity_by_class: done")


if __name__ == "__main__":
    main()
