#!/usr/bin/env python3
"""
05_reciprocity_null.py
Does BCL11A-antagonised chromatin coincide with GATA1-dependent chromatin more
than chance? Two symmetric tests, each against two backgrounds.

    FORWARD  competition prediction   (BCL11A represses an element GATA1 activates)
        target = GATA1-closes (dtag_lost)
    REVERSE  mirror prediction        (BCL11A activates an element GATA1 represses)
        target = GATA1-opens (dtag_gained)

    Each direction runs THREE foregrounds. miniAID and dTAG are both acute (2-3h)
    degron systems, so miniAID-vs-dTAG is the methodologically matched test and
    carries the weight; KO is chronic (compensation, secondary remodeling) and
    enters only as a supporting layer:
        miniaid_only  PRIMARY -- miniAID alone (forward: miniaid_up, reverse: miniaid_down)
        union         miniAID U KO           (permissive)
        intersect     miniAID (anchored) n KO (stringent; both timescales agree)
    (reverse miniAID = miniaid_down may be empty at 2h; those foregrounds are
     reported as skipped, not errors.)

TEST
    statistic  = # foreground regions overlapping the target (coordinate overlap)
    null       = foreground shuffled LENGTH-MATCHED within a pool, N times
    p          = (#null >= observed + 1) / (N + 1)   one-sided (enrichment)

DUAL BACKGROUND (the load-bearing choice)
    accessible : pool = union of the WT subclass BEDs (the WT ATAC universe).
                 Publishable background -- both sets live in accessible chromatin,
                 so this is the honest null.
    genome     : pool = genome (CHROM_SIZES) minus BLACKLIST. QC comparator;
                 against genome-random any two accessible sets look enriched.

OUTPUTS (into <run>/05_reciprocity/)
    reciprocity_null.tsv   direction x background x
                           {n_fg,n_tg,observed,null_mean,null_sd,fold,z,emp_p}
"""

import argparse
import bisect
import os
import random
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import io_common as io

N_PERM = int(os.environ.get("RECIP_N_PERM", "1000"))
SEED = int(os.environ.get("RECIP_SEED", "0"))

FOUR_CLASS = ["bcl11a_gata1", "bcl11a_only", "gata1_only", "atac_only"]


def parse_merged(path):
    """Parse one DE set -> coordinate-merged region tuples. [] if empty/absent."""
    if not path or not os.path.exists(path):
        return []
    merged = io.merge_with_provenance(io.parse_de_tsv(path, src="s"))
    return [(m["chrom"], m["start"], m["end"]) for m in merged]


def merge_tuples(regs):
    merged = io.merge_with_provenance([io.Region(c, s, e, src="s") for c, s, e in regs])
    return [(m["chrom"], m["start"], m["end"]) for m in merged]


def anchored_intersect(anchor, other):
    """anchor regions overlapping any 'other' region (coordinate intersection, anchor kept)."""
    idx = defaultdict(list)
    for c, s, e in other:
        idx[c].append((s, e))
    for c in idx:
        idx[c].sort()
    return [(c, s, e) for c, s, e in anchor if overlaps(c, s, e, idx)]


def load_accessible_pool(wt_dir):
    """Union of the WT subclass BEDs (their union == the WT ATAC universe)."""
    regs = []
    for f in os.listdir(wt_dir):
        if f.endswith(".bed"):
            regs.extend(io.read_bed(os.path.join(wt_dir, f)))
    merged = io.merge_with_provenance([io.Region(r.chrom, r.start, r.end, src="p") for r in regs])
    return [(m["chrom"], m["start"], m["end"]) for m in merged]


def load_chrom_sizes(path):
    sizes = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            c, s = line.split()[:2]
            sizes[c] = int(s)
    return sizes


class PoolSampler:
    """Length-matched uniform placement of a region within a set of pool intervals."""
    def __init__(self, intervals):
        self.by_chrom = defaultdict(list)
        for c, s, e in intervals:
            if e > s:
                self.by_chrom[c].append((s, e))
        for c in self.by_chrom:
            self.by_chrom[c].sort()
        # flat weighted list of intervals for length-proportional sampling
        self.flat = [(c, s, e) for c, ivs in self.by_chrom.items() for (s, e) in ivs]
        self.cum, tot = [], 0
        for (_, s, e) in self.flat:
            tot += (e - s)
            self.cum.append(tot)
        self.total = tot

    def index_for(self, chrom):
        return self.by_chrom.get(chrom, [])

    def place(self, length, rng):
        """Return (chrom,start,end) for a random length-preserving placement."""
        for _ in range(20):
            x = rng.random() * self.total
            i = bisect.bisect_right(self.cum, x)
            c, s, e = self.flat[i]
            if (e - s) >= length:
                start = rng.randint(s, e - length)
                return c, start, start + length
        # fallback: place at the interval start (interval shorter than region)
        c, s, e = self.flat[i]
        return c, s, s + length


def overlaps(chrom, start, end, index):
    for bs, be in index.get(chrom, ()):
        if bs > end:
            break
        if be >= start:
            return True
    return False


def observed_overlap(fg, tg_index):
    return sum(1 for c, s, e in fg if overlaps(c, s, e, tg_index))


def run_test(fg, tg, pool, rng):
    tg_index = defaultdict(list)
    for c, s, e in tg:
        tg_index[c].append((s, e))
    for c in tg_index:
        tg_index[c].sort()

    obs = observed_overlap(fg, tg_index)
    lengths = [e - s for _, s, e in fg]
    null = []
    for _ in range(N_PERM):
        cnt = 0
        for L in lengths:
            c, s, e = pool.place(L, rng)
            if overlaps(c, s, e, tg_index):
                cnt += 1
        null.append(cnt)
    mean = sum(null) / len(null) if null else 0.0
    var = sum((x - mean) ** 2 for x in null) / len(null) if null else 0.0
    sd = var ** 0.5
    ge = sum(1 for x in null if x >= obs)
    emp_p = (ge + 1) / (N_PERM + 1)
    if mean > 0:
        fold = obs / mean
    elif obs > 0:
        fold = float("inf")
    else:
        fold = float("nan")
    z = ((obs - mean) / sd) if sd > 0 else float("nan")
    return obs, mean, sd, fold, z, emp_p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nfy", action="store_true")
    args = ap.parse_args()

    print("Integrative step 05: reciprocity null (bidirectional, dual background)")
    print(f"  permutations: {N_PERM}   seed: {SEED}")
    print("-" * 70)

    ko_gained = io.get_env("KO_GAINED_SET", required=True)
    ko_lost = io.get_env("KO_LOST", required=True)
    mini_up = io.get_env("MINIAID_UP", required=True)
    mini_down = os.environ.get("MINIAID_DOWN", "").strip()
    dtag_gained = io.get_env("DTAG_GAINED", required=True)
    dtag_lost = io.get_env("DTAG_LOST", required=True)
    wt_dir = io.get_env("WT_SUBCLASS_DIR", required=True)

    # pools
    acc = PoolSampler(load_accessible_pool(wt_dir))
    print(f"  accessible pool intervals: {len(acc.flat)}  ({acc.total:,} bp)")
    genome_pool = None
    cs_path = os.environ.get("CHROM_SIZES", "").strip()
    if cs_path and os.path.exists(cs_path):
        sizes = load_chrom_sizes(cs_path)
        canon = set(os.environ.get("CANONICAL_CHROMS", "").split())
        ivs = [(c, 0, L) for c, L in sizes.items() if (not canon or c in canon)]
        genome_pool = PoolSampler(ivs)
        print(f"  genome pool: {len(genome_pool.flat)} chroms  ({genome_pool.total:,} bp)")
    else:
        print("  genome pool: CHROM_SIZES unset -- genome background skipped")

    # per direction: (name, miniAID set, KO set, target). miniAID is the acute
    # partner matched to dTAG; KO (chronic) is a supporting layer, so the
    # miniaid_only foreground is PRIMARY and union/intersect add KO.
    directions = [
        ("forward", mini_up,   ko_gained, dtag_lost,   "BCL11A-opens",  "GATA1-closes"),
        ("reverse", mini_down, ko_lost,   dtag_gained, "BCL11A-closes", "GATA1-opens"),
    ]

    backgrounds = [("accessible", acc)]
    if genome_pool:
        backgrounds.append(("genome", genome_pool))

    out = os.path.join(args.out, "reciprocity_null.tsv")
    with open(out, "w") as fh:
        fh.write("direction\tset\tprimary\tbackground\tn_fg\tn_tg\tobserved"
                 "\tnull_mean\tnull_sd\tfold\tz\temp_p\n")
        for dname, mpath, kpath, tpath, fglab, tglab in directions:
            M = parse_merged(mpath)
            K = parse_merged(kpath)
            T = parse_merged(tpath)
            fgs = [
                ("miniaid_only", M,                        1),   # PRIMARY: acute vs acute
                ("union",        merge_tuples(M + K),      0),
                ("intersect",    anchored_intersect(M, K), 0),
            ]
            print(f"\n  {dname}: {fglab} vs {tglab}   (tg={len(T)})")
            for setname, fg, primary in fgs:
                tag = "PRIMARY" if primary else "       "
                if not fg or not T:
                    print(f"    [{tag}] {setname:<13} empty (n_fg={len(fg)}) -- skipped")
                    fh.write(f"{dname}\t{setname}\t{primary}\tNA\t{len(fg)}\t{len(T)}"
                             f"\tNA\tNA\tNA\tNA\tNA\tNA\n")
                    continue
                for bname, pool in backgrounds:
                    rng = random.Random(SEED)
                    obs, mean, sd, fold, z, p = run_test(fg, T, pool, rng)
                    fh.write(f"{dname}\t{setname}\t{primary}\t{bname}\t{len(fg)}\t{len(T)}"
                             f"\t{obs}\t{mean:.2f}\t{sd:.2f}\t{fold:.3f}\t{z:.2f}\t{p:.4g}\n")
                    print(f"    [{tag}] {setname:<13} {bname:<11} obs={obs:<5} "
                          f"null={mean:.1f}+/-{sd:.1f}  fold={fold:.2f}  p={p:.4g}")

    print(f"\n  -> {out}")
    print("\n05_reciprocity_null: done")


if __name__ == "__main__":
    main()
