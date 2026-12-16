#!/usr/bin/env python3
# First version: 2026-09-30
# Literal-motif background rate for the cryptic funnel's motif filter.
#
# Closes the gap flagged for the committee: the 104->89 funnel step uses the
# LITERAL both-strand scan {TGACCA, TGGCCA, TGGTCA}, and 89/104 = 85.6% is stated
# with NO background comparison. The PWM enrichment (37.5% vs 13.2%) is on HOMER
# calls, a different (stricter) definition. This script computes the LITERAL-motif
# rate in an accessibility-matched background so "85.6%" gets its denominator.
#
# Method mirrors funnel_recompute.strip_and_motif EXACTLY:
#   bedtools getfasta on the peak intervals (as-is, no fixed window)
#   -> motif_re.search(seq.upper()) where motif_re = TGACCA|TGGCCA|TGGTCA
#   (forward-strand search of all three literals IS a both-strand search:
#    TGGCCA is its own revcomp, TGGTCA = revcomp(TGACCA).)
#
# SELF-CHECK: runs on the 104 first and asserts it reproduces the frozen 89
# (85.6%). If it doesn't, the background comparison is not valid and it stops.
import argparse, os, re, subprocess, sys, random

MOTIF = "TGACCA|TGGCCA|TGGTCA"

def sh(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True).stdout

def motif_rate(bed, fasta, motif_re):
    """Fraction of intervals in `bed` whose sequence contains the literal motif.
    Identical extraction/test to funnel_recompute.strip_and_motif."""
    n = sum(1 for ln in open(bed) if ln.strip())
    if n == 0:
        return 0, 0, []
    fa = sh(f"bedtools getfasta -fi {fasta} -bed {bed} -tab")
    fa_lines = [l for l in fa.splitlines() if l.strip()]
    hits = 0
    pos_idx = []
    for i, fal in enumerate(fa_lines):
        seq = fal.split("\t")[1].upper()
        if motif_re.search(seq):
            hits += 1
            pos_idx.append(i)
    return hits, len(fa_lines), pos_idx

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--survivors", required=True,
                    help="survivors_vs_union.bed (the 104 occupancy-null set)")
    ap.add_argument("--background", required=True,
                    help="accessibility-matched background bed (kNN null or fig5B_bg_random.bed)")
    ap.add_argument("--fasta", required=True, help="hg19 FASTA (HG19_FASTA)")
    ap.add_argument("--motif", default=MOTIF)
    ap.add_argument("--expect-final", type=int, default=89,
                    help="frozen motif-positive count in the 104 (self-check); 0 to skip")
    ap.add_argument("--nperm", type=int, default=10000,
                    help="permutation draws for the empirical p (background subsampling)")
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    motif_re = re.compile(a.motif, re.IGNORECASE)

    for f in (a.survivors, a.background, a.fasta):
        if not os.path.exists(f):
            sys.exit(f"ERROR: missing input: {f}")

    # --- 1. self-check on the 104 ---
    s_hits, s_n, _ = motif_rate(a.survivors, a.fasta, motif_re)
    print(f"[survivors] {s_hits}/{s_n} carry the literal motif = {100.0*s_hits/s_n:.1f}%")
    if a.expect_final and s_hits != a.expect_final:
        print(f"*** SELF-CHECK FAILED: expected {a.expect_final} motif-positive in the "
              f"{s_n}-element set, got {s_hits}. The scan does NOT reproduce the funnel; "
              f"the background comparison below is NOT comparable. Stopping.")
        sys.exit(1)
    print(f"[survivors] self-check OK: reproduces the frozen {a.expect_final}"
          if a.expect_final else "[survivors] self-check skipped")

    # --- 2. background rate ---
    b_hits, b_n, _ = motif_rate(a.background, a.fasta, motif_re)
    print(f"[background] {b_hits}/{b_n} carry the literal motif = {100.0*b_hits/b_n:.1f}%")

    s_rate = s_hits / s_n
    b_rate = b_hits / b_n
    print(f"\n[compare] literal-motif rate: survivors {100*s_rate:.1f}%  vs  "
          f"background {100*b_rate:.1f}%   (difference {100*(s_rate-b_rate):+.1f} pts)")

    # --- 3. empirical p: draw n=s_n from the background many times, how often does a
    #        random matched-size draw reach the survivors' hit count? ---
    rng = random.Random(a.seed)
    bg_flags = [1]*b_hits + [0]*(b_n - b_hits)
    ge = 0
    for _ in range(a.nperm):
        draw = sum(rng.sample(bg_flags, s_n)) if s_n <= b_n else sum(bg_flags)
        if draw >= s_hits:
            ge += 1
    emp_p = (ge + 1) / (a.nperm + 1)          # add-one (never reports p=0)
    print(f"[empirical p] a matched-size ({s_n}) background draw reaches >= {s_hits} "
          f"literal-motif hits in {ge}/{a.nperm} draws  ->  p = {emp_p:.2g}")

    print("\nSUMMARY (for the §6.2/§6.6 denominator):")
    print(f"  {100*s_rate:.1f}% of the {s_n} occupancy-null elements carry a literal "
          f"BCL11A motif ({a.motif.replace('|', '/')}),")
    print(f"  vs {100*b_rate:.1f}% of accessibility-matched background "
          f"(n={b_n}); empirical p = {emp_p:.2g}.")

if __name__ == "__main__":
    main()
