#!/usr/bin/env python3
# First version: 2026-10-15
# Revised 2026-10-15 (1-vs-multi copy split; arbitrary comparator sets; Fisher on copy number)
# Compare literal BCL11A-motif COUNT and DENSITY per element: cryptic 89 vs
# canonical WT BCL11A CUT&RUN sites. Same scan as the funnel/literal-background
# test: bedtools getfasta on the intervals, count {TGACCA,TGGCCA,TGGTCA} on the
# forward strand (= both-strand TGRCCA; TGGCCA self-revcomp, TGGTCA=revcomp TGACCA).
#
# Reports raw count/element AND width-normalized density (per kb), because
# canonical peaks may be wider than cryptic and more motifs fit in wider regions
# purely by length. Density is the fair comparison. Significance optional
# (Mann-Whitney if scipy present).
#
# NOTE asymmetry: the 89 cryptic were motif-SELECTED (all have >=1 by construction);
# canonical sites were not. So the raw-count means aren't fully symmetric; the
# density comparison and the distribution shape are the meaningful views.
import argparse, os, re, subprocess, sys

MOTIF = re.compile("TGACCA|TGGCCA|TGGTCA", re.IGNORECASE)

def sh(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"ERROR: {cmd}\n{r.stderr.strip()}\n(bedtools loaded? {{}}.fai present?)")
    return r.stdout

def counts(bed, fasta):
    """Per-region (motif_count, width). READ-ONLY."""
    fa = sh(f"bedtools getfasta -fi {fasta} -bed {bed} -tab")
    out = []
    for line in fa.splitlines():
        if not line.strip(): continue
        name, seq = line.split("\t", 1)
        seq = seq.upper()
        n = len(seq)
        c = len(MOTIF.findall(seq))   # non-overlapping count
        out.append((c, n))
    return out

def stats(xs):
    xs = sorted(xs); n = len(xs)
    mean = sum(xs)/n
    med = xs[n//2] if n % 2 else (xs[n//2-1]+xs[n//2])/2
    return n, mean, med

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cryptic", required=True, help="cryptic_final_noBCL11A_wMotifs.bed (89)")
    ap.add_argument("--sets", nargs="+", required=True,
                    help="comparator beds as label=path, e.g. occupied=.../occupied_vs_union.bed canonical=.../wt_bcl11a_consensus_peaks.bed")
    ap.add_argument("--fasta", required=True, help="hg19 FASTA")
    a = ap.parse_args()
    if not os.path.exists(a.cryptic) or not os.path.exists(a.fasta):
        sys.exit("missing cryptic bed or fasta")

    datasets = [("cryptic", counts(a.cryptic, a.fasta))]
    for spec in a.sets:
        if "=" not in spec: sys.exit(f"--sets needs label=path, got: {spec}")
        lab, path = spec.split("=", 1)
        if not os.path.exists(path): sys.exit(f"missing: {path}")
        datasets.append((lab, counts(path, a.fasta)))

    for label, d in datasets:
        cnts = [c for c,_ in d]; widths = [w for _,w in d]
        pos = [c for c in cnts if c > 0]                 # motif-positive only
        dens = [1000.0*c/w for c,w in d if w > 0]
        nc, mc, mdc = stats(cnts)
        nw, mw, mdw = stats(widths)
        md_ = stats(dens)[1]
        with_motif = len(pos)
        # COPY-NUMBER SPLIT (Brian's question): among motif-positive, 1 vs >=2
        one   = sum(1 for c in pos if c == 1)
        multi = sum(1 for c in pos if c >= 2)
        pct_one = 100.0*one/with_motif if with_motif else 0
        print(f"\n=== {label}  (n={nc}) ===")
        print(f"  >=1 motif            : {with_motif}/{nc}")
        print(f"  COPY NUMBER (of motif-positive): 1 copy = {one} ({pct_one:.0f}%)  |  >=2 copies = {multi} ({100-pct_one:.0f}%)")
        print(f"  motif count/element  : mean {mc:.2f}  median {mdc:.1f}")
        print(f"  region width (bp)    : mean {mw:.0f}  median {mdw:.0f}")
        print(f"  motif density (per kb): mean {md_:.2f}   <- width-normalized")

    # significance: cryptic vs each comparator (optional)
    cry = datasets[0][1]
    cry_c = [c for c,_ in cry]
    cry_pos = [c for c in cry_c if c > 0]
    try:
        from scipy.stats import mannwhitneyu, fisher_exact
        for lab, d in datasets[1:]:
            oc = [c for c,_ in d]; opos = [c for c in oc if c > 0]
            # count distribution (motif-positive)
            uc,pc = mannwhitneyu(cry_pos, opos, alternative="two-sided")
            # 1-vs-multi 2x2 Fisher (the copy-number question)
            c1 = sum(1 for c in cry_pos if c==1); cm = sum(1 for c in cry_pos if c>=2)
            o1 = sum(1 for c in opos if c==1);   om = sum(1 for c in opos if c>=2)
            _,pf = fisher_exact([[c1,cm],[o1,om]])
            print(f"\ncryptic vs {lab}:")
            print(f"  copy count (motif-positive) Mann-Whitney p = {pc:.2e}")
            print(f"  1-vs->=2 copies Fisher exact p = {pf:.2e}  "
                  f"(cryptic {c1}:{cm}  vs  {lab} {o1}:{om})")
    except ImportError:
        print("\n(scipy not available — compare the copy-number % above)")

if __name__ == "__main__":
    main()
