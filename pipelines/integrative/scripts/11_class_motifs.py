#!/usr/bin/env python3
# First version: 2026-09-21
"""
11_class_motifs.py
HOMER known-motif enrichment for every integrative model class.

Question per class: which known motifs mark these elements, and in particular do
they carry a BCL11A motif (direct binding) or only GATA (GATA1-anchored, cofactor-
directed)? Read across classes, this separates the direct/cooperation classes from
the GATA1-anchored antagonistic class.

CONTRASTS (each a separate HOMER run)
  <class> vs wt_accessible   background = WT consensus accessible chromatin
                             (union of the 4 WT subclass BEDs in WT_SUBCLASS_DIR)
  <class> vs universe_rest   background = integrative master universe minus the
                             class (what distinguishes it among responsive elements)
  competition vs gata1_dependent
                             mechanistic contrast; both GATA1-bound, so GATA should
                             go flat and anything surviving is antagonistic-specific
                             (same comparator as Fig S7.5B)

METHOD (matches the cryptic-paper HOMER convention)
  - fixed-width windows (region center +/- WINDOW/2) for foreground AND background,
    run with -size given: removes the MACS-width length bias
  - background drawn from the real biological pool, foreground-overlapping regions
    stripped first; GC-matched nearest-neighbour, K_BG per foreground element
    (k_eff = min(K_BG, pool // n_fg); k_eff = 0 => whole stripped pool)
  - known motifs only (-nomotif): no de novo at these sizes
  - knownResults.txt verified after each run (HOMER exits 0 on divide-by-zero)
  - resumable: a run whose knownResults.txt exists is skipped

INPUTS   06_aggregate/class_beds/<class>.bed, 01_universe/master_universe.bed,
         WT_SUBCLASS_DIR (config), GENOME_FA (config)
OUTPUTS  <out>/runs/<fg>__vs__<bg>/{fg.bed,bg.bed,knownResults.txt,...}
         <out>/class_motif_focus.tsv     one row per run: BCL11A + best GATA rows
         <out>/class_motif_top.tsv       top TOP_N motifs per run
         <out>/class_motif_runs.tsv      run manifest (n, k_eff, median |dGC|, status)
"""

import argparse
import bisect
import os
import random
import shutil
import subprocess
import sys

# ---- hardcoded run parameters ------------------------------------------------
WINDOW = 200                      # fixed window width (bp), centered on the region
K_BG = 5                          # GC-matched background elements per foreground
SEED = 1
N_CPU = 8
TOP_N = 10
MIN_FG = 20                       # below this, skip (HOMER unreliable)
LOW_POWER_FG = 50                 # flag runs with fewer foreground elements
MIN_BG = 60                       # HOMER findKnownMotifs binomial floor is ~54
SKIP_CLASSES = {"other"}          # catch-all class: no interpretation
MECH_CONTRASTS = [("competition", "gata1_dependent")]
FOCUS = [("bcl11a", "BCL11A"), ("gata", "GATA")]   # substring -> column prefix
HOMER_EXE = "findMotifsGenome.pl"
DEFAULT_GENOME = os.path.expanduser("~/hg19.fa")


# ---- BED / interval helpers --------------------------------------------------
def read_bed(path):
    out = []
    with open(path) as fh:
        for i, line in enumerate(fh):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            try:
                s, e = int(f[1]), int(f[2])
            except (ValueError, IndexError):
                continue
            name = f[3] if len(f) > 3 and f[3] not in ("", ".") else f"{f[0]}_{s}_{e}"
            out.append((f[0], s, e, name))
    return out


def windows(regions, chrom_sizes):
    """Center each region, return fixed-width windows (chrom, s, e, name)."""
    half = WINDOW // 2
    out = []
    for c, s, e, n in regions:
        mid = (s + e) // 2
        ws, we = max(0, mid - half), mid + half
        lim = chrom_sizes.get(c)
        if lim is not None and we > lim:
            we = lim; ws = max(0, we - WINDOW)
        out.append((c, ws, we, n))
    return out


def dedup(regions):
    seen, out = set(), []
    for r in regions:
        k = (r[0], r[1], r[2])
        if k not in seen:
            seen.add(k); out.append(r)
    return out


def strip_overlaps(pool, fg_regions):
    """Drop pool regions overlapping any foreground region (bedtools intersect -v)."""
    idx = {}
    for c, s, e, _ in fg_regions:
        idx.setdefault(c, []).append((s, e))
    starts = {}
    for c in idx:
        idx[c].sort(); starts[c] = [s for s, _ in idx[c]]
    maxlen = {c: max(e - s for s, e in v) for c, v in idx.items()}
    kept = []
    for r in pool:
        c, s, e = r[0], r[1], r[2]
        if c not in idx:
            kept.append(r); continue
        lo = bisect.bisect_left(starts[c], s - maxlen[c])
        hi = bisect.bisect_left(starts[c], e)
        if any(fs < e and fe > s for fs, fe in idx[c][lo:hi]):
            continue
        kept.append(r)
    return kept


def load_chrom_sizes(path):
    sizes = {}
    if path and os.path.exists(path):
        with open(path) as fh:
            for line in fh:
                f = line.split()
                if len(f) >= 2:
                    sizes[f[0]] = int(f[1])
    return sizes


def gc_fractions(fasta, regions):
    """GC fraction per (chrom, s, e), streaming the FASTA one chromosome at a time
    (only chromosomes that have regions are held in memory). No bedtools needed."""
    want = {}
    for c, s, e, _ in regions:
        want.setdefault(c, set()).add((s, e))
    gc = {}

    def flush(chrom, parts):
        if chrom in want and parts:
            seq = "".join(parts).upper()
            for s, e in want[chrom]:
                sub = seq[s:e]
                acgt = sum(sub.count(b) for b in "ACGT")
                gc[(chrom, s, e)] = ((sub.count("G") + sub.count("C")) / acgt
                                     if acgt else float("nan"))

    chrom, parts = None, []
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                flush(chrom, parts)
                chrom = line[1:].split()[0]
                parts = [] if chrom in want else None
            elif parts is not None:
                parts.append(line.strip())
    flush(chrom, parts)
    return gc


def gc_match(fg, pool, gc, k, rng):
    """Nearest-GC matching without replacement. k == 0 => whole pool."""
    pool = [r for r in pool if gc.get(r[:3]) == gc.get(r[:3])]      # drop NaN GC
    if k == 0:
        return pool, float("nan")
    pool.sort(key=lambda r: gc[r[:3]])
    keys = [gc[r[:3]] for r in pool]
    used = [False] * len(pool)
    chosen, dgc = [], []
    order = list(range(len(fg))); rng.shuffle(order)
    for i in order:
        g = gc.get(fg[i][:3])
        if g != g:
            continue
        pos = bisect.bisect_left(keys, g)
        lo, hi, got = pos - 1, pos, 0
        while got < k and (lo >= 0 or hi < len(pool)):
            dl = abs(keys[lo] - g) if lo >= 0 else float("inf")
            dh = abs(keys[hi] - g) if hi < len(pool) else float("inf")
            if dl <= dh:
                j = lo; lo -= 1
            else:
                j = hi; hi += 1
            if not used[j]:
                used[j] = True; chosen.append(pool[j]); dgc.append(abs(keys[j] - g)); got += 1
    dgc.sort()
    med = dgc[len(dgc) // 2] if dgc else float("nan")
    return chosen, med


def write_homer_bed(path, regions, tag):
    with open(path, "w") as fh:
        for i, (c, s, e, n) in enumerate(regions):
            fh.write(f"{c}\t{s}\t{e}\t{tag}_{i}_{n}\t.\t+\n")


# ---- HOMER --------------------------------------------------------------------
def run_homer(homer, fasta, fg_bed, bg_bed, rdir, logf):
    cmd = [homer, fg_bed, fasta, rdir, "-size", "given", "-nomotif",
           "-bg", bg_bed, "-p", str(N_CPU), "-preparsedDir", os.path.join(rdir, "preparsed")]
    with open(logf, "w") as lf:
        rc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT).returncode
    ok = os.path.exists(os.path.join(rdir, "knownResults.txt"))
    return rc, ok


def parse_known(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for rank, line in enumerate(fh, 1):
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            rows.append({"rank": rank, "motif": f[0], "p": f[2], "log_p": f[3],
                         "q": f[4], "pct_target": f[6], "pct_bg": f[8]})
    return rows


# ---- main ---------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nfy", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    print("Integrative step 11: HOMER known-motif enrichment per model class")
    print("-" * 70)

    homer = shutil.which(HOMER_EXE)
    if not homer:
        sys.exit(f"ERROR: {HOMER_EXE} not on PATH -- load HOMER (module load homer) first")
    fasta = os.environ.get("GENOME_FA", "").strip() or DEFAULT_GENOME
    if not os.path.exists(fasta):
        sys.exit(f"ERROR: genome FASTA not found: {fasta}")
    sizes = load_chrom_sizes(os.environ.get("CHROM_SIZES", "").strip())

    beds_dir = os.path.join(args.run_dir, "06_aggregate", "class_beds")
    uni_bed = os.path.join(args.run_dir, "01_universe", "master_universe.bed")
    wt_dir = os.environ.get("WT_SUBCLASS_DIR", "").strip()
    for p in (beds_dir, uni_bed, wt_dir):
        if not p or not os.path.exists(p):
            sys.exit(f"ERROR: required input missing: {p or 'WT_SUBCLASS_DIR (unset)'}")

    classes = {f[:-4]: read_bed(os.path.join(beds_dir, f))
               for f in sorted(os.listdir(beds_dir)) if f.endswith(".bed")}
    classes = {c: r for c, r in classes.items() if r and c not in SKIP_CLASSES}
    universe = read_bed(uni_bed)
    wt = []
    for f in sorted(os.listdir(wt_dir)):
        if f.endswith(".bed") and not f.startswith("."):
            wt += read_bed(os.path.join(wt_dir, f))
    print(f"  classes: {', '.join(f'{c}({len(r)})' for c, r in classes.items())}")
    print(f"  WT accessible pool: {len(wt)} | universe: {len(universe)}")
    print(f"  genome: {fasta}")

    # contrast list: (fg_name, bg_name, fg_regions, bg_pool_regions)
    contrasts = []
    for c, r in classes.items():
        contrasts.append((c, "wt_accessible", r, wt))
        contrasts.append((c, "universe_rest", r, universe))
    for fg, bg in MECH_CONTRASTS:
        if fg in classes and bg in classes:
            contrasts.append((fg, bg, classes[fg], classes[bg]))

    # window everything once, GC once (single FASTA pass)
    all_regions = []
    prepared = []
    for fg, bg, fr, pr in contrasts:
        fw = dedup(windows(fr, sizes))
        pw = dedup(windows(strip_overlaps(pr, fr), sizes))
        prepared.append((fg, bg, fw, pw)); all_regions += fw + pw
    print(f"  computing GC for {len(dedup(all_regions))} windows (one FASTA pass) ...")
    gc = gc_fractions(fasta, dedup(all_regions))

    runs_dir = os.path.join(args.out, "runs"); os.makedirs(runs_dir, exist_ok=True)
    manifest, focus_rows, top_rows = [], [], []
    rng = random.Random(SEED)
    for fg, bg, fw, pw in prepared:
        tag = f"{fg}__vs__{bg}"
        rdir = os.path.join(runs_dir, tag); os.makedirs(rdir, exist_ok=True)
        nfg = len(fw)
        k = min(K_BG, len(pw) // nfg) if nfg else 0
        status, medgc, nbg = "", float("nan"), 0
        if nfg < MIN_FG:
            status = f"skipped (n_fg={nfg} < {MIN_FG})"
        else:
            bgsel, medgc = gc_match(fw, pw, gc, k, rng)
            nbg = len(bgsel)
            if nbg < MIN_BG:
                status = f"skipped (n_bg={nbg} < {MIN_BG})"
            else:
                known = os.path.join(rdir, "knownResults.txt")
                if os.path.exists(known):
                    status = "ok (reused)"
                else:
                    fgb, bgb = os.path.join(rdir, "fg.bed"), os.path.join(rdir, "bg.bed")
                    write_homer_bed(fgb, fw, "fg"); write_homer_bed(bgb, bgsel, "bg")
                    print(f"  HOMER {tag}: fg={nfg} bg={nbg} k_eff={k} median|dGC|={medgc:.4f}")
                    rc, ok = run_homer(homer, fasta, fgb, bgb, rdir, os.path.join(rdir, "homer.log"))
                    status = "ok" if ok else f"FAILED (rc={rc}; no knownResults.txt, see homer.log)"
        if nfg and nfg < LOW_POWER_FG and status.startswith("ok"):
            status += " [low power]"
        manifest.append((fg, bg, nfg, nbg, k, medgc, status))
        print(f"    {tag:<45} {status}")

        known = os.path.join(rdir, "knownResults.txt")
        if status.startswith("ok") and os.path.exists(known):
            rows = parse_known(known)
            for r in rows[:TOP_N]:
                top_rows.append((fg, bg, r["rank"], r["motif"], r["p"], r["q"],
                                 r["pct_target"], r["pct_bg"]))
            frow = [fg, bg, str(nfg), str(nbg), rows[0]["motif"] if rows else "."]
            for sub, _ in FOCUS:
                hit = next((r for r in rows if sub in r["motif"].lower()), None)
                frow += ([str(hit["rank"]), hit["motif"], hit["p"], hit["q"],
                          hit["pct_target"], hit["pct_bg"]] if hit
                         else ["NA", "not in library", "NA", "NA", "NA", "NA"])
            focus_rows.append(frow)

    with open(os.path.join(args.out, "class_motif_runs.tsv"), "w") as fh:
        fh.write("fg\tbg\tn_fg\tn_bg\tk_eff\tmedian_abs_dGC\tstatus\n")
        for fg, bg, nfg, nbg, k, m, s in manifest:
            fh.write(f"{fg}\t{bg}\t{nfg}\t{nbg}\t{k}\t{m:.4f}\t{s}\n")
    with open(os.path.join(args.out, "class_motif_top.tsv"), "w") as fh:
        fh.write("fg\tbg\trank\tmotif\tp\tq_benjamini\tpct_target\tpct_bg\n")
        for r in top_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(args.out, "class_motif_focus.tsv"), "w") as fh:
        cols = ["fg", "bg", "n_fg", "n_bg", "top_motif"]
        for _, pre in FOCUS:
            cols += [f"{pre}_rank", f"{pre}_motif", f"{pre}_p", f"{pre}_q",
                     f"{pre}_pct_target", f"{pre}_pct_bg"]
        fh.write("\t".join(cols) + "\n")
        for r in focus_rows:
            fh.write("\t".join(r) + "\n")

    n_fail = sum(1 for m in manifest if m[6].startswith("FAILED"))
    print(f"\n  -> {os.path.join(args.out, 'class_motif_focus.tsv')}")
    print(f"  -> {os.path.join(args.out, 'class_motif_top.tsv')}")
    print(f"  -> {os.path.join(args.out, 'class_motif_runs.tsv')}")
    if n_fail:
        sys.exit(f"ERROR: {n_fail} HOMER run(s) failed -- see runs/<tag>/homer.log; "
                 f"rerun the step to retry only those (finished runs are reused)")
    print("\n11_class_motifs: done")


if __name__ == "__main__":
    main()
