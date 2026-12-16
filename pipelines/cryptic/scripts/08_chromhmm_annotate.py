#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# chromhmm_region_annotate.py
# First version created: 2026-06-19
# Revised 2026-06-19 (a): per-model annotation files, label-level aggregation
#                         (dominant call by summed-bp-per-label), state + label
#                         enrichment tables, label-based model comparison.
# Revised 2026-06-19 (b): added significance testing.
#   * binom_p / binom_q_BH : binomial test of (cryptic bp in state/label) vs the
#     genome background fraction, BH-FDR corrected within each table. NOTE: base
#     pairs are non-independent, so this p-value is ANTICONSERVATIVE -- use it to
#     rank, not as a literal probability.
#   * Optional --permute N : empirical p from shuffling the query regions across
#     the genome (bedtools shuffle), which respects region size/structure. This is
#     the rigorous test for a region-set enrichment claim.
#
# Requirements: bedtools on PATH (`module load bedtools`), pandas, scipy, Python 3.7+
#
# Annotation file format (HemTools "reordered_row_annotation.txt"):
#   header:  label r g b chromHMM_col_order
#   rows  :  <multi-word label> <r> <g> <b> <state_number>   (whitespace-delimited)
#   The trailing integer matches the digits in the segments' 4th column (E8 -> 8).
#
# Example (observed only):
#   python chromhmm_region_annotate.py \
#       --query cryptic_BCL11A.bed \
#       --model state10:$D10/myCellLine_10_segments.bed \
#       --model state25:$D25/myCellLine_25_segments.bed \
#       --annotation state10:$D10/reordered_row_annotation.txt \
#       --annotation state25:$D25/reordered_row_annotation.txt \
#       --name-col 3 --outdir bcl11a_chromhmm_out
#
# Example (+ permutation null, 1000 shuffles, excluding gaps/blacklist):
#   python chromhmm_region_annotate.py ... \
#       --permute 1000 --genome hg19.chrom.sizes --exclude blacklist.bed --seed 1

import argparse
import gzip
import os
import re
import subprocess
import sys
from collections import defaultdict

import pandas as pd

# ---- binomial test (scipy >=1.7 binomtest, fallback to legacy binom_test) ----
try:
    from scipy.stats import binomtest as _binomtest
    def binom_p(k, n, p):
        if n <= 0 or not (0 < p < 1):
            return None
        return _binomtest(k, n, p, alternative="two-sided").pvalue
except Exception:
    try:
        from scipy.stats import binom_test as _binom_legacy
        def binom_p(k, n, p):
            if n <= 0 or not (0 < p < 1):
                return None
            return _binom_legacy(k, n, p, alternative="two-sided")
    except Exception:
        def binom_p(k, n, p):
            return None

_DIGITS = re.compile(r"(\d+)\s*$")


def open_maybe_gz(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def state_number(token):
    m = _DIGITS.search(str(token))
    return int(m.group(1)) if m else None


def bh_qvalues(pvals):
    """Benjamini-Hochberg FDR; preserves None entries and list order."""
    idx = [i for i, p in enumerate(pvals) if p is not None]
    m = len(idx)
    q = [None] * len(pvals)
    if m == 0:
        return q
    order = sorted(idx, key=lambda i: pvals[i])          # ascending p
    running = 1.0
    for rank in range(m, 0, -1):                          # step-up from largest
        i = order[rank - 1]
        running = min(running, pvals[i] * m / rank)
        q[i] = min(running, 1.0)
    return q


def load_annotation(path):
    if path is None:
        return {}
    mapping = {}
    with open_maybe_gz(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 5:
                continue
            try:
                order = int(f[-1])
            except ValueError:
                continue
            mapping[order] = " ".join(f[:-4]).strip()
    print(f"[annotation] {path}: {len(mapping)} states; "
          f"sample {dict(list(sorted(mapping.items()))[:3])}", file=sys.stderr)
    return mapping


def label_for(token, anno):
    n = state_number(token)
    return anno[n] if (n is not None and n in anno) else str(token)


def state_genome_bp(segpath):
    bp = defaultdict(int)
    with open_maybe_gz(segpath) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("track", "#", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            bp[f[3]] += int(f[2]) - int(f[1])
    return bp


def run_intersect(query, seg):
    p = subprocess.run(["bedtools", "intersect", "-a", query, "-b", seg, "-wo"],
                       capture_output=True, text=True)
    if p.returncode != 0:
        sys.exit(f"[error] bedtools intersect failed for {seg}:\n{p.stderr}")
    return p.stdout


def parse_overlaps(text):
    region_states = defaultdict(lambda: defaultdict(int))
    for line in text.splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        a = f[:-5]
        region_states[(a[0], a[1], a[2])][f[-2]] += int(f[-1])
    return region_states


def query_regions(query, name_col):
    out = []
    with open_maybe_gz(query) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("track", "#", "browser")):
                continue
            a = line.rstrip("\n").split("\t")
            key = (a[0], a[1], a[2])
            name = a[name_col] if (name_col is not None and name_col < len(a)) \
                else f"{a[0]}:{a[1]}-{a[2]}"
            out.append((key, name))
    return out


def agg_by_label(bp_by_state, anno):
    out = defaultdict(int)
    for st, bp in bp_by_state.items():
        out[label_for(st, anno)] += bp
    return out


def shuffle_intersect_fracs(query, seg, genome, exclude, seed, shuffle_chrom, anno):
    """One bedtools shuffle -> intersect; return frac-per-state and frac-per-label."""
    sh_cmd = ["bedtools", "shuffle", "-i", query, "-g", genome, "-seed", str(seed)]
    if exclude:
        sh_cmd += ["-excl", exclude]
    if shuffle_chrom:
        sh_cmd += ["-chrom"]
    sh = subprocess.run(sh_cmd, capture_output=True, text=True)
    if sh.returncode != 0:
        sys.exit(f"[error] bedtools shuffle failed:\n{sh.stderr}")
    it = subprocess.run(["bedtools", "intersect", "-a", "-", "-b", seg, "-wo"],
                        input=sh.stdout, capture_output=True, text=True)
    if it.returncode != 0:
        sys.exit(f"[error] bedtools intersect (perm) failed:\n{it.stderr}")
    state_bp = defaultdict(int)
    for line in it.stdout.splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        state_bp[f[-2]] += int(f[-1])
    total = sum(state_bp.values()) or 1
    state_frac = {k: v / total for k, v in state_bp.items()}
    label_frac = {k: v / total for k, v in agg_by_label(state_bp, anno).items()}
    return state_frac, label_frac


def permutation_pvalues(query, seg, genome, exclude, n_perm, base_seed, shuffle_chrom,
                        anno, obs):
    """obs = {'state': {key:(frac,fold)}, 'label': {key:(frac,fold)}}.
       Returns {'state': {key:p}, 'label': {key:p}} as directional empirical p."""
    cnt = {lvl: {k: 0 for k in obs[lvl]} for lvl in obs}  # tail counts
    for i in range(n_perm):
        sf, lf = shuffle_intersect_fracs(query, seg, genome, exclude,
                                         base_seed + i, shuffle_chrom, anno)
        perm = {"state": sf, "label": lf}
        for lvl in obs:
            for k, (ofrac, ofold) in obs[lvl].items():
                v = perm[lvl].get(k, 0.0)
                hit = (v >= ofrac) if ofold >= 1 else (v <= ofrac)   # direction
                if hit:
                    cnt[lvl][k] += 1
        if (i + 1) % max(1, n_perm // 10) == 0:
            print(f"[perm] {i + 1}/{n_perm}", file=sys.stderr)
    return {lvl: {k: (1 + cnt[lvl][k]) / (n_perm + 1) for k in obs[lvl]}
            for lvl in obs}


def process_model(name, seg, query, name_col, anno):
    region_states = parse_overlaps(run_intersect(query, seg))
    genome_state_bp = state_genome_bp(seg)
    genome_label_bp = agg_by_label(genome_state_bp, anno)
    genome_total = sum(genome_state_bp.values()) or 1

    cryptic_state_bp = defaultdict(int)
    region_rows = []
    dominant_label = {}

    for key, qname in query_regions(query, name_col):
        states = region_states.get(key, {})
        for st, bp in states.items():
            cryptic_state_bp[st] += bp
        labels = agg_by_label(states, anno)
        if labels:
            dom_lab = max(labels.items(), key=lambda kv: kv[1])[0]
            dom_st = max(states.items(), key=lambda kv: kv[1])[0]
            breakdown = ",".join(f"{lab}({bp})" for lab, bp in
                                 sorted(labels.items(), key=lambda kv: -kv[1]))
        else:
            dom_lab, dom_st, breakdown = "no_overlap", "no_overlap", ""
        dominant_label[key] = dom_lab
        region_rows.append({"chrom": key[0], "start": key[1], "end": key[2],
                            "name": qname, "dominant_label": dom_lab,
                            "dominant_state": dom_st, "label_breakdown_bp": breakdown})
    region_df = pd.DataFrame(region_rows)
    cryptic_label_bp = agg_by_label(cryptic_state_bp, anno)
    cryptic_total = int(sum(cryptic_state_bp.values())) or 1

    def summarize(cryptic_bp, genome_bp, dom_series, key_name):
        counts = dom_series.value_counts().to_dict()
        rows = []
        for k in sorted(set(list(genome_bp) + list(cryptic_bp)), key=str):
            c, g = int(cryptic_bp.get(k, 0)), int(genome_bp.get(k, 0))
            cf, gf = c / cryptic_total, g / genome_total
            fold = (cf / gf) if gf > 0 else float("nan")
            rows.append({key_name: k, "n_regions_dominant": counts.get(k, 0),
                         "cryptic_bp": c, "cryptic_frac": round(cf, 5),
                         "genome_bp": g, "genome_frac": round(gf, 6),
                         "fold_enrichment": round(fold, 3) if fold == fold else None,
                         "binom_p": binom_p(c, cryptic_total, gf)})
        df = pd.DataFrame(rows)
        df["binom_q_BH"] = bh_qvalues(list(df["binom_p"]))
        return df.sort_values("fold_enrichment", ascending=False, na_position="last")

    state_summary = summarize(cryptic_state_bp, genome_state_bp,
                              region_df["dominant_state"], "state")
    state_summary.insert(1, "label",
                         state_summary["state"].map(lambda s: label_for(s, anno)))
    label_summary = summarize(cryptic_label_bp, genome_label_bp,
                              region_df["dominant_label"], "label")

    # observed frac+fold for the permutation null
    obs = {"state": {}, "label": {}}
    for k in cryptic_state_bp:
        cf = cryptic_state_bp[k] / cryptic_total
        gf = genome_state_bp.get(k, 0) / genome_total
        obs["state"][k] = (cf, (cf / gf) if gf > 0 else 0.0)
    for k in cryptic_label_bp:
        cf = cryptic_label_bp[k] / cryptic_total
        gf = genome_label_bp.get(k, 0) / genome_total
        obs["label"][k] = (cf, (cf / gf) if gf > 0 else 0.0)

    unmatched = sorted(s for s in genome_state_bp
                       if state_number(s) not in anno) if anno else []
    if unmatched:
        print(f"[warn:{name}] {len(unmatched)} segment states unmatched in "
              f"annotation: {unmatched[:10]}", file=sys.stderr)

    return region_df, state_summary, label_summary, dominant_label, obs


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--query", default=os.environ.get("CRYPTIC_BED"),
                    help="cryptic BED (env: CRYPTIC_BED)")
    ap.add_argument("--model", action="append", required=True, help="NAME:SEGMENTS_PATH")
    ap.add_argument("--annotation", action="append", default=[], help="NAME:ANNO_PATH")
    ap.add_argument("--name-col", type=int, default=None)
    ap.add_argument("--outdir", default="chromhmm_region_out")
    # permutation options
    ap.add_argument("--permute", type=int, default=0,
                    help="N shuffles for empirical p (0 = off)")
    ap.add_argument("--genome", default=None,
                    help="chrom.sizes file (required if --permute > 0)")
    ap.add_argument("--exclude", default=None,
                    help="BED of regions to exclude from shuffling (gaps/blacklist)")
    ap.add_argument("--shuffle-chrom", action="store_true",
                    help="keep shuffled regions on their original chromosome")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--relabel", action="append", default=[],
                    help="STATE:NEW_LABEL (e.g. 8:Quiescent). Renames a state by its "
                         "NUMBER, not its current label — so it touches only that state "
                         "even if others share the old label. Applied to every model.")
    args = ap.parse_args()

    relabels = {}
    for r in args.relabel:
        if ":" not in r:
            sys.exit(f"--relabel must be STATE:LABEL, got '{r}'")
        s, lab = r.split(":", 1)
        try:
            relabels[int(s)] = lab.strip()
        except ValueError:
            sys.exit(f"--relabel state must be an integer, got '{s}'")

    if args.permute > 0 and not args.genome:
        sys.exit("--permute requires --genome (chrom.sizes)")

    os.makedirs(args.outdir, exist_ok=True)
    anno_paths = {}
    for a in args.annotation:
        if ":" not in a:
            sys.exit(f"--annotation must be NAME:PATH, got '{a}'")
        n, p = a.split(":", 1)
        anno_paths[n] = p
    models = []
    for m in args.model:
        if ":" not in m:
            sys.exit(f"--model must be NAME:PATH, got '{m}'")
        n, p = m.split(":", 1)
        models.append((n, p))

    comparison, names = {}, {}
    for name, seg in models:
        print(f"[run] {name}: {seg}", file=sys.stderr)
        anno = load_annotation(anno_paths.get(name))
        for s, lab in relabels.items():
            if s in anno and anno[s] != lab:
                print(f"[relabel] {name}: state {s} '{anno[s]}' -> '{lab}'", file=sys.stderr)
            anno[s] = lab
        region_df, state_sum, label_sum, dom, obs = process_model(
            name, seg, args.query, args.name_col, anno)

        if args.permute > 0:
            print(f"[perm] {name}: {args.permute} shuffles", file=sys.stderr)
            pv = permutation_pvalues(args.query, seg, args.genome, args.exclude,
                                     args.permute, args.seed, args.shuffle_chrom,
                                     anno, obs)
            state_sum["perm_p"] = state_sum["state"].map(pv["state"])
            state_sum["perm_q_BH"] = bh_qvalues(list(state_sum["perm_p"]))
            label_sum["perm_p"] = label_sum["label"].map(pv["label"])
            label_sum["perm_q_BH"] = bh_qvalues(list(label_sum["perm_p"]))

        region_df.to_csv(os.path.join(args.outdir, f"{name}_region_states.tsv"),
                         sep="\t", index=False)
        state_sum.to_csv(os.path.join(args.outdir, f"{name}_state_summary.tsv"),
                         sep="\t", index=False)
        label_sum.to_csv(os.path.join(args.outdir, f"{name}_label_summary.tsv"),
                         sep="\t", index=False)
        for key, lab in dom.items():
            comparison.setdefault(key, {})[name] = lab
        for _, r in region_df.iterrows():
            names[(r["chrom"], str(r["start"]), str(r["end"]))] = r["name"]

    comp_rows = []
    for key, perm in comparison.items():
        row = {"chrom": key[0], "start": key[1], "end": key[2],
               "name": names.get(key, "")}
        for name, _ in models:
            row[f"{name}_label"] = perm.get(name, "no_overlap")
        comp_rows.append(row)
    comp_path = os.path.join(args.outdir, "regions_label_comparison.tsv")
    pd.DataFrame(comp_rows).sort_values(["chrom", "start"]).to_csv(
        comp_path, sep="\t", index=False)
    print(f"[done] wrote per-model tables and {comp_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
