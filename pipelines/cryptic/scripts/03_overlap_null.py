#!/usr/bin/env python3
"""
03_overlap_null.py  —  cross-database overlap vs an ACCESSIBILITY-MATCHED null.

The raw "X% of cryptic peaks are accessible in >=1 database" is uninterpretable
because atlas overlap is driven by how open a region is, and cryptic sites are
low-accessibility by definition. Comparing them to generic open chromatin is a
confounded comparison (open overlaps open). So the null here is matched to the
cryptic sites' OWN accessibility (untreated ATAC) AND width, drawing real
candidate peaks from the untreated consensus rather than shuffling.

  observed   cryptic peaks: fraction overlapping each DB (union of cell types)
             and >=1 DB
  null       K matched sets: for each cryptic peak, one of its k nearest
             candidates in standardized (untreated-ATAC, width) space; candidate
             pool = untreated consensus minus cryptic minus blacklist
  positive   canonical gained-165 set — a biologically-matched, assumption-light
             comparator that does not depend on the matching being perfect

Reports observed vs matched-null (empirical p), the canonical comparator, AND a
match-quality line (cryptic vs null mean accessibility/width) so the match can be
shown. This is a CONDITIONAL claim: "vs accessibility-matched background."

Config (wrapper exports; --flags override):
  CRYPTIC_BED · GAINED_165_BED · DB_DIRS · UNTREATED_ATAC_CONSENSUS ·
  UNTREATED_ATAC_BW (accessibility axis) · HG19_BLACKLIST
Tools: bedtools on PATH; pyBigWig (Python).
"""
import argparse
import os
import subprocess
import sys
import tempfile

import numpy as np


def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, check=True, **kw)


def read_regions(path):
    out = []
    with open(path) as fh:
        for ln in fh:
            if ln.strip() and not ln.startswith(("#", "track", "browser")):
                f = ln.split("\t")
                out.append((f[0], int(f[1]), int(f[2])))
    return out


def db_name(db_dir):
    """basename, but skip a trailing genome-build dir (entex beds live in .../entex/hg19)."""
    name = os.path.basename(os.path.normpath(db_dir))
    if name.lower() in ("hg19", "hg38", "hg38tohg19", "beds"):
        name = os.path.basename(os.path.dirname(os.path.normpath(db_dir)))
    return name


def db_union(db_dir, work):
    beds = [os.path.join(db_dir, f) for f in os.listdir(db_dir) if f.endswith(".bed")]
    if not beds:
        return None
    out = os.path.join(work, db_name(db_dir) + "_union.bed")
    cat = os.path.join(work, "cat.tmp")
    with open(cat, "w") as fh:
        for b in beds:
            subprocess.run(["cut", "-f1-3", b], stdout=fh, check=True)
    s = run(["sort", "-k1,1", "-k2,2n", cat]).stdout
    m = subprocess.run(["bedtools", "merge", "-i", "-"], input=s,
                       capture_output=True, text=True, check=True).stdout
    with open(out, "w") as fh:
        fh.write(m)
    return out


def overlap_bool(query_bed, target_bed):
    """Per-query-interval boolean: does it overlap the target? (bedtools -c)."""
    r = run(["bedtools", "intersect", "-c", "-a", query_bed, "-b", target_bed]).stdout
    return np.array([int(ln.split("\t")[-1]) > 0 for ln in r.splitlines() if ln.strip()])


def write_bed(regions, path):
    with open(path, "w") as fh:
        for c, s, e in regions:
            fh.write(f"{c}\t{s}\t{e}\n")


def score_accessibility(regions, bw_path):
    import pyBigWig
    bw = pyBigWig.open(bw_path)
    out = np.zeros(len(regions))
    for i, (c, s, e) in enumerate(regions):
        try:
            v = bw.stats(c, s, e, type="mean")[0]
            out[i] = v if v is not None else 0.0
        except (RuntimeError, ValueError):
            out[i] = 0.0
    bw.close()
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cryptic",   default=os.environ.get("CRYPTIC_BED"))
    ap.add_argument("--canonical", default=os.environ.get("GAINED_165_BED"))
    ap.add_argument("--db-dirs",   nargs="+",
                    default=(os.environ.get("DB_DIRS", "").split() or None))
    ap.add_argument("--accessible", default=os.environ.get("UNTREATED_ATAC_CONSENSUS"),
                    help="candidate pool: untreated-accessible consensus bed")
    ap.add_argument("--atac-bw", default=os.environ.get("UNTREATED_ATAC_BW"),
                    help="untreated ATAC bigWig — the accessibility axis to match on")
    ap.add_argument("--blacklist", default=os.environ.get("HG19_BLACKLIST"))
    ap.add_argument("--knn", type=int, default=30, help="nearest candidates per cryptic peak")
    ap.add_argument("--nperm", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--outdir", default=os.path.join(os.environ.get("DATA", "."), "overlap", "null"))
    a = ap.parse_args()
    for name, val in [("--cryptic", a.cryptic), ("--canonical", a.canonical),
                      ("--db-dirs", a.db_dirs), ("--accessible", a.accessible),
                      ("--atac-bw", a.atac_bw), ("--blacklist", a.blacklist)]:
        if not val:
            ap.error(f"missing {name} (set the flag or its env var)")
    os.makedirs(a.outdir, exist_ok=True)
    work = tempfile.mkdtemp()

    # --- per-DB accessibility unions ----------------------------------------
    db_unions = {}
    for d in a.db_dirs:
        u = db_union(d, work)
        if u:
            db_unions[db_name(d)] = u
    dbs = list(db_unions)
    if not dbs:
        sys.exit("no database unions built — are the DB dirs populated?")

    # --- candidate pool: untreated consensus minus cryptic + blacklist ------
    excl = os.path.join(work, "excl.bed")
    with open(excl, "w") as fh:
        for src in (a.cryptic, a.blacklist):
            subprocess.run(["cut", "-f1-3", src], stdout=fh, check=True)
    cand_bed = os.path.join(work, "candidates.bed")
    cand = run(["bedtools", "intersect", "-v", "-a", a.accessible, "-b", excl]).stdout
    with open(cand_bed, "w") as fh:
        fh.write(cand)
    cand_regions = read_regions(cand_bed)
    cry_regions = read_regions(a.cryptic)
    can_regions = read_regions(a.canonical)
    n_cry = len(cry_regions)
    print(f"[null] cryptic n={n_cry}  candidates n={len(cand_regions)}  "
          f"databases={dbs}  k={a.knn}  K={a.nperm}")

    # --- overlap booleans (candidates / cryptic / canonical) x DB -----------
    def bools(bed):
        cols = {db: overlap_bool(bed, u) for db, u in db_unions.items()}
        cols["any"] = np.any(np.column_stack([cols[db] for db in dbs]), axis=1)
        return cols
    cand_ov = bools(cand_bed)
    cry_ov = bools(a.cryptic)
    can_ov = bools(a.canonical)
    obs = {t: cry_ov[t].mean() for t in list(dbs) + ["any"]}
    can = {t: can_ov[t].mean() for t in list(dbs) + ["any"]}

    # --- accessibility + width, standardized on the candidate pool ----------
    cand_acc = score_accessibility(cand_regions, a.atac_bw)
    cry_acc = score_accessibility(cry_regions, a.atac_bw)
    cand_w = np.array([e - s for _, s, e in cand_regions], float)
    cry_w = np.array([e - s for _, s, e in cry_regions], float)
    a_mu, a_sd = cand_acc.mean(), cand_acc.std() or 1.0
    w_mu, w_sd = cand_w.mean(), cand_w.std() or 1.0
    cz = np.column_stack([(cand_acc - a_mu) / a_sd, (cand_w - w_mu) / w_sd])
    qz = np.column_stack([(cry_acc - a_mu) / a_sd, (cry_w - w_mu) / w_sd])

    # k nearest candidates per cryptic peak
    k = min(a.knn, len(cand_regions))
    neigh = []
    for i in range(n_cry):
        d = ((cz - qz[i]) ** 2).sum(axis=1)
        neigh.append(np.argpartition(d, k - 1)[:k])

    # --- K matched draws (pure numpy over precomputed booleans) -------------
    rng = np.random.default_rng(a.seed)
    null = {t: np.empty(a.nperm) for t in list(dbs) + ["any"]}
    null_acc = np.empty(a.nperm)
    for j in range(a.nperm):
        idx = np.fromiter((rng.choice(neigh[i]) for i in range(n_cry)), int, n_cry)
        for t in list(dbs) + ["any"]:
            null[t][j] = cand_ov[t][idx].mean()
        null_acc[j] = cand_acc[idx].mean()

    def emp_p(o, nl):
        return (np.sum(nl >= o) + 1) / (len(nl) + 1)

    # --- match quality ------------------------------------------------------
    print(f"[null] match check — accessibility: cryptic {cry_acc.mean():.3f} vs "
          f"null {null_acc.mean():.3f} (candidate pool {cand_acc.mean():.3f}); "
          f"width: cryptic {cry_w.mean():.0f} vs candidate {cand_w.mean():.0f}")

    # --- report -------------------------------------------------------------
    rpt = os.path.join(a.outdir, "overlap_vs_null.tsv")
    with open(rpt, "w") as fh:
        fh.write("target\tcryptic_frac\tnull_mean\tnull_p2.5\tnull_p97.5\temp_p\tcanonical_frac\n")
        for t in ["any"] + dbs:
            nl = null[t]
            lab = ">=1_database" if t == "any" else t
            lo, hi = np.percentile(nl, [2.5, 97.5])
            fh.write(f"{lab}\t{obs[t]:.4f}\t{nl.mean():.4f}\t{lo:.4f}\t{hi:.4f}\t"
                     f"{emp_p(obs[t], nl):.4g}\t{can[t]:.4f}\n")
    print(f"[null] >=1 DB: cryptic {obs['any']:.3f} vs matched null {null['any'].mean():.3f} "
          f"(95% {np.percentile(null['any'],2.5):.3f}-{np.percentile(null['any'],97.5):.3f}), "
          f"p={emp_p(obs['any'], null['any']):.3g}; canonical {can['any']:.3f}")
    print(f"[null] wrote {rpt}")

    # --- figure -------------------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        labels = [">=1 DB"] + dbs
        ob = [obs["any"]] + [obs[t] for t in dbs]
        nm = [null["any"].mean()] + [null[t].mean() for t in dbs]
        nlo = [np.percentile(null["any"], 2.5)] + [np.percentile(null[t], 2.5) for t in dbs]
        nhi = [np.percentile(null["any"], 97.5)] + [np.percentile(null[t], 97.5) for t in dbs]
        cn = [can["any"]] + [can[t] for t in dbs]
        x = np.arange(len(labels)); w = 0.27
        fig, ax = plt.subplots(figsize=(1.6 + 1.1 * len(labels), 4))
        ax.bar(x - w, ob, w, label="cryptic", color="#C0392B")
        ax.bar(x, nm, w, yerr=[np.array(nm) - np.array(nlo), np.array(nhi) - np.array(nm)],
               capsize=3, label="accessibility-matched null (95%)", color="#95A5A6")
        ax.bar(x + w, cn, w, label="canonical gained", color="#4C72B0")
        ax.set_xticks(x); ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=8)
        ax.set_ylabel("fraction of peaks accessible", fontsize=9)
        ax.set_title("Cross-database accessibility vs accessibility-matched background", fontsize=9)
        ax.legend(fontsize=8, framealpha=0.8)
        fig.tight_layout()
        for ext in ("pdf", "png", "svg"):
            fig.savefig(os.path.join(a.outdir, f"overlap_vs_null.{ext}"), dpi=300, bbox_inches="tight")
        print("[null] wrote overlap_vs_null.pdf/.png/.svg")
    except Exception as e:
        print(f"[null] figure skipped: {e}")


if __name__ == "__main__":
    main()
