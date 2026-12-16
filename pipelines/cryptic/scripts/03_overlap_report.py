#!/usr/bin/env python3
"""
database_overlap_report.py
==================================================================
Cross-database overlap report for the cryptic BCL11A site matrices.

First version: 2026-07-23

Consumes master_matrix.tsv from build_accessibility_matrices.py
(rows = cryptic sites, cols = database, values 0/1) and answers:

  * how many sites each database accounts for
  * the breadth distribution: how many sites are accessible in
    0, 1, 2, ... N databases
  * every presence/absence combination, with counts and members
  * pairwise overlap: intersection, union, Jaccard, and the
    asymmetric conditionals (% of A that is also in B)
  * the two extremes, written out as BED3 for follow-up:
      core  = accessible in every database
      dark  = accessible in none

Outputs (under --outdir, prefix from --prefix):
  {p}_per_site.tsv       one row per cryptic site + breadth + pattern
  {p}_combinations.tsv   one row per combination (observed and not)
  {p}_pairwise.tsv       one row per database pair
  {p}_report.md          human-readable summary
  {p}_core_sites.bed     sites present in all databases
  {p}_dark_sites.bed     sites present in no database
  {p}_upset.svg/.png     optional, --plot

Usage:
  python database_overlap_report.py \
      --matrix matrices/master_matrix.tsv \
      --outdir overlap_report --plot

  # works just as well on a single database's cell-type matrix
  python database_overlap_report.py \
      --matrix matrices/blood_lineage_matrix.tsv \
      --outdir overlap_report --prefix blood_lineage

Deps: pandas, numpy (matplotlib only for --plot)
==================================================================
"""
import argparse
import itertools
import os
import subprocess

import numpy as np
import pandas as pd


# ----------------------------------------------------------------------
# load / validate
# ----------------------------------------------------------------------
def load_matrix(path, binarize=None):
    """Read the 0/1 matrix, failing loudly on anything unexpected."""
    df = pd.read_csv(path, sep="\t", index_col=0)
    if df.empty:
        raise SystemExit(f"{path}: no rows")
    if df.shape[1] < 2:
        raise SystemExit(f"{path}: need >=2 columns to report overlap, got {df.shape[1]}")
    if df.isna().any().any():
        bad = df.columns[df.isna().any()].tolist()
        raise SystemExit(f"{path}: NaN present in column(s) {bad}")
    if df.index.duplicated().any():
        dupes = df.index[df.index.duplicated()].unique()[:3].tolist()
        raise SystemExit(f"{path}: duplicate site ids (e.g. {dupes})")

    if binarize is not None:
        df = (df >= binarize).astype(int)

    observed = set(np.unique(df.values).tolist())
    if not observed <= {0, 1}:
        raise SystemExit(
            f"{path}: values are not 0/1 (saw {sorted(observed)[:5]}). "
            "Pass --binarize THRESH to threshold a continuous matrix.")
    return df.astype(int)


# ----------------------------------------------------------------------
# tables
# ----------------------------------------------------------------------
def per_site_table(df):
    """One row per cryptic site: the raw marks, breadth, and pattern string."""
    out = df.copy()
    out["n_databases"] = df.sum(axis=1)
    out["pattern"] = ["".join(str(v) for v in row) for row in df.values]
    out["databases"] = [
        ";".join(c for c, v in zip(df.columns, row) if v == 1) or "NONE"
        for row in df.values
    ]
    return out


def combination_table(df, per_site, enumerate_all=True):
    """
    One row per presence/absence combination. Combinations with zero sites
    are retained when the column count is small enough to enumerate, so the
    absences are visible rather than merely missing from the table.
    """
    n_sites, n_db = df.shape
    members_by_pattern = {}
    if enumerate_all and n_db <= 10:
        for bits in itertools.product("01", repeat=n_db):
            members_by_pattern["".join(bits)] = []
    for site, pat in zip(per_site.index, per_site["pattern"]):
        members_by_pattern.setdefault(pat, []).append(site)

    rows = []
    for pattern, sites in members_by_pattern.items():
        members = [c for c, ch in zip(df.columns, pattern) if ch == "1"]
        rows.append({
            "pattern": pattern,
            "n_databases": len(members),
            "databases": ";".join(members) or "NONE",
            "n_sites": len(sites),
            "pct_sites": round(100.0 * len(sites) / n_sites, 2),
            "sites": ";".join(sites),
        })
    tab = pd.DataFrame(rows)
    return (tab.sort_values(["n_sites", "n_databases"], ascending=[False, False])
               .reset_index(drop=True))


def pairwise_table(df):
    """Intersection, union, Jaccard and both conditionals for every pair."""
    rows = []
    for a, b in itertools.combinations(df.columns, 2):
        A = df[a].values.astype(bool)
        B = df[b].values.astype(bool)
        na, nb = int(A.sum()), int(B.sum())
        inter = int((A & B).sum())
        union = int((A | B).sum())
        rows.append({
            "db_a": a,
            "db_b": b,
            "n_a": na,
            "n_b": nb,
            "n_intersection": inter,
            "n_union": union,
            "n_a_only": na - inter,
            "n_b_only": nb - inter,
            "jaccard": round(inter / union, 4) if union else np.nan,
            "pct_of_a_in_b": round(100.0 * inter / na, 1) if na else np.nan,
            "pct_of_b_in_a": round(100.0 * inter / nb, 1) if nb else np.nan,
        })
    return pd.DataFrame(rows)


def breadth_table(per_site, n_db):
    """How many sites are covered by exactly k databases, for k = 0..N."""
    counts = per_site["n_databases"].value_counts().reindex(range(n_db + 1),
                                                           fill_value=0)
    total = len(per_site)
    return pd.DataFrame({
        "n_databases": counts.index,
        "n_sites": counts.values,
        "pct_sites": np.round(100.0 * counts.values / total, 2),
        "cumulative_pct": np.round(
            100.0 * counts.values[::-1].cumsum()[::-1] / total, 2),
    })


# ----------------------------------------------------------------------
# outputs
# ----------------------------------------------------------------------
def ids_to_bed(ids, path):
    """Write chr:start-end ids back out as BED3. Silently skips malformed ids."""
    written = 0
    with open(path, "w") as fh:
        for sid in ids:
            try:
                chrom, span = sid.rsplit(":", 1)
                start, end = span.split("-")
                int(start), int(end)
            except ValueError:
                continue
            fh.write(f"{chrom}\t{start}\t{end}\n")
            written += 1
    return written


def write_report(path, df, per_site, breadth, combos, pairs, matrix_path):
    n_sites, n_db = df.shape
    dark = int((per_site["n_databases"] == 0).sum())
    core = int((per_site["n_databases"] == n_db).sum())
    uniq = int((per_site["n_databases"] == 1).sum())

    L = []
    L.append(f"# Cross-database overlap report\n")
    L.append(f"Matrix: `{matrix_path}`  ")
    L.append(f"Sites: **{n_sites}**  Databases: **{n_db}** "
             f"({', '.join(df.columns)})\n")

    L.append("## Per-database totals\n")
    L.append("| database | n sites | % of sites | exclusive |")
    L.append("| --- | ---: | ---: | ---: |")
    for c in df.columns:
        n = int(df[c].sum())
        excl = int(((df[c] == 1) & (per_site["n_databases"] == 1)).sum())
        L.append(f"| {c} | {n} | {100.0*n/n_sites:.1f}% | {excl} |")
    L.append("")

    L.append("## Breadth distribution\n")
    L.append("| in N databases | n sites | % | cumulative % (>= N) |")
    L.append("| ---: | ---: | ---: | ---: |")
    for _, r in breadth.iterrows():
        L.append(f"| {int(r.n_databases)} | {int(r.n_sites)} | "
                 f"{r.pct_sites:.1f}% | {r.cumulative_pct:.1f}% |")
    L.append("")
    L.append(f"- **Core** (all {n_db} databases): {core} sites "
             f"({100.0*core/n_sites:.1f}%)")
    L.append(f"- **Dark** (no database): {dark} sites "
             f"({100.0*dark/n_sites:.1f}%)")
    L.append(f"- **Database-exclusive** (exactly one): {uniq} sites "
             f"({100.0*uniq/n_sites:.1f}%)\n")

    L.append("## Combinations (non-empty, by size)\n")
    L.append("| databases | n sites | % |")
    L.append("| --- | ---: | ---: |")
    for _, r in combos[combos.n_sites > 0].iterrows():
        L.append(f"| {r.databases} | {int(r.n_sites)} | {r.pct_sites:.1f}% |")
    empty = combos[combos.n_sites == 0]
    L.append("")
    if len(empty):
        L.append(f"Combinations with zero sites ({len(empty)}): "
                 + ", ".join(f"`{r.databases}`" for _, r in empty.iterrows()))
        L.append("")

    L.append("## Pairwise overlap\n")
    L.append("| A | B | A only | shared | B only | Jaccard | % of A in B | % of B in A |")
    L.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for _, r in pairs.sort_values("jaccard", ascending=False).iterrows():
        L.append(f"| {r.db_a} | {r.db_b} | {int(r.n_a_only)} | "
                 f"{int(r.n_intersection)} | {int(r.n_b_only)} | "
                 f"{r.jaccard:.3f} | {r.pct_of_a_in_b:.1f}% | "
                 f"{r.pct_of_b_in_a:.1f}% |")
    L.append("")

    L.append("## Interpretation notes\n")
    L.append("- Each column is an OR across that resource's cell types, so "
             "columns spanning more cell types have a mechanically wider "
             "footprint. Intersection sizes are not comparable across "
             "databases without accounting for that width.")
    L.append("- Overlap here is agreement about *which cryptic sites are "
             "accessible somewhere*, not agreement about cell types.")
    L.append("- The dark set is the interesting residual: sites called "
             "cryptic that no surveyed resource reports as accessible. "
             "Written to the `_dark_sites.bed` output for follow-up.")

    with open(path, "w") as fh:
        fh.write("\n".join(L) + "\n")


def plot_upset(df, combos, out, top=20):
    """Bar of combination sizes over a dot matrix of membership."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sub = combos[combos.n_sites > 0].head(top).reset_index(drop=True)
    if sub.empty:
        print("nothing to plot: no non-empty combinations")
        return
    cols = list(df.columns)
    nrow, ncol = len(cols), len(sub)

    fig = plt.figure(figsize=(max(4.5, 0.55 * ncol + 2.2), 0.34 * nrow + 3.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[2.4, max(1.0, 0.3 * nrow)],
                          hspace=0.06)
    ax_bar = fig.add_subplot(gs[0])
    ax_dot = fig.add_subplot(gs[1], sharex=ax_bar)

    x = np.arange(ncol)
    ax_bar.bar(x, sub["n_sites"].values, color="#4A6FA5", width=0.62)
    for i, v in enumerate(sub["n_sites"].values):
        ax_bar.text(i, v + max(sub["n_sites"]) * 0.02, str(int(v)),
                    ha="center", va="bottom", fontsize=8, color="#333")
    ax_bar.set_ylabel("sites", fontsize=10)
    ax_bar.set_ylim(0, max(sub["n_sites"]) * 1.18)
    ax_bar.spines[["top", "right"]].set_visible(False)
    ax_bar.tick_params(labelbottom=False)

    for j in range(nrow):
        ax_dot.axhline(j, color="#EEEEEE", lw=8, zorder=0)
    for i, pat in enumerate(sub["pattern"]):
        on = [j for j, ch in enumerate(pat) if ch == "1"]
        ax_dot.scatter([i] * nrow, range(nrow), s=42, color="#D6DBE0", zorder=1)
        if on:
            ax_dot.scatter([i] * len(on), on, s=42, color="#2C3E50", zorder=2)
            if len(on) > 1:
                ax_dot.plot([i, i], [min(on), max(on)], color="#2C3E50",
                            lw=1.6, zorder=2)
    ax_dot.set_yticks(range(nrow))
    ax_dot.set_yticklabels(cols, fontsize=9)
    ax_dot.set_ylim(-0.6, nrow - 0.4)
    ax_dot.set_xlim(-0.6, ncol - 0.4)
    ax_dot.set_xticks([])
    ax_dot.invert_yaxis()
    for s in ax_dot.spines.values():
        s.set_visible(False)

    for ext in ("svg", "png"):
        fig.savefig(f"{out}_upset.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}_upset.svg / .png")


# ----------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Cross-database overlap report for a binary site matrix.")
    ap.add_argument("--matrix",
                    default=__import__("os").environ.get("MASTER_MATRIX"),
                    help="binary matrix TSV, sites x databases "
                         "(env: MASTER_MATRIX; default OVERLAP_MATRIX_DIR/master_matrix.tsv)")
    ap.add_argument("--outdir", default="overlap_report")
    ap.add_argument("--prefix", default=None,
                    help="output filename prefix (default: matrix basename)")
    ap.add_argument("--binarize", type=float, default=None,
                    help="threshold a continuous matrix at this value")
    ap.add_argument("--plot", action="store_true", help="draw the UpSet figure")
    ap.add_argument("--top", type=int, default=20,
                    help="max combinations to draw (default 20)")
    ap.add_argument("--annotate", action="store_true",
                    help="run HOMER annotatePeaks.pl on the intersecting (non-dark) "
                         "set (needs --genome and HOMER on PATH)")
    ap.add_argument("--genome", default="hg19",
                    help="genome for annotatePeaks (default hg19)")
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    if not a.matrix:
        mm = os.path.join(os.environ.get("OVERLAP_MATRIX_DIR", ""), "master_matrix.tsv")
        a.matrix = mm if os.path.isfile(mm) else None
    if not a.matrix:
        ap.error("need --matrix (or MASTER_MATRIX / OVERLAP_MATRIX_DIR in env)")
    prefix = a.prefix or os.path.basename(a.matrix).replace("_matrix.tsv", "") \
                                                   .replace(".tsv", "")
    p = os.path.join(a.outdir, prefix)

    df = load_matrix(a.matrix, a.binarize)
    n_sites, n_db = df.shape
    print(f"{a.matrix}: {n_sites} sites x {n_db} databases "
          f"({', '.join(df.columns)})")

    per_site = per_site_table(df)
    breadth = breadth_table(per_site, n_db)
    combos = combination_table(df, per_site)
    pairs = pairwise_table(df)

    per_site.to_csv(f"{p}_per_site.tsv", sep="\t")
    combos.to_csv(f"{p}_combinations.tsv", sep="\t", index=False)
    pairs.to_csv(f"{p}_pairwise.tsv", sep="\t", index=False)
    write_report(f"{p}_report.md", df, per_site, breadth, combos, pairs, a.matrix)

    core_ids = per_site.index[per_site["n_databases"] == n_db]
    dark_ids = per_site.index[per_site["n_databases"] == 0]
    n_core = ids_to_bed(core_ids, f"{p}_core_sites.bed")
    n_dark = ids_to_bed(dark_ids, f"{p}_dark_sites.bed")

    # per-database "intersecting" BEDs: peaks accessible in each database
    for col in df.columns:
        col_ids = df.index[df[col] == 1]
        ids_to_bed(col_ids, f"{p}_{col}_sites.bed")
    # the intersecting set (accessible in >=1 database) — the annotation target
    inter_ids = per_site.index[per_site["n_databases"] >= 1]
    inter_bed = f"{p}_intersecting_sites.bed"
    n_inter = ids_to_bed(inter_ids, inter_bed)
    print(f"wrote per-database _<db>_sites.bed and {p}_intersecting_sites.bed "
          f"({n_inter} peaks in >=1 database)")

    # optional annotation of the intersecting peaks (HOMER)
    if a.annotate and n_inter > 0:
        anno_out = f"{p}_intersecting_annotation.tsv"
        try:
            with open(anno_out, "w") as fh:
                subprocess.run(["annotatePeaks.pl", inter_bed, a.genome],
                               stdout=fh, check=True)
            print(f"wrote {anno_out} (annotatePeaks.pl, {a.genome})")
        except (subprocess.CalledProcessError, FileNotFoundError) as e:
            print(f"[warn] annotatePeaks failed ({e}); "
                  f"is HOMER loaded and {a.genome} configured?")

    for k, r in breadth.iterrows():
        print(f"  in {int(r.n_databases)} databases: {int(r.n_sites):>4} sites "
              f"({r.pct_sites:.1f}%)")
    print(f"wrote {p}_per_site.tsv, {p}_combinations.tsv, {p}_pairwise.tsv, "
          f"{p}_report.md")
    print(f"wrote {p}_core_sites.bed ({n_core}) and {p}_dark_sites.bed ({n_dark})")

    if a.plot:
        plot_upset(df, combos, p, top=a.top)


if __name__ == "__main__":
    main()
