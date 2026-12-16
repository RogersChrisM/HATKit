#!/usr/bin/env python3
"""
21_stats_tests.py — formal tests for the per-subclass LFC distributions behind
                    Fig 4 (BCL11A) and Fig 5 (NF-YA).

For each assay × clone × subclass (with n >= min_n):
  - Mann-Whitney U vs a reference subclass (default: atac_only), two-sided
  - Wilcoxon signed-rank vs 0 (is the subclass shifted from no-change?)
p-values are Benjamini-Hochberg corrected within each assay. Results are written
as tidy tables; these are reported as descriptive support, not as assertions of
mechanism.

Usage:
    python 21_stats_tests.py \\
        --bcl11a-6f8 <10_.../6f8_bcl11a_lfc_at_wt_gata1_peaks.tsv> \\
        --bcl11a-7c4 <10_.../7c4_bcl11a_lfc_at_wt_gata1_peaks.tsv> \\
        --nfya-6f8   <13_.../6f8_nfya_subclass_annotated.tsv> \\
        --nfya-7c4   <13_.../7c4_nfya_subclass_annotated.tsv> \\
        --reference-subclass atac_only --min-n 5 --outdir <output_dir>

Outputs:
    bcl11a_subclass_stats.tsv
    nfya_subclass_stats.tsv
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

SUBCLASS_ORDER = [
    "gata1_only", "bcl11a_gata1", "bcl11a_gata1_nfya", "gata1_nfya",
    "bcl11a_only", "bcl11a_nfya", "nfya_only", "atac_only",
]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--bcl11a-6f8", required=True)
    p.add_argument("--bcl11a-7c4", required=True)
    p.add_argument("--nfya-6f8",   default=None)  # optional: NF-YA skipped thesis-wide
    p.add_argument("--nfya-7c4",   default=None)
    p.add_argument("--reference-subclass", default="atac_only")
    p.add_argument("--min-n", type=int, default=5)
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def bh_correct(pvals):
    """Benjamini-Hochberg FDR. Returns array aligned to input; NaNs pass through."""
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan, dtype=float)
    ok = ~np.isnan(p)
    m = ok.sum()
    if m == 0:
        return out
    idx = np.where(ok)[0]
    order = idx[np.argsort(p[idx])]
    ranked = p[order]
    q = ranked * m / (np.arange(1, m + 1))
    # enforce monotonicity from the largest rank down
    q = np.minimum.accumulate(q[::-1])[::-1]
    out[order] = np.clip(q, 0, 1)
    return out


def load_subclass_lfc(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", low_memory=False)
    df.columns = [str(c).strip() for c in df.columns]
    if "subclass" not in df.columns:
        raise ValueError(f"{path}: no 'subclass' column")
    lfc_col = "log2FC" if "log2FC" in df.columns else next(
        (c for c in df.columns if "cmd=" not in c.lower() and ("log2" in c.lower() or "logfc" in c.lower() or c.lower() == "lfc")), None)
    if lfc_col is None:
        raise ValueError(f"{path}: no log2FC column")
    out = df[["subclass", lfc_col]].rename(columns={lfc_col: "log2FC"})
    out["log2FC"] = pd.to_numeric(out["log2FC"], errors="coerce")
    return out.dropna(subset=["log2FC"])


def test_assay(paths: dict, assay: str, ref_sc: str, min_n: int) -> pd.DataFrame:
    rows = []
    for clone, path in paths.items():
        try:
            df = load_subclass_lfc(path)
        except Exception as e:
            print(f"[WARN] {assay} {clone}: {e}", file=sys.stderr)
            continue
        ref_vals = df.loc[df["subclass"] == ref_sc, "log2FC"].values
        for sc in SUBCLASS_ORDER:
            vals = df.loc[df["subclass"] == sc, "log2FC"].values
            n = len(vals)
            row = {"assay": assay, "clone": clone, "subclass": sc, "n": n,
                   "median_lfc": np.median(vals) if n else np.nan,
                   "ref_subclass": ref_sc, "mwu_p": np.nan, "wilcox_p": np.nan}
            if n >= min_n:
                # vs 0
                try:
                    _, row["wilcox_p"] = stats.wilcoxon(vals)
                except ValueError:
                    row["wilcox_p"] = np.nan
                # vs reference subclass (skip self-comparison)
                if sc != ref_sc and len(ref_vals) >= min_n:
                    try:
                        _, row["mwu_p"] = stats.mannwhitneyu(
                            vals, ref_vals, alternative="two-sided")
                    except ValueError:
                        row["mwu_p"] = np.nan
            rows.append(row)
    res = pd.DataFrame(rows)
    if not res.empty:
        res["mwu_p_bh"] = bh_correct(res["mwu_p"].values)
        res["wilcox_p_bh"] = bh_correct(res["wilcox_p"].values)
    return res


def main():
    args = parse_args()
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)

    bcl = test_assay({"6F8": args.bcl11a_6f8, "7C4": args.bcl11a_7c4},
                     "BCL11A", args.reference_subclass, args.min_n)
    bcl.to_csv(outdir / "bcl11a_subclass_stats.tsv", sep="\t", index=False)

    # NF-YA is skipped pipeline-wide; only run its test if both files were passed.
    if args.nfya_6f8 and args.nfya_7c4:
        nfy = test_assay({"6F8": args.nfya_6f8, "7C4": args.nfya_7c4},
                         "NFYA", args.reference_subclass, args.min_n)
        nfy.to_csv(outdir / "nfya_subclass_stats.tsv", sep="\t", index=False)
    else:
        print("[INFO] 21_stats_tests: NF-YA inputs not provided -- BCL11A only")

    print("[INFO] 21_stats_tests: done")


if __name__ == "__main__":
    main()
