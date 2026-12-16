#!/usr/bin/env python3
"""
15_annotation_summary.py — genomic distribution summary (per assay & per subclass)

Summarizes where peaks fall in the genome, from the HOMER annotations produced by
step 01 and the co-occupancy subclasses from step 04. Three baseline views:

  1. Genomic feature distribution per assay (promoter / UTR / exon / intron / TTS
     / non-coding / intergenic), as a stacked bar.
  2. Distance-to-TSS distribution per assay (|distance| binned), as a stacked bar.
  3. Genomic feature distribution per co-occupancy subclass — each subclass peak
     inherits its ATAC peak's HOMER annotation (subclasses are subsets of the ATAC
     consensus set), assigned by interval lookup.

No new tools: reads step 01 / step 04 outputs and writes tables + matplotlib
figures (matplotlib only — no seaborn, to stay version-robust).

Inputs (env): RUN_DIR
    ${RUN_DIR}/01_annotations/<assay>_homer_annotation.txt
    ${RUN_DIR}/04_subclasses/<subclass>.bed

Outputs -> ${RUN_DIR}/15_annotation_summary/
    per_assay_feature_distribution.tsv
    per_assay_tss_distance.tsv
    per_subclass_feature_distribution.tsv
    feature_distribution_by_assay.png/.svg
    tss_distance_by_assay.png/.svg
    feature_distribution_by_subclass.png/.svg

Depends on: 01_peak_annotation, 04_cooccupancy_intersections
First version: 2026-06-25
"""

import os
import logging
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

logging.basicConfig(
    level=logging.DEBUG if os.environ.get("VERBOSE", "false") == "true" else logging.INFO,
    format="[%(asctime)s] [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%dT%H:%M:%S",
)
log = logging.getLogger(__name__)

RUN_DIR      = Path(os.environ["RUN_DIR"])
ANNOT_DIR    = RUN_DIR / "01_annotations"
SUBCLASS_DIR = RUN_DIR / "04_subclasses"
OUT_DIR      = RUN_DIR / "15_annotation_summary"
OUT_DIR.mkdir(parents=True, exist_ok=True)

ASSAYS = ["ATAC", "BCL11A", "GATA1", "NFY"]

SUBCLASS_ORDER = [
    "bcl11a_only", "gata1_only", "nfya_only",
    "bcl11a_gata1", "bcl11a_nfya", "gata1_nfya",
    "bcl11a_gata1_nfya",
]

# 4-class NF-YA-EXCLUSIVE set (PRIMARY for Ch3 — matches 05/05b/fig1/fig3 and the
# prose). This is the set used for the per-subclass feature distribution and
# Table 3.1; it INCLUDES atac_only (Accessible-only), which the 8-class inclusive
# SUBCLASS_ORDER above omits. atac_only peaks are themselves ATAC peaks, so their
# midpoint interval-lookup self-assigns to their own ATAC HOMER annotation, which
# is exactly the intended "accessible-only" feature composition.
SUBCLASS_ORDER_4CLASS = ["bcl11a_gata1", "bcl11a_only", "gata1_only", "atac_only"]
SUBCLASS_4CLASS_LABELS = {
    "bcl11a_gata1": "Co-localized",
    "bcl11a_only":  "BCL11A-only",
    "gata1_only":   "GATA1-only",
    "atac_only":    "Accessible-only",
}

# Canonical genomic-feature categories + display order + colors
FEATURE_ORDER = ["Promoter-TSS", "5'UTR", "Exon", "Intron", "3'UTR",
                 "TTS", "Non-coding", "Intergenic", "Other"]
FEATURE_COLORS = {
    "Promoter-TSS": "#d6604d", "5'UTR": "#f4a582", "Exon": "#fddbc7",
    "Intron":       "#92c5de", "3'UTR": "#4393c3", "TTS": "#2166ac",
    "Non-coding":   "#999999", "Intergenic": "#dddddd", "Other": "#444444",
}

TSS_BIN_ORDER = ["<=1kb", "1-10kb", "10-100kb", ">100kb"]
TSS_BIN_COLORS = {"<=1kb": "#2166ac", "1-10kb": "#67a9cf",
                  "10-100kb": "#d1e5f0", ">100kb": "#f7f7f7"}


def normalize_feature(raw):
    """Map a HOMER 'Annotation' field to a canonical category."""
    if not isinstance(raw, str) or not raw.strip():
        return "Other"
    head = raw.split(" (")[0].strip().lower()
    if head.startswith("promoter"):                              return "Promoter-TSS"
    if head.startswith("5' utr") or head.startswith("5'utr"):    return "5'UTR"
    if head.startswith("3' utr") or head.startswith("3'utr"):    return "3'UTR"
    if head.startswith("exon"):                                  return "Exon"
    if head.startswith("intron"):                                return "Intron"
    if head.startswith("tts"):                                   return "TTS"
    if head.startswith("non-coding"):                            return "Non-coding"
    if head.startswith("intergenic"):                            return "Intergenic"
    return "Other"


def tss_bin(d):
    a = abs(d)
    if a <= 1000:    return "<=1kb"
    if a <= 10000:   return "1-10kb"
    if a <= 100000:  return "10-100kb"
    return ">100kb"


def read_homer_annotation(path):
    """Read a HOMER annotatePeaks.pl output; return DataFrame with
    chr, start, end, feature (canonical), dist_tss (float)."""
    df = pd.read_csv(path, sep="\t", header=0, dtype=str)
    cols = list(df.columns)

    def col_by_name(name, pos):
        return name if name in cols else cols[pos]

    chr_c   = col_by_name("Chr", 1)
    start_c = col_by_name("Start", 2)
    end_c   = col_by_name("End", 3)
    annot_c = col_by_name("Annotation", 7)
    dist_c  = col_by_name("Distance to TSS", 9)

    out = pd.DataFrame({
        "chr":     df[chr_c].astype(str),
        "start":   pd.to_numeric(df[start_c], errors="coerce"),
        "end":     pd.to_numeric(df[end_c], errors="coerce"),
        "feature": df[annot_c].map(normalize_feature),
        "dist_tss": pd.to_numeric(df[dist_c], errors="coerce"),
    }).dropna(subset=["start", "end"]).reset_index(drop=True)
    out["start"] = out["start"].astype(int)
    out["end"]   = out["end"].astype(int)
    return out


# ---------------------------------------------------------------------------
# 1 + 2: per-assay feature distribution and TSS-distance distribution
# ---------------------------------------------------------------------------
assay_annot = {}    # assay -> annotation DataFrame (reused by the subclass step)
feature_rows = []
tss_rows = []

for assay in ASSAYS:
    path = ANNOT_DIR / f"{assay.lower()}_homer_annotation.txt"
    if not path.exists():
        log.warning("Annotation not found for %s: %s — skipping", assay, path)
        continue
    log.info("Reading HOMER annotation: %s", assay)
    ann = read_homer_annotation(path)
    assay_annot[assay] = ann

    fc = ann["feature"].value_counts()
    total = int(fc.sum())
    for feat in FEATURE_ORDER:
        n = int(fc.get(feat, 0))
        feature_rows.append({"assay": assay, "feature": feat, "count": n,
                             "pct": round(100 * n / total, 3) if total else 0.0})

    tb = ann["dist_tss"].dropna().map(tss_bin).value_counts()
    ttotal = int(tb.sum())
    for b in TSS_BIN_ORDER:
        n = int(tb.get(b, 0))
        tss_rows.append({"assay": assay, "tss_bin": b, "count": n,
                         "pct": round(100 * n / ttotal, 3) if ttotal else 0.0})

if not assay_annot:
    log.error("No HOMER annotation files found in %s — did step 01 run?", ANNOT_DIR)
    raise SystemExit(1)

feat_df = pd.DataFrame(feature_rows)
feat_df.to_csv(OUT_DIR / "per_assay_feature_distribution.tsv", sep="\t", index=False)
tss_df = pd.DataFrame(tss_rows)
tss_df.to_csv(OUT_DIR / "per_assay_tss_distance.tsv", sep="\t", index=False)
log.info("Wrote per-assay tables")

# ---------------------------------------------------------------------------
# 3: per-subclass feature distribution (subclass peaks inherit ATAC annotation)
# ---------------------------------------------------------------------------
subclass_rows = []
atac_ann = assay_annot.get("ATAC")
if atac_ann is None:
    log.warning("No ATAC annotation — skipping per-subclass feature distribution")
else:
    # Per-chrom sorted ATAC intervals + category, for midpoint interval lookup.
    atac_by_chrom = {}
    for chrom, g in atac_ann.sort_values("start").groupby("chr"):
        atac_by_chrom[chrom] = (g["start"].values, g["end"].values, g["feature"].values)

    def assign_feature(bins_df):
        feats = np.full(len(bins_df), "Unassigned", dtype=object)
        mids = (bins_df["start"].values + bins_df["end"].values) // 2
        for chrom, pos in bins_df.groupby("chr").indices.items():
            if chrom not in atac_by_chrom:
                continue
            starts, ends, cats = atac_by_chrom[chrom]
            m = mids[pos]
            out = np.full(len(m), "Unassigned", dtype=object)
            idx = np.searchsorted(starts, m, side="right") - 1   # largest start <= m
            vi = np.where(idx >= 0)[0]
            cand = idx[vi]
            inside = m[vi] < ends[cand]                          # midpoint within [start, end)
            ok = vi[inside]
            out[ok] = cats[cand[inside]]
            feats[pos] = out
        return feats

    for sc in SUBCLASS_ORDER_4CLASS:
        bed = SUBCLASS_DIR / f"{sc}.bed"
        if not bed.exists():
            log.warning("Subclass BED not found: %s — skipping", bed)
            continue
        b = pd.read_csv(bed, sep="\t", header=None, comment="#",
                        usecols=[0, 1, 2], names=["chr", "start", "end"])
        if b.empty:
            log.warning("Subclass %s is empty — skipping", sc)
            continue
        b["feature"] = assign_feature(b)
        fc = b["feature"].value_counts()
        total = int(len(b))
        for feat in FEATURE_ORDER:
            n = int(fc.get(feat, 0))
            subclass_rows.append({"subclass": sc, "feature": feat, "count": n,
                                  "pct": round(100 * n / total, 3) if total else 0.0})
        unassigned = int(fc.get("Unassigned", 0))
        if unassigned:
            frac = 100.0 * unassigned / total if total else 0.0
            # atac_only peaks ARE ATAC peaks and should self-assign exactly; a
            # non-trivial unassigned fraction there signals a coordinate mismatch
            # between atac_only.bed and the ATAC annotation, which would
            # under-count the Accessible-only column. Surface it loudly.
            if sc == "atac_only" and frac > 1.0:
                log.warning("  atac_only: %d/%d peaks (%.1f%%) unassigned — expected ~0 "
                            "(atac_only peaks are ATAC peaks). Check coordinate match "
                            "between 04_subclasses/atac_only.bed and the ATAC annotation.",
                            unassigned, total, frac)
            elif frac > 1.0:
                log.warning("  %s: %d/%d peaks (%.1f%%) unassigned to an ATAC annotation",
                            sc, unassigned, total, frac)
            else:
                log.debug("  %s: %d peaks unassigned to an ATAC annotation", sc, unassigned)

if subclass_rows:
    sub_df = pd.DataFrame(subclass_rows)
    sub_df.to_csv(OUT_DIR / "per_subclass_feature_distribution.tsv", sep="\t", index=False)
    log.info("Wrote per-subclass feature distribution")
else:
    sub_df = None

# ---------------------------------------------------------------------------
# Figures (matplotlib only; wrapped so a plot error can't discard the tables)
# ---------------------------------------------------------------------------
def stacked_bar(pivot, order_rows, order_segs, colors, ylabel, title, out_name):
    fig, ax = plt.subplots(figsize=(max(6, 1.2 * len(order_rows)), 5))
    x = np.arange(len(order_rows))
    bottom = np.zeros(len(order_rows))
    for seg in order_segs:
        vals = np.array(
            [pivot.loc[r, seg] if (r in pivot.index and seg in pivot.columns) else 0.0
             for r in order_rows], dtype=float)
        ax.bar(x, vals, bottom=bottom, label=seg, color=colors.get(seg, "#888888"),
               edgecolor="white", linewidth=0.4)
        bottom += vals
    ax.set_xticks(x)
    ax.set_xticklabels(order_rows, rotation=30, ha="right", fontsize=9)
    ax.set_ylabel(ylabel, fontsize=11)
    ax.set_title(title, fontsize=12)
    ax.set_ylim(0, 100)
    ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(OUT_DIR / f"{out_name}.{ext}", dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("  Saved: %s", out_name)


try:
    present_assays = [a for a in ASSAYS if a in assay_annot]

    stacked_bar(feat_df.pivot(index="assay", columns="feature", values="pct"),
                present_assays, FEATURE_ORDER, FEATURE_COLORS,
                "Percent of peaks", "Genomic feature distribution by assay\nWT HUDEP2",
                "feature_distribution_by_assay")

    stacked_bar(tss_df.pivot(index="assay", columns="tss_bin", values="pct"),
                present_assays, TSS_BIN_ORDER, TSS_BIN_COLORS,
                "Percent of peaks", "Distance to nearest TSS by assay\nWT HUDEP2",
                "tss_distance_by_assay")

    if sub_df is not None:
        present_sc = [s for s in SUBCLASS_ORDER_4CLASS if s in set(sub_df["subclass"])]
        stacked_bar(sub_df.pivot(index="subclass", columns="feature", values="pct"),
                    present_sc, FEATURE_ORDER, FEATURE_COLORS,
                    "Percent of peaks", "Genomic feature distribution by subclass\nWT HUDEP2",
                    "feature_distribution_by_subclass")
except Exception as e:
    log.warning("Plotting failed (%s: %s) — data tables were still written",
                type(e).__name__, e)

log.info("15_annotation_summary: complete. Outputs in: %s", OUT_DIR)
