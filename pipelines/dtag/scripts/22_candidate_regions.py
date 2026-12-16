#!/usr/bin/env python3
"""
22_candidate_regions.py — pick a small, data-driven set of candidate regions to
                          eyeball in a genome browser (St. Jude private browser),
                          emitted as a clean BED3.

This is the DEFAULT product of step 22. It replaces the old hardcoded loci list:
rather than guessing interesting regions up front, it surfaces the strongest
redistribution loci from THIS run so they can be inspected and hand-curated in
the browser, decoupled from any pyGenomeTracks parameter tuning.

Sources (per clone), both already carrying normalised `log2FC` / `pvalue`:
  - BCL11A : 10_bcl11a_annotation/{clone}_bcl11a_lfc_at_wt_gata1_peaks.tsv
            coordinates are the WT GATA1 peak (gata1_chr/start/end); log2FC is the
            BCL11A change there — i.e. the GATA1-anchored antagonism loci.
  - ATAC   : 07_atac_annotation/{clone}_da_peaks_annotated_with_stats.tsv
            HOMER annotatePeaks coords (Chr/Start/End) + log2FC/pvalue.

Four categories are ranked independently by |log2FC| (after a |log2FC|>=lfc and
pvalue<=pval filter): bcl11a_gained, bcl11a_lost, atac_gained, atac_lost. We then
round-robin across categories (balanced), pad each peak to a fixed viewing window
clamped to the chromosome, greedily drop windows that overlap an already-accepted
one, and cap at N.

Outputs (in --outdir):
  candidate_regions.bed            BED3 (chr, start, end) — the deliverable
  candidate_regions.annotated.bed  + label, source_set, clone, log2FC, orig coords

Never hard-fails the pipeline: if no candidates can be derived (e.g. a schema this
selector cannot read), it writes empty files, warns loudly, and exits 0.
"""
import argparse
import os
import sys

import pandas as pd


def log(msg):
    print(f"[22_candidate_regions] {msg}", file=sys.stderr)


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--run-dir", required=True)
    p.add_argument("--chrom-sizes", required=True)
    p.add_argument("--clones", default="6f8 7c4")
    p.add_argument("--window", type=int, default=25000,
                   help="half-window (bp) padded either side of each peak centre")
    p.add_argument("--n", type=int, default=10, help="max candidate regions")
    p.add_argument("--lfc-thresh", type=float, default=1.0)
    p.add_argument("--pval-thresh", type=float, default=0.05)
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def find_col(df, exact_names, suffix):
    """First column matching (case-insensitive) an exact name, else one ending
    in `suffix` (handles both 'Start' and 'gata1_start' style layouts)."""
    lower = {c.lower(): c for c in df.columns}
    for name in exact_names:
        if name in lower:
            return lower[name]
    for c in df.columns:
        if c.lower().endswith(suffix):
            return c
    return None


def find_stat_col(df, kind):
    """Locate the log2FC / pvalue column. Both upstream files normalise these to
    'log2FC' and 'pvalue', with tolerant fallbacks."""
    lower = {c.lower(): c for c in df.columns}
    if kind == "lfc":
        for exact in ("log2fc", "log2foldchange"):
            if exact in lower:
                return lower[exact]
        for c in df.columns:
            cl = c.lower()
            if "cmd=" in cl:
                continue
            if (("log2" in cl and "fold" in cl) or cl == "lfc"
                    or "log2fc" in cl or "logfc" in cl):
                return c
    else:  # pvalue (raw p, not padj — consistent with the rest of the pipeline)
        for exact in ("pvalue", "p-value", "p.value", "pval", "p_value"):
            if exact in lower:
                return lower[exact]
        for c in df.columns:
            cl = c.lower()
            if cl.startswith("p") and "adj" not in cl and ("val" in cl or cl == "p"):
                return c
    return None


def load_source(path, assay, clone, lfc_thresh, pval_thresh):
    """Return a DataFrame of significant peaks with columns:
    chr, start, end, log2FC, abs_lfc, category, source_set, clone."""
    if not os.path.isfile(path):
        log(f"source missing, skipping: {assay}/{clone} -> {path}")
        return None
    try:
        df = pd.read_csv(path, sep="\t", low_memory=False)
    except Exception as e:  # noqa: BLE001 - report and skip, never abort
        log(f"could not read {path}: {e}")
        return None
    if df.empty:
        log(f"source empty, skipping: {assay}/{clone}")
        return None

    chr_c = find_col(df, ("chr", "chrom", "chromosome", "seqnames"), "_chr")
    sta_c = find_col(df, ("start",), "_start")
    end_c = find_col(df, ("end", "stop"), "_end")
    lfc_c = find_stat_col(df, "lfc")
    pv_c = find_stat_col(df, "pvalue")
    if not all([chr_c, sta_c, end_c, lfc_c]):
        log(f"{assay}/{clone}: could not detect coord/log2FC columns "
            f"(chr={chr_c} start={sta_c} end={end_c} lfc={lfc_c}); skipping")
        return None

    keep = [chr_c, sta_c, end_c, lfc_c] + ([pv_c] if pv_c else [])
    sub = df[keep].copy()
    sub.columns = ["chr", "start", "end", "log2FC"] + (["pvalue"] if pv_c else [])
    sub["start"] = pd.to_numeric(sub["start"], errors="coerce")
    sub["end"] = pd.to_numeric(sub["end"], errors="coerce")
    sub["log2FC"] = pd.to_numeric(sub["log2FC"], errors="coerce")
    sub = sub.dropna(subset=["chr", "start", "end", "log2FC"])
    if pv_c:
        sub["pvalue"] = pd.to_numeric(sub["pvalue"], errors="coerce")
        sub = sub[sub["pvalue"].notna() & (sub["pvalue"] <= pval_thresh)]
    sub = sub[sub["log2FC"].abs() >= lfc_thresh]
    if sub.empty:
        log(f"{assay}/{clone}: no peaks pass |log2FC|>={lfc_thresh}"
            + (f" & p<={pval_thresh}" if pv_c else "") + "; skipping")
        return None

    sub["start"] = sub["start"].astype(int)
    sub["end"] = sub["end"].astype(int)
    sub["abs_lfc"] = sub["log2FC"].abs()
    sub["direction"] = sub["log2FC"].apply(lambda v: "gained" if v > 0 else "lost")
    sub["category"] = assay + "_" + sub["direction"]
    sub["source_set"] = assay
    sub["clone"] = clone
    return sub


def load_chrom_sizes(path):
    sizes = {}
    if os.path.isfile(path):
        with open(path) as fh:
            for line in fh:
                parts = line.split()
                if len(parts) >= 2 and parts[1].isdigit():
                    sizes[parts[0]] = int(parts[1])
    else:
        log(f"chrom.sizes not found ({path}); windows will not be clamped")
    return sizes


def chrom_key(c):
    """Natural-ish chromosome sort key: chr1..chr22, chrX, chrY, chrM, then rest."""
    base = c[3:] if c.lower().startswith("chr") else c
    order = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    if base.isdigit():
        return (0, int(base), c)
    if base.upper() in order:
        return (0, order[base.upper()], c)
    return (1, 0, c)


def main():
    a = parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    clones = a.clones.split()
    sizes = load_chrom_sizes(a.chrom_sizes)

    # ── Gather ranked records per category ────────────────────────────────────
    frames = []
    for clone in clones:
        for assay, rel in (
            ("bcl11a", f"10_bcl11a_annotation/{clone}_bcl11a_lfc_at_wt_gata1_peaks.tsv"),
            ("atac",   f"07_atac_annotation/{clone}_da_peaks_annotated_with_stats.tsv"),
        ):
            df = load_source(os.path.join(a.run_dir, rel), assay, clone,
                             a.lfc_thresh, a.pval_thresh)
            if df is not None:
                frames.append(df)

    categories = ["bcl11a_gained", "bcl11a_lost", "atac_gained", "atac_lost"]
    bed3 = os.path.join(a.outdir, "candidate_regions.bed")
    annot = os.path.join(a.outdir, "candidate_regions.annotated.bed")

    if not frames:
        log("WARNING: no usable source tables found — writing EMPTY candidate BED. "
            "Check that steps 07/10 ran and that their TSV schemas are readable.")
        with open(bed3, "w") as fh:
            fh.write("")
        with open(annot, "w") as fh:
            fh.write("# no candidate regions derived (no readable source tables)\n")
        return

    pool = pd.concat(frames, ignore_index=True)
    # Per-category rank lists (highest |log2FC| first)
    ranked = {
        cat: pool[pool["category"] == cat]
        .sort_values("abs_lfc", ascending=False)
        .to_dict("records")
        for cat in categories
    }

    # ── Round-robin across categories, pad + clamp, greedy overlap-dedup ───────
    accepted = []  # list of dicts with padded window + provenance
    idx = {cat: 0 for cat in categories}
    counters = {cat: 0 for cat in categories}

    def overlaps(chrom, ws, we):
        for r in accepted:
            if r["chr"] == chrom and ws < r["end"] and we > r["start"]:
                return True
        return False

    exhausted = False
    while len(accepted) < a.n and not exhausted:
        progressed = False
        for cat in categories:
            if len(accepted) >= a.n:
                break
            while idx[cat] < len(ranked[cat]):
                rec = ranked[cat][idx[cat]]
                idx[cat] += 1
                progressed = True
                chrom = str(rec["chr"])
                centre = (int(rec["start"]) + int(rec["end"])) // 2
                ws = max(0, centre - a.window)
                we = centre + a.window
                if chrom in sizes:
                    we = min(sizes[chrom], we)
                if we <= ws or overlaps(chrom, ws, we):
                    continue  # skip degenerate / overlapping; try next in category
                counters[cat] += 1
                accepted.append({
                    "chr": chrom, "start": ws, "end": we,
                    "label": f"{rec['clone']}_{cat}_{counters[cat]}",
                    "source_set": rec["source_set"], "clone": rec["clone"],
                    "log2FC": round(float(rec["log2FC"]), 4),
                    "orig_start": int(rec["start"]), "orig_end": int(rec["end"]),
                })
                break  # one pick per category per round → balanced
        if not progressed:
            exhausted = True

    accepted.sort(key=lambda r: (chrom_key(r["chr"]), r["start"]))

    with open(bed3, "w") as fh:
        for r in accepted:
            fh.write(f"{r['chr']}\t{r['start']}\t{r['end']}\n")

    with open(annot, "w") as fh:
        fh.write("#chr\tstart\tend\tlabel\tsource_set\tclone\tlog2FC\torig_start\torig_end\n")
        for r in accepted:
            fh.write("\t".join(str(r[k]) for k in (
                "chr", "start", "end", "label", "source_set", "clone",
                "log2FC", "orig_start", "orig_end")) + "\n")

    per_cat = ", ".join(f"{c}={counters[c]}" for c in categories)
    log(f"selected {len(accepted)} candidate regions ({per_cat})")
    log(f"wrote {bed3}")
    log(f"wrote {annot}")


if __name__ == "__main__":
    main()
