#!/usr/bin/env python3
"""
18_chromatin_context.py
Annotate the canonical KO-gained set (step 17) with WT chromatin context:
  (a) ChromHMM state — 10-state and 25-state models — dominant state per peak
  (b) WT histone-mark overlap flags — narrowPeak calls, collapsed across the
      multiple runs that share a core mark name (H3K4me1, H3K27ac, ...)

Overlap-based (not bigWig signal) to match the cryptic-paper methodology, where
mark association is peak overlap and aggregate enrichment uses the GC+length-
matched shuffle null (slop_sweep_shuffle_v2.sh, wired in as step 20). This step
ALSO writes one collapsed consensus BED per mark to <OUT>/marks_collapsed/, which
step 20 consumes as its MARKDIR so enrichment runs on the same collapsed marks.

KO-only: all context is the WT reference vs the KO-gained set. Nothing here
touches miniAID.

Inputs (env via pipeline.config):
    GAINED_SET            gained_set.bed from step 17 (default: ${RUN_DIR}/17_gained_set/gained_set.bed)
    CHROMHMM_10_BED, CHROMHMM_10_ANNOT
    CHROMHMM_25_BED, CHROMHMM_25_ANNOT
    MARKDIR              dir of WT mark narrowPeak files
    MARK_PATTERN         glob (default *.rmdup.uq.rmchrM_peaks.rmblck.narrowPeak)
    MARK_NAME_REGEX      regex whose first match in a basename is the core mark
    MARK_FLAG_EXT        bp slop for the per-peak overlap flag (default 0)
    HG19_CHROM_SIZES     for slop

Outputs (to STEP_OUT_DIR):
    chromHMM_by_peak.tsv     peakID + state/label/frac for 10- and 25-state
    marks_by_peak.tsv        peakID + one 0/1 column per collapsed mark
    mark_collapse_manifest.tsv   file -> core mark (REVIEW THIS)
    marks_collapsed/<mark>.bed   union-consensus BED per mark (input to step 20)
"""

import os
import re
import glob
import subprocess
import tempfile

import numpy as np
import pandas as pd

from utils import check_bedtools

# ── Paths / params ────────────────────────────────────────────────────────────
RUN_DIR = os.environ.get("RUN_DIR", ".")
OUT = os.environ.get(
    "STEP_OUT_DIR",
    os.path.join(RUN_DIR, os.path.basename(os.path.abspath(__file__)).replace(".py", "")),
)
os.makedirs(OUT, exist_ok=True)

GAINED_SET = os.environ.get(
    "GAINED_SET", os.path.join(RUN_DIR, "17_gained_set", "gained_set.bed"))

CHROMHMM = {
    "10": (os.environ.get("CHROMHMM_10_BED", ""), os.environ.get("CHROMHMM_10_ANNOT", "")),
    "25": (os.environ.get("CHROMHMM_25_BED", ""), os.environ.get("CHROMHMM_25_ANNOT", "")),
}

MARKDIR      = os.environ.get("MARKDIR", "")
MARK_PATTERN = os.environ.get("MARK_PATTERN", "*.rmdup.uq.rmchrM_peaks.rmblck.narrowPeak")
# First regex match in a basename = the core mark. Default covers common histone
# marks + a few factors; REVIEW the manifest and override MARK_NAME_REGEX if a
# file lands in the wrong group or is dropped as UNMATCHED.
MARK_NAME_REGEX = os.environ.get(
    "MARK_NAME_REGEX",
    r"(H[1-4]K[0-9]+(?:me[0-9]|ac)|H2A[._]?Z|H3K56ac|CTCF|EP300|P300|POLR2A|RAD21|input|IgG)",
)
MARK_FLAG_EXT  = int(os.environ.get("MARK_FLAG_EXT", "0"))
CHROM_SIZES    = os.environ.get("HG19_CHROM_SIZES", os.path.join(os.path.expanduser("~"), "hg19.chrom.sizes"))


def _run(cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        raise RuntimeError(f"command failed: {' '.join(cmd)}\n{r.stderr}")
    return r.stdout


def _sort_bed(path, out):
    with open(out, "w") as fh:
        subprocess.run(["sort", "-k1,1", "-k2,2n", path], stdout=fh, check=True)
    return out


# ── ChromHMM ──────────────────────────────────────────────────────────────────
def load_annot(path):
    """
    chromHMM_col_order (int state) -> label.

    The ChromHMM reordered_row_annotation.txt is WHITESPACE-delimited with a
    fixed 5-FIELD schema whose FIRST field (label) CONTAINS SPACES:
        label(>=1 token)  r  g  b  chromHMM_col_order
    e.g.  "Active Promoter 255 0 0 1"  -> 6 tokens, 5 fields.
    pd.read_csv with any single delimiter misaligns (the header has 5 tokens,
    the body 6+). So parse positionally: the LAST 4 whitespace tokens are
    r,g,b,order; everything before them is the label. This also tolerates a
    header row (skipped when col_order is non-integer) and blank lines.
    """
    mapping = {}
    with open(path) as fh:
        for line in fh:
            toks = line.split()
            if len(toks) < 5:
                continue
            label = " ".join(toks[:-4])
            order_tok = toks[-1]
            try:
                order = int(order_tok)
            except ValueError:
                continue  # header row: "... chromHMM_col_order"
            mapping[order] = label
    if not mapping:
        raise RuntimeError(f"load_annot parsed 0 states from {path} — check the file format")
    return mapping


def assign_chromhmm(gained_bed, seg_bed, annot, tag, tmp):
    """
    Dominant ChromHMM state per gained peak (max overlap bp).
    Returns DataFrame indexed by peakID: <tag>_state, <tag>_label, <tag>_frac.
    """
    seg_sorted = _sort_bed(seg_bed, os.path.join(tmp, f"seg{tag}.bed"))
    out = _run(["bedtools", "intersect", "-wo", "-a", gained_bed, "-b", seg_sorted])
    cols = [f"{tag}_state", f"{tag}_label", f"{tag}_frac"]
    if not out.strip():
        return pd.DataFrame(columns=cols)

    rows = [l.split("\t") for l in out.strip().splitlines()]
    # a: chrom,start,end,peakID (4) ; b: chrom,start,end,Estate (4) ; overlap (1)
    df = pd.DataFrame(rows, columns=[
        "a_chrom", "a_start", "a_end", "peakID",
        "b_chrom", "b_start", "b_end", "estate", "ov"])
    df["ov"] = df["ov"].astype(int)
    df["plen"] = df["a_end"].astype(int) - df["a_start"].astype(int)

    # dominant state = max overlap bp per peak. Tie-break DETERMINISTICALLY on
    # the lower state number (idxmax alone takes whichever row pandas sorted
    # first, which is silent and unstable across pandas/bedtools versions -- not
    # acceptable for a frozen thesis contract). Count ties so they're visible.
    df["state_num"] = df["estate"].str.replace("E", "", regex=False).astype(int)
    df = df.sort_values(["peakID", "ov", "state_num"],
                        ascending=[True, False, True])
    top = df.groupby("peakID", sort=False).head(1).copy()
    # how many peaks had a genuine tie at the top overlap?
    _mx = df.groupby("peakID")["ov"].transform("max")
    _tied = (df[df["ov"] == _mx].groupby("peakID").size() > 1).sum()
    if _tied:
        print(f"      {tag}: {_tied} peak(s) had an overlap tie — broke on lower state number")
    best = top
    best[f"{tag}_label"] = best["state_num"].map(annot).fillna("NA")
    _unmapped = sorted(set(best.loc[best[f"{tag}_label"] == "NA", "state_num"]))
    if _unmapped:
        print(f"      WARNING: {tag}: state number(s) {_unmapped} have no label in the "
              f"annot file — emitted as 'NA'. Check the model has {len(annot)} states.")
    best[f"{tag}_state"] = best["estate"]
    best[f"{tag}_frac"]  = (best["ov"] / best["plen"]).round(3)
    return best.set_index("peakID")[cols]


# ── Marks: collapse runs by core name, then overlap flags ─────────────────────
def extract_core(basename):
    m = re.search(MARK_NAME_REGEX, basename, flags=re.IGNORECASE)
    if not m:
        return None
    core = m.group(1)
    # normalize H2A.Z / H2A_Z -> H2AZ; keep histone casing canonical-ish
    return core.replace(".", "").replace("_", "").upper()


def collapse_marks(markdir, pattern, tmp):
    files = sorted(glob.glob(os.path.join(markdir, pattern)))
    if not files:
        raise RuntimeError(f"No mark files match {markdir}/{pattern}")

    manifest = []
    groups = {}
    for f in files:
        b = os.path.basename(f)
        core = extract_core(b)
        manifest.append({"file": b, "core_mark": core if core else "UNMATCHED"})
        if core:
            groups.setdefault(core, []).append(f)

    man_df = pd.DataFrame(manifest).sort_values(["core_mark", "file"])
    man_df.to_csv(os.path.join(OUT, "mark_collapse_manifest.tsv"), sep="\t", index=False)
    n_unmatched = (man_df["core_mark"] == "UNMATCHED").sum()
    print(f"  Marks: {len(files)} files -> {len(groups)} collapsed marks"
          f" ({n_unmatched} UNMATCHED — review manifest)")

    collapsed_dir = os.path.join(OUT, "marks_collapsed")
    os.makedirs(collapsed_dir, exist_ok=True)
    collapsed = {}
    for core, fs in sorted(groups.items()):
        # union consensus: cat the first 3 cols of every run, sort, merge
        cat = os.path.join(tmp, f"{core}.cat.bed")
        with open(cat, "w") as out_fh:
            for f in fs:
                subprocess.run(["cut", "-f1,2,3", f], stdout=out_fh, check=True)
        srt = _sort_bed(cat, os.path.join(tmp, f"{core}.sort.bed"))
        merged = os.path.join(collapsed_dir, f"{core}.bed")
        with open(merged, "w") as out_fh:
            subprocess.run(["bedtools", "merge", "-i", srt], stdout=out_fh, check=True)
        collapsed[core] = merged
        print(f"    {core:<12} {len(fs)} run(s) -> {merged}")
    return collapsed


def mark_flags(gained_bed, collapsed, ext, tmp):
    """Per-peak 0/1 overlap flag for each collapsed mark (mark slopped by ext)."""
    peak_ids = pd.read_csv(gained_bed, sep="\t", header=None)[3].tolist()
    flags = pd.DataFrame(index=peak_ids)
    flags.index.name = "peakID"
    for core, bed in sorted(collapsed.items()):
        target = bed
        if ext > 0:
            slopped = os.path.join(tmp, f"{core}.slop.bed")
            with open(slopped, "w") as fh:
                subprocess.run(["bedtools", "slop", "-b", str(ext),
                                "-g", CHROM_SIZES, "-i", bed], stdout=fh, check=True)
            slopped_s = _sort_bed(slopped, os.path.join(tmp, f"{core}.slop.sort.bed"))
            target = slopped_s
        hit = _run(["bedtools", "intersect", "-u", "-a", gained_bed, "-b", target])
        hit_ids = {l.split("\t")[3] for l in hit.strip().splitlines()} if hit.strip() else set()
        flags[core] = [1 if p in hit_ids else 0 for p in peak_ids]
        print(f"    {core:<12} overlaps {int(flags[core].sum())}/{len(peak_ids)} gained peaks")
    return flags.reset_index()


# ── Main ──────────────────────────────────────────────────────────────────────
check_bedtools()
if not os.path.exists(GAINED_SET):
    raise FileNotFoundError(f"gained_set.bed not found: {GAINED_SET}\nRun step 17 first.")

with tempfile.TemporaryDirectory() as tmp:
    gained_sorted = _sort_bed(GAINED_SET, os.path.join(tmp, "gained.sorted.bed"))

    # ChromHMM (both models)
    print("ChromHMM state assignment...")
    chrom_parts = []
    for tag, (bed, annot) in CHROMHMM.items():
        if not bed or not annot or not os.path.exists(bed) or not os.path.exists(annot):
            print(f"  SKIP {tag}-state: BED/annot not set or missing")
            continue
        a = load_annot(annot)
        res = assign_chromhmm(gained_sorted, bed, a, f"chromHMM{tag}", tmp)
        chrom_parts.append(res)
        print(f"  {tag}-state: {len(res)} peaks assigned")
        for lbl, n in res[f"chromHMM{tag}_label"].value_counts().items():
            print(f"      {lbl:<22} {n}")

    if chrom_parts:
        chrom_df = pd.concat(chrom_parts, axis=1).reset_index()
        chrom_df.to_csv(os.path.join(OUT, "chromHMM_by_peak.tsv"), sep="\t", index=False)
        print(f"  Saved: {os.path.join(OUT, 'chromHMM_by_peak.tsv')}")

    # Marks
    if MARKDIR:
        print("\nCollapsing marks and computing overlap flags...")
        collapsed = collapse_marks(MARKDIR, MARK_PATTERN, tmp)
        flags = mark_flags(gained_sorted, collapsed, MARK_FLAG_EXT, tmp)
        flags.to_csv(os.path.join(OUT, "marks_by_peak.tsv"), sep="\t", index=False)
        print(f"  Saved: {os.path.join(OUT, 'marks_by_peak.tsv')}")
        print(f"  Collapsed mark BEDs -> {os.path.join(OUT, 'marks_collapsed')}/  "
              f"(point step 20 MARKDIR here, PATTERN=*.bed)")
    else:
        print("\nMARKDIR not set — skipping mark overlap.")

print("\n18_chromatin_context complete.")
