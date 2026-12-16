#!/usr/bin/env python3
"""
ch4_utils.py — Shared utilities for Chapter 4 figure scripts

Provides:
    - SUBCLASS_HIERARCHY : ordered list of subclass names (most to least specific)
    - assign_subclass()  : hierarchical peak-to-subclass assignment via bedtools
    - match_peaks()      : MACS2 significant peaks → HOMER annotated rows
    - load_homer()       : parse HOMER-DESeq2 TSV
    - load_macs2()       : parse HATKit MACS2 up/down TSV
    - check_bedtools()   : verify bedtools on PATH

Subclass hierarchy (highest specificity first):
    bcl11a_gata1_nfya
    bcl11a_gata1
    bcl11a_nfya
    gata1_nfya
    bcl11a_only
    gata1_only
    nfya_only
    atac_only
    unassigned          (no overlap with any class BED)

Usage:
    from ch4_utils import (
        SUBCLASS_HIERARCHY, assign_subclass,
        match_peaks, load_homer, load_macs2, check_bedtools
    )
"""

import glob
import os
import shutil
import subprocess
import tempfile

import numpy as np
import pandas as pd

# ── Subclass hierarchy ────────────────────────────────────────────────────────
# Order determines priority: first match wins.
# Supplement classes (gata1_only, nfya_only, atac_only) are included for
# completeness; use MAIN_SUBCLASSES for primary figure panels.

# The WT chapter defines subclasses from BCL11A x GATA1 x NF-YA overlaps.
# Ch4 step 03 replicate QC found NO structure in the WT NF-YA data (WT peaks:
# 8/8 out-group pairs beat the replicate pair), so NF-YA-drawn distinctions are
# unreliable. SUBCLASS_SCHEME selects which landscape is analysed:
#
#   "bcl11a_gata1" (default) : NF-YA collapsed away -> 4 classes. Primary.
#   "full"                   : original 8 NF-YA-aware classes. NF-YA supplement.
#
# IMPORTANT: collapsing is done at the BED level (build_collapsed_subclass_beds),
# never by relabelling an 8-class assignment. A peak overlapping both a
# 'gata1_nfya' and a 'bcl11a_only' region resolves to gata1_nfya under the
# 8-class priority order (idx 3 beats idx 4) -> relabels to 'gata1_only'; but in
# BCL11A x GATA1 space 'bcl11a_only' outranks 'gata1_only'. Relabelling would
# silently inherit a priority decision made using NF-YA.

SUBCLASS_SCHEME = os.environ.get("SUBCLASS_SCHEME", "bcl11a_gata1").strip().lower()
if SUBCLASS_SCHEME not in ("bcl11a_gata1", "full"):
    raise ValueError(f"SUBCLASS_SCHEME must be 'bcl11a_gata1' or 'full', got {SUBCLASS_SCHEME!r}")

FULL_SUBCLASS_HIERARCHY = [
    "bcl11a_gata1_nfya",   # highest specificity
    "bcl11a_gata1",
    "bcl11a_nfya",
    "gata1_nfya",
    "bcl11a_only",
    "gata1_only",
    "nfya_only",
    "atac_only",
]

BG_SUBCLASS_HIERARCHY = [
    "bcl11a_gata1",        # highest specificity
    "bcl11a_only",
    "gata1_only",
    "atac_only",
]

# full class -> NF-YA-free class
SUBCLASS_COLLAPSE_MAP = {
    "bcl11a_gata1_nfya": "bcl11a_gata1",
    "bcl11a_gata1":      "bcl11a_gata1",
    "bcl11a_nfya":       "bcl11a_only",
    "bcl11a_only":       "bcl11a_only",
    "gata1_nfya":        "gata1_only",
    "gata1_only":        "gata1_only",
    "nfya_only":         "atac_only",
    "atac_only":         "atac_only",
}

# The two WT subclass FILE SETS are distinguishable only by these four names.
# BG_SUBCLASS_HIERARCHY is a strict SUBSET of FULL_SUBCLASS_HIERARCHY, so a
# collapsed (NF-YA-exclusive) directory contains nothing but legal 8-class
# filenames. Presence of ANY of these is the only evidence a directory is the
# NF-YA-inclusive source rather than the collapsed output.
NFYA_AWARE_SUBCLASSES = [c for c in FULL_SUBCLASS_HIERARCHY
                         if c not in BG_SUBCLASS_HIERARCHY]


def classify_subclass_dir(d: str):
    """
    Identify which WT subclass file set a directory holds.

    Returns (kind, present) where kind is one of:
        'nfya_inclusive'  all 8 NF-YA-aware BEDs  -> subclasses/
        'nfya_exclusive'  exactly the 4 collapsed BEDs, no NF-YA names
                          -> subclasses_bg/
        'partial'         some BEDs, matching neither set exactly
        'none'            no recognised BEDs (or not a directory)
    """
    if not d or not os.path.isdir(d):
        return "none", set()
    present = {c for c in FULL_SUBCLASS_HIERARCHY
               if os.path.exists(os.path.join(d, f"{c}.bed"))}
    if not present:
        return "none", present
    if present == set(FULL_SUBCLASS_HIERARCHY):
        return "nfya_inclusive", present
    if present == set(BG_SUBCLASS_HIERARCHY):
        return "nfya_exclusive", present
    return "partial", present


def hierarchy_for(scheme: str):
    return BG_SUBCLASS_HIERARCHY if scheme == "bcl11a_gata1" else FULL_SUBCLASS_HIERARCHY


def main_subclasses_for(scheme: str):
    return (["bcl11a_gata1", "bcl11a_only"] if scheme == "bcl11a_gata1"
            else ["bcl11a_gata1_nfya", "bcl11a_gata1", "bcl11a_nfya", "bcl11a_only"])


# Module-level defaults follow SUBCLASS_SCHEME and drive FIGURE display.
# Data-producing steps should call assign_subclass_dual() to emit BOTH.
SUBCLASS_HIERARCHY = hierarchy_for(SUBCLASS_SCHEME)
MAIN_SUBCLASSES = main_subclasses_for(SUBCLASS_SCHEME)


def build_collapsed_subclass_beds(wt_dir: str, out_dir: str) -> str:
    """
    Merge the 8 NF-YA-aware WT subclass BEDs into the 4 NF-YA-free classes and
    return the directory holding them. Idempotent: existing outputs are reused.
    """
    os.makedirs(out_dir, exist_ok=True)
    groups = {}
    for full_cls, bg_cls in SUBCLASS_COLLAPSE_MAP.items():
        src = os.path.join(wt_dir, f"{full_cls}.bed")
        if os.path.exists(src):
            groups.setdefault(bg_cls, []).append(src)
    if not groups:
        try:
            listing = sorted(os.listdir(wt_dir))
        except OSError as e:
            raise FileNotFoundError(
                f"No subclass BEDs found: {wt_dir} is not readable ({e})"
            ) from None
        beds  = [f for f in listing if f.endswith(".bed")]
        subs  = [f for f in listing if os.path.isdir(os.path.join(wt_dir, f))]
        hint  = ""
        for d in subs:
            if any(os.path.exists(os.path.join(wt_dir, d, f"{c}.bed"))
                   for c in SUBCLASS_COLLAPSE_MAP):
                hint = (f"\n  They appear to be in the '{d}/' subdirectory. "
                        f"Pass {os.path.join(wt_dir, d)} instead "
                        f"(this is what WT_SUBCLASS_DIR is for).")
                break
        raise FileNotFoundError(
            f"No subclass BEDs found in {wt_dir}\n"
            f"  Expected any of: {sorted(SUBCLASS_COLLAPSE_MAP)}\n"
            f"  Directory holds {len(listing)} entries; "
            f"{len(beds)} .bed file(s): {beds[:8]}{' ...' if len(beds) > 8 else ''}\n"
            f"  Subdirectories: {subs[:8]}{' ...' if len(subs) > 8 else ''}"
            f"{hint}"
        )

    for bg_cls, srcs in groups.items():
        dst = os.path.join(out_dir, f"{bg_cls}.bed")
        if os.path.exists(dst):
            continue
        # Write to a temp path and rename only on success. A plain
        # open(dst,"w") + subprocess would leave a truncated/empty file behind
        # if bedtools fails, and the existence check above would then skip it
        # forever on every rerun.
        with tempfile.TemporaryDirectory() as tmp:
            cat = os.path.join(tmp, "cat.bed")
            with open(cat, "w") as out_fh:
                for sp in srcs:
                    with open(sp) as in_fh:
                        for line in in_fh:
                            if line.strip():
                                f = line.rstrip("\n").split("\t")[:3]
                                out_fh.write("\t".join(f) + "\n")
            srt = os.path.join(tmp, "sort.bed")
            with open(srt, "w") as fh:
                subprocess.run(["sort", "-k1,1", "-k2,2n", cat], stdout=fh, check=True)
            merged = os.path.join(tmp, "merged.bed")
            with open(merged, "w") as fh:
                subprocess.run(["bedtools", "merge", "-i", srt], stdout=fh, check=True)
            shutil.move(merged, dst)   # atomic-ish; only lands on success
    return out_dir


def wt_subclass_dir(fallback: str = "") -> str:
    """
    Directory holding the 8 NF-YA-INCLUSIVE WT subclass BEDs (subclasses/).

    This is the SOURCE set: scheme='full' assigns against it directly, and the
    collapse to the 4-class NF-YA-exclusive set is derived FROM it. It is not
    interchangeable with WT_SUBCLASS_BG_DIR (subclasses_bg/), whose four
    filenames are all legal 8-class names -- so a name-only check cannot tell
    them apart. This resolver requires the NF-YA-aware BEDs to be present and
    rejects the collapsed set explicitly.

    Resolution order, first NF-YA-inclusive hit wins:
        1. WT_SUBCLASS_DIR      authoritative; set by the wrapper
        2. WT_DIR/subclasses    the config's own convention
        3. WT_DIR               legacy layout / standalone use
        4. fallback             caller's default
    """
    wt = os.environ.get("WT_DIR", "").strip()
    candidates = [
        ("WT_SUBCLASS_DIR",   os.environ.get("WT_SUBCLASS_DIR", "").strip()),
        ("WT_DIR/subclasses", os.path.join(wt, "subclasses") if wt else ""),
        ("WT_DIR",            wt),
        ("fallback",          fallback),
    ]

    report = []
    rejected = []
    for label, d in candidates:
        kind, present = classify_subclass_dir(d)
        if kind == "nfya_inclusive":
            # Falling through to a later candidate is fine, but never silently:
            # an explicitly-set env var that got rejected is a config error the
            # user needs to see even though the run continues.
            for rlabel, rd, rwhy in rejected:
                print(f"  NOTE: {rlabel} is set to {rd}\n"
                      f"        but {rwhy}. Using {label} ({d}) instead. "
                      f"Fix {rlabel} in pipeline.config.")
            return d
        if d and label in ("WT_SUBCLASS_DIR",):
            why = {"nfya_exclusive": "that is the NF-YA-EXCLUSIVE collapsed "
                                     "4-class set, not the 8-class source",
                   "partial":        f"it is missing "
                                     f"{sorted(set(FULL_SUBCLASS_HIERARCHY) - present)}",
                   "none":           "it holds no subclass BEDs"}.get(kind)
            if why:
                rejected.append((label, d, why))
        if kind == "nfya_exclusive":
            report.append(
                f"    {label:<18} {d}\n"
                f"      -> holds the NF-YA-EXCLUSIVE collapsed set (4 classes: "
                f"{sorted(present)}).\n"
                f"      This is WT_SUBCLASS_BG_DIR's content, not the 8-class "
                f"source. Collapsing it again, or assigning the NF-YA-aware "
                f"view against it, would silently relabel every *_nfya class."
            )
        elif kind == "partial":
            missing = sorted(set(FULL_SUBCLASS_HIERARCHY) - present)
            report.append(
                f"    {label:<18} {d}\n"
                f"      -> incomplete: missing {[m + '.bed' for m in missing]}"
            )
        else:
            note = "(unset)" if not d else (
                "[not a directory]" if not os.path.isdir(d) else "[no subclass BEDs]")
            report.append(f"    {label:<18} {d or ''} {note}")

    raise FileNotFoundError(
        "No NF-YA-inclusive WT subclass directory found.\n"
        f"  Required, all present as <dir>/<name>.bed:\n"
        f"    {FULL_SUBCLASS_HIERARCHY}\n"
        f"  NF-YA-aware discriminators: "
        f"{[c + '.bed' for c in NFYA_AWARE_SUBCLASSES]}\n"
        "  Candidates tried, in order:\n" + "\n".join(report) + "\n"
        "  Set WT_SUBCLASS_DIR (config: ${WT_DIR}/subclasses) and export it "
        "from the wrapper."
    )


def resolve_subclass_dir(wt_dir: str, scheme: str = None, cache_dir: str = None) -> str:
    """
    Directory of subclass BEDs to assign against for `scheme`.

    For the collapsed scheme, PREFER a frozen dir emitted by the WT pipeline
    (WT_SUBCLASS_BG_DIR). Ch3, Ch4 and Ch5 must all collapse identically; a
    single frozen artifact guarantees that, whereas each pipeline rebuilding
    locally invites drift. Falls back to building locally (with a warning) so
    the step still runs before the WT pipeline emits it.
    """
    scheme = scheme or SUBCLASS_SCHEME
    if scheme == "full":
        return wt_dir
    frozen = os.environ.get("WT_SUBCLASS_BG_DIR", "").strip()
    if frozen:
        fkind, fpresent = classify_subclass_dir(frozen)
        if fkind == "nfya_exclusive":
            return frozen
        if fkind == "nfya_inclusive":
            # The symmetric error: BG_DIR pointed at the 8-class source. The
            # 4 BG names all exist there, so assignment would "work" -- against
            # UN-collapsed BEDs. Every bcl11a_gata1_nfya region would be absent
            # from bcl11a_gata1, silently.
            raise ValueError(
                f"WT_SUBCLASS_BG_DIR holds the NF-YA-INCLUSIVE 8-class set, not "
                f"the collapsed 4-class set:\n    {frozen}\n"
                f"  It contains {[c + '.bed' for c in NFYA_AWARE_SUBCLASSES]}, "
                f"which the collapsed set never does.\n"
                f"  The 4 collapsed names exist there too, so assignment would "
                f"run against UN-collapsed BEDs and silently drop every "
                f"NF-YA-aware region from its collapsed class.\n"
                f"  Point WT_SUBCLASS_BG_DIR at make_collapsed_subclasses.py's "
                f"output, or unset it to collapse locally."
            )
        if fkind == "partial":
            raise ValueError(
                f"WT_SUBCLASS_BG_DIR is incomplete: {frozen}\n"
                f"  Present: {sorted(fpresent)}\n"
                f"  Expected exactly: {sorted(BG_SUBCLASS_HIERARCHY)}\n"
                f"  Re-run make_collapsed_subclasses.py, or unset "
                f"WT_SUBCLASS_BG_DIR to collapse locally."
            )
        print(f"  NOTE: WT_SUBCLASS_BG_DIR set but empty/missing ({frozen}); "
              f"building collapsed BEDs locally")
    cache = cache_dir or os.path.join(os.environ.get("STEP_OUT_DIR", "."),
                                      "_collapsed_subclasses")
    return build_collapsed_subclass_beds(wt_dir, cache)


# All subclasses including supplement
ALL_SUBCLASSES = SUBCLASS_HIERARCHY + ["unassigned"]

# Display labels for plots
SUBCLASS_LABELS = {
    "bcl11a_gata1_nfya": "BCL11A+\nGATA1+NF-YA",
    "bcl11a_gata1":      "BCL11A+\nGATA1",
    "bcl11a_nfya":       "BCL11A+\nNF-YA",
    "gata1_nfya":        "GATA1+\nNF-YA",
    "bcl11a_only":       "BCL11A\nonly",
    "gata1_only":        "GATA1\nonly",
    "nfya_only":         "NF-YA\nonly",
    "atac_only":         "ATAC\nonly",
    "unassigned":        "Unassigned",
}

# ── Colour palette (consistent across all Ch4 figures) ───────────────────────
CLONE_COLORS = {
    "WT":   "#2c2c2c",
    "KO51": "#d64e12",
    "KO56": "#e8a020",
}

SUBCLASS_COLORS = {
    "bcl11a_gata1_nfya": "#6a0dad",
    "bcl11a_gata1":      "#1a6fbf",
    "bcl11a_nfya":       "#2e9e4f",
    "gata1_nfya":        "#c47d0e",
    "bcl11a_only":       "#888888",
    "gata1_only":        "#b5451b",
    "nfya_only":         "#3b7d4f",
    "atac_only":         "#aaaaaa",
    "unassigned":        "#dddddd",
}

DIRECTION_COLORS = {
    "Gained":    "#c0392b",
    "Unchanged": "#cccccc",
    "Lost":      "#2980b9",
}

# ── Shared matplotlib rcParams ────────────────────────────────────────────────
RC_PARAMS = {
    "font.family":       "sans-serif",
    "font.sans-serif":   ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size":         7,
    "axes.linewidth":    0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size":  2.5,
    "ytick.major.size":  2.5,
    "pdf.fonttype":      42,
    "ps.fonttype":       42,
}

# ── HOMER TSV column spec ─────────────────────────────────────────────────────
HOMER_COLS = [
    "peakID", "chrom", "start", "end", "strand", "peakScore", "regionSize",
    "annotation", "detailed_annot", "dist2TSS", "promID", "entrezID",
    "nearestUnigene", "nearestRefseq", "nearestEnsemble", "geneName",
    "geneAlias", "geneDesc", "geneType",
    "bg_rep1", "bg_rep2", "treat_rep1", "treat_rep2",
    "logFC", "pVal", "adj_pVal",
]

_NUMERIC_HOMER = [
    "start", "end", "logFC", "pVal", "adj_pVal",
    "bg_rep1", "bg_rep2", "treat_rep1", "treat_rep2",
]

# ── I/O helpers ───────────────────────────────────────────────────────────────
def check_bedtools():
    """Raise RuntimeError if bedtools is not on PATH."""
    if shutil.which("bedtools") is None:
        raise RuntimeError(
            "bedtools not found on PATH.\n"
            "Load via module system before running: module load bedtools"
        )


def load_homer(path: str) -> pd.DataFrame:
    """
    Parse a HOMER-DESeq2 TSV (getDifferentialPeaksReplicates output).
    Skips comment lines (#), assigns standard column names, coerces numerics.

    Returns DataFrame with columns defined in HOMER_COLS.
    """
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 26:
                continue
            rows.append(parts[:26])

    df = pd.DataFrame(rows, columns=HOMER_COLS)
    for col in _NUMERIC_HOMER:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(subset=["chrom", "start", "end"])
    df["start"] = df["start"].astype(int)
    df["end"]   = df["end"].astype(int)
    return df


def load_macs2(path: str) -> pd.DataFrame:
    """
    Load a HATKit MACS2 up/down regulated TSV.
    Expected columns: chrom start end strand geneName ... logFC pVal adj_pVal
    """
    df = pd.read_csv(path, sep="\t")
    df["start"] = pd.to_numeric(df["start"], errors="coerce").astype(int)
    df["end"]   = pd.to_numeric(df["end"],   errors="coerce").astype(int)
    return df


def classify_annotation(annot_str: str) -> str:
    """
    Map HOMER Annotation string to broad genomic category.
        promoter-TSS / TSS  → Promoter
        exon / intron / UTR → Intragenic
        everything else     → Distal
    """
    if pd.isna(annot_str):
        return "Distal"
    a = str(annot_str).lower()
    if "promoter" in a or "tss" in a:
        return "Promoter"
    if any(x in a for x in ["exon", "intron", "utr", "coding"]):
        return "Intragenic"
    return "Distal"


# ── Peak matching (MACS2 → HOMER) ────────────────────────────────────────────
def _extend_peaks(df: pd.DataFrame, slop: int) -> pd.DataFrame:
    ext = df.copy()
    ext["start"] = (ext["start"] - slop).clip(lower=0)
    ext["end"]   =  ext["end"]   + slop
    return ext


def _df_to_bed(df: pd.DataFrame, path: str) -> None:
    """Write chrom/start/end + integer row index as 4-column BED."""
    out = df[["chrom", "start", "end"]].copy()
    out["idx"] = np.arange(len(df))
    out.to_csv(path, sep="\t", header=False, index=False)


def match_peaks(
    macs_df: pd.DataFrame,
    homer_df: pd.DataFrame,
    slop: int = 250,
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Match MACS2 significant peaks to HOMER-annotated peaks via bedtools intersect.

    Strategy:
        1. Extend MACS2 peaks ±slop bp
        2. bedtools intersect -wo against HOMER peaks
        3. Resolve multi-matches by reciprocal overlap (overlap / max peak length)
        4. Return matched HOMER rows indexed to MACS2 row order

    Unmatched MACS2 peaks are reported but not included in output.

    Returns:
        pd.DataFrame : HOMER rows for matched MACS2 peaks (one row per MACS2 peak).
                       Empty DataFrame if no matches found.
    """
    check_bedtools()
    macs_ext = _extend_peaks(macs_df, slop)

    with tempfile.TemporaryDirectory() as tmp:
        a_bed = os.path.join(tmp, "macs.bed")
        b_bed = os.path.join(tmp, "homer.bed")

        _df_to_bed(macs_ext,  a_bed)
        _df_to_bed(homer_df,  b_bed)

        result = subprocess.run(
            ["bedtools", "intersect", "-wo", "-a", a_bed, "-b", b_bed],
            capture_output=True, text=True,
        )
        if result.returncode != 0:
            raise RuntimeError(f"bedtools intersect failed:\n{result.stderr}")

        if not result.stdout.strip():
            if verbose:
                print("  WARNING: no intersections found. "
                      "Check chromosome naming (chr vs no-chr).")
            return pd.DataFrame()

        lines  = [l.split("\t") for l in result.stdout.strip().splitlines()]
        isect  = pd.DataFrame(lines, columns=[
            "a_chrom", "a_start", "a_end", "a_idx",
            "b_chrom", "b_start", "b_end", "b_idx",
            "overlap_bp",
        ])
        isect["a_idx"]      = isect["a_idx"].astype(int)
        isect["b_idx"]      = isect["b_idx"].astype(int)
        isect["overlap_bp"] = isect["overlap_bp"].astype(int)

        macs_lens  = (macs_ext["end"] - macs_ext["start"]).values
        homer_lens = (homer_df["end"]  - homer_df["start"]).values

        isect["recip_overlap"] = isect.apply(
            lambda r: r["overlap_bp"] / max(
                macs_lens[r["a_idx"]],
                homer_lens[r["b_idx"]],
                1,
            ),
            axis=1,
        )

        best = isect.loc[isect.groupby("a_idx")["recip_overlap"].idxmax()]

        n_unmatched = len(macs_df) - len(best)
        if verbose and n_unmatched > 0:
            print(f"  {n_unmatched} MACS2 peaks unmatched at ±{slop}bp")

        homer_idx = best.set_index("a_idx")["b_idx"]
        matched   = homer_df.iloc[homer_idx.values].copy()
        matched.index = homer_idx.index
        return matched


# ── Hierarchical subclass assignment ─────────────────────────────────────────
def assign_subclass(
    peaks_df: pd.DataFrame,
    wt_dir: str,
    slop: int = 0,
    verbose: bool = True,
    scheme: str = None,
    col: str = "subclass",
) -> pd.DataFrame:
    """
    Assign each peak in peaks_df to a WT subclass using the hierarchy defined
    in SUBCLASS_HIERARCHY. Most-specific class wins; each peak is assigned
    to exactly one class. Peaks overlapping no class BED are labelled
    'unassigned'.

    Parameters
    ----------
    peaks_df : pd.DataFrame
        Must contain chrom, start, end columns. Typically HOMER-matched peaks.
    wt_dir : str
        Directory containing subclass BED files named
        <subclass_name>.bed  (e.g. bcl11a_gata1_nfya.bed)
    slop : int
        Optional extension (bp) applied to peaks_df coordinates before
        intersection. Default 0 (exact overlap required).
    verbose : bool
        Print progress and unassigned count.

    Returns
    -------
    pd.DataFrame
        peaks_df with an added 'subclass' column.
    """
    check_bedtools()

    # Resolve which subclass BEDs to assign against. Under the default
    # "bcl11a_gata1" scheme the NF-YA-aware BEDs are merged into 4 NF-YA-free
    # classes FIRST, then the hierarchy is applied in that space.
    scheme = scheme or SUBCLASS_SCHEME
    hierarchy = hierarchy_for(scheme)
    wt_dir = resolve_subclass_dir(wt_dir, scheme=scheme)
    if verbose:
        print(f"  subclass scheme: {scheme} "
              f"({len(hierarchy)} classes) -> column '{col}' from {wt_dir}")

    df = peaks_df.copy()
    if slop > 0:
        df = _extend_peaks(df, slop)

    # Backstop. Any class BED missing means peaks of that class get silently
    # demoted to a lower-priority class or to 'unassigned' -- a result-shaped
    # config error. The original warn-and-skip made that invisible.
    _, present = classify_subclass_dir(wt_dir)
    missing = [c for c in hierarchy if c not in present]
    if missing:
        if scheme == "full" and set(missing) == set(NFYA_AWARE_SUBCLASSES):
            raise FileNotFoundError(
                f"Asked for the NF-YA-inclusive 8-class view, but {wt_dir}\n"
                f"  holds the NF-YA-EXCLUSIVE collapsed set -- exactly the 4 "
                f"NF-YA-aware BEDs are absent:\n"
                f"    {[c + '.bed' for c in NFYA_AWARE_SUBCLASSES]}\n"
                f"  Every *_nfya region would be silently relabelled into its "
                f"collapsed class (e.g. bcl11a_gata1_nfya -> bcl11a_gata1) with "
                f"no error. Pass WT_SUBCLASS_DIR, not WT_SUBCLASS_BG_DIR."
            )
        raise FileNotFoundError(
            f"Missing '{scheme}' subclass BEDs in {wt_dir}:\n"
            f"    {[c + '.bed' for c in missing]}\n"
            f"  Present: {sorted(present) or 'none'}\n"
            f"  Peaks of a missing class are demoted to the next class in the "
            f"hierarchy or to 'unassigned'. That is a configuration error, not "
            f"a result. Emit an empty BED if a class is genuinely empty."
        )

    df[col] = "unassigned"
    assigned_mask  = pd.Series(False, index=df.index)

    with tempfile.TemporaryDirectory() as tmp:
        query_bed = os.path.join(tmp, "query.bed")
        _df_to_bed(df, query_bed)

        for subclass in hierarchy:
            bed_path = os.path.join(wt_dir, f"{subclass}.bed")
            if not os.path.exists(bed_path):
                if verbose:
                    print(f"  WARNING: {bed_path} not found — skipping {subclass}")
                continue

            result = subprocess.run(
                ["bedtools", "intersect", "-wa", "-u",
                 "-a", query_bed, "-b", bed_path],
                capture_output=True, text=True,
            )
            if result.returncode != 0:
                raise RuntimeError(
                    f"bedtools intersect failed for {subclass}:\n{result.stderr}"
                )

            if not result.stdout.strip():
                continue

            # Parse returned row indices (col 4)
            hit_idx = set()
            for line in result.stdout.strip().splitlines():
                parts = line.split("\t")
                if len(parts) >= 4:
                    hit_idx.add(int(parts[3]))

            # Only assign peaks not yet assigned (hierarchy enforced here)
            new_hits = [i for i in hit_idx if not assigned_mask.iloc[i]]
            if new_hits:
                df.iloc[new_hits, df.columns.get_loc(col)] = subclass
                for i in new_hits:
                    assigned_mask.iloc[i] = True

            if verbose:
                print(f"  {subclass}: {len(new_hits)} peaks assigned")

    n_unassigned = (df[col] == "unassigned").sum()
    if verbose:
        print(f"  unassigned: {n_unassigned}")

    # Restore original coordinates if slop was applied
    if slop > 0:
        df["start"] = peaks_df["start"].values
        df["end"]   = peaks_df["end"].values

    return df

# ── Environment-variable path resolution ─────────────────────────────────────
# When run via the pipeline wrapper, all file paths are passed as env vars.
# Fall back to the data/ subdirectory convention for standalone use.

def get_path(env_key: str, fallback: str = "") -> str:
    """
    Resolve a file path from environment variable (set by pipeline wrapper)
    or fall back to a default. Raises if neither resolves to an existing file.
    """
    import os
    val = os.environ.get(env_key, fallback)
    return val

def require_path(env_key: str, fallback: str = "") -> str:
    """Like get_path but raises FileNotFoundError if the path doesn't exist."""
    import os
    val = get_path(env_key, fallback)
    if not val or not os.path.exists(val):
        raise FileNotFoundError(
            f"Required file not found.\n"
            f"  Env var  : {env_key}\n"
            f"  Resolved : {val!r}\n"
            f"  Set this path in pipeline/config/pipeline.config"
        )
    return val


def assign_subclass_dual(
    peaks_df: pd.DataFrame,
    wt_dir: str,
    slop: int = 0,
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Assign peaks under BOTH subclass schemes in one pass:

        subclass       : 4-class BCL11A x GATA1 (NF-YA collapsed away). PRIMARY.
        subclass_nfya  : 8-class NF-YA-aware. SUPPLEMENT.

    Data-producing steps should use this rather than assign_subclass(), so the
    NF-YA-aware view stays available without re-running anything if NF-YA is
    reinstated later. Figures pick a view via SUBCLASS_SCHEME.

    The two columns are assigned independently against their own BED sets --
    NOT by relabelling one into the other, which would inherit priority
    decisions made using NF-YA (see build_collapsed_subclass_beds).
    """
    df = assign_subclass(peaks_df, wt_dir, slop=slop, verbose=verbose,
                         scheme="bcl11a_gata1", col="subclass")
    df = assign_subclass(df, wt_dir, slop=slop, verbose=verbose,
                         scheme="full", col="subclass_nfya")
    return df
