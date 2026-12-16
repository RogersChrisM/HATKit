#!/usr/bin/env python3
"""
17_build_gained_set.py
Define the canonical Chapter-4 (BCL11A-KO) gained-accessibility set.

"Gained" = ATAC peaks UP in KO vs WT (HATKit MACS2 up-regulated TSVs), matched
to the HOMER-DESeq2 table for log2FC / FDR / annotation. KO51 and KO56 gained
peaks are merged into a single peakID space; clone_support records whether a
canonical region was gained in one clone or both. This is the ROOT artifact:
every downstream annotator (16 FIMO PWM scan, 18 chromatin context, 19 motif
scan) and consumer (20 permutation enrichment, 21 GATA1 fate, 22 freeze) binds
to gained_set 'peakID'.

This script computes only properties of the KO data itself (against the WT
reference, which already exists). It computes NOTHING about miniAID. The
cross-system comparison is Chapter 5 and consumes the frozen table produced by
step 22 (freeze).

Inputs (from env via pipeline.config):
    ATAC_KO51_UP, ATAC_KO56_UP            gained MACS2 peaks per clone
    ATAC_KO51_HOMER, ATAC_KO56_HOMER      HOMER-DESeq2 annotated peaks per clone
    WT_DIR (+ subclass BEDs)              for hierarchical subclass assignment
    PEAK_MATCH_SLOP                       bp for MACS2->HOMER match and clone merge

Outputs (to STEP_OUT_DIR):
    gained_set.bed                        chrom/start/end/peakID (sorted) — for bedtools
    gained_set.tsv                        canonical skeleton (schema below)
    two_clone_concordance.tsv             QC: per-clone counts + shared fraction

Skeleton schema emitted here (step 22 left-joins FIMO/motif/chromHMM/mark columns):
    peakID, chrom, start, end, direction, clone_support,
    ko51_log2FC, ko56_log2FC, ko51_FDR, ko56_FDR, rep_log2FC, rep_FDR,
    subclass, subclass_nfya, nearest_gene, dist_to_tss, annotation

NF-YA PARTITION IS COLUMN-LEVEL HERE -- READ THIS BEFORE BUILDING AGAINST IT.
    Both subclass schemes are COLUMNS OF gained_set.tsv, produced in ONE pass by
    assign_subclass_dual() via independent BED-level assignments:
        subclass       4-class BCL11A x GATA1  (NF-YA-free, primary)
        subclass_nfya  8-class NF-YA-aware     (supplement)
    This step writes NO nfya/ subdirectory and NO nfya/gained_set_nfya.tsv.
    Consumers select a scheme by projecting a column, not by opening a file --
    step 22 does exactly that, dropping the other column for each view.

    This paragraph exists because the schema above previously omitted
    subclass_nfya while the code emitted it. Step 22 was written against the
    docstring, concluded the NF-YA view must live in a separate file, and looked
    for <17>/nfya/gained_set_nfya.tsv -- which has never existed. The result was
    silent: the NF-YA supplement freeze could never run, and the primary freeze
    kept subclass_nfya. The partition was inverted for the entire Ch5 contract.

    This step DOES build <OUT>/_collapsed_subclasses/ -- the NF-YA-free 4-class
    subclass BEDs, unioned from the 8-class set in WT_SUBCLASS_DIR. Steps 20 and
    21 read them from there. Only the 8-class BEDs exist on disk; a 4-class
    directory has never existed anywhere, so it is derived inside the run rather
    than depending on an external artifact of possibly different vintage than the
    8-class set it must agree with. Step 21's long-standing fallback to
    <17>/_collapsed_subclasses was the original intent; it is now real.
"""

import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

from utils import (
    require_path, get_path,
    check_bedtools, load_homer, load_macs2, match_peaks, assign_subclass_dual,
)

# ── Parameters ────────────────────────────────────────────────────────────────
SLOP = int(get_path("PEAK_MATCH_SLOP", "250") or "250")

# ── DIRECTION: gained (ATAC-up) or lost (ATAC-down) ───────────────────────────
# One pipeline, two runs. gained is the default and its behaviour is byte-for-
# byte what it was before this parameter existed. lost reads the DOWN TSVs,
# writes to 17_lost_set/, and tags peakIDs ko_lost_NNNNN. Everything downstream
# (16/18/19/20/21/22) simply reads whatever bed STEP_OUT_DIR/GAINED_SET points
# at, so the direction is carried by the wrapper's env, not by their code.
DIRECTION = os.environ.get("DIRECTION", "gained").strip().lower()
if DIRECTION not in ("gained", "lost"):
    sys.exit(f"ERROR: DIRECTION must be 'gained' or 'lost', got '{DIRECTION}'")
_UP_OR_DOWN   = "UP" if DIRECTION == "gained" else "DOWN"       # config key half
_DIR_LABEL    = "Gained" if DIRECTION == "gained" else "Lost"   # 'direction' column
_ID_TAG       = DIRECTION                                        # ko_gained_ / ko_lost_
_SETNAME      = f"{DIRECTION}_set"                               # gained_set / lost_set

# Canonical chromosomes. The consensus BEDs are canonicalized UPSTREAM by
# consensus_peakset.sh (--canonical-filter, default on), so the filters below are
# now REDUNDANT in normal operation. Per the WT 00b pattern we keep them as a
# fallback + tripwire rather than deleting them: if a filter ever removes
# anything, the upstream chokepoint failed to canonicalize and we warn LOUDLY and
# continue (the filter still protects the output). Silence = upstream did its job.
CANONICAL_CHROMS = set(os.environ.get(
    "CANONICAL_CHROMS",
    " ".join([f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"])).split())


def verify_canonical(chroms, what):
    """
    Fallback + tripwire. Returns a boolean 'keep' mask (True = canonical). If any
    contig is non-canonical the upstream consensus_peakset.sh --canonical-filter
    should have removed it, so warn loudly and let the caller drop it here. In
    normal (harmonized) operation nothing is dropped and this is silent.
    """
    import pandas as _pd
    s = _pd.Series(list(chroms))
    keep = s.isin(CANONICAL_CHROMS)
    bad = s[~keep]
    if len(bad):
        counts = bad.value_counts()
        print(f"  WARNING: {what}: {len(bad)} region(s) on {counts.size} non-canonical "
              f"contig(s) — upstream consensus_peakset.sh should already have "
              f"canonicalized this. INVESTIGATE. Filtering locally as a fallback.")
        for c, n in counts.items():
            tag = ("   <- alt haplotype: duplicate sequence of a primary chromosome"
                   if "_hap" in c else "")
            print(f"    {c:<28} {n}{tag}")
    return keep

CLONES = ["KO51", "KO56"]

# Columns carried from the matched HOMER table for each gained peak
_KEEP = ["peakID", "chrom", "start", "end", "logFC", "adj_pVal",
         "annotation", "geneName", "dist2TSS"]

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE    = os.path.dirname(os.path.abspath(__file__))
RUN_DIR = os.environ.get("RUN_DIR", ".")
OUT     = os.environ.get(
    "STEP_OUT_DIR",
    os.path.join(RUN_DIR, os.path.basename(os.path.abspath(__file__)).replace(".py", "")),
)
os.makedirs(OUT, exist_ok=True)

WT_DIR = require_path("WT_SUBCLASS_DIR",
                      os.environ.get("WT_DIR", os.path.join(BASE, "wt")))

INPUTS = {
    "KO51_peaks": require_path(f"ATAC_KO51_{_UP_OR_DOWN}"),
    "KO56_peaks": require_path(f"ATAC_KO56_{_UP_OR_DOWN}"),
    "KO51_homer": require_path("ATAC_KO51_HOMER"),
    "KO56_homer": require_path("ATAC_KO56_HOMER"),
}


def _run(cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        raise RuntimeError(f"command failed: {' '.join(cmd)}\n{r.stderr}")
    return r.stdout


# ── 1. Per-clone gained peaks, matched to HOMER ───────────────────────────────
def load_clone_gained(clone):
    """Return matched HOMER rows for a clone's direction (ATAC up|down) peaks."""
    macs = load_macs2(INPUTS[f"{clone}_peaks"])
    homer = load_homer(INPUTS[f"{clone}_homer"])
    print(f"  {clone}: {len(macs)} {DIRECTION} MACS2 peaks, {len(homer)} HOMER peaks")
    matched = match_peaks(macs, homer, slop=SLOP, verbose=True)
    if matched.empty:
        print(f"  WARNING: {clone} produced no matched {DIRECTION} peaks")
        return pd.DataFrame(columns=_KEEP)
    matched = matched.reset_index(drop=True)
    # match_peaks indexes by MACS2 position; we use only the HOMER row DATA.
    keep = [c for c in _KEEP if c in matched.columns]
    out = matched[keep].copy()
    out["geneName"] = out["geneName"].fillna("NA").replace("", "NA")
    out["annotation"] = out["annotation"].fillna("NA")
    out["dist2TSS"] = pd.to_numeric(out["dist2TSS"], errors="coerce")
    return out


print(f"Loading per-clone {DIRECTION} peaks...")
clone_gained = {c: load_clone_gained(c) for c in CLONES}


# ── 2. Canonical merged interval set (union across clones) ────────────────────
def build_canonical(clone_gained, slop):
    """
    bedtools-merge the union of both clones' gained intervals into a canonical
    peakID space. Returns DataFrame: peakID, chrom, start, end.
    """
    parts = []
    for clone, df in clone_gained.items():
        if df.empty:
            continue
        b = df[["chrom", "start", "end"]].copy()
        parts.append(b)
    if not parts:
        raise RuntimeError(f"No {DIRECTION} peaks in either clone — nothing to build.")

    allbed = pd.concat(parts, ignore_index=True)
    allbed = allbed.sort_values(["chrom", "start", "end"]).reset_index(drop=True)

    with tempfile.TemporaryDirectory() as tmp:
        src = os.path.join(tmp, "all.bed")
        allbed.to_csv(src, sep="\t", header=False, index=False)
        # -d slop joins near-coincident calls between clones (same SLOP as match)
        merged_txt = _run(["bedtools", "merge", "-d", str(slop), "-i", src])

    rows = [l.split("\t") for l in merged_txt.strip().splitlines() if l.strip()]
    canon = pd.DataFrame(rows, columns=["chrom", "start", "end"])
    canon["start"] = canon["start"].astype(int)
    canon["end"] = canon["end"].astype(int)
    canon = canon.sort_values(["chrom", "start", "end"]).reset_index(drop=True)

    # ── Drop non-canonical contigs BEFORE assigning peakIDs ───────────────────
    # peakID is ordinal along sorted coordinates, so filtering afterwards would
    # leave holes (ko_gained_00000..04063 for 4058 peaks) that read as a bug
    # forever after. Filter first; the contract is then dense and self-consistent.
    #
    # CANONICAL CONTIGS ARE NOW GUARANTEED UPSTREAM.
    # Consensus construction (WT pipeline) masks all four consensus BEDs to
    # chr1-22/X/Y before they enter this pipeline, so filtering HERE would be a
    # second, redundant filter that could drift out of sync with the upstream one
    # (exactly the failure the collapse-merge audit caught). Instead we ASSERT the
    # inputs are already masked: if a non-canonical contig ever appears it means
    # an unmasked input slipped in, and that must fail loud rather than be
    # silently dropped by a filter this pipeline should no longer own.
    # Fallback + tripwire (see verify_canonical). consensus_peakset.sh
    # --canonical-filter should have removed these upstream; if it did, this drops
    # nothing and is silent. peakIDs are assigned AFTER the drop so the contract is
    # dense either way.
    _keep = verify_canonical(canon["chrom"], f"{DIRECTION} set (from ATAC {_UP_OR_DOWN} peaks)")
    canon = canon[_keep.values].reset_index(drop=True)

    canon["peakID"] = [f"ko_{_ID_TAG}_{i:05d}" for i in range(len(canon))]
    return canon[["peakID", "chrom", "start", "end"]]


print(f"\nBuilding canonical merged {DIRECTION} set...")
canon = build_canonical(clone_gained, SLOP)
print(f"  Canonical {DIRECTION} regions: {len(canon)}")


# ── 3. Attach per-clone stats by spatial intersect (canonical <- clone) ───────
def attach_clone_stats(canon, clone, df):
    """
    Intersect canonical regions with one clone's matched gained peaks and attach
    that clone's log2FC / FDR / annotation. For canonical regions overlapping
    multiple clone peaks, keep the one with the largest |log2FC|.
    Returns a DataFrame indexed by peakID with columns:
        <clone>_log2FC, <clone>_FDR, plus annotation/geneName/dist2TSS (clone-tagged)
    """
    cols = [f"{clone}_log2FC", f"{clone}_FDR",
            f"{clone}_annotation", f"{clone}_geneName", f"{clone}_dist2TSS"]
    if df.empty:
        return pd.DataFrame(columns=cols)

    with tempfile.TemporaryDirectory() as tmp:
        a = os.path.join(tmp, "canon.bed")
        b = os.path.join(tmp, "clone.bed")
        canon[["chrom", "start", "end", "peakID"]].to_csv(
            a, sep="\t", header=False, index=False)
        clone_bed = df[["chrom", "start", "end", "logFC", "adj_pVal",
                        "annotation", "geneName", "dist2TSS"]].copy()
        # guard against tabs/newlines in text fields
        for c in ["annotation", "geneName"]:
            clone_bed[c] = (clone_bed[c].astype(str)
                            .str.replace("\t", " ", regex=False)
                            .str.replace("\n", " ", regex=False))
        clone_bed.to_csv(b, sep="\t", header=False, index=False)
        out = _run(["bedtools", "intersect", "-wa", "-wb", "-a", a, "-b", b])

    if not out.strip():
        return pd.DataFrame(columns=cols)

    recs = [l.split("\t") for l in out.strip().splitlines()]
    # a: chrom,start,end,peakID (4) ; b: chrom,start,end,logFC,adj_pVal,annotation,geneName,dist2TSS (8)
    df_i = pd.DataFrame(recs, columns=[
        "a_chrom", "a_start", "a_end", "peakID",
        "b_chrom", "b_start", "b_end", "logFC", "adj_pVal",
        "annotation", "geneName", "dist2TSS",
    ])
    df_i["logFC"] = pd.to_numeric(df_i["logFC"], errors="coerce")
    df_i["adj_pVal"] = pd.to_numeric(df_i["adj_pVal"], errors="coerce")
    df_i["dist2TSS"] = pd.to_numeric(df_i["dist2TSS"], errors="coerce")
    df_i["abs_lfc"] = df_i["logFC"].abs()

    best = df_i.loc[df_i.groupby("peakID")["abs_lfc"].idxmax()]
    res = pd.DataFrame({
        f"{clone}_log2FC":     best.set_index("peakID")["logFC"],
        f"{clone}_FDR":        best.set_index("peakID")["adj_pVal"],
        f"{clone}_annotation": best.set_index("peakID")["annotation"],
        f"{clone}_geneName":   best.set_index("peakID")["geneName"],
        f"{clone}_dist2TSS":   best.set_index("peakID")["dist2TSS"],
    })
    return res


print("\nAttaching per-clone stats...")
canon = canon.set_index("peakID")
for clone in CLONES:
    stats = attach_clone_stats(canon.reset_index(), clone, clone_gained[clone])
    canon = canon.join(stats)

# ── 4. clone_support, representative stats, representative annotation ─────────
ko51_present = canon["KO51_log2FC"].notna() if "KO51_log2FC" in canon else pd.Series(False, index=canon.index)
ko56_present = canon["KO56_log2FC"].notna() if "KO56_log2FC" in canon else pd.Series(False, index=canon.index)
canon["clone_support"] = ko51_present.astype(int) + ko56_present.astype(int)

# Representative log2FC = mean across supporting clones; rep_FDR = max (conservative)
lfc_cols = [c for c in ["KO51_log2FC", "KO56_log2FC"] if c in canon]
fdr_cols = [c for c in ["KO51_FDR", "KO56_FDR"] if c in canon]
canon["rep_log2FC"] = canon[lfc_cols].mean(axis=1, skipna=True)
canon["rep_FDR"] = canon[fdr_cols].max(axis=1, skipna=True)

# Annotation/gene: prefer KO51 (present in both -> KO51), else KO56
def _pick(row, field):
    v = row.get(f"KO51_{field}")
    if pd.notna(v) and v != "NA":
        return v
    return row.get(f"KO56_{field}")

canon["annotation"]  = canon.apply(lambda r: _pick(r, "annotation"), axis=1)
canon["nearest_gene"] = canon.apply(lambda r: _pick(r, "geneName"), axis=1)
canon["dist_to_tss"] = canon.apply(
    lambda r: r["KO51_dist2TSS"] if pd.notna(r.get("KO51_dist2TSS")) else r.get("KO56_dist2TSS"),
    axis=1)
canon["direction"] = _DIR_LABEL

# ── 4b. Canonical subclass BEDs (BEFORE assignment) ───────────────────────────
# WHY THIS IS HERE
#   Steps 20 (subclass permutation enrichment) and 21 (BCL11A-site fate) need
#   the NF-YA-FREE 4-class subclass BEDs as files. Only the 8-class set exists
#   on disk (WT_SUBCLASS_DIR); there has never been a 4-class directory anywhere.
#   Step 21 has always fallen back to <17>/_collapsed_subclasses, which was the
#   original intent -- this step just never built it. It is built here, from the
#   8-class BEDs, inside the run, so a run is self-contained and does not depend
#   on an external artifact that may or may not exist or may be a different
#   vintage than the 8-class set it must agree with.
#
# THE COLLAPSE
#   Each 8-class label is a (BCL11A, GATA1, NF-YA) triple. The 4-class scheme is
#   the same partition with the NF-YA axis dropped:
#       bcl11a_gata1 = bcl11a_gata1 u bcl11a_gata1_nfya      (1,1,.)
#       bcl11a_only  = bcl11a_only  u bcl11a_nfya            (1,0,.)
#       gata1_only   = gata1_only   u gata1_nfya             (0,1,.)
#       atac_only    = atac_only    u nfya_only              (0,0,.)
#   The 8 classes partition the WT ATAC universe, so the 4 do too -- asserted
#   below on total bp, which a union of disjoint sets must conserve exactly.
#
# ONE COLLAPSE PER RUN -- WHY THIS RUNS BEFORE assign_subclass_dual()
#   utils.py ALREADY builds collapsed BEDs: assign_subclass_dual() ->
#   resolve_subclass_dir() -> build_collapsed_subclass_beds(wt_dir,
#   ${STEP_OUT_DIR}/_collapsed_subclasses). For this step STEP_OUT_DIR IS
#   17_gained_set, so that directory has always been written as a side effect of
#   the assignment -- which is why step 21's fallback to it was pointing at
#   something real, and why it contains BEDs but no collapse_manifest.tsv.
#
#   Building here and ALSO letting utils.py build would be two implementations
#   racing for one path, with the later writer winning silently. Instead this
#   builds first, then sets WT_SUBCLASS_BG_DIR, which resolve_subclass_dir()
#   prefers over building locally. Result: one collapse, and the BEDs the
#   assignment runs against are byte-identical to the ones emitted for steps 20
#   and 21.
COLLAPSE_MAP = {
    "bcl11a_gata1": ["bcl11a_gata1", "bcl11a_gata1_nfya"],
    "bcl11a_only":  ["bcl11a_only",  "bcl11a_nfya"],
    "gata1_only":   ["gata1_only",   "gata1_nfya"],
    "atac_only":    ["atac_only",    "nfya_only"],
}
EIGHT_CLASSES = ["bcl11a_gata1", "bcl11a_gata1_nfya", "bcl11a_only", "bcl11a_nfya",
                 "gata1_only", "gata1_nfya", "atac_only", "nfya_only"]

# ── Canonical contigs: verified, not filtered ────────────────────────────────
# The WT subclass BEDs decompose the WT ATAC consensus, which is masked to
# chr1-22/X/Y UPSTREAM (WT pipeline, at consensus construction). Historically the
# raw consensus was 56,682 and this step dropped 1,087 non-canonical regions to
# reach the cited 55,595 (~893 of those were chr6/chr17 alt haplotypes, i.e. the
# same locus counted twice). With upstream masking that gap should no longer
# exist in the inputs, so this step VERIFIES the subclass BEDs are already
# canonical rather than filtering them — a local filter here is exactly the kind
# of second, drift-prone canonicalization the audit flagged.
#
# _read_bed drops non-canonical regions as a fallback and the caller warns
# loudly if it ever fires (upstream consensus_peakset.sh should have removed them).
BG_DIR   = os.path.join(OUT, "_collapsed_subclasses")   # 4-class
NFYA_DIR = os.path.join(OUT, "_subclasses_nfya")        # 8-class


def _read_bed(path, keep):
    """
    Read a BED's (chrom,start,end), dropping non-canonical contigs as a fallback.
    In harmonized operation the upstream chokepoint has already removed them so
    n_dropped is 0; the caller warns loudly (via verify_canonical) if not.
    Returns (intervals, n_dropped).
    """
    out, dropped = [], 0
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] not in keep:
                dropped += 1
                continue
            out.append((f[0], int(f[1]), int(f[2])))
    return out, dropped


def _concat_sort(ivs):
    """
    Sort + de-duplicate EXACT duplicate intervals. Deliberately NO bedtools
    merge: the 8 subclass BEDs partition the WT ATAC consensus, and MACS2 peaks
    are disjoint by construction (a peak is called because a valley separates it
    from its neighbour), so distinct universe peaks never sit bookended. merge
    and no-merge are therefore the SAME operation on this input — and no-merge is
    the stricter, fail-safe convention: it conserves BOTH region count and bp (so
    both can be asserted), and if a future caller/consensus change ever did make
    peaks abut, no-merge keeps genuinely distinct elements distinct instead of
    silently fusing them. This matches the miniAID pipeline's frozen
    build_collapsed_subclass_beds() so Ch4 and Ch5 collapse identically.
    Exact-duplicate collapse only guards against the same interval being listed
    twice, which within a partition should never happen either (asserted below).
    """
    out, seen = [], set()
    for c, s, e in sorted(ivs):
        key = (c, s, e)
        if key not in seen:
            seen.add(key)
            out.append((c, s, e))
    return out


def _emit(out_dir, spec, label):
    """spec: {target_class: [source_class, ...]}. Union (concat, NO merge) + write."""
    os.makedirs(out_dir, exist_ok=True)
    rows, bp_in, bp_out, n_raw, n_drop = [], 0, 0, 0, 0
    for tgt, srcs in spec.items():
        ivs, n_src = [], {}
        for sc in srcs:
            path = os.path.join(WT_DIR, f"{sc}.bed")
            if not os.path.exists(path):
                sys.exit(f"ERROR: 8-class BED missing: {path}\n"
                         f"       WT_SUBCLASS_DIR={WT_DIR}")
            r, d = _read_bed(path, CANONICAL_CHROMS)
            if d:
                print(f"  WARNING: {label}: subclass BED {sc}.bed had {d} non-canonical "
                      f"region(s) dropped as a fallback — upstream consensus_peakset.sh "
                      f"should already have canonicalized this. INVESTIGATE.")
            n_src[sc] = len(r)
            n_raw += len(r) + d
            n_drop += d
            ivs.extend(r)
        pre_n  = len(ivs)
        pre_bp = sum(e - s for _, s, e in ivs)
        out = _concat_sort(ivs)
        post_n  = len(out)
        post_bp = sum(e - s for _, s, e in out)
        # Concat-no-merge over a PARTITION must conserve BOTH count and bp. Any
        # loss means the inputs are not disjoint (an exact-duplicate interval
        # appeared across classes), which breaks the partition premise. Asserting
        # both is strictly stronger than the old bp-only merge assert.
        if post_n != pre_n or post_bp != pre_bp:
            sys.exit(f"ERROR: {label}: {srcs} -> {tgt} not disjoint — "
                     f"{pre_n - post_n} duplicate region(s), {pre_bp - post_bp} bp lost.\n"
                     f"       The 8-class BEDs are supposed to partition the WT ATAC "
                     f"universe;\n       a duplicate interval across classes means they do "
                     f"not. Refusing to emit\n       a set that silently disagrees with the "
                     f"8-class one.")
        with open(os.path.join(out_dir, f"{tgt}.bed"), "w") as fh:
            for c, st, en in out:
                fh.write(f"{c}\t{st}\t{en}\n")
        bp_in += pre_bp
        bp_out += post_bp
        rows.append({"class": tgt, "sources": ",".join(srcs),
                     "n_regions": post_n, "bp": post_bp,
                     **{f"n_{k}": v for k, v in n_src.items()}})
        print(f"    {tgt:<18} {post_n:>6} regions  {post_bp:>12,} bp"
              + (f"   <- {' + '.join(srcs)}" if len(srcs) > 1 else ""))
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "collapse_manifest.tsv"),
                              sep="\t", index=False)
    total = sum(r["n_regions"] for r in rows)
    print(f"  -> {out_dir}")
    print(f"     {n_raw} raw regions - {n_drop} non-canonical = {n_raw - n_drop} kept "
          f"-> {total} (concat, no merge)")
    print(f"     total bp conserved across the union: {bp_in:,} -> {bp_out:,}")
    return n_raw, n_drop, total


print("\nBuilding canonical subclass BEDs from WT_SUBCLASS_DIR...")
print(f"  canonical chromosomes: {len(CANONICAL_CHROMS)} "
      f"({'chr1..chr22, chrX, chrY' if len(CANONICAL_CHROMS) == 24 else 'custom'})")
print("  8-class, NF-YA-inclusive (step 20 nfya/ reads this):")
_raw8, _drop8, _tot8 = _emit(NFYA_DIR, {c: [c] for c in EIGHT_CLASSES}, "8-class")
print("  4-class, NF-YA-free (steps 20 primary + 21 read this):")
_raw4, _drop4, _tot4 = _emit(BG_DIR, COLLAPSE_MAP, "4-class")

# The 8 classes partition the WT ATAC universe (canonicalized upstream by
# consensus_peakset.sh). In harmonized operation non-canonical dropped is 0 and
# the universe equals the delivered count; a non-zero drop is the tripwire that
# upstream canonicalization did not run.
print(f"\n  WT ATAC universe implied by the 8-class BEDs:")
print(f"    regions (as delivered) : {_raw8}")
print(f"    non-canonical dropped  : {_drop8}   (0 = upstream canonicalized; "
      f">0 = tripwire, investigate)")
print(f"    canonical              : {_raw8 - _drop8}   (expect 55,595 for the HUDEP-2 WT universe)")
if _tot4 != _tot8:
    print(f"  ERROR: 4-class total ({_tot4}) != 8-class total ({_tot8}). concat-no-merge "
          f"conserves region count exactly, so a mismatch means a duplicate interval "
          f"appeared across classes — the 8 classes are not a clean partition.",
          file=sys.stderr)
    sys.exit(1)


# ── 5. Subclass assignment on canonical regions ───────────────────────────────
print("\nAssigning WT subclasses...")
check_bedtools()
# resolve_subclass_dir() prefers WT_SUBCLASS_BG_DIR over building its own copy.
# Point it at the canonical BEDs built above so utils.py does not rebuild an
# UNFILTERED set over the top of them.
_prev_bg = os.environ.get("WT_SUBCLASS_BG_DIR", "").strip()
if _prev_bg and os.path.abspath(_prev_bg) != os.path.abspath(BG_DIR):
    print(f"  NOTE: overriding WT_SUBCLASS_BG_DIR for this run")
    print(f"        config : {_prev_bg}")
    print(f"        using  : {BG_DIR}  (canonical, built above from WT_SUBCLASS_DIR)")
os.environ["WT_SUBCLASS_BG_DIR"] = BG_DIR
canon_reset = canon.reset_index()
# Both schemes, one pass: 'subclass' (4-class BCL11A x GATA1, primary) and
# 'subclass_nfya' (8-class NF-YA-aware, supplement). Emitting both means the
# NF-YA view stays available for Ch5 without re-running anything.
sub = assign_subclass_dual(
    canon_reset[["peakID", "chrom", "start", "end"]].copy(),
    WT_DIR, slop=0, verbose=True,
)
canon_reset["subclass"] = sub["subclass"].values
canon_reset["subclass_nfya"] = sub["subclass_nfya"].values

# ── 6. Emit ───────────────────────────────────────────────────────────────────
# rename per-clone columns to the frozen schema spelling
canon_reset = canon_reset.rename(columns={
    "KO51_log2FC": "ko51_log2FC", "KO56_log2FC": "ko56_log2FC",
    "KO51_FDR": "ko51_FDR", "KO56_FDR": "ko56_FDR",
})

schema = ["peakID", "chrom", "start", "end", "direction", "clone_support",
          "ko51_log2FC", "ko56_log2FC", "ko51_FDR", "ko56_FDR",
          "rep_log2FC", "rep_FDR", "subclass", "subclass_nfya", "nearest_gene",
          "dist_to_tss", "annotation"]
frozen = canon_reset[schema].sort_values(["chrom", "start"]).reset_index(drop=True)

tsv_path = os.path.join(OUT, f"{_SETNAME}.tsv")
bed_path = os.path.join(OUT, f"{_SETNAME}.bed")
frozen.to_csv(tsv_path, sep="\t", index=False)
frozen[["chrom", "start", "end", "peakID"]].to_csv(
    bed_path, sep="\t", header=False, index=False)
print(f"\nSaved: {tsv_path}")
print(f"Saved: {bed_path}")

# ── 7. Two-clone concordance QC ───────────────────────────────────────────────
n_ko51 = int((frozen["ko51_log2FC"].notna()).sum())
n_ko56 = int((frozen["ko56_log2FC"].notna()).sum())
n_canon = len(frozen)
n_both = int((frozen["clone_support"] == 2).sum())
conc = pd.DataFrame([
    {"metric": f"ko51_{DIRECTION}_matched",   "value": n_ko51},
    {"metric": f"ko56_{DIRECTION}_matched",   "value": n_ko56},
    {"metric": "canonical_union",       "value": n_canon},
    {"metric": "shared_both_clones",    "value": n_both},
    {"metric": "pct_ko51_in_both",      "value": round(n_both / n_ko51 * 100, 1) if n_ko51 else "NA"},
    {"metric": "pct_ko56_in_both",      "value": round(n_both / n_ko56 * 100, 1) if n_ko56 else "NA"},
    {"metric": "pct_union_shared",      "value": round(n_both / n_canon * 100, 1) if n_canon else "NA"},
])
conc_path = os.path.join(OUT, "two_clone_concordance.tsv")
conc.to_csv(conc_path, sep="\t", index=False)
print(f"Saved: {conc_path}")

print("\nTwo-clone concordance:")
for _, r in conc.iterrows():
    print(f"  {r['metric']:<22} {r['value']}")
print("\nSubclass distribution — PRIMARY (BCL11A x GATA1, 4-class):")
for sc, n in frozen["subclass"].value_counts().items():
    print(f"  {sc:<22} {n}")
print("\nSubclass distribution — SUPPLEMENT (NF-YA-aware, 8-class):")
for sc, n in frozen["subclass_nfya"].value_counts().items():
    print(f"  {sc:<22} {n}")
print(f"\nclone_support: both={n_both}  single={n_canon - n_both}")
print("\n17_build_gained_set complete.")
