#!/usr/bin/env python3
# =============================================================================
# 24_ko_miniaid_cross.py — KO <-> miniAID gained-ATAC cross-condition join.
#
# WHY THIS STEP EXISTS  (unblocks all of 5.7)
#   BCL11A can be removed two ways: chronic (KO clones) and acute (miniAID, 2h).
#   The question 5.7 asks is which gained-accessibility sites are SHARED between
#   the two regimes vs specific to one. This step coordinate-joins the KO gained
#   set against this run's miniAID gained set on the shared genomic universe and
#   splits into three biologically distinct classes:
#
#     intersection  (KO ∩ miniAID)  = immediate/direct — opens under both acute
#                                     and chronic loss (BCL11A-restrained)
#     ko_only       (KO \ miniAID)  = compensatory — opens only in chronic loss
#                                     (secondary/adaptive, not the acute target)
#     miniaid_only  (miniAID \ KO)  = acute-specific — opens acutely but not in
#                                     the settled chronic state
#
#   Each output peak carries its WT co-occupancy subclass label, so 5.7 can ask
#   whether e.g. the immediate/direct class is enriched for bcl11a_gata1.
#
# SELF-CONTAINED: consumes ko_comparison/ data files (provided in the run dir),
# NOT the KO pipeline. No cross-pipeline dependency.
#
# KO GAINED-SET DEFINITION
#   KO ATAC DA is per-clone (ko51, ko56), each already thresholded to
#   LFC >= 1, q <= 0.05 vs WT (the *_up_regulated.tsv files). Rather than
#   collapse the clones into one "KO gained" and pick a combine rule, this step
#   emits ALL views so you can see exactly what changes where:
#
#   Intersections WITH the acute target T (shared / immediate-direct):
#     ko51_intersect_target             = K1 ∩ T
#     ko56_intersect_target             = K56 ∩ T
#     ko_reproducible_intersect_target  = (K1 ∩ K56) ∩ T
#
#   KO-only (chronic-only, not acute) — two-faced:
#     ko_only_union      = (K1 ∪ K56) \ T   gained in EITHER clone, not acute
#     ko_only_intersect  = (K1 ∩ K56) \ T   gained in BOTH clones, not acute
#     ko51_only          = K1 \ T \ K56     clone-PRIVATE to KO51 (def. B)
#     ko56_only          = K56 \ T \ K1     clone-PRIVATE to KO56
#
#   Acute-only:
#     miniaid_only_acute = T \ K1 \ K56     acute-specific, no chronic support
#
#   The clone-private definition (\ T \ other-clone) makes the KO side MECE:
#   reproducible-and-acute, reproducible-chronic-only, and the two clone-private
#   sets partition the KO-gained peaks with no double-counting.
#
# COORDINATE JOIN, never peak-id string join (project standing rule).
#
# INPUT / OUTPUT
#   --ko-atac-up-ko51   ko_comparison/ATAC/ko51_vs_wt_atac_up_regulated.tsv
#   --ko-atac-up-ko56   ko_comparison/ATAC/ko56_vs_wt_atac_up_regulated.tsv
#   --miniaid-gained    10_cooccupancy/atac_gained_peaks.bed
#   --wt-subclass-dir   frozen subclasses_bg (for the class label)
#   --outdir            output dir
#
#   Outputs in <OUTDIR>/:
#   Outputs in <OUTDIR>/ (each BED5: chrom,start,end,peak_id,subclass):
#     ko51_intersect_target.bed
#     ko56_intersect_target.bed
#     ko_reproducible_intersect_target.bed
#     ko_only_union.bed
#     ko_only_intersect.bed
#     ko51_only.bed
#     ko56_only.bed
#     miniaid_only_acute.bed
#     ko_miniaid_cross_counts.tsv   all eight counts + per-subclass breakdown
# =============================================================================
import argparse
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import pandas as pd


def load_ko_gained(up_regulated_path):
    """
    Load one KO clone's gained-ATAC set from its ALREADY-THRESHOLDED
    up_regulated file (ko*_vs_wt_atac_up_regulated.tsv), which HATKit has
    already filtered to LFC >= 1, q <= 0.05 vs WT. So this just reads the
    coordinates — no re-thresholding, because the file IS the gained set.

    Returns a BED3 frame (chrom, start 0-based, end). Column naming varies, so
    detect rather than assume; an all-header (empty) file returns 0 rows with a
    clear note rather than a silent empty join.
    """
    with open(up_regulated_path) as fh:
        first = fh.readline()
    sep = "\t" if "\t" in first else ","
    df = pd.read_csv(up_regulated_path, sep=sep, low_memory=False)
    df.columns = [str(c).lstrip("#").strip() for c in df.columns]

    if len(df) == 0:
        print(f"  NOTE: {os.path.basename(up_regulated_path)} is empty "
              f"(header only) — 0 gained peaks for this clone.", file=sys.stderr)
        return pd.DataFrame(columns=["chrom", "start", "end"])

    def find(*names):
        for c in df.columns:
            if str(c).lower().strip() in names:
                return c
        return None

    c, s, e = find("chr", "chrom", "chromosome"), find("start"), find("end", "stop")
    if not all((c, s, e)):
        raise ValueError(
            f"Cannot find chr/start/end in {os.path.basename(up_regulated_path)}. "
            f"Columns: {list(df.columns)[:12]}")
    out = df[[c, s, e]].copy()
    out.columns = ["chrom", "start", "end"]
    out["start"] = pd.to_numeric(out["start"], errors="coerce")
    out["end"]   = pd.to_numeric(out["end"],   errors="coerce")
    out = out.dropna().astype({"start": int, "end": int})
    out["start"] = out["start"] - 1   # HOMER 1-based -> 0-based BED
    return out

# ── Subclass-assignment helpers ──────────────────────────────────────────────
# These three (SUBCLASS_PRIORITY, load_subclass_beds, assign_subclass_by_intersect)
# are defined locally in step 23 rather than in utils. Rather than refactor the
# working step 23 or import from a module that doesn't export them, they are
# inlined here so this step is self-contained. If they ever move to utils,
# replace this block with an import. They must stay byte-consistent with 23's
# copies (same priority order, same least-to-most-specific "last write wins").
SUBCLASS_PRIORITY = [
    "atac_only",
    "nfya_only",
    "gata1_only",
    "bcl11a_only",
    "gata1_nfya",
    "bcl11a_nfya",
    "bcl11a_gata1",
    "bcl11a_gata1_nfya",
]


def load_subclass_beds(subclass_dir: str) -> dict:
    """{subclass_name: path_to_bed} for every .bed in the frozen subclass dir."""
    if not os.path.isdir(subclass_dir):
        sys.exit(f"ERROR: subclass dir not found: {subclass_dir}")
    subclasses = {}
    for fname in sorted(os.listdir(subclass_dir)):
        if fname.endswith(".bed"):
            subclasses[fname[:-4]] = os.path.join(subclass_dir, fname)
    return subclasses


def assign_subclass_by_intersect(peaks_df, subclass_paths, bt="bedtools"):
    """
    Assign each peak to its most specific WT subclass by bedtools intersect.
    peaks_df needs columns chr/start/end/peak_id (start/end HOMER 1-based).
    Least-to-most-specific priority, last write wins. Coordinate-based, never
    string-id — same rule as everywhere else in this pipeline.
    """
    result = pd.Series("unassigned", index=peaks_df.index, dtype=str)
    if peaks_df.empty or not subclass_paths:
        return result
    pb = peaks_df.copy()
    pb["bed_start"] = pb["start"].astype(int) - 1   # HOMER 1-based -> BED 0-based
    pb["bed_end"]   = pb["end"].astype(int)
    with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as fq:
        pb[["chr", "bed_start", "bed_end", "peak_id"]].to_csv(
            fq, sep="\t", header=False, index=False)
        query_path = fq.name
    try:
        for subclass in SUBCLASS_PRIORITY:
            bed = subclass_paths.get(subclass)
            if not bed or not os.path.isfile(bed):
                continue
            try:
                res = subprocess.run(
                    [bt, "intersect", "-a", query_path, "-b", bed, "-wa", "-u"],
                    capture_output=True, text=True, check=True)
            except subprocess.CalledProcessError as e:
                print(f"  WARNING: intersect failed for {subclass}: {e.stderr}",
                      file=sys.stderr)
                continue
            if not res.stdout.strip():
                continue
            hits = pd.read_csv(pd.io.common.StringIO(res.stdout), sep="\t",
                               header=None,
                               names=["chr", "bed_start", "bed_end", "peak_id"])
            ids = set(hits["peak_id"].astype(str))
            result[pb.index[pb["peak_id"].astype(str).isin(ids)]] = subclass
        return result
    finally:
        if os.path.exists(query_path):
            os.unlink(query_path)


def parse_args():
    p = argparse.ArgumentParser(description="KO<->miniAID gained-ATAC cross join")
    p.add_argument("--ko-atac-up-ko51", required=True,
                   help="ko_comparison/ATAC/ko51_vs_wt_atac_up_regulated.tsv "
                        "(ALREADY thresholded to LFC>=1, q<=0.05 vs WT)")
    p.add_argument("--ko-atac-up-ko56", required=True,
                   help="ko_comparison/ATAC/ko56_vs_wt_atac_up_regulated.tsv")
    p.add_argument("--miniaid-gained", required=True,
                   help="10_cooccupancy/atac_gained_peaks.bed")
    p.add_argument("--wt-subclass-dir", required=True,
                   help="frozen subclasses_bg for the WT co-occupancy label")
    p.add_argument("--bedtools-bin", default=os.environ.get("BEDTOOLS_BIN", "bedtools"))
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def _bedtools(bt, args_list):
    r = subprocess.run([bt] + args_list, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"bedtools {' '.join(args_list)} failed:\n{r.stderr}")
    return r.stdout


def _load_bed3(path):
    # miniAID gained bed is plain BED3+; read first 3 cols.
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            rows.append((f[0], int(f[1]), int(f[2])))
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def _read_bed3(txt):
    rows = [l.split("\t")[:3] for l in txt.strip().split("\n") if l.strip()]
    if not rows:
        return pd.DataFrame(columns=["chrom", "start", "end"])
    d = pd.DataFrame(rows, columns=["chrom", "start", "end"])
    d["start"] = d["start"].astype(int)
    d["end"] = d["end"].astype(int)
    return d


class SetOps:
    """
    Coordinate set algebra via bedtools, operating on BED3 frames. Every op is
    coordinate-overlap based (never peak-id string), matching the project rule.
    'a keep-overlapping b' = rows of a that overlap b (bedtools -u); 'a minus b'
    = rows of a with no overlap in b (bedtools -v). The A side's coordinates are
    always preserved, so downstream subclass labels attach to real peaks.
    """
    def __init__(self, bt, tmpdir):
        self.bt = bt
        self.tmp = tmpdir
        self._n = 0

    def _path(self, df):
        self._n += 1
        p = os.path.join(self.tmp, f"s{self._n}.bed")
        df[["chrom", "start", "end"]].sort_values(["chrom", "start"]).to_csv(
            p, sep="\t", header=False, index=False)
        return p

    def keep(self, a, b):
        """rows of a that OVERLAP b (a ∩ b, a-coords)."""
        if a.empty or b.empty:
            return pd.DataFrame(columns=["chrom", "start", "end"])
        return _read_bed3(_bedtools(
            self.bt, ["intersect", "-a", self._path(a), "-b", self._path(b), "-u"]))

    def minus(self, a, b):
        """rows of a with NO overlap in b (a \\ b, a-coords)."""
        if a.empty:
            return pd.DataFrame(columns=["chrom", "start", "end"])
        if b.empty:
            return a.copy()
        return _read_bed3(_bedtools(
            self.bt, ["intersect", "-a", self._path(a), "-b", self._path(b), "-v"]))

    def merge_both(self, a, b, d=250):
        """SYMMETRIC reproducible set: tag each clone's peaks, concat, sort,
        `bedtools merge -d <d> -c 4 -o distinct`, and keep only merged intervals
        whose support tag names BOTH clones. This matches the §2.6 merged-
        interval definition (default -d 250) and is symmetric in a/b, unlike
        keep() which is A-anchored. Returns merged BED3 intervals (both-clone).
        Revised 2026-09-21.
        """
        if a.empty or b.empty:
            return pd.DataFrame(columns=["chrom", "start", "end"])
        # tag then concat
        ta = a[["chrom", "start", "end"]].copy(); ta["tag"] = "A"
        tb = b[["chrom", "start", "end"]].copy(); tb["tag"] = "B"
        cat = pd.concat([ta, tb], ignore_index=True).sort_values(["chrom", "start"])
        p = os.path.join(self.tmp, f"catboth{self._n}.bed"); self._n += 1
        cat.to_csv(p, sep="\t", header=False, index=False)
        merged = _bedtools(self.bt, ["merge", "-d", str(d), "-i", p,
                                     "-c", "4", "-o", "distinct"])
        rows = []
        for line in merged.strip().split("\n"):
            if not line.strip():
                continue
            f = line.split("\t")
            tags = set(f[3].split(",")) if len(f) > 3 else set()
            if "A" in tags and "B" in tags:      # supported by BOTH clones
                rows.append((f[0], int(f[1]), int(f[2])))
        return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def label_and_write(df, subclass_paths, out_path):
    """Attach WT subclass labels and write BED5 (chrom,start,end,peak_id,subclass).
    Empty set -> empty file. Returns {subclass: count}."""
    if df.empty:
        open(out_path, "w").close()
        return {}
    peaks = df.copy()
    peaks["peak_id"] = (peaks["chrom"].astype(str) + "_"
                        + peaks["start"].astype(str) + "_"
                        + peaks["end"].astype(str))
    q = pd.DataFrame({
        "chr": peaks["chrom"],
        "start": peaks["start"].astype(int) + 1,   # BED 0-based -> HOMER 1-based
        "end": peaks["end"].astype(int),
        "peak_id": peaks["peak_id"],
    })
    sub = assign_subclass_by_intersect(q, subclass_paths)
    peaks["subclass"] = sub.values
    peaks[["chrom", "start", "end", "peak_id", "subclass"]].to_csv(
        out_path, sep="\t", header=False, index=False)
    return peaks["subclass"].value_counts().to_dict()


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    print("KO gained: from already-thresholded up_regulated files "
          "(LFC>=1, q<=0.05 vs WT, per clone)")

    k1  = load_ko_gained(args.ko_atac_up_ko51)   # KO51 gained
    k56 = load_ko_gained(args.ko_atac_up_ko56)   # KO56 gained
    T   = _load_bed3(args.miniaid_gained)        # miniAID target gained
    print(f"  KO51 gained: {len(k1)}  KO56 gained: {len(k56)}  "
          f"miniAID gained: {len(T)}")

    if k1.empty and k56.empty:
        print("  WARNING: both KO clones have 0 gained peaks — everything will "
              "be miniaid_only. Check the up_regulated inputs.", file=sys.stderr)

    subclass_paths = load_subclass_beds(args.wt_subclass_dir)

    with tempfile.TemporaryDirectory() as tmp:
        ops = SetOps(args.bedtools_bin, tmp)

        # ── Primitive KO sets ────────────────────────────────────────────────
        # Reproducible (both-clone) set: SYMMETRIC merged-interval definition
        # (§2.6), merge -d 250, keep intervals supported by BOTH clones. Replaces
        # the old KO51-anchored intersect; ~1,064 intervals, same basis as the
        # 4,058 union. Revised 2026-09-21.
        ko_repro = ops.merge_both(k1, k56, d=250)

        # ── 1-3: intersections WITH target (shared / immediate-direct) ───────
        i_ko51  = ops.keep(k1, T)           # K1  ∩ T
        i_ko56  = ops.keep(k56, T)          # K56 ∩ T
        # immediate: ACUTE peaks overlapping the reproducible set (T-anchored =
        # acute-peak frame -> ~81, consistent with the n=165 top bar). The SAME
        # set in the merged-interval frame is ~80 intervals (bottom bar). Both
        # emitted so the figure can say "81 acute peaks / 80 intervals".
        i_repro           = ops.keep(T, ko_repro)   # acute peaks in reproducible
        i_repro_intervals = ops.keep(ko_repro, T)   # reproducible intervals hit

        # ── 4-5: KO-only (chronic-only, not acute) — two-faced ───────────────
        # union \ T: a peak gained in EITHER clone and NOT acute. Compute as
        # (K1\T) ∪ (K56\T) via concat+sort+merge-free union of the two minus sets.
        k1_notT  = ops.minus(k1,  T)
        k56_notT = ops.minus(k56, T)
        ko_only_union = pd.concat([k1_notT, k56_notT], ignore_index=True) \
            .drop_duplicates(subset=["chrom", "start", "end"]) \
            .sort_values(["chrom", "start"]).reset_index(drop=True)
        # intersect \ T: gained in BOTH clones and NOT acute.
        ko_only_inter = ops.minus(ko_repro, T)

        # ── 6-7: clone-PRIVATE KO-only (definition B: \ T \ other clone) ─────
        ko51_only = ops.minus(k1_notT,  k56)    # K1 \ T \ K56
        ko56_only = ops.minus(k56_notT, k1)     # K56 \ T \ K1

        # ── 8: acute-only (target not in EITHER KO clone) ────────────────────
        mini_only = ops.minus(ops.minus(T, k1), k56)   # T \ K1 \ K56

        outputs = [
            ("ko51_intersect_target",            i_ko51),
            ("ko56_intersect_target",            i_ko56),
            ("ko_reproducible_intersect_target", i_repro),
            ("ko_reproducible_intervals_hit",    i_repro_intervals),
            ("ko_only_union",                    ko_only_union),
            ("ko_only_intersect",                ko_only_inter),
            ("ko51_only",                        ko51_only),
            ("ko56_only",                        ko56_only),
            ("miniaid_only_acute",               mini_only),
        ]

        subs = {}
        for name, df in outputs:
            subs[name] = label_and_write(
                df, subclass_paths, os.path.join(args.outdir, f"{name}.bed"))

    # ── counts TSV with per-subclass breakdown ───────────────────────────────
    counts_path = os.path.join(args.outdir, "ko_miniaid_cross_counts.tsv")
    all_sub = sorted(set().union(*[set(s) for s in subs.values()])) if subs else []
    name_to_df = dict(outputs)
    with open(counts_path, "w") as fh:
        fh.write("class\tn_peaks\t" + "\t".join(all_sub) + "\n")
        # Total acute-gained peaks (T). The figure derives one_clone as
        # (acute_target_total - acute_only) - immediate, a clean MECE split that
        # avoids frame-mismatched inclusion-exclusion. Revised 2026-09-21.
        fh.write(f"acute_target_total\t{len(T)}\t" + "\t".join("0" for _ in all_sub) + "\n")
        for name, df in outputs:
            per = "\t".join(str(subs[name].get(s, 0)) for s in all_sub)
            fh.write(f"{name}\t{len(df)}\t{per}\n")

    print("  ── intersections with target (shared) ──")
    print(f"    ko51 ∩ target:              {len(i_ko51)}")
    print(f"    ko56 ∩ target:              {len(i_ko56)}")
    print(f"    reproducible ∩ target:      {len(i_repro)}")
    print("  ── KO-only (chronic-only) ──")
    print(f"    ko_only_union:              {len(ko_only_union)}")
    print(f"    ko_only_intersect:          {len(ko_only_inter)}")
    print(f"    ko51_only (clone-private):  {len(ko51_only)}")
    print(f"    ko56_only (clone-private):  {len(ko56_only)}")
    print("  ── acute-only ──")
    print(f"    miniaid_only:               {len(mini_only)}")
    print(f"  → {counts_path}")
    print("24_ko_miniaid_cross: done")


if __name__ == "__main__":
    main()
