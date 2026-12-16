#!/usr/bin/env python3
"""
22_freeze.py
Freeze Chapter 4. Left-join every per-peak annotation onto the canonical gained
set (step 17) and emit ONE table that Chapter 5 binds to.

WHAT THIS IS FOR
    Ch4's results currently live in four places: the gained set (17), ChromHMM +
    mark overlap (18), the literal motif scan (19), and the FIMO PWM scan (16).
    Without this step, Ch5 would have to know about all of them and join them
    itself. This does the join once, on peakID, and emits the agreed schema. Ch5
    becomes a load-and-join instead of a reconciliation -- and if the miniAID
    pipeline emits the same schema, the three-way comparison is nearly free.

    This is also the freeze: the artifact that says "Ch4 is done, bind to this"
    rather than reaching into individual step directories.

PURE CONSUMER
    Reads frozen upstream artifacts. Computes no new biology, opens no bigWigs,
    calls no peaks. Joins on peakID only -- every annotator is already keyed to
    step 17's peakID space, which was itself built by coordinate merge. Nothing
    here touches miniAID.

NF-YA PARTITION -- COLUMN-LEVEL, matching step 17's actual design
    Step 17 emits BOTH subclass schemes as COLUMNS of ONE file: 'subclass'
    (4-class BCL11A x GATA1) and 'subclass_nfya' (8-class), produced in one pass
    by assign_subclass_dual() via independent BED-level assignments.

    The previous version of this step expected a separate file at
    <17>/nfya/gained_set_nfya.tsv, which step 17 has never written. Two
    consequences, both silent:
      (1) the NF-YA supplement freeze could never run -- it printed a NOTE and
          exited 0;
      (2) the primary freeze kept every column of the base, so
          ko_gained_frozen.tsv -- the Ch5 contract, which is supposed to be
          NF-YA-free -- carried subclass_nfya anyway.
    The partition was inverted: NF-YA in the primary, no supplement at all.

    Both views are now PROJECTED from step 17's single file, each selecting its
    own subclass column and dropping the other. Neither is parsed out of the
    other's output; both derive from the same natively-computed source.

JOIN SAFETY
    A left join must not change the row count. Duplicate peakIDs in an annotator
    would silently EXPAND the table (and inflate every downstream count), so
    duplicates are detected and the step fails rather than emitting a quietly
    wrong freeze. Join coverage is reported per annotator: a low number means an
    upstream step ran on a different peak set, not that the biology is sparse.

MISSING ANNOTATORS
    If 16, 18 or 19 have not run, their columns are simply absent and the step
    still emits a (smaller) table, recording the gap in the manifest. A partial
    freeze is useful; a silently-wrong one is not.

Outputs (to STEP_OUT_DIR):
    ko_gained_frozen.tsv        THE Ch5 contract (4-class subclass, NF-YA-free)
    ko_gained_frozen.bed        chrom/start/end/peakID, sorted
    freeze_manifest.tsv         provenance: source, rows, columns, coverage
    nfya/ko_gained_frozen_nfya.tsv   same rows, 8-class subclass_nfya
    nfya/ko_gained_frozen_nfya.bed
"""

import os
import sys

import pandas as pd

RUN_DIR = os.environ.get("RUN_DIR", ".")
OUT = os.environ.get("STEP_OUT_DIR", os.path.join(RUN_DIR, "22_freeze"))
os.makedirs(OUT, exist_ok=True)

# DIRECTION (gained|lost) selects which set is frozen. gained is the default and
# is byte-identical to the pre-parameter behaviour. For lost, the wrapper points
# the *_STEP_DIR vars at the 17/16/18/19_lost_* dirs; this only changes the base
# filename (lost_set.tsv) and the output name (ko_lost_frozen.tsv).
DIRECTION = os.environ.get("DIRECTION", "gained").strip().lower()
if DIRECTION not in ("gained", "lost"):
    sys.exit(f"ERROR: DIRECTION must be 'gained' or 'lost', got '{DIRECTION}'")
_SETNAME  = f"{DIRECTION}_set"                 # gained_set / lost_set
_FROZEN   = f"ko_{DIRECTION}_frozen"           # ko_gained_frozen / ko_lost_frozen

# Per-direction default step dirs, overridable by the wrapper.
_g_default = "17_gained_set"  if DIRECTION == "gained" else "17_lost_set"
_c_default = "18_chromatin_context" if DIRECTION == "gained" else "18_lost_chromatin_context"
_m_default = "19_motif_scan"  if DIRECTION == "gained" else "19_lost_motif_scan"
_f_default = "16_fimo_scan"   if DIRECTION == "gained" else "16_lost_fimo_scan"
GAINED_STEP = os.environ.get("GAINED_STEP_DIR", os.path.join(RUN_DIR, _g_default))
CTX_STEP    = os.environ.get("CTX_STEP_DIR",    os.path.join(RUN_DIR, _c_default))
MOTIF_STEP  = os.environ.get("MOTIF_STEP_DIR",  os.path.join(RUN_DIR, _m_default))
FIMO_STEP   = os.environ.get("FIMO_STEP_DIR",   os.path.join(RUN_DIR, _f_default))

BASE_TSV = os.path.join(GAINED_STEP, f"{_SETNAME}.tsv")

SUBCLASS_PRIMARY = "subclass"
SUBCLASS_NFYA    = "subclass_nfya"

# (label, primary path, nfya path or None, description)
# nfya path is used only by the supplement freeze; None means "same file for
# both views" (chromHMM / marks / literal motif carry no NF-YA-specific split).
ANNOTATORS = [
    ("chromHMM",
     os.path.join(CTX_STEP, "chromHMM_by_peak.tsv"), None,
     "ChromHMM 10- and 25-state dominant state per peak (step 18)"),
    ("marks",
     os.path.join(CTX_STEP, "marks_by_peak.tsv"), None,
     "WT histone mark overlap flags, collapsed by core mark (step 18)"),
    ("motif",
     os.path.join(MOTIF_STEP, "motif_by_peak.tsv"), None,
     "Literal BCL11A motif count/presence within peak spans (step 19)"),
    ("fimo",
     os.path.join(FIMO_STEP, "fimo_by_peak.tsv"),
     os.path.join(FIMO_STEP, "nfya", "fimo_by_peak_nfya.tsv"),
     "FIMO PWM motif hits within peak spans (step 16); "
     "compare bcl11a_fimo vs step 19's literal bcl11a_motif -- disagreement is "
     "PWM quality, not biology"),
]


def load_base(path, keep_col, drop_col):
    """Project step 17's dual-column gained set onto one subclass scheme."""
    if not os.path.exists(path):
        sys.exit(f"ERROR: gained set not found: {path}\nRun step 17 first.")
    df = pd.read_csv(path, sep="\t")
    if "peakID" not in df.columns:
        sys.exit(f"ERROR: {path} has no peakID column")
    if df["peakID"].duplicated().any():
        sys.exit(f"ERROR: duplicate peakIDs in {path} — the gained set is not canonical")
    if keep_col not in df.columns:
        sys.exit(f"ERROR: {path} missing expected column '{keep_col}'. "
                 f"Step 17 emits both '{SUBCLASS_PRIMARY}' and '{SUBCLASS_NFYA}'; "
                 f"columns present: {list(df.columns)}")
    if drop_col and drop_col in df.columns:
        df = df.drop(columns=[drop_col])
    return df


def join_annotator(df, label, path, manifest):
    if not os.path.exists(path):
        print(f"  SKIP {label}: not found ({path})")
        manifest.append({"source": label, "path": path, "status": "MISSING",
                         "rows": 0, "columns_added": "", "peaks_annotated": 0,
                         "pct_annotated": 0.0})
        return df

    ann = pd.read_csv(path, sep="\t")
    if "peakID" not in ann.columns:
        sys.exit(f"ERROR: {path} has no peakID column — cannot join")

    # A duplicate peakID would expand the table on a left join and silently
    # inflate every downstream count.
    dups = ann["peakID"].duplicated().sum()
    if dups:
        sys.exit(f"ERROR: {path} has {dups} duplicate peakID(s). A left join would "
                 f"expand the freeze. Fix the upstream step; refusing to emit.")

    new_cols = [c for c in ann.columns if c != "peakID"]
    collide = [c for c in new_cols if c in df.columns]
    if collide:
        sys.exit(f"ERROR: {label} would overwrite existing column(s): {collide}")

    n_before = len(df)
    df = df.merge(ann, on="peakID", how="left")
    if len(df) != n_before:
        sys.exit(f"ERROR: join with {label} changed row count "
                 f"{n_before} -> {len(df)}. Refusing to emit.")

    n_ann = int(df[new_cols[0]].notna().sum()) if new_cols else 0
    pct = n_ann / n_before * 100 if n_before else 0.0
    flag = "  <-- LOW: did this step run on a different peak set?" if pct < 50 else ""
    print(f"  {label:<10} {len(ann):>7} rows | +{len(new_cols)} cols | "
          f"{n_ann}/{n_before} peaks annotated ({pct:.1f}%){flag}")
    manifest.append({"source": label, "path": path, "status": "OK",
                     "rows": len(ann), "columns_added": ",".join(new_cols),
                     "peaks_annotated": n_ann, "pct_annotated": round(pct, 2)})
    return df


def freeze(keep_col, drop_col, out_tsv, out_bed, manifest, tag, scheme):
    print(f"\n=== {tag} ===")
    df = load_base(BASE_TSV, keep_col, drop_col)
    print(f"  base       {len(df):>7} rows | {len(df.columns)} cols | {BASE_TSV}")
    print(f"             subclass column: '{keep_col}'"
          + (f"  (dropped '{drop_col}')" if drop_col else ""))
    manifest.append({"source": f"{_SETNAME}[{keep_col}]", "path": BASE_TSV,
                     "status": "OK", "rows": len(df),
                     "columns_added": ",".join(df.columns),
                     "peaks_annotated": len(df), "pct_annotated": 100.0})

    for label, path, nfya_path, _ in ANNOTATORS:
        use = nfya_path if (scheme == "nfya" and nfya_path) else path
        df = join_annotator(df, label, use, manifest)

    # peakID first: it is the join key for everything downstream
    cols = ["peakID"] + [c for c in df.columns if c != "peakID"]
    df = df[cols].sort_values(["chrom", "start"]).reset_index(drop=True)
    df.to_csv(out_tsv, sep="\t", index=False)
    print(f"  -> {out_tsv}  ({len(df)} rows x {len(df.columns)} cols)")

    if out_bed:
        df[["chrom", "start", "end", "peakID"]].to_csv(
            out_bed, sep="\t", header=False, index=False)
        print(f"  -> {out_bed}")
    return df


manifest = []

# PRIMARY: NF-YA-exclusive, 4-class subclass. This is the Ch5 contract.
frozen = freeze(SUBCLASS_PRIMARY, SUBCLASS_NFYA,
                os.path.join(OUT, f"{_FROZEN}.tsv"),
                os.path.join(OUT, f"{_FROZEN}.bed"),
                manifest, "FREEZE — PRIMARY (BCL11A x GATA1)", scheme="primary")

# Guard the contract: the primary must not carry the NF-YA subclass column.
if SUBCLASS_NFYA in frozen.columns:
    sys.exit(f"ERROR: primary freeze still carries '{SUBCLASS_NFYA}'. "
             f"The NF-YA partition is inverted; refusing to emit.")

# SUPPLEMENT: same rows, NF-YA-aware subclass. Projected natively from the same
# step-17 file, not parsed out of the primary.
_base_cols = pd.read_csv(BASE_TSV, sep="\t", nrows=0).columns
if SUBCLASS_NFYA in _base_cols:
    nfya_dir = os.path.join(OUT, "nfya")
    os.makedirs(nfya_dir, exist_ok=True)
    frozen_nfya = freeze(SUBCLASS_NFYA, SUBCLASS_PRIMARY,
                         os.path.join(nfya_dir, f"{_FROZEN}_nfya.tsv"),
                         os.path.join(nfya_dir, f"{_FROZEN}_nfya.bed"),
                         manifest, "FREEZE — NF-YA-aware supplement [nfya/]",
                         scheme="nfya")
    if len(frozen_nfya) != len(frozen):
        sys.exit(f"ERROR: supplement has {len(frozen_nfya)} rows vs primary "
                 f"{len(frozen)}. Same base — they must match.")
else:
    print(f"\n  NOTE: {BASE_TSV} has no '{SUBCLASS_NFYA}' column — skipping NF-YA "
          f"supplement. (Step 17 emits it; an older gained_set.tsv may not.)")

man_path = os.path.join(OUT, "freeze_manifest.tsv")
pd.DataFrame(manifest).to_csv(man_path, sep="\t", index=False)
print(f"\nManifest: {man_path}")

missing = sorted({m["source"] for m in manifest if m["status"] == "MISSING"})
if missing:
    print(f"\n  WARNING: partial freeze — missing annotator(s): {', '.join(missing)}")
    print("           Ch5 will not see those columns. Run the step(s) and re-freeze.")

print("\n=== Ch5 contract ===")
print(f"  {os.path.join(OUT, _FROZEN + '.tsv')}")
print(f"  {len(frozen)} peaks x {len(frozen.columns)} columns, keyed on peakID")
print("  columns: " + ", ".join(frozen.columns))
print("\n22_freeze complete.")
