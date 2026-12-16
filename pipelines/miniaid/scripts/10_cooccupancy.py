#!/usr/bin/env python3
"""
10_cooccupancy.py
Call differential ATAC peaks and assign them to WT co-occupancy subclasses.

Was 10_cooccupancy.sh — a bash wrapper around an embedded python heredoc plus a
bedtools loop. Rewritten as Python so it can use scripts/utils.py, which is
where the subclass schema, the column detection and the coordinate conversion
now live.

── WHAT WAS WRONG ───────────────────────────────────────────────────────────
 1. HOMER coordinates went straight into BED files with no 1-based -> 0-based
    conversion, contradicting this project's own standing rule. Step 18 did the
    conversion; steps 10 and 19 did not. The 1bp shift rarely flips an
    `intersect -u` call on a 200bp peak, but every downstream getfasta — i.e.
    everything FIMO sees — was off-register.
 2. Nothing checked the LFC sign. The column is "bg vs. target Log2 Fold
    Change"; the name does not say which condition is the numerator. If the
    sign is inverted, gained and lost swap and the entire chapter inverts
    silently. See EXPECTED_GAINED_ATAC.
 3. Class names had drifted: the key "gata1_bcl11a" pointed at the file
    "bcl11a_gata1.bed", and "triple" meant "bcl11a_gata1_nfya". Four spellings
    of the same class existed across steps 10/11/12/13/17/18/19.
 4. Only ONE flat 7-class scheme was emitted. The locked design is a 4-class
    NF-YA-EXCLUSIVE primary plus an 8-class NF-YA-INCLUSIVE parallel view in
    nfya/, both assigned natively.
 5. ANNOTATION_DIR was a required argument that the body never referenced.
 6. Thresholding used nominal p. ATAC is FDR-defined in this chapter.

Outputs (<OUTDIR>/):
    atac_gained_peaks.bed        BED4, 0-based, col4 = chrom_start_end
    atac_lost_peaks.bed
    atac_all_peaks.bed
    atac_da_table.tsv            peak_id/chrom/start/end/lfc/pval/da_category/
                                 subclass(4-class)/subclass_nfya(8-class)
    cooccupancy_counts.tsv       PRIMARY: da_category x 4-class
    nfya/cooccupancy_counts_nfya.tsv   8-class view
    <da_cat>_in_<class>.bed      per-class BEDs (4-class)
    nfya/<da_cat>_in_<class>_nfya.bed  per-class BEDs (8-class)

The peak_id written here is derived from 0-BASED coordinates, so step 15's
normalize_bed() regenerates byte-identical ids from these BEDs and step 20 can
join the two on peak_id exactly.
"""

import argparse
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import pandas as pd

from utils import (
    BG_SUBCLASS_HIERARCHY,
    FULL_SUBCLASS_HIERARCHY,
    UNASSIGNED,
    assert_gained_count,
    assign_subclass_dual,
    call_da,
    verify_contigs_df,
    homer_to_bed,
    load_homer_deseq2,
    nfya_name,
    nfya_outdir,
    peak_id_from_coords,
    pval_mode,
)


def parse_args():
    p = argparse.ArgumentParser(description="ATAC DA calls + WT subclass assignment")
    p.add_argument("--deseq2-atac", required=True)
    p.add_argument("--wt-subclass-dir", required=True,
                   help="NF-YA-INCLUSIVE 8-class source (wt_comparison/subclasses/)")
    p.add_argument("--outdir", required=True)
    p.add_argument("--lfc-thresh", type=float, default=1.0)
    p.add_argument("--pval-thresh", type=float, default=0.05)
    p.add_argument("--contig-filter",
                   default=os.environ.get("CONTIG_FILTER", "canonical"),
                   choices=["canonical", "primary", "none"],
                   help="Must match 04b's filter.")
    p.add_argument("--hatkit-up", default="",
                   help="HATKit up-regulated set (e.g. 14_atac_up_regulated.tsv). "
                        "Validates the LFC sign by coordinate overlap.")
    return p.parse_args()


def write_bed(df, path):
    """BED4, 0-based, col4 = chrom_start_end derived from the 0-based coords."""
    bed = df[["chrom", "start", "end", "peak_id"]].copy()
    bed = bed.sort_values(["chrom", "start"])
    bed.to_csv(path, sep="\t", header=False, index=False)
    return len(bed)


def load_hatkit_set(path):
    """
    Load a HATKit directional set (e.g. 14_atac_up_regulated.tsv) as 0-based
    intervals. Column naming varies, so detect rather than assume, and fail
    with the column list rather than silently returning nothing.
    """
    with open(path) as fh:
        first = fh.readline()
    sep = "\t" if "\t" in first else ","
    df = pd.read_csv(path, sep=sep, low_memory=False)
    df.columns = [str(c).lstrip("#").strip() for c in df.columns]

    def find(*names):
        for c in df.columns:
            if str(c).lower().strip() in names:
                return c
        return None

    c, s, e = find("chr", "chrom", "chromosome"), find("start"), find("end", "stop")
    if not all((c, s, e)):
        raise ValueError(
            f"Cannot find chr/start/end in {os.path.basename(path)}. "
            f"Columns: {list(df.columns)[:12]}")
    out = df[[c, s, e]].copy()
    out.columns = ["chrom", "start", "end"]
    out["start"] = pd.to_numeric(out["start"], errors="coerce")
    out["end"] = pd.to_numeric(out["end"], errors="coerce")
    out = out.dropna().astype({"start": int, "end": int})

    # HATKit peak tables follow HOMER's 1-based convention. If these are
    # already 0-based the overlap test is off by one bp, which cannot flip a
    # verdict built on hundreds of peaks.
    out["start"] = out["start"] - 1
    return out


def validate_lfc_sign(gained, lost, hatkit_up_path):
    """
    Check the LFC sign against a HATKit directional set by COORDINATE OVERLAP.

    Stronger than the count guard: an inversion is detected even when gained
    and lost are similarly sized, because it asks which of OUR sets actually
    lands on THEIR up-regulated peaks.

    The column step 10 reads is "bg vs. target Log2 Fold Change" — the name
    does not state its numerator, and nothing else in this pipeline checks.
    """
    print(f"\n  Validating LFC sign against {os.path.basename(hatkit_up_path)}")
    up = load_hatkit_set(hatkit_up_path)
    print(f"    HATKit up-regulated: {len(up)} peaks")
    if len(up) == 0:
        print("    empty — skipping validation", file=sys.stderr)
        return

    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as fh:
        up.sort_values(["chrom", "start"]).to_csv(fh, sep="\t", header=False, index=False)
        up_path = fh.name

    def frac_overlapping(df, label):
        if len(df) == 0:
            return 0.0
        with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as fh:
            (df[["chrom", "start", "end"]].sort_values(["chrom", "start"])
             .to_csv(fh, sep="\t", header=False, index=False))
            p = fh.name
        try:
            res = subprocess.run(["bedtools", "intersect", "-a", p, "-b", up_path, "-u"],
                                 capture_output=True, text=True, check=True)
            n = len([l for l in res.stdout.splitlines() if l.strip()])
        finally:
            os.unlink(p)
        f = n / len(df)
        print(f"    {label}: {n}/{len(df)} overlap the HATKit up set ({f:.1%})")
        return f

    try:
        f_gain = frac_overlapping(gained, "our GAINED")
        f_lost = frac_overlapping(lost, "our LOST  ")
    finally:
        os.unlink(up_path)

    if f_gain >= f_lost and f_gain > 0.5:
        print(f"    LFC SIGN OK: our gained set is the one landing on HATKit's "
              f"up-regulated peaks ({f_gain:.1%} vs {f_lost:.1%}).")
        return
    if f_lost > f_gain:
        raise RuntimeError(
            f"LFC SIGN INVERTED. Our LOST set overlaps HATKit's UP-regulated "
            f"peaks more than our gained set does ({f_lost:.1%} vs {f_gain:.1%}).\n"
            f"  'bg vs. target Log2 Fold Change' is signed the opposite way to "
            f"the assumption in call_da(): positive lfc is NOT gained.\n"
            f"  Every gained/lost label downstream of step 10 is reversed. Stop.")
    raise RuntimeError(
        f"LFC sign INDETERMINATE: gained {f_gain:.1%} / lost {f_lost:.1%} overlap "
        f"with HATKit's up set. Neither is convincing. Check that "
        f"{os.path.basename(hatkit_up_path)} is the right file and was called on "
        f"the same peak universe.")


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    os.environ.setdefault("STEP_OUT_DIR", args.outdir)

    print(f"10_cooccupancy: output -> {args.outdir}")
    print(f"  ATAC p-value mode: {pval_mode('atac')}")

    # ── Load and call DA ─────────────────────────────────────────────────────
    df = load_homer_deseq2(args.deseq2_atac, assay="atac")
    if not {"chrom", "start", "end"}.issubset(df.columns):
        sys.exit("ERROR: DESeq2 ATAC file has no chrom/start/end columns")

    # Upstream consensus_peakset.sh now canonicalizes at the chokepoint, so this
    # is a verify-and-warn safety assert, not the source of truth. It still
    # filters as a fallback so a stray non-canonical DA peak can never silently
    # become `unassigned` (which would conflate "no TF bound" with "contig we
    # dropped"), and it WARNS loudly if it has to act — a non-zero removal here
    # means this consumer and 04b disagree, the exact divergence the mask is
    # meant to prevent. 04b and 10 stay mutually consistent by calling the same
    # verify on the same rule.
    df = verify_contigs_df(df, args.contig_filter, label="DA-universe peaks")

    # call_da returns boolean MASKS, not filtered frames. len(mask) is the row
    # count of the whole table, so len() here would hand the guard ~50000
    # instead of the gained count — it would fire on every run and get
    # switched off, which is worse than not having it.
    gained_mask, lost_mask = call_da(df, args.lfc_thresh, args.pval_thresh)
    n_gained, n_lost = int(gained_mask.sum()), int(lost_mask.sum())

    # Fails loudly on an inverted sign if EXPECTED_GAINED_ATAC is set;
    # otherwise logs the counts so the first run answers the question by eye.
    assert_gained_count(n_gained, n_lost)

    # Stronger check, when a HATKit directional set is available: ask which of
    # OUR sets actually lands on THEIR verified up-regulated peaks. Runs before
    # any BED is written, so an inverted sign stops the step rather than
    # propagating reversed labels into 14, 15 and 20.
    if args.hatkit_up:
        d0 = homer_to_bed(df)
        validate_lfc_sign(d0[gained_mask.values], d0[lost_mask.values],
                          args.hatkit_up)
    else:
        print("  (no --hatkit-up given; LFC sign not validated against a "
              "verified directional set)")

    # ── HOMER 1-based -> 0-based BEFORE anything spatial ─────────────────────
    df0 = homer_to_bed(df)
    df0["peak_id"] = peak_id_from_coords(df0)
    df0["da_category"] = "stable"
    sig = df0["pval"] <= args.pval_thresh
    df0.loc[sig & (df0["lfc"] >= args.lfc_thresh), "da_category"] = "gained"
    df0.loc[sig & (df0["lfc"] <= -args.lfc_thresh), "da_category"] = "lost"

    # ── Assign to BOTH schemes natively ──────────────────────────────────────
    print("\nAssigning WT co-occupancy subclasses (both schemes):")
    df0 = assign_subclass_dual(df0, src_dir=args.wt_subclass_dir)

    # ── DA peak BEDs (consumed by steps 14 and 15) ───────────────────────────
    print()
    for label, sub in (("gained", df0[df0["da_category"] == "gained"]),
                       ("lost",   df0[df0["da_category"] == "lost"]),
                       ("all",    df0)):
        p = os.path.join(args.outdir, f"atac_{label}_peaks.bed")
        n = write_bed(sub, p)
        print(f"  Wrote {os.path.basename(p)}: {n} peaks")

    # ── Full table ───────────────────────────────────────────────────────────
    cols = ["peak_id", "chrom", "start", "end", "lfc", "pval",
            "da_category", "subclass", "subclass_nfya"]
    tbl = os.path.join(args.outdir, "atac_da_table.tsv")
    df0[cols].to_csv(tbl, sep="\t", index=False)
    print(f"  Wrote {os.path.basename(tbl)}: {len(df0)} peaks")

    # ── Counts + per-class BEDs, both schemes ────────────────────────────────
    nf_dir = nfya_outdir(args.outdir)
    cats = ["gained", "lost", "stable"]

    for scheme_col, hierarchy, outdir, fname in (
        ("subclass", BG_SUBCLASS_HIERARCHY, args.outdir, "cooccupancy_counts.tsv"),
        ("subclass_nfya", FULL_SUBCLASS_HIERARCHY, nf_dir,
         nfya_name("cooccupancy_counts.tsv")),
    ):
        rows = []
        for cat in cats:
            sub_cat = df0[df0["da_category"] == cat]
            for cls in list(hierarchy) + [UNASSIGNED]:
                sel = sub_cat[sub_cat[scheme_col] == cls]
                rows.append({"da_category": cat, "wt_class": cls, "count": len(sel)})
                if len(sel) and cat in ("gained", "lost"):
                    stem = f"{cat}_in_{cls}.bed"
                    if scheme_col == "subclass_nfya":
                        stem = nfya_name(stem)
                    write_bed(sel, os.path.join(outdir, stem))
        cnt = pd.DataFrame(rows)
        cnt.to_csv(os.path.join(outdir, fname), sep="\t", index=False)

        tag = "PRIMARY (4-class, NF-YA-exclusive)" if scheme_col == "subclass" \
            else "SUPPLEMENT (8-class, NF-YA-inclusive)"
        print(f"\n{tag} — {os.path.join(os.path.basename(outdir), fname)}")
        wide = cnt.pivot(index="wt_class", columns="da_category", values="count")
        print(wide.reindex(list(hierarchy) + [UNASSIGNED]).to_string())

    print("\n10_cooccupancy: done")


if __name__ == "__main__":
    main()
