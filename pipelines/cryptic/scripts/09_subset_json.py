#!/usr/bin/env python3
"""
09_subset_json.py  —  restrict the ISM delta JSONs to the cryptic set,
and flag any cryptic peak that has NO ISM window.

Two jobs:
  1. SUBSET. Keep only the JSON windows whose 500bp span center-contains a
     cryptic peak. Writes one restricted JSON per input, same ISM values,
     fewer regions (no retraining, no rescoring).
  2. COVERAGE GUARD. Every cryptic peak SHOULD have an ISM window (center+/-250)
     in the full JSONs. Any that don't were never scored — they'd vanish from
     the figures silently. This step writes those to `missing_ism.bed` and
     prints a loud warning telling you to rerun ISM on that bed and re-run 09.
     (Step 13's registry hard-asserts full coverage; this is the early, actionable
     signal.)

Region<->peak rule is the pipeline standard: a window covers a peak if the
window span contains the peak CENTER (mirrors effective_span / subset).

Config (wrapper exports; --flags override):
  TREATED_JSON_FULL + UNTREATED_JSON_FULL  -> --json
  CRYPTIC_BED                              -> --bed
  DATA/ism                                 -> --outdir

Fold-in of chrombpnet_subset_json_by_bed.py: os.environ inputs, adds the
coverage guard + rerun bed + loud warning, drops stale 121/94 language.
"""
import argparse
import json
import os
import sys
from pathlib import Path


def load_peaks(bed_path):
    """Return list of (chrom, start, end) and a per-chrom sorted index."""
    peaks, by_chrom = [], {}
    with open(bed_path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            f = line.split("\t")
            if len(f) < 3:
                continue
            try:
                c, s, e = f[0], int(f[1]), int(f[2])
            except ValueError:
                continue
            peaks.append((c, s, e))
            by_chrom.setdefault(c, []).append((s, e))
    for c in by_chrom:
        by_chrom[c].sort()
    return peaks, by_chrom


def parse_key(key):
    chrom, coords = key.split(":")
    s, e = coords.split("-")
    return chrom, int(s), int(e)


def windows_by_chrom(all_keys):
    """{chrom: [(win_start, win_end), ...]} from JSON region keys."""
    wbc = {}
    for k in all_keys:
        try:
            c, s, e = parse_key(k)
        except ValueError:
            continue
        wbc.setdefault(c, []).append((s, e))
    return wbc


def window_covers_center(wbc, chrom, center):
    """True if any JSON window on chrom center-contains `center`."""
    for (ws, we) in wbc.get(chrom, []):
        if ws <= center < we:
            return True
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", nargs="+",
                    default=[p for p in (os.environ.get("TREATED_JSON_FULL"),
                                         os.environ.get("UNTREATED_JSON_FULL")) if p],
                    help="full delta JSON(s) (env: TREATED/UNTREATED_JSON_FULL)")
    ap.add_argument("--bed", default=os.environ.get("CRYPTIC_BED"),
                    help="frozen cryptic BED (env: CRYPTIC_BED)")
    ap.add_argument("--outdir", default=os.path.join(os.environ.get("DATA", "."), "ism"),
                    help="output dir (env: DATA/ism)")
    ap.add_argument("--keep-names", action="store_true", default=True,
                    help="keep original filenames in --outdir")
    a = ap.parse_args()
    if not a.json or not a.bed:
        ap.error("need --json and --bed (or the env vars)")

    outdir = Path(a.outdir); outdir.mkdir(parents=True, exist_ok=True)
    peaks, _ = load_peaks(a.bed)
    n_cryptic = len(peaks)
    print(f"cryptic set: {n_cryptic} peaks from {a.bed}")

    # --- union of window keys across all input JSONs -------------------------
    all_keys = set()
    loaded = {}
    for jp in a.json:
        with open(jp) as fh:
            d = json.load(fh)
        loaded[jp] = d
        all_keys.update(d.keys())
    wbc = windows_by_chrom(all_keys)

    # --- COVERAGE GUARD: cryptic peaks with no ISM window --------------------
    missing = []
    for (c, s, e) in peaks:
        center = (s + e) // 2
        if not window_covers_center(wbc, c, center):
            missing.append((c, s, e))

    n_missing = len(missing)
    n_covered = n_cryptic - n_missing
    print(f"ISM coverage: {n_covered}/{n_cryptic} cryptic peaks have an ISM window")

    if n_missing:
        miss_bed = outdir / "missing_ism.bed"
        with open(miss_bed, "w") as fh:
            for (c, s, e) in missing:
                fh.write(f"{c}\t{s}\t{e}\n")
        bar = "#" * 72
        loud = (
            f"\n{bar}\n"
            f"# WARNING: {n_missing} of {n_cryptic} cryptic peaks have NO ISM scores.\n"
            f"# The figures will UNDER-REPRESENT the cryptic set until this is fixed.\n"
            f"#\n"
            f"# Wrote the missing peaks to:\n"
            f"#     {miss_bed}\n"
            f"#\n"
            f"# Rerun ISM on that bed with the SAME model checkpoints, ISM command,\n"
            f"# and conventions Minzhang used (see upstream/), merge the resulting\n"
            f"# delta JSON into the full JSON(s), then re-run from step 09.\n"
            f"{bar}\n"
        )
        # loud on stdout (and stderr, so it survives a redirect either way)
        print(loud)
        print(loud, file=sys.stderr)
    else:
        print("ISM coverage complete — every cryptic peak has an ISM window.")

    # --- SUBSET: keep windows whose center-contains a cryptic peak -----------
    _, peaks_by_chrom = load_peaks(a.bed)

    def window_has_peak(key):
        c, ws, we = parse_key(key)
        for (ps, pe) in peaks_by_chrom.get(c, []):
            if ws <= (ps + pe) // 2 < we:
                return True
        return False

    for jp, d in loaded.items():
        kept = {k: v for k, v in d.items() if window_has_peak(k)}
        out_path = outdir / Path(jp).name
        with open(out_path, "w") as fh:
            json.dump(kept, fh)
        print(f"  {Path(jp).name}: {len(d)} -> {len(kept)} regions  ->  {out_path}")


if __name__ == "__main__":
    main()
