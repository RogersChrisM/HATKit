#!/usr/bin/env python3
"""
13_anchor_registry.py  —  recompute every headline number from the frozen
artifacts on disk and assert it matches the config. Fails the run (exit 1) on
any mismatch, so no figure or manuscript number can drift from what's actually
there.

Checks:
  1. cryptic count      wc -l CRYPTIC_BED            == N_CRYPTIC   (89)
  2. gained count       wc -l GAINED_165_BED         == N_GAINED    (165)
  3. strip count        gained \\ WT C&R union (-v)   == N_STRIPPED  (104)
  4. containment        every cryptic peak overlaps a gained peak   (89/89)
  5. example locus      EXAMPLE_LOCUS_KEY = center+/-250 of a cryptic peak
                        AND present as a key in the 89-restricted JSON
  6. ISM coverage       every cryptic peak has an ISM window (center-in-window)

Reads everything from the environment the wrapper exports; module-load-first
for bedtools. Standalone: source config/pipeline.config first.
"""
import json
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cryptic_utils as cu

FAIL = 0


def fail(msg):
    global FAIL
    print(f"  [FAIL] {msg}")
    FAIL += 1


def ok(msg):
    print(f"  [ok]   {msg}")


def wc_l(path):
    n = 0
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith(("#", "track", "browser")):
                n += 1
    return n


def bedtools_v_count(a, b):
    """count of -a intervals with no overlap in -b."""
    r = subprocess.run(["bedtools", "intersect", "-a", a, "-b", b, "-v"],
                       capture_output=True, text=True, check=True)
    return sum(1 for ln in r.stdout.splitlines() if ln.strip())


def bedtools_u_count(a, b):
    r = subprocess.run(["bedtools", "intersect", "-a", a, "-b", b, "-u"],
                       capture_output=True, text=True, check=True)
    return sum(1 for ln in r.stdout.splitlines() if ln.strip())


def main():
    env = os.environ.get
    cryptic   = env("CRYPTIC_BED")
    gained    = env("GAINED_165_BED")
    cr_union  = env("WT_CUTRUN_UNION")
    tjson     = env("TREATED_JSON_89")
    ex_key    = env("EXAMPLE_LOCUS_KEY")
    n_cryptic = int(env("N_CRYPTIC", "89"))
    n_gained  = int(env("N_GAINED", "165"))
    n_strip   = int(env("N_STRIPPED", "104"))

    for name, val in [("CRYPTIC_BED", cryptic), ("GAINED_165_BED", gained),
                      ("WT_CUTRUN_UNION", cr_union), ("TREATED_JSON_89", tjson)]:
        if not val or not os.path.isfile(val):
            print(f"[registry] missing input {name}: {val}")
            sys.exit(2)

    if os.system("bash -c 'command -v bedtools >/dev/null'") != 0:
        os.system("module load bedtools/2.31.0 2>/dev/null || true")

    print("Anchor registry — recomputing headline numbers from disk:")

    # 1-2. counts
    n = wc_l(cryptic)
    (ok if n == n_cryptic else fail)(f"cryptic count {n} (expect {n_cryptic})")
    n = wc_l(gained)
    (ok if n == n_gained else fail)(f"gained count {n} (expect {n_gained})")

    # 3. strip
    try:
        n = bedtools_v_count(gained, cr_union)
        (ok if n == n_strip else fail)(
            f"strip (gained \\ WT C&R union) {n} (expect {n_strip})")
    except Exception as e:
        fail(f"strip recompute errored: {e}")

    # 4. containment
    try:
        n = bedtools_u_count(cryptic, gained)
        (ok if n == n_cryptic else fail)(
            f"cryptic peaks overlapping a gained peak {n}/{n_cryptic}")
    except Exception as e:
        fail(f"containment recompute errored: {e}")

    # ISM keys
    with open(tjson) as fh:
        keys = set(json.load(fh).keys())
    wins = cu.windows_by_chrom(keys)

    # 5. example locus
    peaks = cu.read_bed_peaks(cryptic)
    if ex_key:
        matched = False
        try:
            c, coords = ex_key.split(":"); ks, ke = (int(x) for x in coords.split("-"))
            kc = (ks + ke) // 2
            for (pc, ps, pe) in peaks:
                if pc == c and (ps + pe) // 2 == kc and (kc - 250) == ks and (kc + 250) == ke:
                    matched = True; break
        except ValueError:
            pass
        in_json = ex_key in keys
        if matched and in_json:
            ok(f"example locus {ex_key} = center+/-250 of a cryptic peak, present in JSON")
        else:
            fail(f"example locus {ex_key}: center+/-250-of-a-peak={matched}, in-JSON={in_json}")

    # 6. ISM coverage
    missing = []
    for (c, s, e) in peaks:
        center = (s + e) // 2
        if not any(ws <= center < we for (ws, we) in wins.get(c, [])):
            missing.append((c, s, e))
    if missing:
        fail(f"ISM coverage incomplete: {len(missing)}/{len(peaks)} peaks have no window "
             f"(see step 09 missing_ism.bed)")
    else:
        ok(f"ISM coverage complete: {len(peaks)}/{len(peaks)} peaks have a window")

    print()
    if FAIL:
        print(f"REGISTRY: {FAIL} check(s) FAILED — numbers on disk disagree with config.")
        sys.exit(1)
    print("REGISTRY: all anchors verified.")


if __name__ == "__main__":
    main()
