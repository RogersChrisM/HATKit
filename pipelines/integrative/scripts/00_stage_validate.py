#!/usr/bin/env python3
"""
00_stage_validate.py
Contract gate for the integrative (Chapter 7) pipeline. Nothing downstream
runs unless the frozen inputs are present and structurally sound.

DESIGN
    Config-driven. The wrapper set-a-exports pipeline.config, so every input
    path arrives here in os.environ. This step never parses the bash config.

    HARD FAIL (structural -- these mean the wrong thing is wired):
        - a required input path is unset or missing on disk
        - the WT subclass dir does not contain exactly the 4 expected BEDs
        - any non-canonical contig appears in the WT 4-class source
          (the 1,087-contig regression: 56,682 raw -> 55,595 canonical)
        - a declared TSV is empty or not tab-delimited

    REPORT + WARN (quantitative -- never a hard fail):
        - observed vs EXPECT_* counts (55,595 / 4058 / 165 / 94). Pinning a
          magic number is the skewing assumption we are avoiding; drift is
          surfaced, not enforced.
        - optional context inputs (ChromHMM, marks) missing -> warn only.

OUTPUTS (into --out, i.e. <run>/00_stage/)
    inputs/                 symlinks to every validated input
    staging_manifest.tsv    name, role, path, kind, n_records, sha256, status
    Exit non-zero on any HARD FAIL.
"""

import argparse
import hashlib
import os
import sys

# --- input registry ---------------------------------------------------------
# role: universe = needed to build the master universe (required now)
#       diff     = differential TSV for signed LFC in membership (required now)
#       context  = WT overlay for step 03 (optional at stage; warn if missing)
#       provenance = carried but not analysed (optional; warn if missing)
# The WT pipeline now emits the collapsed NF-YA-free 4-class set at the top level
# of WT_SUBCLASS_DIR (NF-YA partitioned into a nfya/ subdir, ignored here). NF-YA
# is dropped from the thesis, so the integrative pipeline consumes these 4 directly.
REQUIRED_SUBCLASS_BEDS = [
    "atac_only", "bcl11a_only", "gata1_only", "bcl11a_gata1",
]

# (env_var, role, kind, expect_env_or_None)
# Differentials are directional TSVs (up_regulated / down_regulated); up_ = gained,
# down_ = lost. The signed both-directions diff is cat(up, down), built in-run.
INPUTS = [
    ("WT_SUBCLASS_DIR",  "universe",   "subclass_dir", "EXPECT_WT_CANONICAL"),
    ("KO_GAINED_SET",    "universe",   "tsv",          "EXPECT_KO_GAINED"),
    ("KO_LOST",          "universe",   "tsv",          None),
    ("MINIAID_UP",       "universe",   "tsv",          "EXPECT_MINIAID_GAINED"),
    ("MINIAID_DOWN",     "diff",       "tsv",          None),
    ("DTAG_GAINED",      "diff",       "tsv",          "EXPECT_DTAG_GAINED"),
    ("DTAG_LOST",        "universe",   "tsv",          "EXPECT_DTAG_LOST"),
    ("KO_ATAC_DIR",      "context",    "dir",          None),
    ("MINIAID_CRYPTIC",  "provenance", "tsv",          "EXPECT_MINIAID_CRYPTIC"),
    ("WT_CHROMHMM",      "context",    "bed",          None),
    ("WT_MARKS_DIR",     "context",    "dir",          None),
]

REQUIRED_ROLES = {"universe", "diff"}
# inputs that may legitimately be empty (e.g. no closing ATAC at a 2h timepoint):
# empty -> warn, never a hard fail, even though the role is required.
ALLOW_EMPTY = {"MINIAID_DOWN"}

fails = []
warns = []


def fail(msg):
    fails.append(msg)
    print(f"  [FAIL] {msg}")


def warn(msg):
    warns.append(msg)
    print(f"  [WARN] {msg}")


def ok(msg):
    print(f"  [ok]   {msg}")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_bed_contigs_and_count(path):
    """Return (n_records, set_of_contigs). Skips headers/blank lines."""
    contigs, n = set(), 0
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            contigs.add(line.split("\t", 1)[0])
            n += 1
    return n, contigs


def count_tsv_rows_and_cols(path):
    """Return (n_data_rows, header_cols_list). Assumes first non-comment line is header."""
    header, n = None, 0
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            if header is None:
                header = line.rstrip("\n").split("\t")
                continue
            n += 1
    return n, (header or [])


def report_anchor(observed, expect_env):
    if expect_env is None:
        return
    exp = os.environ.get(expect_env)
    if exp is None or not exp.strip():
        return
    try:
        exp_i = int(exp)
    except ValueError:
        return
    if observed == exp_i:
        ok(f"count {observed} matches {expect_env}={exp_i}")
    else:
        warn(f"count {observed} != {expect_env}={exp_i} "
             f"(reported, not enforced -- confirm this is the intended set)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")            # logged only; inputs come via env
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nfy", action="store_true")
    args = ap.parse_args()

    out = args.out
    inputs_dir = os.path.join(out, "inputs")
    os.makedirs(inputs_dir, exist_ok=True)

    canon = set(os.environ.get("CANONICAL_CHROMS", "").split())
    if not canon:
        warn("CANONICAL_CHROMS is empty -- non-canonical contig check disabled")

    print(f"Integrative step 00: contract validation")
    print(f"  run dir : {args.run_dir}")
    print(f"  nfy     : {args.nfy}")
    print("-" * 70)

    manifest = []

    for env_var, role, kind, expect_env in INPUTS:
        path = os.environ.get(env_var, "").strip()
        required = role in REQUIRED_ROLES

        print(f"\n{env_var}  ({role}, {kind})")

        # unset
        if not path:
            (fail if required else warn)(f"{env_var} is unset")
            manifest.append((env_var, role, "", kind, "", "", "unset"))
            continue

        # (7C4 gate retired -- dTAG reframe A7: 7C4's zero-peak issue was BCL11A
        #  CUT&RUN only; 7C4 ATAC is valid and is the reproducibility filter in the
        #  dtag_concordant build. The concordant output carries no per-clone label.)

        # existence
        if not os.path.exists(path):
            (fail if required else warn)(f"missing on disk: {path}")
            manifest.append((env_var, role, path, kind, "", "", "missing"))
            continue

        # ---- kind-specific validation ----
        n_records, digest, status = "", "", "ok"

        if kind == "subclass_dir":
            present = sorted(
                f[:-4] for f in os.listdir(path)
                if f.endswith(".bed") and not f.startswith(".")
            )
            expected = sorted(REQUIRED_SUBCLASS_BEDS)
            if present != expected:
                missing = set(expected) - set(present)
                extra = set(present) - set(expected)
                fail(f"4-class set mismatch in {path}: "
                     f"missing={sorted(missing) or '-'} extra={sorted(extra) or '-'}")
                status = "bad_subclass_set"
            else:
                ok("all 4 expected subclass BEDs present")
                total, offcanon = 0, set()
                for name in expected:
                    n, contigs = read_bed_contigs_and_count(os.path.join(path, f"{name}.bed"))
                    total += n
                    if canon:
                        offcanon |= (contigs - canon)
                n_records = total
                if canon and offcanon:
                    fail(f"non-canonical contigs in WT 4-class source "
                         f"({len(offcanon)} distinct, e.g. {sorted(offcanon)[:4]}); "
                         f"this is the contig-contamination regression -- refuse.")
                    status = "noncanonical_contigs"
                else:
                    ok(f"canonical-only; {total} total regions across 4 classes")
                    report_anchor(total, expect_env)

        elif kind == "bed":
            n_records, contigs = read_bed_contigs_and_count(path)
            if n_records == 0:
                soft = (env_var in ALLOW_EMPTY) or (not required)
                (warn if soft else fail)(f"empty BED: {path}")
                status = "empty"
            else:
                ok(f"{n_records} regions")
                report_anchor(n_records, expect_env)

        elif kind == "tsv":
            n_records, header = count_tsv_rows_and_cols(path)
            if len(header) < 2:
                fail(f"not tab-delimited or no header: {path}")
                status = "bad_tsv"
            elif n_records == 0:
                soft = (env_var in ALLOW_EMPTY) or (not required)
                (warn if soft else fail)(f"header only, no data rows: {path}")
                status = "empty"
            else:
                ok(f"{n_records} rows, {len(header)} cols")
                # surface whether coordinates are recoverable for coordinate joins
                low = [c.lower() for c in header]
                has_coords = ("chr" in low or "chrom" in low) and \
                             ("start" in low) and ("end" in low)
                has_idcoord = any(k in low for k in ("peakid", "peak_id", "name"))
                if has_coords:
                    ok("has explicit chrom/start/end columns")
                elif has_idcoord:
                    warn("no explicit coord columns; step 01 must parse coords "
                         f"from an id column ({[c for c in header if c.lower() in ('peakid','peak_id','name')]})")
                else:
                    warn("no obvious coordinate columns -- confirm step 01 can "
                         f"place these on the master universe. header={header}")
                report_anchor(n_records, expect_env)

        elif kind == "dir":
            if not os.path.isdir(path):
                (fail if required else warn)(f"not a directory: {path}")
                status = "not_dir"
            else:
                n_records = len([f for f in os.listdir(path) if not f.startswith(".")])
                ok(f"directory with {n_records} entries")

        # checksum files (not dirs)
        if kind not in ("subclass_dir", "dir") and status == "ok":
            digest = sha256(path)

        # symlink into inputs/
        try:
            link = os.path.join(inputs_dir, env_var)
            if os.path.islink(link) or os.path.exists(link):
                os.remove(link)
            os.symlink(path, link)
        except OSError as e:
            warn(f"could not symlink {env_var}: {e}")

        manifest.append((env_var, role, path, kind, str(n_records), digest, status))

    # ---- write manifest --------------------------------------------------
    mpath = os.path.join(out, "staging_manifest.tsv")
    with open(mpath, "w") as fh:
        fh.write("name\trole\tpath\tkind\tn_records\tsha256\tstatus\n")
        for row in manifest:
            fh.write("\t".join(row) + "\n")

    print("\n" + "-" * 70)
    print(f"staging manifest -> {mpath}")
    print(f"symlinks         -> {inputs_dir}/")
    if warns:
        print(f"\n{len(warns)} warning(s):")
        for w in warns:
            print(f"  - {w}")
    if fails:
        print(f"\n{len(fails)} HARD FAILURE(S) -- contract not satisfied:")
        for f in fails:
            print(f"  - {f}")
        print("\n00_stage_validate: FAILED")
        sys.exit(1)

    print("\n00_stage_validate: PASSED -- inputs are contract-clean.")
    sys.exit(0)


if __name__ == "__main__":
    main()
