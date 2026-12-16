#!/usr/bin/env python3
"""
00_stage_validate.py
Contract gate for the integrative (Chapter 7) pipeline. Nothing downstream
runs unless the frozen inputs are present, structurally sound, AND provably
current under the reframe.

DESIGN
    Config-driven. The wrapper set-a-exports pipeline.config, so every input
    path arrives here in os.environ. This step never parses the bash config.

    HARD FAIL (structural -- these mean the wrong thing is wired):
        - a required input path is unset or missing on disk
        - the WT 8-class dir does not contain exactly the 8 expected BEDs
        - any non-canonical contig appears in the WT 8-class source
          (the 1,087-contig regression: 56,682 raw -> 55,595 canonical)
        - a declared TSV is empty or not tab-delimited

    HARD FAIL (provenance / STALENESS GATE -- the load-bearing check):
        The reframe (canonical filter + -norm2total drop + shrunk-LFC) recomputes
        every upstream count, so the fold-in must consume the REFRAMED freezes,
        never the integrative-era ones. Each frozen pipeline emits a
        freeze_manifest.tsv (07_freeze.py's role/path/sha256/n_lines shape plus a
        `# reframe_stamp:` header). For every REQUIRED input we assert:
            - its system's manifest exists and carries reframe_stamp == EXPECT
              (else the input predates the reframe -- STALE)
            - the input path is listed in that manifest (else unstamped)
            - the input's current sha256 matches the frozen hash (else edited
              since freeze)
        A stale join that runs silently is worse than a hard stop.
        Set REFRAME_GATE=off to bypass (dev only); unset EXPECT_REFRAME_STAMP
        with the gate on is itself a hard fail.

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
REQUIRED_SUBCLASS_BEDS = [
    "atac_only", "bcl11a_only", "gata1_only", "nfya_only",
    "bcl11a_gata1", "bcl11a_nfya", "gata1_nfya", "bcl11a_gata1_nfya",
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
    ("DTAG_GAINED",      "diff",       "tsv",          None),
    ("DTAG_LOST",        "universe",   "tsv",          None),
    ("KO_ATAC_DIR",      "context",    "dir",          None),
    ("MINIAID_CRYPTIC",  "provenance", "tsv",          "EXPECT_MINIAID_CRYPTIC"),
    ("WT_CHROMHMM",      "context",    "bed",          None),
    ("WT_MARKS_DIR",     "context",    "dir",          None),
]

REQUIRED_ROLES = {"universe", "diff"}
# inputs that may legitimately be empty (e.g. no closing ATAC at a 2h timepoint):
# empty -> warn, never a hard fail, even though the role is required.
ALLOW_EMPTY = {"MINIAID_DOWN"}

# --- reframe / staleness gate -----------------------------------------------
# Each frozen upstream pipeline emits a freeze_manifest.tsv the integrative
# config points at. env_var prefix -> system -> manifest env var.
SYSTEM_MANIFEST_VAR = {
    "WT": "WT_FREEZE_MANIFEST",
    "KO": "KO_FREEZE_MANIFEST",
    "MINIAID": "MINIAID_FREEZE_MANIFEST",
    "DTAG": "DTAG_FREEZE_MANIFEST",
}
# longest-first so no prefix shadows another (none collide today, but be safe)
_SYSTEM_PREFIXES = ["MINIAID", "DTAG", "KO", "WT"]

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


# --- staleness gate machinery -----------------------------------------------
def system_of(env_var):
    for sysname in _SYSTEM_PREFIXES:
        if env_var == sysname or env_var.startswith(sysname + "_"):
            return sysname
    return None


def load_freeze_manifest(path):
    """
    Parse a freeze_manifest.tsv -> (stamp, {realpath: sha256}, present).
    Header comment `# reframe_stamp: X` carries the stamp; data rows are
    role<TAB>path<TAB>sha256<TAB>n_lines (07_freeze.py's shape). Missing file
    -> (None, {}, False).
    """
    if not path or not os.path.exists(path):
        return None, {}, False
    stamp, hashes = None, {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            if line.startswith("#"):
                if "reframe_stamp" in line.lower() and ":" in line:
                    stamp = line.split(":", 1)[1].strip()
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            role, p, sha = parts[0], parts[1], parts[2]
            if p == "path" and sha == "sha256":   # header row
                continue
            hashes[os.path.realpath(p)] = sha
    return stamp, hashes, True


def load_all_manifests():
    """system -> {stamp, hashes, present, path}."""
    sysinfo = {}
    for sysname, var in SYSTEM_MANIFEST_VAR.items():
        mpath = os.environ.get(var, "").strip()
        stamp, hashes, present = load_freeze_manifest(mpath)
        sysinfo[sysname] = {"stamp": stamp, "hashes": hashes,
                            "present": present, "path": mpath}
    return sysinfo


def provenance_check(env_var, path, kind, sysinfo, expect_stamp, gate_on):
    """
    Hard-fail messages ([] if clean) for the staleness gate on a required input.
    Not system-scoped, or gate off -> []. Handles subclass_dir per-BED.
    """
    sysname = system_of(env_var)
    if sysname is None:
        return []
    if not gate_on:
        return []
    if not expect_stamp:
        return [f"{env_var}: EXPECT_REFRAME_STAMP is unset -- cannot verify the input "
                f"is post-reframe. Set it in the integrative config (or REFRAME_GATE=off "
                f"to bypass, dev only)."]
    man = sysinfo.get(sysname, {})
    if not man.get("present"):
        return [f"{env_var}: {SYSTEM_MANIFEST_VAR[sysname]} missing/unset -- cannot prove "
                f"this input is post-reframe; refusing."]
    if man.get("stamp") != expect_stamp:
        return [f"{env_var}: {sysname} freeze reframe_stamp '{man.get('stamp')}' != "
                f"expected '{expect_stamp}' -- STALE (predates the reframe). Re-freeze "
                f"{sysname} under the reframe before folding in."]
    # per-file hash check
    files = ([os.path.join(path, f"{n}.bed") for n in REQUIRED_SUBCLASS_BEDS]
             if kind == "subclass_dir" else [path])
    out = []
    for fp in files:
        if not os.path.exists(fp):
            continue  # structural stage already reported the miss
        rp = os.path.realpath(fp)
        rec = man["hashes"].get(rp)
        if rec is None:
            out.append(f"{env_var}: {os.path.basename(fp)} is not listed in the {sysname} "
                       f"freeze manifest -- unstamped provenance, refusing.")
            continue
        cur = sha256(fp)
        if cur != rec:
            out.append(f"{env_var}: {os.path.basename(fp)} sha256 disagrees with the {sysname} "
                       f"freeze manifest -- edited since freeze "
                       f"(frozen={rec[:12]}..., now={cur[:12]}...).")
    return out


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

    expect_stamp = os.environ.get("EXPECT_REFRAME_STAMP", "").strip() or None
    gate_on = os.environ.get("REFRAME_GATE", "on").strip().lower() != "off"
    sysinfo = load_all_manifests()

    print(f"Integrative step 00: contract validation")
    print(f"  run dir : {args.run_dir}")
    print(f"  nfy     : {args.nfy}")
    print(f"  reframe gate: {'ON' if gate_on else 'OFF (bypassed)'}"
          + (f"  expect_stamp={expect_stamp}" if gate_on else ""))
    if gate_on:
        for sysname in _SYSTEM_PREFIXES:
            m = sysinfo[sysname]
            state = (f"stamp={m['stamp']}" if m["present"] else "MANIFEST ABSENT")
            print(f"    {sysname:<8} {state}")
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
                fail(f"8-class set mismatch in {path}: "
                     f"missing={sorted(missing) or '-'} extra={sorted(extra) or '-'}")
                status = "bad_subclass_set"
            else:
                ok("all 8 expected subclass BEDs present")
                total, offcanon = 0, set()
                for name in expected:
                    n, contigs = read_bed_contigs_and_count(os.path.join(path, f"{name}.bed"))
                    total += n
                    if canon:
                        offcanon |= (contigs - canon)
                n_records = total
                if canon and offcanon:
                    fail(f"non-canonical contigs in WT 8-class source "
                         f"({len(offcanon)} distinct, e.g. {sorted(offcanon)[:4]}); "
                         f"this is the contig-contamination regression -- refuse.")
                    status = "noncanonical_contigs"
                else:
                    ok(f"canonical-only; {total} total regions across 8 classes")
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

        # ---- staleness / reframe provenance gate (required inputs only) ----
        if status == "ok" and required:
            prov_fails = provenance_check(env_var, path, kind, sysinfo,
                                          expect_stamp, gate_on)
            for m in prov_fails:
                fail(m)
            if not prov_fails and gate_on:
                ok(f"provenance: post-reframe ({system_of(env_var)} stamp ok, hash matches)")
            if prov_fails:
                status = "stale_or_unstamped"

        # checksum files (not dirs) for the staging manifest
        if kind not in ("subclass_dir", "dir") and status in ("ok", "stale_or_unstamped"):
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

    tail = "and post-reframe" if gate_on else "(reframe gate BYPASSED -- not staleness-checked)"
    print(f"\n00_stage_validate: PASSED -- inputs are contract-clean {tail}.")
    sys.exit(0)


if __name__ == "__main__":
    main()
