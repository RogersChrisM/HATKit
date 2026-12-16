#!/usr/bin/env python3
"""
07_freeze.py
Freeze the run:
  1. chain-of-custody manifest  -- hash every consumed input + produced artifact
  2. freeze_summary.txt         -- the headline numbers, human-readable
  3. master_freeze.tsv          -- the SINGLE SOURCE OF TRUTH (Change 3): one flat
       metric/value/source/note table every 7.6 citation resolves to, carrying a
       per-input SHA256 currency stamp and the explicit competition-class
       reconciliation (step-02 membership is authoritative; the step-05 "observed"
       is a region-overlap statistic, not the class count).

OUTPUTS (into <run>/07_freeze/)
    freeze_manifest.tsv   role, path, sha256, n_lines
    freeze_summary.txt    universe, class distribution, acute/chronic, reciprocity,
                          occupancy-anchoring (09), clone concordance (10), GATA1 (08)
    master_freeze.tsv     metric, value, source, note   <- cite from here
"""

import argparse
import datetime
import hashlib
import os
import sys


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def n_lines(path):
    try:
        with open(path, "rb") as fh:
            return sum(1 for _ in fh)
    except OSError:
        return -1


def read_tsv(path):
    if not os.path.exists(path):
        return None, []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    return header, rows


def col_index(header):
    return {c: i for i, c in enumerate(header)}


# ---------------------------------------------------------------------------
# master_freeze -- the authoritative table
# ---------------------------------------------------------------------------
def build_master_freeze(run):
    """Return a list of (metric, value, source, note) rows."""
    rows = []

    def add(metric, value, source, note=""):
        rows.append((metric, str(value), source, note))

    add("run_id", os.path.basename(run), "-")
    add("build_utc",
        datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "-")

    # universe size -- master_universe.bed is one line per locus (no header)
    ubed = os.path.join(run, "01_universe", "master_universe.bed")
    add("universe_loci", n_lines(ubed) if os.path.exists(ubed) else -1,
        "01_universe/master_universe.bed", "coordinate-merged master universe")

    # authoritative model-class membership (step 02)
    ch, crows = read_tsv(os.path.join(run, "02_membership", "class_counts.tsv"))
    comp = None
    if ch:
        for r in crows:
            add(f"class.{r[0]}", r[1], "02_membership/class_counts.tsv",
                "authoritative per-locus model-class count")
            if r[0] == "competition":
                comp = r[1]
        if comp is not None:
            add("competition_class", comp, "02_membership/class_counts.tsv",
                "AUTHORITATIVE competition count (per-locus membership); cite THIS")

    # reciprocity headline (step 05), accessible background
    rh, rrows = read_tsv(os.path.join(run, "05_reciprocity", "reciprocity_null.tsv"))
    if rh:
        ci = col_index(rh)

        def rr(direction, setname, bg="accessible"):
            for r in rrows:
                if (r[ci["direction"]] == direction and r[ci["set"]] == setname
                        and r[ci["background"]] == bg):
                    return r
            return None

        prim = rr("forward", "miniaid_only")
        if prim:
            add("reciprocity.forward.miniaid_only.fold", prim[ci["fold"]],
                "05_reciprocity", "PRIMARY acute-matched (miniAID vs dTAG), accessible bg")
            add("reciprocity.forward.miniaid_only.p", prim[ci["emp_p"]], "05_reciprocity")
        uni = rr("forward", "union")
        if uni:
            add("reciprocity.forward.union.fold", uni[ci["fold"]],
                "05_reciprocity", "KO-inclusive foreground")
            add("reciprocity.forward.union.p", uni[ci["emp_p"]], "05_reciprocity")
            add("reciprocity.forward.union.observed", uni[ci["observed"]],
                "05_reciprocity",
                "region-overlap STATISTIC -- NOT the class count; see competition_class "
                "(this is the '94' that differs from the step-02 competition count)")

    # occupancy anchoring (step 09): co_bound reciprocates, unbound (proxy) does not
    nh, nrows = read_tsv(os.path.join(run, "09_reciprocity_class",
                                      "reciprocity_by_class.tsv"))
    if nh:
        ci = col_index(nh)

        def part_row(part):
            cand = [r for r in nrows
                    if r[ci["direction"]] == "forward" and r[ci["partition"]] == part]
            nonself = [r for r in cand if r[ci["background"]] != "class_self"]
            return (nonself or cand or [None])[0]

        for part, note in (("co_bound", "occupancy-anchored reciprocity"),
                           ("unbound", "compensation proxy: ~1/ns => not generic compensation")):
            r = part_row(part)
            if r:
                add(f"occ_anchor.{part}.fold", r[ci["fold"]], "09_reciprocity_class", note)
                add(f"occ_anchor.{part}.p", r[ci["emp_p"]], "09_reciprocity_class")

    # clone concordance (step 10): co_bound reproduces across clones, unbound doesn't
    kh, krows = read_tsv(os.path.join(run, "10_class_concordance",
                                      "class_concordance.tsv"))
    if kh:
        ci = col_index(kh)
        for part in ("co_bound", "unbound"):
            for r in krows:
                if r[ci["arm"]] == "gained" and r[ci["partition"]] == part:
                    add(f"concordance.gained.{part}.repro", r[ci["ko51_in_ko56"]],
                        "10_class_concordance", "fraction of KO51 gains reproduced in KO56")
                    break

    # GATA1 occupancy pillar (step 08): resident, not recruited
    gh, grows = read_tsv(os.path.join(run, "08_gata1_occupancy", "gata1_signal_matrix.tsv"))
    if gh:
        idx = {r[0]: {gh[i]: r[i] for i in range(1, len(gh))} for r in grows}

        def gval(cls, cond):
            try:
                return float(idx[cls][cond])
            except (KeyError, ValueError):
                return float("nan")

        if "competition" in idx:
            u, t = gval("competition", "miniAID_untreated"), gval("competition", "miniAID_treated")
            acute = (t / u) if u else float("nan")
            add("gata1.competition.acute", f"{acute:.3f}", "08_gata1_occupancy",
                "GATA1 treated/untreated at competition; ~1 => resident, not recruited")
            wt = gval("competition", "WT")
            cc = gval("bcl11a_chronic_only", "WT")
            for clone in ("KO51", "KO56"):
                if clone in gh:
                    cf = gval("competition", clone) / wt if wt else float("nan")
                    ctrlf = gval("bcl11a_chronic_only", clone) / cc if cc else float("nan")
                    ratio = cf / ctrlf if ctrlf else float("nan")
                    add(f"gata1.competition.chronic_{clone}", f"{ratio:.3f}",
                        "08_gata1_occupancy", "offset-cancelled vs bcl11a_chronic_only")

    # redistribution dispersion (does GATA1 move at the antagonistic class?)
    dh, drows = read_tsv(os.path.join(run, "08_gata1_occupancy", "gata1_redistribution.tsv"))
    if dh:
        ci = col_index(dh)
        disp = {r[0]: r for r in drows}
        if "competition" in disp and "gata1_dependent" in disp and "acute_log2fc_sd" in ci:
            try:
                sdt = float(disp["competition"][ci["acute_log2fc_sd"]])
                sdm = float(disp["gata1_dependent"][ci["acute_log2fc_sd"]])
                ratio = sdt / sdm if sdm else float("nan")
                add("gata1.competition.redistribution_dispersion_ratio", f"{ratio:.3f}",
                    "08_gata1_occupancy/gata1_redistribution.tsv",
                    "per-locus acute GATA1 SD vs occupancy-matched gata1_dependent; "
                    "~1 => no redistribution at these elements, >>1 => redistributes")
            except (ValueError, KeyError):
                pass

    # currency stamp -- per-input SHA256. Prefer the stage manifest's digest;
    # recompute from the input path if that column came through empty, so the
    # stamp is populated regardless of upstream manifest state.
    sh, srows = read_tsv(os.path.join(run, "00_stage", "staging_manifest.tsv"))
    if sh:
        ci = col_index(sh)
        for r in srows:
            name = r[ci["name"]] if "name" in ci and len(r) > ci["name"] else ""
            if not name:
                continue
            digest = r[ci["sha256"]] if "sha256" in ci and len(r) > ci["sha256"] else ""
            path = r[ci["path"]] if "path" in ci and len(r) > ci["path"] else ""
            if not digest and path and os.path.isfile(path):
                digest = sha256(path)
            if digest:
                add(f"input.{name}.sha256", digest,
                    "00_stage/staging_manifest.tsv", "currency stamp (input content hash)")

    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nfy", action="store_true")
    args = ap.parse_args()

    run = args.run_dir
    print("Integrative step 07: freeze")
    print("-" * 70)

    # ---- artifacts to hash (role, relative path) ----
    artifacts = [
        ("stage_manifest",      "00_stage/staging_manifest.tsv"),
        ("universe_bed",        "01_universe/master_universe.bed"),
        ("universe_tsv",        "01_universe/master_universe.tsv"),
        ("universe_summary",    "01_universe/universe_summary.tsv"),
        ("membership_matrix",   "02_membership/membership_matrix.tsv"),
        ("class_counts",        "02_membership/class_counts.tsv"),
        ("axis_counts",         "02_membership/axis_counts.tsv"),
        ("wt_context",          "03_wt_context/universe_wt_context.tsv"),
        ("subclass_by_class",   "03_wt_context/subclass_by_class.tsv"),
        ("acute_chronic_cats",  "04_concordance/acute_chronic_categories.tsv"),
        ("acute_chronic_cont",  "04_concordance/acute_chronic_contingency.tsv"),
        ("reciprocity_null",    "05_reciprocity/reciprocity_null.tsv"),
        ("reciprocity_by_class", "09_reciprocity_class/reciprocity_by_class.tsv"),
        ("class_concordance",   "10_class_concordance/class_concordance.tsv"),
        ("signal_matrix",       "06_aggregate/matrix.gz"),
        ("signal_heatmap",      "06_aggregate/signal_heatmap.png"),
        ("competition_per_locus", "06_aggregate/per_locus_signal/competition_atac_signal.tsv"),
        ("gata1_summary",       "08_gata1_occupancy/gata1_signal_summary.tsv"),
        ("gata1_matrix_tsv",    "08_gata1_occupancy/gata1_signal_matrix.tsv"),
        ("gata1_matrix_gz",     "08_gata1_occupancy/gata1_matrix.gz"),
        ("gata1_redistribution", "08_gata1_occupancy/gata1_redistribution.tsv"),
    ]

    manifest = os.path.join(args.out, "freeze_manifest.tsv")
    present = []
    with open(manifest, "w") as fh:
        fh.write("role\tpath\tsha256\tn_lines\n")
        smpath = os.path.join(run, "00_stage", "staging_manifest.tsv")
        sh, srows = read_tsv(smpath)
        if sh:
            ci = col_index(sh)
            for r in srows:
                fh.write(f"input:{r[ci['name']]}\t{r[ci['path']]}\t{r[ci['sha256']]}\t-\n")
        for role, rel in artifacts:
            p = os.path.join(run, rel)
            if os.path.exists(p):
                fh.write(f"{role}\t{p}\t{sha256(p)}\t{n_lines(p)}\n")
                present.append(role)

    # ---- summary numbers ----
    summary = os.path.join(args.out, "freeze_summary.txt")
    with open(summary, "w") as fh:
        fh.write(f"Integrative freeze -- {os.path.basename(run)}\n")
        fh.write("=" * 60 + "\n\n")

        uh, urows = read_tsv(os.path.join(run, "01_universe", "universe_summary.tsv"))
        if uh:
            fh.write("UNIVERSE\n")
            for r in urows:
                fh.write(f"  {r[0]:<28} {r[1]}\n")
            fh.write("\n")

        ch, crows = read_tsv(os.path.join(run, "02_membership", "class_counts.tsv"))
        if ch:
            fh.write("MODEL CLASS DISTRIBUTION (authoritative)\n")
            for r in crows:
                fh.write(f"  {r[0]:<22} {r[1]}\n")
            fh.write("\n")

        ah, arows = read_tsv(os.path.join(run, "04_concordance",
                                          "acute_chronic_categories.tsv"))
        if ah:
            fh.write("BCL11A ACUTE/CHRONIC\n")
            d = {r[0]: int(r[1]) for r in arows}
            for k in ("direct", "acute_only", "chronic_only", "discordant"):
                fh.write(f"  {k:<22} {d.get(k, 0)}\n")
            denom = d.get("direct", 0) + d.get("acute_only", 0)
            if denom:
                fh.write(f"  acute persistence      {d.get('direct', 0) / denom:.1%}\n")
            fh.write("\n")

        rh, rrows = read_tsv(os.path.join(run, "05_reciprocity", "reciprocity_null.tsv"))
        if rh:
            ci = col_index(rh)
            fh.write("RECIPROCITY (* = primary: miniAID vs dTAG, acute-matched)\n")
            for r in rrows:
                star = "*" if r[ci.get("primary", -1)] == "1" else " "
                fh.write(f" {star}{r[ci['direction']]:<8} {r[ci['set']]:<13} "
                         f"{r[ci['background']]:<11} obs={r[ci['observed']]:<5} "
                         f"null={r[ci['null_mean']]:<7} fold={r[ci['fold']]:<7} "
                         f"p={r[ci['emp_p']]}\n")
            fh.write("\n")

        nh, nrows = read_tsv(os.path.join(run, "09_reciprocity_class",
                                          "reciprocity_by_class.tsv"))
        if nh:
            ci = col_index(nh)
            fh.write("OCCUPANCY ANCHORING (09; forward, non-class_self bg) "
                     "-- co_bound reciprocates, unbound (proxy) does not\n")
            for r in nrows:
                if r[ci["direction"]] == "forward" and r[ci["background"]] != "class_self":
                    fh.write(f"  {r[ci['partition']]:<14} fold={r[ci['fold']]:<7} "
                             f"p={r[ci['emp_p']]}  (n_fg={r[ci['n_fg']]})\n")
            fh.write("\n")

        kh, krows = read_tsv(os.path.join(run, "10_class_concordance",
                                          "class_concordance.tsv"))
        if kh:
            ci = col_index(kh)
            fh.write("CLONE CONCORDANCE (10; gained arm) "
                     "-- co_bound reproduces, unbound does not\n")
            for r in krows:
                if r[ci["arm"]] == "gained":
                    fh.write(f"  {r[ci['partition']]:<14} KO51->KO56={r[ci['ko51_in_ko56']]:<7} "
                             f"KO56->KO51={r[ci['ko56_in_ko51']]}\n")
            fh.write("\n")

        gh, grows = read_tsv(os.path.join(run, "08_gata1_occupancy",
                                          "gata1_signal_matrix.tsv"))
        if gh:
            idx = {r[0]: {gh[i]: r[i] for i in range(1, len(gh))} for r in grows}

            def val(cls, cond):
                try:
                    return float(idx[cls][cond])
                except (KeyError, ValueError):
                    return float("nan")

            def foldv(cls, a, b):
                vb = val(cls, b)
                return val(cls, a) / vb if vb else float("nan")

            if "competition" in idx:
                fh.write("GATA1 OCCUPANCY at competition (occupancy pillar)\n")
                acute = foldv("competition", "miniAID_treated", "miniAID_untreated")
                fh.write(f"  acute (miniAID treated/untreated) = {acute:.3f}"
                         "   [~1 => GATA1 resident, not recruited]\n")
                for clone in ("KO51", "KO56"):
                    if clone in gh:
                        cf = foldv("competition", clone, "WT")
                        ctrl = foldv("bcl11a_chronic_only", clone, "WT")
                        ratio = cf / ctrl if ctrl else float("nan")
                        fh.write(f"  chronic {clone} offset-cancelled vs "
                                 f"bcl11a_chronic_only = {ratio:.3f}\n")
                fh.write("\n")

        fh.write("SINGLE SOURCE OF TRUTH -> 07_freeze/master_freeze.tsv\n")
        fh.write("  competition count = 'competition_class' there (step-02 membership, authoritative).\n")
        fh.write("  the reciprocity 'observed' (region overlaps) is a different quantity; don't cite it as the class count.\n")

    # ---- master_freeze.tsv : single source of truth ----
    mf = os.path.join(args.out, "master_freeze.tsv")
    mrows = build_master_freeze(run)
    with open(mf, "w") as fh:
        fh.write("metric\tvalue\tsource\tnote\n")
        for m, v, s, note in mrows:
            fh.write(f"{m}\t{v}\t{s}\t{note}\n")

    with open(summary) as fh:
        print(fh.read())

    print(f"  artifacts hashed: {len(present)} produced + inputs")
    print(f"  -> {manifest}")
    print(f"  -> {summary}")
    print(f"  -> {mf}   ({len(mrows)} authoritative metrics)")
    print("\n07_freeze: done")


if __name__ == "__main__":
    main()
