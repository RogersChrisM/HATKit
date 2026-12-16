#!/usr/bin/env python3
"""
reconcile_section36.py — verify every §3.6-cited enrichment number against the
current frozen HOMER knownResults, keyed on the (motif, class, background) tuple
the prose actually references.

Why keyed on the tuple, not the motif name: the CTCF reconciliation error happened
because a motif was compared across a mismatched class/background (prose cited CTCF
at bcl11a_only/vs_random; the reconciliation pulled atac_only/vs_open). Keying every
check on (motif, class, background) makes that impossible — each prose claim asserts
against one specific cell.

Why both backgrounds side by side: a stale cross-background citation (like GATA3
1e-342, which is a vs_random-era/pre-harmonization value quoted as if vs_open) shows
up as "prose value matches the vs_random column, not vs_open" instead of a bare
"mismatch" — so the script names the failure mode, not just the fact of it.

Dual-background rule enforced (the §3.6 principle):
  - vs_open  = the REPORTABLE background. Every headline enrichment cites vs_open.
  - vs_random = QC only, cited in exactly ONE place (the CTCF-collapse demonstration),
                explicitly labelled as such.
A prose claim tagged background="vs_open" whose value matches ONLY the vs_random
column is flagged as a cross-background citation (the fig7-class error, one level up).

Usage:
  python3 reconcile_section36.py --run-dir /path/to/wt_analysis_...   \
        [--claims claims.tsv]   [--out reconcile_report.tsv]

If --claims is omitted, the built-in CLAIMS list (below) is used; edit it to match
the locked §3.6 text. Each claim is one (motif, class, background, field, prose_value)
row that the prose asserts.

knownResults layout (per run-dir):
  <run>/06_motif_enrichment/<background>/<class>/knownResults.txt
where <background> in {vs_open, vs_randomized_genome} and <class> in the 4-class set.
Self-motif QC (for the 181 / 1 ranks) lives under 00c; --selfqc points at it.
"""

import argparse
import math
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# HOMER knownResults schema (tab-separated):
#   0 Motif Name
#   1 Consensus
#   2 P-value
#   3 Log P-value
#   4 q-value (Benjamini)
#   5 # of Target Sequences with Motif (of N)
#   6 % of Target Sequences with Motif
#   7 # of Background Sequences with Motif (of M)
#   8 % of Background Sequences with Motif
# rank = 1-based line order (file is pre-sorted by significance).
# ---------------------------------------------------------------------------

BACKGROUNDS = {
    "vs_open": "vs_open",
    "vs_random": "vs_randomized_genome",
    "vs_randomized_genome": "vs_randomized_genome",
}


def _fnum(s):
    """Parse a possibly-messy HOMER numeric cell ('1e-16', '1e0', '6.08%')."""
    s = str(s).strip().rstrip("%")
    try:
        return float(s)
    except ValueError:
        return math.nan


def _plog10(s):
    """Return log10 of a p-value string WITHOUT converting to float first.
    HOMER p-values reach 1e-946, far below float64's ~1e-308 underflow floor, so
    float('1e-946') == 0.0 and any raw-float comparison silently collapses. Parse
    the mantissa/exponent from the '<m>e<exp>' text instead. Returns a float log10
    (e.g. '1e-649' -> -649.0, '1e0' -> 0.0) or nan."""
    s = str(s).strip()
    try:
        if "e" in s.lower():
            mant, exp = s.lower().split("e")
            mant = float(mant) if mant not in ("", "+", "-") else 1.0
            return math.log10(mant) + float(exp) if mant > 0 else float(exp)
        v = float(s)
        return math.log10(v) if v > 0 else math.nan
    except (ValueError, ZeroDivisionError):
        return math.nan


def _parse_known_file(path):
    """Parse a HOMER knownResults.txt at an explicit path. Returns (rows, path)
    where rows is a list of per-motif dicts with rank, or (None, path) if absent."""
    path = Path(path)
    if not path.exists():
        return None, path
    rows = []
    with open(path) as fh:
        header = fh.readline()  # skip
        for i, line in enumerate(fh, start=1):
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            name = parts[0]
            short = name.split("/")[0]
            family = short.split("(")[0]
            rows.append({
                "rank": i,
                "motif_name": name,
                "short": short,
                "family": family,
                "plog10": _plog10(parts[2]),
                "logP": _fnum(parts[3]),
                "qvalue": _fnum(parts[4]),
                "pct_target": _fnum(parts[6]),
                "pct_bg": _fnum(parts[8]),
            })
    return rows, path


def load_known(run_dir, background, subclass):
    """06 subclass enrichment: <run>/06_motif_enrichment/<bg>/<subclass>/knownResults.txt"""
    bg_dir = BACKGROUNDS.get(background, background)
    path = Path(run_dir) / "06_motif_enrichment" / bg_dir / subclass / "knownResults.txt"
    return _parse_known_file(path)


# Self-motif-QC layout (confirmed for this pipeline): flat per-assay, assay name
# LOWERCASE, single HOMER run per assay (one background, no {bg} subdir):
#   00c_selfmotif_qc/<assay_lower>/knownResults.txt
# Override with --selfqc-glob if a pipeline differs. {assay} is filled from the
# claim (the resolver also tries lower/upper casings); {bg} is accepted in a
# pattern but this layout has no background dir.
SELFQC_PATTERNS = [
    "00c_selfmotif_qc/{assay}/knownResults.txt",
    "00c_selfmotif_qc/{assay}/{bg}/knownResults.txt",
    "00c_selfmotif_qc/{bg}/{assay}/knownResults.txt",
    "selfmotif_qc/{assay}/knownResults.txt",
]


def load_selfqc(run_dir, background, assay, extra_pattern=None):
    """Self-motif QC (00c): all peaks per assay, genome-random. Assay in
    {BCL11A, GATA1, NFY}. Tries SELFQC_PATTERNS (extra_pattern first if given)
    with {assay} in both cased and lower forms and {bg} mapped through BACKGROUNDS."""
    bg_dir = BACKGROUNDS.get(background, background)
    pats = ([extra_pattern] if extra_pattern else []) + SELFQC_PATTERNS
    tried = []
    for pat in pats:
        for a in (assay, assay.lower(), assay.upper()):
            rel = pat.format(assay=a, bg=bg_dir)
            p = Path(run_dir) / rel
            tried.append(str(p))
            if p.exists():
                return _parse_known_file(p)
    # not found — return None plus the paths tried (for a helpful message)
    return None, tried


def find_motif(rows, motif_query):
    """Match a motif to its knownResults row, collision-safe.

    If motif_query looks like a full HOMER-name fragment (contains '(' or '/'),
    it is matched as a substring of the FULL motif name only — this is how the
    KLF/SP claims pin the exact row (e.g. 'EKLF(Zf)/Erythrocyte' will not match
    'KLF10(Zf)'). Otherwise the query is matched against the family/short name
    with WORD-BOUNDARY anchoring, so a bare 'KLF1' cannot match 'KLF10'/'KLF14'
    (the substring collision that inflated the erythroid bar in fig3).

    Returns the best (lowest-rank) matching row, or None.
    """
    import re
    q = motif_query.strip()
    if "(" in q or "/" in q:
        # full-name pattern: substring match against the full motif name
        ql = q.lower()
        hits = [r for r in rows if ql in r["motif_name"].lower()]
    else:
        # bare token: anchor on word boundaries so KLF1 != KLF10
        pat = re.compile(r"(?<![A-Za-z0-9])" + re.escape(q) + r"(?![0-9])",
                         re.IGNORECASE)
        hits = [r for r in rows
                if pat.search(r["family"]) or pat.search(r["short"])
                or pat.search(r["motif_name"])]
    if not hits:
        return None
    return min(hits, key=lambda r: r["rank"])


def field_value(row, field):
    """Map a prose field name to the row's numeric value.
    For p-value fields, returns log10(p) (underflow-safe); callers compare in
    log space. Returns (value, is_pvalue_field)."""
    field = field.lower()
    if field in ("p", "pvalue", "p-value"):
        return row["plog10"], True
    if field in ("logp", "log p", "log-p"):
        return row["logP"], False
    if field in ("q", "qvalue", "q-value"):
        return row["qvalue"], False
    if field in ("pct_target", "%target", "target"):
        return row["pct_target"], False
    if field in ("pct_bg", "%bg", "background", "bg"):
        return row["pct_bg"], False
    if field in ("rank",):
        return row["rank"], False
    return math.nan, False


def approx_equal(a, b, is_pfield=False):
    """Loose equality for prose-vs-freeze.
    If is_pfield, a and b are already log10(p) values; equal if within 1 decade
    (so log10=-342 vs -649 -> |307| -> FAIL, log10=-649 vs -649 -> OK).
    Otherwise compare percents/ranks by absolute/relative tolerance."""
    if a is None or b is None:
        return False
    if isinstance(a, float) and math.isnan(a):
        return False
    if isinstance(b, float) and math.isnan(b):
        return False
    a = float(a); b = float(b)
    if is_pfield:
        return abs(a - b) <= 1.0
    return abs(a - b) <= max(0.1, 0.02 * max(abs(a), abs(b)))


# ---------------------------------------------------------------------------
# BUILT-IN CLAIMS — edit to match the LOCKED §3.6 text.
# Each row: (source, motif, class_or_assay, background, field, prose_value, note)
#   source: "06"     -> 06_motif_enrichment/<bg>/<class>/knownResults.txt
#           "selfqc" -> 00c self-motif QC (all peaks per assay, genome-random);
#                       class_or_assay is the ASSAY (BCL11A/GATA1/NFY); the script
#                       reports the single self-QC background (no vs_open counterpart).
#   background: what the prose SHOULD cite. For source=06, the OTHER background is
#               pulled too so a cross-background citation is flagged. For selfqc,
#               only the genome-random self-QC background exists.
# Values below reflect the reviewer's decisions and the current-freeze pull.
# ---------------------------------------------------------------------------
CLAIMS = [
    # --- BCL11A motif-null (confirmed OK on current freeze) ---
    ("06", "Bcl11a", "bcl11a_only", "vs_open", "pct_target", 6.08, "motif-null foreground"),
    ("06", "Bcl11a", "bcl11a_only", "vs_open", "pct_bg",     6.78, "motif-null background"),
    ("06", "Bcl11a", "bcl11a_only", "vs_open", "q",          1.0,  "motif-null q=1"),

    # --- GATA positive control: cite GATA1's OWN motif (not GATA3 paralog) ---
    # Own-motif contrast parallels BCL11A exactly: GATA1 enriched (rank 5) vs
    # BCL11A absent (rank 367). Fill Gata1 vs_open P from the freeze once pulled.
    ("06", "Gata1", "gata1_only", "vs_open", "p",          None, "GATA1 own-motif P (fill from freeze)"),
    ("06", "Gata1", "gata1_only", "vs_open", "rank",       5,    "GATA1 own-motif rank (family dominates top; GATA1 rank 5)"),
    ("06", "Gata1", "gata1_only", "vs_open", "pct_target", None, "GATA1 %target (second field; fill from prose)"),
    ("06", "Gata1", "gata1_only", "vs_open", "pct_bg",     None, "GATA1 %bg (second field; fill from prose)"),

    # --- CTCF collapse demonstration (the ONE place vs_random is cited), gated
    #     on BOTH ends: rank 1 (genome-random) -> rank 310 (accessible) ---
    ("06", "CTCF", "bcl11a_only", "vs_random", "rank", 1,    "CTCF collapse BEFORE: rank 1 genome-random"),
    ("06", "CTCF", "bcl11a_only", "vs_random", "p",    None, "CTCF vs_random P (second field; fill 1e-134?)"),
    ("06", "CTCF", "bcl11a_only", "vs_open",   "rank", 310,  "CTCF collapse AFTER: rank 310 accessible (was 248)"),

    # --- KLF/SP positive complement. Keyed on FULL HOMER motif names (not bare
    #     tokens) so a claim cannot substring-collide the way "KLF1" matched
    #     "KLF10" in fig3. The erythroid KLF1 is EKLF(Zf)/Erythrocyte at 1e-7 —
    #     that is the recruitment-model motif and must not resolve to KLF10. ---
    ("06", "KLF3(Zf)",              "bcl11a_only", "vs_open", "p", 1e-16, "KLF/SP complement: KLF3"),
    ("06", "Sp1(Zf)",              "bcl11a_only", "vs_open", "p", 1e-11, "KLF/SP complement: SP1"),
    ("06", "EKLF(Zf)/Erythrocyte", "bcl11a_only", "vs_open", "p", 1e-7,  "erythroid KLF1/EKLF (recruitment model; NOT KLF10)"),
    ("06", "EKLF(Zf)/Erythrocyte", "bcl11a_only", "vs_open", "rank", 10, "erythroid KLF1/EKLF rank 10"),

    # --- SELF-MOTIF QC (00c): "scanner works" sentence. NF-YA dropped per review;
    #     GATA1 rank 1 carries the point alone. Layout: 00c_selfmotif_qc/<assay>/
    #     (lowercase, single background). Fill from the current freeze pull. ---
    ("selfqc", "Bcl11a", "bcl11a", "self", "rank",       181,  "scanner: BCL11A own-motif rank 181 (self-QC)"),
    ("selfqc", "Gata1",  "gata1",  "self", "rank",       1,    "scanner: GATA1 own-motif rank 1 (self-QC)"),
    ("selfqc", "Gata1",  "gata1",  "self", "pct_target", 58.6, "scanner: GATA1 %target 58.6 (self-QC)"),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--claims", default=None,
                    help="TSV: source<TAB>motif<TAB>class_or_assay<TAB>background<TAB>field<TAB>prose_value[<TAB>note]")
    ap.add_argument("--selfqc-glob", default=None,
                    help="Explicit self-QC path pattern with {assay} and {bg}, "
                         "e.g. '00c_selfmotif_qc/{assay}/{bg}/knownResults.txt'. "
                         "Tried before the built-in fallbacks.")
    ap.add_argument("--out", default="reconcile_section36_report.tsv")
    args = ap.parse_args()

    def _parse_pv(field, raw):
        raw = raw.strip()
        if raw == "":
            return None
        if field.lower() in ("p", "pvalue", "p-value"):
            return raw     # keep p-values as strings (float underflow)
        try:
            return float(raw)
        except ValueError:
            return raw

    claims = []
    if args.claims:
        with open(args.claims) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line or line.startswith("#"):
                    continue
                f = line.split("\t")
                # 7-field: source, motif, class, bg, field, prose_value, note
                # (back-compat) 6-field with no source -> assume "06"
                if len(f) >= 7 or (len(f) >= 6 and f[0] in ("06", "selfqc")):
                    source, motif, sub, bg, field = f[0], f[1], f[2], f[3], f[4]
                    pv = _parse_pv(field, f[5]) if len(f) > 5 else None
                    note = f[6] if len(f) > 6 else ""
                else:
                    source = "06"
                    motif, sub, bg, field = f[0], f[1], f[2], f[3]
                    pv = _parse_pv(field, f[4]) if len(f) > 4 else None
                    note = f[5] if len(f) > 5 else ""
                claims.append((source, motif, sub, bg, field, pv, note))
    else:
        claims = CLAIMS

    out_rows = []
    header = ["source", "motif", "class", "cited_bg", "field", "prose_value",
              "vs_open_value", "vs_random_value", "vs_open_rank", "vs_random_rank",
              "verdict", "note"]
    print("\t".join(header))

    n_fail = n_crossbg = n_ok = n_missing = 0

    for source, motif, sub, cited_bg, field, prose_value, note in claims:
        is_pfield = field.lower() in ("p", "pvalue", "p-value")

        if source == "selfqc":
            # self-QC: single genome-random background per assay; no vs_open cell.
            rows_qc, info = load_selfqc(args.run_dir, cited_bg, sub, args.selfqc_glob)
            rows_open, rows_rand = None, rows_qc      # put self-QC in the "rand" column
        else:
            rows_open, _ = load_known(args.run_dir, "vs_open", sub)
            rows_rand, _ = load_known(args.run_dir, "vs_random", sub)

        def cell(rows):
            if rows is None:
                return None, None
            r = find_motif(rows, motif)
            if r is None:
                return None, None
            val, _ = field_value(r, field)
            return val, r["rank"]

        v_open, rank_open = cell(rows_open)
        v_rand, rank_rand = cell(rows_rand)

        prose_cmp = prose_value
        if is_pfield and prose_value is not None:
            prose_cmp = _plog10(prose_value if isinstance(prose_value, str)
                                else f"{prose_value:.0e}")

        # For selfqc, the canonical cell is the self-QC (rand column) and there is
        # no OTHER background to cross-check against.
        if source == "selfqc":
            canon = v_rand
            other = None
        else:
            canon = v_open if BACKGROUNDS.get(cited_bg) == "vs_open" else v_rand
            other = v_rand if BACKGROUNDS.get(cited_bg) == "vs_open" else v_open

        verdict = ""
        both_missing = (rows_open is None and rows_rand is None)
        if both_missing:
            verdict = "MISSING_FILES"; n_missing += 1
        elif prose_value is None:
            verdict = "PULL_ONLY (no prose value given)"
        elif approx_equal(prose_cmp, canon, is_pfield):
            verdict = "OK"; n_ok += 1
        elif other is not None and approx_equal(prose_cmp, other, is_pfield):
            verdict = "CROSS_BACKGROUND (prose matches the OTHER background)"
            n_crossbg += 1
        else:
            verdict = "MISMATCH"; n_fail += 1

        def fmt(x, as_p=False):
            if x is None:
                return "NA"
            if isinstance(x, float):
                if x != x:
                    return "NaN"
                if as_p:
                    return f"1e{int(round(x))}"
                if 0 < x < 1e-3:
                    return f"{x:.0e}"
                return f"{x:.3g}"
            return str(x)

        # column meaning: for selfqc, vs_random_* holds the self-QC value/rank
        row = [source, motif, sub, cited_bg, field,
               fmt(prose_cmp, is_pfield),
               fmt(v_open, is_pfield), fmt(v_rand, is_pfield),
               fmt(rank_open), fmt(rank_rand),
               verdict, note]
        out_rows.append(row)
        print("\t".join(row))

    with open(args.out, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in out_rows:
            fh.write("\t".join(r) + "\n")

    print("\n# SUMMARY", file=sys.stderr)
    print(f"#   OK:               {n_ok}", file=sys.stderr)
    print(f"#   CROSS_BACKGROUND: {n_crossbg}  (prose cites the wrong background — fig7-class error)",
          file=sys.stderr)
    print(f"#   MISMATCH:         {n_fail}", file=sys.stderr)
    print(f"#   MISSING_FILES:    {n_missing}", file=sys.stderr)
    print(f"#   report: {args.out}", file=sys.stderr)
    print("#   §3.6 should not lock until CROSS_BACKGROUND and MISMATCH are both 0.",
          file=sys.stderr)

    # non-zero exit if anything failed, so this can gate a pre-lock check
    sys.exit(1 if (n_fail or n_crossbg or n_missing) else 0)


if __name__ == "__main__":
    main()
