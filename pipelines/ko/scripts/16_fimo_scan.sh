#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — shared utils from <repo>/lib
# =============================================================================
# 16_fimo_scan.sh
# FIMO PWM motif scan of the canonical KO-gained set (step 17), within peak
# spans. Emits per-peak counts + presence flags keyed on peakID for the freeze.
#
# WHAT CHANGED AND WHY
#   The previous version scanned the nine CONSENSUS peak sets (atac/gata1/nfya
#   x ko51/ko56, plus the three WT sets) and wrote per-label occurrence tables.
#   Nothing in the pipeline read them: no script referenced fimo.tsv,
#   motif_summary.tsv or all_labels_motif_summary.tsv. Meanwhile it was the most
#   expensive step here -- getfasta + FIMO over 105,688 WT NF-YA peaks alone.
#   It also had two silent defects: summarize_all globbed "${OUT}/*/..." one
#   level deep while fimo_out_dir() routed NF-YA labels to "${OUT}/nfya/<label>/"
#   (so all three NF-YA scans were computed and then dropped), and the
#   per-label checkpoint tested fimo.tsv rather than the summary, so a job
#   killed between FIMO writing and the summariser running would skip that label
#   on every subsequent rerun, forever.
#
# THE STORED-SCORE CAP -- WHY --max-stored-scores IS SET EXPLICITLY
#   FIMO's --max-stored-scores defaults to 100,000, and that budget is GLOBAL
#   ACROSS EVERY MOTIF IN THE RUN. When it is exceeded FIMO discards the lowest
#   scorers and RAISES the p-value threshold, silently. Combining BCL11A+GATA1+
#   NFYA into one scan (which is correct -- one pass over the sequences, and FIMO
#   labels every hit with its own motif_id so attribution is exact) makes that
#   shared cap 3x easier to hit than three separate runs.
#
#   Threshold escalation produces a FLAT, SIZE-INDEPENDENT hit count -- which is
#   exactly the old version's signature: 26-48 peaks-with-motif across peak sets
#   spanning 5,096 to 105,688 (a 20-fold range), three motifs, one run, ~100k+
#   hits expected at p<1e-4.
#
#   At the current scale this cannot bite -- gained_set is ~4k peaks and yields
#   ~2,100 hits against a 100,000 cap. But "safe because the input happens to be
#   small" is not a property worth relying on, so the cap is raised explicitly
#   and BOTH failure modes are checked: FIMO's own warning (hard fail) and the
#   reported p-value ceiling (warning).
#
#   This version scans gained_set.bed instead, and emits a peakID-keyed table
#   that step 22 joins into the freeze. That puts the FIMO PWM call for BCL11A
#   next to step 19's LITERAL TGRCCA call on the SAME regions, so the two can be
#   compared directly. Their disagreement is the PWM-quality question: if the
#   PWM finds nothing where the literal string finds sites, the genome-wide
#   BCL11A null is matrix quality rather than biology. Note the pipeline holds
#   three BCL11A motif representations that are NOT interchangeable -- this PWM
#   (BCL11A.meme), step 19's literal TGRCCA, and HOMER's known
#   Bcl11a(Zf)/HSPC-BCL11A-ChIP-Seq matrix used by steps 06/14 (whose -ln(P)
#   correlates with Gata1's at r=0.999 and is a GATA shadow).
#
# NF-YA PARTITION
#   Thesis-scope split, not data quality: NF-YA may or may not appear in the
#   final thesis, so each analysis is emitted BOTH ways.
#       fimo_by_peak.tsv            bcl11a_*, gata1_*             (primary)
#       nfya/fimo_by_peak_nfya.tsv  bcl11a_*, gata1_*, nfya_*     (inclusive)
#   One scan, two projections of the raw FIMO output -- neither file is parsed
#   out of the other. Same pattern as step 17's assign_subclass_dual(), which
#   emits both subclass schemes from one pass.
#
# DEPENDS ON STEP 17. The wrapper must run this AFTER gained_set and declare
#   STEP_DEPS[fimo_scan]="gained_set". Directory numbers are labels, not order
#   (step 15 already runs before step 03).
#
# Inputs (env via pipeline.config + step 17):
#   GAINED_SET        ${RUN_DIR}/17_gained_set/gained_set.bed
#   HG19_FASTA, MOTIFS_DIR, FIMO_THRESHOLD (default 1e-4)
#   FIMO_MAX_STORED_SCORES (default 1000000)
#
# Outputs (to STEP_OUT_DIR):
#   fimo_by_peak.tsv                peakID + per-factor count/flag (primary)
#   nfya/fimo_by_peak_nfya.tsv      same + nfya_*
#   fimo_raw/fimo.tsv               raw FIMO hits
#   fimo_raw/motif_map.tsv          motif_id -> factor (REVIEW THIS)
#   motif_summary.tsv               per-factor totals (primary)
#   nfya/motif_summary_nfya.tsv
# =============================================================================

set -euo pipefail

source "${HATKIT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}/lib/shell_utils.sh"

load_dependency "meme" || load_dependency "meme-suite" || {
    echo "ERROR: meme/fimo not available. Try: module load meme" >&2
    exit 1
}
if ! command -v fimo &>/dev/null; then
    echo "ERROR: fimo not found after loading meme module" >&2
    exit 1
fi
echo "fimo: $(command -v fimo)  $(fimo --version 2>&1 | head -1)"

if ! command -v bedtools &>/dev/null; then
    load_dependency "bedtools" || { echo "ERROR: bedtools not available" >&2; exit 1; }
fi

# Resolve a python3 with pandas BEFORE anything else can shadow it (same
# hazard step 21 documents: conda-provided python3 has numpy but not pandas).
PY="${PYTHON_BIN:-$(command -v python3 || true)}"
if [[ -z "${PY}" ]] || ! "${PY}" -c 'import pandas' >/dev/null 2>&1; then
    echo "ERROR: no python3 with pandas available (resolved: ${PY:-none})." >&2
    echo "       The wrapper exports PYTHON_BIN; standalone runs need" >&2
    echo "       'module load python/3.9.9' first." >&2
    exit 1
fi
echo "python3: ${PY}"

OUT="${STEP_OUT_DIR}"
mkdir -p "${OUT}" "${OUT}/nfya" "${OUT}/fimo_raw"

RUN_DIR="${RUN_DIR:-.}"
GAINED_SET="${GAINED_SET:-${RUN_DIR}/17_gained_set/gained_set.bed}"
GENOME="${HG19_FASTA}"
THRESHOLD="${FIMO_THRESHOLD:-1e-4}"
MAX_STORED="${FIMO_MAX_STORED_SCORES:-1000000}"
MOTIFS_DIR="${MOTIFS_DIR:?MOTIFS_DIR must be set}"

if [[ ! -s "${GAINED_SET}" ]]; then
    echo "ERROR: gained_set.bed not found or empty: ${GAINED_SET}" >&2
    echo "       Run step 17 first. This step depends on it." >&2
    exit 1
fi
if [[ ! -s "${GENOME}" ]]; then
    echo "ERROR: genome FASTA not found: ${GENOME}" >&2
    exit 1
fi
echo "gained set: ${GAINED_SET}  ($(wc -l < "${GAINED_SET}") peaks)"

# ── Deliverable checkpoint ────────────────────────────────────────────────────
# Tests the DELIVERABLE, not an intermediate. The previous version checkpointed
# on fimo.tsv, so a job killed after FIMO wrote but before the summariser ran
# left the label permanently un-summarised and silently absent downstream.
if [[ -s "${OUT}/fimo_by_peak.tsv" && -s "${OUT}/nfya/fimo_by_peak_nfya.tsv" ]]; then
    echo "  CHECKPOINT: fimo_by_peak.tsv + nfya/ copy exist — skipping"
    exit 0
fi

# ── 1. Combine motif files, recording which factor each MOTIF id belongs to ──
# FIMO takes a single motif file, and its output identifies hits only by
# motif_id. To attribute a hit to a factor we must know which file each id came
# from, so the combine step emits motif_map.tsv alongside the merged .meme.
COMBINED="${OUT}/fimo_raw/combined_motifs.meme"
MOTIF_MAP="${OUT}/fimo_raw/motif_map.tsv"

declare -a MOTIF_FILES=() MOTIF_FACTORS=()
for spec in "BCL11A:bcl11a" "GATA1:gata1" "NFYA:nfya"; do
    stem="${spec%%:*}"; factor="${spec##*:}"
    found=""
    for cand in "${MOTIFS_DIR}/${stem}.meme" "${MOTIFS_DIR}/${stem}.MEME"; do
        [[ -s "${cand}" ]] && { found="${cand}"; break; }
    done
    if [[ -z "${found}" ]]; then
        echo "ERROR: no .meme motif file for ${stem} in ${MOTIFS_DIR}" >&2
        ls -1 "${MOTIFS_DIR}" >&2
        exit 1
    fi
    MOTIF_FILES+=("${found}"); MOTIF_FACTORS+=("${factor}")
    printf '  motif: %-7s <- %s\n' "${factor}" "${found}"
done

"${PY}" - "${COMBINED}" "${MOTIF_MAP}" "${MOTIF_FILES[@]}" "--factors" "${MOTIF_FACTORS[@]}" <<'PYEOF'
import sys
out_meme, out_map = sys.argv[1], sys.argv[2]
rest = sys.argv[3:]
i = rest.index("--factors")
files, factors = rest[:i], rest[i+1:]
assert len(files) == len(factors), "file/factor mismatch"

header, body, rows = [], [], []
for fpath, factor in zip(files, factors):
    with open(fpath) as fh:
        lines = fh.readlines()
    first = next((i for i, l in enumerate(lines) if l.startswith("MOTIF")), None)
    if first is None:
        sys.exit(f"ERROR: no MOTIF line in {fpath}")
    if not header:
        header = lines[:first]          # ALPHABET / strands / background
    body.extend(lines[first:])
    for l in lines:
        if l.startswith("MOTIF"):
            parts = l.split()
            mid = parts[1] if len(parts) > 1 else ""
            alt = parts[2] if len(parts) > 2 else ""
            rows.append((mid, alt, factor, fpath))

with open(out_meme, "w") as fh:
    fh.writelines(header); fh.writelines(body)
with open(out_map, "w") as fh:
    fh.write("motif_id\tmotif_alt_id\tfactor\tsource_file\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")

ids = [r[0] for r in rows]
if len(set(ids)) != len(ids):
    sys.exit(f"ERROR: duplicate MOTIF ids across files: {ids}. FIMO hits could "
             f"not be attributed to a factor unambiguously.")
print(f"  Combined {len(files)} motif file(s), {len(rows)} MOTIF record(s)")
for mid, alt, factor, _ in rows:
    print(f"    {factor:<7} motif_id={mid!r} alt={alt!r}")
PYEOF

grep -qc '^MOTIF' "${COMBINED}" || { echo "ERROR: ${COMBINED} has no MOTIF lines" >&2; exit 1; }

# ── 2. Peak sequences (peak-span restricted, headers = peakID) ───────────────
# -nameOnly: FIMO's sequence_name becomes the peakID directly, so the join is on
# peakID and never on a coordinate string.
FASTA="${OUT}/fimo_raw/gained_peaks.fa"
if [[ -s "${FASTA}" ]]; then
    echo "  CHECKPOINT: gained_peaks.fa exists — skipping getfasta"
else
    echo "[$(date '+%H:%M:%S')] getfasta on $(wc -l < "${GAINED_SET}") gained peaks..."
    bedtools getfasta -nameOnly -fi "${GENOME}" -bed "${GAINED_SET}" -fo "${FASTA}.tmp"
    [[ -s "${FASTA}.tmp" ]] || { echo "ERROR: getfasta produced an empty FASTA" >&2
                                rm -f "${FASTA}.tmp"; exit 1; }
    mv -f "${FASTA}.tmp" "${FASTA}"     # atomic: a killed job never leaves a partial
    echo "  Written: ${FASTA} ($(grep -c '^>' "${FASTA}") sequences)"
fi

# ── 3. FIMO ──────────────────────────────────────────────────────────────────
FIMO_DIR="${OUT}/fimo_raw/fimo"
if [[ -s "${FIMO_DIR}/fimo.tsv" ]]; then
    echo "  CHECKPOINT: fimo.tsv exists — skipping scan"
else
    echo "[$(date '+%H:%M:%S')] FIMO scan (thresh=${THRESHOLD}, max-stored-scores=${MAX_STORED})..."
    rm -rf "${FIMO_DIR}.tmp"
    FIMO_ERR="${OUT}/fimo_raw/fimo.stderr.log"
    if ! fimo --thresh "${THRESHOLD}" --max-stored-scores "${MAX_STORED}" \
              --oc "${FIMO_DIR}.tmp" --no-qvalue \
              "${COMBINED}" "${FASTA}" 2> "${FIMO_ERR}"; then
        cat "${FIMO_ERR}" >&2
        echo "ERROR: fimo exited non-zero" >&2
        exit 1
    fi
    cat "${FIMO_ERR}" >&2
    [[ -s "${FIMO_DIR}.tmp/fimo.tsv" ]] || {
        echo "ERROR: FIMO exited 0 but wrote no fimo.tsv" >&2; exit 1; }

    # FIMO announces threshold escalation on stderr. If it fired, every count in
    # this run is capped rather than measured -- fail rather than emit them.
    # Match FIMO's actual escalation message, NOT the flag name -- FIMO echoing
    # its own command line ("--max-stored-scores=N") must not read as a failure.
    if grep -qiE "reached maximum number of stored|raising (the )?p-value threshold" \
            "${FIMO_ERR}"; then
        echo "" >&2
        echo "ERROR: FIMO hit its stored-score cap and RAISED the p-value threshold." >&2
        grep -iE "reached maximum number of stored|raising (the )?p-value threshold" \
             "${FIMO_ERR}" | sed 's/^/         /' >&2
        echo "       Every hit count from this run is capped, not measured: the counts" >&2
        echo "       become flat and independent of input size. Raise" >&2
        echo "       FIMO_MAX_STORED_SCORES (currently ${MAX_STORED}) and re-run." >&2
        rm -rf "${FIMO_DIR}.tmp"
        exit 1
    fi

    rm -rf "${FIMO_DIR}"
    mv -T "${FIMO_DIR}.tmp" "${FIMO_DIR}"
    echo "  Written: ${FIMO_DIR}/fimo.tsv"
fi

# ── 4. Per-peak table, emitted BOTH ways ─────────────────────────────────────
export GAINED_SET MOTIF_MAP OUT THRESHOLD
"${PY}" - "${FIMO_DIR}/fimo.tsv" <<'PYEOF'
import os, sys
import pandas as pd

fimo_tsv = sys.argv[1]
gained   = os.environ["GAINED_SET"]
map_p    = os.environ["MOTIF_MAP"]
out      = os.environ["OUT"]
thresh   = float(os.environ["THRESHOLD"])

peaks = pd.read_csv(gained, sep="\t", header=None, usecols=[3], names=["peakID"])
peaks = peaks.drop_duplicates()
if peaks["peakID"].duplicated().any():
    sys.exit("ERROR: duplicate peakIDs in gained_set.bed — not canonical")
n_peaks = len(peaks)

mm = pd.read_csv(map_p, sep="\t", dtype=str)
id2factor = dict(zip(mm["motif_id"], mm["factor"]))
factors = list(dict.fromkeys(mm["factor"]))

# FIMO appends '#'-prefixed provenance lines after the table; comment='#' drops
# them. The header line itself is NOT '#'-prefixed, so it survives.
hits = pd.read_csv(fimo_tsv, sep="\t", comment="#")
hits = hits.dropna(subset=["motif_id", "sequence_name"])
hits["motif_id"] = hits["motif_id"].astype(str)

unknown = sorted(set(hits["motif_id"]) - set(id2factor))
if unknown:
    sys.exit(f"ERROR: FIMO reported motif_id(s) absent from motif_map.tsv: "
             f"{unknown}. Cannot attribute hits to a factor.")
hits["factor"] = hits["motif_id"].map(id2factor)

# Backstop for the stored-score cap, in case the stderr log is gone (e.g. this
# run checkpointed on an existing fimo.tsv). If FIMO raised the threshold, every
# reported hit sits below the NEW stricter one, so the observed p ceiling falls
# well short of what was requested. Under a threshold that was actually honoured
# the p-values run right up to it.
_pcol = next((c for c in ("p-value", "p_value", "pvalue") if c in hits.columns), None)
if _pcol is not None and len(hits):
    _maxp = float(hits[_pcol].max())
    print(f"  p-value ceiling in fimo.tsv: {_maxp:.3e} (requested threshold {thresh:.3e})")
    if _maxp < thresh * 0.5:
        print(f"  WARNING: the reported p-value ceiling is {thresh/_maxp:.1f}x below the "
              f"requested threshold.", file=sys.stderr)
        print(f"           That is the signature of FIMO raising the threshold after "
              f"hitting its stored-score cap.", file=sys.stderr)
        print(f"           Counts would be flat and independent of input size. Check "
              f"{out}/fimo_raw/fimo.stderr.log,", file=sys.stderr)
        print(f"           raise FIMO_MAX_STORED_SCORES, delete {out}/fimo_raw/fimo/ "
              f"and re-run.", file=sys.stderr)
else:
    print("  NOTE: no p-value column in fimo.tsv — cap backstop check skipped",
          file=sys.stderr)

# sequence_name IS the peakID (getfasta -nameOnly). Some bedtools builds append
# a strand suffix; strip defensively.
hits["peakID"] = (hits["sequence_name"].astype(str)
                  .str.split("::").str[0].str.split("(").str[0])
stray = sorted(set(hits["peakID"]) - set(peaks["peakID"]))
if stray:
    sys.exit(f"ERROR: {len(stray)} FIMO sequence_name(s) are not peakIDs from "
             f"gained_set.bed (e.g. {stray[:3]}). getfasta -nameOnly failed?")

tbl = peaks.copy()
for f in factors:
    cnt = (hits[hits["factor"] == f].groupby("peakID").size()
           .rename(f"{f}_fimo_count"))
    tbl = tbl.merge(cnt, on="peakID", how="left")
    tbl[f"{f}_fimo_count"] = tbl[f"{f}_fimo_count"].fillna(0).astype(int)
    tbl[f"{f}_fimo"] = (tbl[f"{f}_fimo_count"] > 0).astype(int)

NFYA_FACTORS = {"nfya"}
prim = [f for f in factors if f not in NFYA_FACTORS]


def emit(cols_factors, tsv_path, summ_path, tag):
    cols = ["peakID"] + [c for f in cols_factors
                         for c in (f"{f}_fimo_count", f"{f}_fimo")]
    sub = tbl[cols]
    if len(sub) != n_peaks:
        sys.exit(f"ERROR: {tag} has {len(sub)} rows vs {n_peaks} gained peaks")
    os.makedirs(os.path.dirname(tsv_path), exist_ok=True)
    sub.to_csv(tsv_path, sep="\t", index=False)
    summ = pd.DataFrame([{
        "factor": f,
        "peaks_with_motif": int(tbl[f"{f}_fimo"].sum()),
        "total_peaks": n_peaks,
        "pct_peaks": round(tbl[f"{f}_fimo"].sum() / n_peaks * 100, 2),
        "total_hits": int(tbl[f"{f}_fimo_count"].sum()),
    } for f in cols_factors])
    summ.to_csv(summ_path, sep="\t", index=False)
    print(f"\n  {tag}: {tsv_path}  ({len(sub)} rows x {len(cols)} cols)")
    for _, r in summ.iterrows():
        print(f"    {r['factor']:<7} {r['peaks_with_motif']:>6}/{n_peaks} peaks "
              f"({r['pct_peaks']:>5.1f}%)  {r['total_hits']} hits")


# Both projections of the same raw scan; neither parsed from the other.
emit(prim, os.path.join(out, "fimo_by_peak.tsv"),
     os.path.join(out, "motif_summary.tsv"), "PRIMARY (NF-YA-free)")
emit(factors, os.path.join(out, "nfya", "fimo_by_peak_nfya.tsv"),
     os.path.join(out, "nfya", "motif_summary_nfya.tsv"), "NF-YA-inclusive")
PYEOF

for f in "${OUT}/fimo_by_peak.tsv" "${OUT}/nfya/fimo_by_peak_nfya.tsv"; do
    [[ -s "${f}" ]] || { echo "ERROR: expected deliverable missing: ${f}" >&2; exit 1; }
done

echo ""
echo "16_fimo_scan complete. Outputs in ${OUT}"
echo "  Step 22 joins fimo_by_peak.tsv into the primary freeze and"
echo "  nfya/fimo_by_peak_nfya.tsv into the NF-YA-inclusive freeze."
echo "  Compare bcl11a_fimo (PWM, here) against bcl11a_motif (literal TGRCCA,"
echo "  step 19) on the same peakIDs -- disagreement is PWM quality, not biology."
