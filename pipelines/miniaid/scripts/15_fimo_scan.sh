#!/usr/bin/env bash
# =============================================================================
# 15_fimo_scan.sh
# FIMO motif scanning (BCL11A, GATA1, NF-YA) on the Ch5 ATAC consensus universe
# and the DA peak subsets from step 10.
#
# ── THREE INDEPENDENT BREAKS FIXED HERE (2026-07-16) ────────────────────────
# This step reported SUCCESS while producing an all-zero motif matrix. Three
# separate faults, each sufficient on its own:
#
#   1. normalize_bed() logged to stdout AND echoed its return path, and was
#      called as norm_bed="$(normalize_bed ...)". The caller captured the log
#      lines TOO, so norm_bed was a multi-line string, `[[ ! -s "$norm_bed" ]]`
#      was true, and run_fimo skipped every motif with the message
#      "normalized BED empty" — about a BED that was perfectly fine.
#      Step 09 already knew about this hazard: get_ref_peaks carries the
#      comment "Echoes a path (does not log, so it is safe to call inside
#      $(...))" and choose_ref uses a nameref "so its log lines are not
#      captured". Step 15 was the one place the rule lapsed.
#      Fixed twice over: logging.sh now writes to stderr (so $() cannot capture
#      it), AND this script uses namerefs rather than command substitution.
#
#   2. It looked for fimo.tsv. This cluster's MEME suite writes fimo.txt — the
#      WT pipeline hit this in May 2026 and sed'd the filename across three
#      scripts. Both the skip guard and the aggregator missed every hit table.
#      Now resolved via FIMO_OUT_NAMES, newest name first.
#
#   3. It emitted presence/absence only, while step 20's Panel A is titled
#      "Motif count vs ATAC LFC" with x-axis "{motif} motif count". A 0/1 flag
#      cannot make that panel. Both matrices are now emitted natively.
#
# Peak IDs are chrom_start_end, matching utils.peak_id_from_coords(). Step 20
# used to parse chr:start-end, so its spatial join produced an empty BED, fell
# through to a string merge that matched zero rows, and Fig 5 rendered as three
# "No data" placeholders.
#
# Args:
#   1: CONSENSUS_DIR     step 04 output
#   2: COOCCUPANCY_DIR   step 10 output (DA peak BEDs)
#   3: GENOME_FASTA
#   4: MOTIF_DIR
#   5: OUTDIR
#
# Outputs, per scan set:
#   <label>.norm.bed                  BED3 + unique chrom_start_end id
#   <label>_<motif>/                  FIMO output dir
#   <label>_motif_counts.tsv          per-peak HIT COUNT   (step 20 Panel A)
#   <label>_motif_presence.tsv        per-peak 0/1         (step 20 Panels B/C)
#   fimo_scan_manifest.tsv            what ran, what was found
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"
module purge &>/dev/null || true

CONSENSUS_DIR="${1:?CONSENSUS_DIR required}"
COOCCUPANCY_DIR="${2:?COOCCUPANCY_DIR required}"
GENOME_FASTA="${3:?GENOME_FASTA required}"
MOTIF_DIR="${4:?MOTIF_DIR required}"
OUTDIR="${5:?OUTDIR required}"
FIMO_THRESH="${FIMO_THRESH:-1e-4}"
FIMO_OUT_NAMES="${FIMO_OUT_NAMES:-fimo.txt fimo.tsv}"

mkdir -p "${OUTDIR}"
log_info "15_fimo_scan: output → ${OUTDIR}"

# ── FIMO ─────────────────────────────────────────────────────────────────────
if ! command -v fimo &>/dev/null; then
    module load "${MEME_MODULE:-meme}" 2>/dev/null || true
    if ! command -v fimo &>/dev/null; then
        log_error "fimo not found. Set MEME_MODULE in pipeline.config."
        exit 1
    fi
fi
log_info "fimo: $(command -v fimo)"
log_info "FIMO output names (priority order): ${FIMO_OUT_NAMES}"

load_dependency "${BEDTOOLS_MODULE:-bedtools/2.31.0}" bedtools || exit 1
require_file "${GENOME_FASTA}" "hg19 genome FASTA"

declare -A MEME_FILES=(
    ["BCL11A"]="${MOTIF_DIR}/${MOTIF_BCL11A_MEME:-BCL11A.meme}"
    ["GATA1"]="${MOTIF_DIR}/${MOTIF_GATA1_MEME:-GATA1.meme}"
    ["NFYA"]="${MOTIF_DIR}/${MOTIF_NFYA_MEME:-NFYA.meme}"
)

declare -A SCAN_BEDS=(
    ["atac_consensus"]="${CONSENSUS_DIR}/atac/atac_consensus.bed"
    ["atac_gained"]="${COOCCUPANCY_DIR}/atac_gained_peaks.bed"
    ["atac_lost"]="${COOCCUPANCY_DIR}/atac_lost_peaks.bed"
    ["atac_all_da"]="${COOCCUPANCY_DIR}/atac_all_peaks.bed"
)

# ── find_fimo_out <run_dir> <outvar> ─────────────────────────────────────────
# NAMEREF return. Never echo a value from a function that also logs.
find_fimo_out() {
    local _ff_dir="$1"
    local -n _ff_out="$2"     # underscore-prefixed: see normalize_bed
    _ff_out=""
    local _ff_n
    for _ff_n in ${FIMO_OUT_NAMES}; do
        if [[ -s "${_ff_dir}/${_ff_n}" ]]; then
            _ff_out="${_ff_dir}/${_ff_n}"
            return 0
        fi
    done
    return 1
}

# ── normalize_bed <label> <src_bed> <outvar> ─────────────────────────────────
# NAMEREF return — this is the bug that disabled every scan. col4 is
# chrom_start_end: unique per distinct interval (no biological dedup — the
# beta-globin paralogs keep distinct coordinates) and coordinate-recoverable,
# so step 20 can rebuild a BED for its spatial join.
# NOTE on the local names below: every internal variable is prefixed _nb_.
# A nameref binds by NAME, so if this function declared `local norm_bed` while
# the caller passed the string "norm_bed", the nameref would resolve to this
# function's own local and the caller would receive nothing. The underscore
# prefix makes a collision with a caller's variable name implausible.
normalize_bed() {
    local _nb_label="$1" _nb_src="$2"
    local -n _nb_out="$3"
    local _nb_path="${OUTDIR}/${_nb_label}.norm.bed"
    local _nb_tmp="${_nb_path}.tmp.$$"

    awk 'BEGIN{OFS="\t"}
         /^#/ {next}
         NF>=3 {
             gsub(/\r$/, "", $3)
             print $1, $2, $3, $1"_"$2"_"$3
         }' "${_nb_src}" > "${_nb_tmp}"

    local _nb_rows _nb_uniq
    _nb_rows=$(wc -l < "${_nb_tmp}")
    _nb_uniq=$(cut -f4 "${_nb_tmp}" | sort -u | wc -l)
    log_info "  ${_nb_label}: ${_nb_rows} peaks, ${_nb_uniq} unique ids"
    if [[ "${_nb_rows}" -ne "${_nb_uniq}" ]]; then
        log_warn "  ${_nb_label}: ${_nb_rows} rows but ${_nb_uniq} unique ids — exact-duplicate intervals in source"
    fi
    if [[ "${_nb_rows}" -lt 1 ]]; then
        rm -f "${_nb_tmp}"
        _nb_out=""
        return 1
    fi
    mv -f "${_nb_tmp}" "${_nb_path}"
    _nb_out="${_nb_path}"
    return 0
}

MANIFEST="${OUTDIR}/fimo_scan_manifest.tsv"
printf 'scan_set\tn_peaks\tmotif\tfimo_table\tn_hits\tn_peaks_with_hit\n' > "${MANIFEST}"

for bed_label in atac_consensus atac_gained atac_lost atac_all_da; do
    bed_file="${SCAN_BEDS[${bed_label}]}"
    if [[ ! -s "${bed_file}" ]]; then
        log_warn "BED missing or empty, skipping ${bed_label}: ${bed_file}"
        continue
    fi

    norm_bed=""
    if ! normalize_bed "${bed_label}" "${bed_file}" norm_bed; then
        log_warn "  ${bed_label}: normalisation produced nothing — skipping"
        continue
    fi

    # Extract sequences ONCE per scan set, not once per motif. The old script
    # ran getfasta inside run_fimo, so the consensus FASTA was rebuilt three
    # times into three motif subdirectories.
    fasta="${OUTDIR}/${bed_label}.fa"
    if [[ ! -s "${fasta}" ]]; then
        log_info "  getfasta: ${bed_label} ($(wc -l < "${norm_bed}") peaks)"
        # -nameOnly: the FASTA header IS col4, so no "::coords" suffix to parse
        bedtools getfasta -fi "${GENOME_FASTA}" -bed "${norm_bed}" \
                          -fo "${fasta}.tmp.$$" -nameOnly
        if [[ ! -s "${fasta}.tmp.$$" ]]; then
            log_error "  getfasta produced an empty FASTA — check GENOME_FASTA and chrom naming"
            rm -f "${fasta}.tmp.$$"
            exit 1
        fi
        mv -f "${fasta}.tmp.$$" "${fasta}"
    else
        log_info "  [skip] FASTA exists: ${bed_label}.fa"
    fi

    for motif_name in BCL11A GATA1 NFYA; do
        meme="${MEME_FILES[${motif_name}]}"
        run_dir="${OUTDIR}/${bed_label}_${motif_name,,}"

        if [[ ! -f "${meme}" ]]; then
            log_warn "  MEME file not found, skipping ${motif_name}: ${meme}"
            continue
        fi

        fimo_tbl=""
        if find_fimo_out "${run_dir}" fimo_tbl; then
            log_info "  [skip] ${bed_label} ${motif_name}: $(basename "${fimo_tbl}") exists"
        else
            log_info "  FIMO: ${motif_name} on ${bed_label}"
            mkdir -p "${run_dir}"
            fimo --thresh "${FIMO_THRESH}" --oc "${run_dir}" "${meme}" "${fasta}"

            if ! find_fimo_out "${run_dir}" fimo_tbl; then
                log_error "  FIMO produced no hit table in ${run_dir}"
                log_error "  Looked for: ${FIMO_OUT_NAMES}. Found: $(ls "${run_dir}" 2>/dev/null | tr '\n' ' ')"
                exit 1
            fi
        fi

        n_hits=$(grep -vc '^#' "${fimo_tbl}" 2>/dev/null || echo 0)
        n_pk=$(awk -F'\t' 'NR>1 && $0 !~ /^#/ {print $3}' "${fimo_tbl}" 2>/dev/null | sort -u | wc -l)
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
            "${bed_label}" "$(wc -l < "${norm_bed}")" "${motif_name}" \
            "$(basename "${fimo_tbl}")" "${n_hits}" "${n_pk}" >> "${MANIFEST}"
    done
done

# ── Aggregate: BOTH a count matrix and a presence matrix ─────────────────────
log_info "Building per-peak motif count and presence tables"
export FIMO_OUTDIR="${OUTDIR}"
export FIMO_OUT_NAMES

load_python || exit 1
python3 - << 'PYEOF'
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(os.environ["PIPELINE_SCRIPTS"] + "/utils.py"))
                if os.environ.get("PIPELINE_SCRIPTS") else ".")
import pandas as pd
from utils import find_fimo_output, load_fimo

outdir = os.environ["FIMO_OUTDIR"]
bed_labels = ["atac_consensus", "atac_gained", "atac_lost", "atac_all_da"]
motifs = ["BCL11A", "GATA1", "NFYA"]


def all_ids(norm_bed):
    """Complete id list from col4, order-preserving."""
    ids, seen = [], set()
    with open(norm_bed) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 4:
                continue
            if p[3] not in seen:
                seen.add(p[3])
                ids.append(p[3])
    return ids


for label in bed_labels:
    norm_bed = os.path.join(outdir, f"{label}.norm.bed")
    if not os.path.exists(norm_bed):
        continue
    ids = all_ids(norm_bed)
    if not ids:
        print(f"  {label}: no ids — skipping", file=sys.stderr)
        continue

    # Seed BOTH matrices from the FULL id list. Peaks with no hit must be
    # present as zeros: step 20's co-occurrence needs the denominator.
    counts = {p: {m: 0 for m in motifs} for p in ids}
    presence = {p: {m: 0 for m in motifs} for p in ids}
    id_set = set(ids)

    for motif in motifs:
        run_dir = os.path.join(outdir, f"{label}_{motif.lower()}")
        tbl = find_fimo_output(run_dir)
        if tbl is None:
            print(f"  {label} {motif}: no FIMO table in {run_dir}", file=sys.stderr)
            continue
        fimo = load_fimo(tbl)
        if fimo.empty or "sequence_name" not in fimo.columns:
            print(f"  {label} {motif}: no usable hits "
                  f"(cols={list(fimo.columns)[:5]})", file=sys.stderr)
            continue

        # -nameOnly means the header IS chrom_start_end. Strip a "::coords"
        # suffix defensively in case a future run drops -nameOnly.
        seq = (fimo["sequence_name"].astype(str)
               .str.split("::").str[0].str.strip())
        unknown = set(seq.unique()) - id_set
        if unknown:
            print(f"  WARNING: {len(unknown)} {motif} hit ids not in {label} "
                  f"(e.g. {sorted(unknown)[:3]})", file=sys.stderr)

        per_peak = seq[seq.isin(id_set)].value_counts()
        for pid, n in per_peak.items():
            counts[pid][motif] = int(n)
            presence[pid][motif] = 1
        print(f"  {label} {motif}: {len(per_peak)} peaks with >=1 hit, "
              f"{int(per_peak.sum())} hits total, max {int(per_peak.max())}/peak")

    for name, d in (("counts", counts), ("presence", presence)):
        df = pd.DataFrame.from_dict(d, orient="index")[motifs].astype(int)
        df.index.name = "peak_id"
        p = os.path.join(outdir, f"{label}_motif_{name}.tsv")
        df.to_csv(p, sep="\t")
        n_any = int((df.sum(axis=1) > 0).sum())
        print(f"  Written: {os.path.basename(p)}  "
              f"({len(df)} peaks, {n_any} with >=1 motif)")

        # An all-zero matrix is the exact shape of this step's historical
        # failure: well-formed, plausible, and wrong. Say so loudly.
        if n_any == 0 and len(df) > 0:
            print(f"  WARNING: {os.path.basename(p)} is ALL ZERO across "
                  f"{len(df)} peaks. That is a wiring failure, not a result.",
                  file=sys.stderr)
PYEOF

log_info "FIMO scan manifest:"
column -t -s $'\t' "${MANIFEST}" 2>/dev/null || cat "${MANIFEST}"
log_info "15_fimo_scan: done"
