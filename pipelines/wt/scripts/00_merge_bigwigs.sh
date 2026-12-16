#!/usr/bin/env bash
# 00_merge_bigwigs.sh — generate replicate-mean bigWigs per assay
#
# Averages the two per-replicate RPGC-normalized bigWigs into a single
# merged track for each assay. Merged bigWigs live in the input assay
# directories (shared stable location, not in dated run dirs) so they
# can be reused across pipeline runs without regeneration.
#
# Method: bigwigAverage (deepTools) with --operation mean
#
# Invoked via:  ./run_wt_pipeline.sh --merge-bigwigs
# NOT run as part of the default sequential pipeline (steps 01-13).
# Steps 03 and 09 depend on these files being present.
#
# Inputs (from env): WRAPPER_DIR
#   Per-replicate bigWigs from samples.tsv
# Outputs: <assay_dir>/<assay_lower>_merged.bw
#   e.g. WT_dir/ATAC/atac_merged.bw

# Revised 2026-06-25: source the deepTools version from config
#   (DEEPTOOLS_VERSION) instead of hardcoding; guard `module purge` for non-HPC
#   runs; make per-assay merging best-effort so one failure doesn't abort the
#   rest; verify rep bigWigs exist before averaging; guard against missing TSV
#   columns; handle assays present in only one replicate.

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTS_DIR}/utils.sh"
# Guard so a workstation without environment-modules doesn't abort under set -e.
command -v module &>/dev/null && module purge

# DEEPTOOLS_VERSION is exported by the wrapper (from pipeline.config); the
# fallback matches the config default for standalone runs. bigwigAverage is
# available across the deepTools 3.5.x series, so this only needs to name a
# module that actually exists on your cluster. (Under --local it is moot:
# load_dependency falls back to whatever deepTools is on PATH.)
load_dependency "${DEEPTOOLS_VERSION:-deeptools/3.5.4}"

# SAMPLES_TSV exported by wrapper (absolute path)

declare -A ASSAY_BW_R1
declare -A ASSAY_BW_R2

header=$(head -n1 "$SAMPLES_TSV")
# `|| true`: a missing column makes grep exit non-zero, which under pipefail
# would abort the assignment via set -e before the explicit guard can report it.
assay_col=$(echo "$header" | tr '\t' '\n' | grep -n '^assay$'     | cut -d: -f1 || true)
rep_col=$(echo "$header"   | tr '\t' '\n' | grep -n '^replicate$' | cut -d: -f1 || true)
bw_col=$(echo "$header"    | tr '\t' '\n' | grep -n '^bw$'        | cut -d: -f1 || true)

if [[ -z "$assay_col" || -z "$rep_col" || -z "$bw_col" ]]; then
    log_error "00_merge_bigwigs: could not locate required columns (assay, replicate, bw) in header:"
    log_error "  Header: ${header}"
    exit 1
fi

while IFS=$'\t' read -r -a fields; do
    assay="${fields[$((assay_col - 1))]}"
    rep="${fields[$((rep_col - 1))]}"
    bw="${fields[$((bw_col - 1))]}"
    [[ "$bw" != /* ]] && bw="${INVOCATION_DIR}/${bw}"
    [[ "$rep" == "1" ]] && ASSAY_BW_R1["$assay"]="$bw"
    [[ "$rep" == "2" ]] && ASSAY_BW_R2["$assay"]="$bw"
done < <(tail -n +2 "$SAMPLES_TSV")

FAILED=()

# Iterate the union of assays seen in either replicate, so an assay present in
# only one replicate is reported as missing instead of being silently dropped.
all_assays=$(printf '%s\n' "${!ASSAY_BW_R1[@]}" "${!ASSAY_BW_R2[@]}" | sort -u)

for assay in $all_assays; do
    assay_lower=$(echo "$assay" | tr '[:upper:]' '[:lower:]')
    bw_r1="${ASSAY_BW_R1[$assay]:-}"
    bw_r2="${ASSAY_BW_R2[$assay]:-}"

    if [[ -z "$bw_r1" ]]; then
        log_error "Missing rep1 bigWig for assay ${assay}"
        FAILED+=("$assay"); continue
    fi
    if [[ -z "$bw_r2" ]]; then
        log_error "Missing rep2 bigWig for assay ${assay}"
        FAILED+=("$assay"); continue
    fi
    if [[ ! -f "$bw_r1" ]]; then
        log_error "rep1 bigWig not found on disk for assay ${assay}: ${bw_r1}"
        FAILED+=("$assay"); continue
    fi
    if [[ ! -f "$bw_r2" ]]; then
        log_error "rep2 bigWig not found on disk for assay ${assay}: ${bw_r2}"
        FAILED+=("$assay"); continue
    fi

    # Write merged bw alongside the per-rep bws in the assay input directory
    out_dir=$(dirname "$bw_r1")
    merged_bw="${out_dir}/${assay_lower}_merged.bw"

    if [[ -f "$merged_bw" ]]; then
        log_info "${assay}: merged bigWig already exists — skipping (${merged_bw})"
        log_info "  Delete and rerun --merge-bigwigs to regenerate."
        continue
    fi

    log_info "--- ${assay}: bigwigAverage ---"
    log_info "  rep1 : ${bw_r1}"
    log_info "  rep2 : ${bw_r2}"
    log_info "  out  : ${merged_bw}"

    # Best-effort: a failure must not abort the remaining assays. The `if`
    # context also keeps set -e from killing the loop on a non-zero exit.
    if bigwigAverage \
        -b "$bw_r1" "$bw_r2" \
        -o "$merged_bw" \
        -p "${LSF_CORES_DEFAULT:-4}"; then
        log_info "  Done: ${merged_bw}"
    else
        log_error "  bigwigAverage failed for assay ${assay}"
        # Drop any partial output so a rerun doesn't mistake it for complete.
        [[ -f "$merged_bw" ]] && rm -f "$merged_bw"
        FAILED+=("$assay"); continue
    fi
done

[[ ${#FAILED[@]} -gt 0 ]] && { log_error "00_merge_bigwigs failed for: ${FAILED[*]}"; exit 1; }
log_info "00_merge_bigwigs: complete"
