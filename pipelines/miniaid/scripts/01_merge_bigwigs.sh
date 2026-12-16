#!/usr/bin/env bash
# =============================================================================
# 01_merge_bigwigs.sh
# Merge replicate bigWigs (bigwigAverage) for each assay × condition.
# Produces one merged .bw per group; writes path env file for downstream steps.
#
# Assays: ATAC (untreated, treated), GATA1 (untreated, treated), NFY (untreated, treated)
# RNA-seq has no bigWigs — skipped here.
# WT and KO reference rows are NOT merged here (handled by their own pipelines).
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"
module purge &>/dev/null || true

# ── Args (passed by wrapper) ──────────────────────────────────────────────────
DATA_DIR="${1:?DATA_DIR required}"
SAMPLES_TSV="${2:?SAMPLES_TSV required}"
OUTDIR="${3:?OUTDIR required}"
CORES="${LSF_CORES_DEFAULT:-4}"

mkdir -p "${OUTDIR}"
log_info "01_merge_bigwigs: output → ${OUTDIR}"

load_deeptools || exit 1

# ── Helper: merge two replicate bigWigs for a given sample group ──────────────
merge_bw() {
    local label="$1" bw1="$2" bw2="$3" outfile="$4"

    if [[ -f "${outfile}" ]]; then
        log_info "  [skip] ${label} merged bw exists: ${outfile}"
        return 0
    fi

    require_file "${bw1}" "${label} rep1 bigWig"
    require_file "${bw2}" "${label} rep2 bigWig"

    log_info "  merging ${label}:"
    log_info "    rep1: ${bw1}"
    log_info "    rep2: ${bw2}"
    log_info "    out : ${outfile}"

    bigwigAverage \
        -b "${bw1}" "${bw2}" \
        -o "${outfile}" \
        -p "${CORES}"

    log_info "  done: ${outfile}"
}

# ── Parse samples.tsv — collect bw paths per assay/condition group ────────────
# Groups: ATAC_untreated, ATAC_treated, GATA1_untreated, GATA1_treated, NFY_untreated, NFY_treated
declare -A BW_R1 BW_R2   # BW_R1[ASSAY_COND] BW_R2[ASSAY_COND]

while IFS=$'\t' read -r sample_id clone condition replicate assay bam bw peaks; do
    [[ "${sample_id}" =~ ^# ]] && continue
    [[ "${clone}" == "WT" || "${clone}" == "KO51" || "${clone}" == "KO56" ]] && continue
    [[ "${assay}" == "RNA" ]] && continue
    [[ "${bw}" == "NA" || -z "${bw}" ]] && continue

    local_bw="${DATA_DIR}/${bw}"
    key="${assay}_${condition}"

    if [[ "${replicate}" == "1" ]]; then
        BW_R1["${key}"]="${local_bw}"
    elif [[ "${replicate}" == "2" ]]; then
        BW_R2["${key}"]="${local_bw}"
    fi
done < "${SAMPLES_TSV}"

# ── Merge each group ──────────────────────────────────────────────────────────
ENV_FILE="${OUTDIR}/merged_bw_paths.env"
> "${ENV_FILE}"   # clear/create

for key in ATAC_untreated ATAC_treated GATA1_untreated GATA1_treated NFY_untreated NFY_treated; do
    assay="${key%%_*}"
    cond="${key#*_}"
    outfile="${OUTDIR}/miniaid_${cond}_${assay,,}_merged.bw"

    bw1="${BW_R1[${key}]:-}"
    bw2="${BW_R2[${key}]:-}"

    if [[ -z "${bw1}" || -z "${bw2}" ]]; then
        log_warn "Missing bigWig(s) for ${key} — skipping merge"
        continue
    fi

    merge_bw "${key}" "${bw1}" "${bw2}" "${outfile}"

    # Write to env file for downstream steps
    varname="MERGED_$(echo "${key}" | tr '[:lower:]' '[:upper:]')_BW"
    echo "export ${varname}=\"${outfile}\"" >> "${ENV_FILE}"
done

log_info "Merged bigWig paths written to: ${ENV_FILE}"
log_info "01_merge_bigwigs: done"
