#!/usr/bin/env bash
# =============================================================================
# 10_prep_databases.sh — assemble the four hg19 cell-type-BED dirs the overlap
# hub consumes: descartes, entex, ludwig, corces. Everything ends hg19 so no
# cross-coordinate-space joins ever happen.
#   descartes : extract RDS -> pseudobulk CPM (hg38) -> liftOver hg38->hg19
#   entex     : produced+lifted by 00_setup; validate only
#   ludwig    : local, already hg19; stage into hub dir
#   corces    : merge replicates per cell type out of blood.peaks.list (hg19)
# Wrapper-driven. Standalone: `bash scripts/10_prep_databases.sh`.
# =============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/utils.sh"
bootstrap_config
: "${SCRIPTS:=${HERE}}"
: "${DESCARTES_OUT:=${DATA}/databases/descartes}"
: "${ENTEX_OUT:=${DATA}/databases/entex/hg19}"
: "${LUDWIG_OUT:=${DATA}/databases/ludwig}"
: "${CORCES_OUT:=${DATA}/databases/corces}"

log() { log_info "$@"; }
load_module "${MOD_BEDTOOLS}" bedtools
load_module "${MOD_UCSC}"     liftOver
load_dependency Rscript          # R/4.4.0 already on PATH; verify only, no module load

# --- Descartes: RDS -> CPM (hg38) -> liftOver -> hg19 hub dir -----------------
log "Descartes: extract cell-type RDS from tarball..."
"${RSCRIPT}" "${SCRIPTS}/01_descartes_extract.R" \
    --tarball "${DESCARTES_TARBALL}" \
    --outdir  "$(dirname "${DESCARTES_RDSDIR}")"
log "Descartes: pseudobulk CPM (hg38 beds)..."
"${RSCRIPT}" "${SCRIPTS}/01_descartes_pseudobulk.R" \
    --rdsdir "${DESCARTES_RDSDIR}" \
    --outdir "$(dirname "${DESCARTES_CPM_BEDS}")" \
    --min-cells 10 --cpm-cutoff 1 --min-count 5
log "Descartes: liftOver hg38 -> hg19..."
mkdir -p "${DESCARTES_OUT}" "${DESCARTES_OUT}/../descartes_unmapped"
for bed in "${DESCARTES_CPM_BEDS}"/*.bed; do
  [[ -e "$bed" ]] || die "no Descartes CPM beds in ${DESCARTES_CPM_BEDS}"
  base="$(basename "${bed}" .bed)"
  liftOver "${bed}" "${CHAIN_HG38_TO_HG19}" \
      "${DESCARTES_OUT}/${base}.bed" \
      "${DESCARTES_OUT}/../descartes_unmapped/${base}.unmapped.bed" \
      -minMatch=0.95 2>/dev/null || die "liftOver failed: ${base}"
done
log "Descartes: $(ls "${DESCARTES_OUT}"/*.bed 2>/dev/null | wc -l) hg19 beds"

# --- ENTEx: validate ---------------------------------------------------------
compgen -G "${ENTEX_OUT}/*.bed" >/dev/null || die "ENTEx hg19 beds missing — run 00 first"
log "ENTEx: $(ls "${ENTEX_OUT}"/*.bed | wc -l) hg19 beds"

# --- Ludwig: stage local hg19 beds -------------------------------------------
mkdir -p "${LUDWIG_OUT}"; n=0
for bed in ${LUDWIG_CONSENSUS_GLOB}; do
  [[ -e "$bed" ]] || die "no Ludwig beds match ${LUDWIG_CONSENSUS_GLOB}"
  ln -sf "$(readlink -f "${bed}")" "${LUDWIG_OUT}/$(basename "${bed}")"; n=$((n+1))
done
log "Ludwig: ${n} hg19 beds staged"

# --- Corces: merge replicates per cell type from blood.peaks.list -------------
log "Corces: merging replicates per cell type..."
mkdir -p "${CORCES_OUT}"
for cell in "${CORCES_CELL_TYPES[@]}"; do
  beds="$(grep "/${cell}\." "${CORCES_PEAKS_LIST}" || true)"
  [[ -z "${beds}" ]] && { log "  [warn] no files for ${cell}"; continue; }
  cat ${beds} | sort -k1,1 -k2,2n | bedtools merge -i stdin > "${CORCES_OUT}/${cell}.bed"
done
log "Corces: $(ls "${CORCES_OUT}"/*.bed 2>/dev/null | wc -l) cell-type beds"

# --- validate all four dirs non-empty ----------------------------------------
for d in "${DESCARTES_OUT}" "${ENTEX_OUT}" "${LUDWIG_OUT}" "${CORCES_OUT}"; do
  compgen -G "${d}/*.bed" >/dev/null || die "database dir empty: ${d}"
done
log "All four database directories ready (hg19)."
