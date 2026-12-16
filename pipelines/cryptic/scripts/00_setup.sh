#!/usr/bin/env bash
# =============================================================================
# 00_setup.sh — download database inputs + preflight.
#   1. Descartes : download GSE149683_RAW.tar if absent (extraction is step 10)
#   2. ENTEx : accession list -> download replicated ATAC peaks -> lift to hg19
#   3. Preflight : assert every input path exists, every data.list is found,
#      every tool loads — BEFORE any real work.
# Wrapper-driven (env already exported). Standalone: `bash scripts/00_setup.sh`.
# =============================================================================
set -euo pipefail

# shared helpers + logging + config bootstrap
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/utils.sh"
bootstrap_config
: "${SCRIPTS:=${HERE}}"
: "${ENTEX_OUT:=${DATA}/databases/entex/hg19}"
: "${CRYPTIC_FIMO_BED:=${DATA}/cryptic_fimo.bed}"

log()  { log_info "$@"; }
FAIL=0; miss() { log_warn "MISSING $*"; FAIL=$((FAIL+1)); }

# --- Descartes tarball: download if absent -----------------------------------
if [[ -f "${DESCARTES_TARBALL}" ]]; then
  log "Descartes tarball present."
else
  log "Descartes tarball absent — downloading from GEO..."
  mkdir -p "$(dirname "${DESCARTES_TARBALL}")"
  curl -L --retry 3 --retry-delay 5 -o "${DESCARTES_TARBALL}" "${DESCARTES_TARBALL_URL}" \
    || die "download failed: ${DESCARTES_TARBALL_URL}"
  log "Downloaded -> ${DESCARTES_TARBALL}"
fi

# --- ENTEx download + liftOver -----------------------------------------------
if compgen -G "${ENTEX_OUT}/*.bed" >/dev/null; then
  log "ENTEx hg19 beds present — skipping download."
else
  log "ENTEx: building accession list (excludes blood/immune)..."
  bash "${SCRIPTS}/00_get_accessions.sh"
  mkdir -p "$(dirname "${ENTEX_OUT}")"
  mv -f accessions.txt "$(dirname "${ENTEX_OUT}")/accessions.txt"
  log "ENTEx: downloading replicated ATAC peaks + lifting hg38->hg19..."
  bash "${SCRIPTS}/00_entex_download_liftover.sh" \
      --accessions "$(dirname "${ENTEX_OUT}")/accessions.txt" \
      --chain "${CHAIN_HG38_TO_HG19}" --outdir "$(dirname "${ENTEX_OUT}")"
fi

# --- Preflight: inputs -------------------------------------------------------
log "Preflight: checking declared inputs..."
cf()  { [[ -f "$1" ]] || miss "file: $1  ($2)"; }
cd_() { [[ -d "$1" ]] || miss "dir : $1  ($2)"; }
cg()  { compgen -G "$1" >/dev/null || miss "glob: $1  ($2)"; }
cf "${HG19_FASTA}" fasta;          cf "${HG19_CHROM_SIZES}" chrom_sizes
cf "${HG19_BLACKLIST}" blacklist;  cf "${CHAIN_HG38_TO_HG19}" chain
cf "${CRYPTIC_BED}" "cryptic_bed n=89"
cf "${GAINED_165_BED}" gained_165; cf "${WT_CUTRUN_UNION}" wt_cutrun_union
cf "${TREATED_JSON_FULL}" treated_json;  cf "${UNTREATED_JSON_FULL}" untreated_json
cf "${WT_BCL11A_CUTRUN_BW}" cutrun_bw
cf "${BCL11A_MEME_MOTIF}" "bcl11a PWM (MEME)"
cd_ "${MARKS_DIR}" marks_dir;      cg "${MARKS_DIR}/${MARKS_PATTERN}" marks
cf "${CORCES_PEAKS_LIST}" "blood.peaks.list";  cg "${LUDWIG_CONSENSUS_GLOB}" ludwig

# --- Preflight: tools (module-first) -----------------------------------------
log "Preflight: checking tools..."
ct() { module load "$1" 2>/dev/null || true; command -v "$2" >/dev/null 2>&1 || miss "tool: $2 (module $1)"; }
ct "${MOD_BEDTOOLS}" bedtools;  ct "${DEEPTOOLS_MODULE}" computeMatrix
ct "${MOD_MEME}" fimo;          ct "${MOD_UCSC}" liftOver
ct "${MOD_HOMER}" annotatePeaks.pl
[[ -x "${PYTHON3}" ]] || miss "python3: ${PYTHON3}"

[[ "${FAIL}" -eq 0 ]] || die "${FAIL} preflight problem(s) above — fix and re-run."
log "Preflight OK."

# --- FIMO high-confidence subset (generate if absent) ------------------------
if [[ -f "${CRYPTIC_FIMO_BED}" ]]; then
  log "FIMO subset present: ${CRYPTIC_FIMO_BED}"
else
  log "Generating FIMO high-confidence subset (meme ${MOD_MEME})..."
  bash "${SCRIPTS}/00_gen_fimo_subset.sh"
fi
log "Setup complete."
