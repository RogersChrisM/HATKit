#!/usr/bin/env bash
# =============================================================================
# 14_collect_tracks.sh — gather every plot-ready bigWig + bed into ONE dir
# (${RUN_DIR}/tracks) for manual genome-browser use. Genome tracks / IGV
# sessions themselves are OUT OF SCOPE — this just puts the inputs in one place.
#
# Collected: merged signal bigWigs (WT/untreated/treated ATAC, WT BCL11A C&R),
# the ISM bigWigs from step 10, and the key region beds (cryptic 89, gained 165,
# WT C&R union, FIMO subset). Symlinks, so nothing is copied twice.
# =============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/utils.sh"
bootstrap_config
: "${TRACKS:=${RUN_DIR}/tracks}"
: "${CRYPTIC_FIMO_BED:=${DATA}/cryptic_fimo.bed}"
mkdir -p "${TRACKS}"

link() {
  if [[ -e "$1" ]]; then
    ln -sf "$(readlink -f "$1")" "${TRACKS}/$(basename "$1")"
    log_info "track: $(basename "$1")"
  else
    log_warn "skip (absent): $1"
  fi
}

# merged signal bigWigs
for bw in "${WT_ATAC_BW}" "${UNTREATED_ATAC_BW}" "${TREATED_ATAC_BW}" "${WT_BCL11A_CUTRUN_BW}"; do
  link "${bw}"
done

# ISM bigWigs from step 10 (if run)
if compgen -G "${DATA}/ism/bw/*.bw" >/dev/null 2>&1; then
  for bw in "${DATA}"/ism/bw/*.bw; do link "${bw}"; done
fi

# region beds
for bed in "${CRYPTIC_BED}" "${GAINED_165_BED}" "${WT_CUTRUN_UNION}" "${CRYPTIC_FIMO_BED}"; do
  link "${bed}"
done

log_info "browser tracks collected -> ${TRACKS}  ($(ls -1 "${TRACKS}" | wc -l) files)"
