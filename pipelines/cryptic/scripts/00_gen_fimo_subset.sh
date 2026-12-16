#!/usr/bin/env bash
# =============================================================================
# 00_gen_fimo_subset.sh — generate the FIMO high-confidence subset of the
# cryptic set (CRYPTIC_FIMO_BED). Cryptic peaks whose BCL11A PWM match passes
# FIMO p < 1e-4. This is the "n also pass FIMO" annotation; nothing downstream
# consumes it, so it is generated once at setup.
#
# Inputs (env):  CRYPTIC_BED · BCL11A_MEME_MOTIF · HG19_FASTA · CRYPTIC_FIMO_BED (out)
# Tools:         bedtools (getfasta) · fimo (meme/4.11.2)
# =============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/utils.sh"
bootstrap_config
: "${CRYPTIC_FIMO_BED:=${DATA}/cryptic_fimo.bed}"

require_file "${CRYPTIC_BED}"       "CRYPTIC_BED"
require_file "${BCL11A_MEME_MOTIF}" "BCL11A_MEME_MOTIF (MEME-format PWM)"
require_file "${HG19_FASTA}"        "HG19_FASTA"

load_module "${MOD_BEDTOOLS}" bedtools
load_module "${MOD_MEME}"     fimo

THRESH="${FIMO_THRESH:-1e-4}"
work="$(mktemp -d)"; trap 'rm -rf "${work}"' EXIT
mkdir -p "$(dirname "${CRYPTIC_FIMO_BED}")"

log_info "FIMO subset: extracting sequences for $(wc -l < "${CRYPTIC_BED}") cryptic peaks"
bedtools getfasta -fi "${HG19_FASTA}" -bed "${CRYPTIC_BED}" -fo "${work}/cryptic.fa"

log_info "FIMO subset: scanning BCL11A PWM (thresh ${THRESH}, meme ${MOD_MEME})"
fimo --oc "${work}/fimo" --thresh "${THRESH}" "${BCL11A_MEME_MOTIF}" "${work}/cryptic.fa"

# meme 4.11.2 writes fimo.txt: col2 = sequence name = "chrN:start-end" (getfasta).
# All rows already pass --thresh; take unique sequence names -> BED.
fimo_txt="${work}/fimo/fimo.txt"
require_file "${fimo_txt}" "fimo.txt (fimo run produced no output)"
awk -F'\t' '$0 !~ /^#/ && $2 != "sequence name" && $2 != "" {print $2}' "${fimo_txt}" \
  | sed 's/(.*)//' \
  | awk -F'[:-]' 'NF>=3 {print $1"\t"$2"\t"$3}' \
  | sort -k1,1 -k2,2n -u > "${CRYPTIC_FIMO_BED}"

n=$(wc -l < "${CRYPTIC_FIMO_BED}")
log_info "FIMO subset: ${n} / $(wc -l < "${CRYPTIC_BED}") cryptic peaks pass FIMO p<${THRESH}"
log_info "FIMO subset: wrote ${CRYPTIC_FIMO_BED}"
