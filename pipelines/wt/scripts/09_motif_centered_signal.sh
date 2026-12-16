#!/usr/bin/env bash
# 09_motif_centered_signal.sh — deepTools signal matrices centered on FIMO motif hits
#
# For each (subclass x motif) combination, computes a signal matrix centered
# on the FIMO hit midpoints using the corresponding TF's merged bigWig.
# Produces metaplots and heatmaps showing TF signal around its own motif.
#
# FIMO hit coordinates are in peak-local space (sequence offsets); this script
# converts them back to genomic coordinates before running computeMatrix.
#
# Inputs (from env): RUN_DIR, WRAPPER_DIR
#   Merged bigWigs: <assay_dir>/<assay_lower>_merged.bw (from step 00)
#   FIMO TSVs: ${RUN_DIR}/07_fimo_hits/<subclass>_<MOTIF>_fimo/fimo.txt
#   Subclass BEDs: ${RUN_DIR}/04_subclasses/<subclass>.bed
#
# Outputs -> ${RUN_DIR}/09_motif_centered/
#   <subclass>_<motif>_motif_sites.bed     genomic coords of FIMO hits
#   <subclass>_<motif>_matrix.gz
#   <subclass>_<motif>_metaplot.png/.svg
#
# Depends on: 07_motif_scanning
#
# Revised 2026-06-25: guard `module purge`; source deepTools version from config;
#   make the python3 module load non-fatal; resolve fimo.tsv/fimo.txt; parse FIMO
#   columns by header (works for modern + legacy layouts) and handle bedtools
#   getfasta -name doubling; guard the assay-key lookup (NFY) under set -u; make
#   the coord conversion + deepTools steps best-effort.

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTS_DIR}/utils.sh"
# Guard so a workstation without environment-modules doesn't abort under set -e.
command -v module &>/dev/null && module purge

load_dependency "${DEEPTOOLS_VERSION:-deeptools/3.5.4}"
# The inline converter below uses only the Python standard library; tolerate the
# absence of a 'python3' module (rely on PATH) rather than aborting.
load_dependency "${PYTHON_VERSION:-python/3.9.9}" || true

OUT_DIR="${RUN_DIR}/09_motif_centered"
FIMO_DIR="${RUN_DIR}/07_fimo_hits"
SUBCLASS_DIR="${RUN_DIR}/04_subclasses"
mkdir -p "$OUT_DIR"

# SAMPLES_TSV exported by wrapper (absolute path)

# Build assay -> merged bigWig path
declare -A ASSAY_MERGED_BW

header=$(head -n1 "$SAMPLES_TSV")
# `|| true` so a missing column reports cleanly instead of aborting via set -e.
assay_col=$(echo "$header" | tr '\t' '\n' | grep -n '^assay$' | cut -d: -f1 || true)
bw_col=$(echo "$header"    | tr '\t' '\n' | grep -n '^bw$'    | cut -d: -f1 || true)

if [[ -z "$assay_col" || -z "$bw_col" ]]; then
    log_error "09_motif_centered_signal: could not locate 'assay'/'bw' columns in samples.tsv"
    log_error "  Header: ${header}"
    exit 1
fi

while IFS=$'\t' read -r -a fields; do
    assay="${fields[$((assay_col - 1))]}"
    bw="${fields[$((bw_col - 1))]}"
    [[ "$bw" != /* ]] && bw="${INVOCATION_DIR}/${bw}"
    assay_lower=$(echo "$assay" | tr '[:upper:]' '[:lower:]')
    bw_dir=$(dirname "$bw")
    ASSAY_MERGED_BW["$assay"]="${bw_dir}/${assay_lower}_merged.bw"
done < <(tail -n +2 "$SAMPLES_TSV")

# Motif -> assay mapping (which TF's bigWig to use for each motif's centered plot)
declare -A MOTIF_ASSAY
MOTIF_ASSAY[BCL11A]="BCL11A"
MOTIF_ASSAY[GATA1]="GATA1"
MOTIF_ASSAY[NFYA]="NFY"

SUBCLASSES=(bcl11a_only gata1_only nfya_only bcl11a_gata1 bcl11a_nfya gata1_nfya bcl11a_gata1_nfya)
MOTIFS=(BCL11A GATA1 NFYA)
WINDOW=1000   # bp upstream/downstream of motif center

FAILED=()

# ---------------------------------------------------------------------------
# Python helper: convert FIMO peak-local coords -> genomic BED
# Called inline via python3 -c
# ---------------------------------------------------------------------------
fimo_to_genomic_bed() {
    local fimo_txt="$1"
    local subclass_bed="$2"
    local out_bed="$3"

    python3 - "$fimo_txt" "$subclass_bed" "$out_bed" << 'PYEOF'
import sys
from pathlib import Path

fimo_path = Path(sys.argv[1])
out_bed   = Path(sys.argv[3])

def norm(cell):
    return cell.lstrip('#').strip().lower().replace(' ', '_')

# FIMO start/stop are 1-based offsets within each input sequence. Sequence names
# are genomic loci from bedtools getfasta. Locate columns from the header so this
# works for both modern fimo.tsv and legacy fimo.txt layouts.
hits = []
if fimo_path.exists():
    col = None
    with open(fimo_path) as f:
        for line in f:
            if not line.strip():
                continue
            cells = line.rstrip('\n').split('\t')
            if col is None:
                m = {norm(c): i for i, c in enumerate(cells)}
                if 'sequence_name' in m and 'start' in m and 'stop' in m:
                    col = m
                    continue
                sys.stderr.write("Unrecognized FIMO header: %s\n" % cells)
                break
            if line.startswith('#'):   # trailing provenance block in fimo.tsv
                continue
            need = max(col['sequence_name'], col['start'], col['stop'],
                       col.get('strand', 0))
            if len(cells) <= need:
                continue
            seq_name = cells[col['sequence_name']]
            try:
                local_start = int(cells[col['start']]) - 1   # 1-based -> 0-based
                local_end   = int(cells[col['stop']])
            except ValueError:
                continue
            strand = cells[col['strand']] if 'strand' in col else '.'
            # bedtools getfasta -name may emit name::chr:start-end -> take locus
            locus = seq_name.split('::')[-1]
            try:
                chrom, coords = locus.rsplit(':', 1)
                peak_start, peak_end = (int(x) for x in coords.split('-'))
            except (ValueError, AttributeError):
                continue
            g_start = peak_start + local_start
            g_end   = peak_start + local_end
            center  = (g_start + g_end) // 2
            hits.append((chrom, center - 1, center + 1, locus, ".", strand))

with open(out_bed, 'w') as f:
    for hit in hits:
        f.write('\t'.join(str(x) for x in hit) + '\n')

print("Converted %d FIMO hits to genomic coords -> %s" % (len(hits), out_bed))
PYEOF
}

for subclass in "${SUBCLASSES[@]}"; do
    for motif in "${MOTIFS[@]}"; do
        subclass_bed="${SUBCLASS_DIR}/${subclass}.bed"
        assay="${MOTIF_ASSAY[$motif]}"
        merged_bw="${ASSAY_MERGED_BW[$assay]:-}"

        # Resolve FIMO output (MEME >=5 writes fimo.tsv; older writes fimo.txt).
        if [[ -f "${FIMO_DIR}/${subclass}_${motif}_fimo/fimo.tsv" ]]; then
            fimo_file="${FIMO_DIR}/${subclass}_${motif}_fimo/fimo.tsv"
        elif [[ -f "${FIMO_DIR}/${subclass}_${motif}_fimo/fimo.txt" ]]; then
            fimo_file="${FIMO_DIR}/${subclass}_${motif}_fimo/fimo.txt"
        else
            fimo_file=""
        fi

        if [[ -z "$fimo_file" ]]; then
            log_warn "No FIMO output for ${subclass} x ${motif} — skipping"
            continue
        fi
        if [[ -z "$merged_bw" ]]; then
            log_error "No merged bigWig mapping for assay '${assay}' (motif ${motif}); expected an assay named '${assay}' in samples.tsv"
            FAILED+=("${subclass}_${motif}"); continue
        fi
        if [[ ! -f "$merged_bw" ]]; then
            log_error "Merged bigWig not found for ${assay}: ${merged_bw}"
            FAILED+=("${subclass}_${motif}"); continue
        fi

        genomic_bed="${OUT_DIR}/${subclass}_${motif}_motif_sites.bed"
        matrix_gz="${OUT_DIR}/${subclass}_${motif}_matrix.gz"

        log_info "--- ${subclass} x ${motif}: converting FIMO coords ---"
        if ! fimo_to_genomic_bed "$fimo_file" "$subclass_bed" "$genomic_bed"; then
            log_error "FIMO coord conversion failed for ${subclass} x ${motif}"
            FAILED+=("${subclass}_${motif}"); continue
        fi

        n_sites=$(wc -l < "$genomic_bed")
        if [[ "$n_sites" -eq 0 ]]; then
            log_warn "No genomic sites for ${subclass} x ${motif} — skipping matrix"
            continue
        fi
        log_info "  Sites: ${n_sites}"

        log_info "  computeMatrix (reference-point, +/- ${WINDOW}bp)"
        computeMatrix reference-point \
            --referencePoint center \
            --scoreFileName  "$merged_bw" \
            --regionsFileName "$genomic_bed" \
            --beforeRegionStartLength "$WINDOW" \
            --afterRegionStartLength  "$WINDOW" \
            --binSize 10 \
            --samplesLabel  "$motif" \
            --skipZeros \
            -p "${LSF_CORES_DEFAULT:-4}" \
            -o "$matrix_gz" \
            || { log_error "computeMatrix failed for ${subclass} x ${motif}"; rm -f "$matrix_gz"; FAILED+=("${subclass}_${motif}"); continue; }

        log_info "  plotProfile"
        plotProfile \
            --matrixFile  "$matrix_gz" \
            -o "${OUT_DIR}/${subclass}_${motif}_metaplot.png" \
            --plotTitle   "${assay} signal at ${motif} motifs (${subclass})" \
            --regionsLabel "motif sites" \
            --refPointLabel "motif center" \
            --perGroup \
            || { log_error "plotProfile (png) failed for ${subclass} x ${motif}"; FAILED+=("${subclass}_${motif}"); continue; }

        plotProfile \
            --matrixFile  "$matrix_gz" \
            -o "${OUT_DIR}/${subclass}_${motif}_metaplot.svg" \
            --regionsLabel "motif sites" \
            --refPointLabel "motif center" \
            --perGroup \
            || { log_error "plotProfile (svg) failed for ${subclass} x ${motif}"; FAILED+=("${subclass}_${motif}"); continue; }

        log_info "  Done: ${subclass} x ${motif}"
    done
done

[[ ${#FAILED[@]} -gt 0 ]] && { log_error "09_motif_centered_signal failed for: ${FAILED[*]}"; exit 1; }
log_info "09_motif_centered_signal: complete. Outputs in: ${OUT_DIR}"
