#!/usr/bin/env bash
# =============================================================================
# subclass_signal_lib.sh — shared implementation for steps 11, 12 and 13.
# Source this; do NOT execute directly.
#
# ── WHY THIS EXISTS (2026-07-17) ────────────────────────────────────────────
# Steps 11, 12 and 13 were three copies of the same computeMatrix/plotHeatmap/
# plotProfile logic, and they had drifted:
#
#   * Class coverage was arbitrary. Step 10 assigned 7 classes; step 11 plotted
#     5 (no bcl11a_nfya, no nfya_only), step 12 plotted 5 (no gata1_nfya), step
#     13 plotted 6 (no nfya_only — in the NF-YA step). nfya_only was assigned in
#     step 10 and plotted by NONE of them. atac_only was used nowhere at all.
#   * Names disagreed with everything else: "wt_triple" here, "triple" in 17/19,
#     "bcl11a_gata1_nfya" in 18. Four spellings of one class pipeline-wide.
#   * All three sourced merged_bw_paths.env and referenced ${MERGED_*_BW}
#     unguarded under `set -u`. Step 01 logs a warning and CONTINUES when a
#     bigWig is missing, so the variable is simply absent from the env file and
#     these steps died with a bare "unbound variable" and no context.
#   * 12 and 13 hardcoded ${WT_DATA_DIR}/GATA1/gata1_merged.bw while the wrapper
#     exported the resolved WT_GATA1_MERGED_BW — so config edits silently did
#     nothing. Step 09's header documents that exact fix; 12/13 kept the habit.
#   * plotProfile always got three --colors even when only two samples existed.
#
# One implementation. Class lists come from utils.py's hierarchies, so they
# cannot disagree with step 10's assignment.
#
# Emits BOTH schemes: primary (4-class, NF-YA-exclusive) in the step dir, and
# the 8-class view in nfya/ with _nfya-suffixed names.
# =============================================================================

# ── resolve_scheme_dir <scheme> <outvar> ─────────────────────────────────────
# Ask utils.py rather than reimplementing the resolution in bash.
#
# NOTE the contextlib.redirect_stdout: resolve_subclass_dir() prints its own
# progress ("collapsed subclasses: cache current (...)") to STDOUT, which is
# correct when Python calls it and fatal when bash captures it with $() — the
# captured "path" becomes a log line plus a path, which is not a file, and the
# caller then reports a missing BED for a directory that is fine.
#
# This is the same fault that silently disabled every FIMO scan in step 15
# (normalize_bed logged and echoed on one stream) and it is why logging.sh now
# writes to stderr. A function that returns a value on stdout must put nothing
# else there. The redirect enforces that at the boundary while keeping the
# diagnostics visible on stderr.
resolve_scheme_dir() {
    local _rs_scheme="$1"
    local -n _rs_out="$2"
    _rs_out="$("${PYTHON_BIN:-python3}" -c "
import sys, contextlib
sys.path.insert(0, '${_SUBCLASS_LIB_DIR}')
from utils import resolve_subclass_dir
with contextlib.redirect_stdout(sys.stderr):
    _d = resolve_subclass_dir('${_rs_scheme}', src_dir='${WT_SUBCLASS_FULL_DIR:-}')
print(_d)
")" || return 1
    [[ -n "${_rs_out}" && -d "${_rs_out}" ]] || {
        log_error "resolve_scheme_dir(${_rs_scheme}) returned something that is not a directory:"
        log_error "  [${_rs_out}]"
        return 1
    }
}

# ── scheme_classes <scheme> ──────────────────────────────────────────────────
# Class list straight from utils.py, so it cannot drift from step 10's.
scheme_classes() {
    "${PYTHON_BIN:-python3}" -c "
import sys, contextlib
sys.path.insert(0, '${_SUBCLASS_LIB_DIR}')
from utils import hierarchy_for
with contextlib.redirect_stdout(sys.stderr):
    _h = hierarchy_for('$1')
print(' '.join(_h))
"
}

# ── require_merged_bw <varname> ──────────────────────────────────────────────
# Turns step 01's soft-skip into a diagnosable failure. `set -u` would
# otherwise abort with "MERGED_NFY_TREATED_BW: unbound variable" and no clue
# that step 01 warned and moved on.
require_merged_bw() {
    local var="$1"
    if [[ -z "${!var:-}" ]]; then
        log_error "${var} is not defined in the step 01 env file."
        log_error "  Step 01 logs a warning and CONTINUES when a replicate bigWig is"
        log_error "  missing, so the merge never happened and the variable was never"
        log_error "  written. Check step 01's log for 'Missing bigWig(s)'."
        exit 1
    fi
    require_file "${!var}" "${var}"
}

# ── subclass_signal_run ──────────────────────────────────────────────────────
# Globals expected:
#   SIG_ASSAY_LC   atac | gata1 | nfy      (output filename stem)
#   SIG_TITLE      display name            (e.g. "NF-YA ChIP")
#   SIG_BW[]       bigWig paths
#   SIG_LBL[]      sample labels, parallel to SIG_BW
#   SIG_COLORS[]   plotProfile colours, parallel to SIG_BW
#   SIG_CMAP       plotHeatmap colormap
#   OUTDIR
subclass_signal_run() {
    local upstream="${MATRIX_UPSTREAM:-3000}"
    local downstream="${MATRIX_DOWNSTREAM:-3000}"
    local binsize="${MATRIX_BINSIZE:-50}"
    local cores="${LSF_CORES_HEAVY:-8}"

    if [[ ${#SIG_BW[@]} -ne ${#SIG_LBL[@]} || ${#SIG_BW[@]} -ne ${#SIG_COLORS[@]} ]]; then
        log_error "SIG_BW/SIG_LBL/SIG_COLORS length mismatch: ${#SIG_BW[@]}/${#SIG_LBL[@]}/${#SIG_COLORS[@]}"
        exit 1
    fi

    local scheme dir classes outdir_s suffix
    for scheme in bcl11a_gata1 full; do
        if [[ "${scheme}" == "bcl11a_gata1" ]]; then
            outdir_s="${OUTDIR}"; suffix=""
            log_info "── PRIMARY scheme: 4-class NF-YA-exclusive ──"
        else
            outdir_s="${OUTDIR}/nfya"; suffix="_nfya"
            log_info "── SUPPLEMENT scheme: 8-class NF-YA-inclusive → nfya/ ──"
        fi
        mkdir -p "${outdir_s}"

        dir=""
        if ! resolve_scheme_dir "${scheme}" dir; then
            log_error "Could not resolve subclass dir for scheme=${scheme}"
            exit 1
        fi
        log_info "  subclass BEDs: ${dir}"
        classes="$(scheme_classes "${scheme}")"

        local cls class_bed out_mat out_tab n_peaks
        for cls in ${classes}; do
            class_bed="${dir}/${cls}.bed"
            if [[ ! -s "${class_bed}" ]]; then
                log_error "  subclass BED missing or empty: ${class_bed}"
                log_error "  Every class in scheme=${scheme} must be present; a partial"
                log_error "  set silently relabels peaks into the classes that remain."
                exit 1
            fi
            n_peaks=$(wc -l < "${class_bed}")

            out_mat="${outdir_s}/${cls}_${SIG_ASSAY_LC}_matrix${suffix}.gz"
            out_tab="${outdir_s}/${cls}_${SIG_ASSAY_LC}_matrix${suffix}_values.tab"

            if output_is_complete "${out_tab}" 2; then
                log_info "  [skip] ${cls}: matrix present"
            else
                log_info "  computeMatrix ${SIG_TITLE}: ${cls} (${n_peaks} peaks)"
                local mat_tmp="${out_mat}.tmp.$$" tab_tmp="${out_tab}.tmp.$$"
                computeMatrix reference-point \
                    --referencePoint center \
                    --scoreFileName "${SIG_BW[@]}" \
                    --regionsFileName "${class_bed}" \
                    --beforeRegionStartLength "${upstream}" \
                    --afterRegionStartLength "${downstream}" \
                    --binSize "${binsize}" \
                    --numberOfProcessors "${cores}" \
                    --missingDataAsZero \
                    --outFileName "${mat_tmp}" \
                    --outFileNameMatrix "${tab_tmp}"
                if [[ ! -s "${tab_tmp}" ]]; then
                    log_error "  ${cls}: computeMatrix produced no values table"
                    rm -f "${mat_tmp}" "${tab_tmp}"
                    exit 1
                fi
                mv -f "${tab_tmp}" "${out_tab}"
                mv -f "${mat_tmp}" "${out_mat}"
            fi

            local out_hm="${outdir_s}/${cls}_${SIG_ASSAY_LC}_heatmap${suffix}.pdf"
            if [[ ! -s "${out_hm}" ]]; then
                plotHeatmap \
                    --matrixFile "${out_mat}" \
                    --outFileName "${out_hm}" \
                    --samplesLabel "${SIG_LBL[@]}" \
                    --colorMap "${SIG_CMAP}" \
                    --whatToShow "heatmap and colorbar" \
                    --plotTitle "${SIG_TITLE}: ${cls}" \
                    --sortUsing mean \
                    --heatmapHeight 10
            fi

            local out_mp="${outdir_s}/${cls}_${SIG_ASSAY_LC}_metaplot${suffix}.pdf"
            if [[ ! -s "${out_mp}" ]]; then
                # --colors is built from SIG_COLORS, which is parallel to
                # SIG_BW. The old scripts passed three colours unconditionally
                # even when the WT bigWig was absent and only two samples were
                # plotted.
                plotProfile \
                    --matrixFile "${out_mat}" \
                    --outFileName "${out_mp}" \
                    --samplesLabel "${SIG_LBL[@]}" \
                    --colors "${SIG_COLORS[@]}" \
                    --plotTitle "${SIG_TITLE} signal: ${cls}" \
                    --plotType lines
            fi
            log_info "  ${cls}: matrix + heatmap + metaplot"
        done
    done
}
