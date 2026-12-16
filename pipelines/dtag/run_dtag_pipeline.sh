#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — samples.tsv from config; figure steps run from the private plots repo or are SKIPPED
# =============================================================================
# run_dtag_pipeline.sh — GATA1-dTAG Chapter 6 Analysis Pipeline
# =============================================================================
# Run from the dTAG data directory (the one containing ATAC/, BCL11A/, etc.)
# The pipeline/ directory should be a subdirectory of wherever you invoke from.
#
# Usage (run from dTAG data dir):
#   ./pipeline/run_dtag_pipeline.sh [OPTIONS]
#
# Options:
#   --step <name>        Run a single named step only
#   --rerun-dir <path>   Re-enter an existing dtag_analysis_* directory.
#                        Use "latest" to pick the most recent one.
#   --local              Run commands directly (bypass LSF)
#   --dry-run            Print commands without executing
#   --regenerate-merged  Force re-run of merge_bigwigs even if done
#   --skip-preflight     Skip the pre-run input/tool validation gate
#   --generate-tracks    In step 22, also render pyGenomeTracks PNGs (default:
#                        emit a candidate-region BED3 only, for browser review)
#   --verbose, -v        Extra logging
#   --help, -h           Show this help
#
# Before the steps run (full runs only, not --step/--dry-run) a preflight gate
# (00_preflight.sh) validates every config path, samples.tsv entry, and required
# tool, failing fast with one consolidated list. After the steps, a provenance
# manifest (provenance.json/.txt) is written recording git commit, tool versions,
# input fingerprints, and per-step output counts.
#
# Steps:
#   merge_bigwigs      01 — Average replicate bigWigs
#   atac_pca           02 — ATAC PCA, clone + WT baseline (Fig 1C)
#   rna_pca            03 — RNA-seq PCA per clone (Fig 1D)
#   signal_at_peaks    04 — multiBigwigSummary at all consensus peaks
#   replicate_qc       05 — Replicate correlation heatmaps (Supp S1)
#   rna_figures        06 — RNA volcano + DEG summary (Fig 2)
#   atac_annotation    07 — HOMER annotatePeaks on ATAC DA peaks
#   atac_metaplots     08 — deepTools ATAC signal at WT subclasses (Fig 3B)
#   atac_figures       09 — ATAC volcano + proxdist + heatmap (Fig 3)
#   bcl11a_annotation  10 — HOMER + subclass LFC for BCL11A (Fig 4)
#   bcl11a_metaplots   11 — deepTools BCL11A at WT GATA1 subclasses (Fig 4B)
#   bcl11a_figures     12 — BCL11A LFC violin + metaplot (Fig 4)
#   nfya_annotation    13 — HOMER on NF-YA DA peaks
#   nfya_figures       14 — NF-YA LFC violin + scatter (Fig 5)
#   motif_enrichment   15 — HOMER findMotifsGenome on gained/lost ATAC (Fig 6)
#   fig_motif          16 — Motif enrichment summary plots (Fig 6)
#   fig_qc             17 — QC summary figure (Supp S1)
#   bcl11a_motif       18 — HOMER on gained/lost BCL11A sites (redistribution)
#   fimo_scan          19 — FIMO motif content at redistribution sites [optional]
#   cross_assay        20 — Chromatin<->expression integration (Fig 7)
#   stats_tests        21 — Per-subclass Mann-Whitney/Wilcoxon (BH) for Fig 4/5
#   browser_tracks     22 — Candidate-region BED3 for browser review (default);
#                           --generate-tracks also renders pyGenomeTracks PNGs
#   source_data        23 — Consolidate per-figure source-data tables (runs last)
# =============================================================================
set -euo pipefail



# ── Locate scripts dir relative to this script, regardless of invocation pwd ──
PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTS="${PIPELINE_DIR}/scripts"

source "${SCRIPTS}/utils.sh"
source "${PIPELINE_DIR}/config/pipeline.config"

# Export config vars that step scripts may read but which are NOT passed as
# explicit --flags. Step scripts source utils.sh but not pipeline.config, so
# non-exported vars would not reach the child processes (consistent with KO).
export GENOME_FA MOTIF_BCL11A MOTIF_GATA1 MOTIF_NFYA FIMO_THRESH \
       PROMOTER_TSS_UP PROMOTER_TSS_DOWN BLACKLIST \
       BEDTOOLS_MODULE DEEPTOOLS_MODULE PYTHON_MODULE

# Default the merged-bigWig path vars. They are populated by load_merged_paths
# (from step 01's env file) when steps 08/11 actually run; defaulting them here
# means `set -u` never aborts when those steps are filtered out (e.g. --step or
# dry-run) and their argument lists are still expanded on the way past.
: "${MERGED_6F8_DMSO_ATAC_BW:=}"   ; : "${MERGED_6F8_DTAG_ATAC_BW:=}"
: "${MERGED_7C4_DMSO_ATAC_BW:=}"   ; : "${MERGED_7C4_DTAG_ATAC_BW:=}"
: "${MERGED_6F8_DMSO_BCL11A_BW:=}" ; : "${MERGED_6F8_DTAG_BCL11A_BW:=}"
: "${MERGED_7C4_DMSO_BCL11A_BW:=}" ; : "${MERGED_7C4_DTAG_BCL11A_BW:=}"

# Default the extended-step (18-23) config vars so a pre-existing config that
# predates them does not trip `set -u`. Real values come from pipeline.config.
: "${BROWSER_LOCI_BED:=}"
: "${BROWSER_N_CANDIDATES:=10}"
: "${BROWSER_WINDOW:=25000}"
: "${STATS_REFERENCE_SUBCLASS:=atac_only}"
: "${STATS_MIN_N:=5}"

# Run directory is always created in the CURRENT WORKING DIRECTORY, not pipeline/
INVOCATION_DIR="$(pwd)"

# ── Defaults ──────────────────────────────────────────────────────────────────
RUN_STEP=""
RERUN_DIR=""
LOCAL=false
DRY_RUN=false
VERBOSE=false
REGEN_MERGED=false
SKIP_PREFLIGHT=false
GENERATE_TRACKS=false

# ── Argument parsing ───────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
    case "$1" in
        --step)              RUN_STEP="$2";   shift 2 ;;
        --rerun-dir)         RERUN_DIR="$2";  shift 2 ;;
        --local)             LOCAL=true;      shift ;;
        --dry-run)           DRY_RUN=true;    shift ;;
        --verbose|-v)        VERBOSE=true;    shift ;;
        --regenerate-merged) REGEN_MERGED=true; shift ;;
        --skip-preflight)    SKIP_PREFLIGHT=true; shift ;;
        --generate-tracks)   GENERATE_TRACKS=true; shift ;;
        --help|-h)
            grep "^#" "${BASH_SOURCE[0]}" | grep -v "^#!/" | sed 's/^# \?//'
            exit 0 ;;
        *) log_error "Unknown argument: $1"; exit 1 ;;
    esac
done

# ── Validate required config ───────────────────────────────────────────────────
if [[ -z "${DATA_DIR:-}" ]]; then
    log_error "DATA_DIR is not set in pipeline/config/pipeline.config"
    exit 1
fi
if [[ ! -d "${DATA_DIR}" ]]; then
    log_error "DATA_DIR does not exist: ${DATA_DIR}"
    exit 1
fi
if [[ -z "${LSF_PROJECT:-}" && "${LOCAL}" == "false" && "${DRY_RUN}" == "false" ]]; then
    log_error "LSF_PROJECT is not set. Set it in pipeline/config/pipeline.config or use --local."
    exit 1
fi

# ── Preflight gate ─────────────────────────────────────────────────────────────
# Validate every config path, samples.tsv entry, and required tool BEFORE any
# heavy work, failing fast with one consolidated list instead of dying at step 13
# on a missing file. Runs on full runs only: a single --step run is a targeted
# rerun where the global check is noise, and --dry-run stays pure (no module
# loads / no filesystem probing). Runs before the run directory is created, so a
# failure leaves no empty dtag_analysis_* dir behind. --skip-preflight overrides.
if [[ "${SKIP_PREFLIGHT}" == "false" && -z "${RUN_STEP}" && "${DRY_RUN}" == "false" ]]; then
    log_info "Preflight: validating config paths, samples.tsv, and tools..."
    if ! bash "${SCRIPTS}/00_preflight.sh" \
            --config      "${PIPELINE_DIR}/config/pipeline.config" \
            --samples-tsv "${SAMPLES_TSV}"; then
        log_error "Preflight failed. Fix the reported issues, or re-run with --skip-preflight."
        exit 1
    fi
    log_info "Preflight passed."
elif [[ -n "${RUN_STEP}" && "${SKIP_PREFLIGHT}" == "false" && "${VERBOSE}" == "true" ]]; then
    log_info "Single-step run (--step ${RUN_STEP}); skipping global preflight gate."
fi

# ── Resolve run directory ──────────────────────────────────────────────────────
if [[ -n "${RERUN_DIR}" ]]; then
    if [[ "${RERUN_DIR}" == "latest" ]]; then
        # Sort by directory NAME (the encoded YYYY-MM-DD_HHMMSS is chronological),
        # not mtime — mtime picks up recently-touched failed/dry runs. Dry runs
        # use a dtag_dryrun_* prefix and are excluded by this glob.
        RERUN_DIR="$(ls -d "${INVOCATION_DIR}"/dtag_analysis_* 2>/dev/null | sort | tail -1)"
        if [[ -z "${RERUN_DIR}" ]]; then
            echo "ERROR: --rerun-dir latest: no dtag_analysis_* directories found in ${INVOCATION_DIR}" >&2
            exit 1
        fi
        echo "Resolved --rerun-dir latest -> ${RERUN_DIR}" >&2
    elif [[ "${RERUN_DIR}" != /* ]]; then
        # Convert relative path to absolute using INVOCATION_DIR
        RERUN_DIR="${INVOCATION_DIR}/${RERUN_DIR}"
    fi
    if [[ ! -d "${RERUN_DIR}" ]]; then
        echo "ERROR: --rerun-dir directory not found: ${RERUN_DIR}" >&2
        exit 1
    fi
    RUN_DIR="${RERUN_DIR}"
    RERUN_MODE=true
elif [[ "${DRY_RUN}" == "true" ]]; then
    # Dry runs get a distinct prefix so the leftover directory cannot be picked
    # up by `--rerun-dir latest` (which globs dtag_analysis_*).
    RUN_DIR="${INVOCATION_DIR}/dtag_dryrun_$(date +%Y-%m-%d_%H%M%S)"
    RERUN_MODE=false
else
    RUN_DIR="${INVOCATION_DIR}/dtag_analysis_$(date +%Y-%m-%d_%H%M%S)"
    RERUN_MODE=false
fi

mkdir -p "${RUN_DIR}/logs/lsf"
PIPELINE_LOG_FILE="${RUN_DIR}/run.log"
export PIPELINE_LOG_FILE

log_info "Pipeline dir : ${PIPELINE_DIR}"
log_info "Run dir      : ${RUN_DIR}"
log_info "Data dir     : ${DATA_DIR}"

# ── Step directory mapping ─────────────────────────────────────────────────────
get_step_dir() {
    case "$1" in
        merge_bigwigs)     echo "01_merge_bigwigs"    ;;
        atac_pca)          echo "02_atac_pca"         ;;
        rna_pca)           echo "03_rna_pca"          ;;
        signal_at_peaks)   echo "04_signal_at_peaks"  ;;
        replicate_qc)      echo "05_replicate_qc"     ;;
        rna_figures)       echo "06_rna_figures"      ;;
        atac_annotation)   echo "07_atac_annotation"  ;;
        atac_metaplots)    echo "08_atac_metaplots"   ;;
        atac_figures)      echo "09_atac_figures"     ;;
        bcl11a_annotation) echo "10_bcl11a_annotation" ;;
        bcl11a_metaplots)  echo "11_bcl11a_metaplots" ;;
        bcl11a_figures)    echo "12_bcl11a_figures"   ;;
        nfya_annotation)   echo "13_nfya_annotation"  ;;
        nfya_figures)      echo "14_nfya_figures"     ;;
        motif_enrichment)  echo "15_motif_enrichment" ;;
        fig_motif)         echo "16_fig_motif"        ;;
        fig_qc)            echo "17_fig_qc"           ;;
        bcl11a_motif)      echo "18_bcl11a_motif_enrichment" ;;
        fimo_scan)         echo "19_fimo_scan"        ;;
        cross_assay)       echo "20_cross_assay"      ;;
        stats_tests)       echo "21_stats_tests"      ;;
        browser_tracks)    echo "22_browser_tracks"   ;;
        source_data)       echo "23_source_data"      ;;
        *) log_error "Unknown step: $1"; return 1 ;;
    esac
}

# ── Core step runner ───────────────────────────────────────────────────────────
# Usage: run_step <step_name> <script> <description> [args...]
# Usage: run_step_heavy <step_name> <script> <description> [args...]  (large_mem queue)
_run_step_impl() {
    local mem="$1" cores="$2" queue="$3" optional="$4"
    local step_name="$5" script="$6" description="$7"
    shift 7
    local step_args=("$@")

    local step_dir
    step_dir="$(get_step_dir "${step_name}")"
    local out_dir="${RUN_DIR}/${step_dir}"
    local done_file="${out_dir}/.done"
    local log_file="${RUN_DIR}/logs/${step_name}.log"

    # ── Skip filters ──────────────────────────────────────────────────────────
    # Filter by --step
    if [[ -n "${RUN_STEP}" && "${RUN_STEP}" != "${step_name}" ]]; then
        [[ "${VERBOSE}" == "true" ]] && log_info "Skipping ${step_name} (not selected)"
        return 0
    fi

    # Skip if already done (rerun mode or prior successful run in same dir)
    if [[ -f "${done_file}" && "${REGEN_MERGED}" == "false" ]]; then
        log_info "Skipping ${step_name} — already complete (remove ${done_file} to rerun)"
        return 0
    fi

    # HATKit v1.0: figure scripts live in the private plots repo (HATKIT_PLOTS_DIR).
    local script_path="${SCRIPTS}/${script}"
    if [[ ! -f "${script_path}" ]] && hatkit_is_plot_script "${script}"; then
        if hatkit_resolve_plot "${SCRIPTS}" "${script}"; then
            script_path="${HATKIT_RESOLVED}"
        else
            log_warn "Skipping ${step_name}: ${script} is in the private plots repo (set HATKIT_PLOTS_DIR)"
            log_step_end "${step_name}" "SKIPPED"
            return 0
        fi
    fi

    # Dry-run: print the command and return BEFORE any side effects (mkdir,
    # module loads). Loading Python here would make dry-run depend on the module
    # being available and is not "dry".
    if [[ "${DRY_RUN}" == "true" ]]; then
        if [[ "${script}" == *.py ]]; then
            log_info "[DRY-RUN] python3 ${script_path} ${step_args[*]}"
        else
            log_info "[DRY-RUN] bash ${script_path} ${step_args[*]}"
        fi
        log_step_end "${step_name}" "SKIPPED"
        return 0
    fi

    mkdir -p "${out_dir}"
    log_step_start "${step_name}" "${description}"

    # Build command — load correct Python for .py scripts (real runs only)
    local cmd=()
    if [[ "${script}" == *.py ]]; then
        load_python || exit 1
        cmd=(python3 "${script_path}" "${step_args[@]}")
    else
        cmd=(bash "${script_path}" "${step_args[@]}")
    fi

    # Execute
    local exit_code=0
    if [[ "${LOCAL}" == "true" ]]; then
        "${cmd[@]}" 2>&1 | tee "${log_file}" || exit_code=$?
    else
        bsub -K \
            -P "${LSF_PROJECT}" \
            -q "${queue}" \
            -R "rusage[mem=${mem}]" \
            -n "${cores}" -R "span[hosts=1]" \
            -J "dtag_${step_name}" \
            -oo "${RUN_DIR}/logs/lsf/${step_name}.out" \
            -eo "${RUN_DIR}/logs/lsf/${step_name}.err" \
            "${cmd[@]}" 2>&1 | tee "${log_file}" || exit_code=$?
    fi

    if [[ ${exit_code} -eq 0 ]]; then
        touch "${done_file}"
        log_step_end "${step_name}" "SUCCESS"
    elif [[ "${optional}" == "true" ]]; then
        log_warn "Optional step ${step_name} failed (exit ${exit_code}); continuing without it. See: ${log_file}"
        log_step_end "${step_name}" "SKIPPED"
        # Deliberately no .done file: the step is retried on the next run once the
        # optional tool/dependency becomes available.
    else
        log_error "Step ${step_name} failed (exit ${exit_code}). See: ${log_file}"
        exit ${exit_code}
    fi
}

run_step() {
    _run_step_impl \
        "${LSF_DEFAULT_MEM}" "${LSF_DEFAULT_CORES}" "${LSF_QUEUE}" false \
        "$@"
}

run_step_heavy() {
    _run_step_impl \
        "${LSF_HEAVY_MEM}" "${LSF_HEAVY_CORES}" "large_mem" false \
        "$@"
}

# Optional step: a nonzero exit (typically an optional tool such as fimo or
# pyGenomeTracks not being installed) is downgraded to a warning and the pipeline
# continues. No .done is written, so it is retried on the next run.
run_step_optional() {
    _run_step_impl \
        "${LSF_DEFAULT_MEM}" "${LSF_DEFAULT_CORES}" "${LSF_QUEUE}" true \
        "$@"
}

# ── Load merged bigWig paths from step 01 output ──────────────────────────────
# Populates the MERGED_*_BW variables (consumed by steps 08 & 11) from step 01's
# env file. Sources RUN_DIR first. A cross-run fallback is used ONLY for an
# explicit --rerun-dir resume — never on a fresh run, where borrowing another
# run's bigWigs silently would be a correctness hazard. Non-fatal: steps that
# need the merged tracks (08/11) fail clearly at execution if they are missing;
# steps that don't need them are unaffected.
load_merged_paths() {
    local env_file="${RUN_DIR}/01_merge_bigwigs/merged_bw_paths.env"

    if [[ -f "${env_file}" ]]; then
        source "${env_file}"
        log_info "Loaded merged bigWig paths from: ${env_file}"
        return 0
    fi

    if [[ "${RERUN_MODE}" == "true" ]]; then
        local d fallback
        while IFS= read -r d; do
            fallback="${d}/01_merge_bigwigs/merged_bw_paths.env"
            if [[ -f "${fallback}" ]]; then
                log_warn "merged_bw_paths.env not in rerun dir — using: ${fallback}"
                source "${fallback}"
                return 0
            fi
        done < <(ls -d "${INVOCATION_DIR}"/dtag_analysis_* 2>/dev/null | sort -r || true)
    fi

    if [[ "${DRY_RUN}" == "true" ]]; then
        log_info "Merged bigWig paths unavailable (dry-run) — 08/11 will show empty --bw args."
    else
        log_warn "merged_bw_paths.env not found; steps 08/11 require it. Run merge_bigwigs first if you plan to run them."
    fi
    return 0
}

# =============================================================================
# STEP 01 — Merge replicate bigWigs
# =============================================================================
run_step merge_bigwigs 01_merge_bigwigs.sh \
    "Average replicate bigWigs per assay/clone/condition" \
    --data-dir    "${DATA_DIR}" \
    --outdir      "${RUN_DIR}/01_merge_bigwigs" \
    --chrom-sizes "${CHROM_SIZES}"

load_merged_paths

# =============================================================================
# STEP 02 — ATAC PCA (Fig 1C)
# =============================================================================
run_step atac_pca 02_atac_pca.sh \
    "ATAC-seq PCA — clone + WT baseline (Fig 1C)" \
    --data-dir         "${DATA_DIR}" \
    --samples-tsv      "${SAMPLES_TSV}" \
    --atac-peaks-union "${DATA_DIR}/ATAC/consensus_gen/6f8_0h_atac_union_peaks.bed" \
    --wt-atac-peaks    "${WT_ATAC_PEAKS}" \
    --genome           "${HOMER_GENOME}" \
    --outdir           "${RUN_DIR}/02_atac_pca"

# =============================================================================
# STEP 03 — RNA PCA (Fig 1D)
# =============================================================================
run_step rna_pca 03_rna_pca.py \
    "RNA-seq PCA per clone (Fig 1D)" \
    --diff-6f8 "${RNA_DIFF_6F8}" \
    --diff-7c4 "${RNA_DIFF_7C4}" \
    --outdir   "${RUN_DIR}/03_rna_pca"

# =============================================================================
# STEP 04 — Signal at peaks
# =============================================================================
run_step_heavy signal_at_peaks 04_signal_at_peaks.sh \
    "deepTools multiBigwigSummary at all consensus peaks" \
    --data-dir    "${DATA_DIR}" \
    --samples-tsv "${SAMPLES_TSV}" \
    --merged-env  "${RUN_DIR}/01_merge_bigwigs/merged_bw_paths.env" \
    --threads     "${DT_THREADS}" \
    --outdir      "${RUN_DIR}/04_signal_at_peaks"

# =============================================================================
# STEP 05 — Replicate QC
# =============================================================================
run_step replicate_qc 05_replicate_qc.py \
    "Replicate correlation heatmaps (Supp S1)" \
    --signal-dir  "${RUN_DIR}/04_signal_at_peaks" \
    --samples-tsv "${SAMPLES_TSV}" \
    --outdir      "${RUN_DIR}/05_replicate_qc"

# =============================================================================
# STEP 06 — RNA figures (Fig 2)
# =============================================================================
run_step rna_figures 06_rna_figures.py \
    "RNA volcano + DEG summary (Fig 2)" \
    --diff-6f8    "${RNA_DIFF_6F8}" \
    --diff-7c4    "${RNA_DIFF_7C4}" \
    --up-6f8      "${RNA_UP_6F8}"   --down-6f8 "${RNA_DOWN_6F8}" \
    --up-7c4      "${RNA_UP_7C4}"   --down-7c4 "${RNA_DOWN_7C4}" \
    --lfc-thresh  "${LFC_THRESH}"   --pval-thresh "${PVAL_THRESH}" \
    --outdir      "${RUN_DIR}/06_rna_figures"

# =============================================================================
# STEP 07 — ATAC annotation
# =============================================================================
run_step atac_annotation 07_atac_annotation.sh \
    "HOMER annotatePeaks on ATAC DA peaks" \
    --data-dir    "${DATA_DIR}" \
    --diff-6f8    "${ATAC_DIFF_6F8}" --diff-7c4 "${ATAC_DIFF_7C4}" \
    --up-6f8      "${ATAC_UP_6F8}"   --down-6f8 "${ATAC_DOWN_6F8}" \
    --up-7c4      "${ATAC_UP_7C4}"   --down-7c4 "${ATAC_DOWN_7C4}" \
    --genome      "${HOMER_GENOME}"  --homer-size "${HOMER_SIZE}" \
    --lfc-thresh  "${LFC_THRESH}"    --pval-thresh "${PVAL_THRESH}" \
    --pval-mode   "${PVAL_MODE_ATAC}" \
    --outdir      "${RUN_DIR}/07_atac_annotation"

# =============================================================================
# STEP 08 — ATAC metaplots (Fig 3B)
# =============================================================================
run_step_heavy atac_metaplots 08_atac_metaplots.sh \
    "deepTools ATAC signal at WT subclasses (Fig 3B)" \
    --subclass-dir "${SUBCLASS_DIR}" \
    --bw-6f8-dmso  "${MERGED_6F8_DMSO_ATAC_BW}" \
    --bw-6f8-dtag  "${MERGED_6F8_DTAG_ATAC_BW}" \
    --bw-7c4-dmso  "${MERGED_7C4_DMSO_ATAC_BW}" \
    --bw-7c4-dtag  "${MERGED_7C4_DTAG_ATAC_BW}" \
    --bw-wt-atac   "${WT_ATAC_BW}" \
    --window       "${MATRIX_WINDOW}" --binsize "${MATRIX_BINSIZE}" \
    --threads      "${DT_THREADS}" \
    --outdir       "${RUN_DIR}/08_atac_metaplots"

# =============================================================================
# STEP 09 — ATAC figures (Fig 3)
# =============================================================================
run_step atac_figures 09_atac_figures.py \
    "ATAC volcano + proxdist bar + heatmap (Fig 3)" \
    --diff-6f8      "${ATAC_DIFF_6F8}" --diff-7c4 "${ATAC_DIFF_7C4}" \
    --annot-6f8     "${RUN_DIR}/07_atac_annotation/6f8_da_peaks_annotated_with_stats.tsv" \
    --annot-7c4     "${RUN_DIR}/07_atac_annotation/7c4_da_peaks_annotated_with_stats.tsv" \
    --matrix-dir    "${RUN_DIR}/08_atac_metaplots" \
    --lfc-thresh    "${LFC_THRESH}"   --pval-thresh "${PVAL_THRESH}" \
    --pval-mode   "${PVAL_MODE_ATAC}" \
    --heatmap-top-n "${HEATMAP_TOP_N}" \
    --outdir        "${RUN_DIR}/09_atac_figures"

# =============================================================================
# STEP 10 — BCL11A annotation
# =============================================================================
run_step bcl11a_annotation 10_bcl11a_annotation.sh \
    "HOMER + subclass LFC for BCL11A CUT&RUN" \
    --data-dir       "${DATA_DIR}" \
    --diff-6f8       "${BCL11A_DIFF_6F8}" --diff-7c4 "${BCL11A_DIFF_7C4}" \
    --up-6f8         "${BCL11A_UP_6F8}"   --down-6f8 "${BCL11A_DOWN_6F8}" \
    --up-7c4         "${BCL11A_UP_7C4}"   --down-7c4 "${BCL11A_DOWN_7C4}" \
    --wt-gata1-peaks "${WT_GATA1_PEAKS}"  --subclass-dir "${SUBCLASS_DIR}" \
    --genome         "${HOMER_GENOME}"    --homer-size "${HOMER_SIZE}" \
    --lfc-thresh     "${LFC_THRESH}"      --pval-thresh "${PVAL_THRESH}" \
    --pval-mode   "${PVAL_MODE_BCL11A}" \
    --outdir         "${RUN_DIR}/10_bcl11a_annotation"

# =============================================================================
# STEP 11 — BCL11A metaplots (Fig 4B)
# =============================================================================
run_step_heavy bcl11a_metaplots 11_bcl11a_metaplots.sh \
    "deepTools BCL11A signal at WT GATA1 subclasses (Fig 4B)" \
    --subclass-dir   "${SUBCLASS_DIR}" \
    --wt-gata1-peaks "${WT_GATA1_PEAKS}" \
    --bw-6f8-dmso    "${MERGED_6F8_DMSO_BCL11A_BW}" \
    --bw-6f8-dtag    "${MERGED_6F8_DTAG_BCL11A_BW}" \
    --bw-7c4-dmso    "${MERGED_7C4_DMSO_BCL11A_BW}" \
    --bw-7c4-dtag    "${MERGED_7C4_DTAG_BCL11A_BW}" \
    --window         "${MATRIX_WINDOW}" --binsize "${MATRIX_BINSIZE}" \
    --threads        "${DT_THREADS}" \
    --outdir         "${RUN_DIR}/11_bcl11a_metaplots"

# =============================================================================
# STEP 12 — BCL11A figures (Fig 4)
# =============================================================================
run_step bcl11a_figures 12_bcl11a_figures.py \
    "BCL11A LFC violin + metaplot + stratification (Fig 4)" \
    --diff-6f8     "${BCL11A_DIFF_6F8}" --diff-7c4 "${BCL11A_DIFF_7C4}" \
    --annot-6f8    "${RUN_DIR}/10_bcl11a_annotation/6f8_bcl11a_lfc_at_wt_gata1_peaks.tsv" \
    --annot-7c4    "${RUN_DIR}/10_bcl11a_annotation/7c4_bcl11a_lfc_at_wt_gata1_peaks.tsv" \
    --subclass-annot-6f8 "${RUN_DIR}/10_bcl11a_annotation/6f8_bcl11a_wt_gata1_annotated.tsv" \
    --subclass-annot-7c4 "${RUN_DIR}/10_bcl11a_annotation/7c4_bcl11a_wt_gata1_annotated.tsv" \
    --up-6f8       "${BCL11A_UP_6F8}"   --down-6f8 "${BCL11A_DOWN_6F8}" \
    --up-7c4       "${BCL11A_UP_7C4}"   --down-7c4 "${BCL11A_DOWN_7C4}" \
    --subclass-dir "${SUBCLASS_DIR}" \
    --matrix-dir   "${RUN_DIR}/11_bcl11a_metaplots" \
    --lfc-thresh   "${LFC_THRESH}"   --pval-thresh "${PVAL_THRESH}" \
    --outdir       "${RUN_DIR}/12_bcl11a_figures"

# =============================================================================
# STEP 13 — NF-YA annotation
# =============================================================================
if [[ "${RUN_NFYA:-false}" == "true" ]]; then
run_step nfya_annotation 13_nfya_annotation.sh \
    "HOMER annotatePeaks on NF-YA DA peaks" \
    --data-dir     "${DATA_DIR}" \
    --diff-6f8     "${NFY_DIFF_6F8}"   --diff-7c4 "${NFY_DIFF_7C4}" \
    --up-6f8       "${NFY_UP_6F8}"     --down-6f8 "${NFY_DOWN_6F8}" \
    --up-7c4       "${NFY_UP_7C4}"     --down-7c4 "${NFY_DOWN_7C4}" \
    --subclass-dir "${SUBCLASS_DIR}" \
    --genome       "${HOMER_GENOME}"   --homer-size "${HOMER_SIZE}" \
    --lfc-thresh   "${LFC_THRESH}"     --pval-thresh "${PVAL_THRESH}" \
    --pval-mode   "${PVAL_MODE_NFYA}" \
    --outdir       "${RUN_DIR}/13_nfya_annotation"
else
    log_info "NF-YA annotation (step 13) skipped -- NF-YA excluded thesis-wide (set RUN_NFYA=true to enable)"
fi

# =============================================================================
# STEP 14 — NF-YA figures (Fig 5)
# =============================================================================
if [[ "${RUN_NFYA:-false}" == "true" ]]; then
run_step nfya_figures 14_nfya_figures.py \
    "NF-YA LFC violin + scatter + count bar (Fig 5)" \
    --diff-6f8     "${NFY_DIFF_6F8}"   --diff-7c4 "${NFY_DIFF_7C4}" \
    --annot-6f8    "${RUN_DIR}/13_nfya_annotation/6f8_nfya_subclass_annotated.tsv" \
    --annot-7c4    "${RUN_DIR}/13_nfya_annotation/7c4_nfya_subclass_annotated.tsv" \
    --subclass-dir "${SUBCLASS_DIR}" \
    --lfc-thresh   "${LFC_THRESH}"     --pval-thresh "${PVAL_THRESH}" \
    --outdir       "${RUN_DIR}/14_nfya_figures"
else
    log_info "NF-YA figures (step 14) skipped -- NF-YA excluded thesis-wide"
fi

# =============================================================================
# STEP 15 — Motif enrichment (Fig 6 backbone)
# =============================================================================
run_step motif_enrichment 15_motif_enrichment.sh \
    "HOMER findMotifsGenome on gained/lost ATAC peaks (Fig 6)" \
    --atac-up-6f8     "${RUN_DIR}/07_atac_annotation/6f8_atac_up.bed" \
    --atac-down-6f8   "${RUN_DIR}/07_atac_annotation/6f8_atac_down.bed" \
    --atac-up-7c4     "${RUN_DIR}/07_atac_annotation/7c4_atac_up.bed" \
    --atac-down-7c4   "${RUN_DIR}/07_atac_annotation/7c4_atac_down.bed" \
    --background-wt   "${WT_ATAC_PEAKS}" \
    --background-dmso-6f8 "${ATAC_PEAKS_6F8_DMSO}" \
    --background-dmso-7c4 "${ATAC_PEAKS_7C4_DMSO}" \
    --genome          "${HOMER_GENOME}" \
    --threads         "${DT_THREADS}" \
    --outdir          "${RUN_DIR}/15_motif_enrichment"

# =============================================================================
# STEP 16 — Motif figure (Fig 6)
# =============================================================================
run_step fig_motif 16_fig_motif.py \
    "Motif enrichment summary plots (Fig 6)" \
    --motif-dir     "${RUN_DIR}/15_motif_enrichment" \
    --atac-diff-6f8 "${ATAC_DIFF_6F8}" \
    --atac-diff-7c4 "${ATAC_DIFF_7C4}" \
    --lfc-thresh    "${LFC_THRESH}"    --pval-thresh "${PVAL_THRESH}" \
    --pval-mode   "${PVAL_MODE_ATAC}" \
    --outdir        "${RUN_DIR}/16_fig_motif"

# =============================================================================
# STEP 17 — QC figure (Supp S1)
# =============================================================================
run_step fig_qc 17_fig_qc.py \
    "QC summary figure (Supp S1)" \
    --signal-dir   "${RUN_DIR}/04_signal_at_peaks" \
    --corr-dir     "${RUN_DIR}/05_replicate_qc" \
    --atac-pca-dir "${RUN_DIR}/02_atac_pca" \
    --rna-pca-dir  "${RUN_DIR}/03_rna_pca" \
    --data-dir     "${DATA_DIR}" \
    --samples-tsv  "${SAMPLES_TSV}" \
    --outdir       "${RUN_DIR}/17_fig_qc"

# =============================================================================
# STEP 18 — BCL11A motif enrichment (redistribution sites)
# =============================================================================
# HOMER on the sites BCL11A gains/loses after GATA1 loss (from step 10), against
# same-clone DMSO consensus and WT GATA1 backgrounds. Empty foregrounds (e.g. the
# known 7C4 zero-peak case) are warned + skipped inside the script, not fatal.
run_step bcl11a_motif 18_bcl11a_motif_enrichment.sh \
    "HOMER findMotifsGenome on gained/lost BCL11A sites" \
    --gained-6f8 "${RUN_DIR}/10_bcl11a_annotation/6f8_bcl11a_up.bed" \
    --lost-6f8   "${RUN_DIR}/10_bcl11a_annotation/6f8_bcl11a_down.bed" \
    --gained-7c4 "${RUN_DIR}/10_bcl11a_annotation/7c4_bcl11a_up.bed" \
    --lost-7c4   "${RUN_DIR}/10_bcl11a_annotation/7c4_bcl11a_down.bed" \
    --background-dmso-6f8 "${BCL11A_PEAKS_6F8_DMSO}" \
    --background-dmso-7c4 "${BCL11A_PEAKS_7C4_DMSO}" \
    --background-wt-gata1 "${WT_GATA1_PEAKS}" \
    --genome  "${HOMER_GENOME}" --threads "${DT_THREADS}" \
    --outdir  "${RUN_DIR}/18_bcl11a_motif_enrichment"

# =============================================================================
# STEP 19 — FIMO motif content at redistribution sites [OPTIONAL: needs fimo]
# =============================================================================
# Per-site motif presence (BCL11A/GATA1/NF-YA) at the ATAC and BCL11A gained/lost
# sets. Optional: if fimo is not installed the step is skipped with a warning and
# the pipeline continues. Missing/empty site BEDs are skipped per-site.
run_step_optional fimo_scan 19_fimo_scan.sh \
    "FIMO motif content at ATAC/BCL11A redistribution sites" \
    --genome-fa    "${GENOME_FA}" \
    --fimo-thresh  "${FIMO_THRESH}" \
    --motif-bcl11a "${MOTIF_BCL11A}" \
    --motif-gata1  "${MOTIF_GATA1}" \
    --motif-nfya   "${MOTIF_NFYA}" \
    --site "atac_gained_6f8=${RUN_DIR}/07_atac_annotation/6f8_atac_up.bed" \
    --site "atac_lost_6f8=${RUN_DIR}/07_atac_annotation/6f8_atac_down.bed" \
    --site "atac_gained_7c4=${RUN_DIR}/07_atac_annotation/7c4_atac_up.bed" \
    --site "atac_lost_7c4=${RUN_DIR}/07_atac_annotation/7c4_atac_down.bed" \
    --site "bcl11a_gained_6f8=${RUN_DIR}/10_bcl11a_annotation/6f8_bcl11a_up.bed" \
    --site "bcl11a_lost_6f8=${RUN_DIR}/10_bcl11a_annotation/6f8_bcl11a_down.bed" \
    --site "bcl11a_gained_7c4=${RUN_DIR}/10_bcl11a_annotation/7c4_bcl11a_up.bed" \
    --site "bcl11a_lost_7c4=${RUN_DIR}/10_bcl11a_annotation/7c4_bcl11a_down.bed" \
    --outdir "${RUN_DIR}/19_fimo_scan"

# =============================================================================
# STEP 20 — Cross-assay integration (Fig 7)
# =============================================================================
# Link ATAC (and BCL11A) DA peaks to their HOMER nearest gene, attach that gene's
# RNA log2FC, and correlate chromatin vs expression change (all/proximal/distal).
run_step cross_assay 20_cross_assay.py \
    "Cross-assay integration: chromatin vs expression (Fig 7)" \
    --atac-annot-6f8 "${RUN_DIR}/07_atac_annotation/6f8_da_peaks_annotated_with_stats.tsv" \
    --atac-annot-7c4 "${RUN_DIR}/07_atac_annotation/7c4_da_peaks_annotated_with_stats.tsv" \
    --rna-diff-6f8   "${RNA_DIFF_6F8}" --rna-diff-7c4 "${RNA_DIFF_7C4}" \
    --bcl11a-annot-6f8 "${RUN_DIR}/10_bcl11a_annotation/6f8_bcl11a_sig_annotated.tsv" \
    --bcl11a-annot-7c4 "${RUN_DIR}/10_bcl11a_annotation/7c4_bcl11a_sig_annotated.tsv" \
    --bcl11a-diff-6f8  "${BCL11A_DIFF_6F8}" --bcl11a-diff-7c4 "${BCL11A_DIFF_7C4}" \
    --promoter-tss   "${PROMOTER_TSS_UP}" \
    --lfc-thresh     "${LFC_THRESH}"   --pval-thresh "${PVAL_THRESH}" \
    --outdir         "${RUN_DIR}/20_cross_assay"

# =============================================================================
# STEP 21 — Per-subclass statistical tests (Fig 4/5 support)
# =============================================================================
# Mann-Whitney vs a reference subclass + Wilcoxon vs 0, BH-corrected within assay.
# Reported as descriptive support, not mechanistic assertion.
NFYA_STATS_ARGS=()
if [[ "${RUN_NFYA:-false}" == "true" ]]; then
    NFYA_STATS_ARGS=(--nfya-6f8 "${RUN_DIR}/13_nfya_annotation/6f8_nfya_subclass_annotated.tsv"
                     --nfya-7c4 "${RUN_DIR}/13_nfya_annotation/7c4_nfya_subclass_annotated.tsv")
fi
run_step stats_tests 21_stats_tests.py \
    "Per-subclass Mann-Whitney/Wilcoxon (BH) for Fig 4/5" \
    --bcl11a-6f8 "${RUN_DIR}/10_bcl11a_annotation/6f8_bcl11a_lfc_at_wt_gata1_peaks.tsv" \
    --bcl11a-7c4 "${RUN_DIR}/10_bcl11a_annotation/7c4_bcl11a_lfc_at_wt_gata1_peaks.tsv" \
    "${NFYA_STATS_ARGS[@]}" \
    --reference-subclass "${STATS_REFERENCE_SUBCLASS}" \
    --min-n              "${STATS_MIN_N}" \
    --outdir             "${RUN_DIR}/21_stats_tests"

# =============================================================================
# STEP 22 — Candidate regions for browser review (+ optional track rendering)
# =============================================================================
# Default: emit a small data-driven BED3 (candidate_regions.bed, ~N entries) of
# the strongest BCL11A/ATAC redistribution loci for hand-curation in the St. Jude
# browser — Python-only, no pyGenomeTracks needed, so failures are real errors.
# With --generate-tracks: also render pyGenomeTracks PNGs (needs pyGenomeTracks +
# merged_bw_paths.env), so that path is run optionally (soft-skip if tool absent).
# BROWSER_LOCI_BED, if set, overrides auto-selection with a curated loci BED.
BROWSER_LOCI_ARG=()
[[ -n "${BROWSER_LOCI_BED}" ]] && BROWSER_LOCI_ARG=(--loci-bed "${BROWSER_LOCI_BED}")
if [[ "${GENERATE_TRACKS}" == "true" ]]; then
    run_step_optional browser_tracks 22_browser_tracks.sh \
        "Candidate regions + pyGenomeTracks snapshots (DMSO vs dTAG)" \
        --generate-tracks \
        --run-dir      "${RUN_DIR}" \
        --chrom-sizes  "${CHROM_SIZES}" \
        --window       "${BROWSER_WINDOW}" \
        --n-candidates "${BROWSER_N_CANDIDATES}" \
        --clones       "6f8 7c4" \
        --lfc-thresh   "${LFC_THRESH}"  --pval-thresh "${PVAL_THRESH}" \
        --merged-env   "${RUN_DIR}/01_merge_bigwigs/merged_bw_paths.env" \
        ${BROWSER_LOCI_ARG[@]+"${BROWSER_LOCI_ARG[@]}"} \
        --outdir       "${RUN_DIR}/22_browser_tracks"
else
    run_step browser_tracks 22_browser_tracks.sh \
        "Candidate regions BED3 for browser review" \
        --run-dir      "${RUN_DIR}" \
        --chrom-sizes  "${CHROM_SIZES}" \
        --window       "${BROWSER_WINDOW}" \
        --n-candidates "${BROWSER_N_CANDIDATES}" \
        --clones       "6f8 7c4" \
        --lfc-thresh   "${LFC_THRESH}"  --pval-thresh "${PVAL_THRESH}" \
        ${BROWSER_LOCI_ARG[@]+"${BROWSER_LOCI_ARG[@]}"} \
        --outdir       "${RUN_DIR}/22_browser_tracks"
fi

# =============================================================================
# STEP 23 — Source-data consolidation (runs last)
# =============================================================================
# Gather every per-figure summary/coordinate table (incl. the new Fig 7 and stats
# outputs) into source_data/ + an optional workbook for the thesis appendix.
run_step source_data 23_source_data.py \
    "Consolidate per-figure source-data tables" \
    --run-dir "${RUN_DIR}" \
    --outdir  "${RUN_DIR}/23_source_data"

# =============================================================================
# Provenance manifest (best-effort; never fails the run)
# =============================================================================
# Records git commit, tool versions, config, input fingerprints, and per-step
# output counts. Skipped on dry-run (nothing was produced to describe).
if [[ "${DRY_RUN}" == "false" ]]; then
    log_info "Writing provenance manifest..."
    bash "${SCRIPTS}/write_provenance.sh" \
        --run-dir      "${RUN_DIR}" \
        --config       "${PIPELINE_DIR}/config/pipeline.config" \
        --pipeline-dir "${PIPELINE_DIR}" \
        || log_warn "Provenance manifest step failed (non-fatal)."
fi

# =============================================================================
log_info "Pipeline complete. Outputs in: ${RUN_DIR}"
