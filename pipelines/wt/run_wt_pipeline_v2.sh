#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — figure step runs from the private plots repo or is SKIPPED
# run_wt_pipeline.sh — main wrapper for the WT HUDEP2 analysis pipeline
# Chapter 3: WT regulatory landscape characterization
#
# Usage:
#   /path/to/run_wt_pipeline.sh --samples <path/to/samples.tsv> [options]
#
# Required:
#   --samples <path>        Path to samples.tsv (absolute or relative to CWD)
#
# Options:
#   --step <name>           Run a single named step only
#   --local                 Bypass LSF; run all commands directly via bash
#   --verbose, -v           Increase log verbosity
#   --debug                 Verbose + continue-on-error + skip dependents + state summary
#   --merge-bigwigs         Generate merged bigWigs only; bypass dated run directory
#   --rerun-dir <path|latest>
#                           Resume a previous run: reuse its directory and skip steps
#                           with SUCCESS status in pipeline_state.json.
#                           Pass a wt_analysis_* path, or "latest" for the most recent.
#   --help, -h              Show this help and exit
#
# Steps (in dependency order):
#   sample_qc, canonical_peaks, selfmotif_qc, peak_annotation, signal_at_peaks,
#   metaplots,
#   cooccupancy,
#   subclass_accessibility,
#   anchor_heatmap,
#   annotation_summary, permutation, motif_enrichment, motif_scanning,
#   arm2_motif_funnel,
#   motif_density, motif_centered, occupancy_distribution, bins,
#   bin_analyses, figures
#
# Outputs are written to wt_analysis_<datetime>/ in the directory from which
# the script is invoked (i.e. PWD at invocation time, not the pipeline dir).
#
# Revised 2026-06-25: gate LSF_PROJECT validation on LSF mode + reject the
#   placeholder; make `--rerun-dir latest` tolerate "no matches" under set -e;
#   export BIN_SIZES as BIN_SIZES_STR (bash arrays don't survive export);
#   export DEEPTOOLS_VERSION into --merge-bigwigs mode.

set -euo pipefail

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
WRAPPER_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTS_DIR="${WRAPPER_DIR}/scripts"
CONFIG_DIR="${WRAPPER_DIR}/config"
INVOCATION_DIR="$(pwd)"          # outputs land here, not in the pipeline dir

PIPELINE_CONFIG="${CONFIG_DIR}/pipeline.config"

# ---------------------------------------------------------------------------
# Source utilities (which sources logging.sh internally)
# ---------------------------------------------------------------------------
# shellcheck source=scripts/utils.sh
source "${SCRIPTS_DIR}/utils.sh"

# ---------------------------------------------------------------------------
# Defaults
# ---------------------------------------------------------------------------
LSF_MODE="true"
VERBOSE="false"
DEBUG_MODE="false"
SINGLE_STEP=""
MERGE_BIGWIGS_ONLY="false"
SAMPLES_TSV=""
RERUN_DIR=""

export LSF_MODE VERBOSE DEBUG_MODE

# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------
show_help() {
    grep '^#' "$0" | grep -v '^#!/' | sed 's/^# \{0,1\}//'
    exit 0
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --samples)
            SAMPLES_TSV="$2"
            shift 2
            ;;
        --step)
            SINGLE_STEP="$2"
            shift 2
            ;;
        --local)
            LSF_MODE="false"
            shift
            ;;
        --verbose|-v)
            VERBOSE="true"
            shift
            ;;
        --debug)
            VERBOSE="true"
            DEBUG_MODE="true"
            shift
            ;;
        --merge-bigwigs)
            MERGE_BIGWIGS_ONLY="true"
            shift
            ;;
        --rerun-dir)
            RERUN_DIR="$2"
            shift 2
            ;;
        --help|-h)
            show_help
            ;;
        *)
            echo "Unknown option: $1" >&2
            echo "Run with --help for usage." >&2
            exit 1
            ;;
    esac
done

# ---------------------------------------------------------------------------
# Resolve and validate --samples argument
# ---------------------------------------------------------------------------
if [[ -z "$SAMPLES_TSV" ]]; then
    echo "ERROR: --samples <path> is required." >&2
    echo "Run with --help for usage." >&2
    exit 1
fi

# Resolve to absolute path (relative paths interpreted from INVOCATION_DIR)
if [[ "$SAMPLES_TSV" != /* ]]; then
    SAMPLES_TSV="${INVOCATION_DIR}/${SAMPLES_TSV}"
fi

if [[ ! -f "$SAMPLES_TSV" ]]; then
    echo "ERROR: samples.tsv not found: ${SAMPLES_TSV}" >&2
    exit 1
fi

export SAMPLES_TSV

# ---------------------------------------------------------------------------
# Resolve --rerun-dir if provided
# ---------------------------------------------------------------------------
if [[ -n "$RERUN_DIR" ]]; then
    if [[ "$RERUN_DIR" == "latest" ]]; then
        # `|| true`: under set -e + pipefail, a failing glob/ls (no matches)
        # would otherwise abort the script here, before the friendly
        # "no directories found" check below could fire.
        RERUN_DIR="$(ls -d "${INVOCATION_DIR}"/wt_analysis_* 2>/dev/null | sort -r | head -1 || true)"
        if [[ -z "$RERUN_DIR" ]]; then
            echo "ERROR: --rerun-dir latest: no wt_analysis_* directories found in ${INVOCATION_DIR}" >&2
            exit 1
        fi
        echo "Resolved --rerun-dir latest -> ${RERUN_DIR}"
    elif [[ "$RERUN_DIR" != /* ]]; then
        RERUN_DIR="${INVOCATION_DIR}/${RERUN_DIR}"
    fi
    if [[ ! -d "$RERUN_DIR" ]]; then
        echo "ERROR: --rerun-dir directory not found: ${RERUN_DIR}" >&2
        exit 1
    fi
    if [[ ! -f "${RERUN_DIR}/pipeline_state.json" ]]; then
        echo "ERROR: ${RERUN_DIR}/pipeline_state.json not found" >&2
        exit 1
    fi
fi

# ---------------------------------------------------------------------------
# Load pipeline config
# ---------------------------------------------------------------------------
if [[ ! -f "$PIPELINE_CONFIG" ]]; then
    echo "ERROR: pipeline.config not found at ${PIPELINE_CONFIG}" >&2
    exit 1
fi
# shellcheck source=config/pipeline.config
source "$PIPELINE_CONFIG"

# Validate required config values
_missing_config=()
# LSF_PROJECT is only consumed when submitting to LSF; in --local mode it is
# never referenced, so don't force the user to set it. When it IS needed, also
# reject the unedited placeholder — it is non-empty and would otherwise pass a
# bare -z check and be handed verbatim to `bsub -P`, failing at submit time.
if [[ "${LSF_MODE}" == "true" ]]; then
    if [[ -z "${LSF_PROJECT:-}" || "${LSF_PROJECT}" == "<user-supplied>" ]]; then
        _missing_config+=("LSF_PROJECT")
    fi
fi
[[ -z "${HG19_CHROM_SIZES:-}" ]]   && _missing_config+=("HG19_CHROM_SIZES")
[[ -z "${HG19_FASTA:-}" ]]         && _missing_config+=("HG19_FASTA")
[[ -z "${HG19_BLACKLIST:-}" ]]     && _missing_config+=("HG19_BLACKLIST")

if [[ ${#_missing_config[@]} -gt 0 ]]; then
    echo "ERROR: Missing required config variables: ${_missing_config[*]}" >&2
    echo "Please edit ${PIPELINE_CONFIG} before running." >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Validate input files declared in samples.tsv
# ---------------------------------------------------------------------------
validate_samples_tsv "${SAMPLES_TSV}" || exit 1

# ---------------------------------------------------------------------------
# --merge-bigwigs: special mode — no dated run directory, exits after
# ---------------------------------------------------------------------------
if [[ "$MERGE_BIGWIGS_ONLY" == "true" ]]; then
    log_info "Running in --merge-bigwigs mode (no dated run directory)"
    export RUN_DIR="${WRAPPER_DIR}"           # dummy; not used by this script
    export PIPELINE_LOG_FILE="/dev/null"      # log to stdout only
    RUN_ID="merge_bigwigs_$(date +%Y%m%d_%H%M%S)"
    export RUN_ID
    # Export everything 00_merge_bigwigs.sh needs
    export SAMPLES_TSV INVOCATION_DIR WRAPPER_DIR SCRIPTS_DIR
    export LSF_CORES_DEFAULT LSF_MEM_DEFAULT_MB
    export PIPELINE_CONFIG DEEPTOOLS_VERSION
    bash "${SCRIPTS_DIR}/00_merge_bigwigs.sh"
    exit $?
fi

# ---------------------------------------------------------------------------
# Set up run directory (new or reuse existing)
# ---------------------------------------------------------------------------
if [[ -n "$RERUN_DIR" ]]; then
    RUN_DIR="$RERUN_DIR"
    RUN_ID="$(python3 -c "
import json
with open('${RUN_DIR}/pipeline_state.json') as f:
    s = json.load(f)
print(s.get('run_id', 'unknown'))
")"
    PIPELINE_LOG_FILE="${RUN_DIR}/run.log"
    export RUN_DIR RUN_ID PIPELINE_LOG_FILE

    # Reset non-SUCCESS steps to PENDING so they rerun
    python3 -c "
import json, sys
state_file = '${RUN_DIR}/pipeline_state.json'
with open(state_file) as f:
    state = json.load(f)
reset_count = 0
for step, info in state['steps'].items():
    if info['status'] != 'SUCCESS':
        info['status'] = 'PENDING'
        info['start_time'] = None
        info['end_time'] = None
        info['duration_seconds'] = None
        info['error'] = None
        reset_count += 1
state['overall_status'] = 'RUNNING'
state['end_time'] = None
with open(state_file, 'w') as f:
    json.dump(state, f, indent=2)
print(f'Rerun mode: reset {reset_count} non-SUCCESS step(s) to PENDING')
"
else
    RUN_TIMESTAMP="$(date +%Y-%m-%d_%H%M%S)"
    RUN_ID="wt_${RUN_TIMESTAMP}"
    RUN_DIR="${INVOCATION_DIR}/wt_analysis_${RUN_TIMESTAMP}"
    export RUN_DIR RUN_ID

    mkdir -p \
        "${RUN_DIR}/logs/lsf" \
        "${RUN_DIR}/00c_selfmotif_qc" \
        "${RUN_DIR}/07b_arm2_motif_funnel" \
        "${RUN_DIR}/01_annotations" \
        "${RUN_DIR}/02_signal_matrices" \
        "${RUN_DIR}/03_metaplots_heatmaps" \
        "${RUN_DIR}/05_subclass_accessibility" \
        "${RUN_DIR}/05b_anchor_heatmap" \
        "${RUN_DIR}/04_subclasses" \
        "${RUN_DIR}/05_permutation" \
        "${RUN_DIR}/06_motif_enrichment" \
        "${RUN_DIR}/07_fimo_hits" \
        "${RUN_DIR}/08_motif_density" \
        "${RUN_DIR}/09_motif_centered" \
        "${RUN_DIR}/10_occupancy_distribution" \
        "${RUN_DIR}/11_bins" \
        "${RUN_DIR}/12_bin_analyses" \
        "${RUN_DIR}/13_figures"

    PIPELINE_LOG_FILE="${RUN_DIR}/run.log"
    export PIPELINE_LOG_FILE
    state_init "$RUN_DIR"
fi

# Export config vars so child scripts can inherit them
export PIPELINE_CONFIG SCRIPTS_DIR RUN_DIR RUN_ID PIPELINE_LOG_FILE
export SAMPLES_TSV INVOCATION_DIR WRAPPER_DIR
export LSF_PROJECT LSF_QUEUE_DEFAULT LSF_QUEUE_LARGE_MEM
export LSF_MEM_DEFAULT_MB LSF_CORES_DEFAULT
export HG19_CHROM_SIZES HG19_FASTA HG19_BLACKLIST HOMER_PREPARSED_DIR
export MOTIF_DIR BCL11A_MOTIF_HOMER BCL11A_MOTIF_MEME
export GATA1_MOTIF_HOMER GATA1_MOTIF_MEME
export NFYA_MOTIF_HOMER NFYA_MOTIF_MEME
# NOTE: bash arrays cannot be exported to child processes — an exported
# BIN_SIZES array arrives UNSET in every child. Serialize to a space-separated
# string. Consumers read BIN_SIZES_STR:
#   bash : read -ra BIN_SIZES <<< "$BIN_SIZES_STR"   (or: for b in $BIN_SIZES_STR)
#   py   : os.environ["BIN_SIZES_STR"].split()
export FIMO_THRESHOLD PROMOTER_WINDOW PERMUTATION_N
export DEEPTOOLS_VERSION BEDTOOLS_VERSION HOMER_VERSION MEME_VERSION PYTHON_VERSION R_VERSION
export BCL11A_MOTIF_MEME GATA1_MOTIF_MEME NFYA_MOTIF_MEME
export GROUND_TRUTH_THRESH HBG_TARGET_BED
export BIN_SIZES_STR="${BIN_SIZES[*]}"

log_info "========================================================"
log_info "WT Analysis Pipeline — Chapter 3"
log_info "Run ID   : ${RUN_ID}"
log_info "Run dir  : ${RUN_DIR}"
log_info "LSF mode : ${LSF_MODE}"
log_info "Verbose  : ${VERBOSE}"
log_info "Debug    : ${DEBUG_MODE}"
log_info "Samples  : ${SAMPLES_TSV}"
[[ -n "${RERUN_DIR:-}" ]] && log_info "Rerun dir: ${RERUN_DIR}"
[[ -n "$SINGLE_STEP" ]] && log_info "Single step: ${SINGLE_STEP}"
log_info "========================================================"

# ---------------------------------------------------------------------------
# Validate single-step name if given
# ---------------------------------------------------------------------------
if [[ -n "$SINGLE_STEP" ]]; then
    valid_steps="$(get_all_steps)"
    if ! echo "$valid_steps" | tr ' ' '\n' | grep -qx "$SINGLE_STEP"; then
        log_error "Unknown step name: '${SINGLE_STEP}'"
        log_error "Valid steps: $(get_all_steps)"
        exit 1
    fi
fi

# ---------------------------------------------------------------------------
# run_step <step_name> <script> [submit_job_overrides...]
#
# Wraps state tracking, logging, error handling, and --debug skip logic
# around a single submit_job call.
# ---------------------------------------------------------------------------
run_step() {
    local step="$1"
    local script="${SCRIPTS_DIR}/$2"
    shift 2
    local overrides=("$@")

    # HATKit v1.0: figure scripts live in the private plots repo (HATKIT_PLOTS_DIR).
    if [[ ! -f "$script" ]] && hatkit_is_plot_script "$script"; then
        if hatkit_resolve_plot "${SCRIPTS_DIR}" "$script"; then
            script="${HATKIT_RESOLVED}"
        else
            log_warn "Skipping step '${step}': $(basename "$script") is in the private plots repo (set HATKIT_PLOTS_DIR)"
            state_update "$step" "SKIPPED" "plotting script not installed"
            log_step_end "$step" "SKIPPED"
            return 0
        fi
    fi

    # In --rerun-dir mode, skip steps that already succeeded
    if [[ -n "${RERUN_DIR:-}" ]]; then
        local current_status
        current_status="$(python3 -c "
import json
with open('${RUN_DIR}/pipeline_state.json') as f:
    s = json.load(f)
print(s['steps'].get('${step}', {}).get('status', 'PENDING'))
")"
        if [[ "$current_status" == "SUCCESS" ]]; then
            log_info "Skipping step '${step}': already SUCCESS in previous run"
            return 0
        fi
    fi

    # In --debug mode, check if all dependencies succeeded; if not, SKIP.
    if [[ "$DEBUG_MODE" == "true" ]]; then
        local deps
        deps="$(get_step_deps "$step")"
        for dep in $deps; do
            local dep_status
            dep_status="$(python3 -c "
import json
with open('${RUN_DIR}/pipeline_state.json') as f:
    s = json.load(f)
print(s['steps'].get('${dep}', {}).get('status', 'PENDING'))
")"
            if [[ "$dep_status" == "FAILED" ]]; then
                log_warn "Skipping step '${step}': dependency '${dep}' FAILED"
                state_update "$step" "SKIPPED" "Dependency '${dep}' failed"
                log_step_end "$step" "SKIPPED"
                return 0
            fi
        done
    fi

    log_step_start "$step"
    state_update "$step" "RUNNING"

    # Pass RUN_DIR and config path as env vars for each script
    if submit_job "$step" "$script" "${overrides[@]}"; then
        state_update "$step" "SUCCESS"
        log_step_end "$step" "SUCCESS"
        return 0
    else
        local exit_code=$?
        state_update "$step" "FAILED" "Non-zero exit from submit_job (code: ${exit_code})"
        log_step_end "$step" "FAILED"

        if [[ "$DEBUG_MODE" == "true" ]]; then
            log_warn "DEBUG mode: continuing despite failure in step '${step}'"
            return 0   # don't propagate; outer loop continues
        else
            log_error "Step '${step}' failed. Aborting pipeline."
            state_finalize "FAILED"
            exit $exit_code
        fi
    fi
}

# ---------------------------------------------------------------------------
# Main execution logic
# ---------------------------------------------------------------------------

if [[ -n "$SINGLE_STEP" ]]; then
    # Single-step mode
    case "$SINGLE_STEP" in
        sample_qc)
            run_step sample_qc 14_sample_qc.sh mem=16000 cores=8 ;;
        canonical_peaks)
            run_step canonical_peaks 00b_canonical_peaks.sh ;;
        selfmotif_qc)
            run_step selfmotif_qc 00c_selfmotif_qc.sh ;;
        peak_annotation)
            run_step peak_annotation 01_peak_annotation.sh ;;
        signal_at_peaks)
            run_step signal_at_peaks 02_signal_at_peaks.sh mem=32000 cores=8 ;;
        metaplots)
            run_step metaplots 03_metaplots_heatmaps.sh mem=32000 cores=8 ;;
        cooccupancy)
            run_step cooccupancy 04_cooccupancy_intersections.sh ;;
        subclass_accessibility)
            run_step subclass_accessibility 05_subclass_accessibility.sh mem=32000 cores=8 ;;
        anchor_heatmap)
            run_step anchor_heatmap 05b_anchor_heatmap.sh mem=32000 cores=8 ;;
        annotation_summary)
            run_step annotation_summary 15_annotation_summary.py ;;
        permutation)
            run_step permutation 05_permutation_test.R ;;
        motif_enrichment)
            run_step motif_enrichment 06_motif_enrichment.sh ;;
        motif_scanning)
            run_step motif_scanning 07_motif_scanning.sh mem=16000 queue="${LSF_QUEUE_LARGE_MEM:-large_mem}" ;;
        arm2_motif_funnel)
            run_step arm2_motif_funnel 07b_arm2_motif_funnel.sh ;;
        motif_density)
            run_step motif_density 08_motif_density.py ;;
        motif_centered)
            run_step motif_centered 09_motif_centered_signal.sh mem=16000 ;;
        occupancy_distribution)
            run_step occupancy_distribution 10_bcl11a_occupancy_distribution.py ;;
        motif_autonomy)
            run_step motif_autonomy 16_motif_autonomy.py ;;
        bins)
            run_step bins 11_genome_bins.sh mem=32000 cores=8 queue="${LSF_QUEUE_LARGE_MEM:-large_mem}" ;;
        bin_analyses)
            run_step bin_analyses 12_bin_analyses.py ;;
        figures)
            run_step figures 13_plotting.py mem=16000 ;;
    esac

else
    # Full pipeline (default) or debug run
    run_step sample_qc             14_sample_qc.sh             mem=16000 cores=8
    run_step canonical_peaks       00b_canonical_peaks.sh
    run_step selfmotif_qc          00c_selfmotif_qc.sh
    run_step peak_annotation       01_peak_annotation.sh
    run_step signal_at_peaks       02_signal_at_peaks.sh       mem=32000 cores=8
    run_step metaplots             03_metaplots_heatmaps.sh    mem=32000 cores=8
    run_step cooccupancy           04_cooccupancy_intersections.sh
    run_step subclass_accessibility 05_subclass_accessibility.sh mem=32000 cores=8
    run_step anchor_heatmap        05b_anchor_heatmap.sh mem=32000 cores=8
    run_step annotation_summary    15_annotation_summary.py
    run_step permutation           05_permutation_test.R
    run_step motif_enrichment      06_motif_enrichment.sh
    run_step motif_scanning        07_motif_scanning.sh        mem=16000 queue="${LSF_QUEUE_LARGE_MEM:-large_mem}"
    run_step arm2_motif_funnel     07b_arm2_motif_funnel.sh
    run_step motif_density         08_motif_density.py
    run_step motif_centered        09_motif_centered_signal.sh mem=16000
    run_step occupancy_distribution 10_bcl11a_occupancy_distribution.py
    run_step motif_autonomy        16_motif_autonomy.py
    run_step bins                  11_genome_bins.sh            mem=32000 cores=8 queue="${LSF_QUEUE_LARGE_MEM:-large_mem}"
    run_step bin_analyses          12_bin_analyses.py
    run_step figures               13_plotting.py              mem=16000
fi

# ---------------------------------------------------------------------------
# Finalize
# ---------------------------------------------------------------------------
if [[ "$DEBUG_MODE" == "true" ]]; then
    state_finalize "COMPLETED_WITH_ERRORS"
    state_summary
else
    state_finalize "SUCCESS"
    log_info "Pipeline complete. Outputs in: ${RUN_DIR}"
fi
