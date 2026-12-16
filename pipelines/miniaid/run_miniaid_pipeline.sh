#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — figure steps run from the private plots repo or are SKIPPED
# =============================================================================
# run_miniaid_pipeline.sh
# BCL11A-miniAID Chapter 5 — Analysis Pipeline Wrapper
#
# Usage:
#   ./pipeline/run_miniaid_pipeline.sh [OPTIONS]
#
# Options:
#   --step <name>             Run only the named step (validated against list)
#   --rerun-dir <path|latest> Resume a previous run (skips SUCCESS steps)
#   --force                   Re-run steps even if state says SUCCESS
#                             (use with --rerun-dir --step to redo one panel)
#   --local                   Run steps directly (bypass LSF bsub)
#   --debug                   Continue-on-error + state summary on exit
#   --dry-run                 Print what would run; do not execute, do not
#                             write pipeline state
#   --list-steps              Print the step names and exit
#   -v, --verbose             Increase log verbosity
#
# Run directories are created in the working directory where the script
# is called from, not in the pipeline directory itself.
#
# ── CHANGES (2026-07-16) ─────────────────────────────────────────────────────
#  1. RNA_DIR is no longer hardcoded. It was an absolute cluster path that
#     bypassed DATA_DIR entirely — rewriting every path in pipeline.config to
#     a test tree still sent step 08 to the real filesystem. Now ${DATA_DIR}/RNA,
#     and the matrix itself is RNA_TPM_MATRIX in the config.
#  2. Step 04 is NO LONGER BYPASSED. The old symlink block pointed
#     <assay>_consensus.bed at the TREATED bed while step 04's own header
#     defines it as untreated ∩ treated, never produced <assay>_union.bed (so
#     step 05's union block silently no-opped), and created dangling symlinks
#     without complaint when a source was missing. Step 04 now derives the
#     cross-condition and union sets from the prebuilt per-condition beds, and
#     CONSENSUS_MODE selects which becomes <assay>_consensus.bed.
#  3. Ch5 no longer touches the KO system at all. DESEQ2_KO51_RNA /
#     DESEQ2_KO56_RNA were defined in the config, commented "for RNA overlap in
#     step 16", and never resolved, exported, or passed — so the Fig 2
#     KO-overlap panel had no inputs and never ran. Rather than wire it up, the
#     panel and the KO config block are removed: miniAID-vs-KO is a
#     cross-universe join between two pipelines' peak sets, and Ch7 already
#     does that comparison on a master universe as a pure consumer of frozen
#     artifacts. Doing it here as well would put two different numbers for the
#     same claim into one dissertation, computed on the biased universe.
#     Step 09's KO arms are removed for the same reason. WT stays: it is not a
#     comparison in Ch5, it is the coordinate framework the subclasses live in.
#  4. --dry-run no longer writes pipeline_state.json. It used to mark all 22
#     steps SUCCESS, so a later --rerun-dir latest skipped the entire pipeline.
#     Dry-run output also now reaches the terminal instead of the step log.
#  5. Added --force. Previously --rerun-dir latest --step fig_motif on a
#     SUCCESS step returned SKIPPED, so re-rendering one figure in place was
#     impossible without hand-editing the state JSON.
#  6. Run directories are now collision-proof. Second-resolution timestamps
#     meant back-to-back --step invocations silently shared or split a run
#     directory depending on when the second ticked.
#  7. --step now validates against the step list. A typo ran nothing, reported
#     "Pipeline complete", and exited 0. --step with no value died with a raw
#     "$2: unbound variable".
#  8. Removed the MOTIF_*_HOMER exports (three names defined nowhere).
#  9. Prebuilt consensus inputs are require_file'd up front.
# 10. Step 22 now receives --frip-tsv / --peak-counts-tsv when configured.
#
# Step list:
#   01  merge_bigwigs
#   02  bin_signal
#   03  replicate_qc
#   04  peak_consensus          (derives from prebuilt per-condition beds)
#   05  peak_annotation
#   06  signal_at_peaks
#   07  atac_pca
#   08  rna_pca
#   09  cross_condition_atac
#   10  cooccupancy
#   11  atac_subclass_signal
#   12  gata1_subclass_signal
#   13  nfya_subclass_signal
#   14  motif_enrichment
#   15  fimo_scan
#   16  rna_figures
#   17  atac_figures
#   18  gata1_figures
#   19  nfya_figures
#   20  motif_logic_figures
#   21  fig_motif
#   22  fig_qc
#   23  distance_regression
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_SCRIPTS="${SCRIPT_DIR}/scripts"
CONFIG_DIR="${SCRIPT_DIR}/config"
CALL_DIR="${PWD}"   # directory where the user invoked the script

source "${PIPELINE_SCRIPTS}/utils.sh"

# ── Load pipeline config ──────────────────────────────────────────────────────
CONFIG_FILE="${CONFIG_DIR}/pipeline.config"
[[ ! -f "${CONFIG_FILE}" ]] && { echo "ERROR: pipeline.config not found: ${CONFIG_FILE}" >&2; exit 1; }
# shellcheck source=/dev/null
source "${CONFIG_FILE}"

# module purge AFTER config load, and re-establish python immediately: the
# wrapper's own state machine is python3-based, and a purge that drops the
# system python3 used to kill state_init with no useful message.
module purge &>/dev/null || true
if [[ -n "${PYTHON_MODULE:-}" ]]; then
    module load "${PYTHON_MODULE}" 2>/dev/null || true
fi
if ! command -v python3 &>/dev/null; then
    echo "ERROR: python3 unavailable after 'module purge'. The wrapper needs it" >&2
    echo "       for pipeline_state.json. Set PYTHON_MODULE in pipeline.config." >&2
    exit 1
fi

SAMPLES_TSV="${CONFIG_DIR}/samples.tsv"
require_file "${SAMPLES_TSV}" "samples.tsv"

# ── Validate required config vars ─────────────────────────────────────────────
for var in DATA_DIR WT_DATA_DIR DEEPTOOLS_BIN; do
    if [[ -z "${!var:-}" ]]; then
        log_error "Required config variable not set: ${var} (edit config/pipeline.config)"
        exit 1
    fi
done
require_dir "${DATA_DIR}"    "DATA_DIR"
require_dir "${WT_DATA_DIR}" "WT_DATA_DIR"

case "${CONSENSUS_MODE:-treated}" in
    treated|intersection|union) ;;
    *) log_error "CONSENSUS_MODE must be treated|intersection|union (got: ${CONSENSUS_MODE:-})"; exit 1 ;;
esac
for _pv in PVAL_MODE_ATAC PVAL_MODE_GATA1 PVAL_MODE_NFYA PVAL_MODE_ATAC_XASSAY; do
    case "${!_pv:-}" in
        nominal|fdr) ;;
        *) log_error "${_pv} must be nominal|fdr (got: ${!_pv:-<unset>})"; exit 1 ;;
    esac
done

# ── Resolve relative paths ────────────────────────────────────────────────────
_resolve()    { if [[ "$1" = /* ]]; then echo "$1"; else echo "${DATA_DIR}/$1"; fi; }
_resolve_wt() { if [[ "$1" = /* ]]; then echo "$1"; else echo "${WT_DATA_DIR}/$1"; fi; }
_resolve_ko() { if [[ "$1" = /* ]]; then echo "$1"; else echo "${KO_DATA_DIR}/$1"; fi; }

DESEQ2_ATAC="$(_resolve "${DESEQ2_ATAC}")"
DESEQ2_GATA1="$(_resolve "${DESEQ2_GATA1}")"
DESEQ2_NFYA="$(_resolve "${DESEQ2_NFYA}")"
DESEQ2_RNA="$(_resolve "${DESEQ2_RNA}")"
RNA_TPM_MATRIX="$(_resolve "${RNA_TPM_MATRIX}")"
if [[ -n "${HATKIT_ATAC_UP:-}" ]]; then
    HATKIT_ATAC_UP="$(_resolve "${HATKIT_ATAC_UP}")"
fi

# Item 2: unfiltered GATA1 DESeq2 (relative to DATA_DIR, like DESEQ2_GATA1).
if [[ -n "${DESEQ2_GATA1_UNFILTERED:-}" ]]; then
    DESEQ2_GATA1_UNFILTERED="$(_resolve "${DESEQ2_GATA1_UNFILTERED}")"
fi
# Item 5: KO gained-ATAC up sets (relative to KO_DATA_DIR).
if [[ -n "${KO51_ATAC_UP:-}" ]]; then
    KO51_ATAC_UP="$(_resolve_ko "${KO51_ATAC_UP}")"
    KO56_ATAC_UP="$(_resolve_ko "${KO56_ATAC_UP}")"
fi

ATAC_CONSENSUS_UNTREATED="$(_resolve "${ATAC_CONSENSUS_UNTREATED}")"
ATAC_CONSENSUS_TREATED="$(_resolve "${ATAC_CONSENSUS_TREATED}")"
GATA1_CONSENSUS_UNTREATED="$(_resolve "${GATA1_CONSENSUS_UNTREATED}")"
GATA1_CONSENSUS_TREATED="$(_resolve "${GATA1_CONSENSUS_TREATED}")"
NFY_CONSENSUS_UNTREATED="$(_resolve "${NFY_CONSENSUS_UNTREATED}")"
NFY_CONSENSUS_TREATED="$(_resolve "${NFY_CONSENSUS_TREATED}")"

# WT merged bigWigs — now via _resolve_wt for absolute-path tolerance
WT_ATAC_MERGED_BW="$(_resolve_wt "${WT_ATAC_MERGED_BW}")"
WT_GATA1_MERGED_BW="$(_resolve_wt "${WT_GATA1_MERGED_BW}")"
WT_NFY_MERGED_BW="$(_resolve_wt "${WT_NFY_MERGED_BW}")"
WT_BCL11A_BW_REP1="$(_resolve_wt "${WT_BCL11A_BW_REP1}")"
WT_BCL11A_BW_REP2="$(_resolve_wt "${WT_BCL11A_BW_REP2}")"
WT_BCL11A_MERGED_BW="$(_resolve_wt "${WT_BCL11A_MERGED_BW}")"

WT_ATAC_CONSENSUS="$(_resolve_wt "${WT_ATAC_CONSENSUS}")"
WT_BCL11A_CONSENSUS="$(_resolve_wt "${WT_BCL11A_CONSENSUS}")"
WT_GATA1_CONSENSUS="$(_resolve_wt "${WT_GATA1_CONSENSUS}")"
WT_NFY_CONSENSUS="$(_resolve_wt "${WT_NFY_CONSENSUS}")"

WT_SUBCLASS_FULL_DIR="$(_resolve_wt "${WT_SUBCLASS_DIR}")"
if [[ -n "${WT_SUBCLASS_BG_DIR:-}" ]]; then
    WT_SUBCLASS_BG_DIR="$(_resolve_wt "${WT_SUBCLASS_BG_DIR}")"
fi
RNA_DIR="${DATA_DIR}/RNA"

# Optional QC inputs
[[ -n "${FRIP_TSV:-}"        ]] && FRIP_TSV="$(_resolve "${FRIP_TSV}")"
[[ -n "${PEAK_COUNTS_TSV:-}" ]] && PEAK_COUNTS_TSV="$(_resolve "${PEAK_COUNTS_TSV}")"

# ── Fail fast on required inputs ──────────────────────────────────────────────
# The old wrapper ln -sf'd these without checking. ln -sf succeeds on a missing
# source, so a typo produced a dangling symlink, a cheerful "BYPASSED" log line,
# and an opaque failure several steps later.
require_file "${ATAC_CONSENSUS_UNTREATED}"  "ATAC untreated consensus"
require_file "${ATAC_CONSENSUS_TREATED}"    "ATAC treated consensus"
require_file "${GATA1_CONSENSUS_UNTREATED}" "GATA1 untreated consensus"
require_file "${GATA1_CONSENSUS_TREATED}"   "GATA1 treated consensus"
require_file "${NFY_CONSENSUS_UNTREATED}"   "NFY untreated consensus"
require_file "${NFY_CONSENSUS_TREATED}"     "NFY treated consensus"
require_file "${GENOME_SIZE_FILE}" "genome sizes"
require_file "${GENOME_FASTA}"     "genome FASTA"
require_dir  "${WT_SUBCLASS_FULL_DIR}" "WT subclass directory"

export DATA_DIR WT_DATA_DIR RNA_DIR
export GENOME GENOME_SIZE_FILE GENOME_FASTA BLACKLIST_BED

# Resolve a NON-conda bedtools once, here, so the python steps (04b, and any
# other that shells out to bedtools) inherit it via BEDTOOLS_BIN and do not
# fall through to a conda bedtools with a GLIBCXX mismatch. The bash steps
# still load the module themselves; this is belt-and-braces for python.
if module load "${BEDTOOLS_MODULE:-bedtools/2.31.0}" 2>/dev/null; then
    _bt="$(command -v bedtools 2>/dev/null || true)"
    case "${_bt}" in
        *conda*|*miniconda*|*anaconda*) _bt="" ;;
    esac
    if [[ -n "${_bt}" ]]; then
        export BEDTOOLS_BIN="${_bt}"
        log_info "bedtools (module, non-conda): ${_bt}"
    else
        log_warn "bedtools module loaded but resolved to a conda path or none; python steps will search PATH"
    fi
else
    log_warn "Could not module load ${BEDTOOLS_MODULE:-bedtools/2.31.0}; python steps will search PATH for a non-conda bedtools"
fi
export MOTIF_DIR MOTIF_BCL11A_MEME MOTIF_GATA1_MEME MOTIF_NFYA_MEME
export DESEQ2_ATAC DESEQ2_GATA1 DESEQ2_NFYA DESEQ2_RNA RNA_TPM_MATRIX
export GATA1_LFC_SIGN
export LFC_THRESH PVAL_THRESH RNA_LFC_THRESH RNA_PVAL_THRESH
export PVAL_MODE_ATAC PVAL_MODE_GATA1 PVAL_MODE_NFYA PVAL_MODE_ATAC_XASSAY
export EXPECTED_GAINED_ATAC EXPECTED_GAINED_TOLERANCE HATKIT_ATAC_UP
export HOMER_TSS_DIST HOMER_GENOME HOMER_MOTIF_SIZE FIMO_THRESH
export MATRIX_UPSTREAM MATRIX_DOWNSTREAM MATRIX_BINSIZE
export BIN_SIZES QC_BIN_SIZES
export DEEPTOOLS_BIN DEEPTOOLS_MODULE BEDTOOLS_MODULE HOMER_MODULE
export SAMTOOLS_MODULE R_MODULE MEME_MODULE PYTHON_MODULE PYTHON_BIN
export LSF_PROJECT LSF_QUEUE_DEFAULT LSF_QUEUE_HEAVY
export LSF_MEM_DEFAULT LSF_MEM_HEAVY LSF_CORES_DEFAULT LSF_CORES_HEAVY
export SAMPLES_TSV PIPELINE_SCRIPTS CONFIG_FILE
export CONSENSUS_MODE
export ATAC_CONSENSUS_UNTREATED ATAC_CONSENSUS_TREATED
export GATA1_CONSENSUS_UNTREATED GATA1_CONSENSUS_TREATED
export NFY_CONSENSUS_UNTREATED NFY_CONSENSUS_TREATED
export WT_ATAC_MERGED_BW WT_GATA1_MERGED_BW WT_NFY_MERGED_BW
export WT_BCL11A_BW_REP1 WT_BCL11A_BW_REP2 WT_BCL11A_MERGED_BW
export WT_ATAC_CONSENSUS WT_BCL11A_CONSENSUS WT_GATA1_CONSENSUS WT_NFY_CONSENSUS
export WT_SUBCLASS_FULL_DIR WT_SUBCLASS_BG_DIR SUBCLASS_SCHEME CONTIG_FILTER

# ── Step registry ─────────────────────────────────────────────────────────────
ALL_STEPS=(
    merge_bigwigs bin_signal replicate_qc
    peak_consensus peak_annotation signal_at_peaks
    atac_pca rna_pca
    cross_condition_atac cooccupancy
    annotate_gained gata1_fdr_summary
    atac_subclass_signal gata1_subclass_signal nfya_subclass_signal
    motif_enrichment fimo_scan
    rna_figures atac_figures gata1_figures nfya_figures
    motif_logic_figures fig_motif fig_qc
    distance_regression
    ko_miniaid_cross
    ch5_category_figures
)

get_step_dir() {
    case "$1" in
        merge_bigwigs)         echo "01_merge_bigwigs"         ;;
        bin_signal)            echo "02_bin_signal"            ;;
        replicate_qc)          echo "03_replicate_qc"          ;;
        peak_consensus)        echo "04_peak_consensus"        ;;
        peak_annotation)       echo "05_peak_annotation"       ;;
        signal_at_peaks)       echo "06_signal_at_peaks"       ;;
        atac_pca)              echo "07_atac_pca"              ;;
        rna_pca)               echo "08_rna_pca"               ;;
        cross_condition_atac)  echo "09_cross_condition_atac"  ;;
        cooccupancy)           echo "10_cooccupancy"           ;;
        annotate_gained)       echo "10b_annotate_gained"      ;;
        gata1_fdr_summary)     echo "10c_gata1_fdr_summary"    ;;
        atac_subclass_signal)  echo "11_atac_subclass_signal"  ;;
        gata1_subclass_signal) echo "12_gata1_subclass_signal" ;;
        nfya_subclass_signal)  echo "13_nfya_subclass_signal"  ;;
        motif_enrichment)      echo "14_motif_enrichment"      ;;
        fimo_scan)             echo "15_fimo_scan"             ;;
        rna_figures)           echo "16_rna_figures"           ;;
        atac_figures)          echo "17_atac_figures"          ;;
        gata1_figures)         echo "18_gata1_figures"         ;;
        nfya_figures)          echo "19_nfya_figures"          ;;
        motif_logic_figures)   echo "20_motif_logic_figures"   ;;
        fig_motif)             echo "21_fig_motif"             ;;
        fig_qc)                echo "22_fig_qc"                ;;
        distance_regression)   echo "23_distance_regression"   ;;
        ko_miniaid_cross)      echo "24_ko_miniaid_cross"       ;;
        ch5_category_figures)  echo "25_ch5_category_figures"   ;;
        *) echo "UNKNOWN_STEP_$1" ;;
    esac
}

# ── Parse CLI args ────────────────────────────────────────────────────────────
STEP_FILTER=""
RERUN_DIR=""
LOCAL_MODE=false
DEBUG_MODE=false
DRY_RUN=false
FORCE_MODE=false
VERBOSE=false

_need_val() {
    # $1 = flag name, $2 = next argv element (may be unset)
    if [[ -z "${2:-}" || "${2:-}" == --* ]]; then
        log_error "Option ${1} requires a value"
        exit 1
    fi
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --step)       _need_val "$1" "${2:-}"; STEP_FILTER="$2"; shift 2 ;;
        --rerun-dir)  _need_val "$1" "${2:-}"; RERUN_DIR="$2";   shift 2 ;;
        --local)      LOCAL_MODE=true;  shift ;;
        --debug)      DEBUG_MODE=true;  VERBOSE=true; shift ;;
        --dry-run)    DRY_RUN=true;     shift ;;
        --force)      FORCE_MODE=true;  shift ;;
        --list-steps) printf '%s\n' "${ALL_STEPS[@]}"; exit 0 ;;
        -v|--verbose) VERBOSE=true;     shift ;;
        -h|--help)    sed -n '2,40p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) log_error "Unknown option: $1"; exit 1 ;;
    esac
done

# Validate --step against the registry. A typo used to run nothing, print
# "Pipeline complete", and exit 0.
if [[ -n "${STEP_FILTER}" ]]; then
    _found=false
    for _s in "${ALL_STEPS[@]}"; do
        [[ "${_s}" == "${STEP_FILTER}" ]] && { _found=true; break; }
    done
    if [[ "${_found}" != "true" ]]; then
        log_error "Unknown step: ${STEP_FILTER}"
        log_error "Valid steps: ${ALL_STEPS[*]}"
        exit 1
    fi
fi

if [[ "${FORCE_MODE}" == "true" && -z "${RERUN_DIR}" ]]; then
    log_warn "--force without --rerun-dir has no effect (a fresh run has no SUCCESS state to override)"
fi

# ── Resolve run directory ─────────────────────────────────────────────────────
_DATETIME_GLOB="miniaid_analysis_[0-9][0-9][0-9][0-9]-[0-9][0-9]-[0-9][0-9]_[0-9][0-9][0-9][0-9][0-9][0-9]*"

if [[ -n "${RERUN_DIR}" ]]; then
    if [[ "${RERUN_DIR}" == "latest" ]]; then
        RUN_DIR="$(ls -d "${CALL_DIR}"/${_DATETIME_GLOB} 2>/dev/null | sort | tail -1 || true)"
        if [[ -z "${RUN_DIR}" ]]; then
            log_error "No miniaid_analysis_YYYY-MM-DD_HHMMSS directory found in ${CALL_DIR}"
            exit 1
        fi
    else
        RUN_DIR="${RERUN_DIR}"
        if [[ ! -d "${RUN_DIR}" ]]; then
            log_error "Rerun dir not found: ${RUN_DIR}"
            exit 1
        fi
    fi
    RERUN_MODE=true
    log_info "Rerun mode: ${RUN_DIR}"
else
    # Collision-proof: second-resolution timestamps meant two invocations in
    # the same second silently shared a run directory and merged state, and a
    # --step loop split across a second boundary produced two half-populated
    # directories with downstream steps pointing at empty inputs.
    _base="${CALL_DIR}/miniaid_analysis_$(date +%Y-%m-%d_%H%M%S)"
    RUN_DIR="${_base}"
    _n=1
    while [[ -e "${RUN_DIR}" ]]; do
        _n=$((_n + 1))
        RUN_DIR="${_base}_${_n}"
    done
    # A dry run must leave NOTHING behind: an empty dated directory would be
    # picked up by the --rerun-dir latest glob and resolve to a run that never
    # happened.
    if [[ "${DRY_RUN}" != "true" ]]; then
        mkdir -p "${RUN_DIR}/logs/lsf"
    fi
    RERUN_MODE=false
fi

export RUN_DIR

# One collapse per RUN, shared by every subclass-consuming step. Defined here
# and not in the export block above, because RUN_DIR does not exist yet at that
# point and `set -u` is doing its job.
WT_SUBCLASS_CACHE_DIR="${RUN_DIR}/_collapsed_subclasses"
export WT_SUBCLASS_CACHE_DIR

STATE_FILE="${RUN_DIR}/pipeline_state.json"
export STATE_FILE
if [[ "${DRY_RUN}" != "true" ]]; then
    PIPELINE_LOG_FILE="${RUN_DIR}/run.log"
    export PIPELINE_LOG_FILE
fi

log_info "Run directory:  ${RUN_DIR}"
log_info "Config:         ${CONFIG_FILE}"
log_info "Samples:        ${SAMPLES_TSV}"
log_info "CONSENSUS_MODE: ${CONSENSUS_MODE}  (defines <assay>_consensus.bed)"
log_info "PVAL_MODE:      ATAC=${PVAL_MODE_ATAC}  GATA1=${PVAL_MODE_GATA1}  NFYA=${PVAL_MODE_NFYA}  ATACxAssay=${PVAL_MODE_ATAC_XASSAY}"
if [[ -n "${EXPECTED_GAINED_ATAC:-}" ]]; then
    log_info "LFC sign guard: expecting ~${EXPECTED_GAINED_ATAC} gained ATAC peaks"
else
    log_warn "EXPECTED_GAINED_ATAC unset — LFC sign will be logged but not asserted"
fi
[[ "${DRY_RUN}" == "true" ]] && log_warn "DRY RUN — no commands executed, no state written"

# ── Pipeline state JSON ───────────────────────────────────────────────────────
state_init() {
    [[ "${DRY_RUN}" == "true" ]] && return 0
    STEPS_JSON="$(printf '%s\n' "${ALL_STEPS[@]}" | while read -r s; do
        echo "${s}:$(get_step_dir "${s}")"
    done)"
    export STEPS_JSON
python3 - <<'PYEOF'
import json, datetime, os, sys

state_file = os.environ["STATE_FILE"]
run_dir    = os.environ["RUN_DIR"]

steps_and_dirs = {}
for line in os.environ["STEPS_JSON"].strip().split("\n"):
    step, sdir = line.split(":", 1)
    steps_and_dirs[step] = sdir

def blank(sdir):
    return {"status": "PENDING", "outdir": os.path.join(run_dir, sdir),
            "start_time": None, "end_time": None, "duration_s": None,
            "error": None}

if os.path.exists(state_file):
    with open(state_file) as f:
        state = json.load(f)
    for step, sdir in steps_and_dirs.items():
        state["steps"].setdefault(step, blank(sdir))
    print(f"Loaded existing state ({len(state['steps'])} steps)", file=sys.stderr)
else:
    state = {
        "run_id":     os.path.basename(run_dir),
        "start_time": datetime.datetime.now().isoformat(),
        "config":     os.environ.get("CONFIG_FILE", ""),
        "steps":      {s: blank(d) for s, d in steps_and_dirs.items()},
    }
    print(f"Initialized new state ({len(state['steps'])} steps)", file=sys.stderr)

with open(state_file, "w") as f:
    json.dump(state, f, indent=2)
PYEOF
}

state_set() {
    [[ "${DRY_RUN}" == "true" ]] && return 0
    local step="$1" status="$2" error="${3:-}"
    STATE_STEP="${step}" STATE_STATUS="${status}" STATE_ERROR="${error}" \
python3 - <<'PYEOF'
import json, datetime, os
state_file = os.environ["STATE_FILE"]
step   = os.environ["STATE_STEP"]
status = os.environ["STATE_STATUS"]
error  = os.environ.get("STATE_ERROR", "")
with open(state_file) as f:
    state = json.load(f)
now   = datetime.datetime.now().isoformat()
entry = state["steps"].setdefault(step, {})
entry["status"] = status
if status == "RUNNING":
    entry["start_time"] = now
    entry["error"] = None
elif status in ("SUCCESS", "FAILED", "SKIPPED"):
    entry["end_time"] = now
    start = entry.get("start_time")
    if start:
        try:
            delta = (datetime.datetime.fromisoformat(now)
                     - datetime.datetime.fromisoformat(start))
            entry["duration_s"] = int(delta.total_seconds())
        except Exception:
            pass
if error:
    entry["error"] = error
with open(state_file, "w") as f:
    json.dump(state, f, indent=2)
PYEOF
}

state_get() {
    [[ "${DRY_RUN}" == "true" ]] && { echo "PENDING"; return 0; }
    STATE_STEP="$1" python3 -c "
import json, os
with open(os.environ['STATE_FILE']) as f: s = json.load(f)
print(s['steps'].get(os.environ['STATE_STEP'], {}).get('status', 'PENDING'))
"
}

state_duration() {
    STATE_STEP="$1" python3 -c "
import json, os
try:
    with open(os.environ['STATE_FILE']) as f: s = json.load(f)
    print(s['steps'].get(os.environ['STATE_STEP'], {}).get('duration_s', '?'))
except Exception:
    print('?')
" 2>/dev/null || echo '?'
}

state_summary() {
    [[ "${DRY_RUN}" == "true" ]] && return 0
python3 - <<'PYEOF'
import json, os
with open(os.environ["STATE_FILE"]) as f:
    state = json.load(f)
counts = {}
for step, info in state["steps"].items():
    st = info["status"]
    counts[st] = counts.get(st, 0) + 1
    if st == "FAILED":
        print(f"  FAILED: {step} — {info.get('error','')}")
print("Step summary: " + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))
PYEOF
}

# ── LSF/local job submission ──────────────────────────────────────────────────
submit_job() {
    local job_name="$1" log_prefix="$2" mem="${3:-${LSF_MEM_DEFAULT}}"
    local cores="${4:-${LSF_CORES_DEFAULT}}" queue="${5:-${LSF_QUEUE_DEFAULT}}"
    shift 5
    local cmd=("$@")

    if [[ "${DRY_RUN}" == "true" ]]; then
        log_info "  [dry-run] ${cmd[*]}"
        return 0
    fi
    if [[ "${LOCAL_MODE}" == "true" ]]; then
        log_info "  [local] ${cmd[*]}"
        "${cmd[@]}"
    else
        if [[ -z "${LSF_PROJECT:-}" ]]; then
            log_error "LSF_PROJECT not set in pipeline.config. Use --local to bypass LSF."
            exit 1
        fi
        bsub \
            -J  "${job_name}" \
            -P  "${LSF_PROJECT}" \
            -q  "${queue}" \
            -n  "${cores}" \
            -R  "rusage[mem=${mem}] span[hosts=1]" \
            -oo "${log_prefix}.lsf.out" \
            -eo "${log_prefix}.lsf.err" \
            -K  \
            "${cmd[@]}"
    fi
}

# ── Step runner ───────────────────────────────────────────────────────────────
run_step() {
    local step_name="$1" script="$2" description="$3"
    local mem="${4:-${LSF_MEM_DEFAULT}}"
    local cores="${5:-${LSF_CORES_DEFAULT}}"
    local queue="${6:-${LSF_QUEUE_DEFAULT}}"
    shift 6
    local extra_args=("$@")

    if [[ -n "${STEP_FILTER}" && "${STEP_FILTER}" != "${step_name}" ]]; then
        return 0
    fi

    if [[ "${RERUN_MODE}" == "true" && "${FORCE_MODE}" != "true" ]]; then
        local cur; cur="$(state_get "${step_name}")"
        if [[ "${cur}" == "SUCCESS" ]]; then
            log_step_end "${step_name}" "SKIPPED"
            return 0
        fi
    elif [[ "${RERUN_MODE}" == "true" && "${FORCE_MODE}" == "true" ]]; then
        log_info "  --force: re-running ${step_name} regardless of state"
    fi

    local step_dir; step_dir="$(get_step_dir "${step_name}")"
    local outdir="${RUN_DIR}/${step_dir}"
    local step_log="${RUN_DIR}/logs/step_${step_name}.log"
    local lsf_log="${RUN_DIR}/logs/lsf/${step_name}"

    # Truncate the step log at the start of each (re)run. Step logs used to be
    # opened with >> and append, so rerunning a step stacked the new run's
    # output onto every prior run's in one file — which repeatedly looked like
    # "two codepaths disagreeing" or "stale numbers" when it was really old-run
    # and new-run lines coexisting. One clean log per run is far easier to read.
    # (The pipeline-level run.log still accumulates across steps within a run.)
    if [[ "${DRY_RUN}" != "true" && -f "${step_log}" ]]; then
        local _prev_log="${RUN_DIR}/logs/prev/step_${step_name}.$(date +%Y%m%d_%H%M%S).log"
        mkdir -p "${RUN_DIR}/logs/prev"
        mv -f "${step_log}" "${_prev_log}" 2>/dev/null || true
    fi

    # Nothing is created during a dry run — not the step outdir, not the log
    # tree. Otherwise --dry-run leaves a dated directory behind that the
    # --rerun-dir latest glob resolves to.
    if [[ "${DRY_RUN}" != "true" ]]; then
        mkdir -p "${outdir}" "${RUN_DIR}/logs/lsf"
    fi

    log_step_start "${step_name}" "${description}"
    state_set "${step_name}" "RUNNING"

    local script_path="${PIPELINE_SCRIPTS}/${script}"
    # HATKit v1.0: figure scripts live in the private plots repo (HATKIT_PLOTS_DIR).
    if [[ ! -f "${script_path}" ]] && hatkit_is_plot_script "${script}"; then
        if hatkit_resolve_plot "${PIPELINE_SCRIPTS}" "${script}"; then
            script_path="${HATKIT_RESOLVED}"
        else
            log_warn "Skipping ${step_name}: ${script} is in the private plots repo (set HATKIT_PLOTS_DIR)"
            state_set "${step_name}" "SKIPPED" "plotting script not installed"
            log_step_end "${step_name}" "SKIPPED"
            return 0
        fi
    fi
    require_file "${script_path}" "script for step ${step_name}"

    local cmd=()
    if [[ "${script}" == *.py ]]; then
        cmd=(python3 "${script_path}")
    else
        cmd=(bash "${script_path}")
    fi
    if [[ ${#extra_args[@]} -gt 0 ]]; then
        cmd+=("${extra_args[@]}")
    fi

    local exit_code=0
    if [[ "${DRY_RUN}" == "true" ]]; then
        # Do not redirect: the whole point of --dry-run is to see the command.
        submit_job "miniaid_${step_name}" "${lsf_log}" \
                   "${mem}" "${cores}" "${queue}" "${cmd[@]}" || exit_code=$?
        log_step_end "${step_name}" "SKIPPED"
        return 0
    fi

    if submit_job \
        "miniaid_${step_name}" "${lsf_log}" \
        "${mem}" "${cores}" "${queue}" \
        "${cmd[@]}" >> "${step_log}" 2>&1; then
        state_set "${step_name}" "SUCCESS"
        log_step_end "${step_name}" "SUCCESS" "$(state_duration "${step_name}")"
    else
        exit_code=$?
        state_set "${step_name}" "FAILED" "exit code ${exit_code}"
        log_step_end "${step_name}" "FAILED"
        log_error "Step ${step_name} failed. Log: ${step_log}"
        [[ "${DEBUG_MODE}" != "true" ]] && exit "${exit_code}"
    fi
}

run_step_heavy() {
    local step_name="$1" script="$2" description="$3"
    shift 3
    run_step "${step_name}" "${script}" "${description}" \
        "${LSF_MEM_HEAVY:-32000}" "${LSF_CORES_HEAVY:-8}" "${LSF_QUEUE_HEAVY:-large_mem}" \
        "$@"
}

# ── Initialize state ──────────────────────────────────────────────────────────
state_init
log_info "Pipeline state: ${STATE_FILE}"

# ── Intermediate path shorthands ──────────────────────────────────────────────
MERGE_BW_ENV="${RUN_DIR}/01_merge_bigwigs/merged_bw_paths.env"
BIN_SIGNAL_DIR="${RUN_DIR}/02_bin_signal"
REPLICATE_QC_DIR="${RUN_DIR}/03_replicate_qc"
CONSENSUS_DIR="${RUN_DIR}/04_peak_consensus"
ANNOTATION_DIR="${RUN_DIR}/05_peak_annotation"
SIGNAL_DIR="${RUN_DIR}/06_signal_at_peaks"
COOCCUPANCY_DIR="${RUN_DIR}/10_cooccupancy"
ANNOTATE_GAINED_DIR="${RUN_DIR}/10b_annotate_gained"
GATA1_FDR_DIR="${RUN_DIR}/10c_gata1_fdr_summary"
KO_CROSS_DIR="${RUN_DIR}/24_ko_miniaid_cross"
CH5_CATFIG_DIR="${RUN_DIR}/25_ch5_category_figures"
SUBCLASS_SIGNAL_DIR="${RUN_DIR}/11_atac_subclass_signal"
FIMO_DIR="${RUN_DIR}/15_fimo_scan"
MOTIF_ENRICH_DIR="${RUN_DIR}/14_motif_enrichment"

# ── Run steps ─────────────────────────────────────────────────────────────────

# Step 01 — merge bigWigs
run_step merge_bigwigs 01_merge_bigwigs.sh \
    "Merge replicate bigWigs per assay/condition" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    "${DATA_DIR}" "${SAMPLES_TSV}" "${RUN_DIR}/01_merge_bigwigs"

# Step 02 — genome-wide bin signal matrices
run_step_heavy bin_signal 02_bin_signal.sh \
    "Genome-wide bin signal (${BIN_SIZES})" \
    "${DATA_DIR}" "${WT_DATA_DIR}" "${SAMPLES_TSV}" "${BIN_SIGNAL_DIR}"

# Step 03 — replicate QC
# Now passed --binsize for every size step 02 computed. Previously the wrapper
# passed none, step 03 defaulted to 1kb, and every 5kb matrix was dead output.
run_step replicate_qc 03_replicate_qc.py \
    "Replicate correlation heatmaps (${QC_BIN_SIZES})" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --bin-signal-dir "${BIN_SIGNAL_DIR}" \
    --binsize        "${QC_BINSIZE_PRIMARY:-1kb}" \
    --outdir         "${REPLICATE_QC_DIR}"
# TODO(rewrite 03): the script takes ONE --binsize and defaults to 1kb, so the
# 5kb matrices step 02 computes are still dead output. Fixing that needs 03
# rewritten to loop over QC_BIN_SIZES; passing --binsizes here before that
# happens just crashes argparse.

# Step 04 — consensus peaks (derived from prebuilt per-condition beds)
run_step peak_consensus 04_consensus_peaks.sh \
    "Derive cross-condition + union consensus (mode=${CONSENSUS_MODE})" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    "${CONSENSUS_DIR}" "${CONSENSUS_MODE}"

# Step 04b — build the WT subclass sets
# Ch5 used to consume a subclasses/ directory built elsewhere, which was stale
# and had no NF-YA-exclusive counterpart, so every consumer collapsed locally
# on each run. Both sets are now built here from the WT consensus peaks.
SUBCLASS_BUILD_DIR="${SUBCLASS_BUILD_DIR:-${RUN_DIR}/04b_build_subclasses}"
run_step build_subclasses 04b_build_subclasses.py \
    "Build WT subclass BEDs (8-class source + 4-class collapse)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --atac-consensus   "${WT_ATAC_CONSENSUS}" \
    --bcl11a-consensus "${WT_BCL11A_CONSENSUS}" \
    --gata1-consensus  "${WT_GATA1_CONSENSUS}" \
    --nfy-consensus    "${WT_NFY_CONSENSUS}" \
    --contig-filter    "${CONTIG_FILTER}" \
    --outdir           "${SUBCLASS_BUILD_DIR}"

# Everything downstream assigns against what 04b just built, not against the
# stale pre-existing directory. WT_SUBCLASS_BG_DIR being set means the
# consumers use the real collapse instead of rebuilding it locally.
WT_SUBCLASS_FULL_DIR="${SUBCLASS_BUILD_DIR}/subclasses"
WT_SUBCLASS_BG_DIR="${SUBCLASS_BUILD_DIR}/subclasses_bg"
export WT_SUBCLASS_FULL_DIR WT_SUBCLASS_BG_DIR

# Step 05 — peak annotation
run_step peak_annotation 05_peak_annotation.sh \
    "HOMER annotatePeaks on consensus peaks" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    "${CONSENSUS_DIR}" "${ANNOTATION_DIR}" "${GENOME}"

# Step 06 — signal at peaks
run_step_heavy signal_at_peaks 06_signal_at_peaks.sh \
    "multiBigwigSummary signal at consensus peaks" \
    "${DATA_DIR}" "${WT_DATA_DIR}" "${SAMPLES_TSV}" "${CONSENSUS_DIR}" "${SIGNAL_DIR}"

# Step 07 — ATAC PCA
# TODO(rewrite 07): add --log-transform. The ATAC signal matrix goes into
# StandardScaler as raw RPGC coverage while step 08 log2's the RNA matrix first
# — two panels of the same figure on different transforms. The flag does not
# exist yet, so passing it here crashes argparse.
run_step atac_pca 07_atac_pca.py \
    "ATAC-seq PCA (Fig 1)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --signal-matrix "${SIGNAL_DIR}/atac/atac_signal_at_peaks.tab" \
    --samples-tsv   "${SAMPLES_TSV}" \
    --outdir        "${RUN_DIR}/07_atac_pca"

# Step 08 — RNA PCA
run_step rna_pca 08_rna_pca.py \
    "RNA-seq PCA (Fig 1)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --vst-matrix  "${RNA_TPM_MATRIX}" \
    --samples-tsv "${SAMPLES_TSV}" \
    --outdir      "${RUN_DIR}/08_rna_pca"

# Step 09 — miniAID vs WT ATAC overlap
# KO arms removed: miniAID-vs-KO is a cross-universe join and belongs to Ch7,
# which does it on the master universe. WT stays because it is not a comparison
# here — it is the coordinate framework the subclasses are defined in.
run_step cross_condition_atac 09_cross_condition_atac.sh \
    "miniAID ATAC vs WT peak overlap" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    "${CONSENSUS_DIR}" "${WT_ATAC_CONSENSUS}" "${RUN_DIR}/09_cross_condition_atac"

# Step 10 — DA calls + WT subclass assignment
# Now Python (was a bash wrapper around a python heredoc) so it can use
# scripts/utils.py for the subclass schema, column detection and the
# HOMER 1-based -> 0-based conversion. ANNOTATION_DIR was arg 3 and never
# referenced in the body; dropped. Emits BOTH subclass schemes natively.
run_step cooccupancy 10_cooccupancy.py \
    "ATAC DA calls (FDR) + WT subclass assignment, both schemes" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --deseq2-atac     "${DESEQ2_ATAC}" \
    --wt-subclass-dir "${WT_SUBCLASS_FULL_DIR}" \
    --lfc-thresh      "${LFC_THRESH}" \
    --pval-thresh     "${PVAL_THRESH}" \
    --contig-filter   "${CONTIG_FILTER}" \
    ${HATKIT_ATAC_UP:+--hatkit-up "${HATKIT_ATAC_UP}"} \
    --outdir          "${COOCCUPANCY_DIR}"

# Step 10b — annotate the gained ATAC set (item 1: sources the distal fraction).
# Consumes step 10's atac_gained_peaks.bed; mirrors step 05's annotatePeaks call.
run_step annotate_gained 10b_annotate_gained.sh \
    "annotatePeaks on the gained ATAC set (distal fraction for 5.5)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    "${COOCCUPANCY_DIR}" "${ANNOTATE_GAINED_DIR}" "${GENOME}"

# Step 10c — GATA1 FDR-null summary (item 2: sources the 5.6 FDR-null claim).
# Reads the UNFILTERED GATA1 DESeq2 table (NOT the .fc5 prefiltered one) and
# counts regions at q<=0.05 (expected 0). Refuses a prefiltered table.
run_step gata1_fdr_summary 10c_gata1_fdr_summary.py \
    "GATA1 FDR-null count from the unfiltered DESeq2 table" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --deseq2-gata1-unfiltered "${DESEQ2_GATA1_UNFILTERED}" \
    --q-thresh                "${PVAL_THRESH}" \
    --outdir                  "${GATA1_FDR_DIR}"

# Steps 11-13 — subclass signal.
# All three now share subclass_signal_lib.sh and take (MERGE_BW_ENV, OUTDIR).
# The subclass directories are resolved inside via utils.resolve_subclass_dir(),
# and the class lists come from utils.hierarchy_for(), so they cannot drift from
# step 10's assignment the way the three hand-maintained copies did.
run_step_heavy atac_subclass_signal 11_atac_subclass_signal.sh \
    "computeMatrix: ATAC signal at WT subclasses (both schemes)" \
    "${MERGE_BW_ENV}" "${SUBCLASS_SIGNAL_DIR}"

# Step 12 — GATA1 subclass signal
run_step_heavy gata1_subclass_signal 12_gata1_subclass_signal.sh \
    "computeMatrix: GATA1 signal at WT subclasses (both schemes)" \
    "${MERGE_BW_ENV}" "${RUN_DIR}/12_gata1_subclass_signal"

# Step 13 — NF-YA subclass signal
run_step_heavy nfya_subclass_signal 13_nfya_subclass_signal.sh \
    "computeMatrix: NF-YA signal at WT subclasses (both schemes)" \
    "${MERGE_BW_ENV}" "${RUN_DIR}/13_nfya_subclass_signal"

# Step 14 — motif enrichment
run_step_heavy motif_enrichment 14_motif_enrichment.sh \
    "HOMER findMotifsGenome: gained vs lost ATAC peaks" \
    "${COOCCUPANCY_DIR}" "${CONSENSUS_DIR}" "${WT_ATAC_CONSENSUS}" \
    "${MOTIF_ENRICH_DIR}"

# Step 15 — FIMO scan
run_step fimo_scan 15_fimo_scan.sh \
    "FIMO per-peak motif scan (BCL11A/GATA1/NF-YA)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    "${CONSENSUS_DIR}" "${COOCCUPANCY_DIR}" \
    "${GENOME_FASTA}" "${MOTIF_DIR}" "${FIMO_DIR}"

# Step 16 — RNA figures
# The KO-overlap panel is GONE, not fixed. It never ran (the wrapper never
# passed --deseq2-ko-rna), and miniAID-vs-KO DEG overlap belongs to Ch7.
run_step rna_figures 16_rna_figures.py \
    "RNA volcano and DEG heatmap (Fig 2)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --deseq2-rna    "${DESEQ2_RNA}" \
    --lfc-thresh    "${RNA_LFC_THRESH:-1}" \
    --pval-thresh   "${RNA_PVAL_THRESH:-0.05}" \
    --outdir        "${RUN_DIR}/16_rna_figures"

# Step 17 — ATAC figures
# --annotation-tsv dropped: it was required, passed, and never read (17 uses
# gene_name straight from the DESeq2 table).
run_step atac_figures 17_atac_figures.py \
    "ATAC volcano, metaplot summary, heatmap (Fig 3)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --deseq2-atac    "${DESEQ2_ATAC}" \
    --subclass-dir   "${SUBCLASS_SIGNAL_DIR}" \
    --lfc-thresh     "${LFC_THRESH}" \
    --pval-thresh    "${PVAL_THRESH}" \
    --outdir         "${RUN_DIR}/17_atac_figures"

# Step 18 — GATA1/NF-YA redistribution figures
run_step gata1_figures 18_gata1_figures.py \
    "GATA1 and NF-YA redistribution violin plots (Fig 4)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --deseq2-gata1    "${DESEQ2_GATA1}" \
    --deseq2-nfya     "${DESEQ2_NFYA}" \
    --cooccupancy-dir "${COOCCUPANCY_DIR}" \
    --wt-subclass-dir "${WT_SUBCLASS_FULL_DIR}" \
    --annotation-tsv  "${ANNOTATION_DIR}/gata1/gata1_consensus_annotation.tsv" \
    --lfc-thresh      "${LFC_THRESH}" \
    --pval-thresh     "${PVAL_THRESH}" \
    --outdir          "${RUN_DIR}/18_gata1_figures"

# Step 19 — NF-YA specific panels
run_step nfya_figures 19_nfya_figures.py \
    "NF-YA redistribution panels (Fig 4 alt)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --deseq2-nfya     "${DESEQ2_NFYA}" \
    --deseq2-gata1    "${DESEQ2_GATA1}" \
    --cooccupancy-dir "${COOCCUPANCY_DIR}" \
    --wt-subclass-dir "${WT_SUBCLASS_FULL_DIR}" \
    --annotation-tsv  "${ANNOTATION_DIR}/nfy/nfy_consensus_annotation.tsv" \
    --lfc-thresh      "${LFC_THRESH}" \
    --pval-thresh     "${PVAL_THRESH}" \
    --outdir          "${RUN_DIR}/19_nfya_figures"

# Step 20 — motif logic figures
# Now reads the COUNT matrix for the dose-response panel and the PRESENCE
# matrix for combination/co-occurrence panels; step 15 emits both.
# --da-table, not --deseq2-atac: step 10 already did the FDR calls and the
# 1-based -> 0-based conversion, and its peak_ids are the ones step 15
# regenerated. Re-reading the raw DESeq2 file here would reintroduce the
# id-spelling mismatch that made Fig 5 render as three empty placeholders.
run_step motif_logic_figures 20_motif_logic_figures.py \
    "Motif count vs LFC, combination boxplots (Fig 5)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --fimo-count-tsv    "${FIMO_DIR}/atac_all_da_motif_counts.tsv" \
    --fimo-presence-tsv "${FIMO_DIR}/atac_all_da_motif_presence.tsv" \
    --da-table          "${COOCCUPANCY_DIR}/atac_da_table.tsv" \
    --outdir            "${RUN_DIR}/20_motif_logic_figures"

# Step 21 — HOMER motif enrichment figures
run_step fig_motif 21_fig_motif.py \
    "HOMER motif enrichment dot/heatmap (Fig 5 HOMER panels)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --motif-index "${MOTIF_ENRICH_DIR}/motif_enrichment_index.tsv" \
    --outdir      "${RUN_DIR}/21_fig_motif"

# Step 22 — QC summary figure
run_step fig_qc 22_fig_qc.py \
    "QC summary figure (Supplemental S1)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --replicate-qc-dir "${REPLICATE_QC_DIR}" \
    --atac-pca-tsv     "${RUN_DIR}/07_atac_pca/atac_pca_coords.tsv" \
    --rna-pca-tsv      "${RUN_DIR}/08_rna_pca/rna_pca_coords.tsv" \
    ${FRIP_TSV:+--frip-tsv "${FRIP_TSV}"} \
    ${PEAK_COUNTS_TSV:+--peak-counts-tsv "${PEAK_COUNTS_TSV}"} \
    --outdir           "${RUN_DIR}/22_fig_qc"

# Step 23 — distance regression
run_step_heavy distance_regression 23_distance_regression.py \
    "Inter-motif distance regression vs ATAC LFC (Fig 6)" \
    --fimo-dir           "${FIMO_DIR}" \
    --deseq2-atac        "${DESEQ2_ATAC}" \
    --deseq2-gata1       "${DESEQ2_GATA1}" \
    --wt-subclass-dir    "${WT_SUBCLASS_FULL_DIR}" \
    --wt-bcl11a-bw       "${WT_BCL11A_BW_REP1}" "${WT_BCL11A_BW_REP2}" \
    --wt-atac-consensus  "${WT_ATAC_CONSENSUS}" \
    --genome-sizes       "${GENOME_SIZE_FILE}" \
    --bedtools-module    "${BEDTOOLS_MODULE}" \
    --deeptools-module   "${DEEPTOOLS_MODULE}" \
    --lfc-thresh         "${LFC_THRESH}" \
    --pval-thresh        "${PVAL_THRESH}" \
    --outdir             "${RUN_DIR}/23_distance_regression"

# Step 24 — KO <-> miniAID gained-ATAC cross-condition join (item 5, Ch 5.7).
# Self-contained consumer of ko_comparison/ (data files, not the KO pipeline).
# Reads the already-thresholded KO up_regulated beds and this run's gained set,
# emits the eight-way MECE decomposition with WT subclass labels.
run_step ko_miniaid_cross 24_ko_miniaid_cross.py \
    "KO<->miniAID gained-ATAC cross join (Ch 5.7)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --ko-atac-up-ko51 "${KO51_ATAC_UP}" \
    --ko-atac-up-ko56 "${KO56_ATAC_UP}" \
    --miniaid-gained  "${COOCCUPANCY_DIR}/atac_gained_peaks.bed" \
    --wt-subclass-dir "${WT_SUBCLASS_BG_DIR}" \
    --outdir          "${KO_CROSS_DIR}"

# Step 25 — Ch5 data-driven categorical figures (5.3B, 5.3C, 5.5, S5.3).
# Reads outputs from steps 10, 14, 15, 10b and 24, so it runs LAST. Volcano
# panels are NOT here (separate pipeline). Locked Okabe-Ito palette + redundant
# encoding. Each --input is optional; a missing one skips only its figure.
run_step ch5_category_figures 25_ch5_category_figures.py \
    "Ch5 categorical figures: occupancy/motif/KO-cross bars (5.3B/C, 5.5, S5.3)" \
    "${LSF_MEM_DEFAULT}" "${LSF_CORES_DEFAULT}" "${LSF_QUEUE_DEFAULT}" \
    --cooccupancy-counts  "${COOCCUPANCY_DIR}/cooccupancy_counts.tsv" \
    --homer-known-results "${MOTIF_ENRICH_DIR}/gained_vs_wt_atac/knownResults.txt" \
    --cross-counts        "${KO_CROSS_DIR}/ko_miniaid_cross_counts.tsv" \
    --annstats            "${ANNOTATE_GAINED_DIR}/atac_gained_annotation_annStats.txt" \
    --motif-counts        "${FIMO_DIR}/atac_gained_motif_counts.tsv" \
    --outdir              "${CH5_CATFIG_DIR}"

# ── Final summary ─────────────────────────────────────────────────────────────
log_info "=== Pipeline complete ==="
log_info "Run directory: ${RUN_DIR}"
state_summary
