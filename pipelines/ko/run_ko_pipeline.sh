#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — shared utils from <repo>/lib; figure steps run from the private plots repo or are SKIPPED; conda dirs listed in site.config are trusted off-HPC
# =============================================================================
# run_ko_pipeline.sh
# Chapter 4 (BCL11A-KO) analysis pipeline
#
# Usage:
#   ./run_ko_pipeline.sh [OPTIONS]
#
# Options:
#   --step <name>           Run a single named step only
#   --local                 Bypass LSF; run commands directly via bash
#   --verbose, -v           Increase log verbosity
#   --debug                 Verbose + continue-on-error + state summary on exit
#   --rerun-dir <path|latest>
#                           Resume a previous run: reuse its directory, skip
#                           steps already at SUCCESS. Pass an explicit path to
#                           a ko_analysis_* directory, or "latest" to use the
#                           most recent one (sorted by directory name).
#   --dry-run               Print commands without executing
#   --merge-bigwigs         Run step 00 (bigwigAverage merge) only, then exit
#   --help, -h              Show this help and exit
#
# Step names:
#   peak_annotation         01 — HOMER annotatePeaks on all consensus peaks
#   signal_at_peaks         02 — deepTools multiBigwigSummary at consensus peaks
#   replicate_qc            03 — Replicate correlation heatmaps (Python)
#   atac_subclass_signal    04 — deepTools computeMatrix at WT subclass BEDs
#   cooccupancy             05 — bedtools intersect KO peaks vs WT subclasses
#   motif_enrichment        06 — HOMER findMotifsGenome on gained/lost peaks
#   fig1                    07 — BCL11A expression + PCA
#   fig2                    08 — DE gene Venn + globin expression
#   fig3                    09 — ATAC composition + candidate regions + subclass signal
#   fig4                    10 — GATA1 redistribution at WT subclasses
#   fig5                    11 — NF-YA redistribution + promoter focus
#   fig6                    12 — ATAC-RNA chromatin-transcription integration
#   fig_qc                  13 — QC figures: replicate correlation, peak annotation summaries
#   fig_motif               14 — Motif enrichment summary figures
#
# Directory layout expected (relative to invocation directory):
#   pipeline/
#     config/pipeline.config
#     scripts/                  <- all .sh and .py scripts
#   ATAC/ GATA1/ NFY/ RNA/      <- raw data dirs (paths in config)
#   wt_comparison/subclasses/   <- WT subclass BEDs (path in config)
#   MOTIFS/                     <- .meme motif files (path in config)
#
# Outputs written to: ko_analysis_<YYYY-MM-DD_HHMMSS>/
#   01_peak_annotation/
#   02_signal_at_peaks/
#   03_replicate_qc/
#   04_atac_subclass_signal/
#   05_cooccupancy/
#   06_motif_enrichment/
#   07_fig1/
#   08_fig2/
#   09_fig3/
#   10_fig4/
#   11_fig5/
#   12_fig6/
#   13_fig_qc/
#   14_fig_motif/
#   logs/
#   pipeline_state.json
# =============================================================================

# =============================================================================
# Full step map (for reference — script filenames do not carry step numbers;
# numbered subdirectories in the run directory reflect the order below):
#
#   00  merge_bigwigs        00_merge_bigwigs.sh  (optional, --merge-bigwigs flag only)
#   01  peak_annotation       01_peak_annotation.sh
#   02  signal_at_peaks       02_signal_at_peaks.sh
#   03  replicate_qc          03_replicate_qc.py
#   04  atac_subclass_signal  04_atac_subclass_signal.sh
#   05  cooccupancy           05_cooccupancy.sh
#   06  motif_enrichment      06_motif_enrichment.sh
#   07  fig1                  fig1_cd.py       (BCL11A expression + PCA)
#   08  fig2b                 fig2b_venn.py    (DE gene overlap Venn)
#   08  fig2c                 fig2c_globin.py  (Globin expression)
#   09  fig3                  fig3bc_atac.py   (ATAC composition + candidates)
#   10  fig4                  fig4_gata1.py    (GATA1 redistribution)
#   11  fig5                  fig5_nfya.py     (NF-YA redistribution)
#   12  fig6                  fig6_integration.py (ATAC-RNA integration)
#   13  fig_qc                13_fig_qc.py     (QC summary figures)
#   14  fig_motif             14_fig_motif.py  (Motif enrichment figures)
#   15  bin_signal            15_bin_signal.sh (Genome-wide 1kb/5kb signal matrices)
#   16  fimo_scan             16_fimo_scan.sh  (FIMO PWM scan within gained-set peaks;
#                                            runs AFTER 17 — it reads gained_set.bed)
#
# Note: fig2b and fig2c share output directory 08_fig2. Script filenames will
# be renamed to carry step numbers in a future refactor.
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INVOCATION_DIR="$(pwd)"

# ── Source shared utilities ───────────────────────────────────────────────────
source "${SCRIPT_DIR}/../../lib/shell_utils.sh"

# ── Defaults ──────────────────────────────────────────────────────────────────
STEP_ONLY=""
LOCAL="false"
VERBOSE="false"
DEBUG="false"
DRY_RUN="false"
RERUN_DIR=""
MERGE_BIGWIGS="false"

# ── Argument parsing ──────────────────────────────────────────────────────────
show_help() {
    sed -n '/^# Usage:/,/^# =====/p' "${BASH_SOURCE[0]}" | sed 's/^# \?//'
    exit 0
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --step)       STEP_ONLY="$2"; shift 2 ;;
        --local)      LOCAL="true";   shift   ;;
        --verbose|-v) VERBOSE="true"; shift   ;;
        --debug)      DEBUG="true"; VERBOSE="true"; shift ;;
        --dry-run)    DRY_RUN="true"; shift   ;;
        --rerun-dir)  RERUN_DIR="$2"; shift 2 ;;
        --merge-bigwigs) MERGE_BIGWIGS="true"; shift ;;
        --help|-h)    show_help ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

# ── Handle --merge-bigwigs (runs step 00 and exits) ──────────────────────────
if [[ "${MERGE_BIGWIGS}" == "true" ]]; then
    source "${SCRIPT_DIR}/config/pipeline.config"
    export ATAC_DIR GATA1_DIR NFY_DIR DEEPTOOLS_BIN
    export ATAC_KO51_BW_1 ATAC_KO51_BW_2 ATAC_KO56_BW_1 ATAC_KO56_BW_2
    export GATA1_KO51_BW_1 GATA1_KO51_BW_2 GATA1_KO56_BW_1 GATA1_KO56_BW_2
    export NFYA_KO51_BW_1 NFYA_KO51_BW_2 NFYA_KO56_BW_1 NFYA_KO56_BW_2
    export LSF_CORES_DEFAULT
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Running 00_merge_bigwigs..."
    bash "${SCRIPT_DIR}/scripts/00_merge_bigwigs.sh"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Done. Update pipeline.config with merged paths before running the main pipeline."
    exit 0
fi

# ── Source pipeline config ────────────────────────────────────────────────────
CONFIG_FILE="${SCRIPT_DIR}/config/pipeline.config"
if [[ ! -f "${CONFIG_FILE}" ]]; then
    echo "ERROR: config file not found: ${CONFIG_FILE}" >&2
    exit 1
fi
source "${CONFIG_FILE}"

# Export all config variables so child scripts can read via os.environ / $VAR
export DATA_ROOT WT_DIR HG19_CHROM_SIZES HG19_FASTA HG19_BLACKLIST MOTIFS_DIR
export WT_BCL11A_GATA1_NFYA WT_BCL11A_GATA1 WT_BCL11A_NFYA WT_GATA1_NFYA
export WT_BCL11A_ONLY WT_GATA1_ONLY WT_NFYA_ONLY WT_ATAC_ONLY
export RNA_KO51_VS_WT RNA_KO56_VS_WT
export ATAC_KO51_HOMER ATAC_KO56_HOMER
export ATAC_KO51_UP ATAC_KO51_DOWN ATAC_KO56_UP ATAC_KO56_DOWN
export ATAC_KO51_CONSENSUS ATAC_KO56_CONSENSUS
export GATA1_KO51_HOMER GATA1_KO56_HOMER
export GATA1_KO51_UP GATA1_KO51_DOWN GATA1_KO56_UP GATA1_KO56_DOWN
export GATA1_KO51_CONSENSUS GATA1_KO56_CONSENSUS
export NFYA_KO51_HOMER NFYA_KO56_HOMER
export NFYA_KO51_UP NFYA_KO51_DOWN NFYA_KO56_UP NFYA_KO56_DOWN
export NFYA_KO51_CONSENSUS NFYA_KO56_CONSENSUS
export ATAC_KO51_BW_1 ATAC_KO51_BW_2 ATAC_KO56_BW_1 ATAC_KO56_BW_2
export GATA1_KO51_BW_1 GATA1_KO51_BW_2 GATA1_KO56_BW_1 GATA1_KO56_BW_2
export NFYA_KO51_BW_1 NFYA_KO51_BW_2 NFYA_KO56_BW_1 NFYA_KO56_BW_2
export WT_ATAC_BW_1 WT_ATAC_BW_2 WT_GATA1_BW_1 WT_GATA1_BW_2
export WT_NFYA_BW_1 WT_NFYA_BW_2
export WT_ATAC_CONSENSUS WT_GATA1_CONSENSUS WT_NFYA_CONSENSUS
export ATAC_KO51_MERGED ATAC_KO56_MERGED
export GATA1_KO51_MERGED GATA1_KO56_MERGED
export NFYA_KO51_MERGED NFYA_KO56_MERGED
export DEEPTOOLS_BIN
export PEAK_MATCH_SLOP RNA_Q_THRESH RNA_LFC_THRESH ADJ_PVAL_THRESH
export FIMO_THRESHOLD HOMER_GENOME
export CORR_METHOD CORR_VMIN QC_BIN_KB DROP_EMPTY_BINS
export FATE_GATA1_LFC
export BINS_CACHE_DIR BIN_SIZES
# Chapter-5 prep (steps 17-22)
export WT_SUBCLASS_DIR WT_SUBCLASS_BG_DIR SUBCLASS_SCHEME
export CHROMHMM_10_BED CHROMHMM_10_ANNOT CHROMHMM_25_BED CHROMHMM_25_ANNOT
export MARKDIR MARK_PATTERN MARK_NAME_REGEX MARK_FLAG_EXT
export BCL11A_MOTIF MOTIF_ORIENTATION
export SHUFFLE_SCRIPT PERM_NITER PERM_OVERSAMPLE
export PYTHON_BIN PYTHON_MODULE
# Step 000 (edit_check). Fastq vars are GLOBS, not paths -- deliberately kept
# out of FILE_VARS, whose validator is a `[[ -f ]]` test that a glob fails.
# 000_edit_check.sh resolves and validates them itself.
export RNA_FASTQ_DIR RNA_FASTQ_WT_1 RNA_FASTQ_WT_2
export RNA_FASTQ_KO51_1 RNA_FASTQ_KO51_2 RNA_FASTQ_KO56_1 RNA_FASTQ_KO56_2
export EDIT_PROBE_WT EDIT_PROBE_KO51 EDIT_PROBE_KO56_A1 EDIT_PROBE_KO56_A2
export EDIT_CHECK_CACHE_DIR EDIT_CHECK_READS EDIT_CHECK_THREADS EDIT_CHECK_GATE
export EDIT_PROBE_ANCHOR EDIT_WT_WINDOW EDIT_ALLELE_DELS
export EDIT_CHECK_VERIFY_GENOME GENCODE_GTF EDIT_GENE EDIT_TRANSCRIPT

# ── Dependency loading ────────────────────────────────────────────────────────
for TOOL in python3; do
    if ! load_dependency "${TOOL}"; then
        echo "ERROR: could not load ${TOOL}. Aborting." >&2
        exit 1
    fi
done

# ── Ensure a WORKING bedtools (conda one has a GLIBCXX mismatch) ──────────────
# The miniconda bedtools fails: "GLIBCXX_3.4.29 not found". load_dependency finds
# it via `command -v` and reports it "loaded" without loading the real module, so
# every bedtools-using step (cooccupancy, fimo_scan, 17-20, utils.py) would die.
# Load the cluster module, then prepend a VERIFIED-WORKING, non-conda bedtools to
# PATH so all child steps (bash + python via os.environ) resolve the good one.
# The manual prepend survives `module purge` in downstream tools (shuffle v3).
command -v module >/dev/null 2>&1 && module load bedtools/2.31.0 2>/dev/null || true
_find_working_bedtools() {
    local IFS=":" d
    for d in ${PATH}; do
        case ":${HATKIT_TOOLS_ACTIVE:-}:" in *":$d:"*) ;; *) case "$d" in *[Cc]onda*) continue ;; esac ;; esac
        if [[ -x "$d/bedtools" ]] && "$d/bedtools" --version >/dev/null 2>&1; then
            printf '%s\n' "$d"; return 0
        fi
    done
    return 1
}
if _BT_DIR="$(_find_working_bedtools)"; then
    export PATH="${_BT_DIR}:${PATH}"
    # Exported so steps that load conda-based modules (deeptools, meme) can
    # re-prepend a known-good bedtools if the conda env shadows it.
    export BEDTOOLS_BIN="${_BT_DIR}"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO ] bedtools: $(command -v bedtools) ($(bedtools --version 2>/dev/null))"
else
    echo "ERROR: no working non-conda bedtools on PATH (miniconda build has a GLIBCXX_3.4.29 mismatch)." >&2
    echo "       Fix: module load bedtools/2.31.0  (or put a working bedtools dir on PATH ahead of miniconda)" >&2
    exit 1
fi

# ── Ensure a WORKING python3 (conda envs shadow the cluster module) ──────────
# Exact mirror of the bedtools problem above, and the reason gata1_fate died:
# `module load deeptools/3.5.6` pulls in conda3 and activates the deeptools env,
# whose bin/ goes to the FRONT of PATH and carries its own python3 -- one with
# deeptools and without pandas. Every bare `python3` later in that step then
# resolves to it. BEDTOOLS_BIN was exported for exactly this reason; python had
# no equivalent.
#
# The test is real execution, not existence: per the NumPy 2.x binary
# incompatibility, a conda python can import fine and still fail on the first
# DataFrame op, so the probe does one.
#
# The module load below is NOT optional and is the exact analogue of the
# `module load bedtools/2.31.0` above. load_dependency() resolves python3 with
# `command -v`, finds ~/miniconda3/bin/python3, and reports "loaded" without
# ever touching the module system -- so without this line there is no non-conda
# python on PATH for the walk to find, and this block aborts the run.
PYTHON_MODULE="${PYTHON_MODULE:-python/3.9.9}"
command -v module > /dev/null 2>&1 && module load "${PYTHON_MODULE}" 2>/dev/null || true

_find_working_python() {
    local IFS=":" d
    for d in ${PATH}; do
        case ":${HATKIT_TOOLS_ACTIVE:-}:" in *":$d:"*) ;; *) case "$d" in *[Cc]onda*) continue ;; esac ;; esac
        if [[ -x "$d/python3" ]] && "$d/python3" -c \
            'import numpy, pandas; pandas.DataFrame({"a":[1,2]}).sum()' \
            > /dev/null 2>&1; then
            printf '%s\n' "$d"
            return 0
        fi
    done
    return 1
}
if _PY_DIR="$(_find_working_python)"; then
    # Exported so any step that loads a conda-based module (deeptools, meme)
    # can call "${PYTHON_BIN}" instead of a bare python3 and be immune to the
    # env activation. Steps should use: "${PYTHON_BIN:-python3}"
    export PYTHON_BIN="${_PY_DIR}/python3"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO ] python3: ${PYTHON_BIN} ($("${PYTHON_BIN}" -c 'import sys,pandas; print("%d.%d.%d, pandas %s" % (sys.version_info[:3]+(pandas.__version__,)))' 2>/dev/null))"
else
    echo "ERROR: no non-conda python3 on PATH with a working pandas/numpy." >&2
    echo "       Tried: module load ${PYTHON_MODULE}" >&2
    echo "       PATH was searched with conda/miniconda dirs skipped, because" >&2
    echo "       conda python has a NumPy 2.x binary incompatibility that" >&2
    echo "       surfaces at runtime rather than at import." >&2
    echo "       Non-conda dirs searched:" >&2
    ( IFS=":"; for _d in ${PATH}; do
        case "$_d" in *[Cc]onda*) continue ;; esac
        [[ -x "$_d/python3" ]] && echo "         $_d/python3  (present, failed the pandas/numpy probe)" >&2
      done )
    echo "       If ${PYTHON_MODULE} is not the right module name, set" >&2
    echo "       PYTHON_MODULE=<name> in the environment or pipeline.config." >&2
    exit 1
fi

# deepTools and HOMER loaded on-demand by steps that need them
# (avoids failing early if not all modules are needed for --step runs)

# ── Python package check ──────────────────────────────────────────────────────
"${PYTHON_BIN}" - << 'PYCHECK'
required = ["pandas", "numpy", "matplotlib", "scipy", "sklearn", "seaborn"]
missing  = []
for pkg in required:
    try:
        __import__(pkg)
    except ImportError:
        missing.append(pkg)
if missing:
    print(f"ERROR: missing Python packages: {', '.join(missing)}")
    print("Install with: pip install pandas numpy matplotlib scipy scikit-learn seaborn adjustText")
    raise SystemExit(1)
print("Python package check passed.")
PYCHECK

# ── Resolve --rerun-dir latest ───────────────────────────────────────────────
if [[ "${RERUN_DIR}" == "latest" ]]; then
    # Exclude dry-run directories (those with dry_run: true in state JSON)
    RERUN_DIR=""
    while IFS= read -r dir; do
        state_json="${dir}/pipeline_state.json"
        if [[ ! -f "${state_json}" ]]; then continue; fi
        is_dry="$(python3 -c "
import json
with open('${state_json}') as f:
    s = json.load(f)
print('true' if s.get('dry_run', False) else 'false')
" 2>/dev/null || echo "false")"
        if [[ "${is_dry}" == "false" ]]; then
            RERUN_DIR="${dir}"
            break
        fi
    done < <(ls -d "${INVOCATION_DIR}"/ko_analysis_* 2>/dev/null | sort -r || true)
    if [[ -z "${RERUN_DIR}" ]]; then
        echo "ERROR: --rerun-dir latest: no ko_analysis_* directory found in ${INVOCATION_DIR}" >&2
        exit 1
    fi
    echo "Resolved --rerun-dir latest → ${RERUN_DIR}"
fi

if [[ -n "${RERUN_DIR}" ]]; then
    if [[ ! -d "${RERUN_DIR}" ]]; then
        echo "ERROR: --rerun-dir directory not found: ${RERUN_DIR}" >&2
        exit 1
    fi
    if [[ ! -f "${RERUN_DIR}/pipeline_state.json" ]]; then
        echo "ERROR: ${RERUN_DIR}/pipeline_state.json not found" >&2
        exit 1
    fi
fi

# ── Set up run directory ──────────────────────────────────────────────────────
if [[ -n "${RERUN_DIR}" ]]; then
    RUN_DIR="${RERUN_DIR}"
    RUN_ID="$(python3 -c "
import json
with open('${RERUN_DIR}/pipeline_state.json') as f:
    s = json.load(f)
print(s.get('run_id', 'rerun_unknown'))
")"
else
    RUN_TIMESTAMP="$(date +%Y-%m-%d_%H%M%S)"
    RUN_ID="ko_${RUN_TIMESTAMP}"
    RUN_DIR="${INVOCATION_DIR}/ko_analysis_${RUN_TIMESTAMP}"
fi

# Step output directories
declare -A STEP_DIRS=(
    [edit_check]="${RUN_DIR}/000_edit_check"
    [peak_annotation]="${RUN_DIR}/01_peak_annotation"
    [signal_at_peaks]="${RUN_DIR}/02_signal_at_peaks"
    [replicate_qc]="${RUN_DIR}/03_replicate_qc"
    [atac_subclass_signal]="${RUN_DIR}/04_atac_subclass_signal"
    [cooccupancy]="${RUN_DIR}/05_cooccupancy"
    [motif_enrichment]="${RUN_DIR}/06_motif_enrichment"
    [fig1]="${RUN_DIR}/07_fig1"
    [fig2b]="${RUN_DIR}/08_fig2"
    [fig2c]="${RUN_DIR}/08_fig2"
    [fig3]="${RUN_DIR}/09_fig3"
    [fig4]="${RUN_DIR}/10_fig4"
    [fig5]="${RUN_DIR}/11_fig5"
    [fig6]="${RUN_DIR}/12_fig6"
    [fig_qc]="${RUN_DIR}/13_fig_qc"
    [fig_motif]="${RUN_DIR}/14_fig_motif"
    [bin_signal]="${RUN_DIR}/15_bin_signal"
    [fimo_scan]="${RUN_DIR}/16_fimo_scan"
    [gained_set]="${RUN_DIR}/17_gained_set"
    [chromatin_context]="${RUN_DIR}/18_chromatin_context"
    [motif_scan]="${RUN_DIR}/19_motif_scan"
    [perm_enrichment]="${RUN_DIR}/20_perm_enrichment"
    [gata1_fate]="${RUN_DIR}/21_gata1_fate"
    [fig_gata1_fate]="${RUN_DIR}/23_fig_gata1_fate"
    [fig_chromatin]="${RUN_DIR}/24_fig_chromatin"
    [fig_edit_check]="${RUN_DIR}/25_fig_edit_check"
    [char_offdiag]="${RUN_DIR}/26_char_offdiag"
    [fig_motif_heatmap]="${RUN_DIR}/27_fig_motif_heatmap"
    [fig_chromatin_composition]="${RUN_DIR}/28_fig_chromatin_composition"
    [freeze]="${RUN_DIR}/22_freeze"
    # ── LOST direction (parallel to gained; step 21 is shared, not duplicated) ─
    [lost_set]="${RUN_DIR}/17_lost_set"
    [lost_fimo_scan]="${RUN_DIR}/16_lost_fimo_scan"
    [lost_chromatin_context]="${RUN_DIR}/18_lost_chromatin_context"
    [lost_motif_scan]="${RUN_DIR}/19_lost_motif_scan"
    [lost_perm_enrichment]="${RUN_DIR}/20_lost_perm_enrichment"
    [lost_freeze]="${RUN_DIR}/22_lost_freeze"
)

mkdir -p "${RUN_DIR}/logs/lsf"
for dir in "${STEP_DIRS[@]}"; do
    mkdir -p "${dir}"
done

PIPELINE_LOG_FILE="${RUN_DIR}/run.log"
export RUN_DIR RUN_ID PIPELINE_LOG_FILE SCRIPT_DIR

# ── Logging ───────────────────────────────────────────────────────────────────
_log() {
    local level="$1"; shift
    local msg="[$(date '+%Y-%m-%d %H:%M:%S')] [${level}] $*"
    echo "${msg}"
    echo "${msg}" >> "${PIPELINE_LOG_FILE}"
}
log_info()       { _log "INFO " "$@"; }
log_warn()       { _log "WARN " "$@"; }
log_error()      { _log "ERROR" "$@"; }
log_step_start() { _log "STEP " "START  $1"; state_set_status "$1" "RUNNING"; }
log_step_end()   { _log "STEP " "$2  $1  ($3s)"; }

# ── State tracking ────────────────────────────────────────────────────────────
STATE_FILE="${RUN_DIR}/pipeline_state.json"

state_init() {
python3 - << PYEOF
import json, datetime
steps = [
    "edit_check",
    "peak_annotation", "signal_at_peaks", "replicate_qc",
    "atac_subclass_signal", "cooccupancy", "motif_enrichment",
    "fig1", "fig2b", "fig2c", "fig3", "fig4", "fig5", "fig6",
    "fig_qc", "fig_motif", "bin_signal", "fimo_scan",
    "gained_set", "chromatin_context", "motif_scan", "perm_enrichment",
    "gata1_fate", "fig_gata1_fate", "fig_chromatin", "fig_edit_check",
    "char_offdiag", "fig_motif_heatmap", "fig_chromatin_composition",
    "freeze",
    "lost_set", "lost_fimo_scan", "lost_chromatin_context",
    "lost_motif_scan", "lost_perm_enrichment", "lost_freeze",
]
state = {
    "run_id":         "${RUN_ID}",
    "dry_run":        "${DRY_RUN}" == "true",
    "start_time":     datetime.datetime.now().isoformat(),
    "end_time":       None,
    "overall_status": "RUNNING",
    "steps": {
        s: {"status": "PENDING", "start_time": None, "end_time": None,
            "duration_seconds": None,
            "log_file": f"logs/{s}.log",
            "step_dir": str("${RUN_DIR}") + "/" + {
                "edit_check":           "000_edit_check",
                "peak_annotation":      "01_peak_annotation",
                "signal_at_peaks":      "02_signal_at_peaks",
                "replicate_qc":         "03_replicate_qc",
                "atac_subclass_signal": "04_atac_subclass_signal",
                "cooccupancy":          "05_cooccupancy",
                "motif_enrichment":     "06_motif_enrichment",
                "fig1":                 "07_fig1",
                "fig2b":                "08_fig2",
                "fig2c":                "08_fig2",
                "fig3":                 "09_fig3",
                "fig4":                 "10_fig4",
                "fig5":                 "11_fig5",
                "fig6":                 "12_fig6",
                "fig_qc":               "13_fig_qc",
                "fig_motif":            "14_fig_motif",
                "bin_signal":           "15_bin_signal",
                "fimo_scan":            "16_fimo_scan",
                "gained_set":           "17_gained_set",
                "chromatin_context":    "18_chromatin_context",
                "motif_scan":           "19_motif_scan",
                "perm_enrichment":      "20_perm_enrichment",
                "gata1_fate":           "21_gata1_fate",
                "fig_gata1_fate":       "23_fig_gata1_fate",
                "fig_chromatin":        "24_fig_chromatin",
                "fig_edit_check":       "25_fig_edit_check",
                "char_offdiag":         "26_char_offdiag",
                "fig_motif_heatmap":    "27_fig_motif_heatmap",
                "fig_chromatin_composition": "28_fig_chromatin_composition",
                "freeze":               "22_freeze",
                "lost_set":                "17_lost_set",
                "lost_fimo_scan":          "16_lost_fimo_scan",
                "lost_chromatin_context":  "18_lost_chromatin_context",
                "lost_motif_scan":         "19_lost_motif_scan",
                "lost_perm_enrichment":    "20_lost_perm_enrichment",
                "lost_freeze":             "22_lost_freeze",
            }[s],
            "error": None}
        for s in steps
    },
}
with open("${STATE_FILE}", "w") as f:
    json.dump(state, f, indent=2)
PYEOF
}

state_reset_nonsuccess() {
python3 - << PYEOF
import json
# Canonical step list + dir map, kept in sync with state_init(). On rerun against
# a state file written by an OLDER wrapper, any step registered here but absent
# from the file is MATERIALIZED as PENDING first, so newly added steps (e.g. the
# fig_gata1_fate / fig_chromatin render steps) become first-class entries that
# appear in the reset summary and the final status roll-up — not just picked up
# ad hoc by state_set_status when the runner reaches them.
STEP_DIRS = {
    "edit_check": "000_edit_check", "peak_annotation": "01_peak_annotation",
    "signal_at_peaks": "02_signal_at_peaks", "replicate_qc": "03_replicate_qc",
    "atac_subclass_signal": "04_atac_subclass_signal", "cooccupancy": "05_cooccupancy",
    "motif_enrichment": "06_motif_enrichment", "fig1": "07_fig1", "fig2b": "08_fig2",
    "fig2c": "08_fig2", "fig3": "09_fig3", "fig4": "10_fig4", "fig5": "11_fig5",
    "fig6": "12_fig6", "fig_qc": "13_fig_qc", "fig_motif": "14_fig_motif",
    "bin_signal": "15_bin_signal", "fimo_scan": "16_fimo_scan",
    "gained_set": "17_gained_set", "chromatin_context": "18_chromatin_context",
    "motif_scan": "19_motif_scan", "perm_enrichment": "20_perm_enrichment",
    "gata1_fate": "21_gata1_fate", "fig_gata1_fate": "23_fig_gata1_fate",
    "fig_chromatin": "24_fig_chromatin", "fig_edit_check": "25_fig_edit_check",
    "char_offdiag": "26_char_offdiag",
    "fig_motif_heatmap": "27_fig_motif_heatmap",
    "fig_chromatin_composition": "28_fig_chromatin_composition",
    "freeze": "22_freeze",
    "lost_set": "17_lost_set", "lost_fimo_scan": "16_lost_fimo_scan",
    "lost_chromatin_context": "18_lost_chromatin_context",
    "lost_motif_scan": "19_lost_motif_scan",
    "lost_perm_enrichment": "20_lost_perm_enrichment", "lost_freeze": "22_lost_freeze",
}
with open("${STATE_FILE}") as f:
    state = json.load(f)

added = 0
for step, subdir in STEP_DIRS.items():
    if step not in state["steps"]:
        state["steps"][step] = {
            "status": "PENDING", "start_time": None, "end_time": None,
            "duration_seconds": None, "log_file": f"logs/{step}.log",
            "step_dir": str("${RUN_DIR}") + "/" + subdir, "error": None}
        added += 1
if added:
    print(f"  Added {added} newly-registered step(s) missing from the state file")

reset = 0
for step, info in state["steps"].items():
    if info["status"] != "SUCCESS":
        info.update({"status": "PENDING", "start_time": None,
                     "end_time": None, "duration_seconds": None, "error": None})
        reset += 1
state["overall_status"] = "RUNNING"
state["end_time"] = None
with open("${STATE_FILE}", "w") as f:
    json.dump(state, f, indent=2)
print(f"  Reset {reset} non-SUCCESS step(s) to PENDING")
PYEOF
}

state_set_status() {
    local step="$1" status="$2"
python3 - << PYEOF
import json, datetime
with open("${STATE_FILE}") as f:
    state = json.load(f)
now = datetime.datetime.now().isoformat()
if "${step}" not in state["steps"]:
    # older state file (pre-dates this step) or a newly added step on rerun
    state["steps"]["${step}"] = {
        "status": "PENDING", "start_time": None, "end_time": None,
        "duration_seconds": None, "log_file": "logs/${step}.log",
        "step_dir": None, "error": None}
info = state["steps"]["${step}"]
if "${status}" == "RUNNING":
    info["start_time"] = now
elif "${status}" in ("SUCCESS", "FAILED", "SKIPPED"):
    info["end_time"] = now
    if info.get("start_time"):
        from datetime import datetime as dt
        info["duration_seconds"] = (dt.fromisoformat(now) - dt.fromisoformat(info["start_time"])).seconds
info["status"] = "${status}"
with open("${STATE_FILE}", "w") as f:
    json.dump(state, f, indent=2)
PYEOF
}

state_set_error() {
    local step="$1" msg="$2"
python3 - << PYEOF
import json
with open("${STATE_FILE}") as f:
    state = json.load(f)
state["steps"].setdefault("${step}", {})["error"] = "${msg}"
with open("${STATE_FILE}", "w") as f:
    json.dump(state, f, indent=2)
PYEOF
}

state_is_success() {
python3 - << PYEOF
import json
with open("${STATE_FILE}") as f:
    s = json.load(f)
print("yes" if s["steps"].get("$1", {}).get("status") == "SUCCESS" else "no")
PYEOF
}

state_finalize() {
python3 - << PYEOF
import json, datetime
with open("${STATE_FILE}") as f:
    state = json.load(f)
statuses = [v["status"] for v in state["steps"].values()]
overall  = ("FAILED" if "FAILED" in statuses else
            "INCOMPLETE" if "PENDING" in statuses else "SUCCESS")
state["overall_status"] = overall
state["end_time"] = datetime.datetime.now().isoformat()
with open("${STATE_FILE}", "w") as f:
    json.dump(state, f, indent=2)
n = {s: statuses.count(s) for s in ("SUCCESS","FAILED","SKIPPED","PENDING")}
print(f"  Pipeline: {overall}  |  SUCCESS={n['SUCCESS']}  FAILED={n['FAILED']}  SKIPPED={n['SKIPPED']}  PENDING={n['PENDING']}")
PYEOF
}

state_print_summary() {
python3 - << PYEOF
import json
with open("${STATE_FILE}") as f:
    state = json.load(f)
print("\n── Pipeline state summary ───────────────────────────────")
for step, info in state["steps"].items():
    dur = f"  ({info['duration_seconds']}s)" if info.get("duration_seconds") else ""
    err = f"  ERROR: {info['error']}"        if info.get("error")            else ""
    print(f"  {info['status']:<10} {step}{dur}{err}")
print(f"\n  Overall: {state['overall_status']}")
print("─────────────────────────────────────────────────────────\n")
PYEOF
}

# ── Dependency graph (for --debug mode) ──────────────────────────────────────
declare -A STEP_DEPS=(
    [edit_check]=""
    [peak_annotation]=""
    [signal_at_peaks]=""
    [replicate_qc]="signal_at_peaks bin_signal"
    [atac_subclass_signal]=""
    [cooccupancy]=""
    [motif_enrichment]=""
    [fig1]=""
    [fig2b]=""
    [fig2c]=""
    [fig3]="peak_annotation atac_subclass_signal"
    [fig4]="cooccupancy"
    [fig5]="cooccupancy"
    [fig6]=""
    [fig_qc]="signal_at_peaks replicate_qc peak_annotation"
    [fig_motif]="motif_enrichment"
    [bin_signal]=""
    [fimo_scan]="gained_set"
    [gained_set]=""
    [chromatin_context]="gained_set"
    [motif_scan]="gained_set"
    [perm_enrichment]="gained_set chromatin_context"
    [gata1_fate]="gained_set lost_set"
    [fig_gata1_fate]="gata1_fate"
    [fig_chromatin]="chromatin_context perm_enrichment"
    [fig_edit_check]="edit_check"
    [char_offdiag]="gata1_fate chromatin_context"
    [fig_motif_heatmap]="fig_motif"
    [fig_chromatin_composition]="chromatin_context lost_chromatin_context"
    [freeze]="gained_set chromatin_context motif_scan"
    [lost_set]=""
    [lost_fimo_scan]="lost_set"
    [lost_chromatin_context]="lost_set"
    [lost_motif_scan]="lost_set"
    [lost_perm_enrichment]="lost_set lost_chromatin_context"
    [lost_freeze]="lost_set lost_chromatin_context lost_motif_scan"
)

deps_failed() {
    # Returns 0 (true) if any dependency of $1 has FAILED status
    local step="$1"
    local deps="${STEP_DEPS[$step]:-}"
    [[ -z "$deps" ]] && return 1
    for dep in $deps; do
        local dep_status
        dep_status="$(python3 -c "
import json
with open('${STATE_FILE}') as f:
    s = json.load(f)
print(s['steps'].get('${dep}', {}).get('status', 'PENDING'))
")"
        if [[ "$dep_status" == "FAILED" || "$dep_status" == "SKIPPED" ]]; then
            return 0
        fi
    done
    return 1
}

# ── Input validation ──────────────────────────────────────────────────────────
validate_inputs() {
    log_info "Validating input files..."
    local missing=0

    declare -A FILE_VARS=(
        [RNA_KO51_VS_WT]="${RNA_KO51_VS_WT}"
        [RNA_KO56_VS_WT]="${RNA_KO56_VS_WT}"
        [ATAC_KO51_HOMER]="${ATAC_KO51_HOMER}"
        [ATAC_KO56_HOMER]="${ATAC_KO56_HOMER}"
        [ATAC_KO51_UP]="${ATAC_KO51_UP}"
        [ATAC_KO51_DOWN]="${ATAC_KO51_DOWN}"
        [ATAC_KO56_UP]="${ATAC_KO56_UP}"
        [ATAC_KO56_DOWN]="${ATAC_KO56_DOWN}"
        [ATAC_KO51_CONSENSUS]="${ATAC_KO51_CONSENSUS}"
        [ATAC_KO56_CONSENSUS]="${ATAC_KO56_CONSENSUS}"
        [ATAC_KO51_BW_1]="${ATAC_KO51_BW_1}"
        [ATAC_KO51_BW_2]="${ATAC_KO51_BW_2}"
        [ATAC_KO56_BW_1]="${ATAC_KO56_BW_1}"
        [ATAC_KO56_BW_2]="${ATAC_KO56_BW_2}"
        [GATA1_KO51_HOMER]="${GATA1_KO51_HOMER}"
        [GATA1_KO56_HOMER]="${GATA1_KO56_HOMER}"
        [GATA1_KO51_UP]="${GATA1_KO51_UP}"
        [GATA1_KO51_DOWN]="${GATA1_KO51_DOWN}"
        [GATA1_KO56_UP]="${GATA1_KO56_UP}"
        [GATA1_KO56_DOWN]="${GATA1_KO56_DOWN}"
        [GATA1_KO51_CONSENSUS]="${GATA1_KO51_CONSENSUS}"
        [GATA1_KO56_CONSENSUS]="${GATA1_KO56_CONSENSUS}"
        [GATA1_KO51_BW_1]="${GATA1_KO51_BW_1}"
        [GATA1_KO51_BW_2]="${GATA1_KO51_BW_2}"
        [GATA1_KO56_BW_1]="${GATA1_KO56_BW_1}"
        [GATA1_KO56_BW_2]="${GATA1_KO56_BW_2}"
        [NFYA_KO51_HOMER]="${NFYA_KO51_HOMER}"
        [NFYA_KO56_HOMER]="${NFYA_KO56_HOMER}"
        [NFYA_KO51_UP]="${NFYA_KO51_UP}"
        [NFYA_KO51_DOWN]="${NFYA_KO51_DOWN}"
        [NFYA_KO56_UP]="${NFYA_KO56_UP}"
        [NFYA_KO56_DOWN]="${NFYA_KO56_DOWN}"
        [NFYA_KO51_CONSENSUS]="${NFYA_KO51_CONSENSUS}"
        [NFYA_KO56_CONSENSUS]="${NFYA_KO56_CONSENSUS}"
        [NFYA_KO51_BW_1]="${NFYA_KO51_BW_1}"
        [NFYA_KO51_BW_2]="${NFYA_KO51_BW_2}"
        [NFYA_KO56_BW_1]="${NFYA_KO56_BW_1}"
        [NFYA_KO56_BW_2]="${NFYA_KO56_BW_2}"
        [WT_ATAC_CONSENSUS]="${WT_ATAC_CONSENSUS}"
        [WT_GATA1_CONSENSUS]="${WT_GATA1_CONSENSUS}"
        [WT_NFYA_CONSENSUS]="${WT_NFYA_CONSENSUS}"
        [WT_ATAC_BW_1]="${WT_ATAC_BW_1}"
        [WT_ATAC_BW_2]="${WT_ATAC_BW_2}"
        [WT_BCL11A_GATA1_NFYA]="${WT_BCL11A_GATA1_NFYA}"
        [WT_BCL11A_GATA1]="${WT_BCL11A_GATA1}"
        [WT_BCL11A_NFYA]="${WT_BCL11A_NFYA}"
        [WT_GATA1_NFYA]="${WT_GATA1_NFYA}"
        [WT_BCL11A_ONLY]="${WT_BCL11A_ONLY}"
        [WT_GATA1_ONLY]="${WT_GATA1_ONLY}"
        [WT_NFYA_ONLY]="${WT_NFYA_ONLY}"
        [WT_ATAC_ONLY]="${WT_ATAC_ONLY}"
    )

    for var in "${!FILE_VARS[@]}"; do
        path="${FILE_VARS[$var]}"
        if [[ -z "${path}" ]]; then
            log_error "Config var ${var} is not set in pipeline.config"
            missing=$((missing + 1))
        elif [[ ! -f "${path}" ]]; then
            log_error "MISSING (${var}): ${path}"
            missing=$((missing + 1))
        fi
    done

    # Check MOTIFS dir
    if [[ ! -d "${MOTIFS_DIR}" ]]; then
        log_error "MISSING MOTIFS_DIR: ${MOTIFS_DIR}"
        missing=$((missing + 1))
    fi

    # Check Python scripts
    local py_scripts=(
        "utils.py" "fig1_cd.py" "fig2b_venn.py" "fig2c_globin.py"
        "fig3bc_atac.py" "fig4_gata1.py" "fig5_nfya.py" "fig6_integration.py"
        "03_replicate_qc.py" "13_fig_qc.py" "14_fig_motif.py"
        "17_build_gained_set.py" "18_chromatin_context.py" "19_motif_scan.py"
        "22_freeze.py" "23_fig_gata1_fate.py" "24_fig_chromatin.py"
        "25_fig_edit_check.py" "26_char_offdiag.py"
        "27_fig_motif_heatmap.py" "28_fig_chromatin_composition.py"
    )
    for f in "${py_scripts[@]}"; do
        if [[ ! -f "${SCRIPT_DIR}/scripts/${f}" ]] && ! hatkit_is_plot_script "${f}"; then
            log_error "MISSING script: scripts/${f}"
            missing=$((missing + 1))
        fi
    done

    # Check bash scripts
    local sh_scripts=(
        "000_edit_check.sh"
        "01_peak_annotation.sh" "02_signal_at_peaks.sh"
        "04_atac_subclass_signal.sh" "05_cooccupancy.sh"
        "06_motif_enrichment.sh" "15_bin_signal.sh" "16_fimo_scan.sh"
        "20_perm_enrichment.sh" "21_gata1_fate.sh"
    )
    for f in "${sh_scripts[@]}"; do
        if [[ ! -f "${SCRIPT_DIR}/scripts/${f}" ]] && ! hatkit_is_plot_script "${f}"; then
            log_error "MISSING script: scripts/${f}"
            missing=$((missing + 1))
        fi
    done

    if [[ "${missing}" -gt 0 ]]; then
        log_error "${missing} missing file(s). Aborting."
        exit 1
    fi
    log_info "All input files present."
}

# ── Step runner ───────────────────────────────────────────────────────────────
# Steps listed here are kept registered (their script and run_step call remain in
# place) but are never executed — marked SKIPPED with a reason. Remove a step
# from this list to re-enable it. fig5 is bypassed because fig5_nfya.py is a
# duplicate of fig4_gata1.py and NF-YA is cut from the chapter.
declare -a BYPASS_STEPS=( "fig5" )
declare -A BYPASS_REASON=(
    ["fig5"]="fig5_nfya.py duplicates fig4_gata1.py; NF-YA cut from chapter"
)

run_step() {
    local step_name="$1"
    local script="$2"
    local description="$3"
    local log_file="${RUN_DIR}/logs/${step_name}.log"
    local step_out="${STEP_DIRS[$step_name]}"

    # --step filter
    if [[ -n "${STEP_ONLY}" && "${step_name}" != "${STEP_ONLY}" ]]; then
        log_info "SKIP  ${step_name} (--step ${STEP_ONLY})"
        state_set_status "${step_name}" "SKIPPED"
        return 0
    fi

    # Bypassed steps: kept registered (script + call remain) but never executed.
    # fig5 (fig5_nfya.py) is a byte-identical copy of fig4_gata1.py — NF-YA was
    # cut from the chapter, so the step produces mislabeled duplicate panels. We
    # keep the script for now (per decision) but do not run it; it is marked
    # SKIPPED with a reason rather than deleted, so the state is honest and the
    # step can be restored by removing it from BYPASS_STEPS.
    for _bypass in "${BYPASS_STEPS[@]}"; do
        if [[ "${step_name}" == "${_bypass}" ]]; then
            log_info "SKIP  ${step_name} (bypassed: ${BYPASS_REASON[$step_name]:-disabled})"
            state_set_status "${step_name}" "SKIPPED"
            state_set_error  "${step_name}" "${BYPASS_REASON[$step_name]:-bypassed in wrapper}"
            return 0
        fi
    done

    # HATKit v1.0: figure scripts live in the private plots repo (HATKIT_PLOTS_DIR).
    local script_path="${SCRIPT_DIR}/scripts/${script}"
    if [[ ! -f "${script_path}" ]] && hatkit_is_plot_script "${script}"; then
        if hatkit_resolve_plot "${SCRIPT_DIR}/scripts" "${script}"; then
            script_path="${HATKIT_RESOLVED}"
        else
            log_info "SKIP  ${step_name} (${script} is in the private plots repo; set HATKIT_PLOTS_DIR)"
            state_set_status "${step_name}" "SKIPPED"
            state_set_error  "${step_name}" "plotting script not installed"
            return 0
        fi
    fi

    # Rerun: skip SUCCESS steps
    if [[ -n "${RERUN_DIR}" ]]; then
        local already
        already="$(state_is_success "${step_name}")"
        if [[ "${already}" == "yes" ]]; then
            log_info "SKIP  ${step_name} (already SUCCESS)"
            return 0
        fi
    fi

    # Debug: skip if dependency failed
    if [[ "${DEBUG}" == "true" ]] && deps_failed "${step_name}"; then
        log_warn "SKIP  ${step_name} (dependency FAILED/SKIPPED)"
        state_set_status "${step_name}" "SKIPPED"
        state_set_error  "${step_name}" "Upstream dependency failed"
        return 0
    fi

    log_step_start "${step_name}"
    log_info "      ${description}"
    [[ "${VERBOSE}" == "true" ]] && log_info "      out → ${step_out}"
    [[ "${VERBOSE}" == "true" ]] && log_info "      log → ${log_file}"

    # Export step output dir for child scripts
    export STEP_OUT_DIR="${step_out}"

    if [[ "${DRY_RUN}" == "true" ]]; then
        log_info "      [dry-run] ${script_path}"
        state_set_status "${step_name}" "SKIPPED"
        return 0
    fi

    local t_start t_end duration exit_code=0
    t_start="$(date +%s)"

    if [[ "${LOCAL}" == "true" ]]; then
        # Determine interpreter from extension
        if [[ "${script}" == *.py ]]; then
            "${PYTHON_BIN:-python3}" "${script_path}" 2>&1 | tee "${log_file}" || exit_code=$?
        else
            bash "${script_path}" 2>&1 | tee "${log_file}" || exit_code=$?
        fi
    else
        local cmd
        if [[ "${script}" == *.py ]]; then
            cmd="${PYTHON_BIN:-python3} ${script_path}"
        else
            cmd="bash ${script_path}"
        fi
        mkdir -p "${RUN_DIR}/logs/lsf"
        bsub \
            -J  "${RUN_ID}_${step_name}" \
            -q  "${LSF_QUEUE_DEFAULT:-standard}" \
            -n  "${LSF_CORES_DEFAULT:-4}" \
            -R  "rusage[mem=${LSF_MEM_DEFAULT_MB:-16000}] span[hosts=1]" \
            -W  "4:00" \
            -oo "${RUN_DIR}/logs/lsf/${step_name}.out" \
            -eo "${RUN_DIR}/logs/lsf/${step_name}.err" \
            -K  \
            "${cmd}" 2>&1 | tee "${log_file}" || exit_code=$?
    fi

    t_end="$(date +%s)"; duration=$((t_end - t_start))

    if [[ "${exit_code}" -eq 0 ]]; then
        state_set_status "${step_name}" "SUCCESS"
        log_step_end "${step_name}" "SUCCESS" "${duration}"
    else
        state_set_status "${step_name}" "FAILED"
        state_set_error  "${step_name}" "Non-zero exit (code ${exit_code}) from ${script}"
        log_step_end "${step_name}" "FAILED" "${duration}"
        if [[ "${DEBUG}" == "true" ]]; then
            log_warn "DEBUG mode: continuing after failure in ${step_name}"
            return 0
        fi
        log_error "Step ${step_name} failed. See ${log_file}"
        exit 1
    fi
}

# ── Main ──────────────────────────────────────────────────────────────────────
log_info "========================================================"
log_info " Chapter 4 KO Analysis Pipeline"
log_info " Run ID     : ${RUN_ID}"
log_info " Run dir    : ${RUN_DIR}"
log_info " Local      : ${LOCAL}  |  Dry run: ${DRY_RUN}  |  Debug: ${DEBUG}"
[[ -n "${STEP_ONLY}" ]] && log_info " Step only  : ${STEP_ONLY}"
[[ -n "${RERUN_DIR}" ]] && log_info " Rerun dir  : ${RERUN_DIR}"
log_info "========================================================"

[[ "${DRY_RUN}" == "false" ]] && validate_inputs

if [[ -n "${RERUN_DIR}" ]]; then
    log_info "Rerun mode: resetting non-SUCCESS steps..."
    state_reset_nonsuccess
else
    state_init
fi

# ── Step execution ────────────────────────────────────────────────────────────

# Clone identity gate. Runs FIRST: if the clones are not what they are
# labelled, nothing downstream means anything. No dependencies; reads the RNA
# fastqs directly. Alignment-free junction k-mer counting, cached outside the
# run dir (EDIT_CHECK_CACHE_DIR) so reruns are free. Reports by default;
# EDIT_CHECK_GATE=1 makes a red flag fatal.
run_step "edit_check"  "000_edit_check.sh" \
    "BCL11A edit check: is the frameshifted transcript present? (NMD escape)"

# Genomic operations (bash)
run_step "peak_annotation"      "01_peak_annotation.sh"      \
    "HOMER annotatePeaks on all KO consensus peaks"

run_step "signal_at_peaks"      "02_signal_at_peaks.sh"      \
    "deepTools multiBigwigSummary at consensus peaks"

# Genome-wide bins must precede replicate_qc: they are the universe-free
# primary QC panel. (Dir numbers are labels, not execution order.)
run_step "bin_signal"  "15_bin_signal.sh"  "Genome-wide 1kb/5kb signal matrices"
run_step "replicate_qc"         "03_replicate_qc.py"         \
    "Replicate correlation heatmaps from signal matrix"

run_step "atac_subclass_signal" "04_atac_subclass_signal.sh" \
    "deepTools computeMatrix at WT subclass BEDs (summit reference-point)"

run_step "cooccupancy"          "05_cooccupancy.sh"          \
    "bedtools intersect KO consensus peaks vs WT subclasses"

run_step "motif_enrichment"     "06_motif_enrichment.sh"     \
    "HOMER findMotifsGenome on gained/lost peaks (WT ATAC + KO ATAC backgrounds)"

# Figure scripts (Python)
run_step "fig1"    "fig1_cd.py"          "Fig 1C+D: BCL11A expression + RNA-seq PCA"
run_step "fig2b"   "fig2b_venn.py"       "Fig 2B: DE gene overlap Venn"
run_step "fig2c"   "fig2c_globin.py"     "Fig 2C: Globin gene expression panel"
run_step "fig3"    "fig3bc_atac.py"      "Fig 3B+C: ATAC composition + candidate regions"
run_step "fig4"    "fig4_gata1.py"       "Fig 4A+B: GATA1 redistribution at WT subclasses"
run_step "fig5"    "fig5_nfya.py"        "Fig 5A+B+C: NF-YA redistribution + promoter focus"
run_step "fig6"    "fig6_integration.py" "Fig 6A+B+C: Chromatin-transcription integration"
run_step "fig_qc"  "13_fig_qc.py"        "Fig QC: replicate correlation, annotation summaries"
run_step "fig_motif" "14_fig_motif.py"   "Fig motif: motif enrichment summary plots"

# ── Chapter-5 prep: KO-only frozen inputs for cross-system comparison ─────────
# Properties of the KO data alone (vs the WT reference). Nothing here touches
# miniAID; the three-way comparison lives in Chapter 5 and consumes the frozen
# table. 18-22 (chromatin context, motif scan, perm enrichment, GATA1/NF-YA
# fate, freeze) will be added as they are built.
run_step "gained_set"  "17_build_gained_set.py" \
    "Canonical KO-gained set: clone_support, subclass, nearest gene (root artifact)"

# fimo_scan MUST follow gained_set: step 16 scans gained_set.bed, not the
# consensus peak sets it originally scanned. Dir numbers are labels, not
# execution order (bin_signal/15 already runs before replicate_qc/03). It was
# previously called in the 01-16 block and failed on a fresh run dir with
# "gained_set.bed not found"; earlier reruns masked it because a prior run had
# already left gained_set.bed on disk.
run_step "fimo_scan"   "16_fimo_scan.sh" \
    "FIMO PWM scan (BCL11A/GATA1/NF-YA) within gained-set peaks -> fimo_by_peak.tsv"

run_step "chromatin_context" "18_chromatin_context.py" \
    "ChromHMM (10+25 state) + collapsed WT mark overlap at gained set"
run_step "motif_scan"        "19_motif_scan.py" \
    "Literal BCL11A motif scan within gained peaks (fwd + reverse-complement)"
run_step "perm_enrichment"   "20_perm_enrichment.sh" \
    "GC+length-matched shuffle enrichment vs marks/subclasses (genome + candidate nulls)"

# ── LOST direction (parallel arm) ─────────────────────────────────────────────
# Same scripts, same annotators, driven by env: DIRECTION=lost makes step 17
# read the ATAC-down TSVs and write 17_lost_set/lost_set.bed with ko_lost_ IDs;
# GAINED_SET repointed at that bed makes 16/18/19/20 (which only read whatever
# GAINED_SET names) annotate the lost peaks into their _lost step dirs. These
# five scripts contain no gained/lost logic — the direction lives entirely in
# these two env vars, restored immediately after so step 21 and freeze see the
# gained defaults again.
_SAVED_GAINED_SET="${GAINED_SET:-}"
export DIRECTION="lost"
export GAINED_SET="${RUN_DIR}/17_lost_set/lost_set.bed"
run_step "lost_set"             "17_build_gained_set.py" \
    "Canonical KO-LOST set: clone_support, subclass, nearest gene (DIRECTION=lost)"
run_step "lost_fimo_scan"       "16_fimo_scan.sh" \
    "FIMO PWM scan within LOST-set peaks"
run_step "lost_chromatin_context" "18_chromatin_context.py" \
    "ChromHMM + collapsed WT mark overlap at LOST set"
run_step "lost_motif_scan"      "19_motif_scan.py" \
    "Literal BCL11A motif scan within LOST peaks"
# marks are WT-derived and direction-independent, but keep the arm self-contained:
# point the lost perm enrichment at the lost chromatin context's collapsed marks
# rather than reaching into 18_chromatin_context (the gained dir).
export MARK_COLLAPSED_DIR="${RUN_DIR}/18_lost_chromatin_context/marks_collapsed"
run_step "lost_perm_enrichment" "20_perm_enrichment.sh" \
    "Shuffle enrichment vs marks/subclasses for LOST set"
unset MARK_COLLAPSED_DIR
unset DIRECTION
if [[ -n "${_SAVED_GAINED_SET}" ]]; then
    export GAINED_SET="${_SAVED_GAINED_SET}"
else
    unset GAINED_SET
fi

# ── GATA1 fate: the 2x2. Runs ONCE, consuming BOTH sets. ──────────────────────
# GAINED_SET is back to the gained default; LOST_SET points 21 at the lost bed.
# 21 builds the opened/lost/stable classes and the {opened,lost} x {GATA1
# gained,lost} 2x2 in a single call. If lost_set.bed is absent it degrades to
# the opened-only test.
export LOST_SET="${RUN_DIR}/17_lost_set/lost_set.bed"
run_step "gata1_fate"        "21_gata1_fate.sh" \
    "GATA1 2x2 at WT BCL11A sites: {opened,lost} ATAC x {gained,lost} GATA1"
unset LOST_SET

# Render Figure 4.4 (the calibrated 2x2) from step 21's TSVs. Separate render
# step, mirroring fig_qc/fig_motif; replaces the demoted naive contrast in
# 10_fig4/. Refuses to render if step 21's outputs are the old one-directional
# schema.
run_step "fig_gata1_fate"    "23_fig_gata1_fate.py" \
    "Fig 4.4: GATA1 redistribution 2x2 + adjusted signal by ATAC fate"

# Render Figure 4.5 (chromatin context) from the GAINED arm's step 18 + 20 TSVs.
# Refuses lost-arm inputs (ko_lost_ peakIDs) so it cannot mis-render the wrong
# composition. Separate render step, mirroring fig_gata1_fate.
run_step "fig_chromatin"     "24_fig_chromatin.py" \
    "Fig 4.5: dual-background mark enrichment + chromHMM composition"

# Render Figure 4.1C (edit / allele classification) from the edit-check step.
# Emits BOTH a formatted table and a plotted panel.
run_step "fig_edit_check"    "25_fig_edit_check.py" \
    "Fig 4.1C: BCL11A edit / allele classification (table + panel)"

# Characterize the off-diagonal 2x2 cell (46 ATAC-lost x GATA1-gained sites):
# signal-regime + offset confound checks, and WT ChromHMM/mark coordinate join.
# Closes the §4.5 gap on the cell the accessibility-coupled framing does not
# explain. Cheap; reads frozen fate + WT annotation.
run_step "char_offdiag"      "26_char_offdiag.py" \
    "Characterize ATAC-lost x GATA1-gained off-diagonal (46 sites)"

# Supplement figures. Fig S4.6 focal-motif diverging heatmap (CVD-safe, x for
# not-reported) from the combined motif table; Fig S4.5 chromHMM composition
# rendered for BOTH arms into parallel gained/ and lost/ dirs.
run_step "fig_motif_heatmap"  "27_fig_motif_heatmap.py" \
    "Fig S4.6: focal TF motif enrichment heatmap (log2, CVD-safe)"
run_step "fig_chromatin_composition" "28_fig_chromatin_composition.py" \
    "Fig S4.5: chromHMM composition, gained + lost arms"

run_step "freeze"            "22_freeze.py" \
    "FREEZE: join all annotations into the Chapter-5 contract table (gained)"

# Freeze the LOST contract too (parallel to the gained freeze).
_SAVED_GAINED_SET="${GAINED_SET:-}"
export DIRECTION="lost"
export GAINED_SET="${RUN_DIR}/17_lost_set/lost_set.bed"
run_step "lost_freeze"       "22_freeze.py" \
    "FREEZE (lost): join lost-set annotations into ko_lost_frozen.tsv"
unset DIRECTION
if [[ -n "${_SAVED_GAINED_SET}" ]]; then
    export GAINED_SET="${_SAVED_GAINED_SET}"
else
    unset GAINED_SET
fi

# ── Finalise ──────────────────────────────────────────────────────────────────
state_finalize
[[ "${DEBUG}" == "true" ]] && state_print_summary

log_info "========================================================"
log_info " Pipeline complete."
log_info " Run dir : ${RUN_DIR}"
log_info " State   : ${STATE_FILE}"
log_info "========================================================"
