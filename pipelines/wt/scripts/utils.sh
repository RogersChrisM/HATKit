#!/usr/bin/env bash
# utils.sh — shared utilities for the WT analysis pipeline
# Source this file; do not execute directly.
#
# Provides:
#   load_dependency       <module_name>          — load an HPC module
#   validate_samples_tsv  <tsv_path>             — verify all input files exist
#   submit_job            <step_name> <script>   — submit or run a step
#   state_init            <run_dir>              — initialize pipeline_state.json
#   state_update          <step> <status> [msg]  — update a step's status in JSON
#   state_get             <step> <field>         — read a field from JSON state
#   get_step_deps         <step_name>            — echo space-separated dep list
#
# Requires: logging.sh sourced first, or sources it internally.
# Expects the following env vars set by the wrapper before sourcing:
#   PIPELINE_CONFIG   — path to pipeline.config
#   RUN_DIR           — path to the current dated output directory
#   PIPELINE_LOG_FILE — path to run.log
#   LSF_MODE          — "true" (default) or "false" (--local)
#   VERBOSE           — "true" or "false"
#   DEBUG_MODE        — "true" or "false"
#   RUN_ID            — unique identifier for this run

# Source logging if not already loaded
_UTILS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if ! declare -f log_info &>/dev/null; then
    # shellcheck source=logging.sh
    source "${_UTILS_DIR}/logging.sh"
fi

# Source pipeline.config so every script that sources utils.sh receives the full
# config natively — most importantly the BIN_SIZES *array*, which cannot be
# passed through the environment, and module-version vars like DEEPTOOLS_VERSION.
# Guarded + idempotent; PIPELINE_CONFIG is exported by the wrapper. (.py/.R steps
# do not source this — they read exported scalars from the environment instead.)
if [[ -n "${PIPELINE_CONFIG:-}" && -f "${PIPELINE_CONFIG:-}" ]]; then
    # shellcheck source=../config/pipeline.config
    source "${PIPELINE_CONFIG}"
fi

# ---------------------------------------------------------------------------
# Module loading
# ---------------------------------------------------------------------------

# load_dependency <module_name>
# Loads an environment module, logging success or failure.
# If the module is already loaded, this is a no-op.
load_dependency() {
    local module="$1"
    if [[ -z "$module" ]]; then
        log_error "load_dependency called with no module name"
        return 1
    fi

    # If there is no environment-modules system (e.g. running --local on a
    # workstation), don't emit scary ERRORs — assume the tool is on PATH and let
    # the actual command fail later with a clear message if it isn't there.
    if ! command -v module &>/dev/null; then
        [[ "${VERBOSE:-false}" == "true" ]] && \
            log_info "No 'module' command available; assuming '${module}' is on PATH"
        return 0
    fi

    # Check if already loaded to avoid redundant loads
    if module list 2>&1 | grep -qF "$module"; then
        [[ "${VERBOSE:-false}" == "true" ]] && log_info "Module already loaded: ${module}"
        return 0
    fi

    log_info "Loading module: ${module}"
    if module load "$module" 2>/dev/null; then
        log_info "Module loaded: ${module}"
        return 0
    else
        log_error "Failed to load module: ${module}"
        return 1
    fi
}

# require_tool <tool> [test-args...]
# Verify a tool can actually EXECUTE, not merely be on PATH. A binary can be on
# PATH yet fail to start because of a runtime library mismatch (classically a
# missing GLIBCXX_* from an out-of-date gcc/libstdc++ on LD_LIBRARY_PATH). This
# runs the tool (e.g. `bedtools --version`) and aborts the step immediately with
# the real error, instead of letting best-effort loops swallow it and fail many
# minutes later with a misleading "no results" message.
# Under --local, module loads accumulate across steps, so an earlier step can
# shadow a library a later step needs — this catches that at the point of use.
# First version: 2026-06-30
require_tool() {
    local tool="$1"; shift
    if ! command -v "$tool" &>/dev/null; then
        log_error "Required tool not found on PATH: ${tool}"
        return 1
    fi
    local out
    if ! out="$("$tool" "$@" 2>&1)"; then
        log_error "Tool '${tool}' is on PATH but cannot execute:"
        log_error "    ${out}"
        log_error "This is a runtime library/module mismatch, not a data problem."
        log_error "    (e.g. a missing GLIBCXX_* — bedtools needs GLIBCXX_3.4.29 from gcc >= 11.1)."
        log_error "    Load a '${tool}' build with a compatible libstdc++ before this step."
        log_error "    Under --local, module loads accumulate: an earlier step may have loaded an"
        log_error "    older gcc that shadows the correct library. Check 'module list' at failure."
        return 1
    fi
    return 0
}

# canonical_peaks_for <assay> <raw_bed>
# Resolve a consensus-peaks path to the canonical-contig-restricted copy produced
# by the canonical_peaks step (00b_canonical_peaks.sh). Echoes ONLY the path on
# stdout so it is safe inside $( ... ) capture; any warning goes to stderr. Falls
# back to the raw path (with a stderr warning) if the canonical bed is absent, so
# a single-step or partial run still works instead of hard-failing.
canonical_peaks_for() {
    local assay_lower canon
    assay_lower=$(printf '%s' "$1" | tr '[:upper:]' '[:lower:]')
    canon="${RUN_DIR}/00_canonical_peaks/${assay_lower}_consensus_canonical.bed"
    if [[ -f "$canon" ]]; then
        printf '%s\n' "$canon"
    else
        printf '%s\n' "$2"
        log_warn "canonical peaks not found for ${1} (${canon}); using raw peaks — run the canonical_peaks step first" >&2
    fi
}

# ---------------------------------------------------------------------------
# Input validation
# ---------------------------------------------------------------------------

# validate_samples_tsv <tsv_path>
#
# Reads config/samples.tsv and verifies that every file path in the
# bam, bw, and consensus_peaks columns exists on disk.
#
# - Relative paths are resolved relative to INVOCATION_DIR (the directory the
#   wrapper was called from), falling back to WRAPPER_DIR if not set.
# - All missing files are accumulated before failing, so you see the full
#   picture in a single run rather than fixing one missing file at a time.
# - Returns 0 if all files are found, 1 otherwise.
#
# NOTE: call this in a tested context (e.g. `validate_samples_tsv "$f" || ...`).
# Its error accumulation relies on `set -e` being suppressed inside a function
# whose return value is tested; called as a bare statement, a missing column
# would abort via set -e rather than reporting cleanly.
validate_samples_tsv() {
    local tsv="$1"
    local resolve_base="${INVOCATION_DIR:-${WRAPPER_DIR:-$(pwd)}}"
    local missing=()
    local checked=0

    if [[ ! -f "$tsv" ]]; then
        log_error "validate_samples_tsv: TSV not found: ${tsv}"
        return 1
    fi

    # Identify column indices from the header (tab-separated, 1-based)
    local header
    header=$(head -n1 "$tsv")

    local bam_col bw_col peaks_col
    bam_col=$(echo "$header"   | tr "\t" "\n" | grep -n "^bam$"             | cut -d: -f1)
    bw_col=$(echo "$header"    | tr "\t" "\n" | grep -n "^bw$"              | cut -d: -f1)
    peaks_col=$(echo "$header" | tr "\t" "\n" | grep -n "^consensus_peaks$" | cut -d: -f1)

    if [[ -z "$bam_col" || -z "$bw_col" || -z "$peaks_col" ]]; then
        log_error "validate_samples_tsv: could not locate required columns (bam, bw, consensus_peaks) in header:"
        log_error "  Header: ${header}"
        return 1
    fi

    [[ "${VERBOSE:-false}" == "true" ]] && \
        log_info "validate_samples_tsv: columns — bam=${bam_col} bw=${bw_col} peaks=${peaks_col}"

    # Read data rows (skip header)
    while IFS=$'\t' read -r -a fields; do
        local bam_path bw_path peaks_path
        bam_path="${fields[$((bam_col - 1))]}"
        bw_path="${fields[$((bw_col - 1))]}"
        peaks_path="${fields[$((peaks_col - 1))]}"

        for path in "$bam_path" "$bw_path" "$peaks_path"; do
            # Resolve relative paths against WRAPPER_DIR
            local resolved
            if [[ "$path" = /* ]]; then
                resolved="$path"
            else
                resolved="${resolve_base}/${path}"
            fi

            (( checked++ ))
            if [[ ! -f "$resolved" ]]; then
                missing+=("$resolved")
            fi
        done
    done < <(tail -n +2 "$tsv")

    if [[ ${#missing[@]} -gt 0 ]]; then
        log_error "validate_samples_tsv: ${#missing[@]} missing file(s) (checked ${checked}):"
        for f in "${missing[@]}"; do
            log_error "  MISSING: ${f}"
        done
        return 1
    fi

    log_info "validate_samples_tsv: all ${checked} input files verified OK"
    return 0
}

# ---------------------------------------------------------------------------
# LSF job submission
# ---------------------------------------------------------------------------

# submit_job <step_name> <script_path> [key=value ...]
#
# Key=value overrides (all optional):
#   mem=<MB>          memory in MB         (default: LSF_MEM_DEFAULT_MB from config)
#   cores=<N>         CPU cores            (default: LSF_CORES_DEFAULT)
#   queue=<name>      LSF queue            (default: LSF_QUEUE_DEFAULT)
#   extra_bsub=<str>  additional bsub args (default: none)
#
# In --local mode (LSF_MODE=false), runs the script directly via bash.
# In LSF mode, submits synchronously via bsub -K and captures output.
# Returns the exit code of the job or local process.
#
# NOTE: the wrapper invokes this as `if submit_job ...; then`, which suppresses
# `set -e` for the whole function — step failures propagate via the RETURN VALUE,
# not via set -e. Preserve that contract; don't rely on set -e aborting here.
submit_job() {
    local step_name="$1"
    local script_path="$2"
    shift 2

    # Parse optional key=value overrides
    local mem="${LSF_MEM_DEFAULT_MB:-8000}"
    local cores="${LSF_CORES_DEFAULT:-4}"
    local queue="${LSF_QUEUE_DEFAULT:-standard}"
    local extra_bsub=""

    for arg in "$@"; do
        case "$arg" in
            mem=*)       mem="${arg#mem=}"       ;;
            cores=*)     cores="${arg#cores=}"   ;;
            queue=*)     queue="${arg#queue=}"   ;;
            extra_bsub=*)extra_bsub="${arg#extra_bsub=}" ;;
            *) log_warn "submit_job: unknown override '${arg}' for step ${step_name}" ;;
        esac
    done

    if [[ ! -f "$script_path" ]]; then
        log_error "submit_job: script not found: ${script_path}"
        return 1
    fi

    local step_log="${RUN_DIR}/logs/step_${step_name}.log"
    local lsf_out="${RUN_DIR}/logs/lsf/${step_name}.out"
    local lsf_err="${RUN_DIR}/logs/lsf/${step_name}.err"
    mkdir -p "${RUN_DIR}/logs/lsf"

    if [[ "${LSF_MODE:-true}" == "false" ]]; then
        # ------- Local mode -------
        log_info "Running step ${step_name} locally (--local mode)"
        # Load interpreter module if needed
        case "$script_path" in
            *.R)  load_dependency "${R_VERSION:-R/4.4.0}" ;;
            *.py) load_dependency "${PYTHON_VERSION:-python/3.9.9}"  ;;
        esac
        case "$script_path" in *.R) Rscript "$script_path" ;; *.py) python3 "$script_path" ;; *) bash "$script_path" ;; esac > "$step_log" 2>&1
        return $?
    fi

    # ------- LSF mode -------
    local job_name="${RUN_ID}-${step_name}"

    local bsub_cmd=(
        bsub
        -P "${LSF_PROJECT}"
        -q "$queue"
        -J "$job_name"
        -n "$cores"
        -R "span[hosts=1]"
        -R "rusage[mem=${mem}]"
        -oo "$lsf_out"
        -eo "$lsf_err"
        -K
    )

    # Append any extra bsub flags passed by the caller
    if [[ -n "$extra_bsub" ]]; then
        # Word-split intentional here — caller passes space-separated flags
        # shellcheck disable=SC2206
        bsub_cmd+=($extra_bsub)
    fi

    case "$script_path" in *.R) bsub_cmd+=("Rscript" "$script_path") ;; *.py) bsub_cmd+=("python3" "$script_path") ;; *) bsub_cmd+=("bash" "$script_path") ;; esac

    log_info "Submitting LSF job for step ${step_name}: queue=${queue} mem=${mem}MB cores=${cores}"
    [[ "${VERBOSE:-false}" == "true" ]] && log_info "bsub command: ${bsub_cmd[*]}"

    # Run bsub; capture combined stdout+stderr for the wrapper log; tee to step log
    "${bsub_cmd[@]}" 2>&1 | tee "$step_log"
    local exit_code="${PIPESTATUS[0]}"

    if [[ $exit_code -ne 0 ]]; then
        log_error "LSF job failed for step ${step_name} (exit code: ${exit_code})"
        log_error "Check: ${lsf_err}"
    fi

    return $exit_code
}

# ---------------------------------------------------------------------------
# Pipeline state management  (pipeline_state.json)
# ---------------------------------------------------------------------------
# We use Python for JSON manipulation to avoid a jq dependency.

# state_init <run_dir>
# Creates a fresh pipeline_state.json in <run_dir>.
state_init() {
    local run_dir="$1"
    local state_file="${run_dir}/pipeline_state.json"

    python3 - <<PYEOF
import json, datetime, os

steps = [
    # merge_bigwigs is intentionally NOT tracked: it runs out-of-band via
    # --merge-bigwigs (separate invocation, dummy RUN_DIR) and is never part of
    # the sequential pipeline, so tracking it would leave it perpetually PENDING
    # in every run summary. Its prerequisite status is enforced by file-existence
    # checks in the steps that consume the merged bigWigs.
    "sample_qc",
    "canonical_peaks",
    "selfmotif_qc",
    "peak_annotation",
    "signal_at_peaks",
    "metaplots",
    "cooccupancy",
    "subclass_accessibility",
    "anchor_heatmap",
    "annotation_summary",
    "permutation",
    "motif_enrichment",
    "motif_scanning",
    "arm2_motif_funnel",
    "motif_density",
    "motif_centered",
    "occupancy_distribution",
    "motif_autonomy",
    "bins",
    "bin_analyses",
    "figures",
]

state = {
    "run_id": os.environ.get("RUN_ID", "unknown"),
    "start_time": datetime.datetime.now().isoformat(),
    "end_time": None,
    "overall_status": "RUNNING",
    "steps": {
        s: {
            "status": "PENDING",
            "start_time": None,
            "end_time": None,
            "duration_seconds": None,
            "error": None,
            "log": None,
        }
        for s in steps
    },
}

with open("${state_file}", "w") as f:
    json.dump(state, f, indent=2)

print("State file initialized: ${state_file}")
PYEOF
}

# state_update <step_name> <status> [error_message]
# status: PENDING | RUNNING | SUCCESS | FAILED | SKIPPED
state_update() {
    local step="$1"
    local status="$2"
    local error_msg="${3:-}"
    local state_file="${RUN_DIR}/pipeline_state.json"

    python3 - <<PYEOF
import json, datetime

state_file = "${state_file}"
step       = "${step}"
status     = "${status}"
error_msg  = """${error_msg}"""

with open(state_file) as f:
    state = json.load(f)

now = datetime.datetime.now().isoformat()

if step not in state["steps"]:
    print(f"WARNING: unknown step '{step}' in state_update")
else:
    s = state["steps"][step]
    s["status"] = status

    if status == "RUNNING":
        s["start_time"] = now
    elif status in ("SUCCESS", "FAILED", "SKIPPED"):
        s["end_time"] = now
        if s.get("start_time"):
            from datetime import datetime as dt
            def _parse_iso(x):
                for fmt in ("%Y-%m-%dT%H:%M:%S.%f", "%Y-%m-%dT%H:%M:%S"):
                    try:
                        return dt.strptime(x, fmt)
                    except ValueError:
                        pass
                raise ValueError("unparseable timestamp: " + x)
            start = _parse_iso(s["start_time"])
            end   = _parse_iso(now)
            s["duration_seconds"] = round((end - start).total_seconds(), 1)
        if error_msg:
            s["error"] = error_msg
        s["log"] = f"logs/step_{step}.log"

with open(state_file, "w") as f:
    json.dump(state, f, indent=2)
PYEOF
}

# state_finalize <overall_status>
# Sets top-level end_time and overall_status in the JSON.
state_finalize() {
    local overall_status="$1"
    local state_file="${RUN_DIR}/pipeline_state.json"

    python3 - <<PYEOF
import json, datetime

state_file     = "${state_file}"
overall_status = "${overall_status}"

with open(state_file) as f:
    state = json.load(f)

state["end_time"]       = datetime.datetime.now().isoformat()
state["overall_status"] = overall_status

with open(state_file, "w") as f:
    json.dump(state, f, indent=2)
PYEOF
}

# state_summary — prints a human-readable step summary (used by --debug)
state_summary() {
    local state_file="${RUN_DIR}/pipeline_state.json"
    python3 - <<PYEOF
import json

with open("${state_file}") as f:
    state = json.load(f)

counts = {"SUCCESS": 0, "FAILED": 0, "SKIPPED": 0, "PENDING": 0, "RUNNING": 0}
print("\n=== Pipeline Run Summary ===")
print(f"Run ID : {state['run_id']}")
print(f"Status : {state['overall_status']}")
print(f"Started: {state['start_time']}")
print(f"Ended  : {state.get('end_time', 'N/A')}")
print("\nStep Results:")
for step, info in state["steps"].items():
    status = info["status"]
    counts[status] = counts.get(status, 0) + 1
    dur = f"  ({info['duration_seconds']}s)" if info["duration_seconds"] else ""
    err = f"  ERROR: {info['error']}" if info.get("error") else ""
    print(f"  {step:<30} {status}{dur}{err}")

print(f"\nTotals: SUCCESS={counts['SUCCESS']}  FAILED={counts['FAILED']}  SKIPPED={counts['SKIPPED']}  PENDING={counts['PENDING']}")
PYEOF
}

# ---------------------------------------------------------------------------
# Dependency graph
# ---------------------------------------------------------------------------
# Static; encodes the structural knowledge from the spec.
# get_step_deps <step_name>
# Echoes space-separated list of dependency step names (empty = no deps).

declare -A _STEP_DEPS=(
    [merge_bigwigs]=""
    [sample_qc]=""
    [canonical_peaks]=""
    [selfmotif_qc]="canonical_peaks"
    [peak_annotation]="canonical_peaks"
    [signal_at_peaks]="canonical_peaks"
    [metaplots]="merge_bigwigs peak_annotation"
    [cooccupancy]="peak_annotation"
    [subclass_accessibility]="cooccupancy"
    [anchor_heatmap]="cooccupancy"
    [annotation_summary]="peak_annotation cooccupancy"
    [permutation]="cooccupancy"
    [motif_enrichment]="cooccupancy"
    [motif_scanning]="cooccupancy"
    [arm2_motif_funnel]="cooccupancy"
    [motif_density]="motif_scanning"
    [motif_centered]="motif_scanning merge_bigwigs"
    [occupancy_distribution]="signal_at_peaks cooccupancy"
    [motif_autonomy]="signal_at_peaks"
    [bins]=""
    [bin_analyses]="bins"
    [figures]="peak_annotation metaplots cooccupancy permutation motif_enrichment motif_scanning motif_density motif_centered occupancy_distribution bin_analyses"
)

get_step_deps() {
    local step="$1"
    echo "${_STEP_DEPS[$step]:-}"
}

# get_all_steps — echoes the canonical ordered step list (excluding merge_bigwigs)
get_all_steps() {
    echo "sample_qc canonical_peaks selfmotif_qc peak_annotation signal_at_peaks metaplots cooccupancy subclass_accessibility anchor_heatmap annotation_summary permutation motif_enrichment motif_scanning arm2_motif_funnel motif_density motif_centered occupancy_distribution motif_autonomy bins bin_analyses figures"
}

# =============================================================================
# Subclass collapse (NF-YA-inclusive 8-class  ->  NF-YA-exclusive 4-class)
# =============================================================================
# WT-local analog of the KO pipeline's build_collapsed_subclass_beds /
# SUBCLASS_COLLAPSE_MAP (utils.py). Method matches KO exactly: BED-LEVEL COLLAPSE
# from the 8-class source, NOT native-dual assignment. The 4-class set is the
# PRIMARY (top-level) output; the 8-class source is shelved in an nfya/ subdir.
#
# Collapse map (full -> NF-YA-free), verified against KO utils.py:
#   bcl11a_gata1_nfya -> bcl11a_gata1     nfya_only -> atac_only
#   bcl11a_nfya       -> bcl11a_only      (the 4 already-exclusive pass through)
#   gata1_nfya        -> gata1_only
# nfya_only folds into atac_only: with NF-YA out of scope, an ATAC+NF-YA-only
# peak carries no distinguishing factor and is indistinguishable from unbound.
#
# Guard: the two file sets are distinguishable ONLY by the four NF-YA-aware names
# (nfya_only, bcl11a_nfya, gata1_nfya, bcl11a_gata1_nfya) — the 4-class names are
# a strict subset of the 8-class names, so a name-only check accepts the wrong
# set. classify_subclass_dir keys on presence of the NF-YA-aware BEDs.

# Space-separated for bash portability (assoc-array iteration order is unstable).
WT_FULL_SUBCLASSES="bcl11a_only gata1_only nfya_only bcl11a_gata1 bcl11a_nfya gata1_nfya bcl11a_gata1_nfya atac_only"
WT_BG_SUBCLASSES="bcl11a_only gata1_only bcl11a_gata1 atac_only"
WT_NFYA_AWARE_SUBCLASSES="nfya_only bcl11a_nfya gata1_nfya bcl11a_gata1_nfya"

# full_class -> collapsed_class
collapse_target() {
    case "$1" in
        bcl11a_gata1_nfya) echo "bcl11a_gata1" ;;
        bcl11a_gata1)      echo "bcl11a_gata1" ;;
        bcl11a_nfya)       echo "bcl11a_only" ;;
        bcl11a_only)       echo "bcl11a_only" ;;
        gata1_nfya)        echo "gata1_only" ;;
        gata1_only)        echo "gata1_only" ;;
        nfya_only)         echo "atac_only" ;;
        atac_only)         echo "atac_only" ;;
        *) echo "" ;;
    esac
}

# classify_subclass_dir <dir> -> echoes nfya_inclusive | nfya_exclusive | unknown
# Presence of ANY NF-YA-aware BED => the 8-class source. Exactly the 4 BG names
# and none NF-YA-aware => the collapsed set. Anything else => unknown.
classify_subclass_dir() {
    local d="$1" c has_aware=0 has_all_bg=1
    for c in $WT_NFYA_AWARE_SUBCLASSES; do
        [[ -s "${d}/${c}.bed" ]] && has_aware=1
    done
    if [[ "$has_aware" -eq 1 ]]; then echo "nfya_inclusive"; return; fi
    for c in $WT_BG_SUBCLASSES; do
        [[ -s "${d}/${c}.bed" ]] || has_all_bg=0
    done
    if [[ "$has_all_bg" -eq 1 ]]; then echo "nfya_exclusive"; return; fi
    echo "unknown"
}

# collapse_subclasses <src_8class_dir> <out_4class_dir>
# Concatenate each 8-class BED into its collapsed target, sort, and dedup by
# exact coordinate (concat + sort + uniq — matches KO's concat-no-merge standard,
# which conserves both region count AND bp on disjoint MACS2 peaks). Emits the
# four 4-class BEDs plus a collapse_manifest.tsv. Returns nonzero on any failure.
collapse_subclasses() {
    local src="$1" out="$2" full bg
    mkdir -p "$out"
    # start each collapsed BED empty
    for bg in $WT_BG_SUBCLASSES; do : > "${out}/${bg}.bed"; done
    for full in $WT_FULL_SUBCLASSES; do
        [[ -s "${src}/${full}.bed" ]] || continue
        bg="$(collapse_target "$full")"
        [[ -n "$bg" ]] || { log_error "collapse_subclasses: no target for '${full}'"; return 1; }
        cat "${src}/${full}.bed" >> "${out}/${bg}.bed"
    done
    # sort + dedup by coordinate (cols 1-3); preserve name col if present
    local bgbed
    for bg in $WT_BG_SUBCLASSES; do
        bgbed="${out}/${bg}.bed"
        sort -k1,1 -k2,2n -u "$bgbed" > "${bgbed}.tmp" && mv "${bgbed}.tmp" "$bgbed"
    done
    # manifest
    local man="${out}/collapse_manifest.tsv"
    printf 'full_class\tcollapsed_class\tn_full\n' > "$man"
    for full in $WT_FULL_SUBCLASSES; do
        local nf; nf=$([[ -s "${src}/${full}.bed" ]] && wc -l < "${src}/${full}.bed" || echo 0)
        printf '%s\t%s\t%s\n' "$full" "$(collapse_target "$full")" "$nf" >> "$man"
    done
    return 0
}
