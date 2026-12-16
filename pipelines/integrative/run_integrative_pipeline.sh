#!/usr/bin/env bash
# Revised 2026-09-21
# =============================================================================
# run_integrative_pipeline.sh
# Chapter 7 -- integrative adjudication of the BCL11A <-> GATA1 interaction
# model across WT / KO(chronic) / miniAID(acute BCL11A) / dTAG(acute GATA1).
#
# PURE CONSUMER. Every step reads FROZEN upstream artifacts and recomputes
# none of them. Coordinate joins only (bedtools intersect on a master
# universe); never peakID string joins across systems.
#
# Subclass context is derived IN-RUN via collapse_subclasses.py against the
# read-only 8-class WT source. Nothing is frozen to a shared subclasses_bg dir.
#
# Execution order is the STEP_ORDER array below -- NOT the numeric labels.
#
# Usage:
#   ./run_integrative_pipeline.sh --step stage        # run one step
#   ./run_integrative_pipeline.sh --from membership    # run from a step onward
#   ./run_integrative_pipeline.sh                       # run the whole pipeline
#   ./run_integrative_pipeline.sh --rerun-dir latest --step wt_context
#   flags: --nfy --local --dry-run --list
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/scripts/logging.sh"
source "${SCRIPT_DIR}/scripts/utils.sh"

CONFIG_FILE="${SCRIPT_DIR}/config/pipeline.config"
[[ -f "${CONFIG_FILE}" ]] || { echo "FATAL: config not found: ${CONFIG_FILE}" >&2; exit 1; }
# Export every config var to child steps (Python reads them from os.environ).
set -a
# shellcheck disable=SC1090
source "${CONFIG_FILE}"
set +a

# ---- flags ------------------------------------------------------------------
ONLY_STEP=""
FROM_STEP=""
RERUN_DIR=""
NFY=0
LOCAL=0
DRY_RUN=0
DO_LIST=0

while [[ $# -gt 0 ]]; do
    case "$1" in
        --step)      ONLY_STEP="$2"; shift 2 ;;
        --from)      FROM_STEP="$2"; shift 2 ;;
        --rerun-dir) RERUN_DIR="$2"; shift 2 ;;
        --nfy)       NFY=1; shift ;;
        --local)     LOCAL=1; shift ;;
        --dry-run)   DRY_RUN=1; shift ;;
        --list)      DO_LIST=1; shift ;;
        -h|--help)   grep '^# ' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *)           log_err "unknown argument: $1"; exit 1 ;;
    esac
done
export NFY LOCAL

# ---- step registry ----------------------------------------------------------
# name -> script, output subdir, deps. Numbers are labels; order is STEP_ORDER.
STEP_ORDER=(stage universe membership wt_context concordance reciprocity reciprocity_class class_concordance aggregate gata1 motifs freeze)

declare -A STEP_SCRIPT=(
    [stage]=00_stage_validate.py
    [universe]=01_master_universe.py
    [membership]=02_membership_matrix.py
    [wt_context]=03_wt_context.py
    [concordance]=04_acute_chronic.py
    [reciprocity]=05_reciprocity_null.py
    [reciprocity_class]=09_reciprocity_by_class.py
    [class_concordance]=10_class_concordance.py
    [aggregate]=06_signal_aggregate.py
    [gata1]=08_gata1_occupancy.py
    [motifs]=11_class_motifs.py
    [freeze]=07_freeze.py
)
declare -A STEP_DIR=(
    [stage]=00_stage
    [universe]=01_universe
    [membership]=02_membership
    [wt_context]=03_wt_context
    [concordance]=04_concordance
    [reciprocity]=05_reciprocity
    [reciprocity_class]=09_reciprocity_class
    [class_concordance]=10_class_concordance
    [aggregate]=06_aggregate
    [gata1]=08_gata1_occupancy
    [motifs]=11_class_motifs
    [freeze]=07_freeze
)
declare -A STEP_DEPS=(
    [stage]=""
    [universe]="stage"
    [membership]="universe"
    [wt_context]="membership"
    [concordance]="membership"
    [reciprocity]="membership"
    [reciprocity_class]="membership"
    [class_concordance]="membership"
    [aggregate]="universe"
    [gata1]="aggregate"
    [motifs]="universe aggregate"
    [freeze]="membership wt_context concordance reciprocity aggregate gata1"
)

if [[ "${DO_LIST}" -eq 1 ]]; then
    log_info "registered steps (execution order):"
    for s in "${STEP_ORDER[@]}"; do
        impl="missing"
        [[ -f "${SCRIPT_DIR}/scripts/${STEP_SCRIPT[$s]}" ]] && impl="ok"
        printf '  %-12s %-26s deps: %-40s [%s]\n' \
            "${s}" "${STEP_SCRIPT[$s]}" "${STEP_DEPS[$s]:-none}" "${impl}"
    done
    exit 0
fi

# ---- resolve python ---------------------------------------------------------
# Python is resolved from the ACTIVE environment (respecting an active conda env),
# NOT via the conda-skipping load_dependency -- pandas (needed by the in-run
# collapse in step 03) lives in the conda env, not system python. Pin it in the
# config with PYTHON=... if command -v resolves the wrong interpreter.
PYTHON="${PYTHON:-$(command -v python3 || true)}"
[[ -n "${PYTHON}" ]] || { log_err "no python3 found (set PYTHON in pipeline.config)"; exit 1; }
log_info "python: ${PYTHON}"
"${PYTHON}" -c "import pandas" 2>/dev/null \
    || log_warn "pandas not importable by ${PYTHON} -- step 03 (in-run collapse) will fail; activate your conda env or set PYTHON in config"

# ---- run-dir resolution -----------------------------------------------------
: "${RUNS_ROOT:?RUNS_ROOT must be set in pipeline.config}"
mkdir -p "${RUNS_ROOT}"

if [[ -n "${RERUN_DIR}" ]]; then
    if [[ "${RERUN_DIR}" == "latest" ]]; then
        RUN_DIR="$(find "${RUNS_ROOT}" -maxdepth 1 -type d -name 'integrative_*' 2>/dev/null | sort | tail -1)"
        [[ -n "${RUN_DIR}" ]] || { log_err "no prior run to resume under ${RUNS_ROOT}"; exit 1; }
    else
        RUN_DIR="${RERUN_DIR}"
    fi
    [[ -d "${RUN_DIR}" ]] || { log_err "run dir not found: ${RUN_DIR}"; exit 1; }
    log_info "resuming: ${RUN_DIR}"
else
    RUN_DIR="${RUNS_ROOT}/integrative_$(date +%Y-%m-%d_%H%M%S)"
    log_info "new run: ${RUN_DIR}"
fi
mkdir -p "${RUN_DIR}/logs"
export RUN_DIR

STATE_FILE="${RUN_DIR}/pipeline_state.json"
[[ -f "${STATE_FILE}" ]] || echo '{}' > "${STATE_FILE}"

state_get() {
    local step="$1"
    "${PYTHON}" - "${STATE_FILE}" "${step}" <<'PY'
import json, sys
try:
    d = json.load(open(sys.argv[1]))
except Exception:
    d = {}
print(d.get(sys.argv[2], "pending"))
PY
}
state_set() {
    local step="$1" status="$2"
    "${PYTHON}" - "${STATE_FILE}" "${step}" "${status}" <<'PY'
import json, sys
f, step, status = sys.argv[1], sys.argv[2], sys.argv[3]
try:
    d = json.load(open(f))
except Exception:
    d = {}
d[step] = status
json.dump(d, open(f, "w"), indent=2)
PY
}

# ---- step runner ------------------------------------------------------------
run_step() {
    local name="$1"
    local script="${SCRIPT_DIR}/scripts/${STEP_SCRIPT[$name]}"
    local outdir="${RUN_DIR}/${STEP_DIR[$name]}"
    local logf="${RUN_DIR}/logs/${name}.log"

    if [[ ! -f "${script}" ]]; then
        log_err "[${name}] not implemented yet (${STEP_SCRIPT[$name]}) -- skipping"
        return 2
    fi
    local dep
    for dep in ${STEP_DEPS[$name]:-}; do
        local dstat
        dstat="$(state_get "${dep}")"
        if [[ "${dstat}" != "success" ]]; then
            log_err "[${name}] requires '${dep}' (status: ${dstat}) -- run it first"
            return 1
        fi
    done

    mkdir -p "${outdir}"
    local nfy_flag=""
    [[ "${NFY}" -eq 1 ]] && nfy_flag="--nfy"

    log_info "[${name}] -> ${STEP_SCRIPT[$name]}  (out: ${STEP_DIR[$name]}/)"
    if [[ "${DRY_RUN}" -eq 1 ]]; then
        log_info "[${name}] dry-run; not executing"
        return 0
    fi

    # aggregate and gata1 shell out to deeptools; resolve it the same way the
    # other pipelines do (module load + DEEPTOOLS_BIN prepend) before running them.
    if [[ "${name}" == "aggregate" || "${name}" == "gata1" ]]; then
        load_deeptools || {
            log_err "[${name}] deeptools unavailable -- set DEEPTOOLS_BIN in pipeline.config, or blank the BW_* lines to skip"
            state_set "${name}" failed
            return 1
        }
    fi

    local rc=0
    case "${script}" in
        *.py) "${PYTHON}" "${script}" --config "${CONFIG_FILE}" --run-dir "${RUN_DIR}" \
                  --out "${outdir}" ${nfy_flag} 2>&1 | tee "${logf}" || rc="${PIPESTATUS[0]}" ;;
        *.sh) bash "${script}" --config "${CONFIG_FILE}" --run-dir "${RUN_DIR}" \
                  --out "${outdir}" ${nfy_flag} 2>&1 | tee "${logf}" || rc="${PIPESTATUS[0]}" ;;
    esac

    if [[ "${rc}" -eq 0 ]]; then
        state_set "${name}" success
        log_ok "[${name}] done"
    else
        state_set "${name}" failed
        log_err "[${name}] FAILED (rc=${rc}) -- see ${logf}"
        return "${rc}"
    fi
}

# ---- select which steps to run ---------------------------------------------
run_list=()
if [[ -n "${ONLY_STEP}" ]]; then
    [[ -n "${STEP_SCRIPT[$ONLY_STEP]:-}" ]] || { log_err "unknown step: ${ONLY_STEP}"; exit 1; }
    run_list=("${ONLY_STEP}")
elif [[ -n "${FROM_STEP}" ]]; then
    seen=0
    for s in "${STEP_ORDER[@]}"; do
        [[ "${s}" == "${FROM_STEP}" ]] && seen=1
        [[ "${seen}" -eq 1 ]] && run_list+=("${s}")
    done
    [[ "${#run_list[@]}" -gt 0 ]] || { log_err "unknown step: ${FROM_STEP}"; exit 1; }
else
    run_list=("${STEP_ORDER[@]}")
fi

hr
log_info "run dir : ${RUN_DIR}"
log_info "steps   : ${run_list[*]}"
log_info "nfy     : ${NFY}   local: ${LOCAL}   dry-run: ${DRY_RUN}"
hr

for s in "${run_list[@]}"; do
    # On a full/from run, skip already-successful steps (resume semantics).
    if [[ -z "${ONLY_STEP}" && "$(state_get "${s}")" == "success" ]]; then
        log_info "[${s}] already success -- skipping (use --step ${s} to force)"
        continue
    fi
    run_step "${s}" || { rc=$?; [[ "${rc}" -eq 2 ]] && { log_warn "stopping at first unimplemented step"; break; }; exit "${rc}"; }
done

hr
log_ok "pipeline run complete: ${RUN_DIR}"
