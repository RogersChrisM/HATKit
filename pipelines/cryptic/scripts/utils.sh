#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — shared utils default to <repo>/lib/shell_utils.sh
# =============================================================================
# lib/utils.sh — cryptic-pipeline shim.
#
# Sources, in order:
#   1. lib/logging.sh          vendored log_info/log_step_start/... (the shared
#                              ~/shell/utils.sh has no logging)
#   2. ~/shell/utils.sh        the canonical shared load_dependency(TOOL)
#
# then adds what the shared file lacks for THIS pipeline:
#   load_module <module/ver> [cmd]   version-pinned module load + `command -v`
#                                    verify — needed because the shared
#                                    load_dependency loads by tool name only and
#                                    can't pin versions or handle module!=binary
#                                    (ucsc->liftOver, meme->fimo, homer->
#                                    annotatePeaks.pl, deeptools->computeMatrix,
#                                    R/4.4.0->Rscript). This codifies the direct
#                                    `module load` + `command -v` workaround
#                                    established during the Descartes work.
#   load_deeptools                   deeptools conda-env load + DEEPTOOLS_BIN
#   die / require_file / require_dir / bootstrap_config
#
# Override the shared-utils path with SHELL_UTILS in pipeline.config.
# =============================================================================

_UTILS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# 1. logging (vendored)
# shellcheck source=logging.sh
source "${_UTILS_DIR}/logging.sh"

# 2. shared load_dependency
_SHELL_UTILS="${SHELL_UTILS:-${HATKIT_ROOT:-$(cd "${_UTILS_DIR}/../../.." && pwd)}/lib/shell_utils.sh}"
if [[ ! -f "${_SHELL_UTILS}" ]]; then
    log_error "shared utils not found: ${_SHELL_UTILS} (set SHELL_UTILS in pipeline.config)"
    exit 1
fi
# Source defensively: ~/shell/utils.sh is not necessarily written for
# `set -euo pipefail`. A trailing non-zero command or an unset-var reference at
# source time would otherwise make the strict-mode caller exit SILENTLY before
# it does anything. Save/relax e+u around the source, restore, then verify.
_had_e=0; _had_u=0
[[ $- == *e* ]] && _had_e=1
[[ $- == *u* ]] && _had_u=1
set +eu
# shellcheck disable=SC1090
source "${_SHELL_UTILS}"
[[ "${_had_e}" -eq 1 ]] && set -e
[[ "${_had_u}" -eq 1 ]] && set -u
if ! declare -F load_dependency >/dev/null 2>&1; then
    log_error "load_dependency not defined after sourcing ${_SHELL_UTILS}"
    exit 1
fi

# --- guards ------------------------------------------------------------------
declare -F die >/dev/null 2>&1 || die() { log_error "$*"; exit 1; }
require_file() { local p="$1" l="${2:-file}"; [[ -f "${p}" ]] || { log_error "Required ${l} not found: ${p}"; exit 1; }; }
require_dir()  { local p="$1" l="${2:-directory}"; [[ -d "${p}" ]] || { log_error "Required ${l} not found: ${p}"; exit 1; }; }

# --- load_module: version-pinned module load + command verify ----------------
# load_module <module/version> [verify_cmd]   (verify_cmd defaults to module base)
load_module() {
    local mod="$1" cmd="${2:-${1%%/*}}"
    [[ -z "${mod}" ]] && { log_error "load_module: no module given"; return 1; }
    module load "${mod}" 2>/dev/null || true
    if command -v "${cmd}" &>/dev/null; then
        log_info "loaded ${mod} (${cmd} -> $(command -v "${cmd}"))"
        return 0
    fi
    log_warn "could not load ${mod} (verify '${cmd}'); step will error if it needs it"
    return 1
}

# --- load_deeptools ----------------------------------------------------------
# deeptools/3.5.6 loads via a conda env (exposes computeMatrix/bigwigAverage,
# no 'deeptools' command): module load then prepend DEEPTOOLS_BIN. MUST run in
# the wrapper before any Python step that shells out to computeMatrix.
load_deeptools() {
    [[ -z "${DEEPTOOLS_BIN:-}" ]] && { log_error "load_deeptools: DEEPTOOLS_BIN not set (pipeline.config)"; return 1; }
    module load "${DEEPTOOLS_MODULE:-deeptools/3.5.6}" 2>/dev/null || true
    export PATH="${DEEPTOOLS_BIN}:${PATH}"
    command -v computeMatrix &>/dev/null || { log_error "computeMatrix not found after deeptools load"; return 1; }
    log_info "deeptools loaded: computeMatrix -> $(command -v computeMatrix)"
    return 0
}

# --- bootstrap_config (cryptic-specific) -------------------------------------
# Always source pipeline.config so a step sees EVERY config var (incl. bash
# arrays like DB_NAMES/CORCES_CELL_TYPES, which cannot be exported to child
# processes). The wrapper's exports cover the Python steps (os.environ); bash
# steps get the full set here. Config is pure assignments, so re-sourcing when
# wrapper-driven is harmless and idempotent.
bootstrap_config() {
    local cfg="${_UTILS_DIR}/../config/pipeline.config"
    [[ -f "${cfg}" ]] || { log_error "config not found: ${cfg}"; return 1; }
    # shellcheck disable=SC1090
    source "${cfg}"
    : "${RUN_DIR:=$(pwd)}"; export RUN_DIR
    : "${DATA:=${RUN_DIR}/data}"; export DATA
}
