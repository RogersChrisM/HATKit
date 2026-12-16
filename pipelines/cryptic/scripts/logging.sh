#!/usr/bin/env bash
# =============================================================================
# logging.sh — structured logging for the pipeline.
# Sourced by lib/utils.sh; do NOT execute directly.
# ALL human-readable output goes to STDERR so logging functions are safe to
# call inside $(...) command substitution. Optional plain-text mirror to
# ${PIPELINE_LOG_FILE} (run.log). (Ported verbatim from the miniAID pipeline.)
# =============================================================================
_LOG_RESET="\033[0m"; _LOG_BOLD="\033[1m"
_LOG_CYAN="\033[0;36m"; _LOG_YELLOW="\033[0;33m"; _LOG_RED="\033[0;31m"
_LOG_GREEN="\033[0;32m"; _LOG_MAGENTA="\033[0;35m"

_log_ts() { date +"%Y-%m-%dT%H:%M:%S"; }

_log_write() {
    local level="$1" color="$2" msg="$3" ts; ts=$(_log_ts)
    local plain="[${ts}] [${level}] ${msg}"
    if [[ -t 2 ]]; then
        echo -e "${color}${_LOG_BOLD}[${ts}] [${level}]${_LOG_RESET} ${msg}" >&2
    else
        echo "${plain}" >&2
    fi
    if [[ -n "${PIPELINE_LOG_FILE:-}" ]]; then
        echo "${plain}" >> "${PIPELINE_LOG_FILE}" 2>/dev/null || true
    fi
    return 0
}

log_info()  { _log_write "INFO " "${_LOG_CYAN}"   "$1"; }
log_warn()  { _log_write "WARN " "${_LOG_YELLOW}" "$1"; }
log_error() { _log_write "ERROR" "${_LOG_RED}"    "$1"; }

log_step_start() {
    local step="$1" desc="${2:-}" ts; ts=$(_log_ts)
    local plain="[${ts}] >>> [STEP ] START  ${step}${desc:+  — ${desc}}"
    if [[ -t 2 ]]; then echo -e "${_LOG_MAGENTA}${_LOG_BOLD}${plain}${_LOG_RESET}" >&2
    else echo "${plain}" >&2; fi
    [[ -n "${PIPELINE_LOG_FILE:-}" ]] && echo "${plain}" >> "${PIPELINE_LOG_FILE}" 2>/dev/null || true
    return 0
}

log_step_end() {
    local step="$1" status="${2:-SUCCESS}" duration="${3:-}" ts; ts=$(_log_ts)
    local color; case "${status}" in
        SUCCESS) color="${_LOG_GREEN}" ;; FAILED) color="${_LOG_RED}" ;;
        SKIPPED) color="${_LOG_YELLOW}" ;; *) color="" ;; esac
    local msg="[${ts}] [STEP ] ${status}  ${step}${duration:+  (${duration}s)}"
    if [[ -t 2 ]]; then echo -e "${color}${_LOG_BOLD}${msg}${_LOG_RESET}" >&2
    else echo "${msg}" >&2; fi
    [[ -n "${PIPELINE_LOG_FILE:-}" ]] && echo "${msg}" >> "${PIPELINE_LOG_FILE}" 2>/dev/null || true
    return 0
}
