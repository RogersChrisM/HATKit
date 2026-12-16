#!/usr/bin/env bash
# =============================================================================
# logging.sh — structured logging for BCL11A-miniAID pipeline
# Sourced by utils.sh; do NOT execute directly.
#
# ── CHANGE (2026-07-16): ALL human-readable output now goes to STDERR ────────
# Previously _log_write echoed to stdout. That made every logging function
# unsafe to call inside command substitution: a function that both logged and
# `echo`ed a return value had its log lines captured into the caller's
# variable. This is exactly what silently disabled every FIMO scan in step 15
# (normalize_bed logged, then echoed its path; the caller captured both, the
# resulting string was not a file, and run_fimo skipped every motif while the
# step reported SUCCESS).
#
# Writing logs to stderr makes that failure mode structurally impossible:
# $(...) captures stdout only. Any function may now log freely and still
# return a value on stdout.
#
# Output routing:
#   stderr                 — always (colorized if terminal, plain otherwise)
#   ${PIPELINE_LOG_FILE}   — plain text, if set (run.log)
#
# The per-step log is populated by the wrapper redirecting each step's
# stdout+stderr into logs/step_<name>.log. logging.sh therefore does NOT
# append to STEP_LOG_FILE itself — doing so duplicated every line.
#
# Public functions:
#   log_info  <msg>
#   log_warn  <msg>
#   log_error <msg>
#   log_step_start <step_name> [description]
#   log_step_end   <step_name> <SUCCESS|FAILED|SKIPPED> [duration_s]
# =============================================================================

_LOG_RESET="\033[0m"
_LOG_BOLD="\033[1m"
_LOG_CYAN="\033[0;36m"
_LOG_YELLOW="\033[0;33m"
_LOG_RED="\033[0;31m"
_LOG_GREEN="\033[0;32m"
_LOG_MAGENTA="\033[0;35m"

_log_ts() { date +"%Y-%m-%dT%H:%M:%S"; }

_log_write() {
    local level="$1" color="$2" msg="$3"
    local ts; ts=$(_log_ts)
    local plain="[${ts}] [${level}] ${msg}"

    # stderr: colorized only when stderr is attached to a terminal
    if [[ -t 2 ]]; then
        echo -e "${color}${_LOG_BOLD}[${ts}] [${level}]${_LOG_RESET} ${msg}" >&2
    else
        echo "${plain}" >&2
    fi

    # pipeline-level log (run.log)
    if [[ -n "${PIPELINE_LOG_FILE:-}" ]]; then
        echo "${plain}" >> "${PIPELINE_LOG_FILE}" 2>/dev/null || true
    fi
    return 0
}

log_info()  { _log_write "INFO " "${_LOG_CYAN}"    "$1"; }
log_warn()  { _log_write "WARN " "${_LOG_YELLOW}"  "$1"; }
log_error() { _log_write "ERROR" "${_LOG_RED}"     "$1"; }

log_step_start() {
    local step="$1" desc="${2:-}"
    local ts; ts=$(_log_ts)
    local msg=">>> [STEP ] START  ${step}${desc:+  — ${desc}}"
    local plain="[${ts}] ${msg}"
    if [[ -t 2 ]]; then
        echo -e "${_LOG_MAGENTA}${_LOG_BOLD}${plain}${_LOG_RESET}" >&2
    else
        echo "${plain}" >&2
    fi
    if [[ -n "${PIPELINE_LOG_FILE:-}" ]]; then
        echo "${plain}" >> "${PIPELINE_LOG_FILE}" 2>/dev/null || true
    fi
    return 0
}

log_step_end() {
    local step="$1" status="${2:-SUCCESS}" duration="${3:-}"
    local ts; ts=$(_log_ts)
    local color
    case "${status}" in
        SUCCESS) color="${_LOG_GREEN}"  ;;
        FAILED)  color="${_LOG_RED}"    ;;
        SKIPPED) color="${_LOG_YELLOW}" ;;
        *)       color=""               ;;
    esac
    local dur_str="${duration:+  (${duration}s)}"
    local msg="[${ts}] [STEP ] ${status}  ${step}${dur_str}"
    if [[ -t 2 ]]; then
        echo -e "${color}${_LOG_BOLD}${msg}${_LOG_RESET}" >&2
    else
        echo "${msg}" >&2
    fi
    if [[ -n "${PIPELINE_LOG_FILE:-}" ]]; then
        echo "${msg}" >> "${PIPELINE_LOG_FILE}" 2>/dev/null || true
    fi
    return 0
}
