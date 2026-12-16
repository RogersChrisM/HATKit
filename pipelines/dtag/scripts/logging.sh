#!/usr/bin/env bash
# logging.sh — structured logging for the dTAG analysis pipeline
# Sourced by utils.sh; do not execute directly.
#
# Log output goes to:
#   - stdout (colorized if terminal)
#   - ${PIPELINE_LOG_FILE} if set (plain text, no ANSI)
#
# Functions:
#   log_info        <message>
#   log_warn        <message>
#   log_error       <message>
#   log_step_start  <step_name> [description]
#   log_step_end    <step_name>

# ── ANSI color codes (terminal only) ─────────────────────────────────────────
_LOG_RESET="\033[0m"
_LOG_BOLD="\033[1m"
_LOG_CYAN="\033[0;36m"
_LOG_YELLOW="\033[0;33m"
_LOG_RED="\033[0;31m"
_LOG_GREEN="\033[0;32m"
_LOG_MAGENTA="\033[0;35m"

_log_timestamp() { date +"%Y-%m-%dT%H:%M:%S"; }

# Core write: _log_write <level> <color> <message>
_log_write() {
    local level="$1" color="$2" message="$3"
    local ts; ts=$(_log_timestamp)
    local plain="[${ts}] [${level}] ${message}"

    # Always print to stderr (fd 2) so it appears regardless of stdout piping.
    # Also append to log file if set.
    echo "$plain" >&2
    if [[ -n "${PIPELINE_LOG_FILE:-}" ]]; then echo "$plain" >> "$PIPELINE_LOG_FILE"; fi
    return 0
}

log_info()  { _log_write "INFO " "$_LOG_CYAN"    "$1"; }
log_warn()  { _log_write "WARN " "$_LOG_YELLOW"  "$1"; }
log_error() { _log_write "ERROR" "$_LOG_RED"     "$1"; }

log_step_start() {
    local step="$1" desc="${2:-}"
    local ts; ts=$(_log_timestamp)
    local msg=">>> Starting step: ${step}${desc:+ — ${desc}}"
    local plain="[${ts}] [STEP ] ${msg}"
    echo "$plain" >&2
    if [[ -n "${PIPELINE_LOG_FILE:-}" ]]; then echo "$plain" >> "$PIPELINE_LOG_FILE"; fi
    return 0
}

log_step_end() {
    local step="$1" status="${2:-SUCCESS}"
    local ts; ts=$(_log_timestamp)
    local color
    case "$status" in
        SUCCESS) color="$_LOG_GREEN"  ;;
        FAILED)  color="$_LOG_RED"    ;;
        SKIPPED) color="$_LOG_YELLOW" ;;
        *)       color=""             ;;
    esac
    local plain="[${ts}] [STEP ] <<< Step ${step}: ${status}"
    echo "$plain" >&2
    if [[ -n "${PIPELINE_LOG_FILE:-}" ]]; then echo "$plain" >> "$PIPELINE_LOG_FILE"; fi
    return 0
}
