#!/usr/bin/env bash
# logging.sh — structured logging for the WT analysis pipeline
# Sourced by utils.sh; do not execute directly.
#
# Log output goes to:
#   - stdout (colorized if terminal)
#   - ${PIPELINE_LOG_FILE} if set (plain text, no ANSI)
#
# Functions:
#   log_info      <message>
#   log_warn      <message>
#   log_error     <message>
#   log_step_start  <step_name>
#   log_step_end    <step_name> <status>   # status: SUCCESS | FAILED | SKIPPED

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

# ANSI color codes — used only when writing to a terminal
_LOG_RESET="\033[0m"
_LOG_BOLD="\033[1m"
_LOG_CYAN="\033[0;36m"
_LOG_YELLOW="\033[0;33m"
_LOG_RED="\033[0;31m"
_LOG_GREEN="\033[0;32m"
_LOG_MAGENTA="\033[0;35m"

# Returns ISO-8601 timestamp
_log_timestamp() {
    date +"%Y-%m-%dT%H:%M:%S"
}

# Core write function.
# Usage: _log_write <level_label> <color_code> <message>
_log_write() {
    local level="$1"
    local color="$2"
    local message="$3"
    local ts
    ts=$(_log_timestamp)

    # Plain text line (always written to file if PIPELINE_LOG_FILE is set)
    local plain_line="[${ts}] [${level}] ${message}"

    # Colorized line for terminal
    local color_line
    if [[ -n "$color" ]]; then
        color_line="${color}${_LOG_BOLD}[${ts}] [${level}]${_LOG_RESET} ${message}"
    else
        color_line="$plain_line"
    fi

    # Write to stdout (colorized if we're in an interactive terminal)
    if [[ -t 1 ]]; then
        echo -e "$color_line"
    else
        echo "$plain_line"
    fi

    # Write plain text to log file if configured
    if [[ -n "${PIPELINE_LOG_FILE:-}" ]]; then
        echo "$plain_line" >> "$PIPELINE_LOG_FILE"
    fi
}

# ---------------------------------------------------------------------------
# Public logging functions
# ---------------------------------------------------------------------------

log_info() {
    local message="$1"
    _log_write "INFO " "$_LOG_CYAN" "$message"
}

log_warn() {
    local message="$1"
    _log_write "WARN " "$_LOG_YELLOW" "$message"
}

log_error() {
    local message="$1"
    _log_write "ERROR" "$_LOG_RED" "$message"
}

# log_step_start — marks the beginning of a named pipeline step
# Usage: log_step_start <step_name>
log_step_start() {
    local step="$1"
    local ts
    ts=$(_log_timestamp)
    local plain_line="[${ts}] [STEP ] >>> Starting step: ${step}"
    local color_line="${_LOG_MAGENTA}${_LOG_BOLD}[${ts}] [STEP ] >>> Starting step: ${step}${_LOG_RESET}"

    if [[ -t 1 ]]; then
        echo -e "$color_line"
    else
        echo "$plain_line"
    fi
    [[ -n "${PIPELINE_LOG_FILE:-}" ]] && echo "$plain_line" >> "$PIPELINE_LOG_FILE"
}

# log_step_end — marks the completion of a named pipeline step
# Usage: log_step_end <step_name> <status>
# status must be one of: SUCCESS | FAILED | SKIPPED
log_step_end() {
    local step="$1"
    local status="$2"
    local ts
    ts=$(_log_timestamp)

    local color
    case "$status" in
        SUCCESS) color="$_LOG_GREEN" ;;
        FAILED)  color="$_LOG_RED"   ;;
        SKIPPED) color="$_LOG_YELLOW";;
        *)       color=""            ;;
    esac

    local plain_line="[${ts}] [STEP ] <<< Step ${step}: ${status}"
    local color_line="${color}${_LOG_BOLD}[${ts}] [STEP ] <<< Step ${step}: ${status}${_LOG_RESET}"

    if [[ -t 1 ]]; then
        echo -e "$color_line"
    else
        echo "$plain_line"
    fi
    [[ -n "${PIPELINE_LOG_FILE:-}" ]] && echo "$plain_line" >> "$PIPELINE_LOG_FILE"
}
