#!/usr/bin/env bash
# logging.sh -- shared logging helpers. SOURCED; must not set -e / traps.
_ts() { date '+%Y-%m-%d %H:%M:%S'; }
log_info() { printf '[%s] [INFO]  %s\n' "$(_ts)" "$*"; }
log_ok()   { printf '[%s] [OK]    %s\n' "$(_ts)" "$*"; }
log_warn() { printf '[%s] [WARN]  %s\n' "$(_ts)" "$*" >&2; }
log_err()  { printf '[%s] [ERROR] %s\n' "$(_ts)" "$*" >&2; }
hr()       { printf '%s\n' "----------------------------------------------------------------------"; }
