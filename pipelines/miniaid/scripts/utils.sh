#!/usr/bin/env bash
# =============================================================================
# utils.sh — shared utilities for BCL11A-miniAID pipeline
# Source this file; do NOT execute directly.
#
# ── CHANGES (2026-07-16) ─────────────────────────────────────────────────────
#  1. load_dependency now takes the command you ACTUALLY call as a second
#     argument and verifies that. Deriving the command from the module name
#     ("homer/4.9.1" -> "homer") verified a binary the pipeline never invokes;
#     a HOMER install with a working `homer` but a broken config.txt or a
#     missing annotatePeaks.pl passed the check and failed later.
#  2. Added atomic-write helpers (atomic_capture / atomic_guard / finalize_out).
#     Every step in this pipeline guarded reruns with `[[ -f "${out}" ]]`, which
#     is existence-only and size-blind. A tool that failed AFTER its output
#     redirect was opened left a 0-byte file; on the next --rerun-dir the guard
#     honoured it and the step reported SUCCESS with empty output. Writing to
#     a .tmp and moving only after validation makes a partial file impossible
#     to observe as complete.
#  3. require_file now distinguishes a dangling symlink from a missing file.
#  4. Added require_nonempty and require_min_lines for output validation.
# =============================================================================

# Source logging — always relative to this file's location
_UTILS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=logging.sh
source "${_UTILS_DIR}/logging.sh"

# ── load_dependency ───────────────────────────────────────────────────────────
# Usage: load_dependency <module_name> [test_command]
#
# test_command is the binary the caller actually invokes. If omitted, falls
# back to the module basename (legacy behaviour) with a warning, because that
# is only correct by coincidence.
#
# Always attempts 'module load' first to prefer the HPC-linked binary over
# anything in the conda PATH. Conda-installed binaries may be compiled against
# library versions not present on all cluster nodes (e.g. GLIBCXX mismatches).
#
# Returns 0 on success, 1 on failure.
load_dependency() {
    local module="$1"
    local test_cmd="${2:-}"

    if [[ -z "${module}" ]]; then
        log_error "load_dependency: no module name given"
        return 1
    fi

    if [[ -z "${test_cmd}" ]]; then
        test_cmd="${module%%/*}"
        log_warn "load_dependency: no test command given for ${module}; " \
                 "falling back to '${test_cmd}' (may not be the binary used)"
    fi

    log_info "Loading module: ${module} (verifying: ${test_cmd})"
    if module load "${module}" 2>/dev/null; then
        if command -v "${test_cmd}" &>/dev/null; then
            log_info "Module loaded: ${module} ($(command -v "${test_cmd}"))"
            return 0
        fi
        log_warn "module load ${module} succeeded but ${test_cmd} not in PATH; checking fallback"
    else
        log_warn "module load ${module} failed; checking PATH for fallback"
    fi

    # Fallback: already in PATH (e.g. conda or pre-loaded session)
    if command -v "${test_cmd}" &>/dev/null; then
        log_info "Using ${test_cmd} from PATH: $(command -v "${test_cmd}")"
        return 0
    fi

    log_error "Could not load ${module}: '${test_cmd}' not available via module system or PATH"
    return 1
}

# ── load_deeptools ────────────────────────────────────────────────────────────
# deeptools/3.5.6 on this cluster loads via a conda environment. The conda
# activation adds to PATH but doesn't register 'deeptools' as a named command —
# bigwigAverage, computeMatrix, etc. appear directly. DEEPTOOLS_BIN must be set
# in pipeline.config before calling this.
load_deeptools() {
    if [[ -z "${DEEPTOOLS_BIN:-}" ]]; then
        log_error "load_deeptools: DEEPTOOLS_BIN is not set (check pipeline.config)"
        return 1
    fi

    if command -v bigwigAverage &>/dev/null; then
        local bwa_path
        bwa_path="$(command -v bigwigAverage)"
        if [[ "${bwa_path}" == "${DEEPTOOLS_BIN}"* ]]; then
            log_info "deeptools already loaded from correct path: ${bwa_path}"
            return 0
        fi
        # In PATH but from the wrong location (e.g. conda) — override below.
    fi

    log_info "Loading module: ${DEEPTOOLS_MODULE:-deeptools/3.5.6}"
    module load "${DEEPTOOLS_MODULE:-deeptools/3.5.6}" 2>/dev/null || true

    export PATH="${DEEPTOOLS_BIN}:${PATH}"

    local missing=()
    local t
    for t in bigwigAverage multiBigwigSummary computeMatrix plotHeatmap plotProfile; do
        command -v "${t}" &>/dev/null || missing+=("${t}")
    done
    if [[ ${#missing[@]} -gt 0 ]]; then
        log_error "deeptools binaries missing from ${DEEPTOOLS_BIN}: ${missing[*]}"
        return 1
    fi

    log_info "deeptools loaded: $(bigwigAverage --version 2>&1 | head -1)"
    return 0
}

# ── load_R ────────────────────────────────────────────────────────────────────
load_R() {
    local mod="${R_MODULE:-R-bundle-Bioconductor/3.19-foss-2023b-R-4.4.1}"
    if command -v Rscript &>/dev/null; then
        log_info "Rscript already in PATH: $(command -v Rscript)"
        return 0
    fi
    log_info "Loading module: ${mod}"
    if module load "${mod}" 2>/dev/null && command -v Rscript &>/dev/null; then
        log_info "R loaded: $(Rscript --version 2>&1 | head -1)"
        return 0
    fi
    log_error "Could not load R module: ${mod}"
    return 1
}

# ── load_python ───────────────────────────────────────────────────────────────
# Forces the cluster module. Conda python carries NumPy 2.x, whose binary
# incompatibility surfaces at runtime rather than import.
load_python() {
    # If PYTHON_BIN is set (absolute path to the pandas-having interpreter),
    # validate and export it WITHOUT touching PATH. Scripts that need pandas
    # call "${PYTHON_BIN}" explicitly; PATH is left alone so deeptools binaries
    # loaded by load_deeptools are NOT shadowed by a conda copy. (Prepending
    # conda to PATH would fix python but re-break computeMatrix/plotHeatmap.)
    if [[ -n "${PYTHON_BIN:-}" ]]; then
        if [[ ! -x "${PYTHON_BIN}" ]]; then
            log_error "PYTHON_BIN is set but not executable: ${PYTHON_BIN}"
            return 1
        fi
        if ! "${PYTHON_BIN}" -c "import pandas" 2>/dev/null; then
            log_error "PYTHON_BIN (${PYTHON_BIN}) cannot import pandas"
            return 1
        fi
        export PYTHON_BIN
        log_info "python3 (PYTHON_BIN): ${PYTHON_BIN} ($("${PYTHON_BIN}" --version 2>&1))"
        return 0
    fi
    if [[ -n "${PYTHON_MODULE:-}" ]]; then
        module load "${PYTHON_MODULE}" 2>/dev/null || true
    fi
    if ! command -v python3 &>/dev/null; then
        log_error "python3 not found in PATH"
        return 1
    fi
    # No PYTHON_BIN: fall back to PATH python3, but export it as PYTHON_BIN so
    # scripts can use one consistent variable either way.
    export PYTHON_BIN="$(command -v python3)"
    log_info "python3: ${PYTHON_BIN} ($(python3 --version 2>&1))"
    return 0
}

# ── require_file ──────────────────────────────────────────────────────────────
# Distinguishes "missing" from "dangling symlink" — the latter used to surface
# as a confusing "not found" naming the link rather than its broken target.
require_file() {
    local path="$1" label="${2:-file}"
    if [[ -L "${path}" && ! -e "${path}" ]]; then
        log_error "Required ${label} is a BROKEN SYMLINK: ${path}"
        log_error "  -> points at: $(readlink "${path}")"
        exit 1
    fi
    if [[ ! -f "${path}" ]]; then
        log_error "Required ${label} not found: ${path}"
        exit 1
    fi
}

# ── require_dir ───────────────────────────────────────────────────────────────
require_dir() {
    local path="$1" label="${2:-directory}"
    if [[ ! -d "${path}" ]]; then
        log_error "Required ${label} not found: ${path}"
        exit 1
    fi
}

# ── require_nonempty ──────────────────────────────────────────────────────────
require_nonempty() {
    local path="$1" label="${2:-file}"
    require_file "${path}" "${label}"
    if [[ ! -s "${path}" ]]; then
        log_error "Required ${label} is empty: ${path}"
        exit 1
    fi
}

# ── require_min_lines ─────────────────────────────────────────────────────────
# Usage: require_min_lines <path> <n> <label>
require_min_lines() {
    local path="$1" n="$2" label="${3:-file}"
    require_file "${path}" "${label}"
    local have
    have=$(wc -l < "${path}")
    if [[ "${have}" -lt "${n}" ]]; then
        log_error "${label} has ${have} lines, expected >= ${n}: ${path}"
        exit 1
    fi
}

# ── output_is_complete ────────────────────────────────────────────────────────
# Replacement for the bare `[[ -f "${out}" ]]` rerun guard.
# Usage: output_is_complete <path> [min_lines]
# Returns 0 (complete, safe to skip) only if the file exists AND is non-empty
# AND meets min_lines. A truncated or 0-byte artifact is treated as absent, so
# a resumed run redoes it instead of certifying it.
output_is_complete() {
    local path="$1" min_lines="${2:-1}"
    [[ -f "${path}" ]] || return 1
    [[ -s "${path}" ]] || {
        log_warn "  found ZERO-BYTE artifact, will regenerate: ${path}"
        rm -f "${path}"
        return 1
    }
    local have
    have=$(wc -l < "${path}" 2>/dev/null || echo 0)
    if [[ "${have}" -lt "${min_lines}" ]]; then
        log_warn "  found TRUNCATED artifact (${have} < ${min_lines} lines), will regenerate: ${path}"
        rm -f "${path}"
        return 1
    fi
    return 0
}

# ── atomic_capture ────────────────────────────────────────────────────────────
# Run a command with stdout redirected to <out>.tmp; on success AND if the tmp
# file has at least <min_lines>, move it into place. Otherwise remove the tmp
# and return non-zero, leaving NO artifact behind for a later rerun to trust.
#
# Usage: atomic_capture <out> <min_lines> <label> -- <cmd> [args...]
atomic_capture() {
    local out="$1" min_lines="$2" label="$3"
    shift 3
    [[ "${1:-}" == "--" ]] && shift

    local tmp="${out}.tmp.$$"
    local rc=0

    "$@" > "${tmp}" || rc=$?

    if [[ "${rc}" -ne 0 ]]; then
        log_error "  ${label}: command exited ${rc}"
        rm -f "${tmp}"
        return "${rc}"
    fi

    local have
    have=$(wc -l < "${tmp}" 2>/dev/null || echo 0)
    if [[ "${have}" -lt "${min_lines}" ]]; then
        log_error "  ${label}: produced ${have} lines, expected >= ${min_lines}"
        log_error "  (tool exited 0 — this is why exit codes are not trusted here)"
        rm -f "${tmp}"
        return 1
    fi

    mv -f "${tmp}" "${out}"
    log_info "  ${label}: ${have} lines -> ${out}"
    return 0
}

# ── finalize_out ──────────────────────────────────────────────────────────────
# For tools that write their own output file (rather than stdout): point the
# tool at <out>.tmp, then call this to validate and move it into place.
#
# Usage: finalize_out <out> <min_bytes> <label>
finalize_out() {
    local out="$1" min_bytes="${2:-1}" label="${3:-output}"
    local tmp="${out}.tmp.$$"

    if [[ ! -f "${tmp}" ]]; then
        log_error "  ${label}: expected ${tmp} but it does not exist"
        return 1
    fi
    local size
    size=$(stat -c %s "${tmp}" 2>/dev/null || echo 0)
    if [[ "${size}" -lt "${min_bytes}" ]]; then
        log_error "  ${label}: ${tmp} is ${size} bytes, expected >= ${min_bytes}"
        rm -f "${tmp}"
        return 1
    fi
    mv -f "${tmp}" "${out}"
    log_info "  ${label}: ${size} bytes -> ${out}"
    return 0
}

# ── tmp_path_for ──────────────────────────────────────────────────────────────
# Echoes the .tmp path finalize_out expects. Safe inside $(...) because all
# logging goes to stderr.
tmp_path_for() { echo "${1}.tmp.$$"; }
