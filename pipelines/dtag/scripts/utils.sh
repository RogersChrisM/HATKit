#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — off-HPC, tool loaders accept the conda dirs listed in site.config (HPC path unchanged)
# utils.sh — shared utilities for the dTAG analysis pipeline
# Source this file; do not execute directly.

_UTILS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${_UTILS_DIR}/logging.sh"

# ── load_dependency ────────────────────────────────────────────────────────────
# $1 = module name to load; $2 = binary to probe for (defaults to $1).
# The optional probe binary exists because of HOMER: `module load homer` puts
# annotatePeaks.pl / findMotifsGenome.pl on PATH but NO bare `homer` executable,
# so `command -v homer` always fails on the cluster and this function would
# report HOMER as missing even though it loaded fine (this is the bug the
# miniAID pipeline hit). Call HOMER as:  load_dependency homer annotatePeaks.pl
load_dependency() {
    local tool="$1"
    local probe="${2:-$1}"

    if command -v "$probe" &>/dev/null; then
        log_info "${tool} found (${probe}): $(command -v "$probe")"
        return 0
    fi

    log_info "${tool} not in PATH — attempting: module load ${tool}"
    for candidate in "$tool" "${tool,,}" "${tool^^}"; do
        if module load "$candidate" 2>/dev/null && command -v "$probe" &>/dev/null; then
            log_info "${tool} loaded via module: ${candidate} (probe: ${probe})"
            return 0
        fi
    done

    log_error "Could not find or load ${tool} (probed for '${probe}')."
    return 1
}

# ── load_bedtools ──────────────────────────────────────────────────────────────
# Finds a working bedtools that is NOT from conda.
# Tests actual execution (not just presence) to catch GLIBCXX version errors.
load_bedtools() {
    local preferred_version="${BEDTOOLS_MODULE:-bedtools/2.31.0}"
    # HATKit v1.0: off-HPC, tools come from the dirs listed in site.config.
    if [[ -n "${HATKIT_TOOLS_ACTIVE:-}" ]] && bedtools --version &>/dev/null; then
        log_info "bedtools (site.config): $(command -v bedtools)"
        return 0
    fi
    log_info "Force-loading cluster bedtools (overriding conda): ${preferred_version}"

    # Test if a bedtools binary actually runs
    _test_bt() { [[ -x "$1" ]] && "$1" --version &>/dev/null 2>&1; }

    local loaded=0
    for candidate in "${preferred_version}" "bedtools/2.30.0" "bedtools/2.29.0" "bedtools"; do
        module load "${candidate}" 2>/dev/null || continue
        # Walk PATH and find first non-conda bedtools that actually executes
        local bt_path=""
        while IFS= read -r dir; do
            [[ -z "${dir}" ]] && continue
            [[ "${dir}" == *conda* || "${dir}" == *miniconda* ]] && continue
            if [[ -f "${dir}/bedtools" ]] && _test_bt "${dir}/bedtools"; then
                bt_path="${dir}/bedtools"
                break
            fi
        done < <(echo "${PATH}" | tr ':' '\n')

        if [[ -n "${bt_path}" ]]; then
            # Prepend to PATH so it wins over anything else
            export PATH="$(dirname "${bt_path}"):${PATH}"
            log_info "bedtools loaded: ${bt_path} (module: ${candidate})"
            loaded=1
            break
        fi
    done

    if [[ ${loaded} -eq 0 ]]; then
        log_error "Could not find a working non-conda bedtools on this node."
        log_error "The cluster module may have missing library dependencies (e.g. GLIBCXX)."
        log_error "Check: module avail bedtools && module load <version> && bedtools --version"
        log_error "Set BEDTOOLS_MODULE=<working_version> in pipeline/config/pipeline.config"
        return 1
    fi
}

# ── load_deeptools ─────────────────────────────────────────────────────────────
load_deeptools() {
    local preferred_version="${DEEPTOOLS_MODULE:-deeptools/3.5.6}"
    # HATKit v1.0: off-HPC, tools come from the dirs listed in site.config.
    if [[ -n "${HATKIT_TOOLS_ACTIVE:-}" ]] && bigwigAverage --version &>/dev/null; then
        log_info "bigwigAverage (site.config): $(command -v bigwigAverage)"
        return 0
    fi

    if command -v bigwigAverage &>/dev/null; then
        local dt_path; dt_path="$(command -v bigwigAverage)"
        if [[ "${dt_path}" != *miniconda* && "${dt_path}" != *conda* ]]; then
            log_info "deeptools found: ${dt_path}"
            return 0
        fi
    fi

    log_info "Loading cluster deeptools: ${preferred_version}"
    for candidate in "${preferred_version}" "deeptools/3.5.4" "deeptools/3.5.1" "deeptools"; do
        if module load "${candidate}" 2>/dev/null && command -v bigwigAverage &>/dev/null; then
            log_info "deeptools loaded: $(command -v bigwigAverage) (module: ${candidate})"
            return 0
        fi
    done

    log_error "Could not load deeptools. Set DEEPTOOLS_MODULE in pipeline.config."
    return 1
}

# ── load_python ────────────────────────────────────────────────────────────────
# Always force-loads the cluster Python module — never uses conda python.
load_python() {
    local preferred="${PYTHON_MODULE:-python/3.9.9}"
    # HATKit v1.0: off-HPC, tools come from the dirs listed in site.config.
    if [[ -n "${HATKIT_TOOLS_ACTIVE:-}" ]] && python3 -c "import pandas, numpy, matplotlib, sklearn" &>/dev/null; then
        log_info "python3 (site.config): $(command -v python3)"
        return 0
    fi

    # Never use conda python
    log_info "Loading Python module: ${preferred}"
    for candidate in "${preferred}" "python/3.9.9" "python/3.10" "python/3.11"; do
        if module load "${candidate}" 2>/dev/null; then
            if python3 -c "import pandas, numpy, matplotlib, sklearn" 2>/dev/null; then
                local py_path; py_path="$(command -v python3)"
                if [[ "${py_path}" != *miniconda* && "${py_path}" != *conda* ]]; then
                    log_info "Python loaded: ${py_path} (module: ${candidate})"
                    return 0
                fi
            fi
            module unload "${candidate}" 2>/dev/null || true
        fi
    done

    log_error "Could not load a Python module with pandas/numpy/matplotlib/sklearn."
    log_error "Set PYTHON_MODULE in pipeline/config/pipeline.config"
    return 1
}
