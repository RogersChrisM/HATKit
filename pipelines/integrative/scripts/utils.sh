#!/usr/bin/env bash
# utils.sh -- shared helpers for the integrative wrapper. SOURCED.
#
# load_dependency: same rule as the KO/WT pipelines. Try `module load` first
# (HPC-blessed build), then walk PATH SKIPPING conda/miniconda dirs so a
# conda-compiled binary (GLIBCXX drift) can't silently shadow the HPC module.
# Falls back to whatever is on PATH only as a last resort. Prints the resolved
# absolute path on stdout.
#
#   BEDTOOLS="$(load_dependency bedtools)"
#   PYTHON="$(load_dependency python3 python)"

load_dependency() {
    local bin="$1"
    local mod="${2:-$1}"

    # 1) HPC module (module is usually a shell function, so use `type`)
    if type module >/dev/null 2>&1; then
        module load "${mod}" >/dev/null 2>&1 || true
    fi

    # 2) walk PATH, skipping conda/miniconda
    local found="" d
    local OLD_IFS="${IFS}"
    IFS=:
    for d in ${PATH}; do
        case "${d}" in
            *conda*|*miniconda*) continue ;;
        esac
        if [[ -x "${d}/${bin}" ]]; then found="${d}/${bin}"; break; fi
    done
    IFS="${OLD_IFS}"

    # 3) last resort: anything on PATH
    [[ -z "${found}" ]] && found="$(command -v "${bin}" 2>/dev/null || true)"

    if [[ -z "${found}" ]]; then
        log_err "dependency not found: ${bin} (module '${mod}')"
        return 1
    fi
    printf '%s' "${found}"
}

# load_deeptools: same mechanism as the KO/miniAID/dTAG pipelines. deeptools/3.5.6
# lives in a conda env whose activation adds bigwigAverage/computeMatrix/etc.
# directly to PATH (there is no `deeptools` command). Under an active (base) env,
# activating the deeptools env causes GLIBCXX shadowing, so we DON'T activate --
# we point DEEPTOOLS_BIN at the env's /bin and prepend it to PATH so its binaries
# win. DEEPTOOLS_BIN must be set in pipeline.config.
load_deeptools() {
    if [[ -z "${DEEPTOOLS_BIN:-}" ]]; then
        log_err "load_deeptools: DEEPTOOLS_BIN is not set (add it to pipeline.config)"
        return 1
    fi
    # already resolved from the right place?
    if command -v bigwigAverage >/dev/null 2>&1; then
        local bwa; bwa="$(command -v bigwigAverage)"
        if [[ "${bwa}" == "${DEEPTOOLS_BIN}"* ]]; then
            log_info "deeptools already loaded: ${bwa}"
            return 0
        fi
    fi
    if type module >/dev/null 2>&1; then
        module load "${DEEPTOOLS_MODULE:-deeptools/3.5.6}" >/dev/null 2>&1 || true
    fi
    export PATH="${DEEPTOOLS_BIN}:${PATH}"
    if ! command -v bigwigAverage >/dev/null 2>&1; then
        log_err "bigwigAverage not found at ${DEEPTOOLS_BIN} after load"
        return 1
    fi
    log_info "deeptools loaded: $(bigwigAverage --version 2>&1 | head -1)  (${DEEPTOOLS_BIN})"
    return 0
}
