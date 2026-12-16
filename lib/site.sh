#!/usr/bin/env bash

#FileName: site.sh
#
#Author: Christopher M. Rogers (https://github.com/RogersChrisM/)
#
#Description:
#    HATKit v1.0 site settings, sourced by every pipeline.config. Sources
#    <repo>/site.config (or HATKIT_SITE_CONFIG), puts the configured tool dirs on
#    PATH, and defines the helpers wrappers use to run figure scripts from the
#    private plots repo. Safe to source repeatedly.
#
#Params:
#    <pipeline>  : wt, ko, dtag, miniaid, cryptic or integrative
#
#Script Requirements:
#    bash >= 4
#
#Associated Package:
#    HATKit
#
#First version: 2026-11-10
#Revised 2026-12-04: header and function docs in the HATKit house style
#
#Usage:
#    source <repo>/lib/site.sh <pipeline>

HATKIT_PIPELINE="${1:?usage: source lib/site.sh <pipeline>}"
HATKIT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
_hk_site="${HATKIT_SITE_CONFIG:-${HATKIT_ROOT}/site.config}"
if [[ ! -f "${_hk_site}" ]]; then
    echo "ERROR: site config not found: ${_hk_site}" >&2
    echo "       cp ${HATKIT_ROOT}/site.config.example ${HATKIT_ROOT}/site.config  (then edit)" >&2
    return 1
fi
# shellcheck source=../site.config.example
source "${_hk_site}"

# Tool dirs for this pipeline: HATKIT_TOOL_PATH_<PIPELINE> if set, else
# HATKIT_TOOL_PATH. Empty on the HPC, where steps load modules themselves.
_hk_var="HATKIT_TOOL_PATH_${HATKIT_PIPELINE^^}"
HATKIT_TOOLS_ACTIVE="${!_hk_var:-${HATKIT_TOOL_PATH:-}}"
if [[ -n "${HATKIT_TOOLS_ACTIVE}" && ":${PATH}:" != *":${HATKIT_TOOLS_ACTIVE}:"* ]]; then
    export PATH="${HATKIT_TOOLS_ACTIVE}:${PATH}"
fi

export HATKIT_PIPELINE HATKIT_ROOT HATKIT_TOOLS_ACTIVE
export HATKIT_THESIS_ROOT HATKIT_REF_DIR HATKIT_CACHE_DIR HATKIT_HEMTOOLS_ROOT
export HATKIT_CORCES_PEAKS_LIST HATKIT_GENCODE_GTF HATKIT_R_LIBS HATKIT_PYTHON
export HATKIT_DEEPTOOLS_BIN HATKIT_LSF_PROJECT HATKIT_PLOTS_DIR

hatkit_is_plot_script() {
    : '
    hatkit_is_plot_script(): is a script listed in this pipeline HATKIT_PLOT_SCRIPTS?

    arguments:
        $1  script name or path

    [Result(s)/Returns]:
        status 0 if listed, 1 otherwise
    '
    [[ " ${HATKIT_PLOT_SCRIPTS:-} " == *" $(basename "$1") "* ]]
}

hatkit_resolve_plot() {
    : '
    hatkit_resolve_plot(): find a figure script in the private plots repo.

    arguments:
        $1  public scripts dir (put on PYTHONPATH so shared helpers import)
        $2  script name

    [Result(s)/Returns]:
        sets HATKIT_RESOLVED to the script path; status 1 if the private
        repo is not installed or lacks the script
    '
    HATKIT_RESOLVED=""
    local f="${HATKIT_PLOTS_DIR:-}/${HATKIT_PIPELINE}/$(basename "$2")"
    [[ -n "${HATKIT_PLOTS_DIR:-}" && -f "${f}" ]] || return 1
    HATKIT_RESOLVED="${f}"
    case ":${PYTHONPATH:-}:" in
        *":$1:"*) ;;
        *) export PYTHONPATH="$1${PYTHONPATH:+:${PYTHONPATH}}" ;;
    esac
}
