#!/usr/bin/env bash

#FileName: capture_env.sh
#
#Author: Christopher M. Rogers (https://github.com/RogersChrisM/)
#
#Description:
#    Record the exact tool and library versions a pipeline ran with. Reads every
#    module pin from a pipeline.config (*_VERSION, *_MODULE, MOD_*), loads each and
#    records its version, lists HPC default modules, pip-freezes the Python module
#    and any interpreter pinned by path, and reports R package versions. Run on
#    the HPC; the output is what envs/*.yml should be pinned to.
#
#Params:
#    <pipeline.config>  : pipeline config to read module pins from
#    [R package ...]    : R packages to report versions for
#
#Script Requirements:
#    environment modules (the HPC)
#
#Associated Package:
#    HATKit
#
#First version: 2026-11-06
#Revised 2026-11-10: also records HPC default modules (KO loads unpinned tools)
#    and pip-freezes any interpreter pinned by path (PYTHON_BIN / PYTHON3 / PYTHON).
#Revised 2026-12-04: header and function docs in the HATKit house style
#
#Usage:
#    tools/capture_env.sh <pipeline.config> [R package ...] > envs/<pipeline>.hpc_versions.txt
#    tools/capture_env.sh pipelines/wt/config/pipeline.config regioneR GenomicRanges

set -uo pipefail

cfg="${1:?usage: capture_env.sh <pipeline.config> [R package ...]}"; shift
r_pkgs=("$@")
command -v module &>/dev/null || { echo "ERROR: no 'module' command — run this on the HPC" >&2; exit 1; }

mapfile -t mods < <(grep -E '^[[:space:]]*([A-Z_]+_(VERSION|MODULE)|MOD_[A-Z_]+)=' "$cfg" \
    | sed -E 's/^[^=]+="?([^" #]+)"?.*/\1/' | grep '/' | sort -u)
# interpreters pinned by absolute path (sourcing the config resolves site.config)
mapfile -t pys < <( set +u; source "$cfg" >/dev/null 2>&1
    for v in PYTHON_BIN PYTHON3 PYTHON; do [[ "${!v:-}" == /* ]] && echo "${!v}"; done | sort -u )

echo "# capture_env.sh  $(date '+%Y-%m-%d %H:%M')  host=$(hostname)"
echo "# config: ${cfg}"
echo; echo "## pinned modules"
py_mod="" r_mod=""
for m in "${mods[@]}"; do
    if module load "$m" 2>/dev/null; then echo "$m	loaded"; else echo "$m	NOT AVAILABLE"; fi
    case "$m" in python/*) py_mod="$m" ;; R/*|R-bundle*) r_mod="$m" ;; esac
done
echo; echo "## tool --version (after pinned modules)"
for t in deeptools bigwigAverage bedtools fimo samtools liftOver Rscript python3; do
    command -v "$t" &>/dev/null && printf '%s\t%s\t%s\n' "$t" "$(command -v "$t")" "$("$t" --version 2>&1 | head -1)"
done
command -v findMotifsGenome.pl &>/dev/null && printf 'homer\t%s\n' "$(command -v findMotifsGenome.pl)"

echo; echo "## HPC default modules (what a bare 'module load <tool>' gives)"
for t in bedtools homer meme deeptools samtools ucsc python R; do
    module purge 2>/dev/null
    if module load "$t" 2>/dev/null; then
        printf '%s\t%s\n' "$t" "$(module -t list 2>&1 | grep -i "^${t}/" | head -1)"
    else
        printf '%s\tno default\n' "$t"
    fi
done

if [[ -n "$py_mod" ]]; then
    echo; echo "## pip freeze (${py_mod}, includes ~/.local)"
    module purge 2>/dev/null; module load "$py_mod" && python3 -m pip freeze 2>/dev/null
fi
for p in "${pys[@]}"; do
    echo; echo "## pip freeze (${p})"
    "$p" --version 2>&1; "$p" -m pip freeze 2>/dev/null
done
if [[ -n "$r_mod" && ${#r_pkgs[@]} -gt 0 ]]; then
    echo; echo "## R packages (${r_mod})"
    module purge 2>/dev/null; module load "$r_mod" && \
        Rscript -e 'for (p in commandArgs(TRUE)) cat(p, as.character(packageVersion(p)), "\n", sep="\t")' "${r_pkgs[@]}"
fi
