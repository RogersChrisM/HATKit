#!/usr/bin/env bash
# write_provenance.sh — write a per-run provenance manifest.
#
# Captures everything needed to answer "how exactly was this run produced":
#   - pipeline git commit + dirty state (if pipeline/ is a git repo)
#   - resolved config values
#   - loaded tool versions (bedtools, deeptools, python + key packages, homer, fimo)
#   - fingerprints (size + mtime; md5 for small text inputs) of key input files
#   - per-step completion (.done) + counts of key outputs (peaks / genes / figures)
#
# Writes ${RUN_DIR}/provenance.json and a human-readable ${RUN_DIR}/provenance.txt.
# Intended to be called by the wrapper AFTER the steps run (so counts are populated).
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"

RUN_DIR=""; CONFIG=""; PIPELINE_DIR=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --run-dir)      RUN_DIR="$2";      shift 2 ;;
        --config)       CONFIG="$2";       shift 2 ;;
        --pipeline-dir) PIPELINE_DIR="$2"; shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done
[[ -z "${RUN_DIR}" || -z "${CONFIG}" || -z "${PIPELINE_DIR}" ]] && {
    echo "Missing --run-dir / --config / --pipeline-dir" >&2; exit 1; }

JSON="${RUN_DIR}/provenance.json"
TXT="${RUN_DIR}/provenance.txt"

# ── Collect facts (best-effort; never fail the run over provenance) ───────────
set +e
GIT_COMMIT="$(git -C "${PIPELINE_DIR}" rev-parse HEAD 2>/dev/null)"
GIT_DIRTY="clean"
[[ -n "$(git -C "${PIPELINE_DIR}" status --porcelain 2>/dev/null)" ]] && GIT_DIRTY="dirty"
[[ -z "${GIT_COMMIT}" ]] && { GIT_COMMIT="not-a-git-repo"; GIT_DIRTY="unknown"; }

HOSTNAME_="$(hostname 2>/dev/null)"
RUN_USER="$(whoami 2>/dev/null)"
TIMESTAMP="$(date +"%Y-%m-%dT%H:%M:%S%z")"

# Tool versions (empty string if unavailable)
BEDTOOLS_V="$(bedtools --version 2>/dev/null | head -1)"
PYTHON_V="$(python3 --version 2>&1 | head -1)"
DEEPTOOLS_V="$(multiBigwigSummary --version 2>/dev/null | head -1)"
HOMER_V="$(annotatePeaks.pl 2>&1 | grep -oiE 'HOMER[^ ]* v?[0-9.]+' | head -1)"
FIMO_V="$(fimo --version 2>/dev/null | head -1)"
PY_PKGS="$(python3 - <<'PY' 2>/dev/null
mods = ["numpy","pandas","scipy","matplotlib","sklearn","statsmodels"]
import importlib
out = []
for m in mods:
    try:
        out.append(f"{m}={importlib.import_module(m).__version__}")
    except Exception:
        out.append(f"{m}=NA")
print(";".join(out))
PY
)"
set -e

# ── Helper: JSON-escape a string ──────────────────────────────────────────────
json_escape() { printf '%s' "$1" | python3 -c 'import json,sys; print(json.dumps(sys.stdin.read()))'; }

# ── Fingerprint key input files: size, mtime (+ md5 for small text files) ─────
# shellcheck disable=SC1090
source "${CONFIG}"
declare -a FINGERPRINT_VARS=(
    CHROM_SIZES GENOME_FA BLACKLIST WT_GATA1_PEAKS WT_ATAC_PEAKS
    ATAC_DIFF_6F8 ATAC_DIFF_7C4 BCL11A_DIFF_6F8 BCL11A_DIFF_7C4
    NFY_DIFF_6F8 NFY_DIFF_7C4 RNA_DIFF_6F8 RNA_DIFF_7C4
)

fingerprint_json() {
    local first=1
    echo "  \"inputs\": {"
    for v in "${FINGERPRINT_VARS[@]}"; do
        local path="${!v:-}"
        [[ -z "${path}" || ! -e "${path}" ]] && continue
        local size mtime md5="null"
        size="$(stat -c%s "${path}" 2>/dev/null || echo 0)"
        mtime="$(date -r "${path}" +"%Y-%m-%dT%H:%M:%S" 2>/dev/null || echo unknown)"
        # md5 only for small (<5MB) files to stay fast
        if [[ "${size}" -lt 5000000 ]]; then
            md5="\"$(md5sum "${path}" 2>/dev/null | cut -d' ' -f1)\""
        fi
        [[ ${first} -eq 0 ]] && echo ","
        first=0
        printf '    "%s": {"path": %s, "size": %s, "mtime": "%s", "md5": %s}' \
            "${v}" "$(json_escape "${path}")" "${size}" "${mtime}" "${md5}"
    done
    echo
    echo "  },"
}

# ── Per-step completion + output counts ───────────────────────────────────────
count_lines() { [[ -f "$1" ]] && grep -cvE '^(#|$)' "$1" 2>/dev/null || echo 0; }

steps_json() {
    echo "  \"steps\": {"
    local first=1
    for d in "${RUN_DIR}"/[0-9][0-9]_*/; do
        [[ -d "${d}" ]] || continue
        local name; name="$(basename "${d}")"
        local done="false"; [[ -f "${d}.done" ]] && done="true"
        # count common output artifacts
        local n_bed n_tsv n_fig
        n_bed=$(find "${d}" -maxdepth 1 -name '*.bed' 2>/dev/null | wc -l)
        n_tsv=$(find "${d}" -maxdepth 1 -name '*.tsv' 2>/dev/null | wc -l)
        n_fig=$(find "${d}" -maxdepth 1 \( -name '*.png' -o -name '*.svg' \) 2>/dev/null | wc -l)
        [[ ${first} -eq 0 ]] && echo ","
        first=0
        printf '    "%s": {"done": %s, "n_bed": %s, "n_tsv": %s, "n_figures": %s}' \
            "${name}" "${done}" "${n_bed}" "${n_tsv}" "${n_fig}"
    done
    echo
    echo "  }"
}

# ── Emit JSON ─────────────────────────────────────────────────────────────────
{
    echo "{"
    echo "  \"run_dir\": $(json_escape "${RUN_DIR}"),"
    echo "  \"timestamp\": \"${TIMESTAMP}\","
    echo "  \"host\": $(json_escape "${HOSTNAME_}"),"
    echo "  \"user\": $(json_escape "${RUN_USER}"),"
    echo "  \"git_commit\": \"${GIT_COMMIT}\","
    echo "  \"git_state\": \"${GIT_DIRTY}\","
    echo "  \"tools\": {"
    echo "    \"bedtools\": $(json_escape "${BEDTOOLS_V}"),"
    echo "    \"deeptools\": $(json_escape "${DEEPTOOLS_V}"),"
    echo "    \"python\": $(json_escape "${PYTHON_V}"),"
    echo "    \"python_packages\": $(json_escape "${PY_PKGS}"),"
    echo "    \"homer\": $(json_escape "${HOMER_V}"),"
    echo "    \"fimo\": $(json_escape "${FIMO_V}")"
    echo "  },"
    echo "  \"thresholds\": {\"lfc\": ${LFC_THRESH:-null}, \"pval\": ${PVAL_THRESH:-null}},"
    fingerprint_json
    steps_json
    echo "}"
} > "${JSON}"

# ── Emit human-readable summary ───────────────────────────────────────────────
{
    echo "dTAG pipeline provenance"
    echo "========================"
    echo "run_dir     : ${RUN_DIR}"
    echo "timestamp   : ${TIMESTAMP}"
    echo "host / user : ${HOSTNAME_} / ${RUN_USER}"
    echo "git commit  : ${GIT_COMMIT} (${GIT_DIRTY})"
    echo
    echo "tools:"
    echo "  bedtools  : ${BEDTOOLS_V}"
    echo "  deeptools : ${DEEPTOOLS_V}"
    echo "  python    : ${PYTHON_V}"
    echo "  packages  : ${PY_PKGS}"
    echo "  homer     : ${HOMER_V}"
    echo "  fimo      : ${FIMO_V}"
    echo
    echo "thresholds  : LFC=${LFC_THRESH:-?} pval=${PVAL_THRESH:-?}"
    echo
    echo "steps completed:"
    for d in "${RUN_DIR}"/[0-9][0-9]_*/; do
        [[ -d "${d}" ]] || continue
        local_name="$(basename "${d}")"
        [[ -f "${d}.done" ]] && status="done" || status="INCOMPLETE"
        printf "  %-24s %s\n" "${local_name}" "${status}"
    done
} > "${TXT}"

log_info "Wrote provenance: ${JSON}"
log_info "Wrote provenance: ${TXT}"
log_info "write_provenance: done"
