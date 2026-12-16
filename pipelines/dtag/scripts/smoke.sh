#!/usr/bin/env bash
# tests/smoke.sh — CI regression gate for the dTAG pipeline + integrative fold-in.
#
# Three layers, each a hard gate:
#   1. STATIC  every .py compiles, every .sh parses (bash -n). Catches the
#              GLIBCXX/`((var++))`/`[[ ]]`-under-set-e class of breakage before
#              a cluster job does.
#   2. FREEZE  verify_frozen.sh -- upstream freezes are post-reframe (skipped if
#              no --config given, since CI may not see the cluster paths).
#   3. ANCHORS anchor_registry.py --check -- every headline number still matches
#              the committed baseline (skipped if no --run-dir / anchors.tsv).
#
# Layer 1 always runs and needs nothing external. 2 and 3 activate when their
# inputs are provided, so the same script serves laptop CI and cluster preflight.
#
# Usage:
#   tests/smoke.sh --scripts-dir <dir> [--config <pipeline.config>] \
#                  [--run-dir <frozen run>] [--anchors <anchors.tsv>]
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

SCRIPTS_DIR="" CONFIG="" RUN_DIR="" ANCHORS=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --scripts-dir) SCRIPTS_DIR="$2"; shift 2 ;;
        --config)      CONFIG="$2";      shift 2 ;;
        --run-dir)     RUN_DIR="$2";     shift 2 ;;
        --anchors)     ANCHORS="$2";     shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 2 ;;
    esac
done
[[ -n "${SCRIPTS_DIR}" && -d "${SCRIPTS_DIR}" ]] || SCRIPTS_DIR="${SCRIPT_DIR}/../scripts"
[[ -d "${SCRIPTS_DIR}" ]] || { echo "ERROR: scripts dir not found: ${SCRIPTS_DIR}" >&2; exit 2; }
PYTHON="${PYTHON:-$(command -v python3)}"

fails=0
hdr() { echo; echo "── $* ────────────────────────────────────────"; }

# ── layer 1: static ─────────────────────────────────────────────────────────
hdr "1. STATIC (compile / parse)"
n_py=0 n_sh=0
while IFS= read -r py; do
    n_py=$((n_py+1))
    if ! "${PYTHON}" -m py_compile "${py}" 2>/tmp/_smoke_pyc; then
        echo "  [FAIL] py_compile ${py##*/}"; sed 's/^/        /' /tmp/_smoke_pyc; fails=$((fails+1))
    fi
done < <(find "${SCRIPTS_DIR}" -maxdepth 1 -name '*.py' | sort)
while IFS= read -r sh; do
    n_sh=$((n_sh+1))
    if ! bash -n "${sh}" 2>/tmp/_smoke_sh; then
        echo "  [FAIL] bash -n ${sh##*/}"; sed 's/^/        /' /tmp/_smoke_sh; fails=$((fails+1))
    fi
done < <(find "${SCRIPTS_DIR}" -maxdepth 1 -name '*.sh' | sort)
[[ "${fails}" -eq 0 ]] && echo "  [ok] ${n_py} python + ${n_sh} shell scripts clean"

# ── layer 2: freeze staleness (optional) ────────────────────────────────────
hdr "2. FREEZE (staleness preflight)"
if [[ -n "${CONFIG}" && -f "${CONFIG}" && -f "${SCRIPTS_DIR}/verify_frozen.sh" ]]; then
    if bash "${SCRIPTS_DIR}/verify_frozen.sh" --config "${CONFIG}"; then
        :
    else
        echo "  [FAIL] verify_frozen"; fails=$((fails+1))
    fi
else
    echo "  [skip] no --config (or verify_frozen.sh absent) -- freeze check not run"
fi

# ── layer 3: anchor drift (optional) ────────────────────────────────────────
hdr "3. ANCHORS (headline-number drift)"
anchors_file="${ANCHORS}"
[[ -z "${anchors_file}" && -n "${RUN_DIR}" ]] && anchors_file="${RUN_DIR}/anchors.tsv"
if [[ -n "${RUN_DIR}" && -f "${SCRIPTS_DIR}/anchor_registry.py" && -f "${anchors_file}" ]]; then
    if "${PYTHON}" "${SCRIPTS_DIR}/anchor_registry.py" --run-dir "${RUN_DIR}" \
            --anchors "${anchors_file}" --check; then
        :
    else
        echo "  [FAIL] anchor_registry --check"; fails=$((fails+1))
    fi
else
    echo "  [skip] no --run-dir with a committed anchors.tsv -- drift check not run"
fi

echo
if [[ "${fails}" -ne 0 ]]; then
    echo "smoke.sh: FAILED (${fails} gate(s))"; exit 1
fi
echo "smoke.sh: PASSED"
exit 0
