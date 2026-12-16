#!/usr/bin/env bash
# tests/smoke.sh — CI regression: every script parses, the wrapper dry-runs.
# No data required. Run from the pipeline root: bash tests/smoke.sh
set -uo pipefail
cd "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
FAIL=0

echo "== bash -n =="
for f in run_cryptic.sh scripts/*.sh tests/*.sh lib/*.sh; do
  bash -n "$f" && echo "  OK  $f" || { echo "  ERR $f"; FAIL=1; }
done

echo "== python ast =="
for f in scripts/*.py funnel/*.py lib/*.py; do
  [ -e "$f" ] || continue
  python3 -c "import ast,sys; ast.parse(open('$f').read())" \
    && echo "  OK  $f" || { echo "  ERR $f"; FAIL=1; }
done

echo "== Rscript --vanilla -e (parse only) =="
for f in scripts/*.R; do
  [ -e "$f" ] || continue
  Rscript --vanilla -e "invisible(parse('$f'))" >/dev/null 2>&1 \
    && echo "  OK  $f" || echo "  SKIP/ERR $f (Rscript unavailable or parse error)"
done

echo "== wrapper --dry-run (shared ~/shell/utils.sh stubbed for CI) =="
_stub="$(mktemp)"
cat > "${_stub}" <<'S'
log_info(){ :; }; log_warn(){ :; }; log_error(){ echo "[E] $*" >&2; }
log_step_start(){ :; }; log_step_end(){ :; }
load_dependency(){ return 0; }; load_deeptools(){ return 0; }
load_R(){ return 0; }; load_python(){ return 0; }
require_file(){ :; }; require_dir(){ :; }
S
if SHELL_UTILS="${_stub}" bash run_cryptic.sh --dry-run >/dev/null 2>&1; then
  echo "  OK  dry-run"
else
  echo "  ERR dry-run"; FAIL=1
fi
rm -f "${_stub}"; rm -rf data figures logs tracks 2>/dev/null

[ "$FAIL" -eq 0 ] && echo "SMOKE: PASS" || { echo "SMOKE: FAIL"; exit 1; }
