#!/usr/bin/env bash
# Wrapper for test/phase3_branches_test.py (rendered-shell phase-3 branch tests).
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
# The test uses only the standard library and is Python 3.6-compatible;
# prefer a newer python3 when available.
PY=python3
if [ -x /usr/bin/python3.11 ]; then
    PY=/usr/bin/python3.11
fi
exec "$PY" "$ROOT/test/phase3_branches_test.py" "$@"
