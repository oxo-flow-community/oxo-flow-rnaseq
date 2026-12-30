#!/usr/bin/env bash
# Wrapper for test/optional_branches_test.py (rendered-shell phase-2 branch tests).
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
exec python3 "$ROOT/test/optional_branches_test.py" "$@"
