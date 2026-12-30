#!/usr/bin/env bash
# Wrapper for test/star_rsem_test.py (rendered-shell STAR+RSEM branch tests).
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
exec python3 "$ROOT/test/star_rsem_test.py" "$@"
