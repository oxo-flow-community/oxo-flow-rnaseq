#!/usr/bin/env bash
# Executed checks for the chain-wide min_trimmed_reads sample drop gate.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
OXO=${1:-${OXO:-oxo-flow}}
python3 "$ROOT/test/trim_gate_test.py" "$OXO"
