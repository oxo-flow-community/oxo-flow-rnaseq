#!/usr/bin/env bash
# Round-2 audit sweep: staging path-ownership guards (all analogous staging
# rules), invalid strandedness branches, executed GENCODE branches, and all
# Salmon quant variant failure copies.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
OXO=${1:-${OXO:-oxo-flow}}
python3 "$ROOT/test/audit_sweep.py" "$OXO"
