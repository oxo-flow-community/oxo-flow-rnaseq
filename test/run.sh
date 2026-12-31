#!/usr/bin/env bash
# Acceptance test for the oxo-flow-rnaseq port.
# Usage: ./test/run.sh [all|core|branches|audit-fixes|audit-sweep|mutation|mutation-1|mutation-2]
#        OXO=/path/to/oxo-flow ./test/run.sh [shard]
# The full suite remains the default (`all`); CI runs shards in parallel so a
# long staging sweep or mutation run cannot starve the rest of the coverage.
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
SHARD=${1:-${SHARD:-all}}
case "$SHARD" in
  mutation-1) SHARD=mutation; export MUTATION_SHARD=1/2 ;;
  mutation-2) SHARD=mutation; export MUTATION_SHARD=2/2 ;;
esac
case "$SHARD" in
  all|core|branches|audit-fixes|audit-sweep|mutation) ;;
  *) echo "ERROR: unknown test shard '$SHARD' (use all|core|branches|audit-fixes|audit-sweep|mutation|mutation-1|mutation-2)" >&2; exit 2 ;;
esac
want() { [ "$SHARD" = all ] || [ "$SHARD" = "$1" ]; }

# The suite asserts `[run` plan states, but oxo-flow's freshness gate skips a
# rule when its complete output set already exists on disk. results/ is
# gitignored, so leftovers from a previous live run silently flip those
# assertions on re-runs (CI-fresh clones are unaffected) — start every suite
# from a clean slate, preserving any pre-existing user outputs first.
source test/lib_preserve.sh
cleanup_on_exit() {
  local rc=$?
  local restore_rc=0
  restore_outputs || restore_rc=$?
  if [ "$restore_rc" -ne 0 ]; then
    echo "ERROR: test/run.sh cleanup could not restore all pre-existing outputs (restore rc=$restore_rc); backup retained at ${OXO_PRESERVE_BACKUP:-unknown}" >&2
    if [ "$rc" -eq 0 ]; then
      rc=$restore_rc
    fi
  fi
  exit "$rc"
}
trap cleanup_on_exit EXIT
preserve_outputs results .oxo-flow logs

echo "==> Output preservation safety checks"
bash test/preserve_outputs_test.sh

echo "==> Documentation table syntax checks"
python3 test/markdown_tables_test.py

rm -rf results .oxo-flow logs

if want core; then
  bash test/core_checks.sh "$OXO"

  echo "==> MultiQC staging: fail-closed core, optional/conditional skip"
  bash test/multiqc_stage_test.sh

  echo "==> MultiQC publish: idempotent rerun and stale nested debris cleanup"
  bash test/multiqc_publish_test.sh "$OXO"

  echo "==> Environment pin check + full container sweep"
  python3 test/env_audit.py

  echo "==> R scripts: deseq2 degenerate inputs, wrapper, SummarizedExperiment assay mapping"
  bash test/r_scripts_test.sh "$OXO"
fi

if want branches; then
  echo "==> STAR index builder: config-driven reference, stale/failure/user-index branches"
  bash test/star_index_test.sh "$OXO"

  echo "==> fastq QC gates + skip_trimming/skip_markduplicates rewiring"
  bash test/fastq_gate_test.sh "$OXO"

  echo "==> Chain-wide min_trimmed_reads drop gate (marker rule, low-read run, mutation)"
  bash test/trim_gate_test.sh "$OXO"

  echo "==> STAR+RSEM chain: plan/twin gates, executed stub branches, fail-closed/rerun"
  bash test/star_rsem_test.sh "$OXO"

  echo "==> Branch/config sweep: UMI knobs, contaminant guard, HISAT2 strand, MultiQC custom content, fail-closed scripts"
  bash test/branch_checks_test.sh "$OXO"

  echo "==> Phase-2 gated branches: contaminant screening, bigWig chain, rRNA removal/BBSplit"
  bash test/optional_branches_test.sh "$OXO"

  echo "==> Phase-3 rendered-shell branches: RNA QC, UMI, pseudo-alignment, MultiQC custom content"
  bash test/phase3_branches_test.sh "$OXO"
fi

if want audit-fixes; then
  echo "==> Regression tests (gencode, STAR guard, strandedness, UMI, Salmon, Kallisto, StringTie)"
  bash test/audit_fixes_test.sh "$OXO"
fi

if want audit-sweep; then
  echo "==> Staging ownership guards, invalid strandedness, GENCODE branches, all Salmon failure copies"
  bash test/audit_sweep_test.sh "$OXO"
fi

if want mutation; then
  echo "==> Mutation self-tests (each reintroduced defect must be caught)"
  if [ -n "${MUTATION_SHARD:-}" ]; then
    bash test/mutation_test.sh "$OXO" "$MUTATION_SHARD"
  else
    bash test/mutation_test.sh "$OXO"
  fi
fi

echo "PASS"
