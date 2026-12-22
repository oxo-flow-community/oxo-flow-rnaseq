#!/usr/bin/env bash
# Safety tests for test/lib_preserve.sh and its wiring in test/run.sh.
# Runs entirely in a private mktemp sandbox; never touches the real tree.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
LIB="$ROOT/test/lib_preserve.sh"
RUN="$ROOT/test/run.sh"
SANDBOX="$(mktemp -d "${TMPDIR:-/tmp}/oxo-preserve-test.XXXXXX")"
trap 'rm -rf "$SANDBOX"' EXIT

fail() { echo "FAIL: $*" >&2; exit 1; }

# 1. Static wiring: run.sh sources the helper, preserves before its first
#    cleanup, and restores from an EXIT trap.
grep -qE '^[[:space:]]*source[[:space:]]+test/lib_preserve\.sh|[[:space:]]*\.[[:space:]]+test/lib_preserve\.sh' "$RUN" \
    || fail "test/run.sh does not source test/lib_preserve.sh"
preserve_line=$(grep -nE '^[[:space:]]*preserve_outputs[[:space:]]' "$RUN" | head -1 | cut -d: -f1 || true)
[ -n "$preserve_line" ] || fail "test/run.sh does not call preserve_outputs"
rm_line=$(grep -nE '^[[:space:]]*rm[[:space:]]+-rf[[:space:]]+.*(results|\.oxo-flow|logs|refs)' "$RUN" | head -1 | cut -d: -f1 || true)
[ -n "$rm_line" ] || fail "expected destructive cleanup line not found in test/run.sh"
[ "$preserve_line" -lt "$rm_line" ] || fail "preserve_outputs (line $preserve_line) must precede rm -rf (line $rm_line)"
grep -qE 'restore_outputs' "$RUN" || fail "test/run.sh does not call restore_outputs"
grep -qE 'trap .*EXIT' "$RUN" || fail "test/run.sh has no EXIT trap restoring outputs"
if grep -qF 'restore_outputs || true' "$RUN"; then
    fail "test/run.sh masks restore_outputs failures"
fi

# 2. Unit: preserve moves all four dirs out; restore brings originals back,
#    removes test-generated files, and leaves no backup directory behind.
mkdir -p "$SANDBOX/repo/results/sub" "$SANDBOX/repo/.oxo-flow" "$SANDBOX/repo/logs" "$SANDBOX/repo/refs"
printf 'keep-a\n' > "$SANDBOX/repo/results/sub/out.txt"
printf 'keep-b\n' > "$SANDBOX/repo/.oxo-flow/state"
printf 'keep-c\n' > "$SANDBOX/repo/logs/run.log"
printf 'keep-d\n' > "$SANDBOX/repo/refs/index"
(
    cd "$SANDBOX/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results .oxo-flow logs refs
    [ ! -e results ] && [ ! -e .oxo-flow ] && [ ! -e logs ] && [ ! -e refs ] \
        || { echo "preserve did not move dirs aside" >&2; exit 1; }
    mkdir -p results .oxo-flow logs refs
    printf 'test\n' > results/new.txt
    restore_outputs
    [ "$(cat results/sub/out.txt)" = "keep-a" ] || { echo "results not restored" >&2; exit 1; }
    [ "$(cat .oxo-flow/state)" = "keep-b" ] || { echo ".oxo-flow not restored" >&2; exit 1; }
    [ "$(cat logs/run.log)" = "keep-c" ] || { echo "logs not restored" >&2; exit 1; }
    [ "$(cat refs/index)" = "keep-d" ] || { echo "refs not restored" >&2; exit 1; }
    [ ! -e results/new.txt ] || { echo "test-generated output not removed" >&2; exit 1; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup path not cleared" >&2; exit 1; }
)
if find "$SANDBOX" -maxdepth 1 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind"
fi

# 3. Missing paths are a no-op and leave no backup dir.
mkdir -p "$SANDBOX/empty"
(
    cd "$SANDBOX/empty"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results .oxo-flow logs refs
    restore_outputs
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup created for missing dirs" >&2; exit 1; }
)

# 4. Failure status is preserved and originals are restored via the EXIT trap.
mkdir -p "$SANDBOX/repo-fail/results"
printf 'keep-fail\n' > "$SANDBOX/repo-fail/results/orig.txt"
set +e
(
    cd "$SANDBOX/repo-fail"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results
    cleanup_on_exit() {
        local rc=$?
        restore_outputs || true
        exit "$rc"
    }
    trap cleanup_on_exit EXIT
    rm -rf results
    mkdir -p results
    printf 'partial\n' > results/partial.txt
    exit 7
)
rc=$?
set -e
[ "$rc" -eq 7 ] || fail "failure exit status was not preserved (got $rc)"
[ "$(cat "$SANDBOX/repo-fail/results/orig.txt")" = "keep-fail" ] \
    || fail "originals not restored on non-zero exit"
[ ! -e "$SANDBOX/repo-fail/results/partial.txt" ] \
    || fail "partial test output leaked after failure restore"

# 5. Backup failure must not delete the original directory.
mkdir -p "$SANDBOX/repo-nobackup/results"
printf 'keep-safe\n' > "$SANDBOX/repo-nobackup/results/safe.txt"
mkdir -p "$SANDBOX/repo-nobackup/readonly"
chmod 0555 "$SANDBOX/repo-nobackup" "$SANDBOX/repo-nobackup/readonly" 2>/dev/null || true
set +e
(
    cd "$SANDBOX/repo-nobackup/readonly"
    # shellcheck disable=SC1090
    source "$LIB"
    export TMPDIR="$SANDBOX/repo-nobackup/readonly"
    if preserve_outputs ../results 2>/dev/null; then
        exit 0
    fi
    exit 1
)
backup_rc=$?
set -e
chmod 0755 "$SANDBOX/repo-nobackup" "$SANDBOX/repo-nobackup/readonly" 2>/dev/null || true
if [ "$backup_rc" -ne 0 ]; then
    [ "$(cat "$SANDBOX/repo-nobackup/results/safe.txt")" = "keep-safe" ] \
        || fail "original deleted despite backup failure"
fi

# 6. Backup-directory creation failure must abort before any move/copy and
#    must never leave an empty OXO_PRESERVE_BACKUP (the old code then built
#    dest "/<base>").
mkdir -p "$SANDBOX/repo-nomktemp/results"
printf 'keep-nomktemp\n' > "$SANDBOX/repo-nomktemp/results/orig.txt"
set +e
nomktemp_out=$(
    cd "$SANDBOX/repo-nomktemp" || exit 99
    # shellcheck disable=SC1090
    source "$LIB"
    mktemp() { return 1; }
    mv() { printf 'UNEXPECTED_MV %s\n' "$*"; return 0; }
    cp() { printf 'UNEXPECTED_CP %s\n' "$*"; return 0; }
    preserve_outputs results
    printf 'preserve_rc=%s\n' "$?"
    printf 'backup=[%s]\n' "$OXO_PRESERVE_BACKUP"
)
set -e
[ "$(cat "$SANDBOX/repo-nomktemp/results/orig.txt")" = "keep-nomktemp" ] \
    || fail "original deleted or moved despite backup-dir failure"
case "$nomktemp_out" in
    *UNEXPECTED_MV*|*UNEXPECTED_CP*)
        fail "preserve_outputs moved/copied after backup-dir failure: $nomktemp_out" ;;
esac
printf '%s\n' "$nomktemp_out" | grep -q '^preserve_rc=1$' \
    || fail "preserve_outputs did not fail closed on backup-dir failure: $nomktemp_out"
printf '%s\n' "$nomktemp_out" | grep -q '^backup=\[\]$' \
    || fail "empty backup path leaked on backup-dir failure: $nomktemp_out"

make_runsh_sandbox() {
    local dir="$1"
    mkdir -p "$dir/test"
    cp "$RUN" "$dir/test/run.sh"
    cp "$LIB" "$dir/test/lib_preserve.sh"
    cat > "$dir/test/preserve_outputs_test.sh" <<'STUB'
#!/usr/bin/env bash
exit 0
STUB
    cat > "$dir/test/core_checks.sh" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
: "${OXO_PRESERVE_INJECT:?}"
case "$OXO_PRESERVE_INJECT" in
    unwritable-parent)
        chmod 0555 .
        ;;
    readonly-subtree)
        mkdir -p results
        printf 'partial test output\n' > results/partial.txt
        chmod 0555 results
        ;;
    *)
        echo "ERROR: unknown OXO_PRESERVE_INJECT=$OXO_PRESERVE_INJECT" >&2
        exit 2
        ;;
esac
STUB
    for script in multiqc_stage_test.sh multiqc_publish_test.sh r_scripts_test.sh; do
        printf '#!/usr/bin/env bash\nexit 0\n' > "$dir/test/$script"
    done
    printf 'print("stub env audit")\n' > "$dir/test/env_audit.py"
    printf 'print("stub markdown tables")\n' > "$dir/test/markdown_tables_test.py"
}

# 7. Restore failure through the actual test/run.sh EXIT trap. The restore
#    parent is unwritable (repo root 0555 after preserve), so mv/cp cannot
#    put results back; run.sh must exit non-zero and keep the backup intact.
if [ "$(id -u)" -eq 0 ]; then
    echo "  (skipping permission restore-injection cases as root)"
else
    parent_case="$SANDBOX/runsh-unwritable-parent"
    parent_repo="$parent_case/repo"
    mkdir -p "$parent_repo/results"
    printf 'keep-parent\n' > "$parent_repo/results/orig.txt"
    make_runsh_sandbox "$parent_repo"
    set +e
    (cd "$parent_repo" && OXO=true OXO_PRESERVE_INJECT=unwritable-parent bash test/run.sh core) \
        > "$parent_case/run.out" 2>&1
    parent_rc=$?
    set -e
    chmod 0755 "$parent_repo" 2>/dev/null || true
    [ "$parent_rc" -ne 0 ] || { cat "$parent_case/run.out" >&2; fail "run.sh exited 0 despite restore failure (unwritable parent)"; }
    grep -qF 'could not restore preserved outputs' "$parent_case/run.out" \
        || fail "run.sh did not report restore failure (unwritable parent): $(tail -5 "$parent_case/run.out")"
    parent_backup=$(find "$parent_case" -maxdepth 1 -name '.oxo-test-backup.*' -type d | head -1)
    [ -n "$parent_backup" ] || fail "backup deleted after restore failure (unwritable parent)"
    [ "$(cat "$parent_backup/results/orig.txt" 2>/dev/null)" = "keep-parent" ] \
        || fail "backup contents lost after restore failure (unwritable parent)"
    [ ! -e "$parent_repo/results" ] \
        || fail "unexpected results present after unwritable-parent restore failure"
    chmod -R u+w "$parent_case" 2>/dev/null || true

    # 8. Restore failure through actual test/run.sh EXIT trap: a test-created
    #    read-only results/ subtree cannot be removed; restore must fail
    #    closed (no nested results/results move) and retain the backup.
    subtree_case="$SANDBOX/runsh-readonly-subtree"
    subtree_repo="$subtree_case/repo"
    mkdir -p "$subtree_repo/results"
    printf 'keep-subtree\n' > "$subtree_repo/results/orig.txt"
    make_runsh_sandbox "$subtree_repo"
    set +e
    (cd "$subtree_repo" && OXO=true OXO_PRESERVE_INJECT=readonly-subtree bash test/run.sh core) \
        > "$subtree_case/run.out" 2>&1
    subtree_rc=$?
    set -e
    [ "$subtree_rc" -ne 0 ] || { cat "$subtree_case/run.out" >&2; fail "run.sh exited 0 despite restore failure (read-only subtree)"; }
    grep -qF 'could not restore preserved outputs' "$subtree_case/run.out" \
        || fail "run.sh did not report restore failure (read-only subtree): $(tail -5 "$subtree_case/run.out")"
    subtree_backup=$(find "$subtree_case" -maxdepth 1 -name '.oxo-test-backup.*' -type d | head -1)
    [ -n "$subtree_backup" ] || fail "backup deleted after restore failure (read-only subtree)"
    [ "$(cat "$subtree_backup/results/orig.txt" 2>/dev/null)" = "keep-subtree" ] \
        || fail "backup contents lost after restore failure (read-only subtree)"
    [ ! -e "$subtree_repo/results/results" ] \
        || fail "restore nested backup into existing read-only results/results"
    [ -f "$subtree_repo/results/partial.txt" ] \
        || fail "read-only subtree was unexpectedly modified before restore"
    chmod -R u+w "$subtree_case" 2>/dev/null || true
fi

echo "PASS: preserve_outputs safety checks"
