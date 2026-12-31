#!/usr/bin/env bash
# Safety tests for test/lib_preserve.sh and its wiring in test/run.sh.
# Runs entirely in private mktemp sandboxes; never touches the real tree.
# Hermetic: uses TMPDIR and deterministic shims, no network, no host state.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
LIB="$ROOT/test/lib_preserve.sh"
RUN="$ROOT/test/run.sh"
if ! SANDBOX="$(mktemp -d "${TMPDIR:-/tmp}/oxo-preserve-test.XXXXXX")"; then
    echo "FAIL: could not create preserve test sandbox" >&2
    exit 1
fi
REAL_MKTEMP="$(command -v mktemp)"
REAL_RM="$(command -v rm)"
REAL_MV="$(command -v mv)"
trap 'chmod -R u+rwX "$SANDBOX" 2>/dev/null || true; rm -rf "$SANDBOX"' EXIT

fail() { echo "FAIL: $*" >&2; exit 1; }
note() { echo "note: $*" >&2; }

# 1. Static wiring: run.sh sources the helper, arms the EXIT trap before
#    preserve_outputs, preserves before its first cleanup, restores from that
#    trap, and does not mask restore failures.
grep -qE '^[[:space:]]*source[[:space:]]+test/lib_preserve\.sh|^[[:space:]]*\.[[:space:]]+test/lib_preserve\.sh' "$RUN" \
    || fail "test/run.sh does not source test/lib_preserve.sh"
preserve_line=$(grep -nE '^[[:space:]]*preserve_outputs[[:space:]]' "$RUN" | head -1 | cut -d: -f1 || true)
[ -n "$preserve_line" ] || fail "test/run.sh does not call preserve_outputs"
trap_line=$(grep -nE '^[[:space:]]*trap[[:space:]]+[^#]*EXIT' "$RUN" | head -1 | cut -d: -f1 || true)
[ -n "$trap_line" ] || fail "test/run.sh has no EXIT trap restoring outputs"
rm_line=$(grep -nE '^[[:space:]]*rm[[:space:]]+-rf[[:space:]].*(results|\.oxo-flow|logs|refs)' "$RUN" | head -1 | cut -d: -f1 || true)
[ -n "$rm_line" ] || fail "expected destructive cleanup line not found in test/run.sh"
[ "$trap_line" -lt "$preserve_line" ] \
    || fail "EXIT trap (line $trap_line) must be armed before preserve_outputs (line $preserve_line)"
[ "$preserve_line" -lt "$rm_line" ] \
    || fail "preserve_outputs (line $preserve_line) must precede rm -rf (line $rm_line)"
grep -qE 'restore_outputs' "$RUN" || fail "test/run.sh does not call restore_outputs"
if grep -qE 'restore_outputs[[:space:]]*\|\|[[:space:]]*(true|:)' "$RUN"; then
    fail "test/run.sh masks restore_outputs failures with '|| true'"
fi
grep -qE 'restore_rc|restore_status' "$RUN" \
    || fail "test/run.sh does not capture restore_outputs failure status"

# 2. Unit: preserve moves all three dirs out; restore brings originals back,
#    removes test-generated files, and leaves no backup/staging directory.
mkdir -p "$SANDBOX/repo/results/sub" "$SANDBOX/repo/.oxo-flow" "$SANDBOX/repo/logs"
printf 'keep-a\n' > "$SANDBOX/repo/results/sub/out.txt"
printf 'keep-b\n' > "$SANDBOX/repo/.oxo-flow/state"
printf 'keep-c\n' > "$SANDBOX/repo/logs/run.log"
(
    cd "$SANDBOX/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results .oxo-flow logs
    [ ! -e results ] && [ ! -e .oxo-flow ] && [ ! -e logs ] \
        || { echo "preserve did not move dirs aside" >&2; exit 1; }
    mkdir -p results .oxo-flow logs
    printf 'test\n' > results/new.txt
    restore_outputs
    [ "$(cat results/sub/out.txt)" = "keep-a" ] || { echo "results not restored" >&2; exit 1; }
    [ "$(cat .oxo-flow/state)" = "keep-b" ] || { echo ".oxo-flow not restored" >&2; exit 1; }
    [ "$(cat logs/run.log)" = "keep-c" ] || { echo "logs not restored" >&2; exit 1; }
    [ ! -e results/new.txt ] || { echo "test-generated output not removed" >&2; exit 1; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup path not cleared" >&2; exit 1; }
)
if find "$SANDBOX" -maxdepth 1 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind"
fi
if find "$SANDBOX/repo" -name '.oxo-restore.*' | grep -q .; then
    fail "restore staging directory left behind"
fi

# 2b. Nested preserve paths are stored/restored by their relative path, never
#     collapsed to a basename that could delete or shadow unrelated data.
mkdir -p "$SANDBOX/nested/repo/sub/results" "$SANDBOX/nested/repo/results"
printf 'nested-orig\n' > "$SANDBOX/nested/repo/sub/results/orig.txt"
printf 'unrelated\n' > "$SANDBOX/nested/repo/results/other.txt"
(
    cd "$SANDBOX/nested/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs ./sub/results/
    [ ! -e sub/results ] || { echo "nested path not moved" >&2; exit 1; }
    mkdir -p sub/results
    printf 'test-generated\n' > sub/results/new.txt
    restore_outputs
    [ "$(cat sub/results/orig.txt)" = "nested-orig" ] \
        || { echo "nested path not restored to original location" >&2; exit 1; }
    [ ! -e sub/results/new.txt ] || { echo "nested test output not removed" >&2; exit 1; }
    [ "$(cat results/other.txt)" = "unrelated" ] \
        || { echo "unrelated top-level results/ was deleted or modified" >&2; exit 1; }
    [ ! -e results/orig.txt ] || { echo "nested original restored to wrong basename path" >&2; exit 1; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "nested backup path not cleared" >&2; exit 1; }
)
if find "$SANDBOX/nested" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "nested backup directory left behind"
fi
if find "$SANDBOX/nested/repo" -name '.oxo-restore.*' | grep -q .; then
    fail "nested restore staging directory left behind"
fi

# 2c. Leading-hyphen nested path components are preserved/restored without
#     option parsing by mktemp/rm/mv (the staging template is prefixed ./).
mkdir -p "$SANDBOX/hyphen/repo/-dir/results" "$SANDBOX/hyphen/repo/sub/-results"
printf 'hyphen-a\n' > "$SANDBOX/hyphen/repo/-dir/results/orig.txt"
printf 'hyphen-b\n' > "$SANDBOX/hyphen/repo/sub/-results/orig.txt"
(
    cd "$SANDBOX/hyphen/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs -dir/results sub/-results
    [ ! -e "./-dir/results" ] && [ ! -e "sub/-results" ] \
        || { echo "leading-hyphen nested paths not moved" >&2; exit 1; }
    mkdir -p -- -dir/results sub/-results
    printf 'test-generated\n' > "./-dir/results/new.txt"
    printf 'test-generated\n' > "sub/-results/new.txt"
    restore_outputs
    [ "$(cat "./-dir/results/orig.txt")" = "hyphen-a" ] \
        || { echo "leading-hyphen parent path not restored" >&2; exit 1; }
    [ "$(cat "sub/-results/orig.txt")" = "hyphen-b" ] \
        || { echo "leading-hyphen child path not restored" >&2; exit 1; }
    [ ! -e "./-dir/results/new.txt" ] && [ ! -e "sub/-results/new.txt" ] \
        || { echo "leading-hyphen test output not removed" >&2; exit 1; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "hyphen backup path not cleared" >&2; exit 1; }
)
if find "$SANDBOX/hyphen" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "leading-hyphen backup directory left behind"
fi
if find "$SANDBOX/hyphen/repo" -name '.oxo-restore.*' | grep -q .; then
    fail "leading-hyphen restore staging directory left behind"
fi

# 3. Missing paths are a no-op and leave no backup dir.
mkdir -p "$SANDBOX/empty"
(
    cd "$SANDBOX/empty"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results .oxo-flow logs
    restore_outputs
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup created for missing dirs" >&2; exit 1; }
)
if find "$SANDBOX" -maxdepth 1 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory created for missing paths"
fi

# 4. Unsupported paths (absolute, traversal, dot components, empty) fail
#    closed before anything is moved; a valid path earlier in the same call
#    is also left untouched.
mkdir -p "$SANDBOX/invalid/repo/results" "$SANDBOX/invalid/repo/sub"
printf 'safe\n' > "$SANDBOX/invalid/repo/results/orig.txt"
printf 'safe-sub\n' > "$SANDBOX/invalid/repo/sub/keep.txt"
for bad in "../outside" "$SANDBOX/invalid/abs" "sub/../results" "." "./" "a//b" "" "sub/./results"; do
    set +e
    (
        cd "$SANDBOX/invalid/repo"
        # shellcheck disable=SC1090
        source "$LIB"
        preserve_outputs "$bad"
    ) >/dev/null 2>&1
    rc=$?
    set -e
    [ "$rc" -ne 0 ] || fail "unsupported preserve path accepted: '$bad'"
    [ "$(cat "$SANDBOX/invalid/repo/results/orig.txt")" = "safe" ] \
        || fail "unsupported path damaged results/ (bad='$bad')"
    [ ! -e "$SANDBOX/invalid/repo/results.orig" ] || fail "unexpected backup artifact"
done
set +e
(
    cd "$SANDBOX/invalid/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results ../outside
) >/dev/null 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "mixed valid+traversal call accepted"
[ "$(cat "$SANDBOX/invalid/repo/results/orig.txt")" = "safe" ] \
    || fail "mixed valid+traversal call moved results/ before validation"
for pair in "results results" "sub sub/results" "sub/results sub"; do
    set -- $pair
    set +e
    (
        cd "$SANDBOX/invalid/repo"
        # shellcheck disable=SC1090
        source "$LIB"
        preserve_outputs "$1" "$2"
    ) >/dev/null 2>&1
    rc=$?
    set -e
    [ "$rc" -ne 0 ] || fail "overlapping preserve paths accepted: $pair"
    [ "$(cat "$SANDBOX/invalid/repo/results/orig.txt")" = "safe" ] \
        || fail "overlapping paths moved results/ before validation: $pair"
done
if find "$SANDBOX/invalid" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory created for invalid paths"
fi

# 5. Failure status is preserved and originals are restored via the EXIT trap.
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
        local restore_rc=0
        restore_outputs || restore_rc=$?
        if [ "$restore_rc" -ne 0 ]; then
            echo "ERROR: failed to restore preserved outputs (restore rc=$restore_rc)" >&2
            if [ "$rc" -eq 0 ]; then rc=$restore_rc; fi
        fi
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

# 6. Backup failure must not delete the original directory. Deterministic,
#    root-safe: a failing mktemp makes backup creation fail everywhere.
mkdir -p "$SANDBOX/nobackup/repo/results" "$SANDBOX/nobackup/bin" "$SANDBOX/nobackup/tmp"
printf 'keep-safe\n' > "$SANDBOX/nobackup/repo/results/safe.txt"
cat > "$SANDBOX/nobackup/bin/mktemp" <<'EOF'
#!/bin/sh
echo "injected mktemp failure" >&2
exit 1
EOF
chmod +x "$SANDBOX/nobackup/bin/mktemp"
set +e
(
    cd "$SANDBOX/nobackup/repo"
    export PATH="$SANDBOX/nobackup/bin:$PATH"
    hash -r
    export TMPDIR="$SANDBOX/nobackup/tmp"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results
) 2>"$SANDBOX/nobackup/err.txt"
backup_rc=$?
set -e
[ "$backup_rc" -ne 0 ] || fail "preserve_outputs succeeded despite backup failure"
grep -q "could not create a backup directory" "$SANDBOX/nobackup/err.txt" \
    || fail "backup failure diagnostic missing"
[ "$(cat "$SANDBOX/nobackup/repo/results/safe.txt")" = "keep-safe" ] \
    || fail "original deleted despite backup failure"
if find "$SANDBOX/nobackup" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind after backup failure"
fi

# 6b. Copy-fallback failure to remove the original must fail closed: keep the
#     complete backup for recovery, report that the original may be partially
#     modified, and leave originals untouched when rm fails before deleting.
mkdir -p "$SANDBOX/copyfail/repo/results" "$SANDBOX/copyfail/bin"
printf 'keep-copyfail\n' > "$SANDBOX/copyfail/repo/results/orig.txt"
cat > "$SANDBOX/copyfail/bin/mv" <<'EOF'
#!/bin/sh
echo "injected mv failure" >&2
exit 1
EOF
cat > "$SANDBOX/copyfail/bin/rm" <<'EOF'
#!/bin/sh
echo "injected rm failure" >&2
exit 1
EOF
chmod +x "$SANDBOX/copyfail/bin/mv" "$SANDBOX/copyfail/bin/rm"
set +e
(
    cd "$SANDBOX/copyfail/repo"
    export PATH="$SANDBOX/copyfail/bin:$PATH"
    hash -r
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results
) 2>"$SANDBOX/copyfail/err.txt"
copyfail_rc=$?
set -e
[ "$copyfail_rc" -ne 0 ] || fail "preserve_outputs succeeded despite copy-fallback rm failure"
[ "$(cat "$SANDBOX/copyfail/repo/results/orig.txt")" = "keep-copyfail" ] \
    || fail "copy-fallback rm failure deleted/changed original"
grep -q "could not remove the original" "$SANDBOX/copyfail/err.txt" \
    || fail "copy-fallback rm failure diagnostic missing"
grep -q "original may be partially modified" "$SANDBOX/copyfail/err.txt" \
    || fail "copy-fallback rm failure did not report possible partial modification"
grep -q "backup is retained" "$SANDBOX/copyfail/err.txt" \
    || fail "copy-fallback rm failure did not report retained backup"
backup_copyfail=$(find "$SANDBOX/copyfail" -maxdepth 1 -name '.oxo-test-backup.*' | head -1)
[ -n "$backup_copyfail" ] && [ -d "$backup_copyfail" ] \
    || fail "copy-fallback rm failure did not retain backup directory"
[ "$(cat "$backup_copyfail/results/orig.txt")" = "keep-copyfail" ] \
    || fail "retained copy-fallback backup is incomplete"
grep -qF "$(basename "$backup_copyfail")" "$SANDBOX/copyfail/err.txt" \
    || fail "copy-fallback rm failure did not report retained backup path"

# 6b2. Partial rm failure in the copy fallback (rm deletes some original files
#      then exits nonzero) must never delete the complete backup: report the
#      possible partial modification, keep the backup recoverable, and allow
#      restore_outputs to recover the removed files.
mkdir -p "$SANDBOX/copypartial/repo/results/sub" "$SANDBOX/copypartial/bin"
printf 'keep-a\n' > "$SANDBOX/copypartial/repo/results/a.txt"
printf 'keep-b\n' > "$SANDBOX/copypartial/repo/results/sub/b.txt"
cat > "$SANDBOX/copypartial/bin/mv" <<'EOF'
#!/bin/sh
echo "injected mv failure" >&2
exit 1
EOF
cat > "$SANDBOX/copypartial/bin/rm" <<EOF
#!/bin/sh
last=""
for arg in "\$@"; do
    last="\$arg"
done
if [ "\$last" = "results" ]; then
    if [ -f results/a.txt ]; then
        "$REAL_RM" -f -- results/a.txt || exit 1
    fi
    echo "injected partial rm failure" >&2
    exit 1
fi
exec "$REAL_RM" "\$@"
EOF
chmod +x "$SANDBOX/copypartial/bin/mv" "$SANDBOX/copypartial/bin/rm"
set +e
(
    cd "$SANDBOX/copypartial/repo"
    SAVED_PATH="$PATH"
    export PATH="$SANDBOX/copypartial/bin:$PATH"
    hash -r
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results 2>"$SANDBOX/copypartial/err.txt"
    preserve_rc=$?
    [ "$preserve_rc" -ne 0 ] || { echo "preserve_outputs succeeded despite partial rm failure" >&2; exit 10; }
    [ ! -e results/a.txt ] || { echo "injected partial rm did not delete a.txt" >&2; exit 11; }
    [ -d results/sub ] && [ "$(cat results/sub/b.txt)" = "keep-b" ] \
        || { echo "partial rm did not leave the expected partial original" >&2; exit 12; }
    [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] \
        || { echo "backup directory was not retained after partial rm failure" >&2; exit 13; }
    [ "$(cat "$OXO_PRESERVE_BACKUP/results/a.txt")" = "keep-a" ] \
        && [ "$(cat "$OXO_PRESERVE_BACKUP/results/sub/b.txt")" = "keep-b" ] \
        || { echo "retained backup is incomplete after partial rm failure" >&2; exit 14; }
    grep -q "original may be partially modified" "$SANDBOX/copypartial/err.txt" \
        || { echo "partial rm failure did not report possible partial modification" >&2; exit 15; }
    grep -q "backup is retained" "$SANDBOX/copypartial/err.txt" \
        || { echo "partial rm failure did not report retained backup" >&2; exit 16; }
    grep -qF "$(basename "$OXO_PRESERVE_BACKUP")" "$SANDBOX/copypartial/err.txt" \
        || { echo "partial rm failure did not report retained backup path" >&2; exit 17; }
    export PATH="$SAVED_PATH"
    hash -r
    restore_outputs 2>>"$SANDBOX/copypartial/err.txt"
    [ "$(cat results/a.txt)" = "keep-a" ] \
        && [ "$(cat results/sub/b.txt)" = "keep-b" ] \
        || { echo "restore_outputs did not recover files after partial rm failure" >&2; exit 18; }
    [ -z "$OXO_PRESERVE_BACKUP" ] \
        || { echo "backup path not cleared after successful recovery" >&2; exit 19; }
)
copypartial_rc=$?
set -e
[ "$copypartial_rc" -eq 0 ] || fail "partial-rm copy-fallback recovery failed (stage rc=$copypartial_rc)"
if find "$SANDBOX/copypartial" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind after partial-rm recovery"
fi
if find "$SANDBOX/copypartial/repo" -name '.oxo-restore.*' | grep -q .; then
    fail "restore staging directory left behind after partial-rm recovery"
fi

# 6b3. Real-command read-only parent: sibling backup creation and mv out of
#      the read-only directory fail, so preserve falls back to a TMPDIR copy
#      and rm fails partway through deleting writable contents. The complete
#      backup must be retained/registered for recovery; restore while still
#      read-only fails closed, and after restoring write permission succeeds.
mkdir -p "$SANDBOX/ro-parent/repo/results/sub" \
    "$SANDBOX/ro-parent/repo/results/locked" "$SANDBOX/ro-parent-tmp" \
    "$SANDBOX/ro-parent-logs"
printf 'ro-a\n' > "$SANDBOX/ro-parent/repo/results/a.txt"
printf 'ro-b\n' > "$SANDBOX/ro-parent/repo/results/sub/b.txt"
printf 'ro-locked\n' > "$SANDBOX/ro-parent/repo/results/locked/file.txt"
chmod 0555 "$SANDBOX/ro-parent/repo/results/locked"
chmod 0555 "$SANDBOX/ro-parent" "$SANDBOX/ro-parent/repo"
if ( touch "$SANDBOX/ro-parent/repo/probe" ) 2>/dev/null; then
    chmod 0755 "$SANDBOX/ro-parent/repo" "$SANDBOX/ro-parent"
    note "running as root or mode bits ignored; read-only-parent partial-rm test skipped (deterministic 6b2 still ran)"
else
    set +e
    (
        cd "$SANDBOX/ro-parent/repo"
        export TMPDIR="$SANDBOX/ro-parent-tmp"
        # shellcheck disable=SC1090
        source "$LIB"
        preserve_outputs results 2>"$SANDBOX/ro-parent-logs/preserve.err"
        preserve_rc=$?
        [ "$preserve_rc" -ne 0 ] || { echo "preserve succeeded despite read-only parent" >&2; exit 10; }
        [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] \
            || { echo "backup not retained after read-only-parent partial rm" >&2; exit 11; }
        case "$OXO_PRESERVE_BACKUP" in
            "$SANDBOX/ro-parent-tmp"/oxo-test-backup.*) : ;;
            *) echo "expected TMPDIR fallback backup, got $OXO_PRESERVE_BACKUP" >&2; exit 12 ;;
        esac
        [ "$(cat "$OXO_PRESERVE_BACKUP/results/a.txt")" = "ro-a" ] \
            && [ "$(cat "$OXO_PRESERVE_BACKUP/results/sub/b.txt")" = "ro-b" ] \
            && [ "$(cat "$OXO_PRESERVE_BACKUP/results/locked/file.txt")" = "ro-locked" ] \
            || { echo "retained backup incomplete after read-only-parent partial rm" >&2; exit 13; }
        grep -q "original may be partially modified" "$SANDBOX/ro-parent-logs/preserve.err" || exit 14
        grep -q "backup is retained" "$SANDBOX/ro-parent-logs/preserve.err" || exit 15
        grep -qF "$(basename "$OXO_PRESERVE_BACKUP")" "$SANDBOX/ro-parent-logs/preserve.err" || exit 16
        restore_outputs 2>>"$SANDBOX/ro-parent-logs/restore.err"
        restore_rc=$?
        [ "$restore_rc" -ne 0 ] || { echo "restore unexpectedly succeeded on read-only parent" >&2; exit 17; }
        [ -d "$OXO_PRESERVE_BACKUP" ] || { echo "backup deleted during failed read-only-parent restore" >&2; exit 18; }
        chmod 0755 "$SANDBOX/ro-parent/repo"
        restore_outputs 2>>"$SANDBOX/ro-parent-logs/restore.err"
        [ "$(cat results/a.txt)" = "ro-a" ] \
            && [ "$(cat results/sub/b.txt)" = "ro-b" ] \
            && [ "$(cat results/locked/file.txt)" = "ro-locked" ] \
            || { echo "restore after chmod did not recover outputs" >&2; exit 19; }
        if find . -maxdepth 1 -name '.oxo-restore.*' | grep -q .; then
            echo "restore staging left behind after combined read-only recovery" >&2; exit 21
        fi
        [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup path not cleared after recovery" >&2; exit 20; }
    )
    ro_rc=$?
    set -e
    chmod 0755 "$SANDBOX/ro-parent/repo" "$SANDBOX/ro-parent" 2>/dev/null || true
    [ "$ro_rc" -eq 0 ] || fail "read-only-parent partial-rm recovery failed (stage rc=$ro_rc)"
    if find "$SANDBOX/ro-parent-tmp" -maxdepth 1 -name 'oxo-test-backup.*' | grep -q .; then
        fail "TMPDIR backup left behind after read-only-parent recovery"
    fi
    if find "$SANDBOX/ro-parent" -maxdepth 1 -name '.oxo-test-backup.*' | grep -q .; then
        fail "sibling backup left behind after read-only-parent recovery"
    fi
    if find "$SANDBOX/ro-parent/repo" -name '.oxo-restore.*' | grep -q .; then
        fail "restore staging left behind after combined read-only-parent recovery"
    fi
fi

# 6c. A failure on a later preserve path leaves earlier moved paths restorable:
#     the caller restores them, the failing path stays untouched, and the
#     backup is removed only after restoration succeeds.
mkdir -p "$SANDBOX/partial-preserve/repo/results" \
    "$SANDBOX/partial-preserve/repo/logs" "$SANDBOX/partial-preserve/bin"
printf 'pp-results\n' > "$SANDBOX/partial-preserve/repo/results/orig.txt"
printf 'pp-logs\n' > "$SANDBOX/partial-preserve/repo/logs/orig.log"
cat > "$SANDBOX/partial-preserve/bin/mv" <<EOF
#!/bin/sh
case "\$*" in
    *" logs "*) echo "injected mv failure for logs" >&2; exit 1 ;;
esac
exec "$(command -v mv)" "\$@"
EOF
cat > "$SANDBOX/partial-preserve/bin/cp" <<EOF
#!/bin/sh
case "\$*" in
    *" logs "*) echo "injected cp failure for logs" >&2; exit 1 ;;
esac
exec "$(command -v cp)" "\$@"
EOF
chmod +x "$SANDBOX/partial-preserve/bin/mv" "$SANDBOX/partial-preserve/bin/cp"
set +e
(
    cd "$SANDBOX/partial-preserve/repo"
    export PATH="$SANDBOX/partial-preserve/bin:$PATH"
    hash -r
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results logs 2>"$SANDBOX/partial-preserve/preserve.err"
    preserve_rc=$?
    [ "$preserve_rc" -ne 0 ] || exit 2
    [ ! -e results ] || exit 3
    [ "$(cat logs/orig.log)" = "pp-logs" ] || exit 4
    [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] || exit 5
    restore_outputs 2>"$SANDBOX/partial-preserve/restore.err"
    [ "$(cat results/orig.txt)" = "pp-results" ] || exit 6
    [ "$(cat logs/orig.log)" = "pp-logs" ] || exit 7
    [ -z "$OXO_PRESERVE_BACKUP" ] || exit 8
)
partial_preserve_rc=$?
set -e
[ "$partial_preserve_rc" -eq 0 ] || fail "partial preserve failure recovery failed (stage rc=$partial_preserve_rc)"
grep -q "could not back up existing 'logs'" "$SANDBOX/partial-preserve/preserve.err" \
    || fail "partial preserve failure diagnostic missing"
if find "$SANDBOX/partial-preserve" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup left behind after partial preserve recovery"
fi

# 7a. Restore failure is fail-closed: return nonzero, keep backup intact, do
#     not delete the current target, and report where the backup lives. A
#     deterministic mktemp wrapper fails restore staging (root-safe).
mkdir -p "$SANDBOX/restore-fail/repo/results" "$SANDBOX/restore-fail/bin"
printf 'restore-orig\n' > "$SANDBOX/restore-fail/repo/results/orig.txt"
cat > "$SANDBOX/restore-fail/bin/mktemp" <<EOF
#!/bin/sh
case "\$*" in
    *.oxo-restore.*) echo "injected restore mktemp failure" >&2; exit 1 ;;
esac
exec "$REAL_MKTEMP" "\$@"
EOF
chmod +x "$SANDBOX/restore-fail/bin/mktemp"
(
    cd "$SANDBOX/restore-fail/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results
    mkdir -p results
    printf 'partial\n' > results/partial.txt
    SAVED_PATH="$PATH"
    export PATH="$SANDBOX/restore-fail/bin:$PATH"
    hash -r
    set +e
    restore_outputs >"$SANDBOX/restore-fail/out.txt" 2>&1
    rc=$?
    set -e
    [ "$rc" -ne 0 ] || { echo "restore failure returned 0" >&2; cat "$SANDBOX/restore-fail/out.txt" >&2; exit 1; }
    [ -n "$OXO_PRESERVE_BACKUP" ] || { echo "backup path cleared on failure" >&2; exit 1; }
    [ -d "$OXO_PRESERVE_BACKUP" ] || { echo "backup directory deleted on failure" >&2; exit 1; }
    [ "$(cat "$OXO_PRESERVE_BACKUP/results/orig.txt")" = "restore-orig" ] \
        || { echo "backup content lost on failure" >&2; exit 1; }
    [ "$(cat results/partial.txt)" = "partial" ] \
        || { echo "current target was modified despite restore failure" >&2; exit 1; }
    grep -q "restore_outputs failed" "$SANDBOX/restore-fail/out.txt" \
        || { echo "restore failure summary missing" >&2; exit 1; }
    grep -qF "$OXO_PRESERVE_BACKUP" "$SANDBOX/restore-fail/out.txt" \
        || { echo "backup path not reported on restore failure" >&2; exit 1; }
    export PATH="$SAVED_PATH"
    hash -r
    restore_outputs
    [ "$(cat results/orig.txt)" = "restore-orig" ] \
        || { echo "retry restore did not restore originals" >&2; exit 1; }
    [ ! -e results/partial.txt ] || { echo "retry restore kept partial output" >&2; exit 1; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup path not cleared after retry" >&2; exit 1; }
)
if find "$SANDBOX/restore-fail" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind after successful retry restore"
fi

# 7b. Permission-based restore failure (skipped explicitly when the filesystem
#     ignores mode bits, e.g. root); verifies fail-closed and retry recovery.
mkdir -p "$SANDBOX/perm/probe"
chmod 0555 "$SANDBOX/perm/probe"
if ( touch "$SANDBOX/perm/probe/probe" ) 2>/dev/null; then
    chmod 0755 "$SANDBOX/perm/probe"
    note "running as root or mode bits ignored; permission-based restore test skipped (deterministic tests still ran)"
else
    chmod 0755 "$SANDBOX/perm/probe"
    mkdir -p "$SANDBOX/perm/repo/results"
    printf 'perm-orig\n' > "$SANDBOX/perm/repo/results/orig.txt"
    (
        cd "$SANDBOX/perm/repo"
        # shellcheck disable=SC1090
        source "$LIB"
        preserve_outputs results
        mkdir -p results
        printf 'partial\n' > results/partial.txt
        chmod 0555 "$SANDBOX/perm/repo"
        set +e
        restore_outputs >"$SANDBOX/perm/out.txt" 2>&1
        rc=$?
        set -e
        chmod 0755 "$SANDBOX/perm/repo"
        [ "$rc" -ne 0 ] || { echo "unwritable-target restore returned 0" >&2; exit 1; }
        [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] \
            || { echo "backup not retained after permission failure" >&2; exit 1; }
        [ "$(cat "$OXO_PRESERVE_BACKUP/results/orig.txt")" = "perm-orig" ] \
            || { echo "backup content lost after permission failure" >&2; exit 1; }
        restore_outputs
        [ "$(cat results/orig.txt)" = "perm-orig" ] \
            || { echo "restore retry after chmod did not restore originals" >&2; exit 1; }
        [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup path not cleared after retry" >&2; exit 1; }
    )
fi

# 7c. Partial multi-path restore failure: entries restored before the failing
#     one are restored, the failing target is left untouched, and the ENTIRE
#     backup (including entries already restored) is retained; unblocking and
#     retrying restores everything.
mkdir -p "$SANDBOX/partial/repo/a/results" "$SANDBOX/partial/repo/b/logs" \
    "$SANDBOX/partial/repo/.oxo-flow" "$SANDBOX/partial/bin"
printf 'partial-a\n' > "$SANDBOX/partial/repo/a/results/orig.txt"
printf 'partial-b\n' > "$SANDBOX/partial/repo/b/logs/orig.log"
printf 'partial-c\n' > "$SANDBOX/partial/repo/.oxo-flow/state"
cat > "$SANDBOX/partial/bin/mktemp" <<EOF
#!/bin/sh
case "\$*" in
    *b/.oxo-restore.*) echo "injected mktemp failure for b" >&2; exit 1 ;;
esac
exec "$REAL_MKTEMP" "\$@"
EOF
chmod +x "$SANDBOX/partial/bin/mktemp"
(
    cd "$SANDBOX/partial/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs a/results b/logs .oxo-flow
    mkdir -p a/results b/logs .oxo-flow
    printf 'test\n' > a/results/new.txt
    printf 'test\n' > b/logs/new.log
    printf 'test\n' > .oxo-flow/new.json
    SAVED_PATH="$PATH"
    export PATH="$SANDBOX/partial/bin:$PATH"
    hash -r
    set +e
    restore_outputs >"$SANDBOX/partial/out.txt" 2>&1
    rc=$?
    set -e
    [ "$rc" -ne 0 ] || { echo "partial restore failure returned 0" >&2; cat "$SANDBOX/partial/out.txt" >&2; exit 1; }
    [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] \
        || { echo "backup deleted despite partial restore failure" >&2; exit 1; }
    [ -d "$OXO_PRESERVE_BACKUP/a/results" ] && [ -d "$OXO_PRESERVE_BACKUP/b/logs" ] \
        && [ -d "$OXO_PRESERVE_BACKUP/.oxo-flow" ] \
        || { echo "backup entries removed before all restores succeeded" >&2; exit 1; }
    [ "$(cat a/results/orig.txt)" = "partial-a" ] && [ ! -e a/results/new.txt ] \
        || { echo "earlier path was not restored on partial failure" >&2; exit 1; }
    [ "$(cat .oxo-flow/state)" = "partial-c" ] && [ ! -e .oxo-flow/new.json ] \
        || { echo "later path was not attempted after partial failure" >&2; exit 1; }
    [ ! -e b/logs/orig.log ] && [ "$(cat b/logs/new.log)" = "test" ] \
        || { echo "failing target was modified despite restore failure" >&2; exit 1; }
    grep -q "restore_outputs failed" "$SANDBOX/partial/out.txt" \
        || { echo "partial restore failure summary missing" >&2; exit 1; }
    grep -qF "$OXO_PRESERVE_BACKUP" "$SANDBOX/partial/out.txt" \
        || { echo "partial restore backup path not reported" >&2; exit 1; }
    export PATH="$SAVED_PATH"
    hash -r
    restore_outputs
    [ "$(cat a/results/orig.txt)" = "partial-a" ] && [ "$(cat b/logs/orig.log)" = "partial-b" ] \
        && [ "$(cat .oxo-flow/state)" = "partial-c" ] \
        || { echo "retry did not restore all outputs after partial failure" >&2; exit 1; }
    [ ! -e a/results/new.txt ] && [ ! -e b/logs/new.log ] && [ ! -e .oxo-flow/new.json ] \
        || { echo "retry left test-generated outputs behind" >&2; exit 1; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup path not cleared after retry" >&2; exit 1; }
)
if find "$SANDBOX/partial" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind after partial retry restore"
fi
if find "$SANDBOX/partial/repo" -name '.oxo-restore.*' | grep -q .; then
    fail "restore staging directory left behind after partial retry"
fi

# 7d. A missing backup entry is reported as a restore failure and retains the
#     backup directory instead of silently succeeding.
mkdir -p "$SANDBOX/missing/repo/results"
printf 'missing-orig\n' > "$SANDBOX/missing/repo/results/orig.txt"
set +e
(
    cd "$SANDBOX/missing/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results
    rm -rf -- "$OXO_PRESERVE_BACKUP/results"
    mkdir -p results
    printf 'partial\n' > results/partial.txt
    restore_outputs >"$SANDBOX/missing/out.txt" 2>&1
    rc=$?
    [ "$rc" -ne 0 ] || exit 1
    [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] || exit 2
    grep -q "backup entry missing" "$SANDBOX/missing/out.txt" || exit 3
)
missing_rc=$?
set -e
[ "$missing_rc" -eq 0 ] || fail "missing backup entry was not handled fail-closed (stage rc=$missing_rc)"

# 7e. Read-only preserved subdirectories: restore must still succeed after
#     restoring outputs whose original directory modes are 0555, and the
#     backup copy's read-only modes must not make run.sh report a failure.
mkdir -p "$SANDBOX/readonly-sub/repo/results/locked"
printf 'locked-data\n' > "$SANDBOX/readonly-sub/repo/results/locked/file.txt"
chmod 0555 "$SANDBOX/readonly-sub/repo/results/locked"
set +e
(
    cd "$SANDBOX/readonly-sub/repo"
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results
    mkdir -p results
    printf 'new\n' > results/new.txt
    restore_outputs 2>"$SANDBOX/readonly-sub/err.txt"
    restore_rc=$?
    [ "$restore_rc" -eq 0 ] || { echo "restore with read-only preserved subdir returned $restore_rc" >&2; exit 10; }
    [ "$(cat results/locked/file.txt)" = "locked-data" ] \
        || { echo "read-only preserved subdir content not restored" >&2; exit 11; }
    [ ! -e results/new.txt ] || { echo "test output not removed when restoring read-only subdir" >&2; exit 12; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "backup path not cleared after read-only-subdir restore" >&2; exit 13; }
)
readonly_sub_rc=$?
set -e
chmod 0755 "$SANDBOX/readonly-sub/repo/results/locked" 2>/dev/null || true
[ "$readonly_sub_rc" -eq 0 ] || fail "read-only preserved subdir restore failed (stage rc=$readonly_sub_rc)"
if find "$SANDBOX/readonly-sub" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup left behind after read-only-subdir restore"
fi
if find "$SANDBOX/readonly-sub/repo" -name '.oxo-restore.*' | grep -q .; then
    fail "restore staging directory left behind after read-only-subdir restore"
fi

# 7f. Combined invariant: copy-fallback partial rm of a tree containing a
#     read-only subdirectory must restore completely and leave no hidden
#     .oxo-test-backup.* or .oxo-restore.* copies behind.
mkdir -p "$SANDBOX/combined/repo/results/locked" "$SANDBOX/combined/bin"
printf 'combined-other\n' > "$SANDBOX/combined/repo/results/other.txt"
printf 'combined-locked\n' > "$SANDBOX/combined/repo/results/locked/file.txt"
chmod 0555 "$SANDBOX/combined/repo/results/locked"
cat > "$SANDBOX/combined/bin/mv" <<'EOF'
#!/bin/sh
echo "injected mv failure" >&2
exit 1
EOF
cat > "$SANDBOX/combined/bin/rm" <<EOF
#!/bin/sh
last=""
for arg in "\$@"; do
    last="\$arg"
done
if [ "\$last" = "results" ]; then
    "$REAL_RM" -f -- results/other.txt || exit 1
    echo "injected partial rm failure leaving read-only subdir" >&2
    exit 1
fi
exec "$REAL_RM" "\$@"
EOF
chmod +x "$SANDBOX/combined/bin/mv" "$SANDBOX/combined/bin/rm"
set +e
(
    cd "$SANDBOX/combined/repo"
    SAVED_PATH="$PATH"
    export PATH="$SANDBOX/combined/bin:$PATH"
    hash -r
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results 2>"$SANDBOX/combined/preserve.err"
    preserve_rc=$?
    [ "$preserve_rc" -ne 0 ] || { echo "combined preserve unexpectedly succeeded" >&2; exit 10; }
    [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] \
        || { echo "combined backup not retained" >&2; exit 11; }
    [ "$(cat "$OXO_PRESERVE_BACKUP/results/other.txt")" = "combined-other" ] \
        && [ "$(cat "$OXO_PRESERVE_BACKUP/results/locked/file.txt")" = "combined-locked" ] \
        || { echo "combined backup incomplete" >&2; exit 12; }
    [ ! -e results/other.txt ] && [ -d results/locked ] \
        || { echo "expected partial original (other.txt removed, locked remaining)" >&2; exit 13; }
    export PATH="$SAVED_PATH"
    hash -r
    restore_outputs 2>>"$SANDBOX/combined/preserve.err"
    restore_rc=$?
    [ "$restore_rc" -eq 0 ] || { echo "combined restore returned $restore_rc" >&2; cat "$SANDBOX/combined/preserve.err" >&2; exit 14; }
    [ "$(cat results/other.txt)" = "combined-other" ] \
        && [ "$(cat results/locked/file.txt)" = "combined-locked" ] \
        || { echo "combined restore did not recover all content" >&2; exit 15; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "combined backup path not cleared" >&2; exit 16; }
)
combined_rc=$?
set -e
chmod -R u+rwX "$SANDBOX/combined/repo" 2>/dev/null || true
[ "$combined_rc" -eq 0 ] || fail "combined partial-rm + read-only-subdir restore failed (stage rc=$combined_rc)"
if find "$SANDBOX/combined" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind after combined restore"
fi
if find "$SANDBOX/combined/repo" -name '.oxo-restore.*' | grep -q .; then
    fail "restore staging directory left behind after combined restore"
fi

# 7g. Top-level read-only preserved path: on BSD/macOS mv rejects moving a
#     0555 directory even with a writable parent, leaving a read-only target
#     after copy-fallback partial rm. Restore must relax the discarded target
#     enough to move it aside, restore the original copy (with its 0555 mode),
#     clean all staging, and leave no hidden leftovers.
mkdir -p "$SANDBOX/ro-top/repo/results/sub" "$SANDBOX/ro-top/bin"
printf 'top-data\n' > "$SANDBOX/ro-top/repo/results/sub/f.txt"
chmod 0555 "$SANDBOX/ro-top/repo/results"
cat > "$SANDBOX/ro-top/bin/mv" <<EOF
#!/bin/sh
case "\$*" in
    *.oxo-test-backup.*) echo "injected preserve mv failure" >&2; exit 1 ;;
esac
last=""
for arg in "\$@"; do
    last="\$arg"
done
case "\$last" in
    *replaced)
        if [ ! -w results ]; then
            echo "injected read-only move-aside failure" >&2
            exit 1
        fi
        ;;
esac
exec "$REAL_MV" "\$@"
EOF
chmod +x "$SANDBOX/ro-top/bin/mv"
set +e
(
    cd "$SANDBOX/ro-top/repo"
    SAVED_PATH="$PATH"
    export PATH="$SANDBOX/ro-top/bin:$PATH"
    hash -r
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results 2>"$SANDBOX/ro-top/err.txt"
    preserve_rc=$?
    [ "$preserve_rc" -ne 0 ] || { echo "top-level read-only preserve unexpectedly succeeded" >&2; exit 10; }
    [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] \
        || { echo "top-level read-only backup not retained" >&2; exit 11; }
    [ "$(cat "$OXO_PRESERVE_BACKUP/results/sub/f.txt")" = "top-data" ] \
        || { echo "top-level read-only backup incomplete" >&2; exit 12; }
    restore_outputs 2>>"$SANDBOX/ro-top/err.txt"
    restore_rc=$?
    [ "$restore_rc" -eq 0 ] || { echo "top-level read-only restore returned $restore_rc" >&2; cat "$SANDBOX/ro-top/err.txt" >&2; exit 13; }
    [ "$(cat results/sub/f.txt)" = "top-data" ] \
        || { echo "top-level read-only content not restored" >&2; exit 14; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "top-level read-only backup path not cleared" >&2; exit 15; }
)
ro_top_rc=$?
set -e
chmod -R u+rwX "$SANDBOX/ro-top/repo" 2>/dev/null || true
[ "$ro_top_rc" -eq 0 ] || fail "top-level read-only preserved path restore failed (stage rc=$ro_top_rc)"
if find "$SANDBOX/ro-top" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind after top-level read-only restore"
fi
if find "$SANDBOX/ro-top/repo" -name '.oxo-restore.*' | grep -q .; then
    fail "restore staging directory left behind after top-level read-only restore"
fi

# 7h. If moving an existing target aside still fails after relaxing it, restore
#     must fail closed, keep the complete backup, and remove its staging copy
#     (including read-only contents) instead of leaking .oxo-restore.*.
mkdir -p "$SANDBOX/aside-fail/repo/results/locked" "$SANDBOX/aside-fail/bin"
printf 'aside-other\n' > "$SANDBOX/aside-fail/repo/results/other.txt"
printf 'aside-locked\n' > "$SANDBOX/aside-fail/repo/results/locked/file.txt"
chmod 0555 "$SANDBOX/aside-fail/repo/results/locked"
cat > "$SANDBOX/aside-fail/bin/mv" <<EOF
#!/bin/sh
case "\$*" in
    *.oxo-test-backup.*) echo "injected preserve mv failure" >&2; exit 1 ;;
esac
last=""
for arg in "\$@"; do
    last="\$arg"
done
case "\$last" in
    *replaced)
        if [ -f "$SANDBOX/aside-fail/fail-aside" ]; then
            echo "injected move-aside failure" >&2
            exit 1
        fi
        ;;
esac
exec "$REAL_MV" "\$@"
EOF
chmod +x "$SANDBOX/aside-fail/bin/mv"
set +e
(
    cd "$SANDBOX/aside-fail/repo"
    SAVED_PATH="$PATH"
    export PATH="$SANDBOX/aside-fail/bin:$PATH"
    hash -r
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results 2>"$SANDBOX/aside-fail/preserve.err"
    preserve_rc=$?
    [ "$preserve_rc" -ne 0 ] || { echo "aside-fail preserve unexpectedly succeeded" >&2; exit 10; }
    [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] \
        || { echo "aside-fail backup not retained" >&2; exit 11; }
    : > "$SANDBOX/aside-fail/fail-aside"
    restore_outputs 2>"$SANDBOX/aside-fail/restore.err"
    restore_rc=$?
    [ "$restore_rc" -ne 0 ] || { echo "aside-fail restore unexpectedly succeeded" >&2; exit 12; }
    [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] \
        || { echo "aside-fail backup deleted on failed move-aside" >&2; exit 13; }
    [ "$(cat "$OXO_PRESERVE_BACKUP/results/other.txt")" = "aside-other" ] \
        && [ "$(cat "$OXO_PRESERVE_BACKUP/results/locked/file.txt")" = "aside-locked" ] \
        || { echo "aside-fail backup incomplete" >&2; exit 14; }
    grep -q "could not move aside existing" "$SANDBOX/aside-fail/restore.err" || exit 15
    if find . -maxdepth 1 -name '.oxo-restore.*' | grep -q .; then
        echo "restore staging left behind after failed move-aside" >&2; exit 16
    fi
    rm -f "$SANDBOX/aside-fail/fail-aside"
    restore_outputs 2>>"$SANDBOX/aside-fail/restore.err"
    restore_rc=$?
    [ "$restore_rc" -eq 0 ] || { echo "aside-fail retry restore returned $restore_rc" >&2; exit 17; }
    [ "$(cat results/other.txt)" = "aside-other" ] \
        && [ "$(cat results/locked/file.txt)" = "aside-locked" ] \
        || { echo "aside-fail retry did not recover outputs" >&2; exit 18; }
    [ -z "$OXO_PRESERVE_BACKUP" ] || exit 19
)
aside_fail_rc=$?
set -e
chmod -R u+rwX "$SANDBOX/aside-fail/repo" 2>/dev/null || true
[ "$aside_fail_rc" -eq 0 ] || fail "move-aside failure staging cleanup failed (stage rc=$aside_fail_rc)"
if find "$SANDBOX/aside-fail" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup left behind after aside-fail retry"
fi
if find "$SANDBOX/aside-fail/repo" -name '.oxo-restore.*' | grep -q .; then
    fail "restore staging left behind after aside-fail retry"
fi

# 8. Bash 3.2 + `set -u`: an empty OXO_PRESERVE_PATHS array must not abort
#    cleanup, and an empty backup directory must be removed on restore.
(
    cd "$SANDBOX"
    # shellcheck disable=SC1090
    source "$LIB"
    mkdir -p "$SANDBOX/empty-backup"
    OXO_PRESERVE_BACKUP="$SANDBOX/empty-backup"
    OXO_PRESERVE_PATHS=()
    restore_outputs
    [ -z "$OXO_PRESERVE_BACKUP" ] || { echo "empty backup state not cleared" >&2; exit 1; }
    [ ! -e "$SANDBOX/empty-backup" ] || { echo "empty backup directory not removed" >&2; exit 1; }
)
mkdir -p "$SANDBOX/empty-paths/repo/results" "$SANDBOX/empty-paths/bin"
printf 'keep-empty\n' > "$SANDBOX/empty-paths/repo/results/orig.txt"
cat > "$SANDBOX/empty-paths/bin/mv" <<'EOF'
#!/bin/sh
exit 1
EOF
cat > "$SANDBOX/empty-paths/bin/cp" <<'EOF'
#!/bin/sh
exit 1
EOF
chmod +x "$SANDBOX/empty-paths/bin/mv" "$SANDBOX/empty-paths/bin/cp"
set +e
(
    cd "$SANDBOX/empty-paths/repo"
    export PATH="$SANDBOX/empty-paths/bin:$PATH"
    hash -r
    # shellcheck disable=SC1090
    source "$LIB"
    preserve_outputs results 2>"$SANDBOX/empty-paths/err.txt"
    preserve_rc=$?
    [ "$preserve_rc" -ne 0 ] || exit 2
    [ "${#OXO_PRESERVE_PATHS[@]}" -eq 0 ] || exit 3
    [ -n "$OXO_PRESERVE_BACKUP" ] && [ -d "$OXO_PRESERVE_BACKUP" ] || exit 4
    restore_outputs 2>>"$SANDBOX/empty-paths/err.txt"
)
empty_rc=$?
set -e
[ "$empty_rc" -eq 0 ] || fail "empty OXO_PRESERVE_PATHS restore failed (rc=$empty_rc)"
[ "$(cat "$SANDBOX/empty-paths/repo/results/orig.txt")" = "keep-empty" ] \
    || fail "empty-paths backup failure deleted original"
if grep -q "unbound variable" "$SANDBOX/empty-paths/err.txt"; then
    fail "empty OXO_PRESERVE_PATHS triggered bash unbound-variable error"
fi
if find "$SANDBOX/empty-paths" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "empty backup directory leaked after failed preserve"
fi

# 9. Restore-failure injection through the actual test/run.sh (isolated stub
#    sandbox): (a) successful suite + successful restore exits 0 and restores
#    originals; (b) successful suite + failing restore exits nonzero and keeps
#    the backup; (c) failing suite + failing restore preserves the suite rc
#    while keeping the backup. run.sh's per-shard helper scripts and python3
#    are stubs, so the sandbox suite exercises the real preserve/restore
#    wiring without the engine.
make_runsh_sandbox() {
    local sb="$1" helper
    mkdir -p "$sb/repo/test" "$sb/repo/results" "$sb/repo/.oxo-flow" \
        "$sb/repo/logs" "$sb/bin" "$sb/tmp"
    cp "$RUN" "$sb/repo/test/run.sh"
    cp "$LIB" "$sb/repo/test/lib_preserve.sh"
    printf 'suite-preserved\n' > "$sb/repo/results/orig.txt"
    printf 'state\n' > "$sb/repo/.oxo-flow/state"
    printf 'log\n' > "$sb/repo/logs/run.log"
    mkdir -p "$sb/repo/results/locked"
    printf 'locked-data\n' > "$sb/repo/results/locked/file.txt"
    chmod 0555 "$sb/repo/results/locked"
    cat > "$sb/repo/test/preserve_outputs_test.sh" <<'EOF'
#!/usr/bin/env bash
exit 0
EOF
    # Stub every helper run.sh dispatches to; core_checks.sh keeps a hook so
    # 9c can inject a failing suite through the real run.sh code path.
    for helper in core_checks.sh multiqc_stage_test.sh multiqc_publish_test.sh \
                  r_scripts_test.sh star_index_test.sh fastq_gate_test.sh \
                  trim_gate_test.sh star_rsem_test.sh branch_checks_test.sh \
                  optional_branches_test.sh phase3_branches_test.sh \
                  audit_fixes_test.sh \
                  audit_sweep_test.sh mutation_test.sh; do
        cat > "$sb/repo/test/$helper" <<'EOF'
#!/usr/bin/env bash
if [ -n "${STUB_FAIL_SUITE_RC:-}" ]; then
    echo "injected suite failure" >&2
    exit "$STUB_FAIL_SUITE_RC"
fi
exit 0
EOF
    done
    cat > "$sb/bin/python3" <<'EOF'
#!/bin/sh
exit 0
EOF
    cat > "$sb/bin/mktemp" <<EOF
#!/bin/sh
case "\$*" in
    *.oxo-restore.*)
        if [ -f "$sb/repo/.inject-restore-fail" ]; then
            echo "injected mktemp failure during restore" >&2
            exit 1
        fi
        ;;
esac
exec "$REAL_MKTEMP" "\$@"
EOF
    chmod +x "$sb/repo/test/run.sh" "$sb/repo/test"/core_checks.sh \
        "$sb/repo/test"/multiqc_stage_test.sh "$sb/repo/test"/multiqc_publish_test.sh \
        "$sb/repo/test"/r_scripts_test.sh "$sb/repo/test"/star_index_test.sh \
        "$sb/repo/test"/fastq_gate_test.sh "$sb/repo/test"/trim_gate_test.sh \
        "$sb/repo/test"/star_rsem_test.sh \
        "$sb/repo/test"/branch_checks_test.sh \
        "$sb/repo/test"/optional_branches_test.sh \
        "$sb/repo/test"/phase3_branches_test.sh \
        "$sb/repo/test"/audit_fixes_test.sh \
        "$sb/repo/test"/audit_sweep_test.sh "$sb/repo/test"/mutation_test.sh \
        "$sb/bin/python3" "$sb/bin/mktemp"
}

# 9a. Control: successful suite, restore succeeds.
make_runsh_sandbox "$SANDBOX/run-ok"
set +e
(
    cd "$SANDBOX/run-ok/repo"
    export PATH="$SANDBOX/run-ok/bin:$PATH"
    export TMPDIR="$SANDBOX/run-ok/tmp"
    bash test/run.sh
) >"$SANDBOX/run-ok/out.txt" 2>&1
run_ok_rc=$?
set -e
[ "$run_ok_rc" -eq 0 ] || { cat "$SANDBOX/run-ok/out.txt" >&2; fail "stub suite with clean restore exited $run_ok_rc"; }
grep -q "PASS" "$SANDBOX/run-ok/out.txt" || fail "stub suite did not reach PASS"
[ "$(cat "$SANDBOX/run-ok/repo/results/orig.txt")" = "suite-preserved" ] \
    || fail "clean-restore run did not restore results/"
[ "$(cat "$SANDBOX/run-ok/repo/results/locked/file.txt")" = "locked-data" ] \
    || fail "clean-restore run did not restore read-only preserved subdirectory"
[ "$(cat "$SANDBOX/run-ok/repo/.oxo-flow/state")" = "state" ] \
    && [ "$(cat "$SANDBOX/run-ok/repo/logs/run.log")" = "log" ] \
    || fail "clean-restore run did not restore .oxo-flow/logs"
if find "$SANDBOX/run-ok" -maxdepth 1 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind after clean restore"
fi

# 9b. Successful suite + restore failure => nonzero exit, backup retained.
make_runsh_sandbox "$SANDBOX/run-inject-ok"
: > "$SANDBOX/run-inject-ok/repo/.inject-restore-fail"
set +e
(
    cd "$SANDBOX/run-inject-ok/repo"
    export PATH="$SANDBOX/run-inject-ok/bin:$PATH"
    export TMPDIR="$SANDBOX/run-inject-ok/tmp"
    bash test/run.sh
) >"$SANDBOX/run-inject-ok/out.txt" 2>&1
run_fail_restore_rc=$?
set -e
[ "$run_fail_restore_rc" -ne 0 ] || fail "test/run.sh returned 0 despite restore failure"
grep -q "PASS" "$SANDBOX/run-inject-ok/out.txt" \
    || fail "stub suite did not reach PASS before injected restore failure"
grep -q "restore_outputs failed" "$SANDBOX/run-inject-ok/out.txt" \
    || fail "run.sh did not surface restore failure"
grep -q "backup retained" "$SANDBOX/run-inject-ok/out.txt" \
    || fail "run.sh did not report retained backup"
backup_ok=$(find "$SANDBOX/run-inject-ok" -maxdepth 1 -name '.oxo-test-backup.*' | head -1)
[ -n "$backup_ok" ] && [ -d "$backup_ok" ] \
    || fail "backup directory not retained by run.sh on restore failure"
grep -qF "$(basename "$backup_ok")" "$SANDBOX/run-inject-ok/out.txt" \
    || fail "run.sh did not report retained backup path"
[ "$(cat "$backup_ok/results/orig.txt")" = "suite-preserved" ] \
    || fail "retained backup from run.sh lost preserved results"
[ ! -e "$SANDBOX/run-inject-ok/repo/results/orig.txt" ] \
    || fail "restore unexpectedly succeeded under injected failure"
[ "$(cat "$backup_ok/.oxo-flow/state")" = "state" ] \
    && [ "$(cat "$backup_ok/logs/run.log")" = "log" ] \
    || fail "retained backup missing other preserved directories"

# 9c. Failing suite status preserved while restore also fails.
make_runsh_sandbox "$SANDBOX/run-inject-fail"
: > "$SANDBOX/run-inject-fail/repo/.inject-restore-fail"
set +e
(
    cd "$SANDBOX/run-inject-fail/repo"
    export PATH="$SANDBOX/run-inject-fail/bin:$PATH"
    export TMPDIR="$SANDBOX/run-inject-fail/tmp"
    export STUB_FAIL_SUITE_RC=7
    bash test/run.sh
) >"$SANDBOX/run-inject-fail/out.txt" 2>&1
run_fail_rc=$?
set -e
[ "$run_fail_rc" -eq 7 ] || fail "test/run.sh did not preserve failing suite status (got $run_fail_rc)"
grep -q "restore_outputs failed" "$SANDBOX/run-inject-fail/out.txt" \
    || fail "run.sh did not report restore failure alongside suite failure"
grep -q "backup retained" "$SANDBOX/run-inject-fail/out.txt" \
    || fail "run.sh did not report retained backup alongside suite failure"
backup_fail=$(find "$SANDBOX/run-inject-fail" -maxdepth 1 -name '.oxo-test-backup.*' | head -1)
[ -n "$backup_fail" ] && [ -d "$backup_fail" ] \
    || fail "backup not retained when both suite and restore failed"
grep -qF "$(basename "$backup_fail")" "$SANDBOX/run-inject-fail/out.txt" \
    || fail "run.sh did not report retained backup path after suite failure"
[ "$(cat "$backup_fail/results/orig.txt")" = "suite-preserved" ] \
    || fail "retained backup lost results after suite+restore failure"

echo "PASS: preserve_outputs safety checks (bash ${BASH_VERSION})"
