#!/usr/bin/env bash
# Preserve pre-existing workflow outputs around an acceptance test that must
# start from a clean tree. Source this file, call preserve_outputs <paths...>
# before any cleanup, and call restore_outputs from an EXIT trap.
#
# Each path is moved to a hidden backup directory on the same filesystem
# (falling back to a copy, then a TMPDIR backup directory when the parent is
# not writable). Restoration is fail-closed: the backup is deleted only after
# every preserved path has been restored; on any failure restore_outputs
# returns non-zero and retains the backup for recovery.

OXO_PRESERVE_BACKUP=""
OXO_PRESERVE_PATHS=()

preserve_outputs() {
    local p base dest parent backup
    for p in "$@"; do
        if [ ! -e "$p" ] && [ ! -L "$p" ]; then continue; fi
        base=$(basename -- "$p")
        case "$base" in
            ""|"."|".."|"/")
                echo "ERROR: invalid path '$p' to preserve; aborting without deleting it" >&2
                return 1
                ;;
        esac
        if [ -z "$OXO_PRESERVE_BACKUP" ]; then
            parent=$(cd .. && pwd) || {
                echo "ERROR: could not resolve the parent directory for the backup of '$p'" >&2
                return 1
            }
            backup=""
            if backup=$(mktemp -d "$parent/.oxo-test-backup.XXXXXX" 2>/dev/null) \
                && [ -n "$backup" ] && [ -d "$backup" ]; then
                :
            else
                backup=$(mktemp -d "${TMPDIR:-/tmp}/oxo-test-backup.XXXXXX" 2>/dev/null) || backup=""
            fi
            if [ -z "$backup" ] || [ ! -d "$backup" ]; then
                echo "ERROR: could not create a backup directory; aborting without deleting '$p'" >&2
                return 1
            fi
            OXO_PRESERVE_BACKUP="$backup"
        fi
        dest="$OXO_PRESERVE_BACKUP/$base"
        if mv -- "$p" "$dest" 2>/dev/null; then
            :
        elif cp -a -- "$p" "$dest" 2>/dev/null; then
            if ! rm -rf -- "$p" 2>/dev/null; then
                echo "ERROR: copied '$p' to backup but could not remove the original; aborting" >&2
                return 1
            fi
        else
            echo "ERROR: could not back up existing '$p' before test cleanup; aborting without deleting it" >&2
            return 1
        fi
        OXO_PRESERVE_PATHS+=("$base")
    done
    return 0
}

restore_outputs() {
    [ -n "$OXO_PRESERVE_BACKUP" ] || return 0
    local backup="$OXO_PRESERVE_BACKUP"
    local base src dst failed=0
    local remaining=()
    if [ ! -d "$backup" ]; then
        echo "ERROR: backup directory '$backup' is missing; cannot restore preserved outputs" >&2
        return 1
    fi
    if [ "${#OXO_PRESERVE_PATHS[@]}" -eq 0 ]; then
        # A backup dir can exist without recorded paths when preserve_outputs
        # failed on its first move. Remove it only if it is empty; never delete
        # data that has no recorded restore path.
        if rmdir -- "$backup" 2>/dev/null; then
            OXO_PRESERVE_BACKUP=""
            return 0
        fi
        if [ -n "$(ls -A -- "$backup" 2>/dev/null)" ]; then
            echo "ERROR: backup '$backup' contains files but no restore paths were recorded; keeping it" >&2
            return 1
        fi
        echo "ERROR: could not remove empty backup directory '$backup'; keeping it" >&2
        return 1
    fi
    for base in "${OXO_PRESERVE_PATHS[@]}"; do
        case "$base" in
            ""|"."|".."|/*)
                echo "ERROR: refusing invalid restore path entry '$base'; keeping backup '$backup'" >&2
                failed=1
                remaining+=("$base")
                continue
                ;;
        esac
        src="$backup/$base"
        dst="./$base"
        if [ ! -e "$src" ] && [ ! -L "$src" ]; then
            echo "ERROR: backup entry missing: '$src'; keeping backup '$backup'" >&2
            failed=1
            remaining+=("$base")
            continue
        fi
        if ! rm -rf -- "$dst" 2>/dev/null || [ -e "$dst" ] || [ -L "$dst" ]; then
            echo "ERROR: could not remove test output '$dst' before restoring '$base'; keeping backup '$backup'" >&2
            failed=1
            remaining+=("$base")
            continue
        fi
        if mv -- "$src" "$dst" 2>/dev/null; then
            :
        elif cp -a -- "$src" "$dst" 2>/dev/null; then
            :
        else
            echo "ERROR: could not restore '$base' from '$backup' to '$dst'; keeping backup '$backup'" >&2
            failed=1
            remaining+=("$base")
            continue
        fi
        if [ ! -e "$dst" ] && [ ! -L "$dst" ]; then
            echo "ERROR: restore of '$base' reported success but '$dst' is missing; keeping backup '$backup'" >&2
            failed=1
            remaining+=("$base")
            continue
        fi
    done
    if [ "$failed" -ne 0 ]; then
        OXO_PRESERVE_PATHS=("${remaining[@]}")
        echo "ERROR: failed to restore all preserved outputs; backup retained at '$backup'" >&2
        return 1
    fi
    if ! rm -rf -- "$backup"; then
        echo "ERROR: restored outputs but could not remove backup '$backup'; keeping it for retry" >&2
        return 1
    fi
    OXO_PRESERVE_BACKUP=""
    OXO_PRESERVE_PATHS=()
    return 0
}
