#!/usr/bin/env bash
# Source this helper to canonicalize staging source/target paths without
# requiring python in the tool environment. Symlinks (including relative link
# targets and symlinked parent directories) are resolved with a bounded loop;
# a not-yet-created target is resolved through its existing parent directory.

stage_canonical() {
    local p="$1" target dir n=0
    while [ -L "$p" ] && [ "$n" -lt 40 ]; do
        target=$(readlink "$p") || return 1
        case "$target" in
            /*) p="$target" ;;
            *) p="$(dirname "$p")/$target" ;;
        esac
        n=$((n + 1))
    done
    if [ -d "$p" ]; then
        (cd "$p" && pwd -P)
    else
        dir=$(dirname "$p")
        [ -d "$dir" ] || return 1
        printf '%s/%s\n' "$(cd "$dir" && pwd -P)" "$(basename "$p")"
    fi
}

# Absolute logical path for publishing a symlink to the supplied source
# (preserves the user-visible path spelling while comparisons use canonical).
stage_logical_abs() {
    local p="$1" dir
    case "$p" in
        /*) printf '%s\n' "$p"; return 0 ;;
    esac
    dir=$(dirname "$p")
    [ -d "$dir" ] || return 1
    printf '%s/%s\n' "$(cd "$dir" && pwd)" "$(basename "$p")"
}
