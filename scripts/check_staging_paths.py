#!/usr/bin/env python3
"""Preflight ownership guard for user-supplied reference/index staging paths.

Runs as an output-less rule before a staging rule can remove its declared
output. Fails closed when the configured source is missing/wrong-typed, resolves
to the declared output path in a form that cannot be staged in place, or
overlaps the output path (either contains or lies inside it). This guarantees
cleanup can never delete a user-supplied index/reference or a sentinel in it.
"""

import argparse
import os
import sys

ARCHIVE_SUFFIXES = (".tar.gz", ".tgz", ".tar")


def canonical(path):
    return os.path.realpath(os.path.abspath(os.path.expanduser(path)))


def within(child, parent):
    try:
        return os.path.commonpath([child, parent]) == parent and child != parent
    except ValueError:
        return False


def fail(message):
    sys.stderr.write("ERROR: %s\n" % message)
    return 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, help="configured user-supplied path")
    parser.add_argument("--target", required=True, help="declared staging output path")
    parser.add_argument(
        "--kind", required=True, choices=("dir", "file", "archive-or-dir"),
        help="expected source kind (archive-or-dir accepts .tar/.tgz/.tar.gz)",
    )
    parser.add_argument("--deny-same-path", action="store_true",
                        help="reject source==target even when it exists (e.g. in-place transform)")
    parser.add_argument("--label", default="source", help="config key name for diagnostics")
    args = parser.parse_args()

    if not args.source:
        return 0
    source = canonical(args.source)
    target = canonical(args.target)
    is_archive = (
        args.kind == "archive-or-dir"
        and args.source.lower().endswith(ARCHIVE_SUFFIXES)
    )

    if args.kind == "dir":
        if not os.path.isdir(source):
            return fail("%s is not a populated directory: %s" % (args.label, args.source))
    elif args.kind == "file":
        if not os.path.isfile(source) or os.path.getsize(source) == 0:
            return fail("%s missing or empty: %s" % (args.label, args.source))
    else:
        if is_archive:
            if not os.path.isfile(source) or os.path.getsize(source) == 0:
                return fail("%s archive missing or empty: %s" % (args.label, args.source))
        elif not os.path.isdir(source):
            return fail("%s is not a directory or archive: %s" % (args.label, args.source))

    if source == target:
        if args.deny_same_path or is_archive:
            return fail(
                "%s resolves to the declared output path and cannot be staged in place: %s"
                % (args.label, source)
            )
        return 0
    if within(source, target) or within(target, source):
        return fail(
            "%s and the declared output path overlap; refusing to clean a "
            "user-supplied path: %s -> %s (target %s)"
            % (args.label, args.source, source, target)
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
