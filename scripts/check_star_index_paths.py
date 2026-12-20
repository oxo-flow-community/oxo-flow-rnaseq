#!/usr/bin/env python3
"""Preflight ownership/collision guard for a user-supplied STAR index.

Runs as an output-less rule before prepare_genome::star_index. It fails closed
when config.star_index resolves to the declared output directory (which would
otherwise be deleted by stale-output cleanup) or when the source and declared
output path overlap (one contains the other), so cleanup can never delete a
user-supplied index. Missing or non-directory sources are left to star_index,
which validates them before touching the target.
"""

import argparse
import os
import sys


def canonical(path):
    return os.path.realpath(os.path.abspath(os.path.expanduser(path)))


def within(child, parent):
    try:
        return os.path.commonpath([child, parent]) == parent and child != parent
    except ValueError:
        return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, help="config.star_index")
    parser.add_argument("--target", required=True, help="declared star_index output path")
    args = parser.parse_args()

    if not args.source:
        return 0
    source = canonical(args.source)
    target = canonical(args.target)
    if not os.path.isdir(source):
        return 0
    if source == target:
        saindex = os.path.join(source, "SAindex")
        if not os.path.isfile(saindex) or os.path.getsize(saindex) == 0:
            sys.stderr.write(
                "ERROR: config.star_index resolves to the declared output path "
                "and lacks an SAindex file: %s\n" % source
            )
            return 1
        return 0
    if within(source, target) or within(target, source):
        sys.stderr.write(
            "ERROR: config.star_index and the declared output directory overlap; "
            "refusing to clean a user-supplied index: source=%s target=%s\n"
            % (source, target)
        )
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
