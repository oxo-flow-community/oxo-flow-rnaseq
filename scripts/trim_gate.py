#!/usr/bin/env python3
"""Compute the per-sample nf-core/rnaseq min_trimmed_reads gate marker.

Upstream 3.28 drops a sample from the whole downstream analysis chain when
its trimmed read count is below ``--min_trimmed_reads`` (the trimmed-read
count is computed once after TRIMGALORE). This helper writes ``1`` when the
sample passes and ``0`` when it is dropped, atomically into the declared
marker path. Downstream oxo-flow rules gate on the marker through
``regex_extract(..., '([01])', 1) == 1`` so the threshold is evaluated once
per sample instead of re-reading the trimmed FASTQ for every rule.

``--skip-trimming true`` mirrors upstream: no trim-count drop filter is
applied when trimming is skipped, so the marker is always ``1``. The count
is the number of FASTQ records (4-line records) in the R2 trimmed FASTQ,
identical to the engine's ``reads_count`` definition.
"""
import argparse
import gzip
import os
import sys
import tempfile


def count_fastq_records(path):
    """Count 4-line FASTQ records in a plain or gzip-compressed file."""
    opener = gzip.open if path.endswith(".gz") else open
    lines = 0
    with opener(path, "rb") as handle:
        for _ in handle:
            lines += 1
    if lines % 4 != 0:
        raise ValueError(
            "FASTQ %s has %d lines (not a multiple of 4)" % (path, lines)
        )
    return lines // 4


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trimmed-fastq", required=True,
                        help="trimmed R2 FASTQ whose records are counted")
    parser.add_argument("--min-trimmed-reads", required=True, type=int,
                        help="upstream min_trimmed_reads threshold")
    parser.add_argument("--skip-trimming", default="false",
                        choices=("true", "false"),
                        help="bypass the drop filter when skipping trimming")
    parser.add_argument("--out", required=True, help="output marker path")
    args = parser.parse_args(argv)

    if args.min_trimmed_reads < 0:
        print("trim_gate: --min-trimmed-reads must be >= 0", file=sys.stderr)
        return 2
    if os.path.exists(args.out):
        os.unlink(args.out)
    if args.skip_trimming == "true":
        value = 1
    else:
        try:
            reads = count_fastq_records(args.trimmed_fastq)
        except (OSError, EOFError, ValueError) as exc:
            print("trim_gate: cannot count %s: %s" % (args.trimmed_fastq, exc),
                  file=sys.stderr)
            return 1
        value = 1 if reads >= args.min_trimmed_reads else 0

    out_dir = os.path.dirname(os.path.abspath(args.out))
    os.makedirs(out_dir, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=".trim_gate.", dir=out_dir)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write("%d\n" % value)
        os.replace(tmp, args.out)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise
    return 0


if __name__ == "__main__":
    sys.exit(main())
