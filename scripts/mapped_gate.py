#!/usr/bin/env python3
"""Compute the per-sample nf-core/rnaseq min_mapped_reads gate marker.

Upstream 3.28.0 filters alignment-derived samples out of quantification,
duplicate marking / UMI dedup, StringTie, BAM QC and bigWig when the aligner's
uniquely/overall mapped read percentage is below ``--min_mapped_reads``
(workflows/rnaseq/main.nf:414-471). The percentage is parsed from the aligner
log exactly as upstream:

* STAR: ``Uniquely mapped reads % | <pct>%``
  (subworkflows/local/align_star/main.nf:11-24; missing -> 0)
* Bowtie2: ``<pct>% overall alignment rate``
  (subworkflows/local/align_bowtie2/main.nf:11-25; missing -> 0)
* HISAT2: ``Overall alignment rate: <pct>%``
  (subworkflows/local/utils_nfcore_rnaseq_pipeline/main.nf:836-849;
  missing -> null, which upstream treats as passing with a warning)

This helper writes ``1`` when the sample passes and ``0`` when it is dropped,
atomically into the declared marker path, mirroring scripts/trim_gate.py.
Downstream oxo-flow rules gate on the marker through
``regex_extract(..., '([01])', 1) == 1`` so the threshold is evaluated once
per sample instead of re-parsing every aligner log.
"""
import argparse
import os
import re
import sys
import tempfile

PATTERNS = {
    "star": re.compile(r"Uniquely mapped reads %\s*\|\s*([\d\.]+)%"),
    "bowtie2": re.compile(r"(\d+\.\d+)% overall alignment rate"),
    "hisat2": re.compile(r"Overall alignment rate:\s*([\d\.]+)%"),
}


def parse_percent(aligner, path):
    """Return the mapped-read percentage as a float, or None for HISAT2 null.

    Missing STAR/Bowtie2 strings mirror upstream's ``0`` default. Missing
    HISAT2 strings return None (never filtered) with the upstream warning.
    """
    matched = None
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            match = PATTERNS[aligner].search(line)
            if match:
                matched = match.group(1)
    if matched is None:
        if aligner == "hisat2":
            print(
                "mapped_gate: Could not find the overall alignment rate in "
                "HISAT2 summary '%s'; the sample will not be filtered on "
                "--min_mapped_reads." % os.path.basename(path),
                file=sys.stderr,
            )
            return None
        print(
            "mapped_gate: %s log %s has no mapped-read percentage line; "
            "treating as 0%% (upstream default)" % (aligner, path),
            file=sys.stderr,
        )
        return 0.0
    try:
        return float(matched)
    except ValueError as exc:
        raise ValueError(
            "cannot parse %s mapped-read percentage %r in %s: %s"
            % (aligner, matched, path, exc)
        )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alignment-log", required=True,
                        help="aligner log carrying the mapped-read percentage")
    parser.add_argument("--aligner", required=True,
                        choices=("star", "bowtie2", "hisat2"),
                        help="which upstream log parser to apply")
    parser.add_argument("--min-mapped-reads", required=True, type=float,
                        help="upstream min_mapped_reads threshold (percentage)")
    parser.add_argument("--out", required=True, help="output marker path")
    args = parser.parse_args(argv)

    if os.path.exists(args.out):
        os.unlink(args.out)
    if args.min_mapped_reads < 0:
        print("mapped_gate: --min-mapped-reads must be >= 0", file=sys.stderr)
        return 2
    try:
        percent = parse_percent(args.aligner, args.alignment_log)
    except (OSError, ValueError) as exc:
        print("mapped_gate: cannot parse %s: %s"
              % (args.alignment_log, exc), file=sys.stderr)
        return 1
    if percent is None:
        value = 1
    else:
        value = 1 if percent >= args.min_mapped_reads else 0

    out_dir = os.path.dirname(os.path.abspath(args.out))
    os.makedirs(out_dir, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=".mapped_gate.", dir=out_dir)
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
