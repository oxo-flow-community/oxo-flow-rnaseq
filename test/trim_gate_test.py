#!/usr/bin/env python3
"""Executed tests for the chain-wide min_trimmed_reads sample drop.

Covers:
  1. Static contract: every post-trim per-sample rule declares the per-sample
     trim_gate marker input and gates its `when` on the marker; pre-trim rules
     do not; aggregation rules declare the marker expand_input; fastqc_filtered
     uses the shared trim-count gate (upstream drop point) instead of a
     post-filter read count.
  2. scripts/trim_gate.py unit boundary: 9/10/11 trimmed reads at threshold 10,
     skip_trimming bypass with a missing trimmed file, malformed/missing input
     fail-closed, stale marker cleanup.
  3. Real-engine target run (quantification::deseq2_qc closure) with
     deterministic boundary stubs on a two-sample cohort (S1 1200 trimmed
     reads, S2 5 trimmed reads, min_trimmed_reads=1000): S2 is trimmed but
     excluded from alignment, Salmon quant, tximport counts and DESeq2; S1
     numeric count is 1200. Mutations (marker always 1; skip_trimming branch)
     prove sensitivity and the upstream bypass.
"""
import gzip
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import tomllib

ROOT = pathlib.Path(__file__).resolve().parent.parent
OXO = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("OXO", "oxo-flow")

MARKER_INPUT = "logs/trim_gate/{sample}.pass"
GATE = ("regex_extract('logs/trim_gate/{sample}.pass', "
        "'([01])', 1) == 1")
PRE_TRIM = {
    "cat_reads", "fq_lint_raw", "fastqc_raw", "umitools_extract_umis",
    "trimgalore", "trimgalore_umi", "trim_skip_passthrough",
    "trim_skip_passthrough_umi", "trimmed_read_gate", "strandedness_meta",
}
AGGREGATES = {"tximport", "tximport_rsem", "tximport_pseudo",
              "rsem_merge_counts", "multiqc_custom_content"}

failures = []


def check(cond, msg):
    if not cond:
        failures.append(msg)
        print("FAIL:", msg)


def load_rules():
    rules = {}
    for path in [ROOT / "main.oxoflow"] + sorted((ROOT / "modules").glob("*.oxoflow")):
        for rule in tomllib.loads(path.read_text()).get("rules", []):
            rules[rule["name"]] = (path.name, rule)
    return rules


def is_downstream(rule):
    return (any("{sample}" in str(out) for out in rule.get("output", []))
            and rule["name"] not in PRE_TRIM)


def static_checks():
    rules = load_rules()
    check(len(rules) == 178, "expected 178 rule templates, got %d" % len(rules))
    gate_rule = rules.get("trimmed_read_gate", (None, {}))[1]
    check(gate_rule.get("input") ==
          ["{config.out_dir}/trimgalore/{sample}_trimmed_2_val_2.fq.gz"],
          "trimmed_read_gate input wrong: %r" % (gate_rule.get("input"),))
    check(gate_rule.get("output") == [MARKER_INPUT],
          "trimmed_read_gate output wrong: %r" % (gate_rule.get("output"),))
    check("scripts/trim_gate.py" in gate_rule.get("shell", ""),
          "trimmed_read_gate shell does not call scripts/trim_gate.py")

    downstream = [name for name, (_f, r) in rules.items() if is_downstream(r)]
    check(len(downstream) == 119, "expected 119 downstream rules, got %d" % len(downstream))
    for name in downstream:
        fname, rule = rules[name]
        inputs = [str(x) for x in rule.get("input", [])]
        check(inputs and inputs[-1] == MARKER_INPUT,
              "%s (%s): marker input must be the last declared input, got %r"
              % (name, fname, inputs[-3:]))
        when = rule.get("when", "")
        check(when.count(GATE) == 1, "%s (%s): shared trim gate missing/duplicated: %r"
              % (name, fname, when))
        check("reads_count(" not in when,
              "%s (%s): stale branch reads_count gate remains: %r" % (name, fname, when))
    for name in PRE_TRIM:
        rule = rules.get(name, (None, {}))[1]
        join = " ".join(str(x) for x in rule.get("input", [])) + " " + rule.get("when", "")
        check("trim_gate" not in join,
              "%s must stay pre-trim (no gate input/when)" % name)
    for name in AGGREGATES:
        fname, rule = rules[name]
        expanded = json.dumps(rule.get("expand_inputs", []))
        check(MARKER_INPUT in expanded,
              "%s (%s): marker expand_inputs entry missing" % (name, fname))
    for name in ("fastqc_filtered_bbsplit", "fastqc_filtered_sortmerna",
                 "fastqc_filtered_bowtie2", "fastqc_filtered_ribodetector"):
        when = rules[name][1].get("when", "")
        check("bbsplit/{sample}" not in when and "sortmerna/" not in when
              and "bowtie2_rrna/" not in when and "ribodetector/" not in when,
              "%s gate still reads a post-filter source" % name)
    meta = json.loads((ROOT / "metadata.json").read_text())
    check(meta.get("rule_count") == len(rules),
          "metadata rule_count %r != %d" % (meta.get("rule_count"), len(rules)))
    check("trimmed_read_gate" in meta.get("scope", []),
          "metadata scope missing trimmed_read_gate")
    print("  static contract: 119 post-trim rules gated, 178 templates, metadata aligned")


def write_fastq_gz(path, n):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for i in range(n):
            fh.write("@r%d\nACGT\n+\nIIII\n" % i)


def script_unit_checks(tmp):
    script = str(ROOT / "scripts" / "trim_gate.py")
    fq = pathlib.Path(tmp) / "S1_trimmed_2_val_2.fq.gz"
    out = pathlib.Path(tmp) / "marker" / "S1.pass"
    results = {}
    for n in (9, 10, 11):
        write_fastq_gz(fq, n)
        out.unlink(missing_ok=True)
        p = subprocess.run([sys.executable, script, "--trimmed-fastq", str(fq),
                            "--min-trimmed-reads", "10", "--skip-trimming",
                            "false", "--out", str(out)],
                           capture_output=True, text=True)
        results[n] = (p.returncode, out.read_text().strip() if out.exists() else None)
    check(results == {9: (0, "0"), 10: (0, "1"), 11: (0, "1")},
          "trim_gate boundary wrong (expected 9->0, 10/11->1): %r" % results)
    # skip_trimming bypass writes 1 even when the trimmed file is absent
    missing = pathlib.Path(tmp) / "missing.fq.gz"
    out.unlink(missing_ok=True)
    p = subprocess.run([sys.executable, script, "--trimmed-fastq", str(missing),
                        "--min-trimmed-reads", "10", "--skip-trimming", "true",
                        "--out", str(out)], capture_output=True, text=True)
    check(p.returncode == 0 and out.read_text().strip() == "1",
          "skip_trimming bypass did not write 1 for a missing trimmed file")
    # failure is fail-closed and clears a stale marker
    out.write_text("1\n")
    p = subprocess.run([sys.executable, script, "--trimmed-fastq", str(missing),
                        "--min-trimmed-reads", "10", "--skip-trimming", "false",
                        "--out", str(out)], capture_output=True, text=True)
    check(p.returncode != 0 and not out.exists(),
          "missing trimmed input did not fail closed / clear stale marker")
    bad = pathlib.Path(tmp) / "bad.fq.gz"
    with gzip.open(bad, "wt") as fh:
        fh.write("@r1\nACGT\n+\n")
    out.write_text("1\n")
    p = subprocess.run([sys.executable, script, "--trimmed-fastq", str(bad),
                        "--min-trimmed-reads", "10", "--skip-trimming", "false",
                        "--out", str(out)], capture_output=True, text=True)
    check(p.returncode != 0 and not out.exists(),
          "malformed FASTQ did not fail closed / clear stale marker")
    print("  trim_gate.py boundary/bypass/fail-closed unit checks passed")


STUB = r'''
import json, os, shutil, sys
tool = sys.argv[1]
args = sys.argv[2:]

def opt(name, default=None):
    for i, a in enumerate(args):
        if a == name and i + 1 < len(args):
            return args[i + 1]
    return default

def count_reads(path):
    import gzip
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rb") as fh:
        return sum(1 for _ in fh) // 4

if tool == "trim_galore":
    r1, r2 = args[-2], args[-1]
    prefix = os.path.basename(r1)[:-len("_trimmed_1.fastq.gz")]
    shutil.copyfile(r1, prefix + "_trimmed_1_val_1.fq.gz")
    shutil.copyfile(r2, prefix + "_trimmed_2_val_2.fq.gz")
    for mate in ("1_val_1", "2_val_2"):
        for ext in (".html", ".zip"):
            open("%s_trimmed_%s_fastqc%s" % (prefix, mate, ext), "w").write("stub\n")
    for mate in ("1", "2"):
        open("%s_trimmed_%s.fastq.gz_trimming_report.txt" % (prefix, mate), "w").write("stub report\n")
elif tool == "STAR":
    if opt("--runMode") == "genomeGenerate":
        gd = opt("--genomeDir")
        os.makedirs(gd, exist_ok=True)
        for name in ("SA", "SAindex", "genomeParameters.txt", "chrNameLength.txt"):
            open(os.path.join(gd, name), "w").write("stub\n")
    else:
        # --readFilesIn appears once with two values
        i = args.index("--readFilesIn")
        r1, r2 = args[i + 1], args[i + 2]
        n = count_reads(r2)
        prefix = opt("--outFileNamePrefix", "sample.")
        open(prefix + "Log.final.out", "w").write("Uniquely mapped reads %% | 90.00%%\n")
        open(prefix + "Log.out", "w").write("stub log\n")
        open(prefix + "Log.progress.out", "w").write("stub progress\n")
        open(prefix + "SJ.out.tab", "w").write("chr1\t1\t100\t+\t1\n")
        open(prefix + "Aligned.out.bam", "w").write("STUB_BAM reads=%d\n" % n)
        open(prefix + "Aligned.toTranscriptome.out.bam", "w").write("STUB_BAM reads=%d\n" % n)
elif tool == "salmon":
    out = opt("-o")
    bam = opt("-a")
    reads = 0
    if bam and os.path.exists(bam):
        for line in open(bam):
            if "reads=" in line:
                reads = int(line.split("reads=")[1].split()[0])
                break
    gtf = opt("--geneMap")
    tx = "GENE1_t1"
    if gtf and os.path.exists(gtf):
        for line in open(gtf):
            if line.startswith("#") or "\t" not in line:
                continue
            for part in line.split("\t")[8].split(";"):
                part = part.strip()
                if part.startswith("transcript_id"):
                    tx = part.split('"')[1]
                    break
            else:
                continue
            break
    os.makedirs(os.path.join(out, "aux_info"), exist_ok=True)
    with open(os.path.join(out, "quant.sf"), "w") as fh:
        fh.write("Name\tLength\tEffectiveLength\tTPM\tNumReads\n")
        fh.write("%s\t100\t100\t1000\t%d\n" % (tx, reads))
    os.makedirs(os.path.join(out, "logs"), exist_ok=True)
    open(os.path.join(out, "quant.genes.sf"), "w").write("Name\tNumReads\n" + tx + "\t%d\n" % reads)
    open(os.path.join(out, "logs", "salmon_quant.log"), "w").write("stub salmon log\n")
    json.dump({"num_processed": reads}, open(os.path.join(out, "aux_info", "meta_info.json"), "w"))
    json.dump({"unique": reads}, open(os.path.join(out, "lib_format_counts.json"), "w"))
elif tool == "Rscript":
    script = os.path.basename(args[0])
    if script == "tximport.r":
        qdir = opt("--quants-dir")
        prefix = opt("--prefix")
        tx2gene = opt("--tx2gene")
        genes = []
        for line in open(tx2gene):
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 2:
                genes.append((cols[1], cols[2] if len(cols) > 2 else cols[1]))
        samples = sorted(d for d in os.listdir(qdir) if os.path.isdir(os.path.join(qdir, d)))
        counts = {}
        for s in samples:
            n = 0
            with open(os.path.join(qdir, s, "quant.sf")) as fh:
                next(fh)
                for line in fh:
                    if line.strip():
                        n += int(float(line.split("\t")[4]))
            counts[s] = n
        for suffix in ("gene_counts.tsv", "gene_counts_scaled.tsv",
                       "gene_counts_length_scaled.tsv", "gene_lengths.tsv",
                       "gene_tpm.tsv", "transcript_counts.tsv",
                       "transcript_tpm.tsv", "transcript_lengths.tsv",
                       "tx2gene_augmented.tsv"):
            with open(prefix + "." + suffix, "w") as fh:
                fh.write("\t".join(["gene_id", "gene_name"] + samples) + "\n")
                for gid, gname in genes[:5]:
                    row = [gid, gname]
                    for s in samples:
                        if suffix == "gene_tpm.tsv":
                            row.append(str(counts[s] / 10.0))
                        elif suffix == "gene_lengths.tsv":
                            row.append("100")
                        else:
                            row.append(str(counts[s]))
                    fh.write("\t".join(row) + "\n")
        open(prefix + ".R_sessionInfo.log", "w").write("stub R session\n")
    elif script == "deseq2_qc.r":
        count_file = opt("--count_file")
        outdir = opt("--outdir")
        prefix = opt("--outprefix", "deseq2")
        header = open(count_file).readline().rstrip("\n").split("\t")
        log = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           "deseq2_input.log")
        with open(log, "w") as fh:
            fh.write(open(count_file).read())
        os.makedirs(os.path.join(outdir, "size_factors"), exist_ok=True)
        open(os.path.join(outdir, prefix + ".dds.RData"), "w").write("stub dds\n")
        open(os.path.join(outdir, prefix + ".pca.vals.txt"), "w").write("PC1\tPC2\n0.1\t0.2\n")
        open(os.path.join(outdir, prefix + ".plots.pdf"), "w").write("stub pdf\n")
        open(os.path.join(outdir, prefix + ".sample.dists.txt"), "w").write("s1\ts2\ns1\t0\t1\n")
        open(os.path.join(outdir, "size_factors", prefix + ".size_factors.RData"), "w").write("stub sf\n")
        open(os.path.join(outdir, "R_sessionInfo.log"), "w").write("stub R session\n")
        open(os.path.join(outdir, "deseq2.qc.status"), "w").write(
            "ok samples=%d columns=%s\n" % (len(header) - 2, ",".join(header[2:])))
    else:
        raise SystemExit("Rscript stub: unexpected script " + script)
else:
    raise SystemExit("unknown stub tool " + tool)
'''


def make_sandbox(tmp):
    sb = pathlib.Path(tmp) / "repo"
    shutil.copytree(ROOT, sb, ignore=shutil.ignore_patterns(
        ".git", ".oxo-flow", "results", "logs", "__pycache__", "*.tmp"))
    # S2 becomes the low-read sample (5 reads); S1 stays at the 1200-read fixture.
    write_fastq_gz(sb / "test/fixtures/raw/S2_R1.fastq.gz", 5)
    write_fastq_gz(sb / "test/fixtures/raw/S2_R2.fastq.gz", 5)
    bin_dir = pathlib.Path(tmp) / "bin"
    bin_dir.mkdir()
    dispatcher = bin_dir / "_stub.py"
    dispatcher.write_text(STUB)
    py = sys.executable
    for tool in ("trim_galore", "STAR", "salmon", "Rscript"):
        wrapper = bin_dir / tool
        wrapper.write_text('#!/bin/sh\nexec "%s" "%s" "%s" "$@"\n' % (py, dispatcher, tool))
        wrapper.chmod(0o755)
    (bin_dir / "python").write_text('#!/bin/sh\nexec "%s" "$@"\n' % py)
    (bin_dir / "python").chmod(0o755)
    (bin_dir / "conda").write_text(
        '#!/usr/bin/env bash\n'
        'if [ "${1:-}" = "--version" ]; then echo "conda 4.12.0"; exit 0; fi\n'
        'if [ "${1:-}" = "env" ] && [ "${2:-}" = "list" ]; then exit 0; fi\n'
        'if [ "${1:-}" = "run" ]; then\n'
        '  shift\n'
        '  while [ $# -gt 0 ] && [ "$1" != "bash" ]; do shift; done\n'
        '  [ "${1:-}" = "bash" ] && shift\n'
        '  [ "${1:-}" = "-c" ] && shift\n'
        '  cmd="$1"\n'
        '  export CONDA_PREFIX="%s/.fake-conda-env"\n'
        '  mkdir -p "$CONDA_PREFIX/bin"\n'
        '  exec bash -c "$cmd"\n'
        'fi\n'
        'echo "fake conda: unsupported $*" >&2; exit 2\n' % tmp)
    (bin_dir / "conda").chmod(0o755)
    return sb, bin_dir


def run_workflow(sb, bin_dir, extra=(), min_trimmed_reads=1000):
    env = dict(os.environ)
    env["PATH"] = str(bin_dir) + os.pathsep + env.get("PATH", "")
    log = pathlib.Path(sb).parent / "deseq2_input.log"
    cmd = [OXO, "run", "main.oxoflow", "-j", "2", "--skip-env-setup", "--yes",
           "--rerun", "-t", "quantification::deseq2_qc",
           "--arg", "min_trimmed_reads=%d" % min_trimmed_reads] + list(extra)
    proc = subprocess.run(cmd, cwd=sb, env=env, capture_output=True, text=True,
                          timeout=240)
    return proc, log


def matrix_header(sb):
    header = (sb / "results/star_salmon/salmon.merged.gene_counts.tsv").read_text().splitlines()[0]
    return header.split("\t")


def matrix_rows(sb):
    rows = {}
    for line in (sb / "results/star_salmon/salmon.merged.gene_counts.tsv").read_text().splitlines()[1:]:
        cols = line.split("\t")
        rows[cols[0]] = cols
    return rows


def engine_run_checks(tmp):
    sandbox, bin_dir = make_sandbox(tmp)
    try:
        proc, log = run_workflow(sandbox, bin_dir)
        check(proc.returncode == 0,
              "low-read baseline engine run failed: %s\n%s" % (proc.returncode, proc.stderr[-3000:]))
        if proc.returncode != 0:
            return
        p1 = sandbox / "logs/trim_gate/S1.pass"
        p2 = sandbox / "logs/trim_gate/S2.pass"
        check(p1.is_file() and p1.read_text().strip() == "1",
              "S1 gate marker should be 1: %r" % (p1.read_text() if p1.exists() else None))
        check(p2.is_file() and p2.read_text().strip() == "0",
              "S2 gate marker should be 0: %r" % (p2.read_text() if p2.exists() else None))
        # trimming still happens for both samples (fail_trimmed table input)
        for s in ("S1", "S2"):
            check((sandbox / ("results/trimgalore/%s_trimmed_2_val_2.fq.gz" % s)).is_file(),
                  "trimming skipped for %s" % s)
            check((sandbox / ("results/trimgalore/%s_trimmed_2.fastq.gz_trimming_report.txt" % s)).is_file(),
                  "trim report missing for %s" % s)
        check((sandbox / "results/star_salmon/log/S1.Log.final.out").is_file(),
              "S1 STAR alignment output missing")
        check(not (sandbox / "results/star_salmon/log/S2.Log.final.out").exists(),
              "S2 (low-read) was aligned downstream")
        check((sandbox / "results/star_salmon/S1/quant.sf").is_file(),
              "S1 Salmon quant missing")
        check(not (sandbox / "results/star_salmon/S2/quant.sf").exists(),
              "S2 (low-read) was quantified downstream")
        header = matrix_header(sandbox)
        check(header == ["gene_id", "gene_name", "S1"],
              "tximport matrix columns should be S1 only, got %r" % header)
        rows = matrix_rows(sandbox)
        first = rows.get("GENE1")
        check(first is not None and first[2] == "1200",
              "tximport S1 numeric count should be 1200, got %r" % (first,))
        log_text = log.read_text() if log.exists() else ""
        hdr = log_text.splitlines()[0].split("\t") if log_text else []
        check(hdr == ["gene_id", "gene_name", "S1"],
              "DESeq2 count_file columns should be S1 only, got %r" % hdr)
        check("S2" not in log_text and "1200" in log_text,
              "DESeq2 count_file still contains S2 or lost the S1 numeric count")
        check((sandbox / "results/star_salmon/deseq2_qc/deseq2.qc.status").is_file(),
              "DESeq2 QC did not publish its status marker")

        # skip_trimming=true bypasses the upstream trim-count drop filter
        shutil.rmtree(sandbox / "results")
        shutil.rmtree(sandbox / ".oxo-flow", ignore_errors=True)
        proc2, _log = run_workflow(sandbox, bin_dir,
                                   ["--arg", "skip_trimming=true"],
                                   min_trimmed_reads=5000)
        check(proc2.returncode == 0,
              "skip_trimming bypass engine run failed: %s\n%s"
              % (proc2.returncode, proc2.stderr[-2500:]))
        if proc2.returncode == 0:
            check((sandbox / "logs/trim_gate/S2.pass").read_text().strip() == "1",
                  "skip_trimming=true did not bypass the gate for S2")
            check(matrix_header(sandbox) == ["gene_id", "gene_name", "S1", "S2"],
                  "skip_trimming=true should include S2 in the matrix: %r"
                  % matrix_header(sandbox))

        # mutation: marker always passing lets the low-read sample leak downstream
        shutil.rmtree(sandbox / "results")
        shutil.rmtree(sandbox / ".oxo-flow", ignore_errors=True)
        script = sandbox / "scripts/trim_gate.py"
        text = script.read_text()
        old = "value = 1 if reads >= args.min_trimmed_reads else 0"
        check(old in text, "mutation target missing in scripts/trim_gate.py")
        script.write_text(text.replace(old, "value = 1", 1))
        proc3, _log = run_workflow(sandbox, bin_dir)
        check(proc3.returncode == 0,
              "mutation run failed unexpectedly: %s\n%s"
              % (proc3.returncode, proc3.stderr[-2000:]))
        if proc3.returncode == 0:
            header3 = matrix_header(sandbox)
            check("S2" in header3 and matrix_rows(sandbox)["GENE1"][-1] == "5",
                  "gate-revert mutation did not leak S2 (5 reads) into the matrix: %r"
                  % header3)
    finally:
        shutil.rmtree(pathlib.Path(tmp) / "repo", ignore_errors=True)


def main():
    if not (os.path.isfile(OXO) or shutil.which(OXO)):
        raise SystemExit("oxo-flow binary not available (pass path or set OXO)")
    # Full runs execute every section. Mutation self-tests set TRIM_GATE_ONLY
    # to the section that owns the mutated assertion (static contract, helper
    # unit boundary, or the executed engine run) so each mutation exercises
    # its targeted check without re-running unrelated engine closures.
    only = os.environ.get("TRIM_GATE_ONLY", "all")
    if only not in ("all", "static", "unit", "engine"):
        raise SystemExit("TRIM_GATE_ONLY must be all, static, unit or engine")
    if only in ("all", "static"):
        static_checks()
    with tempfile.TemporaryDirectory(prefix="rnaseq-trim-gate-") as tmp:
        if only in ("all", "unit"):
            script_unit_checks(tmp)
        if only in ("all", "engine"):
            engine_run_checks(tmp)
    if failures:
        print("\n%d trim-gate FAILURE(S)" % len(failures))
        for f in failures:
            print(" -", f)
        return 1
    if only == "all":
        print("trim_gate tests: all executed checks and mutations passed")
    else:
        print("trim_gate tests (%s): executed checks passed" % only)
    return 0


if __name__ == "__main__":
    sys.exit(main())
