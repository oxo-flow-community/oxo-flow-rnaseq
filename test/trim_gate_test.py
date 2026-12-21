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
        qtype = opt("--quant-type", "salmon")
        genes = []
        for line in open(tx2gene):
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 2 and cols[0] not in ("transcript_id", "tx_id"):
                genes.append((cols[1], cols[2] if len(cols) > 2 else cols[1]))
        counts = {}
        if qtype == "rsem":
            samples = sorted(f[:-len(".isoforms.results")] for f in os.listdir(qdir)
                             if f.endswith(".isoforms.results"))
            for s in samples:
                n = 0
                with open(os.path.join(qdir, s + ".isoforms.results")) as fh:
                    next(fh)
                    for line in fh:
                        if line.strip():
                            n += int(float(line.split("\t")[4]))
                counts[s] = n
        else:
            samples = sorted(d for d in os.listdir(qdir)
                             if os.path.isdir(os.path.join(qdir, d)))
            fname = "abundance.tsv" if qtype == "kallisto" else "quant.sf"
            col = 3 if qtype == "kallisto" else 4
            for s in samples:
                n = 0
                with open(os.path.join(qdir, s, fname)) as fh:
                    next(fh)
                    for line in fh:
                        if line.strip():
                            n += int(float(line.split("\t")[col]))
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


def write_text_file(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def make_stub_bin(tmp, name):
    bin_dir = pathlib.Path(tmp) / ("bin_" + name)
    bin_dir.mkdir(parents=True, exist_ok=True)
    dispatcher = bin_dir / "_stub.py"
    dispatcher.write_text(STUB)
    py = sys.executable
    for tool in ("trim_galore", "STAR", "salmon", "Rscript"):
        wrapper = bin_dir / tool
        wrapper.write_text('#!/bin/sh\nexec "%s" "%s" "%s" "$@"\n' % (py, dispatcher, tool))
        wrapper.chmod(0o755)
    (bin_dir / "python").write_text('#!/bin/sh\nexec "%s" "$@"\n' % py)
    (bin_dir / "python").chmod(0o755)
    return bin_dir


def run_bash(command, work, bin_dir):
    env = dict(os.environ)
    env["PATH"] = str(bin_dir) + os.pathsep + env.get("PATH", "")
    env["TMPDIR"] = str(work)
    return subprocess.run(["bash", "-c", command], cwd=work, env=env,
                          capture_output=True, text=True, timeout=180)


def engine_dry_commands(args, targets):
    cmd = [OXO, "dry-run", "--json", "main.oxoflow", "--samples", "S1,S2"]
    for target in targets:
        cmd.extend(["--target", target])
    cmd.extend(args)
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, timeout=300)
    if p.returncode != 0:
        raise SystemExit("filter dry-run failed: %s" % p.stderr[-2000:])
    return {x["name"]: x["command"] for x in json.loads(p.stdout)["plan"]}


def custom_content_base(base, markers=True, marker_values=None):
    """Build the 3-sample fixture for multiqc_custom_content.py drop paths."""
    if base.exists():
        shutil.rmtree(base)
    write_text_file(base / "results/trimgalore/S1_trimmed_2.fastq.gz_trimming_report.txt",
                    "1005 sequences processed in total\n"
                    "5 sequences shorter than the length cutoff (20 bp): 5\n")
    write_text_file(base / "results/trimgalore/S2_trimmed_2.fastq.gz_trimming_report.txt",
                    "15 sequences processed in total\n"
                    "10 sequences shorter than the length cutoff (20 bp): 10\n")
    write_text_file(base / "results/trimgalore/S3_trimmed_2.fastq.gz_trimming_report.txt",
                    "1500 sequences processed in total\n"
                    "0 sequences shorter than the length cutoff (20 bp): 0\n")
    for sid, pct in (("S1", 90.0), ("S2", 10.0), ("S3", 10.0)):
        write_text_file(base / ("results/star_salmon/log/%s.Log.final.out" % sid),
                        "Uniquely mapped reads %% | %.2f%%\n" % pct)
        write_text_file(base / ("results/star_salmon/rseqc/infer_experiment/%s.infer_experiment.txt" % sid),
                        'Fraction of reads failed to determine: 0.1000\n'
                        'Fraction of reads explained by "++,--": 0.4500\n'
                        'Fraction of reads explained by "+-,-+": 0.4500\n')
        write_text_file(base / ("results/multiqc/strandedness/%s.strandedness.txt" % sid),
                        "unstranded\n")
        write_text_file(base / ("reads/%s_R1.fastq.gz" % sid), "r1\n")
        write_text_file(base / ("reads/%s_R2.fastq.gz" % sid), "r2\n")
    if markers:
        values = marker_values or {"S1": "1", "S2": "0", "S3": "1"}
        for sid, value in values.items():
            write_text_file(base / ("logs/trim_gate/%s.pass" % sid), value + "\n")


def run_custom_content(script, base, gate_dir="logs/trim_gate"):
    args = [
        sys.executable, str(script),
        "--out-dir", "results/multiqc", "--aligner", "star_salmon",
        "--samples", "S1,S2,S3", "--reads-dir", "reads",
        "--strandedness", "unstranded",
        "--strandedness-dir", "results/multiqc/strandedness",
        "--min-trimmed-reads", "1000", "--gate-dir", gate_dir,
        "--min-mapped-reads", "50",
        "--stranded-threshold", "0.8", "--unstranded-threshold", "0.1",
        "--status-header", str(ROOT / "assets/multiqc/sample_status_header.txt"),
        "--summary-asset", str(ROOT / "assets/multiqc/strand_check_summary.yaml"),
        "--composition-asset", str(ROOT / "assets/multiqc/strand_check_composition.yaml"),
        "--engine-version", "0.38.0",
    ]
    return subprocess.run(args, cwd=base, capture_output=True, text=True, timeout=120)


def custom_output_checks(base, expect_s2_dropped=True, check_fail_trimmed=True):
    out = base / "results/multiqc"
    trimmed = (out / "fail_trimmed_samples_mqc.tsv").read_text().splitlines()
    if check_fail_trimmed:
        check(trimmed == ["Sample\tReads after trimming", "S1\t1000", "S2\t5"],
              "fail_trimmed rows wrong (n<=threshold listing quirk): %r" % trimmed)
    mapped = (out / "fail_mapped_samples_mqc.tsv").read_text().splitlines()
    check(any(line.startswith("S3\t") for line in mapped),
          "fail_mapped should list S3 (10%% < 50%%): %r" % mapped)
    summary = json.loads((out / "strand_check_summary_mqc.json").read_text())
    comp = json.loads((out / "strand_check_composition_mqc.json").read_text())
    if expect_s2_dropped:
        check(not any(line.startswith("S2\t") for line in mapped),
              "dropped S2 leaked into fail_mapped: %r" % mapped)
        check(set(summary["data"]) == {"S1", "S3"},
              "dropped S2 leaked into strand summary: %r" % sorted(summary["data"]))
        check(set(comp["data"]) == {"S1", "S3"},
              "dropped S2 leaked into strand composition: %r" % sorted(comp["data"]))
    else:
        check(any(line.startswith("S2\t") for line in mapped),
              "non-dropped S2 should be in fail_mapped: %r" % mapped)
        check(set(summary["data"]) == {"S1", "S2", "S3"},
              "non-dropped S2 missing from strand summary: %r" % sorted(summary["data"]))
    check(all(summary["data"][sid]["status"] == "pass" for sid in ("S1", "S3")),
          "S1/S3 strand status should pass: %r" % summary["data"])


def mutate_python_copy(script, dst, old, new):
    text = pathlib.Path(script).read_text()
    if old not in text:
        raise SystemExit("mutation target missing in %s: %r" % (script, old[:80]))
    pathlib.Path(dst).write_text(text.replace(old, new))


def custom_content_drop_checks(tmp):
    script = ROOT / "scripts/multiqc_custom_content.py"
    base = pathlib.Path(tmp) / "custom_drop"
    # Real marker files: S2 marker 0 drops it; S1 (exactly at threshold) stays
    # listed in fail_trimmed by the upstream n <= threshold quirk; S3 fails
    # mapping but must remain the only non-dropped fail_mapped row.
    custom_content_base(base)
    p = run_custom_content(script, base)
    check(p.returncode == 0, "custom content marker fixture failed: %s" % p.stderr[-1500:])
    if p.returncode == 0:
        custom_output_checks(base, expect_s2_dropped=True)

    # Missing marker falls back to the parsed trim report count (< threshold).
    base_fb = pathlib.Path(tmp) / "custom_drop_fallback"
    custom_content_base(base_fb, markers=False)
    p = run_custom_content(script, base_fb, gate_dir="no_such_gate_dir")
    check(p.returncode == 0, "custom content fallback fixture failed: %s" % p.stderr[-1500:])
    if p.returncode == 0:
        custom_output_checks(base_fb, expect_s2_dropped=True)

    # Marker 1 wins over a low trim report: S2 is retained in alignment/strand rows.
    base_m1 = pathlib.Path(tmp) / "custom_drop_marker1"
    custom_content_base(base_m1, marker_values={"S1": "1", "S2": "1", "S3": "1"})
    p = run_custom_content(script, base_m1)
    check(p.returncode == 0, "custom content marker-1 fixture failed: %s" % p.stderr[-1500:])
    if p.returncode == 0:
        custom_output_checks(base_m1, expect_s2_dropped=False)

    # Invalid marker value fails closed.
    base_bad = pathlib.Path(tmp) / "custom_drop_invalid"
    custom_content_base(base_bad, marker_values={"S1": "1", "S2": "maybe", "S3": "1"})
    p = run_custom_content(script, base_bad)
    check(p.returncode != 0 and "invalid trim_gate marker" in p.stderr,
          "invalid trim_gate marker did not fail closed: %r" % p.stderr[-800:])

    # Internal mutations prove the drop/fail_trimmed assertions are sensitive.
    work = pathlib.Path(tmp) / "custom_mut"
    work.mkdir()
    mut_mapped = work / "mc_no_mapped_drop.py"
    mutate_python_copy(script, mut_mapped,
                       "    mapped_rows = []\n    for sid in samples:\n        if sid in dropped_samples:\n            continue\n",
                       "    mapped_rows = []\n    for sid in samples:\n        if False:\n            continue\n")
    base_mut = pathlib.Path(tmp) / "custom_drop_mut_mapped"
    custom_content_base(base_mut)
    p = run_custom_content(mut_mapped, base_mut)
    mapped_text = (base_mut / "results/multiqc/fail_mapped_samples_mqc.tsv").read_text()
    check(p.returncode == 0 and "S2\t" in mapped_text,
          "fail_mapped drop-filter mutation was not observable (test would not catch removal)")

    mut_strand = work / "mc_no_strand_drop.py"
    mutate_python_copy(script, mut_strand,
                       "    rows = []\n    for sid in samples:\n        if sid in dropped_samples:\n            continue\n",
                       "    rows = []\n    for sid in samples:\n        if False:\n            continue\n")
    base_mut2 = pathlib.Path(tmp) / "custom_drop_mut_strand"
    custom_content_base(base_mut2)
    p = run_custom_content(mut_strand, base_mut2)
    summary2 = json.loads((base_mut2 / "results/multiqc/strand_check_summary_mqc.json").read_text())
    check(p.returncode == 0 and "S2" in summary2["data"],
          "strand drop-filter mutation was not observable (test would not catch removal)")

    mut_fallback = work / "mc_no_fallback.py"
    mutate_python_copy(script, mut_fallback,
                       "        elif n is not None and n < args.min_trimmed_reads:\n            dropped_samples.add(sid)\n",
                       "        elif False:\n            dropped_samples.add(sid)\n")
    base_mut3 = pathlib.Path(tmp) / "custom_drop_mut_fallback"
    custom_content_base(base_mut3, markers=False)
    p = run_custom_content(mut_fallback, base_mut3, gate_dir="no_such_gate_dir")
    summary3 = json.loads((base_mut3 / "results/multiqc/strand_check_summary_mqc.json").read_text())
    check(p.returncode == 0 and "S2" in summary3["data"],
          "marker-fallback mutation was not observable (test would not catch removal)")

    mut_trim = work / "mc_trim_strict.py"
    mutate_python_copy(script, mut_trim,
                       "            if n <= args.min_trimmed_reads:\n                trimmed_rows.append(f\"{sid}\\t{n:g}\\n\")\n",
                       "            if n < args.min_trimmed_reads:\n                trimmed_rows.append(f\"{sid}\\t{n:g}\\n\")\n")
    base_mut4 = pathlib.Path(tmp) / "custom_drop_mut_trim"
    custom_content_base(base_mut4)
    p = run_custom_content(mut_trim, base_mut4)
    trimmed4 = (base_mut4 / "results/multiqc/fail_trimmed_samples_mqc.tsv").read_text().splitlines()
    check(p.returncode == 0 and "S1\t1000" not in trimmed4,
          "fail_trimmed n<=threshold mutation was not observable")
    print("  MultiQC custom content dropped-sample / fallback / fail_trimmed checks + mutations PASS")


RSEM_GENES_HDR = "gene_id\ttranscript_id(s)\tlength\teffective_length\texpected_count\tTPM\tFPKM\n"
RSEM_ISO_HDR = "transcript_id\tgene_id\tlength\teffective_length\texpected_count\tTPM\tFPKM\tIsoPct\n"


def write_rsem_fixture(w, s2_file=True):
    d = w / "results/star_rsem"
    write_text_file(d / "S1.genes.results",
                    RSEM_GENES_HDR + "G1\tT1\t100\t90\t1200\t100\t50\n")
    write_text_file(d / "S1.isoforms.results",
                    RSEM_ISO_HDR + "T1\tG1\t100\t90\t1200\t100\t50\t100\n")
    if s2_file:
        write_text_file(d / "S2.genes.results",
                        RSEM_GENES_HDR + "G1\tT1\t100\t90\t5\t1\t1\n")
        write_text_file(d / "S2.isoforms.results",
                        RSEM_ISO_HDR + "T1\tG1\t100\t90\t5\t1\t1\t100\n")
    write_text_file(d / "rsem.merged.tx2gene.tsv",
                    "transcript_id\tgene_id\tgene_name\nT1\tG1\tGENE1\n")
    write_text_file(w / "logs/trim_gate/S1.pass", "1\n")
    write_text_file(w / "logs/trim_gate/S2.pass", "0\n")


def write_pseudo_fixture(w, mode, s2_file=True):
    base = w / "results" / mode
    write_text_file(base / (mode + ".merged.tx2gene.tsv"),
                    "transcript_id\tgene_id\tgene_name\nT1\tG1\tGENE1\n")
    if mode == "salmon":
        write_text_file(base / "S1/quant.sf",
                        "Name\tLength\tEffectiveLength\tTPM\tNumReads\nT1\t100\t100\t1000\t1200\n")
        if s2_file:
            write_text_file(base / "S2/quant.sf",
                            "Name\tLength\tEffectiveLength\tTPM\tNumReads\nT1\t100\t100\t1000\t5\n")
    else:
        write_text_file(base / "S1/abundance.tsv",
                        "target_id\tlength\teff_length\test_counts\ttpm\nT1\t100\t100\t1200\t100\n")
        if s2_file:
            write_text_file(base / "S2/abundance.tsv",
                            "target_id\tlength\teff_length\test_counts\ttpm\nT1\t100\t100\t5\t1\n")
    write_text_file(w / "logs/trim_gate/S1.pass", "1\n")
    write_text_file(w / "logs/trim_gate/S2.pass", "0\n")


def filter_work(tmp, name):
    w = pathlib.Path(tmp) / "filter_work" / name
    w.mkdir(parents=True, exist_ok=True)
    os.symlink(ROOT / "scripts", w / "scripts")
    return w


def header_and_rows(path):
    lines = path.read_text().splitlines()
    return lines[0].split("\t"), [line.split("\t") for line in lines[1:] if line.strip()]


def marker_filter_checks(tmp):
    bin_dir = make_stub_bin(tmp, "filters")
    star_cmds = engine_dry_commands(
        ["aligner=star_rsem"],
        ["quantification::rsem_merge_counts", "quantification::tximport_rsem"])
    salmon_cmds = engine_dry_commands(
        ["pseudo_aligner=salmon"], ["quantification::tximport_pseudo"])
    kallisto_cmds = engine_dry_commands(
        ["pseudo_aligner=kallisto"], ["quantification::tximport_pseudo"])

    skip_old = '[ "$(cat "$gate")" = "1" ] || continue'
    skip_new = '[ "$(cat "$gate")" = "1" ] || true'

    # --- rsem_merge_counts ---
    cmd = star_cmds["quantification::rsem_merge_counts"]
    w = filter_work(tmp, "rsem_merge")
    write_rsem_fixture(w)
    p = run_bash(cmd, w, bin_dir)
    out = w / "results/star_rsem/rsem_merge_counts/all_samples.gene_counts.tsv"
    check(p.returncode == 0 and out.is_file(),
          "rsem_merge_counts valid run failed: %s" % p.stderr[-1200:])
    if out.is_file():
        hdr, rows = header_and_rows(out)
        check(hdr == ["gene_id", "transcript_id(s)", "S1"],
              "rsem_merge_counts dropped-marker columns wrong: %r" % hdr)
        check(any(r[-1] == "1200" for r in rows),
              "rsem_merge_counts S1 numeric count 1200 missing: %r" % rows)
    w2 = filter_work(tmp, "rsem_merge_missing_marker")
    write_rsem_fixture(w2)
    (w2 / "logs/trim_gate/S2.pass").unlink()
    p = run_bash(cmd, w2, bin_dir)
    check(p.returncode != 0 and "rsem_merge_counts missing trim gate marker for S2" in p.stderr,
          "rsem_merge_counts missing marker did not fail closed: %r" % p.stderr[-800:])
    w3 = filter_work(tmp, "rsem_merge_missing_s1")
    write_rsem_fixture(w3)
    (w3 / "results/star_rsem/S1.genes.results").unlink()
    p = run_bash(cmd, w3, bin_dir)
    check(p.returncode != 0 and "rsem_merge_counts passing sample S1 has missing/empty results file" in p.stderr,
          "rsem_merge_counts missing passing file did not fail closed: %r" % p.stderr[-800:])
    w4 = filter_work(tmp, "rsem_merge_mutation")
    write_rsem_fixture(w4)
    p = run_bash(cmd.replace(skip_old, skip_new), w4, bin_dir)
    mut_out = w4 / "results/star_rsem/rsem_merge_counts/all_samples.gene_counts.tsv"
    if mut_out.is_file():
        mut_hdr, _rows = header_and_rows(mut_out)
        check(p.returncode == 0 and "S2" in mut_hdr,
              "rsem_merge_counts marker-skip mutation not observable: %r" % mut_hdr)
    else:
        check(False, "rsem_merge_counts marker-skip mutation produced no output")

    # --- tximport_rsem ---
    cmd = star_cmds["quantification::tximport_rsem"]
    w = filter_work(tmp, "tximport_rsem")
    write_rsem_fixture(w)
    p = run_bash(cmd, w, bin_dir)
    out = w / "results/star_rsem/rsem.merged.gene_counts.tsv"
    check(p.returncode == 0 and out.is_file(),
          "tximport_rsem valid run failed: %s" % p.stderr[-1200:])
    if out.is_file():
        hdr, rows = header_and_rows(out)
        check(hdr == ["gene_id", "gene_name", "S1"],
              "tximport_rsem dropped-marker columns wrong: %r" % hdr)
        check(any(r[-1] == "1200" for r in rows),
              "tximport_rsem S1 numeric count 1200 missing: %r" % rows)
    w2 = filter_work(tmp, "tximport_rsem_missing_marker")
    write_rsem_fixture(w2)
    (w2 / "logs/trim_gate/S2.pass").unlink()
    p = run_bash(cmd, w2, bin_dir)
    check(p.returncode != 0 and "tximport_rsem missing trim gate marker for S2" in p.stderr,
          "tximport_rsem missing marker did not fail closed: %r" % p.stderr[-800:])
    w3 = filter_work(tmp, "tximport_rsem_missing_s1")
    write_rsem_fixture(w3)
    (w3 / "results/star_rsem/S1.isoforms.results").unlink()
    p = run_bash(cmd, w3, bin_dir)
    check(p.returncode != 0 and "tximport_rsem passing sample S1 has missing/empty isoforms.results" in p.stderr,
          "tximport_rsem missing passing file did not fail closed: %r" % p.stderr[-800:])
    w4 = filter_work(tmp, "tximport_rsem_mutation")
    write_rsem_fixture(w4)
    p = run_bash(cmd.replace(skip_old, skip_new), w4, bin_dir)
    mut_out = w4 / "results/star_rsem/rsem.merged.gene_counts.tsv"
    if mut_out.is_file():
        mut_hdr, _rows = header_and_rows(mut_out)
        check(p.returncode == 0 and "S2" in mut_hdr,
              "tximport_rsem marker-skip mutation not observable: %r" % mut_hdr)
    else:
        check(False, "tximport_rsem marker-skip mutation produced no output")

    # --- tximport_pseudo (salmon quant.sf and kallisto abundance.tsv branches) ---
    for mode, cmds in (("salmon", salmon_cmds), ("kallisto", kallisto_cmds)):
        cmd = cmds["quantification::tximport_pseudo"]
        w = filter_work(tmp, "tximport_pseudo_" + mode)
        write_pseudo_fixture(w, mode)
        p = run_bash(cmd, w, bin_dir)
        out = w / ("results/%s/%s.merged.gene_counts.tsv" % (mode, mode))
        check(p.returncode == 0 and out.is_file(),
              "tximport_pseudo %s valid run failed: %s" % (mode, p.stderr[-1200:]))
        if out.is_file():
            hdr, rows = header_and_rows(out)
            check(hdr == ["gene_id", "gene_name", "S1"],
                  "tximport_pseudo %s dropped-marker columns wrong: %r" % (mode, hdr))
            check(any(r[-1] == "1200" for r in rows),
                  "tximport_pseudo %s S1 numeric count 1200 missing: %r" % (mode, rows))
        w2 = filter_work(tmp, "tximport_pseudo_%s_missing_marker" % mode)
        write_pseudo_fixture(w2, mode)
        (w2 / "logs/trim_gate/S2.pass").unlink()
        p = run_bash(cmd, w2, bin_dir)
        check(p.returncode != 0 and ("tximport_pseudo missing trim gate marker for S2" in p.stderr),
              "tximport_pseudo %s missing marker did not fail closed: %r" % (mode, p.stderr[-800:]))
        w3 = filter_work(tmp, "tximport_pseudo_%s_missing_s1" % mode)
        write_pseudo_fixture(w3, mode)
        if mode == "salmon":
            (w3 / "results/salmon/S1/quant.sf").unlink()
            expected_err = "tximport_pseudo passing sample S1 has missing/empty quant.sf"
        else:
            (w3 / "results/kallisto/S1/abundance.tsv").unlink()
            expected_err = "tximport_pseudo passing sample S1 has missing/empty abundance.tsv"
        p = run_bash(cmd, w3, bin_dir)
        check(p.returncode != 0 and expected_err in p.stderr,
              "tximport_pseudo %s missing passing file did not fail closed: %r" % (mode, p.stderr[-800:]))
        w4 = filter_work(tmp, "tximport_pseudo_%s_mutation" % mode)
        write_pseudo_fixture(w4, mode)
        p = run_bash(cmd.replace(skip_old, skip_new), w4, bin_dir)
        mut_out = w4 / ("results/%s/%s.merged.gene_counts.tsv" % (mode, mode))
        if mut_out.is_file():
            mut_hdr, _rows = header_and_rows(mut_out)
            check(p.returncode == 0 and "S2" in mut_hdr,
                  "tximport_pseudo %s marker-skip mutation not observable: %r" % (mode, mut_hdr))
        else:
            check(False, "tximport_pseudo %s marker-skip mutation produced no output")

    print("  aggregation marker filters (rsem_merge_counts/tximport_rsem/tximport_pseudo both modes) executed + mutations PASS")


def main():
    if not (os.path.isfile(OXO) or shutil.which(OXO)):
        raise SystemExit("oxo-flow binary not available (pass path or set OXO)")
    # Full runs execute every section. Mutation self-tests set TRIM_GATE_ONLY
    # to the section that owns the mutated assertion (static contract, helper
    # unit boundary, or the executed engine run) so each mutation exercises
    # its targeted check without re-running unrelated engine closures.
    only = os.environ.get("TRIM_GATE_ONLY", "all")
    if only not in ("all", "static", "unit", "engine", "filters"):
        raise SystemExit("TRIM_GATE_ONLY must be all, static, unit, engine or filters")
    if only in ("all", "static"):
        static_checks()
    with tempfile.TemporaryDirectory(prefix="rnaseq-trim-gate-") as tmp:
        if only in ("all", "unit"):
            script_unit_checks(tmp)
        if only in ("all", "engine"):
            engine_run_checks(tmp)
        if only in ("all", "filters"):
            custom_content_drop_checks(tmp)
            marker_filter_checks(tmp)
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
