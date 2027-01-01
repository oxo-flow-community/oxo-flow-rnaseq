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
  4. All-samples-dropped fail-closed coverage: every marker-filtering
     aggregation rule/shell path (tximport, rsem_merge_counts, tximport_rsem,
     tximport_pseudo salmon/kallisto) rejects zero passing samples with a
     clear min_trimmed_reads/trim_gate error, never calls R with empty quants,
     clears stale declared outputs, cleans scratch, and reproduces the old
     cryptic R failure when the guard is mutated away; an engine rerun at the
     default 10000 threshold verifies the same fail-closed behavior.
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
QUANT_AGGREGATES = {"tximport", "tximport_rsem", "tximport_pseudo",
                    "rsem_merge_counts"}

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
    check(len(rules) == 181, "expected 181 rule templates, got %d" % len(rules))
    gate_rule = rules.get("trimmed_read_gate", (None, {}))[1]
    check(gate_rule.get("input") ==
          ["{config.out_dir}/trimgalore/{sample}_trimmed_2_val_2.fq.gz"],
          "trimmed_read_gate input wrong: %r" % (gate_rule.get("input"),))
    check(gate_rule.get("output") == [MARKER_INPUT],
          "trimmed_read_gate output wrong: %r" % (gate_rule.get("output"),))
    check("scripts/trim_gate.py" in gate_rule.get("shell", ""),
          "trimmed_read_gate shell does not call scripts/trim_gate.py")

    downstream = [name for name, (_f, r) in rules.items() if is_downstream(r)]
    check(len(downstream) == 122, "expected 122 downstream rules, got %d" % len(downstream))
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
    for name in QUANT_AGGREGATES:
        shell = rules[name][1].get("shell", "")
        for token in ("all samples were dropped", "min_trimmed_reads",
                      "trim_gate", "PASSING"):
            check(token in shell,
                  "%s shell missing all-dropped fail-closed token %r"
                  % (name, token))
        guard = shell.find('[ "$PASSING" -gt 0 ]')
        invoke = shell.find("Rscript scripts/tximport.r")
        if invoke < 0:
            invoke = shell.find('set -- "$SCRATCH"/genes/')
        check(guard >= 0 and invoke > guard,
              "%s all-dropped guard must precede R/merge invocation" % name)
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
    print("  static contract: 122 post-trim rules gated, 181 templates, metadata aligned")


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
    n = count_reads(r2)
    for mate in ("1", "2"):
        open("%s_trimmed_%s.fastq.gz_trimming_report.txt" % (prefix, mate), "w").write(
            "%d sequences processed in total\n"
            "0 sequences shorter than the length cutoff (20 bp): 0\n" % n)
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
        low_sample = os.environ.get("STUB_LOW_MAP_SAMPLE", "")
        low_pct = os.environ.get("STUB_LOW_MAP_PCT", "2.00")
        pref_base = os.path.basename(prefix)
        pct = low_pct if (low_sample and pref_base.startswith(low_sample + ".")) else "90.00"
        open(prefix + "Log.final.out", "w").write("Uniquely mapped reads %% | %s%%\n" % pct)
        open(prefix + "Log.out", "w").write("stub log\n")
        open(prefix + "Log.progress.out", "w").write("stub progress\n")
        open(prefix + "SJ.out.tab", "w").write("chr1\t1\t100\t+\t1\n")
        open(prefix + "Aligned.out.bam", "w").write("STUB_BAM reads=%d\n" % n)
        open(prefix + "Aligned.toTranscriptome.out.bam", "w").write("STUB_BAM reads=%d\n" % n)
elif tool == "samtools":
    if args and args[0] == "view":
        sys.stdin.buffer.read()
        sys.stdout.write("STUB_BAM\n")
        sys.exit(0)
    if len(args) < 2 or args[0] != "faidx":
        sys.stderr.write("stub samtools: unsupported args %r\n" % (args,))
        sys.exit(1)
    fa = args[1]
    if not os.path.isfile(fa):
        sys.stderr.write("stub samtools: missing fasta %s\n" % fa)
        sys.exit(1)
    entries = []
    name = None
    seqlen = 0
    with open(fa) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    entries.append((name, seqlen))
                name = line[1:].split()[0]
                seqlen = 0
            else:
                seqlen += len(line)
    if name is not None:
        entries.append((name, seqlen))
    with open(fa + ".fai", "w") as fh:
        for name, seqlen in entries:
            fh.write("%s\t%d\t0\t%d\t%d\n" % (name, seqlen, seqlen, seqlen))
elif tool in ("hisat2_extract_splice_sites.py", "hisat2_extract_exons.py"):
    if tool.endswith("splice_sites.py"):
        sys.stdout.write("chr1\t10\t20\t+\t1\n")
    else:
        sys.stdout.write("chr1\t1\t100\t+\t1\n")
elif tool == "hisat2-build":
    prefix = args[-1]
    parent = os.path.dirname(prefix)
    if parent:
        os.makedirs(parent, exist_ok=True)
    for i in range(1, 9):
        open(prefix + ".%d.ht2" % i, "w").write("stub\n")
elif tool == "hisat2":
    summary = opt("--summary-file")
    if summary:
        rate = os.environ.get("STUB_HISAT2_RATE", "80.0")
        open(summary, "w").write("Overall alignment rate: %s%%\n" % rate)
    sys.stdout.write("HISAT2_READS\n")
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
        if not samples:
            # Match the real tximport.r failure when no quant files reach R.
            sys.stderr.write("Error in tximport(...): length(files) > 0 is not TRUE\n")
            sys.exit(1)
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
    for tool in ("trim_galore", "STAR", "salmon", "Rscript", "samtools",
                 "hisat2", "hisat2-build", "hisat2_extract_splice_sites.py",
                 "hisat2_extract_exons.py"):
        wrapper = bin_dir / tool
        wrapper.write_text('#!/bin/sh\nexec "%s" "%s" "%s" "$@"\n' % (py, dispatcher, tool))
        wrapper.chmod(0o755)
    (bin_dir / "python").write_text('#!/bin/sh\nexec "%s" "$@"\n' % py)
    (bin_dir / "python").chmod(0o755)
    # gawk shim: the STAR genomeGenerate rule uses upstream's gawk expression;
    # macOS ships BSD awk only. Prefer real gawk when present.
    (bin_dir / "gawk").write_text(
        '#!/bin/sh\n'
        'if command -v /opt/homebrew/bin/gawk >/dev/null 2>&1; then exec /opt/homebrew/bin/gawk "$@"; fi\n'
        'if command -v /usr/local/bin/gawk >/dev/null 2>&1; then exec /usr/local/bin/gawk "$@"; fi\n'
        'exec awk "$@"\n')
    (bin_dir / "gawk").chmod(0o755)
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


def run_workflow(sb, bin_dir, extra=(), min_trimmed_reads=1000, extra_env=None):
    env = dict(os.environ)
    env["PATH"] = str(bin_dir) + os.pathsep + env.get("PATH", "")
    if extra_env:
        env.update(extra_env)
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


def engine_all_dropped_checks(tmp):
    """Re-run an initially green cohort at default min_trimmed_reads=10000.

    Both tiny fixture samples (S1 1200 reads, S2 5 reads) drop out of the
    per-sample chain; tx2gene must fail closed with the all-dropped guidance
    and clear its stale first-pass mapping before tximport runs, so the run
    never invokes R with zero quant files. The aggregation rules' own
    all-dropped guards and stale-output clearing are exercised directly in
    marker_filter_checks.
    """
    base = pathlib.Path(tmp) / "all_dropped"
    base.mkdir(parents=True, exist_ok=True)
    sandbox, bin_dir = make_sandbox(base)
    try:
        proc1, _ = run_workflow(sandbox, bin_dir, min_trimmed_reads=1000)
        check(proc1.returncode == 0,
              "all-dropped baseline first pass failed: %s\n%s"
              % (proc1.returncode, proc1.stderr[-2500:]))
        if proc1.returncode != 0:
            return
        tx2gene_plan = engine_dry_plan([], ["quantification::tx2gene"])
        tx2gene_outputs = tx2gene_plan["quantification::tx2gene"]["outputs_expanded"]
        check((sandbox / "results/star_salmon/salmon.merged.tx2gene.tsv").is_file(),
              "all-dropped baseline first pass missing tx2gene mapping")
        check((sandbox / "results/star_salmon/salmon.merged.gene_counts.tsv").is_file(),
              "all-dropped baseline first pass missing tximport matrix")
        proc2, _ = run_workflow(sandbox, bin_dir, min_trimmed_reads=10000)
        err = (proc2.stderr or "") + (proc2.stdout or "")
        check(proc2.returncode != 0,
              "all-dropped rerun at min_trimmed_reads=10000 should fail closed; rc=%s"
              % proc2.returncode)
        check("ERROR: tx2gene" in err,
              "engine all-dropped rerun should fail closed at tx2gene: %r"
              % err[-2000:])
        check("all samples were dropped" in err,
              "engine all-dropped rerun missing all-samples-dropped message: %r"
              % err[-2000:])
        check("min_trimmed_reads" in err and "trim_gate" in err,
              "engine all-dropped rerun error should name min_trimmed_reads and trim_gate markers: %r"
              % err[-2000:])
        check("length(files) > 0 is not TRUE" not in err
              and "Error in tximport" not in err,
              "engine all-dropped rerun fell through to cryptic R error: %r"
              % err[-2000:])
        for s in ("S1", "S2"):
            marker = sandbox / ("logs/trim_gate/%s.pass" % s)
            check(marker.is_file() and marker.read_text().strip() == "0",
                  "engine all-dropped rerun marker for %s should be 0" % s)
        present = existing_outputs(sandbox, tx2gene_outputs)
        check(not present,
              "engine all-dropped rerun left stale tx2gene outputs: %r"
              % present)
    finally:
        shutil.rmtree(base, ignore_errors=True)


def hisat2_engine_checks(tmp):
    """Engine-level HISAT2 fail_mapped coverage with skip_qc=true.

    A targeted multiqc_custom_content closure must pull the HISAT2 alignment
    chain (hisat2_index -> hisat2_align -> summary log) through the rule's
    expand_inputs, and the resulting fail_mapped table must contain the real
    HISAT2 summary row rather than silently omitting it. A skip_alignment=true
    closure must skip the alignment chain, pass --skip-alignment true through
    to the script, and publish the header-only fail_mapped table.
    """
    base = pathlib.Path(tmp) / "hisat2_engine"
    base_skip = pathlib.Path(tmp) / "hisat2_skip_alignment"
    base.mkdir(parents=True, exist_ok=True)
    base_skip.mkdir(parents=True, exist_ok=True)
    sandbox, bin_dir = make_sandbox(base)
    env = dict(os.environ)
    env["PATH"] = str(bin_dir) + os.pathsep + env.get("PATH", "")
    env["STUB_HISAT2_RATE"] = "2.00"
    env["OXO_FLOW_ENV_PASSTHROUGH"] = "STUB_HISAT2_RATE"
    try:
        dry_cmd = [
            OXO, "dry-run", "--json", "--target", "multiqc_custom_content",
            "main.oxoflow", "--samples", "S1",
            "aligner=hisat2", "skip_qc=true", "min_trimmed_reads=1000",
        ]
        dry = subprocess.run(dry_cmd, cwd=sandbox, env=env, capture_output=True,
                             text=True, timeout=300)
        check(dry.returncode == 0,
              "HISAT2 skip_qc target dry-run failed: %s\n%s"
              % (dry.returncode, dry.stderr[-2000:]))
        if dry.returncode == 0:
            plan_entries = json.loads(dry.stdout)["plan"]
            plan_names = [x["name"] for x in plan_entries]
            plan = {x["name"]: x for x in plan_entries}
            for name in ("prepare_genome::gtf_filter",
                         "alignment::hisat2_splicesites",
                         "alignment::hisat2_index",
                         "alignment::hisat2_align_samples_S1",
                         "multiqc_custom_content"):
                check(name in plan and plan[name].get("status") == "run",
                      "HISAT2 skip_qc closure missing run rule %s: %r"
                      % (name, plan.get(name, {}).get("status")))
            check("alignment::hisat2_align_samples_S1" in plan_names
                  and "multiqc_custom_content" in plan_names
                  and plan_names.index("alignment::hisat2_align_samples_S1")
                  < plan_names.index("multiqc_custom_content"),
                  "HISAT2 align does not precede multiqc_custom_content in plan: %r"
                  % plan_names)
            custom = plan.get("multiqc_custom_content", {})
            check("results/hisat2/log/S1.hisat2.summary.log"
                  in custom.get("inputs_expanded", []),
                  "multiqc_custom_content closure missing HISAT2 summary log input: %r"
                  % custom.get("inputs_expanded"))

        run_cmd = [
            OXO, "run", "main.oxoflow", "-j", "2", "--skip-env-setup",
            "--yes", "--rerun", "-t", "multiqc_custom_content",
            "--samples", "S1", "--arg", "min_trimmed_reads=1000",
            "aligner=hisat2", "skip_qc=true",
        ]
        proc = subprocess.run(run_cmd, cwd=sandbox, env=env, capture_output=True,
                              text=True, timeout=300)
        check(proc.returncode == 0,
              "HISAT2 skip_qc target engine run failed: %s\n%s"
              % (proc.returncode, proc.stderr[-3000:]))
        if proc.returncode == 0:
            summary = sandbox / "results/hisat2/log/S1.hisat2.summary.log"
            check(summary.is_file() and "Overall alignment rate: 2.00%" in summary.read_text(),
                  "HISAT2 alignment summary not produced by the targeted engine run")
            mapped = (sandbox / "results/multiqc/fail_mapped_samples_mqc.tsv").read_text()
            check("Sample\tHISAT2 overall alignment rate (%)" in mapped,
                  "HISAT2 fail_mapped header missing from engine output: %r" % mapped)
            check("S1\t2.0" in mapped.splitlines(),
                  "HISAT2 fail_mapped row missing from engine output: %r" % mapped)

        # skip_alignment=true: no alignment chain/log is expected, so the
        # script must receive --skip-alignment true (otherwise a missing
        # HISAT2 summary would fail closed) and emit a header-only table.
        sandbox_skip, bin_dir_skip = make_sandbox(base_skip)
        env_skip = dict(os.environ)
        env_skip["PATH"] = str(bin_dir_skip) + os.pathsep + env_skip.get("PATH", "")
        dry_skip_cmd = [
            OXO, "dry-run", "--json", "--target", "multiqc_custom_content",
            "main.oxoflow", "--samples", "S1",
            "aligner=hisat2", "skip_alignment=true", "skip_qc=true",
            "min_trimmed_reads=1000",
        ]
        dry_skip = subprocess.run(dry_skip_cmd, cwd=sandbox_skip, env=env_skip,
                                  capture_output=True, text=True, timeout=300)
        check(dry_skip.returncode == 0,
              "HISAT2 skip_alignment target dry-run failed: %s\n%s"
              % (dry_skip.returncode, dry_skip.stderr[-2000:]))
        if dry_skip.returncode == 0:
            skip_entries = json.loads(dry_skip.stdout)["plan"]
            skip_names = [x["name"] for x in skip_entries]
            skip_plan = {x["name"]: x for x in skip_entries}
            for name in ("fastq_qc::cat_reads_S1",
                         "fastq_qc::trimgalore_samples_S1",
                         "fastq_qc::trimmed_read_gate_samples_S1",
                         "strandedness_meta_samples_S1",
                         "multiqc_custom_content"):
                check(name in skip_plan and skip_plan[name].get("status") == "run",
                      "HISAT2 skip_alignment closure missing run rule %s: %r"
                      % (name, skip_plan.get(name, {}).get("status")))
            check(not any("hisat2_align" in name or "hisat2_index" in name
                          for name in skip_names),
                  "HISAT2 skip_alignment closure unexpectedly contains alignment rules: %r"
                  % skip_names)
            skip_cmd = skip_plan.get("multiqc_custom_content", {}).get("command", "")
            check('--skip-alignment "true"' in skip_cmd,
                  "multiqc_custom_content rendered command lacks --skip-alignment true: %r"
                  % skip_cmd)
        run_skip_cmd = [
            OXO, "run", "main.oxoflow", "-j", "2", "--skip-env-setup",
            "--yes", "--rerun", "-t", "multiqc_custom_content",
            "--samples", "S1", "--arg", "min_trimmed_reads=1000",
            "aligner=hisat2", "skip_alignment=true", "skip_qc=true",
        ]
        proc_skip = subprocess.run(run_skip_cmd, cwd=sandbox_skip, env=env_skip,
                                   capture_output=True, text=True, timeout=300)
        check(proc_skip.returncode == 0,
              "HISAT2 skip_alignment target engine run failed: %s\n%s"
              % (proc_skip.returncode, proc_skip.stderr[-3000:]))
        if proc_skip.returncode == 0:
            mapped_skip_path = sandbox_skip / "results/multiqc/fail_mapped_samples_mqc.tsv"
            check(mapped_skip_path.is_file(),
                  "HISAT2 skip_alignment fail_mapped table not produced")
            if mapped_skip_path.is_file():
                mapped_skip = mapped_skip_path.read_text()
                check("Sample\tHISAT2 overall alignment rate (%)" in mapped_skip,
                      "HISAT2 skip_alignment fail_mapped header missing: %r" % mapped_skip)
                check(not any(line.startswith("S1\t") for line in mapped_skip.splitlines()),
                      "HISAT2 skip_alignment unexpectedly produced a sample row: %r" % mapped_skip)
            check(not (sandbox_skip / "results/hisat2/log/S1.hisat2.summary.log").exists(),
                  "HISAT2 skip_alignment unexpectedly ran alignment")
    finally:
        shutil.rmtree(base, ignore_errors=True)
        shutil.rmtree(base_skip, ignore_errors=True)

def write_text_file(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def make_stub_bin(tmp, name):
    bin_dir = pathlib.Path(tmp) / ("bin_" + name)
    bin_dir.mkdir(parents=True, exist_ok=True)
    dispatcher = bin_dir / "_stub.py"
    dispatcher.write_text(STUB)
    py = sys.executable
    for tool in ("trim_galore", "STAR", "salmon", "Rscript", "samtools",
                 "hisat2", "hisat2-build", "hisat2_extract_splice_sites.py",
                 "hisat2_extract_exons.py"):
        wrapper = bin_dir / tool
        wrapper.write_text('#!/bin/sh\nexec "%s" "%s" "%s" "$@"\n' % (py, dispatcher, tool))
        wrapper.chmod(0o755)
    (bin_dir / "python").write_text('#!/bin/sh\nexec "%s" "$@"\n' % py)
    (bin_dir / "python").chmod(0o755)
    (bin_dir / "gawk").write_text(
        '#!/bin/sh\n'
        'if command -v /opt/homebrew/bin/gawk >/dev/null 2>&1; then exec /opt/homebrew/bin/gawk "$@"; fi\n'
        'if command -v /usr/local/bin/gawk >/dev/null 2>&1; then exec /usr/local/bin/gawk "$@"; fi\n'
        'exec awk "$@"\n')
    (bin_dir / "gawk").chmod(0o755)
    return bin_dir


def run_bash(command, work, bin_dir):
    env = dict(os.environ)
    env["PATH"] = str(bin_dir) + os.pathsep + env.get("PATH", "")
    env["TMPDIR"] = str(work)
    return subprocess.run(["bash", "-c", command], cwd=work, env=env,
                          capture_output=True, text=True, timeout=180)


def engine_dry_plan(args, targets):
    cmd = [OXO, "dry-run", "--json", "main.oxoflow", "--samples", "S1,S2"]
    for target in targets:
        cmd.extend(["--target", target])
    cmd.extend(args)
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, timeout=300)
    if p.returncode != 0:
        raise SystemExit("filter dry-run failed: %s" % p.stderr[-2000:])
    return {x["name"]: x for x in json.loads(p.stdout)["plan"]}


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
    write_text_file(w / "logs/mapped_gate/S1.pass", "1\n")
    write_text_file(w / "logs/mapped_gate/S2.pass", "0\n")


def write_tximport_fixture(w, s2_file=True):
    base = w / "results/star_salmon"
    write_text_file(base / "salmon.merged.tx2gene.tsv",
                    "transcript_id\tgene_id\tgene_name\nT1\tG1\tGENE1\n")
    write_text_file(base / "S1/quant.sf",
                    "Name\tLength\tEffectiveLength\tTPM\tNumReads\nT1\t100\t100\t1000\t1200\n")
    if s2_file:
        write_text_file(base / "S2/quant.sf",
                        "Name\tLength\tEffectiveLength\tTPM\tNumReads\nT1\t100\t100\t1000\t5\n")
    write_text_file(w / "logs/trim_gate/S1.pass", "1\n")
    write_text_file(w / "logs/trim_gate/S2.pass", "0\n")
    write_text_file(w / "logs/mapped_gate/S1.pass", "1\n")
    write_text_file(w / "logs/mapped_gate/S2.pass", "0\n")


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


def seed_stale_outputs(w, outputs):
    for rel in outputs:
        write_text_file(w / rel, "STALE-OUTPUT\n")


def existing_outputs(w, outputs):
    return [rel for rel in outputs if (w / rel).exists()]


def check_valid_outputs(w, outputs, label):
    missing = [rel for rel in outputs
               if not (w / rel).is_file() or (w / rel).stat().st_size == 0]
    check(not missing,
          "%s valid run missing declared outputs: %r" % (label, missing))


def check_no_scratch(w, prefix, label):
    leftovers = sorted(p.name for p in w.iterdir() if p.name.startswith(prefix))
    check(not leftovers, "%s left scratch dirs behind: %r" % (label, leftovers))


def strip_all_dropped_guard(cmd, label):
    lines = cmd.splitlines()
    hits = [i for i, line in enumerate(lines)
            if "all samples were dropped by the min_trimmed_reads gate" in line]
    if len(hits) != 1:
        raise SystemExit("%s: expected one all-dropped guard line, found %d"
                         % (label, len(hits)))
    lines[hits[0]] = ":"
    return "\n".join(lines) + "\n"


def run_all_dropped(tmp, bin_dir, label, cmd, outputs, fixture_fn,
                    scratch_prefix):
    w = filter_work(tmp, label + "_all_dropped")
    fixture_fn(w)
    write_text_file(w / "logs/trim_gate/S1.pass", "0\n")
    write_text_file(w / "logs/trim_gate/S2.pass", "0\n")
    seed_stale_outputs(w, outputs)
    p = run_bash(cmd, w, bin_dir)
    err = (p.stderr or "") + (p.stdout or "")
    check(p.returncode != 0,
          "%s all-dropped run unexpectedly succeeded" % label)
    check("all samples were dropped" in err,
          "%s all-dropped error missing all-samples-dropped message: %r"
          % (label, err[-1200:]))
    check("min_trimmed_reads" in err and "trim_gate" in err,
          "%s all-dropped error should name min_trimmed_reads and trim_gate markers: %r"
          % (label, err[-1200:]))
    check("length(files) > 0 is not TRUE" not in err
          and "Error in tximport" not in err,
          "%s all-dropped failure fell through to cryptic R error: %r"
          % (label, err[-1200:]))
    present = existing_outputs(w, outputs)
    check(not present,
          "%s all-dropped run published stale/partial declared outputs: %r"
          % (label, present))
    check_no_scratch(w, scratch_prefix, "%s all-dropped" % label)
    return p, w


def run_guard_removed_mutation(tmp, bin_dir, label, cmd, outputs,
                               fixture_fn, scratch_prefix, expect_cryptic):
    w = filter_work(tmp, label + "_guard_removed")
    fixture_fn(w)
    write_text_file(w / "logs/trim_gate/S1.pass", "0\n")
    write_text_file(w / "logs/trim_gate/S2.pass", "0\n")
    p = run_bash(strip_all_dropped_guard(cmd, label), w, bin_dir)
    err = (p.stderr or "") + (p.stdout or "")
    check(p.returncode != 0,
          "%s guard-removed mutation unexpectedly succeeded" % label)
    check("all samples were dropped" not in err,
          "%s guard-removed mutation still ran the fail-closed guard: %r"
          % (label, err[-1200:]))
    if expect_cryptic:
        check("length(files) > 0 is not TRUE" in err,
              "%s guard-removed mutation did not reproduce the cryptic R error: %r"
              % (label, err[-1200:]))
    else:
        check("cut:" in err or "No such file" in err,
              "%s guard-removed mutation did not reproduce the old merge failure: %r"
              % (label, err[-1200:]))
    present = existing_outputs(w, outputs)
    check(not present,
          "%s guard-removed mutation published stale/partial outputs: %r"
          % (label, present))
    check_no_scratch(w, scratch_prefix, "%s guard-removed" % label)
    return p, w


def marker_filter_checks(tmp):
    bin_dir = make_stub_bin(tmp, "filters")
    tximport_plan = engine_dry_plan([], ["quantification::tximport"])
    star_plan = engine_dry_plan(
        ["aligner=star_rsem"],
        ["quantification::rsem_merge_counts", "quantification::tximport_rsem"])
    salmon_plan = engine_dry_plan(
        ["pseudo_aligner=salmon"], ["quantification::tximport_pseudo"])
    kallisto_plan = engine_dry_plan(
        ["pseudo_aligner=kallisto"], ["quantification::tximport_pseudo"])
    tximport_cmds = {k: v["command"] for k, v in tximport_plan.items()}
    star_cmds = {k: v["command"] for k, v in star_plan.items()}
    salmon_cmds = {k: v["command"] for k, v in salmon_plan.items()}
    kallisto_cmds = {k: v["command"] for k, v in kallisto_plan.items()}

    skip_old = '[ "$(cat "$gate")" = "1" ] || continue'
    skip_new = '[ "$(cat "$gate")" = "1" ] || true'
    mapped_old = '[ "$(cat "$mapped")" = "1" ] || continue'
    mapped_new = '[ "$(cat "$mapped")" = "1" ] || true'

    def drop_skip_mutation(command):
        return command.replace(skip_old, skip_new).replace(mapped_old, mapped_new)

    # --- tximport ---
    cmd = tximport_cmds["quantification::tximport"]
    outputs = tximport_plan["quantification::tximport"]["outputs_expanded"]
    w = filter_work(tmp, "tximport")
    write_tximport_fixture(w)
    p = run_bash(cmd, w, bin_dir)
    out = w / "results/star_salmon/salmon.merged.gene_counts.tsv"
    check(p.returncode == 0 and out.is_file(),
          "tximport valid run failed: %s" % p.stderr[-1200:])
    if out.is_file():
        hdr, rows = header_and_rows(out)
        check(hdr == ["gene_id", "gene_name", "S1"],
              "tximport dropped-marker columns wrong: %r" % hdr)
        check(any(r[-1] == "1200" for r in rows),
              "tximport S1 numeric count 1200 missing: %r" % rows)
        check_valid_outputs(w, outputs, "tximport")
    w2 = filter_work(tmp, "tximport_missing_marker")
    write_tximport_fixture(w2)
    (w2 / "logs/trim_gate/S2.pass").unlink()
    p = run_bash(cmd, w2, bin_dir)
    check(p.returncode != 0 and "tximport missing trim gate marker for S2" in p.stderr,
          "tximport missing marker did not fail closed: %r" % p.stderr[-800:])
    w3 = filter_work(tmp, "tximport_missing_s1")
    write_tximport_fixture(w3)
    (w3 / "results/star_salmon/S1/quant.sf").unlink()
    p = run_bash(cmd, w3, bin_dir)
    check(p.returncode != 0 and "tximport passing sample S1 has missing/empty quant.sf" in p.stderr,
          "tximport missing passing file did not fail closed: %r" % p.stderr[-800:])
    w4 = filter_work(tmp, "tximport_mutation")
    write_tximport_fixture(w4)
    p = run_bash(drop_skip_mutation(cmd), w4, bin_dir)
    mut_out = w4 / "results/star_salmon/salmon.merged.gene_counts.tsv"
    if mut_out.is_file():
        mut_hdr, _rows = header_and_rows(mut_out)
        check(p.returncode == 0 and "S2" in mut_hdr,
              "tximport marker-skip mutation not observable: %r" % mut_hdr)
    else:
        check(False, "tximport marker-skip mutation produced no output")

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
        check_valid_outputs(
            w, star_plan["quantification::rsem_merge_counts"]["outputs_expanded"],
            "rsem_merge_counts")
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
    p = run_bash(drop_skip_mutation(cmd), w4, bin_dir)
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
        check_valid_outputs(
            w, star_plan["quantification::tximport_rsem"]["outputs_expanded"],
            "tximport_rsem")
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
    p = run_bash(drop_skip_mutation(cmd), w4, bin_dir)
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
            plan = salmon_plan if mode == "salmon" else kallisto_plan
            check_valid_outputs(
                w, plan["quantification::tximport_pseudo"]["outputs_expanded"],
                "tximport_pseudo_" + mode)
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
        p = run_bash(drop_skip_mutation(cmd), w4, bin_dir)
        mut_out = w4 / ("results/%s/%s.merged.gene_counts.tsv" % (mode, mode))
        if mut_out.is_file():
            mut_hdr, _rows = header_and_rows(mut_out)
            check(p.returncode == 0 and "S2" in mut_hdr,
                  "tximport_pseudo %s marker-skip mutation not observable: %r" % (mode, mut_hdr))
        else:
            check(False, "tximport_pseudo %s marker-skip mutation produced no output")

    all_dropped_cases = [
        ("tximport",
         tximport_cmds["quantification::tximport"],
         tximport_plan["quantification::tximport"]["outputs_expanded"],
         write_tximport_fixture, "tximport.", True),
        ("rsem_merge_counts",
         star_cmds["quantification::rsem_merge_counts"],
         star_plan["quantification::rsem_merge_counts"]["outputs_expanded"],
         write_rsem_fixture, "rsem_merge_counts.", False),
        ("tximport_rsem",
         star_cmds["quantification::tximport_rsem"],
         star_plan["quantification::tximport_rsem"]["outputs_expanded"],
         write_rsem_fixture, "tximport_rsem.", True),
        ("tximport_pseudo_salmon",
         salmon_cmds["quantification::tximport_pseudo"],
         salmon_plan["quantification::tximport_pseudo"]["outputs_expanded"],
         lambda w: write_pseudo_fixture(w, "salmon"),
         "tximport_pseudo.", True),
        ("tximport_pseudo_kallisto",
         kallisto_cmds["quantification::tximport_pseudo"],
         kallisto_plan["quantification::tximport_pseudo"]["outputs_expanded"],
         lambda w: write_pseudo_fixture(w, "kallisto"),
         "tximport_pseudo.", True),
    ]
    for (label, cmd, outputs, fixture_fn, scratch_prefix,
         expect_cryptic) in all_dropped_cases:
        run_all_dropped(tmp, bin_dir, label, cmd, outputs, fixture_fn,
                        scratch_prefix)
        run_guard_removed_mutation(tmp, bin_dir, label, cmd, outputs,
                                   fixture_fn, scratch_prefix, expect_cryptic)

    print("  aggregation marker filters (tximport/rsem_merge_counts/tximport_rsem/tximport_pseudo both modes): mixed drop, missing-marker/file, all-dropped fail-closed + guard-removal mutations PASS")



MAPPED_MARKER = "logs/mapped_gate/{sample}.pass"
MAPPED_GATE = ("regex_extract('logs/mapped_gate/{sample}.pass', "
               "'([01])', 1) == 1")
EXPECTED_MAPPED_GATED = {
    "bam_dedup_genome_umicollapse", "bam_dedup_genome_umitools",
    "bam_dedup_genome_umitools_primary", "bam_dedup_genome_umitools_primary_stats",
    "bam_dedup_genome_umitools_stats", "bam_dedup_transcriptome_umicollapse",
    "bam_dedup_transcriptome_umitools", "bam_dedup_transcriptome_umitools_primary",
    "bam_dedup_transcriptome_umitools_primary_stats",
    "bam_dedup_transcriptome_umitools_stats", "bam_sort_transcriptome",
    "bam_sort_transcriptome_bowtie2", "bedclip_combined", "bedclip_fw", "bedclip_rev",
    "bigwig_combined", "bigwig_fw", "bigwig_rev", "biotype_multiqc", "dupradar",
    "featurecounts", "genomecov_combined", "genomecov_fw", "genomecov_rev",
    "markdup_skip_passthrough", "picard_markduplicates", "qualimap_rnaseq",
    "rsem_calculateexpression", "rsem_calculateexpression_umi", "rseqc_bam_stat",
    "rseqc_infer_experiment", "rseqc_inner_distance", "rseqc_junction_annotation",
    "rseqc_junction_saturation", "rseqc_read_distribution", "rseqc_read_duplication",
    "salmon_quant", "salmon_quant_bowtie2", "salmon_quant_umi",
    "samtools_flagstat_dedup", "samtools_flagstat_markdup",
    "samtools_flagstat_transcriptome_dedup", "samtools_idxstats_dedup",
    "samtools_idxstats_markdup", "samtools_idxstats_transcriptome_dedup",
    "samtools_index_dedup", "samtools_index_markdup", "samtools_index_primary",
    "samtools_index_primary_transcriptome", "samtools_sort_name_transcriptome",
    "samtools_sort_qualimap", "samtools_stats_dedup", "samtools_stats_markdup",
    "samtools_stats_transcriptome_dedup", "samtools_view_primary",
    "samtools_view_primary_transcriptome", "stringtie", "umitools_prepareforrsem",
}
PSEUDO_RULES = {
    "multiqc_pseudo", "kallisto_quant_pseudo", "kallisto_quant_pseudo_bbsplit",
    "kallisto_quant_pseudo_sortmerna", "kallisto_quant_pseudo_bowtie2",
    "kallisto_quant_pseudo_ribodetector", "salmon_quant_pseudo",
    "salmon_quant_pseudo_bbsplit", "salmon_quant_pseudo_sortmerna",
    "salmon_quant_pseudo_bowtie2", "salmon_quant_pseudo_ribodetector",
    "tx2gene_pseudo", "tximport_pseudo", "summarizedexperiment_pseudo",
    "deseq2_qc_pseudo",
}
MAPPED_AGGREGATES = {"tx2gene", "tx2gene_rsem", "tximport", "rsem_merge_counts",
                     "tximport_rsem"}


def mapped_static_checks():
    rules = load_rules()
    check(len(rules) == 181, "expected 181 rule templates, got %d" % len(rules))
    main_text = (ROOT / "main.oxoflow").read_text()
    check("min_mapped_reads = 5" in main_text,
          "main.oxoflow default min_mapped_reads should be 5 (upstream percent)")
    gate_specs = {
        "mapped_read_gate_star": ("{config.out_dir}/{config.aligner}/log/{sample}.Log.final.out", "star"),
        "mapped_read_gate_hisat2": ("{config.out_dir}/{config.aligner}/log/{sample}.hisat2.summary.log", "hisat2"),
        "mapped_read_gate_bowtie2": ("{config.out_dir}/{config.aligner}/log/{sample}.bowtie2.log", "bowtie2"),
    }
    for name, (log_path, aligner) in gate_specs.items():
        fname, rule = rules[name]
        check(rule.get("input") == [log_path, MARKER_INPUT],
              "%s input wrong: %r" % (name, rule.get("input")))
        check(rule.get("output") == [MAPPED_MARKER],
              "%s output wrong: %r" % (name, rule.get("output")))
        check("scripts/mapped_gate.py" in rule.get("shell", "") and
              ("--aligner " + aligner) in rule.get("shell", "") and
              '--min-mapped-reads "{config.min_mapped_reads}"' in rule.get("shell", ""),
              "%s shell does not call mapped_gate.py with aligner/threshold" % name)
        check(rule.get("when", "").count(GATE) == 1 and "skip_alignment" in rule.get("when", ""),
              "%s when missing trim gate/skip_alignment: %r" % (name, rule.get("when")))
    gated = {name for name, (_f, r) in rules.items()
             if MAPPED_MARKER in [str(x) for x in r.get("input", [])]
             and not name.startswith("mapped_read_gate_")}
    check(gated == EXPECTED_MAPPED_GATED,
          "mapped-gated rule set mismatch: extra=%r missing=%r"
          % (sorted(gated - EXPECTED_MAPPED_GATED),
             sorted(EXPECTED_MAPPED_GATED - gated)))
    for name in sorted(gated):
        fname, rule = rules[name]
        inputs = [str(x) for x in rule.get("input", [])]
        check(inputs[-2:] == [MAPPED_MARKER, MARKER_INPUT],
              "%s (%s): mapped marker must precede trim marker: %r"
              % (name, fname, inputs[-3:]))
        when = rule.get("when", "")
        check(when.count(MAPPED_GATE) == 1,
              "%s (%s): mapped gate missing/duplicated: %r" % (name, fname, when))
        check(when.count(GATE) == 1,
              "%s (%s): trim gate missing/duplicated after mapped gating: %r"
              % (name, fname, when))
    for name in sorted(PSEUDO_RULES):
        if name not in rules:
            continue
        blob = json.dumps(rules[name])
        check("mapped_gate" not in blob,
              "%s must remain unfiltered by min_mapped_reads (pseudo path)" % name)
    for name in sorted(MAPPED_AGGREGATES):
        fname, rule = rules[name]
        expanded = json.dumps(rule.get("expand_inputs", []))
        check(MAPPED_MARKER in expanded,
              "%s (%s): mapped marker expand_input missing" % (name, fname))
    for name in ("tximport", "rsem_merge_counts", "tximport_rsem"):
        shell = rules[name][1].get("shell", "")
        for token in ("mapped_gate", "min_mapped_reads"):
            check(token in shell,
                  "%s shell missing mapped-gate filter token %r" % (name, token))
    pseudo = rules["tximport_pseudo"][1]
    check("mapped_gate" not in json.dumps(pseudo),
          "tximport_pseudo must stay trim-gate only")
    meta = json.loads((ROOT / "metadata.json").read_text())
    for name in gate_specs:
        check(name in meta.get("scope", []),
              "metadata scope missing %s" % name)
    print("  mapped static contract: 58 alignment-dependent rules gated, 3 log gates, pseudo path unfiltered")


def mapped_unit_checks(tmp):
    script = str(ROOT / "scripts" / "mapped_gate.py")
    work = pathlib.Path(tmp) / "mapped_unit"
    work.mkdir(parents=True, exist_ok=True)
    out = work / "marker" / "S1.pass"

    def run(aligner, text, threshold="5", out_path=None):
        log = work / ("log_%s.txt" % aligner)
        log.write_text(text)
        target = out_path or out
        p = subprocess.run([sys.executable, script, "--aligner", aligner,
                            "--alignment-log", str(log),
                            "--min-mapped-reads", str(threshold),
                            "--out", str(target)],
                           capture_output=True, text=True)
        return p, target

    cases = [
        ("star", "Uniquely mapped reads % | 5.00%\n", "1"),
        ("star", "Uniquely mapped reads % | 4.99%\n", "0"),
        ("bowtie2", "5.00% overall alignment rate\n", "1"),
        ("bowtie2", "4.99% overall alignment rate\n", "0"),
        ("hisat2", "Overall alignment rate: 5.00%\n", "1"),
        ("hisat2", "Overall alignment rate: 4.99%\n", "0"),
    ]
    for aligner, text, expect in cases:
        out.unlink(missing_ok=True)
        p, _ = run(aligner, text)
        got = out.read_text().strip() if out.exists() else None
        check(p.returncode == 0 and got == expect,
              "mapped_gate %s boundary wrong: rc=%s marker=%r expect=%r (%s)"
              % (aligner, p.returncode, got, expect, p.stderr[-400:]))

    # Missing percentage line: STAR/Bowtie2 default 0 (dropped), HISAT2 None=>pass with warning.
    for aligner, expect, warn in (("star", "0", "treating as 0%"),
                                  ("bowtie2", "0", "treating as 0%"),
                                  ("hisat2", "1", "will not be filtered")):
        out.unlink(missing_ok=True)
        p, _ = run(aligner, "no mapped summary here\n")
        got = out.read_text().strip() if out.exists() else None
        check(p.returncode == 0 and got == expect and warn in p.stderr,
              "mapped_gate %s missing-rate default wrong: rc=%s marker=%r stderr=%r"
              % (aligner, p.returncode, got, p.stderr[-400:]))

    # Malformed percentage, negative threshold, and missing log fail closed and clear stale marker.
    for label, aligner, text, threshold in (
            ("malformed", "star", "Uniquely mapped reads % | .%\n", "5"),
            ("negative", "star", "Uniquely mapped reads % | 90.00%\n", "-1")):
        out.write_text("1\n")
        p, _ = run(aligner, text, threshold)
        check(p.returncode != 0 and not out.exists(),
              "mapped_gate %s did not fail closed / clear stale marker: rc=%s err=%r"
              % (label, p.returncode, p.stderr[-400:]))
    out.write_text("1\n")
    missing = work / "no_such_log.txt"
    p = subprocess.run([sys.executable, script, "--aligner", "star",
                        "--alignment-log", str(missing),
                        "--min-mapped-reads", "5", "--out", str(out)],
                       capture_output=True, text=True)
    check(p.returncode != 0 and not out.exists(),
          "mapped_gate missing log did not fail closed / clear stale marker")
    leftovers = [x.name for x in out.parent.iterdir() if x.name.startswith(".mapped_gate.")]
    check(not leftovers, "mapped_gate left temp files behind: %r" % leftovers)
    print("  mapped_gate.py boundary/defaults/missing/malformed/fail-closed unit checks passed")


def mapped_engine_checks(tmp):
    base = pathlib.Path(tmp) / "mapped_engine"
    base.mkdir(parents=True, exist_ok=True)
    sandbox, bin_dir = make_sandbox(base)
    # Rule shells use the engine's env_clear allowlist, so the stub-only
    # variables must be re-admitted explicitly via OXO_FLOW_ENV_PASSTHROUGH.
    low_env = {"STUB_LOW_MAP_SAMPLE": "S2", "STUB_LOW_MAP_PCT": "2.00",
               "OXO_FLOW_ENV_PASSTHROUGH": "STUB_LOW_MAP_SAMPLE,STUB_LOW_MAP_PCT"}
    try:
        # Default min_mapped_reads=5, min_trimmed_reads=1: both trimmed samples
        # align (pre-mapped artifacts exist), S2 maps 2% and must be dropped
        # from quantification/matrix while S1 keeps its 1200-read count.
        proc, log = run_workflow(sandbox, bin_dir, min_trimmed_reads=1,
                                 extra_env=low_env)
        check(proc.returncode == 0,
              "low-mapped baseline engine run failed: %s\n%s"
              % (proc.returncode, proc.stderr[-3000:]))
        if proc.returncode != 0:
            return
        for s in ("S1", "S2"):
            check((sandbox / ("logs/trim_gate/%s.pass" % s)).read_text().strip() == "1",
                  "low-mapped baseline trim marker for %s should be 1" % s)
        check((sandbox / "logs/mapped_gate/S1.pass").read_text().strip() == "1",
              "S1 mapped marker should be 1 (90%%)")
        check((sandbox / "logs/mapped_gate/S2.pass").read_text().strip() == "0",
              "S2 mapped marker should be 0 (2%% < 5%%)")
        s2_log = sandbox / "results/star_salmon/log/S2.Log.final.out"
        check(s2_log.is_file() and "2.00%" in s2_log.read_text(),
              "S2 pre-mapped STAR alignment log missing/wrong")
        check((sandbox / "results/star_salmon/log/S1.Log.final.out").is_file(),
              "S1 STAR alignment log missing")
        check((sandbox / "results/star_salmon/S1/quant.sf").is_file(),
              "S1 Salmon quant missing")
        check(not (sandbox / "results/star_salmon/S2/quant.sf").exists(),
              "S2 (low-mapped) was quantified downstream")
        header = matrix_header(sandbox)
        check(header == ["gene_id", "gene_name", "S1"],
              "low-mapped tximport matrix columns should be S1 only, got %r" % header)
        rows = matrix_rows(sandbox)
        check(rows.get("GENE1") == ["GENE1", "GENE1", "1200"],
              "low-mapped S1 numeric count should be 1200, got %r" % (rows.get("GENE1"),))
        log_text = log.read_text() if log.exists() else ""
        hdr = log_text.splitlines()[0].split("\t") if log_text else []
        check(hdr == ["gene_id", "gene_name", "S1"],
              "low-mapped DESeq2 columns should be S1 only, got %r" % hdr)

        # Threshold 0 disables the drop filter (2% >= 0): S2 joins the matrix with 5 reads.
        shutil.rmtree(sandbox / "results")
        shutil.rmtree(sandbox / ".oxo-flow", ignore_errors=True)
        proc2, _ = run_workflow(sandbox, bin_dir,
                                extra=["--arg", "min_mapped_reads=0"],
                                min_trimmed_reads=1, extra_env=low_env)
        check(proc2.returncode == 0,
              "min_mapped_reads=0 engine run failed: %s\n%s"
              % (proc2.returncode, proc2.stderr[-2500:]))
        if proc2.returncode == 0:
            check((sandbox / "logs/mapped_gate/S2.pass").read_text().strip() == "1",
                  "min_mapped_reads=0 should pass the 2%% S2 sample")
            hdr2 = matrix_header(sandbox)
            check(hdr2 == ["gene_id", "gene_name", "S1", "S2"],
                  "min_mapped_reads=0 matrix should include S2: %r" % hdr2)
            row2 = matrix_rows(sandbox).get("GENE1")
            check(row2 is not None and row2[-1] == "5",
                  "min_mapped_reads=0 S2 numeric count should be 5, got %r" % (row2,))

        # All samples below threshold: fail closed at tx2gene, never publish matrices.
        shutil.rmtree(sandbox / "results")
        shutil.rmtree(sandbox / ".oxo-flow", ignore_errors=True)
        proc3, _ = run_workflow(sandbox, bin_dir,
                                extra=["--arg", "min_mapped_reads=101"],
                                min_trimmed_reads=1, extra_env=low_env)
        err3 = (proc3.stderr or "") + (proc3.stdout or "")
        check(proc3.returncode != 0,
              "all-samples low-mapped run should fail closed; rc=%s" % proc3.returncode)
        check("min_mapped_reads" in err3 and "mapped_gate" in err3,
              "all-samples low-mapped error should name min_mapped_reads/mapped_gate: %r"
              % err3[-2000:])
        for s in ("S1", "S2"):
            check((sandbox / ("logs/mapped_gate/%s.pass" % s)).read_text().strip() == "0",
                  "all-dropped mapped marker for %s should be 0" % s)
            check((sandbox / ("logs/trim_gate/%s.pass" % s)).read_text().strip() == "1",
                  "all-dropped trim marker for %s should remain 1" % s)
            check(not (sandbox / ("results/star_salmon/%s/quant.sf" % s)).exists(),
                  "all-dropped run quantified %s" % s)
        check(not (sandbox / "results/star_salmon/salmon.merged.gene_counts.tsv").exists(),
              "all-dropped run published a stale matrix")

        # Mutation: mapped_gate always passes leaks low-mapped S2 downstream.
        shutil.rmtree(sandbox / "results")
        shutil.rmtree(sandbox / ".oxo-flow", ignore_errors=True)
        script = sandbox / "scripts/mapped_gate.py"
        text = script.read_text()
        old = "value = 1 if percent >= args.min_mapped_reads else 0"
        check(old in text, "mutation target missing in scripts/mapped_gate.py")
        script.write_text(text.replace(old, "value = 1", 1))
        proc4, _ = run_workflow(sandbox, bin_dir, min_trimmed_reads=1,
                                extra_env=low_env)
        check(proc4.returncode == 0,
              "mapped gate mutation run failed unexpectedly: %s\n%s"
              % (proc4.returncode, proc4.stderr[-2000:]))
        if proc4.returncode == 0:
            hdr4 = matrix_header(sandbox)
            row4 = matrix_rows(sandbox).get("GENE1")
            check("S2" in hdr4 and row4 is not None and row4[-1] == "5",
                  "mapped-gate mutation did not leak S2 (5 reads): %r %r"
                  % (hdr4, row4))
    finally:
        shutil.rmtree(base, ignore_errors=True)


# Two alternative transcript-identifier attributes so the selected sample's
# quant file is observable in tx2gene.py output: top transcript "T1" matches
# transcript_id, while "TXA" matches transcript_name only.
TX2GENE_GTF = ('chr1\tsrc\ttranscript\t1\t100\t.\t+\t.\t'
               'gene_id "G1"; gene_name "GN1"; transcript_id "T1"; transcript_name "TXA";\n'
               'chr1\tsrc\ttranscript\t201\t300\t.\t+\t.\t'
               'gene_id "G2"; gene_name "GN2"; transcript_id "T2"; transcript_name "TXB";\n')


def _tx2gene_quant_path(w, rule, mode, sample):
    if rule == "quantification::tx2gene":
        return w / "results/star_salmon" / sample / "quant.sf"
    if rule == "quantification::tx2gene_rsem":
        return w / "results/star_rsem" / (sample + ".isoforms.results")
    pa = mode
    return w / "results" / pa / sample / ("abundance.tsv" if pa == "kallisto" else "quant.sf")


def _tx2gene_write_quant(w, rule, mode, sample, content=None, tx="T1"):
    path = _tx2gene_quant_path(w, rule, mode, sample)
    if content is None:
        if rule == "quantification::tx2gene_rsem":
            content = ("transcript_id\tgene_id\tlength\tTPM\tFPKM\n"
                       "%s\tG1\t100\t10\t5\n" % tx)
        elif rule == "quantification::tx2gene_pseudo" and mode == "kallisto":
            content = ("target_id\tlength\teff_length\test_counts\ttpm\n"
                       "%s\t100\t90\t10\t5\n" % tx)
        else:
            content = ("Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
                       "%s\t100\t90\t10\t5\n" % tx)
    write_text_file(path, content)


def _tx2gene_write_markers(w, rule, trim1, trim2, mapped1=1, mapped2=1):
    write_text_file(w / "logs/trim_gate/S1.pass", "%d\n" % trim1)
    write_text_file(w / "logs/trim_gate/S2.pass", "%d\n" % trim2)
    if rule != "quantification::tx2gene_pseudo":
        write_text_file(w / "logs/mapped_gate/S1.pass", "%d\n" % mapped1)
        write_text_file(w / "logs/mapped_gate/S2.pass", "%d\n" % mapped2)


def tx2gene_selection_checks(tmp):
    bin_dir = make_stub_bin(tmp, "tx2gene")
    plans = {
        ("quantification::tx2gene", ""): engine_dry_plan(
            [], ["quantification::tx2gene"]),
        ("quantification::tx2gene_rsem", "star_rsem"): engine_dry_plan(
            ["aligner=star_rsem"], ["quantification::tx2gene_rsem"]),
        ("quantification::tx2gene_pseudo", "salmon"): engine_dry_plan(
            ["pseudo_aligner=salmon"], ["quantification::tx2gene_pseudo"]),
        ("quantification::tx2gene_pseudo", "kallisto"): engine_dry_plan(
            ["pseudo_aligner=kallisto"], ["quantification::tx2gene_pseudo"]),
    }

    def output_rel(rule, mode):
        if rule == "quantification::tx2gene":
            return "results/star_salmon/salmon.merged.tx2gene.tsv"
        if rule == "quantification::tx2gene_rsem":
            return "results/star_rsem/rsem.merged.tx2gene.tsv"
        return "results/%s/%s.merged.tx2gene.tsv" % (mode, mode)

    for (rule, mode), plan in plans.items():
        entry = plan[rule]
        cmd = entry["command"]
        label = rule.split("::")[-1] + ("_" + mode if mode else "")
        out_rel = output_rel(rule, mode)
        scratch_prefix = rule.split("::")[-1] + "."

        def fixture(name, trim1, trim2, mapped1=1, mapped2=1,
                    s1_quant=True, s2_quant=True, s1_empty=False):
            w = filter_work(tmp, "%s_%s" % (label, name))
            write_text_file(w / "results/reference/gtf.processed.gtf", TX2GENE_GTF)
            _tx2gene_write_markers(w, rule, trim1, trim2, mapped1, mapped2)
            if s1_quant:
                # S1's quant file selects the transcript_name attribute (TXA),
                # so picking S1 instead of S2 is observable in the output.
                _tx2gene_write_quant(w, rule, mode, "S1",
                                     "" if s1_empty else None, tx="TXA")
            if s2_quant:
                _tx2gene_write_quant(w, rule, mode, "S2", tx="T1")
            return w

        # First lexicographically sorted sample dropped by trim gate (with a
        # stale quant dir still present): must select S2 and clear stale output.
        w = fixture("first_trim_dropped", 0, 1)
        write_text_file(w / out_rel, "STALE\n")
        p = run_bash(cmd, w, bin_dir)
        out = w / out_rel
        check(p.returncode == 0 and out.is_file() and "STALE" not in out.read_text(),
              "%s first-dropped success failed: %s" % (label, p.stderr[-1000:]))
        if out.is_file():
            body = out.read_text()
            check("T1\tG1" in body and "TXA" not in body,
                  "%s output did not map selected S2 transcript: %r" % (label, body))
        check_no_scratch(w, scratch_prefix, "%s first-dropped" % label)

        # First sorted sample passes trim but is dropped by min_mapped_reads
        # (alignment chains only); a stale S1 quant must not be selected.
        if rule != "quantification::tx2gene_pseudo":
            w = fixture("first_mapped_dropped", 1, 1, mapped1=0, mapped2=1)
            p = run_bash(cmd, w, bin_dir)
            out = w / out_rel
            check(p.returncode == 0 and out.is_file() and "T1\tG1" in out.read_text()
                  and "TXA" not in out.read_text(),
                  "%s first-mapped-dropped failed or selected stale S1: %s"
                  % (label, p.stderr[-1000:]))

        # First sorted sample passes gates but quant file is missing (or empty):
        # must skip to S2 because the quant file is not present/non-empty.
        for qlabel, s1_empty in (("missing_quant", False), ("empty_quant", True)):
            w = fixture("first_" + qlabel, 1, 1,
                        s1_quant=qlabel != "missing_quant", s1_empty=s1_empty)
            p = run_bash(cmd, w, bin_dir)
            out = w / out_rel
            check(p.returncode == 0 and out.is_file() and "T1\tG1" in out.read_text()
                  and "TXA" not in out.read_text(),
                  "%s first-%s fallback to S2 failed: %s"
                  % (label, qlabel, p.stderr[-1000:]))

        # Missing gate marker fails closed.
        w = fixture("missing_marker", 1, 1)
        write_text_file(w / out_rel, "STALE\n")
        (w / "logs/trim_gate/S1.pass").unlink()
        p = run_bash(cmd, w, bin_dir)
        check(p.returncode != 0 and "missing trim gate marker for S1" in p.stderr,
              "%s missing marker did not fail closed: %r" % (label, p.stderr[-800:]))
        check(not (w / out_rel).exists(),
              "%s missing marker left stale output" % label)

        # All samples dropped fails closed with gate-specific error and no output.
        w = fixture("all_dropped", 0, 0, mapped1=0, mapped2=0)
        write_text_file(w / out_rel, "STALE\n")
        p = run_bash(cmd, w, bin_dir)
        err = (p.stderr or "") + (p.stdout or "")
        check(p.returncode != 0 and "all samples were dropped" in err
              and "no sample passed" in err,
              "%s all-dropped did not fail closed: %r" % (label, err[-800:]))
        check("min_trimmed_reads" in err and
              (rule == "quantification::tx2gene_pseudo" or "min_mapped_reads" in err),
              "%s all-dropped message should name gates: %r" % (label, err[-800:]))
        check(not (w / out_rel).exists(),
              "%s all-dropped published stale output" % label)
        check_no_scratch(w, scratch_prefix, "%s all-dropped" % label)
    print("  tx2gene/tx2gene_rsem/tx2gene_pseudo first-sorted-passing selection, fallback, fail-closed PASS")

def main():
    if not (os.path.isfile(OXO) or shutil.which(OXO)):
        raise SystemExit("oxo-flow binary not available (pass path or set OXO)")
    # Full runs execute every section. Mutation self-tests set TRIM_GATE_ONLY
    # to the section that owns the mutated assertion (static contract, helper
    # unit boundary, or the executed engine run) so each mutation exercises
    # its targeted check without re-running unrelated engine closures.
    only = os.environ.get("TRIM_GATE_ONLY", "all")
    if only not in ("all", "static", "unit", "engine", "filters",
                    "mapped-static", "mapped-unit", "mapped-engine", "tx2gene",
                    "hisat2-engine"):
        raise SystemExit("TRIM_GATE_ONLY must be all, static, unit, engine, filters, "
                         "mapped-static, mapped-unit, mapped-engine, tx2gene or "
                         "hisat2-engine")
    if only in ("all", "static"):
        static_checks()
    if only in ("all", "mapped-static"):
        mapped_static_checks()
    with tempfile.TemporaryDirectory(prefix="rnaseq-trim-gate-") as tmp:
        if only in ("all", "unit"):
            script_unit_checks(tmp)
        if only in ("all", "mapped-unit"):
            mapped_unit_checks(tmp)
        if only in ("all", "engine"):
            engine_run_checks(tmp)
            engine_all_dropped_checks(tmp)
        if only in ("all", "mapped-engine"):
            mapped_engine_checks(tmp)
        if only in ("all", "filters"):
            custom_content_drop_checks(tmp)
            marker_filter_checks(tmp)
        if only in ("all", "tx2gene"):
            tx2gene_selection_checks(tmp)
        if only in ("all", "hisat2-engine"):
            hisat2_engine_checks(tmp)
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
