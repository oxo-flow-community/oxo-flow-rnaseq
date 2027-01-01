#!/usr/bin/env python3
"""Phase-3 executed branch coverage for oxo-flow-rnaseq.

Executes the rendered production shells of the phase-3 rule slice (65 rules
across bam_qc, alignment, fastq_qc, prepare_genome, quantification and
main::multiqc_custom_content) with deterministic tool stubs and minimal
fixtures.  Covers success, stale/rerun, stale shape changes, missing/empty/
corrupt inputs, tool failure injection, scratch cleanup, ownership/prefix
guards, absolute-path handling with spaces, numeric/format assertions on
declared outputs, plan/gate activation matrix, and static shell contracts.

PHASE3_ONLY=static,plan,bamqc,alignment,fastq,prepare,quant,main selects
sections (for targeted mutation cases); PHASE3_RULES=a,b restricts checks to
named rules; PHASE3_FAIL_FAST=1 stops on the first failure.

Python 3.6-compatible; standard library only (no PyYAML/pandas/numpy/tomllib).
"""
import atexit
import gzip
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
OXO = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("OXO", "oxo-flow")
TMP = pathlib.Path(tempfile.mkdtemp(prefix="rnaseq-phase3-"))
LOG_DIR = TMP / "stublogs"
BIN_DIR = TMP / "bin"
FAILURES = []
SHELL_RUNS = []
RULE_EXECUTED = []
FAIL_FAST = os.environ.get("PHASE3_FAIL_FAST") == "1"
_ONLY = set(s.strip() for s in os.environ.get("PHASE3_ONLY", "").split(",") if s.strip())
SECTIONS = _ONLY or {"static", "plan", "bamqc", "alignment", "fastq",
                     "prepare", "quant", "main"}
_RULE_FILTER = set(s.strip() for s in os.environ.get("PHASE3_RULES", "").split(",") if s.strip())


class TestFailure(Exception):
    pass


def check(cond, msg):
    if not cond:
        FAILURES.append(msg)
        print("FAIL:", msg, file=sys.stderr)
        if FAIL_FAST:
            raise TestFailure(msg)


def write(path, data):
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(data, bytes):
        p.write_bytes(data)
    else:
        p.write_text(data)
    return p


def gz_bytes(data):
    if not isinstance(data, bytes):
        data = data.encode()
    return gzip.compress(data)


def gz_text(path):
    return gzip.decompress(pathlib.Path(path).read_bytes()).decode()


def seed(path, text="STALE\n"):
    p = pathlib.Path(path)
    if p.is_dir() and not p.is_symlink():
        shutil.rmtree(str(p))
    elif p.exists() or p.is_symlink():
        p.unlink()
    return write(p, text)


def read_text(path):
    return pathlib.Path(path).read_text()


def reset_logs():
    if LOG_DIR.exists():
        for p in LOG_DIR.glob("*.jsonl"):
            p.unlink()
    else:
        LOG_DIR.mkdir(parents=True)


def read_calls(tool):
    p = LOG_DIR / (tool + ".jsonl")
    if not p.exists():
        return []
    return [json.loads(line) for line in p.read_text().splitlines() if line.strip()]


# ---------------------------------------------------------------------------
# Rule slice + plan helpers
# ---------------------------------------------------------------------------
SELECTED = [
    # bam_qc (11)
    "bam_qc::biotype_multiqc", "bam_qc::rseqc_bam_stat",
    "bam_qc::rseqc_infer_experiment", "bam_qc::rseqc_inner_distance",
    "bam_qc::rseqc_junction_annotation", "bam_qc::rseqc_junction_saturation",
    "bam_qc::rseqc_read_distribution", "bam_qc::rseqc_read_duplication",
    "bam_qc::dupradar", "bam_qc::samtools_sort_qualimap",
    "bam_qc::qualimap_rnaseq",
    # alignment (21)
    "alignment::samtools_sort_hisat2", "alignment::samtools_sort_bowtie2",
    "alignment::samtools_sort", "alignment::samtools_index_sorted",
    "alignment::samtools_stats_sorted", "alignment::samtools_flagstat_sorted",
    "alignment::samtools_idxstats_sorted", "alignment::picard_markduplicates",
    "alignment::samtools_index_markdup", "alignment::samtools_stats_markdup",
    "alignment::samtools_flagstat_markdup", "alignment::samtools_idxstats_markdup",
    "alignment::samtools_view_primary", "alignment::samtools_index_primary",
    "alignment::bam_dedup_genome_umitools_primary",
    "alignment::bam_dedup_genome_umitools_stats",
    "alignment::bam_dedup_genome_umitools_primary_stats",
    "alignment::samtools_index_dedup", "alignment::samtools_stats_dedup",
    "alignment::samtools_flagstat_dedup", "alignment::samtools_idxstats_dedup",
    # fastq_qc (15)
    "fastq_qc::fq_lint_raw", "fastq_qc::fastqc_raw", "fastq_qc::trimgalore",
    "fastq_qc::trimgalore_umi", "fastq_qc::fq_lint_trimmed",
    "fastq_qc::fq_lint_bbsplit", "fastq_qc::fq_lint_rrna_sortmerna",
    "fastq_qc::fq_lint_rrna_bowtie2", "fastq_qc::fq_lint_rrna_ribodetector",
    "fastq_qc::seqkit_stats", "fastq_qc::seqkit_stats_bbsplit",
    "fastq_qc::fastqc_filtered_bbsplit", "fastq_qc::fastqc_filtered_sortmerna",
    "fastq_qc::fastqc_filtered_bowtie2", "fastq_qc::fastqc_filtered_ribodetector",
    # prepare_genome (3)
    "prepare_genome::gffread_gtf", "prepare_genome::fa_additional",
    "prepare_genome::gtf_filter_pass",
    # quantification (14)
    "quantification::bam_sort_transcriptome",
    "quantification::bam_sort_transcriptome_bowtie2",
    "quantification::samtools_view_primary_transcriptome",
    "quantification::samtools_index_primary_transcriptome",
    "quantification::bam_dedup_transcriptome_umitools_primary",
    "quantification::bam_dedup_transcriptome_umitools_stats",
    "quantification::bam_dedup_transcriptome_umitools_primary_stats",
    "quantification::samtools_stats_transcriptome_dedup",
    "quantification::samtools_flagstat_transcriptome_dedup",
    "quantification::samtools_idxstats_transcriptome_dedup",
    "quantification::samtools_sort_name_transcriptome",
    "quantification::tx2gene_pseudo",
    "quantification::summarizedexperiment_pseudo",
    "quantification::deseq2_qc_pseudo",
    # main (1)
    "multiqc_custom_content",
]
SELECTED_SHORT = [x.split("::")[-1] for x in SELECTED]
assert len(SELECTED) == 65 and len(set(SELECTED)) == 65

PLAN_OVERRIDES = {
    "default": [],
    "hisat2": ["aligner=hisat2"],
    "bowtie2": ["aligner=bowtie2_salmon"],
    "bowtie2_umi": ["aligner=bowtie2_salmon", "with_umi=true",
                    "umi_dedup_tool=umitools",
                    "umitools_dedup_primary_only=true",
                    "umitools_dedup_stats=false"],
    "umi_primary": ["with_umi=true", "umi_dedup_tool=umitools",
                    "umitools_dedup_primary_only=true",
                    "umitools_dedup_stats=false"],
    "umi_stats": ["with_umi=true", "umi_dedup_tool=umitools",
                  "umitools_dedup_primary_only=false",
                  "umitools_dedup_stats=true"],
    "umi_primary_stats": ["with_umi=true", "umi_dedup_tool=umitools",
                          "umitools_dedup_primary_only=true",
                          "umitools_dedup_stats=true"],
    "bbsplit": ["skip_bbsplit=false"],
    "sortmerna": ["remove_ribo_rna=true", "ribo_removal_tool=sortmerna"],
    "bowtie2_rrna": ["remove_ribo_rna=true", "ribo_removal_tool=bowtie2"],
    "ribodetector": ["remove_ribo_rna=true", "ribo_removal_tool=ribodetector"],
    "ribodetector_bbsplit": ["remove_ribo_rna=true",
                             "ribo_removal_tool=ribodetector",
                             "skip_bbsplit=false"],
    "pseudo_salmon": ["pseudo_aligner=salmon"],
    "pseudo_kallisto": ["pseudo_aligner=kallisto"],
    "pseudo_salmon_novst": ["pseudo_aligner=salmon", "deseq2_vst=false"],
    "prep_gff": ["gff=test/fixtures/reference/genes.gtf"],
    "prep_gff_gz": ["gff=test/fixtures/raw/S1_R1.fastq.gz"],
    "prep_add": ["additional_fasta=test/fixtures/reference/transcripts.fa"],
    "prep_add_gz": ["additional_fasta=test/fixtures/raw/S1_R1.fastq.gz"],
    "prep_pass": ["skip_gtf_filter=true"],
    "forward": ["strandedness=forward"],
    "reverse": ["strandedness=reverse"],
    "combined_skip": ["skip_qc=true", "skip_fastqc=true", "skip_linting=true",
                      "skip_trimming=true", "skip_markduplicates=true",
                      "skip_alignment=true", "skip_pseudo_alignment=true",
                      "skip_deseq2_qc=true", "skip_quantification_merge=true",
                      "skip_bigwig=true"],
    "umi_skip": ["with_umi=true", "skip_umi_extract=true", "skip_qc=true"],
}
_PLANS = {}


def dry_plan(key):
    if key in _PLANS:
        return _PLANS[key]
    p = subprocess.Popen(
        [OXO, "dry-run", "--json", "--samples", "first:1", "main.oxoflow"] +
        PLAN_OVERRIDES[key],
        cwd=str(ROOT), stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out, err = p.communicate()
    if p.returncode != 0:
        raise RuntimeError("dry-run failed for %s: %s"
                           % (key, (err + out).decode(errors="replace")[-1500:]))
    data = json.loads(out.decode())
    _PLANS[key] = dict((x["name"], x) for x in data["plan"])
    return _PLANS[key]


def prewarm_plans(max_workers=4):
    import concurrent.futures
    keys = list(PLAN_OVERRIDES.keys())
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = [ex.submit(dry_plan, k) for k in keys]
        for f in futs:
            f.result()


def find_entry(key, rule):
    by = dry_plan(key)
    if rule in by:
        return by[rule]
    for name, entry in by.items():
        if re.match(re.escape(rule) + r"_samples_S\d+$", name):
            return entry
    raise RuntimeError("rule %s not present in plan %s" % (rule, key))


def command_for(rule, key="default"):
    return find_entry(key, rule)["command"]


def is_run(key, rule):
    return find_entry(key, rule).get("status") == "run"


def rule_short(r):
    return r.split("::")[-1]


# ---------------------------------------------------------------------------
# Stubs
# ---------------------------------------------------------------------------
STUB_COMMON = '''#!/usr/bin/env python3
import gzip, json, os, pathlib, re, sys
LOG_DIR = os.environ.get("STUB_LOG_DIR")
def log(tool, extra=None):
    if LOG_DIR:
        rec = {"argv": sys.argv[1:], "cwd": os.getcwd()}
        if extra:
            rec.update(extra)
        with open(os.path.join(LOG_DIR, tool + ".jsonl"), "a") as f:
            f.write(json.dumps(rec) + "\\n")
def mode(tool):
    return os.environ.get("STUB_" + tool.upper() + "_MODE", "ok")
def write(path, data):
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(data, bytes):
        p.write_bytes(data)
    else:
        p.write_text(data)
    return p
def opt(args, flag, default=None):
    if flag in args:
        i = args.index(flag)
        if i + 1 < len(args):
            return args[i + 1]
    return default
def optval(args, prefix, default=None):
    for a in args:
        if a.startswith(prefix):
            return a[len(prefix):]
    return default
def gz_ok(path):
    import gzip
    try:
        p = pathlib.Path(path)
        if not p.is_file() or p.stat().st_size == 0:
            return False
        gzip.decompress(p.read_bytes())
        return True
    except Exception:
        return False
'''

STUB_PYTHON = STUB_COMMON + '''
import gzip, shutil, subprocess
tool = "python"
args = sys.argv[1:]
base = os.path.basename(args[0]) if args else ""
log(tool, {"script": base})
if base in ("multiqc_custom_content.py", "mqc_features_stat.py", "tx2gene.py"):
    m0 = mode(tool)
    if m0 == "fail":
        sys.stderr.write("stub python failure for %s\\n" % base)
        sys.exit(3)
if base == "multiqc_custom_content.py":
    m = mode(tool)
    out = opt(args, "--out-dir")
    aligner = opt(args, "--aligner")
    samples = opt(args, "--samples")
    reads_dir = opt(args, "--reads-dir")
    strandedness = opt(args, "--strandedness")
    engine_version = opt(args, "--engine-version")
    if not out:
        sys.exit(2)
    outdir = pathlib.Path(out)
    outdir.mkdir(parents=True, exist_ok=True)
    # Script contract: sibling trimgalore/<aligner>/log are resolved from
    # os.path.dirname(out_dir); the hardened shell stages out_dir directly
    # under the real out_root, so the parent must be the real results root.
    if pathlib.Path(os.path.dirname(os.path.abspath(out))) != pathlib.Path(os.getcwd()) / "results":
        sys.stderr.write("stub python: multiqc out-dir parent is not results/: %s\\n" % out)
        sys.exit(9)
    if m == "fail":
        write(outdir / "fail_trimmed_samples_mqc.tsv", "partial\\n")
        sys.stderr.write("stub multiqc_custom_content failure\\n")
        sys.exit(4)
    names = ["fail_trimmed_samples_mqc.tsv", "fail_mapped_samples_mqc.tsv",
             "strand_check_summary_mqc.json", "strand_check_composition_mqc.json",
             "name_replacement.txt", "multiqc_sample_merge.yml",
             "nf_core_rnaseq_software_mqc_versions.yml",
             "workflow_summary_mqc.yaml", "methods_description_mqc.yaml"]
    if m == "missing_one":
        names = names[:-1]
    for name in names:
        if name.endswith(".json"):
            body = json.dumps({"aligner": aligner, "samples": samples,
                               "strandedness": strandedness})
        elif name == "fail_trimmed_samples_mqc.tsv":
            body = "Sample\\tReads after trimming\\nS1\\t1200\\n"
        elif name == "fail_mapped_samples_mqc.tsv":
            body = "Sample\\tUniquely mapped reads (%)\\nS1\\t95.5\\n"
        elif name == "name_replacement.txt":
            rows = []
            for sid in (samples or "").split():
                simple1 = os.path.basename(os.path.join(reads_dir or "", sid + "_R1.fastq.gz"))
                simple1 = simple1[:-len(".fastq.gz")]
                simple2 = os.path.basename(os.path.join(reads_dir or "", sid + "_R2.fastq.gz"))
                simple2 = simple2[:-len(".fastq.gz")]
                if simple1 != sid:
                    rows.append("%s\\t%s_1" % (simple1, sid))
                    rows.append("%s\\t%s_2" % (simple2, sid))
            body = "\\n".join(rows) + ("\\n" if rows else "")
        elif name == "nf_core_rnaseq_software_mqc_versions.yml":
            body = "oxo-flow:\\t%s\\naligner:\\t%s\\n" % (engine_version, aligner)
        elif name.endswith(".yml") or name.endswith(".yaml"):
            body = "config:\\n  aligner: %s\\n  reads_dir: %s\\n" % (aligner, reads_dir)
        else:
            body = "S1\\tS1_%s\\n" % aligner
        write(outdir / name, body)
    sys.exit(0)
if base in ("mqc_features_stat.py", "tx2gene.py"):
    py = sys.executable
    if sys.version_info < (3, 10) and os.path.exists("/usr/bin/python3.11"):
        py = "/usr/bin/python3.11"
    os.execv(py, [py, args[0]] + args[1:])
write(pathlib.Path(os.getcwd()) / "python_unexpected.txt", "unexpected python call: %r\\n" % (args,))
sys.exit(2)
'''

STUB_SAMTOOLS = STUB_COMMON + '''
tool = "samtools"
args = sys.argv[1:]
sub = args[0] if args else ""
log(tool, {"sub": sub})
m = mode(tool)
if m == "fail":
    sys.stderr.write("stub samtools failure\\n")
    sys.exit(3)
if sub == "cat":
    inp = args[-1]
    p = pathlib.Path(inp)
    if not p.is_file() or p.stat().st_size == 0:
        sys.stderr.write("stub samtools cat: missing input %s\\n" % inp)
        sys.exit(2)
    sys.stdout.write(p.read_text())
    sys.exit(0)
if sub == "sort":
    out = opt(args, "-o")
    tref = opt(args, "--reference")
    th = opt(args, "--threads")
    tmp = opt(args, "-T")
    if not out or not th or not tmp:
        sys.stderr.write("stub samtools sort: missing -o/-T/--threads\\n")
        sys.exit(2)
    if tref and not pathlib.Path(tref).is_file():
        sys.stderr.write("stub samtools sort: missing reference %s\\n" % tref)
        sys.exit(2)
    data = sys.stdin.read()
    if not data:
        sys.stderr.write("stub samtools sort: empty stdin\\n")
        sys.exit(2)
    if m == "empty":
        write(out, "")
        sys.exit(0)
    order = "queryname" if "-n" in args else "coordinate"
    write(out, "@HD\\tVN:1.6\\tSO:%s\\n%s\\n" % (order, data.strip()))
    sys.exit(0)
if sub == "index":
    out = opt(args, "-o")
    inputs = [a for a in args[1:] if not a.startswith("-") and a != opt(args, "-@")]
    inp = inputs[-1] if inputs else None
    if not inp or not pathlib.Path(inp).is_file() or pathlib.Path(inp).stat().st_size == 0:
        sys.stderr.write("stub samtools index: missing input %s\\n" % inp)
        sys.exit(2)
    if not out:
        out = inp + ".bai"
    if m == "empty":
        write(out, "")
        sys.exit(0)
    write(out, "BAI-STUB\\t%s\\n" % inp)
    sys.exit(0)
if sub == "view":
    out = opt(args, "-o")
    inp = args[-1]
    if not pathlib.Path(inp).is_file() or pathlib.Path(inp).stat().st_size == 0:
        sys.stderr.write("stub samtools view: missing input %s\\n" % inp)
        sys.exit(2)
    if "-F" not in args or "0x900" not in args or "-b" not in args:
        sys.stderr.write("stub samtools view: expected -F 0x900 -b\\n")
        sys.exit(2)
    body = "BAM-PRIMARY-STUB\\t%s\\n" % pathlib.Path(inp).read_text().strip().splitlines()[0]
    if m == "empty":
        write(out, "")
    else:
        write(out, body)
    sys.exit(0)
if sub == "stats":
    inp = args[-1]
    if not pathlib.Path(inp).is_file() or pathlib.Path(inp).stat().st_size == 0:
        sys.stderr.write("stub samtools stats: missing input %s\\n" % inp)
        sys.exit(2)
    if m == "empty":
        sys.exit(0)
    sys.stdout.write("# This file was produced by samtools stats\\n"
                     "SN\\traw total sequences:\\t1000\\n"
                     "SN\\treads mapped:\\t950\\n"
                     "SN\\terror rate:\\t0.0012\\n")
    sys.exit(0)
if sub == "flagstat":
    inp = args[-1]
    if not pathlib.Path(inp).is_file() or pathlib.Path(inp).stat().st_size == 0:
        sys.stderr.write("stub samtools flagstat: missing input %s\\n" % inp)
        sys.exit(2)
    if m == "empty":
        sys.exit(0)
    sys.stdout.write("1000 + 0 in total (QC-passed reads + QC-failed reads)\\n"
                     "950 + 0 mapped (95.00% : N/A)\\n")
    sys.exit(0)
if sub == "idxstats":
    inp = args[-1]
    if not pathlib.Path(inp).is_file() or pathlib.Path(inp).stat().st_size == 0:
        sys.stderr.write("stub samtools idxstats: missing input %s\\n" % inp)
        sys.exit(2)
    if m == "empty":
        sys.exit(0)
    sys.stdout.write("chr1\\t1000\\t950\\t50\\n*\\t0\\t0\\t0\\n")
    sys.exit(0)
sys.stderr.write("stub samtools: unsupported subcommand %s\\n" % sub)
sys.exit(2)
'''

STUB_PICARD = STUB_COMMON + '''
tool = "picard"
args = sys.argv[1:]
log(tool, {"xmx": next((a for a in args if a.startswith("-Xmx")), None)})
m = mode(tool)
if m == "fail":
    sys.stderr.write("stub picard failure\\n")
    sys.exit(3)
if "MarkDuplicates" not in args:
    sys.stderr.write("stub picard: expected MarkDuplicates\\n")
    sys.exit(2)
inp = opt(args, "--INPUT")
ref = opt(args, "--REFERENCE_SEQUENCE")
out = opt(args, "--OUTPUT")
met = opt(args, "--METRICS_FILE")
tmpd = opt(args, "--TMP_DIR")
if not all([inp, ref, out, met, tmpd]):
    sys.stderr.write("stub picard: missing required argument\\n")
    sys.exit(2)
for p in (inp, ref):
    if not pathlib.Path(p).is_file() or pathlib.Path(p).stat().st_size == 0:
        sys.stderr.write("stub picard: missing input %s\\n" % p)
        sys.exit(2)
if not pathlib.Path(tmpd).is_dir():
    sys.stderr.write("stub picard: TMP_DIR missing %s\\n" % tmpd)
    sys.exit(2)
if m == "empty":
    write(out, "")
    write(met, "")
    sys.exit(0)
write(out, "BAM-MARKDUP-STUB\\t%s\\n" % pathlib.Path(inp).read_text().strip().splitlines()[0])
write(met, "LIBRARY\\tUNPAIRED_READS_EXAMINED\\tREAD_PAIRS_EXAMINED\\tPERCENT_DUPLICATION\\n"
          "S1\\t0\\t1000\\t0.0412\\n")
sys.exit(0)
'''

STUB_UMITOOLS = STUB_COMMON + '''
tool = "umi_tools"
args = sys.argv[1:]
log(tool, {"method": optval(args, "--method="),
           "sep": optval(args, "--umi-separator="),
           "env": {k: os.environ.get(k) for k in
                   ("MPLCONFIGDIR", "TMPDIR", "PYTHONHASHSEED")}})
m = mode(tool)
if m == "fail":
    sys.stderr.write("stub umi_tools failure\\n")
    sys.exit(3)
if not args or args[0] != "dedup":
    sys.stderr.write("stub umi_tools: expected dedup\\n")
    sys.exit(2)
inp = opt(args, "-I")
out = opt(args, "-S")
logf = opt(args, "-L")
prefix = opt(args, "--output-stats")
if not inp or not out or not logf:
    sys.stderr.write("stub umi_tools: missing -I/-S/-L\\n")
    sys.exit(2)
bam = pathlib.Path(inp)
if not bam.is_file() or bam.stat().st_size == 0:
    sys.stderr.write("stub umi_tools: missing BAM %s\\n" % inp)
    sys.exit(2)
bai = pathlib.Path(str(bam) + ".bai")
if not bai.is_file() or bai.stat().st_size == 0:
    sys.stderr.write("stub umi_tools: missing BAM index %s\\n" % bai)
    sys.exit(2)
for needle in ("--paired", "--unpaired-reads=discard",
               "--chimeric-pairs=discard", "--random-seed=100"):
    if needle not in args:
        sys.stderr.write("stub umi_tools: missing %s\\n" % needle)
        sys.exit(2)
if not optval(args, "--method="):
    sys.stderr.write("stub umi_tools: missing --method\\n")
    sys.exit(2)
if m == "empty":
    write(out, "")
    write(logf, "")
    sys.exit(0)
write(out, "BAM-UMI-DEDUP-STUB\\t%s\\n" % bam.read_text().strip().splitlines()[0])
write(logf, "2026-01-01 00:00:00 INFO Reads: Input Reads: 1000, Number of Reads Written: 850\\n")
if prefix:
    write(prefix + "_edit_distance.tsv", "unique_id\\tedit_distance\\nS1\\t0\\n")
    write(prefix + "_per_umi.tsv", "unique_id\\tumi\\tcount\\nS1\\tAAAA\\t10\\n")
    write(prefix + "_per_position.tsv", "chrom\\tposition\\tcount\\nchr1\\t10\\t5\\n")
sys.exit(0)
'''

STUB_RSCRIPT = STUB_COMMON + '''
tool = "Rscript"
args = sys.argv[1:]
script = os.path.basename(args[0]) if args else ""
log(tool, {"script": script})
m = mode(tool)
if m == "fail":
    sys.stderr.write("stub Rscript failure\\n")
    sys.exit(3)
if script == "dupradar.r":
    bam = os.environ.get("BAM")
    gtf = os.environ.get("GTF")
    prefix = os.environ.get("PREFIX")
    tmpd = os.environ.get("TMP_DIR")
    log(tool, {"env": {k: os.environ.get(k) for k in
                       ("BAM", "GTF", "PREFIX", "THREADS", "STRANDED", "PAIRED", "TMP_DIR")}})
    if not bam or not pathlib.Path(bam).is_file() or not gtf or not pathlib.Path(gtf).is_file():
        sys.stderr.write("stub dupradar: missing BAM/GTF\\n")
        sys.exit(2)
    if not tmpd or not pathlib.Path(tmpd).is_dir():
        sys.stderr.write("stub dupradar: TMP_DIR missing\\n")
        sys.exit(2)
    if not prefix or os.environ.get("THREADS") != "1" or os.environ.get("PAIRED") != "true":
        sys.stderr.write("stub dupradar: bad PREFIX/THREADS/PAIRED\\n")
        sys.exit(2)
    if os.environ.get("STRANDED") not in ("0", "1", "2"):
        sys.stderr.write("stub dupradar: bad STRANDED\\n")
        sys.exit(2)
    if m == "empty":
        write("%s_dupMatrix.txt" % prefix, "")
        sys.exit(0)
    write("%s_dupMatrix.txt" % prefix, "gene\\tS1\\nG1\\t10\\nG2\\t20\\n")
    write("%s_duprateExpDens.pdf" % prefix, "%PDF-1.4 dupradar scatter\\n")
    write("%s_duprateExpBoxplot.pdf" % prefix, "%PDF-1.4 dupradar boxplot\\n")
    write("%s_expressionHist.pdf" % prefix, "%PDF-1.4 dupradar hist\\n")
    write("%s_intercept_slope.txt" % prefix, "intercept\\tslope\\n0.42\\t0.001\\n")
    write("%s_dup_intercept_mqc.txt" % prefix,
          "#id: dupradar\\n#plot_type: generalstats\\n"
          "Sample\\tdupRadar_intercept\\n%s\\t0.42\\n" % prefix)
    write("%s_duprateExpDensCurve_mqc.txt" % prefix, "x\\ty\\n0\\t0.1\\n")
    write("%s.R_sessionInfo.log" % prefix, "R version 4.4.0 (stub)\\n")
    sys.exit(0)
if script == "summarizedexperiment.r":
    mf = opt(args, "--matrix-files")
    assays = opt(args, "--assay-names")
    rowdata = opt(args, "--rowdata")
    coldata = opt(args, "--coldata")
    prefix = opt(args, "--prefix")
    if not all([mf, assays, rowdata, coldata, prefix]):
        sys.stderr.write("stub summarizedexperiment: missing argument\\n")
        sys.exit(2)
    files = mf.split()
    names = assays.split(",")
    if len(files) != len(names):
        sys.stderr.write("stub summarizedexperiment: matrix/assay count mismatch\\n")
        sys.exit(2)
    for f in files + [rowdata, coldata]:
        if not pathlib.Path(f).is_file() or pathlib.Path(f).stat().st_size == 0:
            sys.stderr.write("stub summarizedexperiment: missing input %s\\n" % f)
            sys.exit(2)
    if m == "empty":
        write(prefix + ".SummarizedExperiment.rds", "")
        sys.exit(0)
    write(prefix + ".SummarizedExperiment.rds",
          "SUMMARY\\t%s\\nASSAYS\\t%s\\nMATRIX_COUNT\\t%d\\nROWDATA\\t%s\\nCOLDATA\\t%s\\n"
          % (prefix, ",".join(names), len(files), pathlib.Path(rowdata).name,
             pathlib.Path(coldata).name))
    write(prefix + ".R_sessionInfo.log", "SummarizedExperiment_1.34.0\\n")
    sys.exit(0)
if script == "deseq2_qc.r":
    cf = opt(args, "--count_file")
    outdir = opt(args, "--outdir")
    prefix = opt(args, "--outprefix", "deseq2")
    cores = opt(args, "--cores")
    if not cf or not outdir or not cores:
        sys.stderr.write("stub deseq2_qc: missing argument\\n")
        sys.exit(2)
    if not pathlib.Path(cf).is_file() or pathlib.Path(cf).stat().st_size == 0:
        sys.stderr.write("stub deseq2_qc: missing count file %s\\n" % cf)
        sys.exit(2)
    log(tool, {"vst": "--vst" in args and opt(args, "--vst") == "TRUE"})
    lines = [l for l in pathlib.Path(cf).read_text().splitlines() if l.strip()]
    header = lines[0].split("\\t") if lines else []
    samples = header[2:] if len(header) > 2 else ["S1"]
    if not samples:
        samples = ["S1"]
    od = pathlib.Path(outdir)
    od.mkdir(parents=True, exist_ok=True)
    if m == "missing_status":
        write(od / (prefix + ".pca.vals.txt"), "PC1\\tPC2\\n0.1\\t0.2\\n")
        sys.exit(0)
    if m == "empty":
        write(od / (prefix + ".qc.status"), "")
        write(od / "R_sessionInfo.log", "")
        sys.exit(0)
    write(od / (prefix + ".dds.RData"), "DDS\\t%s\\n" % cf)
    write(od / (prefix + ".plots.pdf"), "%PDF-1.4 deseq2 plots\\n")
    write(od / (prefix + ".pca.vals.txt"),
          "sample\\tPC1\\tPC2\\n%s\\n" % "\\n".join("%s\\t%d.5\\t%d.1" % (s, i + 1, i + 1)
                                                   for i, s in enumerate(samples)))
    write(od / (prefix + ".sample.dists.txt"),
          "sample\\t%s\\n%s\\n" % ("\\t".join(samples),
                                  "\\n".join("%s\\t%d" % (s, i) for i, s in enumerate(samples))))
    write(od / "R_sessionInfo.log", "DESeq2_1.42.0\\n")
    write(od / (prefix + ".qc.status"), "success\\n")
    sf = od / "size_factors"
    sf.mkdir(exist_ok=True)
    write(sf / (prefix + ".size_factors.RData"), "SIZE_FACTORS\\t%s\\n" % cf)
    for s in samples:
        write(sf / (s + ".txt"), "0.98\\n")
    sys.exit(0)
if script.endswith(".r"):
    p = pathlib.Path(args[0])
    if not p.is_file():
        sys.stderr.write("stub Rscript: missing script %s\\n" % args[0])
        sys.exit(2)
    body = p.read_text()
    pdfs = re.findall(r"pdf\\(['\\\"]([^'\\\"]+)['\\\"]\\)", body)
    if m == "empty":
        sys.exit(0)
    for pdf in pdfs:
        write(pdf, "%PDF-1.4 rseqc plot\\n")
        log(tool, {"pdf": pdf})
    sys.exit(0)
sys.stderr.write("stub Rscript: unsupported script %s\\n" % script)
sys.exit(2)
'''

STUB_FASTQC = STUB_COMMON + '''
tool = "fastqc"
args = sys.argv[1:]
log(tool, {"env": {"TMPDIR": os.environ.get("TMPDIR")}})
m = mode(tool)
if m == "fail":
    sys.stderr.write("stub fastqc failure\\n")
    sys.exit(3)
if "--quiet" not in args or "--threads" not in args or "--memory" not in args:
    sys.stderr.write("stub fastqc: flags missing\\n")
    sys.exit(2)
inputs = [a for a in args if not a.startswith("-") and a not in
          ("2", "6000")]
if len(inputs) != 2:
    sys.stderr.write("stub fastqc: expected 2 inputs, got %r\\n" % inputs)
    sys.exit(2)
for f in inputs:
    if not gz_ok(f):
        sys.stderr.write("stub fastqc: missing/corrupt fastq.gz %s\\n" % f)
        sys.exit(2)
def fq_base(name):
    b = os.path.basename(name)
    for ext in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if b.endswith(ext):
            return b[:-len(ext)]
    return b
if m == "empty":
    for f in inputs:
        write(fq_base(f) + "_fastqc.html", "")
        write(fq_base(f) + "_fastqc.zip", "")
    sys.exit(0)
for i, f in enumerate(inputs):
    base = fq_base(f)
    write(base + "_fastqc.html",
          "<html><title>%s</title><div>Total Sequences 4</div></html>\\n" % base)
    write(base + "_fastqc.zip", "PK-STUB-%s\\n" % base)
sys.exit(0)
'''

STUB_TRIMGALORE = STUB_COMMON + '''
tool = "trim_galore"
args = sys.argv[1:]
log(tool, {"env": {"TMPDIR": os.environ.get("TMPDIR")}})
m = mode(tool)
if m == "fail":
    sys.stderr.write("stub trim_galore failure\\n")
    sys.exit(3)
for need in ("--paired", "--gzip", "--cores", "--fastqc_args"):
    if need not in args:
        sys.stderr.write("stub trim_galore: missing %s\\n" % need)
        sys.exit(2)
inputs = [a for a in args if a.endswith(".fastq.gz")]
if len(inputs) != 2:
    sys.stderr.write("stub trim_galore: expected 2 .fastq.gz inputs\\n")
    sys.exit(2)
for f in inputs:
    if not gz_ok(f):
        sys.stderr.write("stub trim_galore: missing/corrupt fastq.gz %s\\n" % f)
        sys.exit(2)
if m == "empty":
    for f in inputs:
        base = os.path.basename(f)[:-len(".fastq.gz")]
        write(base + "_val_%s.fq.gz" % ("1" if "_1" in base else "2"), b"")
    sys.exit(0)
for f in inputs:
    b = os.path.basename(f)
    base = b[:-len(".fastq.gz")]
    mate = "1" if base.endswith("_1") else "2"
    out = base + "_val_%s.fq.gz" % mate
    data = gzip.decompress(pathlib.Path(f).read_bytes())
    write(out, gzip.compress(data))
    write(b + "_trimming_report.txt",
          "Trim Galore report\\nReads written (passing filters): 4 (100.0%%)\\n")
    write(base + "_val_%s_fastqc.html" % mate, "<html>Total Sequences 4</html>\\n")
    write(base + "_val_%s_fastqc.zip" % mate, "PK-TRIM-%s\\n" % base)
sys.exit(0)
'''

STUB_FQ = STUB_COMMON + '''
tool = "fq"
args = sys.argv[1:]
log(tool, {"sub": args[0] if args else ""})
m = mode(tool)
if m == "fail":
    sys.stderr.write("stub fq lint failure\\n")
    sys.exit(1)
if not args or args[0] != "lint":
    sys.stderr.write("stub fq: expected lint\\n")
    sys.exit(2)
inputs = [a for a in args[1:] if not a.startswith("-")]
if len(inputs) < 2:
    sys.stderr.write("stub fq: missing inputs\\n")
    sys.exit(2)
for f in inputs[-2:]:
    if not gz_ok(f):
        sys.stderr.write("stub fq: missing/corrupt fastq.gz %s\\n" % f)
        sys.exit(2)
# fq lint prints nothing on success; empty output is the legitimate result.
if m == "lint_error":
    sys.stdout.write("error: read length mismatch\\n")
    sys.exit(1)
sys.exit(0)
'''

STUB_SEQKIT = STUB_COMMON + '''
tool = "seqkit"
args = sys.argv[1:]
log(tool, {"sub": args[0] if args else ""})
m = mode(tool)
if m == "fail":
    sys.stderr.write("stub seqkit failure\\n")
    sys.exit(3)
if not args or args[0] != "stats":
    sys.stderr.write("stub seqkit: expected stats\\n")
    sys.exit(2)
for need in ("--tabular", "--all", "--threads"):
    if need not in args:
        sys.stderr.write("stub seqkit: missing %s\\n" % need)
        sys.exit(2)
inputs = [a for a in args if a.endswith(".fastq.gz") or a.endswith(".fq.gz")]
if len(inputs) != 2:
    sys.stderr.write("stub seqkit: expected 2 inputs\\n")
    sys.exit(2)
for f in inputs:
    if not gz_ok(f):
        sys.stderr.write("stub seqkit: missing/corrupt fastq.gz %s\\n" % f)
        sys.exit(2)
if m == "empty":
    sys.exit(0)
sys.stdout.write("file\\tformat\\ttype\\tnum_seqs\\tsum_len\\tmin_len\\tavg_len\\tmax_len\\n"
                 "S1_1\\tFASTQ\\tDNA\\t4\\t32\\t8\\t8\\t8\\n"
                 "S1_2\\tFASTQ\\tDNA\\t4\\t32\\t8\\t8\\t8\\n")
sys.exit(0)
'''

STUB_GFFREAD = STUB_COMMON + '''
tool = "gffread"
args = sys.argv[1:]
log(tool, {})
m = mode(tool)
if m == "fail":
    sys.stderr.write("stub gffread failure\\n")
    sys.exit(3)
for need in ("--keep-exon-attrs", "-F", "-T", "-o"):
    if need not in args:
        sys.stderr.write("stub gffread: missing %s\\n" % need)
        sys.exit(2)
out = opt(args, "-o")
inp = args[-1]
if not out or not pathlib.Path(inp).is_file() or pathlib.Path(inp).stat().st_size == 0:
    sys.stderr.write("stub gffread: missing input/output\\n")
    sys.exit(2)
if m == "empty":
    write(out, "")
    sys.exit(0)
write(out, 'chr1\\tsynthetic\\tgene\\t1\\t100\\t.\\t+\\t.\\tgene_id "G1";\\n'
           'chr1\\tsynthetic\\ttranscript\\t1\\t100\\t.\\t+\\t.\\tgene_id "G1"; transcript_id "T1";\\n'
           'chr1\\tsynthetic\\texon\\t1\\t100\\t.\\t+\\t.\\tgene_id "G1"; transcript_id "T1";\\n')
sys.exit(0)
'''

STUB_QUALIMAP = STUB_COMMON + '''
tool = "qualimap"
args = sys.argv[1:]
log(tool, {"env": {"_JAVA_OPTIONS": os.environ.get("_JAVA_OPTIONS"),
                   "DISPLAY": os.environ.get("DISPLAY")}})
m = mode(tool)
if m == "fail":
    sys.stderr.write("stub qualimap failure\\n")
    sys.exit(3)
if "rnaseq" not in args or "--sorted" not in args or "-pe" not in args:
    sys.stderr.write("stub qualimap: expected rnaseq --sorted -pe\\n")
    sys.exit(2)
bam = opt(args, "-bam")
gtf = opt(args, "-gtf")
out = opt(args, "-outdir")
java = optval(args, "--java-mem-size=")
if not all([bam, gtf, out, java]):
    sys.stderr.write("stub qualimap: missing argument\\n")
    sys.exit(2)
for p in (bam, gtf):
    if not pathlib.Path(p).is_file() or pathlib.Path(p).stat().st_size == 0:
        sys.stderr.write("stub qualimap: missing input %s\\n" % p)
        sys.exit(2)
od = pathlib.Path(out)
od.mkdir(parents=True, exist_ok=True)
if m == "empty":
    write(od / "rnaseq_qc_results.txt", "")
    sys.exit(0)
write(od / "rnaseq_qc_results.txt",
      "RNA-seq QC Report\\nTotal reads\\t1000\\nMapped reads\\t95.0%\\n"
      "Exonic regions\\t88.0%\\n")
write(od / "genome_bam_qc_reads_histogram.pdf", "%PDF-1.4 qualimap\\n")
sys.exit(0)
'''

STUB_OXOFLOW = '''#!/usr/bin/env python3
import sys
if "--version" in sys.argv:
    print("oxo-flow 0.38.0-stub")
    sys.exit(0)
sys.exit(0)
'''


def _rseqc_stub(name, body):
    block = '''
tool = __NAME__
args = sys.argv[1:]
log(tool, {})
m = mode("rseqc")
if m == "fail":
    sys.stderr.write("stub __NAME__ failure\\n")
    sys.exit(3)
'''.replace("__NAME__", repr(name))
    return STUB_COMMON + block + body


STUB_BAM_STAT = _rseqc_stub("bam_stat.py", '''
inp = opt(args, "-i")
if not inp or not pathlib.Path(inp).is_file():
    sys.stderr.write("stub bam_stat: missing -i\\n")
    sys.exit(2)
if m == "empty":
    sys.exit(0)
sys.stdout.write("Total records:\\t1000\\nQC failed:\\t0\\nReads mapped:\\t950\\n")
sys.exit(0)
''')

STUB_INFER = _rseqc_stub("infer_experiment.py", '''
inp = opt(args, "-i")
ref = opt(args, "-r")
if not inp or not pathlib.Path(inp).is_file() or not ref or not pathlib.Path(ref).is_file():
    sys.stderr.write("stub infer_experiment: missing -i/-r\\n")
    sys.exit(2)
if m == "empty":
    sys.exit(0)
sys.stdout.write('\\n\\nThis is PairEnd Data\\n'
                 'Fraction of reads failed to determine: 0.0100\\n'
                 'Fraction of reads explained by "1++,1--,2+-,2-+": 0.8000\\n'
                 'Fraction of reads explained by "1+-,1-+,2++,2--": 0.1900\\n')
sys.exit(0)
''')

STUB_INNER = _rseqc_stub("inner_distance.py", '''
inp = opt(args, "-i")
ref = opt(args, "-r")
prefix = opt(args, "-o")
if not inp or not pathlib.Path(inp).is_file() or not ref or not pathlib.Path(ref).is_file() or not prefix:
    sys.stderr.write("stub inner_distance: missing -i/-r/-o\\n")
    sys.exit(2)
if m == "no_pairs":
    sys.stderr.write("Cannot find paired reads\\n")
    sys.exit(0)
if m == "empty":
    write(prefix + ".inner_distance.txt", "")
    write(prefix + ".inner_distance_freq.txt", "")
    write(prefix + ".inner_distance_plot.r", "")
    write(prefix + ".inner_distance_plot.pdf", "")
    sys.exit(0)
write(prefix + ".inner_distance.txt", "read1\\t42\\tsameTranscript=Yes,sameExon=Yes,dist=mRNA\\n")
write(prefix + ".inner_distance_freq.txt", "0\\t10\\t1\\n10\\t20\\t2\\n")
write(prefix + ".inner_distance_plot.r",
      "out_file = '%s'\\npdf('%s.inner_distance_plot.pdf')\\n" % (prefix, prefix))
write(prefix + ".inner_distance_plot.pdf", "%PDF-1.4 inner distance\\n")
sys.stdout.write("Name\\tMean\\tMedian\\tsd\\nS1\\t42\\t40\\t5\\n")
sys.exit(0)
''')

STUB_JUNCTION = _rseqc_stub("junction_annotation.py", '''
inp = opt(args, "-i")
ref = opt(args, "-r")
prefix = opt(args, "-o")
if not inp or not pathlib.Path(inp).is_file() or not ref or not pathlib.Path(ref).is_file() or not prefix:
    sys.stderr.write("stub junction_annotation: missing -i/-r/-o\\n")
    sys.exit(2)
if m == "no_outputs":
    sys.exit(0)
if m == "empty":
    write(prefix + ".junction.xls", "")
    sys.exit(0)
if m == "filter_only":
    sys.stderr.write("E::idx_find_and_load\\tstub htslib diagnostic\\n")
else:
    sys.stderr.write("E::idx_find_and_load\\tstub htslib diagnostic\\n"
                     "normal junction diagnostic\\n")
write(prefix + ".junction.xls",
      "chrom\\tintron_st(0-based)\\tintron_end(1-based)\\tread_count\\tannotation\\n"
      "chr1\\t100\\t200\\t5\\tannotated\\n")
if m == "empty_bed":
    write(prefix + ".junction.bed", "")
else:
    write(prefix + ".junction.bed",
          "chr1\\t99\\t201\\tannotated\\t5\\t.\\t99\\t201\\t205,0,0\\t2\\t1,1\\t0,101\\n")
write(prefix + ".junction.Interact.bed",
      'track type=interact name="Splice junctions" description="stub"\\n'
      "chr1\\t99\\t201\\tannotated\\t5\\n")
write(prefix + ".junction_plot.r",
      "pdf('%s.splice_events.pdf')\\ndev.off()\\n"
      "pdf('%s.splice_junction.pdf')\\ndev.off()\\n" % (prefix, prefix))
sys.exit(0)
''')

STUB_JUNC_SAT = _rseqc_stub("junction_saturation.py", '''
inp = opt(args, "-i")
ref = opt(args, "-r")
prefix = opt(args, "-o")
if not inp or not pathlib.Path(inp).is_file() or not ref or not pathlib.Path(ref).is_file() or not prefix:
    sys.stderr.write("stub junction_saturation: missing -i/-r/-o\\n")
    sys.exit(2)
if m == "no_outputs":
    sys.exit(0)
if m == "empty":
    write(prefix + ".junctionSaturation_plot.r", "")
    sys.exit(0)
write(prefix + ".junctionSaturation_plot.r",
      "junction_saturation=c(10,20,30)\\npdf('%s.junctionSaturation_plot.pdf')\\ndev.off()\\n" % prefix)
sys.exit(0)
''')

STUB_READ_DIST = _rseqc_stub("read_distribution.py", '''
inp = opt(args, "-i")
ref = opt(args, "-r")
if not inp or not pathlib.Path(inp).is_file() or not ref or not pathlib.Path(ref).is_file():
    sys.stderr.write("stub read_distribution: missing -i/-r\\n")
    sys.exit(2)
if m == "empty":
    sys.exit(0)
sys.stdout.write("Total Reads\\t1000\\n"
                 "Total Tags\\t950\\n"
                 "Total Assigned Tags\\t900\\n")
sys.exit(0)
''')

STUB_READ_DUP = _rseqc_stub("read_duplication.py", '''
inp = opt(args, "-i")
prefix = opt(args, "-o")
if not inp or not pathlib.Path(inp).is_file() or not prefix:
    sys.stderr.write("stub read_duplication: missing -i/-o\\n")
    sys.exit(2)
if m == "no_outputs":
    sys.exit(0)
if m == "empty":
    write(prefix + ".seq.DupRate.xls", "")
    sys.exit(0)
write(prefix + ".seq.DupRate.xls", "Occurrence\\tUniqReadNumber\\tPercent\\n1\\t900\\t90\\n")
write(prefix + ".pos.DupRate.xls", "Position\\tAllReadNumber\\tPercent\\n1\\t500\\t50\\n")
write(prefix + ".DupRate_plot.r", "pdf('%s.DupRate_plot.pdf')\\ndev.off()\\n" % prefix)
write(prefix + ".DupRate_plot.pdf", "%PDF-1.4 read duplication\\n")
sys.exit(0)
''')

STUBS = {
    "python": STUB_PYTHON,
    "samtools": STUB_SAMTOOLS,
    "picard": STUB_PICARD,
    "umi_tools": STUB_UMITOOLS,
    "Rscript": STUB_RSCRIPT,
    "fastqc": STUB_FASTQC,
    "trim_galore": STUB_TRIMGALORE,
    "fq": STUB_FQ,
    "seqkit": STUB_SEQKIT,
    "gffread": STUB_GFFREAD,
    "qualimap": STUB_QUALIMAP,
    "oxo-flow": STUB_OXOFLOW,
    "bam_stat.py": STUB_BAM_STAT,
    "infer_experiment.py": STUB_INFER,
    "inner_distance.py": STUB_INNER,
    "junction_annotation.py": STUB_JUNCTION,
    "junction_saturation.py": STUB_JUNC_SAT,
    "read_distribution.py": STUB_READ_DIST,
    "read_duplication.py": STUB_READ_DUP,
}


def setup_stubs():
    BIN_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    for name, body in STUBS.items():
        p = BIN_DIR / name
        p.write_text(body)
        p.chmod(0o755)


def new_work(name, with_assets=True, space=False):
    safe = name.replace("::", "_").replace("/", "_")
    base = TMP / ("work space" if space else "work")
    w = (base / safe).resolve()
    w.mkdir(parents=True, exist_ok=True)
    if not (w / "scripts").exists():
        os.symlink(str(ROOT / "scripts"), str(w / "scripts"))
    if with_assets and not (w / "assets").exists():
        os.symlink(str(ROOT / "assets"), str(w / "assets"))
    return w


def work_tmpdir(name, space=False):
    safe = name.replace("::", "_").replace("/", "_")
    d = (TMP / ("tmp space" if space else "tmp") / safe).resolve()
    d.mkdir(parents=True, exist_ok=True)
    return d


def run_shell(w, command, env_extra=None, tmpdir=None, timeout=120):
    SHELL_RUNS.append(1)
    script = w / ".run.sh"
    script.write_text(command)
    env = dict(os.environ)
    env["PATH"] = "%s:%s" % (str(BIN_DIR), env.get("PATH", ""))
    env["STUB_LOG_DIR"] = str(LOG_DIR)
    if tmpdir is not None:
        tmpdir = pathlib.Path(tmpdir)
        tmpdir.mkdir(parents=True, exist_ok=True)
        env["TMPDIR"] = str(tmpdir)
    if env_extra:
        env.update(env_extra)
    p = subprocess.Popen(["bash", str(script)], cwd=str(w), env=env,
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out, err = p.communicate(timeout=timeout)
    return p.returncode, out.decode(errors="replace"), err.decode(errors="replace")


def check_tmpdir_empty(d, label):
    entries = sorted(p.name for p in pathlib.Path(d).iterdir())
    check(entries == [], "%s: scratch directory not cleaned (%r)" % (label, entries))


def run_ok(w, cmd, label, tmpdir, env=None):
    reset_logs()
    rc, out, err = run_shell(w, cmd, env, tmpdir)
    check(rc == 0, "%s: shell failed rc=%s: %s" % (label, rc, (err or out)[-1200:]))
    check_tmpdir_empty(tmpdir, label)
    return out, err


def run_fail(w, cmd, label, tmpdir, token=None, env=None):
    reset_logs()
    rc, out, err = run_shell(w, cmd, env, tmpdir)
    text = out + err
    check(rc != 0, "%s: shell unexpectedly succeeded" % label)
    if token is not None:
        check(token in text, "%s: token %r missing: %r" % (label, token, text[-1200:]))
    check_tmpdir_empty(tmpdir, label)
    return out, err


# ---------------------------------------------------------------------------
# Minimal deterministic fixtures
# ---------------------------------------------------------------------------
GTF_TEXT = (
    'chr1\tsynthetic\tgene\t1\t200\t.\t+\t.\tgene_id "G1"; gene_name "GENE1"; gene_biotype "protein_coding";\n'
    'chr1\tsynthetic\ttranscript\t1\t200\t.\t+\t.\tgene_id "G1"; gene_name "GENE1"; transcript_id "T1"; gene_biotype "protein_coding";\n'
    'chr1\tsynthetic\texon\t1\t200\t.\t+\t.\tgene_id "G1"; gene_name "GENE1"; transcript_id "T1"; gene_biotype "protein_coding";\n'
    'chr1\tsynthetic\ttranscript\t1\t200\t.\t+\t.\tgene_id "G2"; gene_name "GENE2"; transcript_id "T2"; gene_biotype "rRNA";\n'
    'chr1\tsynthetic\texon\t1\t200\t.\t+\t.\tgene_id "G2"; gene_name "GENE2"; transcript_id "T2"; gene_biotype "rRNA";\n'
)
GFF_TEXT = "##gff-version 3\nchr1\tsynthetic\tgene\t1\t200\t.\t+\t.\tID=G1\n"
BED_TEXT = "chr1\t0\t1000\tGENE1\t0\t+\t0\t1000\t0\t2\t100,100,\t0,900,\n"
FASTA_TEXT = ">chr1\nACGTACGTACGTACGTACGT\n"
ADDITIONAL_FA = ">transgene\nTTTTGGGGTTTTGGGG\n"
FASTQ1 = "@S1/1\nACGTACGT\n+\nIIIIIIII\n@S1/2\nTTTTAAAA\n+\nIIIIIIII\n"
FASTQ2 = "@S1/1\nTGCATGCA\n+\nIIIIIIII\n@S1/2\nAAAATTTT\n+\nIIIIIIII\n"
FEATURECOUNTS = (
    "# Program:featureCounts v2.0.6\n"
    "Geneid\tChr\tStart\tEnd\tStrand\tLength\tS1\n"
    "protein_coding\tchr1\t1\t200\t+\t200\t3\n"
    "rRNA\tchr1\t1\t200\t+\t200\t1\n"
)
QUANT_SF = (
    "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
    "T1\t200\t180\t50.0\t100.0\n"
    "T2\t200\t180\t50.0\t100.0\n"
)
ABUNDANCE_TSV = (
    "target_id\tlength\teff_length\test_counts\ttpm\n"
    "T1\t200\t180\t100\t50.0\n"
    "T2\t200\t180\t100\t50.0\n"
)
TRIMMING_REPORT = (
    "Trim Galore report\n"
    "Reads written (passing filters): 1000 (100.0%)\n"
)
STAR_LOG = "Uniquely mapped reads % | 95.00%\n"
BOWTIE2_LOG = "95.00% overall alignment rate\n"
INFER_TEXT = (
    '\n\nThis is PairEnd Data\n'
    'Fraction of reads failed to determine: 0.0100\n'
    'Fraction of reads explained by "1++,1--,2+-,2-+": 0.8000\n'
    'Fraction of reads explained by "1+-,1-+,2++,2--": 0.1900\n'
)
MATRIX_TEXT = "gene_id\tgene_name\tS1\nG1\tGENE1\t10\nG2\tGENE2\t20\n"


def populate_input(w, path):
    """Create a deterministic minimal fixture for a declared input path."""
    p = pathlib.Path(path)
    if p.is_absolute():
        return
    full = w / p
    if (full.exists() or full.is_symlink()) and full.is_file():
        return
    rel = str(p)
    if rel.startswith("logs/trim_gate/") and rel.endswith(".pass"):
        write(full, "1\n")
        return
    if rel.startswith("logs/mapped_gate/") and rel.endswith(".pass"):
        write(full, "1\n")
        return
    if rel.endswith(".fastq.gz") or rel.endswith(".fq.gz"):
        write(full, gz_bytes(FASTQ1.encode() if ("_1" in rel or "R1" in rel) else FASTQ2.encode()))
        return
    if rel.endswith(".bam.bai"):
        write(full, "BAI-FIXTURE\n")
        return
    if rel.endswith(".bam"):
        write(full, "BAM-FIXTURE\t%s\n" % rel)
        return
    if rel.endswith("quant.sf"):
        write(full, QUANT_SF)
        return
    if rel.endswith("abundance.tsv"):
        write(full, ABUNDANCE_TSV)
        return
    if rel.endswith("featureCounts.tsv"):
        write(full, FEATURECOUNTS)
        return
    if rel.endswith(".strandedness.txt"):
        write(full, "forward\n")
        return
    if rel.endswith("_trimming_report.txt"):
        write(full, TRIMMING_REPORT)
        return
    if rel.endswith(".Log.final.out"):
        write(full, STAR_LOG)
        return
    if rel.endswith(".bowtie2.log"):
        write(full, BOWTIE2_LOG)
        return
    if rel.endswith(".infer_experiment.txt"):
        write(full, INFER_TEXT)
        return
    if rel.endswith(".bed"):
        write(full, BED_TEXT)
        return
    if rel.endswith(".gff.gz") or rel.endswith(".gff3.gz"):
        write(full, gz_bytes(GFF_TEXT))
        return
    if rel.endswith(".gff") or rel.endswith(".gff3"):
        write(full, GFF_TEXT)
        return
    if rel.endswith(".gtf"):
        write(full, GTF_TEXT)
        return
    if rel.endswith("gene_counts_length_scaled.tsv") or rel.endswith("gene_counts.tsv") \
            or rel.endswith("gene_counts_scaled.tsv") or rel.endswith("gene_lengths.tsv") \
            or rel.endswith("gene_tpm.tsv"):
        write(full, MATRIX_TEXT)
        return
    if rel.endswith(".fa") or rel.endswith(".fasta") or rel.endswith(".fna"):
        write(full, ADDITIONAL_FA if "additional" in rel else FASTA_TEXT)
        return
    if rel.endswith(".tsv") or rel.endswith(".txt") or rel.endswith(".log") \
            or rel.endswith(".out") or rel.endswith(".yaml") or rel.endswith(".yml"):
        write(full, "fixture\tvalue\nS1\t1\n")
        return
    if p.suffix == "":
        write(full, "fixture\n")
        return
    write(full, "fixture\n")


def prepare_rule_work(rule, key="default", name=None, with_assets=True, space=False):
    entry = find_entry(key, rule)
    w = new_work(name or (rule_short(rule) + "_" + key), with_assets=with_assets, space=space)
    cmd = entry.get("command", "")
    for path in entry.get("inputs_expanded", []):
        path = str(path)
        if not path or path.startswith("assets/") or path.startswith("scripts/") \
                or path.startswith("test/fixtures/"):
            continue
        populate_input(w, path)
    # Implicit literals used by hardened shells (declared dependencies upstream).
    for implicit in ("results/reference/genome.fa",):
        if implicit in cmd and not (w / implicit).exists():
            populate_input(w, implicit)
    if rule == "quantification::tx2gene_pseudo":
        if key == "pseudo_kallisto":
            populate_input(w, "results/kallisto/S1/abundance.tsv")
        else:
            populate_input(w, "results/salmon/S1/quant.sf")
    # copy existing test fixtures for overrides that point at them
    for path in entry.get("inputs_expanded", []):
        path = str(path)
        if path.startswith("test/fixtures/"):
            src = ROOT / path
            dst = w / path
            if src.exists() and not dst.exists():
                dst.parent.mkdir(parents=True, exist_ok=True)
                if src.is_dir():
                    shutil.copytree(str(src), str(dst))
                else:
                    shutil.copyfile(str(src), str(dst))
    return w, entry


def outputs_of(entry):
    return [str(x) for x in entry.get("outputs_expanded", [])]


def assert_outputs_exist(entry, label, w, allow_empty=()):
    for path in outputs_of(entry):
        p = pathlib.Path(w) / path
        check(p.exists(), "%s: declared output missing: %s" % (label, path))
        if p.is_file() and path not in allow_empty:
            check(p.stat().st_size > 0, "%s: declared output empty: %s" % (label, path))


atexit.register(lambda: shutil.rmtree(str(TMP), ignore_errors=True))


# ---------------------------------------------------------------------------
# Static + plan sections
# ---------------------------------------------------------------------------
def section_static():
    print("[phase3] static shell contracts ...")
    checked = 0
    for key in PLAN_OVERRIDES:
        for rule in SELECTED:
            try:
                entry = find_entry(key, rule)
            except RuntimeError:
                # A pruned (skipped) rule may be omitted from some plans.
                continue
            cmd = entry.get("command", "")
            label = "%s[%s]" % (rule, key)
            check(bool(cmd.strip()), "%s: empty rendered command" % label)
            check("set -euo pipefail" in cmd, "%s: missing strict shell mode" % label)
            check("mktemp -d" in cmd, "%s: missing per-rule scratch" % label)
            check(re.search(r"trap cleanup_[A-Za-z0-9_]+ EXIT", cmd) is not None,
                  "%s: missing function-form EXIT trap" % label)
            check("clear_rule_output()" in cmd,
                  "%s: missing shape-safe clear helper" % label)
            check('case "$1" in' in cmd and '"results/"*)' in cmd and
                  "refusing to clear path outside out_dir" in cmd,
                  "%s: missing out_dir prefix ownership guard" % label)
            for bad in ("$wd/", "{input[", "{output[", "|| true", "set +e"):
                check(bad not in cmd, "%s: forbidden pattern %r" % (label, bad))
            # Every declared non-empty input is referenced and guarded.
            for raw in entry.get("inputs_expanded", []):
                path = str(raw)
                if not path:
                    continue
                if rule == "multiqc_custom_content" and not path.startswith("assets/"):
                    # Gathered content inputs are consumed by the script, which
                    # intentionally tolerates missing optional contributors.
                    check("--gate-dir logs/trim_gate" in cmd and
                          "--strandedness-dir " in cmd,
                          "%s: content-script input options missing" % label)
                    continue
                if (rule == "quantification::tx2gene_pseudo" and
                        path.startswith("logs/trim_gate/")):
                    # Dynamic per-sample loop consumes the sorted trim-gate
                    # markers; verify the loop guard explicitly.
                    check('logs/trim_gate/${s}.pass' in cmd and
                          '[ -s "$trim" ]' in cmd and
                          "missing trim gate marker" in cmd,
                          "%s: missing dynamic trim marker guard" % label)
                    continue
                check(path in cmd, "%s: input path not referenced: %s" % (label, path))
                pat = r'\[ -(s|f) "' + re.escape(path) + r'" \]'
                loop_guard = (rule == "quantification::summarizedexperiment_pseudo" and
                              "SummarizedExperiment input missing or empty" in cmd)
                check(re.search(pat, cmd) is not None or loop_guard,
                      "%s: missing input guard for %s" % (label, path))
            # Every declared output basename is referenced in the shell.
            for raw in entry.get("outputs_expanded", []):
                path = str(raw)
                if not path:
                    continue
                base = os.path.basename(path)
                check(base in cmd, "%s: output not referenced: %s" % (label, path))
            checked += 1
    print("[phase3] static: %d rendered rule/config shells checked" % checked)


def section_plan():
    print("[phase3] plan/gate activation matrix ...")
    # Inventory sanity: every selected rule is planned under the default axes.
    default = dry_plan("default")
    for rule in SELECTED:
        entry = find_entry("default", rule)
        check(entry.get("command", "").strip() != "",
              "default plan missing command for %s" % rule)
        check(entry.get("name", "") == rule or entry.get("name", "").startswith(rule + "_samples_"),
              "unexpected default plan name for %s: %r" % (rule, entry.get("name")))
    # Default-path gates.
    expect = {
        "default": {
            "bam_qc::rseqc_bam_stat": "run",
            "alignment::samtools_sort_hisat2": "skip",
            "alignment::samtools_sort_bowtie2": "skip",
            "alignment::samtools_sort": "run",
            "alignment::samtools_view_primary": "skip",
            "alignment::bam_dedup_genome_umitools_primary": "skip",
            "fastq_qc::trimgalore_umi": "skip",
            "fastq_qc::fq_lint_bbsplit": "skip",
            "fastq_qc::seqkit_stats": "skip",
            "prepare_genome::gffread_gtf": "skip",
            "prepare_genome::fa_additional": "skip",
            "prepare_genome::gtf_filter_pass": "skip",
            "quantification::tx2gene_pseudo": "skip",
            "multiqc_custom_content": "run",
        },
        "hisat2": {
            "alignment::samtools_sort_hisat2": "run",
            "alignment::samtools_sort_bowtie2": "skip",
            "alignment::samtools_sort": "skip",
        },
        "bowtie2": {
            "alignment::samtools_sort_bowtie2": "run",
            "alignment::samtools_sort_hisat2": "skip",
            "alignment::samtools_sort": "skip",
        },
        "umi_primary": {
            "alignment::samtools_view_primary": "run",
            "alignment::samtools_index_primary": "run",
            "alignment::bam_dedup_genome_umitools_primary": "run",
            "alignment::bam_dedup_genome_umitools_stats": "skip",
            "alignment::bam_dedup_genome_umitools_primary_stats": "skip",
            "fastq_qc::trimgalore_umi": "run",
            "quantification::bam_sort_transcriptome": "run",
            "quantification::bam_dedup_transcriptome_umitools_primary": "run",
            "quantification::bam_dedup_transcriptome_umitools_stats": "skip",
            "quantification::bam_dedup_transcriptome_umitools_primary_stats": "skip",
            "quantification::samtools_stats_transcriptome_dedup": "run",
        },
        "umi_stats": {
            "alignment::bam_dedup_genome_umitools_primary": "skip",
            "alignment::bam_dedup_genome_umitools_stats": "run",
            "alignment::bam_dedup_genome_umitools_primary_stats": "skip",
            "quantification::bam_dedup_transcriptome_umitools_primary": "skip",
            "quantification::bam_dedup_transcriptome_umitools_stats": "run",
            "quantification::bam_dedup_transcriptome_umitools_primary_stats": "skip",
        },
        "umi_primary_stats": {
            "alignment::samtools_view_primary": "run",
            "alignment::bam_dedup_genome_umitools_primary": "skip",
            "alignment::bam_dedup_genome_umitools_stats": "skip",
            "alignment::bam_dedup_genome_umitools_primary_stats": "run",
            "quantification::bam_dedup_transcriptome_umitools_primary_stats": "run",
        },
        "bbsplit": {
            "fastq_qc::fq_lint_bbsplit": "run",
            "fastq_qc::fq_lint_rrna_sortmerna": "skip",
            "fastq_qc::fastqc_filtered_bbsplit": "run",
            "fastq_qc::seqkit_stats_bbsplit": "skip",
        },
        "sortmerna": {
            "fastq_qc::fq_lint_rrna_sortmerna": "run",
            "fastq_qc::fastqc_filtered_sortmerna": "run",
            "fastq_qc::fq_lint_bbsplit": "skip",
        },
        "bowtie2_rrna": {
            "fastq_qc::fq_lint_rrna_bowtie2": "run",
            "fastq_qc::fastqc_filtered_bowtie2": "run",
        },
        "ribodetector": {
            "fastq_qc::fq_lint_rrna_ribodetector": "run",
            "fastq_qc::seqkit_stats": "run",
            "fastq_qc::fastqc_filtered_ribodetector": "run",
            "fastq_qc::seqkit_stats_bbsplit": "skip",
        },
        "ribodetector_bbsplit": {
            "fastq_qc::fq_lint_bbsplit": "run",
            "fastq_qc::fq_lint_rrna_ribodetector": "run",
            "fastq_qc::seqkit_stats": "skip",
            "fastq_qc::seqkit_stats_bbsplit": "run",
            "fastq_qc::fastqc_filtered_bbsplit": "skip",
            "fastq_qc::fastqc_filtered_ribodetector": "run",
        },
        "prep_gff": {
            "prepare_genome::gffread_gtf": "run",
            "prepare_genome::fa_additional": "skip",
        },
        "prep_gff_gz": {
            "prepare_genome::gffread_gtf": "run",
        },
        "prep_add": {
            "prepare_genome::fa_additional": "run",
            "prepare_genome::gffread_gtf": "skip",
        },
        "prep_pass": {
            "prepare_genome::gtf_filter_pass": "run",
        },
        "combined_skip": {
            "prepare_genome::gtf_filter_pass": "run",
            "multiqc_custom_content": "run",
            "bam_qc::rseqc_bam_stat": "skip",
            "fastq_qc::fastqc_raw": "skip",
            "alignment::samtools_sort": "skip",
            "quantification::tx2gene_pseudo": "skip",
        },
        "umi_skip": {
            "multiqc_custom_content": "run",
            "fastq_qc::trimgalore": "run",
            "fastq_qc::trimgalore_umi": "skip",
            "alignment::samtools_index_sorted": "run",
            "alignment::samtools_index_dedup": "run",
            "alignment::bam_dedup_genome_umitools_primary": "skip",
        },
        "pseudo_salmon": {
            "quantification::tx2gene_pseudo": "run",
            "quantification::summarizedexperiment_pseudo": "run",
            "quantification::deseq2_qc_pseudo": "run",
        },
        "pseudo_kallisto": {
            "quantification::tx2gene_pseudo": "run",
            "quantification::summarizedexperiment_pseudo": "run",
            "quantification::deseq2_qc_pseudo": "run",
        },
        "pseudo_salmon_novst": {
            "quantification::deseq2_qc_pseudo": "run",
        },
    }
    for key, cases in expect.items():
        for rule, status in cases.items():
            try:
                got = find_entry(key, rule).get("status")
            except RuntimeError:
                got = "absent"
            if status == "skip" and got == "absent":
                continue  # pruned skip is equivalent to not planned
            check(got == status, "plan %s %s: expected %r got %r" % (key, rule, status, got))
    # Rendered command differences for overridden axes.
    def cmd(rule, key):
        return find_entry(key, rule).get("command", "")
    check("results/salmon" in cmd("quantification::tx2gene_pseudo", "pseudo_salmon") and
          "--quant-type \"salmon\"" in cmd("quantification::tx2gene_pseudo", "pseudo_salmon"),
          "pseudo_salmon tx2gene command mismatch")
    check("results/kallisto" in cmd("quantification::tx2gene_pseudo", "pseudo_kallisto") and
          "--quant-type \"kallisto\"" in cmd("quantification::tx2gene_pseudo", "pseudo_kallisto"),
          "pseudo_kallisto tx2gene command mismatch")
    check('if [ "true" = "true" ]; then VST_FLAG="--vst TRUE"' in
          cmd("quantification::deseq2_qc_pseudo", "pseudo_salmon"),
          "deseq2 VST true branch missing")
    check('if [ "false" = "true" ]; then VST_FLAG="--vst TRUE"' in
          cmd("quantification::deseq2_qc_pseudo", "pseudo_salmon_novst"),
          "deseq2 VST false branch not rendered")
    check('case "test/fixtures/raw/S1_R1.fastq.gz" in' in
          cmd("prepare_genome::gffread_gtf", "prep_gff_gz") and
          "gzip -dc" in cmd("prepare_genome::gffread_gtf", "prep_gff_gz"),
          "gffread gz branch missing")
    check('case "test/fixtures/reference/genes.gtf" in' in
          cmd("prepare_genome::gffread_gtf", "prep_gff"),
          "gffread plain branch not rendered")
    check("results/star_salmon/S1.Aligned.out.bam" in cmd("alignment::samtools_sort", "default"),
          "STAR sorted input mismatch")
    check("results/hisat2/S1.bam" in cmd("alignment::samtools_sort_hisat2", "hisat2"),
          "hisat2 sorted input mismatch")
    check("results/bowtie2_salmon/S1.bam" in
          cmd("alignment::samtools_sort_bowtie2", "bowtie2"),
          "bowtie2 sorted input mismatch")
    check('STRANDEDNESS="forward"' in cmd("bam_qc::dupradar", "forward") and
          'STRANDEDNESS="reverse"' in cmd("bam_qc::dupradar", "reverse"),
          "dupradar strandedness branches not rendered")
    check('STRANDEDNESS="forward"' in cmd("bam_qc::qualimap_rnaseq", "forward") and
          'STRANDEDNESS="reverse"' in cmd("bam_qc::qualimap_rnaseq", "reverse"),
          "qualimap strandedness branches not rendered")
    print("[phase3] plan: status matrix asserted across %d configs" % len(PLAN_OVERRIDES))


# ---------------------------------------------------------------------------
# Executed rule tests
# ---------------------------------------------------------------------------
RSEQC_RULES = set([
    "bam_qc::rseqc_bam_stat", "bam_qc::rseqc_infer_experiment",
    "bam_qc::rseqc_inner_distance", "bam_qc::rseqc_junction_annotation",
    "bam_qc::rseqc_junction_saturation", "bam_qc::rseqc_read_distribution",
    "bam_qc::rseqc_read_duplication",
])
NO_TOOL_RULES = set(["prepare_genome::fa_additional",
                     "prepare_genome::gtf_filter_pass"])
FASTQ_GZ_RULES = set([
    "fastq_qc::fq_lint_raw", "fastq_qc::fastqc_raw", "fastq_qc::trimgalore",
    "fastq_qc::trimgalore_umi", "fastq_qc::fq_lint_trimmed",
    "fastq_qc::fq_lint_bbsplit", "fastq_qc::fq_lint_rrna_sortmerna",
    "fastq_qc::fq_lint_rrna_bowtie2", "fastq_qc::fq_lint_rrna_ribodetector",
    "fastq_qc::seqkit_stats", "fastq_qc::seqkit_stats_bbsplit",
    "fastq_qc::fastqc_filtered_bbsplit", "fastq_qc::fastqc_filtered_sortmerna",
    "fastq_qc::fastqc_filtered_bowtie2", "fastq_qc::fastqc_filtered_ribodetector",
])
UMI_RULES = set([
    "alignment::bam_dedup_genome_umitools_primary",
    "alignment::bam_dedup_genome_umitools_stats",
    "alignment::bam_dedup_genome_umitools_primary_stats",
    "quantification::bam_dedup_transcriptome_umitools_primary",
    "quantification::bam_dedup_transcriptome_umitools_stats",
    "quantification::bam_dedup_transcriptome_umitools_primary_stats",
])
ALIGN_SORT_RULES = set([
    "alignment::samtools_sort_hisat2", "alignment::samtools_sort_bowtie2",
    "alignment::samtools_sort", "bam_qc::samtools_sort_qualimap",
    "quantification::bam_sort_transcriptome",
    "quantification::bam_sort_transcriptome_bowtie2",
    "quantification::samtools_sort_name_transcriptome",
])
ALIGN_INDEX_RULES = set([
    "alignment::samtools_index_sorted", "alignment::samtools_index_markdup",
    "alignment::samtools_index_primary", "alignment::samtools_index_dedup",
    "quantification::samtools_index_primary_transcriptome",
])
ALIGN_STATS_RULES = set([
    "alignment::samtools_stats_sorted", "alignment::samtools_flagstat_sorted",
    "alignment::samtools_idxstats_sorted", "alignment::samtools_stats_markdup",
    "alignment::samtools_flagstat_markdup", "alignment::samtools_idxstats_markdup",
    "alignment::samtools_stats_dedup", "alignment::samtools_flagstat_dedup",
    "alignment::samtools_idxstats_dedup",
    "quantification::samtools_stats_transcriptome_dedup",
    "quantification::samtools_flagstat_transcriptome_dedup",
    "quantification::samtools_idxstats_transcriptome_dedup",
])

RUN_KEY = {
    "bam_qc::biotype_multiqc": "default",
    "bam_qc::rseqc_bam_stat": "default",
    "bam_qc::rseqc_infer_experiment": "default",
    "bam_qc::rseqc_inner_distance": "default",
    "bam_qc::rseqc_junction_annotation": "default",
    "bam_qc::rseqc_junction_saturation": "default",
    "bam_qc::rseqc_read_distribution": "default",
    "bam_qc::rseqc_read_duplication": "default",
    "bam_qc::dupradar": "default",
    "bam_qc::samtools_sort_qualimap": "default",
    "bam_qc::qualimap_rnaseq": "default",
    "alignment::samtools_sort_hisat2": "hisat2",
    "alignment::samtools_sort_bowtie2": "bowtie2",
    "alignment::samtools_sort": "default",
    "alignment::samtools_index_sorted": "default",
    "alignment::samtools_stats_sorted": "default",
    "alignment::samtools_flagstat_sorted": "default",
    "alignment::samtools_idxstats_sorted": "default",
    "alignment::picard_markduplicates": "default",
    "alignment::samtools_index_markdup": "default",
    "alignment::samtools_stats_markdup": "default",
    "alignment::samtools_flagstat_markdup": "default",
    "alignment::samtools_idxstats_markdup": "default",
    "alignment::samtools_view_primary": "umi_primary",
    "alignment::samtools_index_primary": "umi_primary",
    "alignment::bam_dedup_genome_umitools_primary": "umi_primary",
    "alignment::bam_dedup_genome_umitools_stats": "umi_stats",
    "alignment::bam_dedup_genome_umitools_primary_stats": "umi_primary_stats",
    "alignment::samtools_index_dedup": "umi_primary",
    "alignment::samtools_stats_dedup": "umi_primary",
    "alignment::samtools_flagstat_dedup": "umi_primary",
    "alignment::samtools_idxstats_dedup": "umi_primary",
    "fastq_qc::fq_lint_raw": "default",
    "fastq_qc::fastqc_raw": "default",
    "fastq_qc::trimgalore": "default",
    "fastq_qc::trimgalore_umi": "umi_primary",
    "fastq_qc::fq_lint_trimmed": "default",
    "fastq_qc::fq_lint_bbsplit": "bbsplit",
    "fastq_qc::fq_lint_rrna_sortmerna": "sortmerna",
    "fastq_qc::fq_lint_rrna_bowtie2": "bowtie2_rrna",
    "fastq_qc::fq_lint_rrna_ribodetector": "ribodetector",
    "fastq_qc::seqkit_stats": "ribodetector",
    "fastq_qc::seqkit_stats_bbsplit": "ribodetector_bbsplit",
    "fastq_qc::fastqc_filtered_bbsplit": "bbsplit",
    "fastq_qc::fastqc_filtered_sortmerna": "sortmerna",
    "fastq_qc::fastqc_filtered_bowtie2": "bowtie2_rrna",
    "fastq_qc::fastqc_filtered_ribodetector": "ribodetector",
    "prepare_genome::gffread_gtf": "prep_gff",
    "prepare_genome::fa_additional": "prep_add",
    "prepare_genome::gtf_filter_pass": "prep_pass",
    "quantification::bam_sort_transcriptome": "umi_primary",
    "quantification::bam_sort_transcriptome_bowtie2": "bowtie2_umi",
    "quantification::samtools_view_primary_transcriptome": "umi_primary",
    "quantification::samtools_index_primary_transcriptome": "umi_primary",
    "quantification::bam_dedup_transcriptome_umitools_primary": "umi_primary",
    "quantification::bam_dedup_transcriptome_umitools_stats": "umi_stats",
    "quantification::bam_dedup_transcriptome_umitools_primary_stats": "umi_primary_stats",
    "quantification::samtools_stats_transcriptome_dedup": "umi_primary",
    "quantification::samtools_flagstat_transcriptome_dedup": "umi_primary",
    "quantification::samtools_idxstats_transcriptome_dedup": "umi_primary",
    "quantification::samtools_sort_name_transcriptome": "umi_primary",
    "quantification::tx2gene_pseudo": "pseudo_salmon",
    "quantification::summarizedexperiment_pseudo": "pseudo_salmon",
    "quantification::deseq2_qc_pseudo": "pseudo_salmon",
    "multiqc_custom_content": "default",
}


def mode_key_for(rule):
    if rule in RSEQC_RULES:
        return "rseqc"
    if rule in ("bam_qc::biotype_multiqc", "quantification::tx2gene_pseudo",
                "multiqc_custom_content"):
        return "python"
    if rule in ("bam_qc::dupradar",
                "quantification::summarizedexperiment_pseudo",
                "quantification::deseq2_qc_pseudo"):
        return "Rscript"
    if rule == "bam_qc::qualimap_rnaseq":
        return "qualimap"
    if rule in ALIGN_SORT_RULES or rule in ALIGN_INDEX_RULES or rule in ALIGN_STATS_RULES:
        return "samtools"
    if rule in ("alignment::picard_markduplicates",):
        return "picard"
    if rule in UMI_RULES:
        return "umi_tools"
    if rule == "fastq_qc::fq_lint_raw" or rule.startswith("fastq_qc::fq_lint_"):
        return "fq"
    if rule.startswith("fastq_qc::fastqc_"):
        return "fastqc"
    if rule.startswith("fastq_qc::trimgalore"):
        return "trim_galore"
    if rule.startswith("fastq_qc::seqkit_stats"):
        return "seqkit"
    if rule == "prepare_genome::gffread_gtf":
        return "gffread"
    if rule in ("quantification::samtools_view_primary_transcriptome",
                "quantification::samtools_sort_transcriptome",
                "quantification::samtools_sort_transcriptome_bowtie2",
                "quantification::samtools_stats_transcriptome_dedup",
                "quantification::samtools_flagstat_transcriptome_dedup",
                "quantification::samtools_idxstats_transcriptome_dedup",
                "quantification::samtools_sort_name_transcriptome",
                "quantification::samtools_index_primary_transcriptome"):
        return "samtools"
    if rule == "alignment::samtools_view_primary":
        return "samtools"
    return None


def mode_env(key, mode):
    return {"STUB_%s_MODE" % key.upper(): mode}


def allow_empty_outputs(rule, entry):
    allowed = []
    for p in outputs_of(entry):
        if rule.startswith("fastq_qc::fq_lint") and p.endswith(".fq_lint.txt"):
            allowed.append(p)
        if rule == "bam_qc::rseqc_junction_annotation" and (
                p.endswith(".junction.bed") or p.endswith(".junction_annotation.log")):
            allowed.append(p)
    return tuple(allowed)


def editable_input(w, entry):
    for raw in entry.get("inputs_expanded", []):
        path = str(raw)
        if not path or path.startswith("assets/") or path.startswith("scripts/"):
            continue
        if (w / path).exists() or (w / path).is_symlink():
            return path
    return None


def gate_input(entry):
    for raw in entry.get("inputs_expanded", []):
        path = str(raw)
        if path.endswith(".pass"):
            return path
    return None


def remove_file(path):
    p = pathlib.Path(path)
    if p.is_symlink() or p.is_file():
        p.unlink()
    elif p.is_dir():
        shutil.rmtree(str(p))


def content_not_stale(path):
    p = pathlib.Path(path)
    path = str(p)
    if not p.exists() and not p.is_symlink():
        return False
    data = p.read_bytes()
    if path.endswith(".gz") or path.endswith(".zip"):
        if data.startswith(b"\x1f\x8b"):
            try:
                data = gzip.decompress(data)
            except Exception:
                pass
        return b"STALE" not in data
    return "STALE" not in data.decode(errors="replace")


def generic_rule_tests(rule):
    key = RUN_KEY[rule]
    short = rule_short(rule)
    RULE_EXECUTED.append(rule)

    # 1. Success in a workdir + TMPDIR containing spaces; declared outputs and
    #    numeric/format assertions.
    w, entry = prepare_rule_work(rule, key, name=short + "_" + key + "_ok", space=True)
    tm = work_tmpdir(short + "_" + key + "_ok", space=True)
    label = rule + " success"
    run_ok(w, entry["command"], label, tm)
    assert_outputs_exist(entry, label, w, allow_empty=allow_empty_outputs(rule, entry))
    assert_rule_content(rule, w, entry)

    # 2. Stale outputs under rerun are replaced; unrelated files survive.
    w, entry = prepare_rule_work(rule, key, name=short + "_" + key + "_stale")
    tm = work_tmpdir(short + "_" + key + "_stale")
    for path in outputs_of(entry):
        seed(w / path, "STALE\n")
    write(w / "results" / "keep.txt", "KEEP\n")
    label = rule + " stale rerun"
    run_ok(w, entry["command"], label, tm)
    assert_outputs_exist(entry, label, w, allow_empty=allow_empty_outputs(rule, entry))
    for path in outputs_of(entry):
        check(content_not_stale(w / path), "%s: stale output survived: %s" % (label, path))
    check((w / "results" / "keep.txt").read_text() == "KEEP\n",
          "%s: unrelated result removed" % label)
    assert_rule_content(rule, w, entry)

    # 3. Stale shape change: declared file path previously a directory.
    w, entry = prepare_rule_work(rule, key, name=short + "_" + key + "_shape")
    tm = work_tmpdir(short + "_" + key + "_shape")
    first = outputs_of(entry)[0]
    dst = w / first
    dst.parent.mkdir(parents=True, exist_ok=True)
    remove_file(dst)
    dst.mkdir(parents=True, exist_ok=True)
    write(dst / "sentinel.txt", "SHAPE\n")
    label = rule + " stale shape dir"
    run_ok(w, entry["command"], label, tm)
    check(dst.is_file(), "%s: output still not a file: %s" % (label, first))
    check(not (dst / "sentinel.txt").exists(), "%s: stale shape sentinel survived" % label)

    # 4. Ownership: stale output symlink to an outside file is unlinked and
    #    the outside target is preserved.
    w, entry = prepare_rule_work(rule, key, name=short + "_" + key + "_own")
    tm = work_tmpdir(short + "_" + key + "_own")
    first = outputs_of(entry)[0]
    outside = TMP / "outside" / (short + ".target")
    write(outside, "OUTSIDE\n")
    dst = w / first
    dst.parent.mkdir(parents=True, exist_ok=True)
    remove_file(dst)
    os.symlink(str(outside), str(dst))
    label = rule + " ownership symlink"
    run_ok(w, entry["command"], label, tm)
    check(outside.read_text() == "OUTSIDE\n", "%s: outside symlink target modified" % label)
    check(dst.is_file() and not dst.is_symlink(), "%s: output still a symlink" % label)

    # 5. Missing editable input is fail-closed and leaves stale output intact.
    #    multiqc_custom_content has only optional gathered inputs besides its
    #    required assets; its missing-asset branch is covered in targeted_main.
    if rule != "multiqc_custom_content":
        w, entry = prepare_rule_work(rule, key, name=short + "_" + key + "_miss")
        tm = work_tmpdir(short + "_" + key + "_miss")
        inp = editable_input(w, entry)
        check(inp is not None, "%s: no editable input found" % rule)
        for path in outputs_of(entry):
            seed(w / path, "STALE\n")
        remove_file(w / inp)
        label = rule + " missing input"
        run_fail(w, entry["command"], label, tm, token="input missing or empty")
        check(content_not_stale(w / outputs_of(entry)[0]) is False,
              "%s: stale output cleared before input guard" % label)

    # 6. Gate absence (gated rules) is fail-closed and preserves stale output.
    gate = gate_input(entry)
    if gate and rule != "multiqc_custom_content":
        w, entry = prepare_rule_work(rule, key, name=short + "_" + key + "_gate")
        tm = work_tmpdir(short + "_" + key + "_gate")
        for path in outputs_of(entry):
            seed(w / path, "STALE\n")
        remove_file(w / gate)
        label = rule + " missing gate"
        gate_token = ("missing trim gate marker"
                      if rule == "quantification::tx2gene_pseudo"
                      else "input missing or empty")
        run_fail(w, entry["command"], label, tm, token=gate_token)
        check(content_not_stale(w / outputs_of(entry)[0]) is False,
              "%s: stale output cleared before gate guard" % label)

    # 7. Empty editable input is rejected by the fail-closed guard.
    if rule != "multiqc_custom_content":
        w, entry = prepare_rule_work(rule, key, name=short + "_" + key + "_empty_in")
        tm = work_tmpdir(short + "_" + key + "_empty_in")
        inp = editable_input(w, entry)
        seed(w / outputs_of(entry)[0], "STALE\n")
        write(w / inp, "")
        label = rule + " empty input"
        run_fail(w, entry["command"], label, tm, token="input missing or empty")
        check(content_not_stale(w / outputs_of(entry)[0]) is False,
              "%s: stale output cleared before empty-input guard" % label)

    # 8. Tool failure injection: nonzero exit, fail-closed, no published output.
    w, entry = prepare_rule_work(rule, key, name=short + "_" + key + "_fail")
    tm = work_tmpdir(short + "_" + key + "_fail")
    for path in outputs_of(entry):
        seed(w / path, "STALE\n")
    label = rule + " tool failure"
    if rule in NO_TOOL_RULES:
        # Fail the raw file operation with a directory where a file is read.
        if rule == "prepare_genome::fa_additional":
            bad = entry["inputs_expanded"][1]
        else:
            bad = editable_input(w, entry)
        remove_file(w / str(bad))
        (w / str(bad)).mkdir(parents=True, exist_ok=True)
        run_fail(w, entry["command"], label, tm)
    else:
        mk = mode_key_for(rule)
        check(mk is not None, "%s: no tool mode mapping" % rule)
        run_fail(w, entry["command"], label, tm, env=mode_env(mk, "fail"))
    for path in outputs_of(entry):
        check(not (w / path).exists(), "%s: partial output published: %s" % (label, path))

    # 9. Empty output injection: tool exits 0 without (or with empty) output;
    #    shell must reject it and publish nothing.
    if rule in NO_TOOL_RULES or rule.startswith("fastq_qc::fq_lint"):
        pass  # fq lint legitimately produces empty output; checked in success.
    else:
        w, entry = prepare_rule_work(rule, key, name=short + "_" + key + "_emptyout")
        tm = work_tmpdir(short + "_" + key + "_emptyout")
        for path in outputs_of(entry):
            seed(w / path, "STALE\n")
        label = rule + " empty output"
        if rule == "bam_qc::biotype_multiqc":
            fc = w / "results/star_salmon/featurecounts/S1.featureCounts.tsv"
            write(fc, "# Program:featureCounts\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tS1\n")
            run_fail(w, entry["command"], label, tm)
        elif rule == "quantification::tx2gene_pseudo":
            q = w / "results/salmon/S1/quant.sf"
            write(q, "Name\tLength\tEffectiveLength\tTPM\tNumReads\n")
            run_fail(w, entry["command"], label, tm)
        else:
            mk = mode_key_for(rule)
            mode = "missing_one" if rule == "multiqc_custom_content" else "empty"
            run_fail(w, entry["command"], label, tm, env=mode_env(mk, mode))
        for path in outputs_of(entry):
            check(not (w / path).exists(), "%s: partial output published: %s" % (label, path))

    # 10. Corrupt gzip input for fastq.gz consumers and gz GFF branch.
    if rule in FASTQ_GZ_RULES:
        w, entry = prepare_rule_work(rule, key, name=short + "_" + key + "_corrupt")
        tm = work_tmpdir(short + "_" + key + "_corrupt")
        for path in outputs_of(entry):
            seed(w / path, "STALE\n")
        inp = editable_input(w, entry)
        write(w / inp, b"NOT-A-GZIP-FILE\n")
        label = rule + " corrupt gzip input"
        run_fail(w, entry["command"], label, tm)
        for path in outputs_of(entry):
            check(not (w / path).exists(), "%s: partial output published: %s" % (label, path))


def _out_suffix(entry, suffix):
    for p in outputs_of(entry):
        if p.endswith(suffix):
            return p
    raise RuntimeError("no output ending %r in %r" % (suffix, outputs_of(entry)))


def _argval(argv, flag):
    check(flag in argv, "missing flag %s in argv %r" % (flag, argv))
    i = argv.index(flag)
    check(i + 1 < len(argv), "flag %s has no value in %r" % (flag, argv))
    return argv[i + 1]


def _scratch_tag(cmd):
    m = re.search(r'mktemp -d "\$\{TMPDIR:-/tmp\}/([^"]+)\.XXXXXX"', cmd)
    return m.group(1) if m else None


def assert_rule_content(rule, w, entry):
    def txt(rel):
        return (w / rel).read_text()

    def out_has(suffix, needle):
        rel = _out_suffix(entry, suffix)
        check(needle in txt(rel), "%s: missing %r in %s" % (rule, needle, rel))

    def call(tool, pred=None):
        calls = read_calls(tool)
        if pred:
            calls = [c for c in calls if pred(c)]
        check(bool(calls), "%s: no %s stub call" % (rule, tool))
        return calls[-1]

    if rule == "bam_qc::biotype_multiqc":
        out_has(".biotype_counts_mqc.tsv", "protein_coding\t3")
        out_has(".biotype_counts_mqc.tsv", "rRNA\t1")
        out_has(".biotype_counts_rrna_mqc.tsv", "percent_rRNA")
        out_has(".biotype_counts_rrna_mqc.tsv", "'S1'")
        out_has(".biotype_counts_rrna_mqc.tsv", "25.0")
        c = call("python", lambda c: c.get("script") == "mqc_features_stat.py")
        check(c["argv"][0].endswith("scripts/mqc_features_stat.py"),
              "%s: wrong mqc_features_stat argv %r" % (rule, c["argv"]))
    elif rule == "bam_qc::rseqc_bam_stat":
        out_has("bam_stat.txt", "Total records:\t1000")
        out_has("bam_stat.txt", "Reads mapped:\t950")
        call("bam_stat.py")
    elif rule == "bam_qc::rseqc_infer_experiment":
        out_has("infer_experiment.txt", "This is PairEnd Data")
        out_has("infer_experiment.txt", "0.8000")
        call("infer_experiment.py")
    elif rule == "bam_qc::rseqc_inner_distance":
        rel = _out_suffix(entry, "inner_distance_mean.txt")
        lines = txt(rel).splitlines()
        check(len(lines) == 2 and lines[0].startswith("Name\tMean") and
              lines[1].startswith("S1\t42\t40\t5"),
              "%s: unexpected mean file %r" % (rule, lines))
        out_has("inner_distance.txt", "read1\t42\tsameTranscript=Yes")
        out_has("inner_distance_freq.txt", "10\t20\t2")
        c = call("inner_distance.py")
        tag = _scratch_tag(entry["command"])
        check(tag and tag in c["cwd"], "%s: tool did not run in per-rule scratch: %s" %
              (rule, c["cwd"]))
        check(os.path.isabs(_argval(c["argv"], "-i")) and
              os.path.isabs(_argval(c["argv"], "-o")),
              "%s: inner_distance input/prefix not absolute: %r" % (rule, c["argv"]))
    elif rule == "bam_qc::rseqc_junction_annotation":
        out_has("junction.xls", "chr1\t100\t200\t5\tannotated")
        out_has("junction.Interact.bed", "track type=interact")
        log = txt(_out_suffix(entry, "junction_annotation.log"))
        check("normal junction diagnostic" in log, "%s: filtered log lost normal diagnostic" % rule)
        check("E::idx_find_and_load" not in log, "%s: htslib E:: noise not filtered" % rule)
        c = call("junction_annotation.py")
        tag = _scratch_tag(entry["command"])
        check(tag and tag in c["cwd"], "%s: junction tool not in scratch" % rule)
        check(os.path.isabs(_argval(c["argv"], "-i")) and
              os.path.isabs(_argval(c["argv"], "-o")), "%s: junction paths not absolute" % rule)
    elif rule == "bam_qc::rseqc_junction_saturation":
        out_has("junctionSaturation_plot.r", "junction_saturation=c(10,20,30)")
        call("junction_saturation.py")
        r = call("Rscript", lambda c: c.get("script") == "S1.junctionSaturation_plot.r")
        check(r["cwd"] == str(w), "%s: Rscript cwd not workflow root: %r" % (rule, r["cwd"]))
    elif rule == "bam_qc::rseqc_read_distribution":
        out_has("read_distribution.txt", "Total Reads\t1000")
        out_has("read_distribution.txt", "Total Assigned Tags\t900")
        call("read_distribution.py")
    elif rule == "bam_qc::rseqc_read_duplication":
        out_has("S1.seq.DupRate.xls", "1\t900\t90")
        out_has("S1.pos.DupRate.xls", "Position\tAllReadNumber\tPercent")
        c = call("read_duplication.py")
        tag = _scratch_tag(entry["command"])
        check(tag and tag in c["cwd"], "%s: read_duplication not in scratch" % rule)
    elif rule == "bam_qc::dupradar":
        out_has("S1_dup_intercept_mqc.txt", "S1\t0.42")
        out_has("S1_dupMatrix.txt", "G1\t10")
        c = call("Rscript", lambda c: "env" in c)
        env = c["env"]
        check(env.get("STRANDED") == "0", "%s: unstranded fallback STRANDED=%r" %
              (rule, env.get("STRANDED")))
        check(env.get("THREADS") == "1" and env.get("PAIRED") == "true",
              "%s: bad THREADS/PAIRED %r" % (rule, env))
        check(os.path.isabs(env.get("BAM", "")) and os.path.isabs(env.get("GTF", "")),
              "%s: BAM/GTF not absolute %r" % (rule, env))
        tag = _scratch_tag(entry["command"])
        check(tag and tag in c["cwd"], "%s: dupradar cwd not scratch: %s" % (rule, c["cwd"]))
        check(env.get("TMP_DIR", "").startswith(str(w)) is False and
              tag in env.get("TMP_DIR", ""), "%s: TMP_DIR not scratch: %r" % (rule, env))
    elif rule == "bam_qc::samtools_sort_qualimap":
        out_has(".namesorted.bam", "SO:queryname")
        calls = read_calls("samtools")
        subs = [c.get("sub") for c in calls]
        check(subs.count("cat") >= 1 and subs.count("sort") >= 1,
              "%s: expected cat+sort calls, got %r" % (rule, subs))
        sc = [c for c in calls if c.get("sub") == "sort"][-1]
        check("-n" in sc["argv"], "%s: namesort missing -n" % rule)
        check(_argval(sc["argv"], "--threads") == "6", "%s: threads != 6" % rule)
        t = _argval(sc["argv"], "-T")
        check(os.path.isabs(t) and str(w) not in t, "%s: -T not scratch: %s" % (rule, t))
        check(os.path.isabs(_argval(sc["argv"], "--reference")), "%s: reference not abs" % rule)
    elif rule == "bam_qc::qualimap_rnaseq":
        c = call("qualimap")
        m = re.search(r"XMX=\$\(\(\s*(\d+)\s*\*\s*8\s*/\s*10\s*\)\)", entry["command"])
        check(m is not None, "%s: cannot derive XMX from rendered command" % rule)
        expected = int(m.group(1)) * 8 // 10
        check("--java-mem-size=%dM" % expected in c["argv"],
              "%s: qualimap java mem mismatch expected %dM: %r" %
              (rule, expected, c["argv"]))
        check(_argval(c["argv"], "-p") == "non-strand-specific",
              "%s: default qualimap strand mismatch" % rule)
        env = c["env"]
        check(env.get("DISPLAY") is None, "%s: DISPLAY not unset" % rule)
        tag = _scratch_tag(entry["command"])
        check(env.get("_JAVA_OPTIONS", "").startswith("-Djava.io.tmpdir=") and
              tag in env["_JAVA_OPTIONS"], "%s: java tmpdir not scratch: %r" %
              (rule, env.get("_JAVA_OPTIONS")))
        outdir = _argval(c["argv"], "-outdir")
        check(str(w) not in outdir and tag in outdir, "%s: qualimap outdir not scratch" % rule)
        out_has("rnaseq_qc_results.txt", "Mapped reads\t95.0%")
    elif rule in ALIGN_SORT_RULES:
        rel = _out_suffix(entry, ".bam")
        if rule == "quantification::samtools_sort_name_transcriptome":
            check("SO:queryname" in txt(rel), "%s: expected queryname sort" % rule)
        else:
            check("SO:coordinate" in txt(rel), "%s: expected coordinate sort" % rule)
        calls = read_calls("samtools")
        subs = [c.get("sub") for c in calls]
        check("cat" in subs and "sort" in subs, "%s: expected cat+sort, got %r" % (rule, subs))
        sc = [c for c in calls if c.get("sub") == "sort"][-1]
        t = _argval(sc["argv"], "-T")
        check(os.path.isabs(t) and str(w) not in t, "%s: sort -T not scratch: %s" % (rule, t))
        check(_argval(sc["argv"], "--threads") == "6", "%s: sort threads != 6" % rule)
        sref = _argval(sc["argv"], "--reference")
        check(os.path.isabs(sref), "%s: sort ref not absolute" % rule)
        if rule.startswith("quantification::bam_sort_transcriptome"):
            check(sref.endswith("/results/reference/transcripts.fa"),
                  "%s: transcriptome sort must use transcripts.fa reference: %s" % (rule, sref))
        elif rule == "quantification::samtools_sort_name_transcriptome":
            check(sref.endswith("/results/reference/genome.fa"),
                  "%s: name sort must use genome.fa reference: %s" % (rule, sref))
        if rule == "quantification::samtools_sort_name_transcriptome":
            check("-n" in sc["argv"], "%s: missing -n" % rule)
        else:
            check("-n" not in sc["argv"], "%s: unexpected -n" % rule)
    elif rule in ALIGN_INDEX_RULES:
        out_has(".bai", "BAI-STUB")
        c = call("samtools", lambda c: c.get("sub") == "index")
        check(_argval(c["argv"], "-@") == "2", "%s: index threads mismatch" % rule)
        o = _argval(c["argv"], "-o")
        check(os.path.isabs(o) and str(w) not in o,
              "%s: index output not scratch: %s" % (rule, o))
    elif rule in ALIGN_STATS_RULES:
        calls = read_calls("samtools")
        sub = "stats" if "samtools_stats_" in rule else (
            "flagstat" if "flagstat" in rule else "idxstats")
        c = [x for x in calls if x.get("sub") == sub]
        check(bool(c), "%s: no samtools %s call" % (rule, sub))
        if sub == "stats":
            out_has(".stats", "SN\traw total sequences:\t1000")
            check(_argval(c[-1]["argv"], "--threads") == "1", "%s: stats threads" % rule)
            if rule == "quantification::samtools_stats_transcriptome_dedup":
                check("--reference" not in c[-1]["argv"],
                      "%s: transcriptome dedup stats must not pass --reference" % rule)
            else:
                check(os.path.isabs(_argval(c[-1]["argv"], "--reference")),
                      "%s: stats reference not abs" % rule)
        elif sub == "flagstat":
            out_has(".flagstat", "1000 + 0 in total")
            check(_argval(c[-1]["argv"], "--threads") == "1", "%s: flagstat threads" % rule)
        else:
            out_has(".idxstats", "chr1\t1000\t950\t50")
            check(_argval(c[-1]["argv"], "--threads") == "0", "%s: idxstats threads" % rule)
    elif rule == "alignment::picard_markduplicates":
        out_has(".markdup.sorted.bam", "BAM-MARKDUP-STUB")
        out_has("metrics.txt", "S1\t0\t1000\t0.0412")
        c = call("picard")
        m = re.search(r"-Xmx(\d+)m", entry["command"])
        check(m is not None and c.get("xmx") == "-Xmx%sm" % m.group(1),
              "%s: picard Xmx mismatch %r vs command" % (rule, c.get("xmx")))
        tmp = _argval(c["argv"], "--TMP_DIR")
        out = _argval(c["argv"], "--OUTPUT")
        met = _argval(c["argv"], "--METRICS_FILE")
        tag = _scratch_tag(entry["command"])
        check(all(str(w) not in x and tag in x for x in (tmp, out, met)),
              "%s: picard outputs/TMP_DIR not scratch: %r" % (rule, (tmp, out, met)))
        check(os.path.isabs(_argval(c["argv"], "--INPUT")), "%s: picard input not abs" % rule)
    elif rule in ("alignment::samtools_view_primary",
                  "quantification::samtools_view_primary_transcriptome"):
        out_has(".primary.bam", "BAM-PRIMARY-STUB")
        c = call("samtools", lambda c: c.get("sub") == "view")
        check(_argval(c["argv"], "-F") == "0x900" and "-b" in c["argv"],
              "%s: view primary flags missing" % rule)
        o = _argval(c["argv"], "-o")
        check(os.path.isabs(o) and str(w) not in o, "%s: view output not scratch: %s" % (rule, o))
    elif rule in UMI_RULES:
        out_has(".bam", "BAM-UMI-DEDUP-STUB")
        c = call("umi_tools")
        check(c.get("method") == "directional", "%s: umi method wrong: %r" % (rule, c))
        check(c.get("sep") in (None, ""),
              "%s: expected empty separator default: %r" % (rule, c))
        env = c["env"]
        tag = _scratch_tag(entry["command"])
        check(env.get("PYTHONHASHSEED") == "0", "%s: PYTHONHASHSEED" % rule)
        for k in ("MPLCONFIGDIR", "TMPDIR"):
            check(env.get(k) and tag in env[k] and str(w) not in env[k],
                  "%s: %s not scratch: %r" % (rule, k, env.get(k)))
        check(tag and tag in c["cwd"], "%s: umi_tools cwd not scratch: %s" % (rule, c["cwd"]))
        inp = _argval(c["argv"], "-I")
        check(os.path.isabs(inp) and tag in inp, "%s: umi input not scratch: %s" % (rule, inp))
        if "_stats" in rule:
            for suffix in ("edit_distance.tsv", "per_umi.tsv", "per_position.tsv"):
                out_has(suffix, "unique_id" if "per_position" not in suffix else "chrom")
        if rule == "quantification::bam_dedup_transcriptome_umitools_stats":
            check(not (w / "results/star_salmon/S1.transcriptome.sorted.bam.bai").exists(),
                  "%s: index written beside input BAM" % rule)
            ix = [x for x in read_calls("samtools") if x.get("sub") == "index"]
            check(bool(ix), "%s: missing scratch index call" % rule)
            o = _argval(ix[-1]["argv"], "-o")
            check(os.path.isabs(o) and tag in o and
                  os.path.basename(o) == "input.bam.bai",
                  "%s: transcriptome scratch index output wrong: %s" % (rule, o))
    elif rule == "fastq_qc::fq_lint_raw" or rule.startswith("fastq_qc::fq_lint_"):
        out = w / _out_suffix(entry, ".fq_lint.txt")
        check(out.exists() and out.stat().st_size == 0,
              "%s: fq lint legitimate empty output not preserved" % rule)
        c = call("fq")
        check("lint" in c["argv"] and "--disable-validator" in c["argv"] and
              "P001" in c["argv"], "%s: fq lint flags mismatch: %r" % (rule, c["argv"]))
    elif rule == "fastq_qc::fastqc_raw" or rule.startswith("fastq_qc::fastqc_filtered"):
        out_has("_fastqc.html", "Total Sequences 4")
        out_has("_fastqc.zip", "PK-STUB")
        c = call("fastqc")
        tag = _scratch_tag(entry["command"])
        check(tag and tag in c["cwd"], "%s: fastqc cwd not scratch: %s" % (rule, c["cwd"]))
        check("--quiet" in c["argv"] and _argval(c["argv"], "--threads") == "2" and
              _argval(c["argv"], "--memory") == "6000",
              "%s: fastqc flags mismatch: %r" % (rule, c["argv"]))
    elif rule == "fastq_qc::trimgalore" or rule == "fastq_qc::trimgalore_umi":
        rel1 = _out_suffix(entry, "1_val_1.fq.gz")
        rel2 = _out_suffix(entry, "2_val_2.fq.gz")
        check("ACGTACGT" in gz_text(w / rel1), "%s: trimmed R1 content mismatch" % rule)
        check("TGCATGCA" in gz_text(w / rel2), "%s: trimmed R2 content mismatch" % rule)
        out_has("1.fastq.gz_trimming_report.txt", "100.0%")
        out_has("1_val_1_fastqc.html", "Total Sequences 4")
        c = call("trim_galore")
        tag = _scratch_tag(entry["command"])
        check(tag and tag in c["cwd"], "%s: trim_galore cwd not scratch: %s" % (rule, c["cwd"]))
        check("--paired" in c["argv"] and "--gzip" in c["argv"] and
              _argval(c["argv"], "--cores") == "4" and
              _argval(c["argv"], "--fastqc_args") == "-t 8",
              "%s: trim_galore flags mismatch: %r" % (rule, c["argv"]))
    elif rule.startswith("fastq_qc::seqkit_stats"):
        out_has(".seqkit_stats.tsv", "S1_1\tFASTQ\tDNA\t4\t32")
        c = call("seqkit")
        check(c.get("sub") == "stats" and "--tabular" in c["argv"] and
              "--all" in c["argv"] and _argval(c["argv"], "--threads") == "2",
              "%s: seqkit flags mismatch: %r" % (rule, c["argv"]))
    elif rule == "prepare_genome::gffread_gtf":
        out_has("gtf.gtf", 'gene_id "G1"')
        out_has("gtf.gtf", 'transcript_id "T1"')
        c = call("gffread")
        check("--keep-exon-attrs" in c["argv"] and "-F" in c["argv"] and
              "-T" in c["argv"], "%s: gffread flags mismatch: %r" % (rule, c["argv"]))
    elif rule == "prepare_genome::fa_additional":
        out_has("genome.fa", ">chr1")
        out_has("genome.fa", ">GENE1_t1")
    elif rule == "prepare_genome::gtf_filter_pass":
        out_has("gtf.filtered.gtf", 'gene_id "G1"')
        check((w / "results/reference/gtf.filtered.gtf").read_text() ==
              (w / "results/reference/gtf.gtf").read_text(),
              "%s: passthrough output differs from input" % rule)
    elif rule.startswith("quantification::bam_sort_transcriptome"):
        out_has(".transcriptome.sorted.bam", "SO:coordinate")
        sc = [c for c in read_calls("samtools") if c.get("sub") == "sort"][-1]
        check(_argval(sc["argv"], "--threads") == "6" and
              _argval(sc["argv"], "-T").endswith("S1.transcriptome.sorted"),
              "%s: transcriptome sort args mismatch" % rule)
    elif rule == "quantification::samtools_index_primary_transcriptome":
        out_has(".bai", "BAI-STUB")
        c = [x for x in read_calls("samtools") if x.get("sub") == "index"][-1]
        check(str(w) not in _argval(c["argv"], "-o"), "%s: index not scratch" % rule)
    elif rule == "quantification::tx2gene_pseudo":
        rel = _out_suffix(entry, ".merged.tx2gene.tsv")
        content = txt(rel)
        check(content.splitlines()[0] == "transcript_id\tgene_id\tgene_name",
              "%s: tx2gene header mismatch: %r" % (rule, content.splitlines()[:1]))
        check("T1\tG1\tGENE1" in content and "T2\tG2\tGENE2" in content,
              "%s: tx2gene mapping rows missing: %r" % (rule, content))
        c = call("python", lambda c: c.get("script") == "tx2gene.py")
        check(_argval(c["argv"], "--quant-type") == "salmon",
              "%s: tx2gene quant-type mismatch" % rule)
    elif rule == "quantification::summarizedexperiment_pseudo":
        out_has("gene.SummarizedExperiment.rds",
                "ASSAYS\tcounts,counts_length_scaled,counts_scaled,lengths,tpm")
        out_has("gene.SummarizedExperiment.rds", "MATRIX_COUNT\t5")
        out_has("transcript.SummarizedExperiment.rds", "ASSAYS\tcounts,lengths,tpm")
        out_has("transcript.SummarizedExperiment.rds", "MATRIX_COUNT\t3")
        calls = [c for c in read_calls("Rscript")
                 if c.get("script") == "summarizedexperiment.r"]
        check(len(calls) == 2, "%s: expected 2 Rscript calls, got %d" % (rule, len(calls)))
        check(len(_argval(calls[0]["argv"], "--matrix-files").split()) == 5 and
              _argval(calls[0]["argv"], "--assay-names") ==
              "counts,counts_length_scaled,counts_scaled,lengths,tpm",
              "%s: gene assay order mismatch: %r" % (rule, calls[0]["argv"]))
        check(len(_argval(calls[1]["argv"], "--matrix-files").split()) == 3 and
              _argval(calls[1]["argv"], "--assay-names") == "counts,lengths,tpm",
              "%s: transcript assay order mismatch: %r" % (rule, calls[1]["argv"]))
    elif rule == "quantification::deseq2_qc_pseudo":
        out_has("deseq2.qc.status", "success")
        out_has(".pca.vals_mqc.tsv", "#id: 'salmon_deseq2_pca'")
        out_has(".pca.vals_mqc.tsv", "SALMON DESeq2 PCA plot")
        out_has(".pca.vals_mqc.tsv", "S1\t1.5\t1.1")
        out_has(".sample.dists_mqc.tsv", "#id: 'salmon_deseq2_clustering'")
        out_has(".sample.dists_mqc.tsv", "SALMON DESeq2 sample similarity")
        out_has(".sample.dists_mqc.tsv", "S1\t0")
        out_has("size_factors/deseq2.size_factors.RData", "SIZE_FACTORS")
        check((w / "results/salmon/deseq2_qc/size_factors/S1.txt").read_text() == "0.98\n",
              "%s: per-sample size factor missing" % rule)
        calls = read_calls("Rscript")
        dc = [c for c in calls if c.get("script") == "deseq2_qc.r"]
        check(bool(dc), "%s: deseq2 Rscript call missing" % rule)
        vst = [c.get("vst") for c in calls if "vst" in c]
        check(vst and vst[-1] is True, "%s: expected VST true, got %r" % (rule, vst))
        check(_argval(dc[-1]["argv"], "--cores") == "6" and
              _argval(dc[-1]["argv"], "--outprefix") == "deseq2",
              "%s: deseq2 args mismatch: %r" % (rule, dc[-1]["argv"]))
        check(str(w) not in _argval(dc[-1]["argv"], "--outdir"),
              "%s: deseq2 wrote directly to workflow outdir (not scratch)" % rule)
    elif rule == "multiqc_custom_content":
        out_has("fail_trimmed_samples_mqc.tsv", "S1\t1200")
        out_has("fail_mapped_samples_mqc.tsv", "S1\t95.5")
        out_has("strand_check_summary_mqc.json", '"aligner": "star_salmon"')
        out_has("strand_check_composition_mqc.json", '"strandedness": "unstranded"')
        out_has("nf_core_rnaseq_software_mqc_versions.yml", "oxo-flow:\t0.38.0-stub")
        out_has("name_replacement.txt", "S1_R1\tS1_1")
        out_has("name_replacement.txt", "S1_R2\tS1_2")
        c = call("python", lambda c: c.get("script") == "multiqc_custom_content.py")
        out_dir = _argval(c["argv"], "--out-dir")
        staged_abs = os.path.realpath(os.path.join(str(w), out_dir))
        check(os.path.dirname(staged_abs) == os.path.realpath(str(w / "results")),
              "%s: staged out-dir not a direct child of results: %s" % (rule, out_dir))
        check(_argval(c["argv"], "--engine-version") == "0.38.0-stub",
              "%s: engine version not captured from oxo-flow" % rule)
        check(not list((w / "results").glob(".multiqc_custom_content.*")),
              "%s: staging directory leaked" % rule)


def wanted(rule):
    return (not _RULE_FILTER or rule in _RULE_FILTER or
            rule_short(rule) in _RULE_FILTER)


def targeted_bamqc():
    # Forward/reverse strandedness branches in dupradar and qualimap.
    for key, stride, qstrand in (("forward", "1", "strand-specific-forward"),
                                 ("reverse", "2", "strand-specific-reverse")):
        for rule in ("bam_qc::dupradar", "bam_qc::qualimap_rnaseq"):
            if not wanted(rule):
                continue
            w, entry = prepare_rule_work(rule, key, name=rule_short(rule) + "_" + key + "_branch")
            tm = work_tmpdir(rule_short(rule) + "_" + key + "_branch")
            label = "%s %s strand branch" % (rule, key)
            run_ok(w, entry["command"], label, tm)
            assert_outputs_exist(entry, label, w, allow_empty=allow_empty_outputs(rule, entry))
            if rule == "bam_qc::dupradar":
                env = [c for c in read_calls("Rscript") if "env" in c][-1]["env"]
                check(env.get("STRANDED") == stride,
                      "%s: STRANDED=%r expected %s" % (label, env.get("STRANDED"), stride))
            else:
                c = read_calls("qualimap")[-1]
                check(_argval(c["argv"], "-p") == qstrand,
                      "%s: qualimap -p=%r expected %r" %
                      (label, _argval(c["argv"], "-p"), qstrand))

    # junction_annotation legitimate empty bed and filtered-empty log.
    if wanted("bam_qc::rseqc_junction_annotation"):
        rule = "bam_qc::rseqc_junction_annotation"
        w, entry = prepare_rule_work(rule, "default", name="junction_empty_bed")
        tm = work_tmpdir("junction_empty_bed")
        run_ok(w, entry["command"], "junction empty bed", tm,
               env=mode_env("rseqc", "empty_bed"))
        assert_outputs_exist(entry, "junction empty bed", w,
                             allow_empty=allow_empty_outputs(rule, entry))
        bed = w / _out_suffix(entry, ".junction.bed")
        check(bed.exists() and bed.stat().st_size == 0,
              "junction empty bed: legitimate empty bed rejected/overwritten")
        w, entry = prepare_rule_work(rule, "default", name="junction_filter_only")
        tm = work_tmpdir("junction_filter_only")
        run_ok(w, entry["command"], "junction filtered log", tm,
               env=mode_env("rseqc", "filter_only"))
        log = w / _out_suffix(entry, ".junction_annotation.log")
        check(log.exists() and log.stat().st_size == 0,
              "junction filtered log: empty filtered log not accepted")
        assert_outputs_exist(entry, "junction filtered log", w,
                             allow_empty=allow_empty_outputs(rule, entry))
        w, entry = prepare_rule_work(rule, "default", name="junction_no_outputs")
        tm = work_tmpdir("junction_no_outputs")
        run_fail(w, entry["command"], "junction no outputs", tm,
                 token="produced no junction.xls", env=mode_env("rseqc", "no_outputs"))

    # inner_distance no-pairs early exit must fail closed (no mean table).
    if wanted("bam_qc::rseqc_inner_distance"):
        rule = "bam_qc::rseqc_inner_distance"
        w, entry = prepare_rule_work(rule, "default", name="inner_no_pairs")
        tm = work_tmpdir("inner_no_pairs")
        run_fail(w, entry["command"], "inner_distance no pairs", tm,
                 token="produced no mean output", env=mode_env("rseqc", "no_pairs"))

    # read_duplication/junction_saturation silent-no-output paths fail closed.
    for rule, key, mode, token in (
            ("bam_qc::rseqc_read_duplication", "default", "no_outputs",
             "produced no seq DupRate"),
            ("bam_qc::rseqc_junction_saturation", "default", "no_outputs",
             "produced no plotting script")):
        if not wanted(rule):
            continue
        w, entry = prepare_rule_work(rule, "default", name=rule_short(rule) + "_noout")
        tm = work_tmpdir(rule_short(rule) + "_noout")
        run_fail(w, entry["command"], rule + " silent no outputs", tm,
                 token=token, env=mode_env("rseqc", mode))

    # qualimap stale output directory is an outside symlink: guard must not
    # delete the symlink target.
    if wanted("bam_qc::qualimap_rnaseq"):
        rule = "bam_qc::qualimap_rnaseq"
        w, entry = prepare_rule_work(rule, "default", name="qualimap_own_dir")
        tm = work_tmpdir("qualimap_own_dir")
        outside = TMP / "outside" / "qualimap_dir_target"
        write(outside / "sentinel.txt", "KEEP\n")
        qual_dir = w / "results/star_salmon/qualimap/S1"
        remove_file(qual_dir)
        os.symlink(str(outside), str(qual_dir))
        run_ok(w, entry["command"], "qualimap ownership dir", tm)
        check(outside.joinpath("sentinel.txt").read_text() == "KEEP\n",
              "qualimap ownership: outside dir target modified")
        check(qual_dir.is_dir() and not qual_dir.is_symlink(),
              "qualimap ownership: output dir remains symlink")
        check((qual_dir / "rnaseq_qc_results.txt").is_file(),
              "qualimap ownership: result missing after shape recovery")


def targeted_alignment():
    # UMI grouping-method allowed alternatives and unsupported fail-closed.
    for rule, key in (("alignment::bam_dedup_genome_umitools_primary", "umi_primary"),
                      ("quantification::bam_dedup_transcriptome_umitools_primary",
                       "umi_primary")):
        if not wanted(rule):
            continue
        w, entry = prepare_rule_work(rule, key, name=rule_short(rule) + "_umibranch")
        tm = work_tmpdir(rule_short(rule) + "_umibranch")
        cmd = entry["command"]
        cmd2 = cmd.replace('case "directional" in', 'case "unique" in').replace(
            'UMI_METHOD="directional"', 'UMI_METHOD="unique"')
        check(cmd2 != cmd, "%s: mutation hook for grouping method not found" % rule)
        run_ok(w, cmd2, rule + " umi method unique", tm)
        c = read_calls("umi_tools")[-1]
        check(c.get("method") == "unique", "%s: unique method not passed: %r" % (rule, c))
        w, entry = prepare_rule_work(rule, key, name=rule_short(rule) + "_umibad")
        tm = work_tmpdir(rule_short(rule) + "_umibad")
        cmd = entry["command"]
        cmd_bad = cmd.replace('case "directional" in', 'case "bogus" in').replace(
            'UMI_METHOD="directional"', 'UMI_METHOD="bogus"')
        run_fail(w, cmd_bad, rule + " umi method bogus", tm,
                 token="unsupported umitools_grouping_method")
        # Configurable UMI separator branch.
        w, entry = prepare_rule_work(rule, key, name=rule_short(rule) + "_umisep")
        tm = work_tmpdir(rule_short(rule) + "_umisep")
        cmd = entry["command"]
        old = 'if [ -n "" ]; then UMI_SEP_FLAG="--umi-separator="; fi'
        new = 'if [ -n "_" ]; then UMI_SEP_FLAG="--umi-separator=_"; fi'
        check(old in cmd, "%s: mutation hook for umi separator not found" % rule)
        run_ok(w, cmd.replace(old, new), rule + " umi separator", tm)
        c = read_calls("umi_tools")[-1]
        check(c.get("sep") == "_" and "--umi-separator=_" in c["argv"],
              "%s: separator branch not passed: %r" % (rule, c))

    # clear_rule_output must refuse a path outside results/.
    if wanted("bam_qc::biotype_multiqc"):
        rule = "bam_qc::biotype_multiqc"
        w, entry = prepare_rule_work(rule, "default", name="clear_guard")
        tm = work_tmpdir("clear_guard")
        target = w.parent / "outside_clear_target"
        write(target, "GUARD\n")
        cmd = entry["command"]
        hook = "python scripts/mqc_features_stat.py"
        check(hook in cmd, "clear guard mutation hook missing")
        cmd2 = cmd.replace(hook, 'clear_rule_output "../outside_clear_target"\n' + hook)
        run_fail(w, cmd2, "clear_rule_output outside guard", tm,
                 token="refusing to clear path outside out_dir")
        check(target.read_text() == "GUARD\n",
              "clear_rule_output: outside path was touched")

    # Missing BAM index (second input) is fail-closed for stats/index rules.
    for rule, key in (("alignment::samtools_stats_sorted", "default"),
                      ("alignment::samtools_view_primary", "umi_primary")):
        if not wanted(rule):
            continue
        w, entry = prepare_rule_work(rule, key, name=rule_short(rule) + "_missbai")
        tm = work_tmpdir(rule_short(rule) + "_missbai")
        seed(w / outputs_of(entry)[0], "STALE\n")
        bai = [str(x) for x in entry["inputs_expanded"] if str(x).endswith(".bai")][0]
        remove_file(w / bai)
        run_fail(w, entry["command"], rule + " missing bai", tm,
                 token="input missing or empty")
        check(content_not_stale(w / outputs_of(entry)[0]) is False,
              "%s: stale output cleared before missing-bai guard" % rule)


def targeted_fastq():
    # fq lint reported error must fail closed and clear stale output.
    if wanted("fastq_qc::fq_lint_raw"):
        rule = "fastq_qc::fq_lint_raw"
        w, entry = prepare_rule_work(rule, "default", name="fqlint_linterr")
        tm = work_tmpdir("fqlint_linterr")
        seed(w / outputs_of(entry)[0], "STALE\n")
        run_fail(w, entry["command"], "fq lint error", tm,
                 env=mode_env("fq", "lint_error"))
        check(not (w / outputs_of(entry)[0]).exists(),
              "fq lint error: stale output not cleared")
    # trim_galore empty gz output must fail closed.
    if wanted("fastq_qc::trimgalore"):
        w, entry = prepare_rule_work("fastq_qc::trimgalore", "default",
                                     name="trim_empty_out")
        tm = work_tmpdir("trim_empty_out")
        seed(w / outputs_of(entry)[0], "STALE\n")
        run_fail(w, entry["command"], "trimgalore empty output", tm,
                 env=mode_env("trim_galore", "empty"))
        for p in outputs_of(entry):
            check(not (w / p).exists(),
                  "trimgalore empty output: partial output %s" % p)


def targeted_prepare():
    if wanted("prepare_genome::gffread_gtf"):
        rule = "prepare_genome::gffread_gtf"
        w, entry = prepare_rule_work(rule, "prep_gff_gz", name="gffread_gz_ok")
        tm = work_tmpdir("gffread_gz_ok")
        run_ok(w, entry["command"], "gffread gz branch", tm)
        assert_outputs_exist(entry, "gffread gz branch", w)
        assert_rule_content(rule, w, entry)
        w, entry = prepare_rule_work(rule, "prep_gff_gz", name="gffread_gz_bad")
        tm = work_tmpdir("gffread_gz_bad")
        seed(w / outputs_of(entry)[0], "STALE\n")
        inp = [str(x) for x in entry["inputs_expanded"] if str(x)][0]
        write(w / inp, b"NOT-GZIP\n")
        run_fail(w, entry["command"], "gffread corrupt gzip", tm)
        check(not (w / outputs_of(entry)[0]).exists(),
              "gffread corrupt gzip: stale output not cleared")
    if wanted("prepare_genome::fa_additional"):
        rule = "prepare_genome::fa_additional"
        w, entry = prepare_rule_work(rule, "prep_add_gz", name="fa_add_gz")
        tm = work_tmpdir("fa_add_gz")
        run_ok(w, entry["command"], "fa_additional gz branch", tm)
        assert_outputs_exist(entry, "fa_additional gz branch", w)
        content = (w / _out_suffix(entry, "genome.fa")).read_text()
        check(">chr1" in content and "@S1_1" in content,
              "fa_additional gz: concatenated content missing")


def targeted_quant():
    # Kallisto pseudo alignment paths and quant-type.
    for rule in ("quantification::tx2gene_pseudo",
                 "quantification::summarizedexperiment_pseudo",
                 "quantification::deseq2_qc_pseudo"):
        if not wanted(rule):
            continue
        w, entry = prepare_rule_work(rule, "pseudo_kallisto",
                                     name=rule_short(rule) + "_kallisto")
        tm = work_tmpdir(rule_short(rule) + "_kallisto")
        run_ok(w, entry["command"], rule + " kallisto", tm)
        assert_outputs_exist(entry, rule + " kallisto", w)
        check(all("/kallisto/" in p or p.startswith("results/kallisto/")
                  for p in outputs_of(entry)),
              "%s: kallisto outputs not under results/kallisto" % rule)
        if rule == "quantification::tx2gene_pseudo":
            content = (w / _out_suffix(entry, ".merged.tx2gene.tsv")).read_text()
            check("T1\tG1\tGENE1" in content and "T2\tG2\tGENE2" in content,
                  "tx2gene kallisto mapping missing")
            c = [c for c in read_calls("python") if c.get("script") == "tx2gene.py"][-1]
            check(_argval(c["argv"], "--quant-type") == "kallisto",
                  "tx2gene kallisto quant-type mismatch")
        elif rule == "quantification::summarizedexperiment_pseudo":
            out_has = (w / _out_suffix(entry, "gene.SummarizedExperiment.rds")).read_text()
            check("MATRIX_COUNT\t5" in out_has and
                  "counts,counts_length_scaled,counts_scaled,lengths,tpm" in out_has,
                  "summarizedexperiment kallisto assay content mismatch")
        else:
            pca = (w / _out_suffix(entry, ".pca.vals_mqc.tsv")).read_text()
            check("kallisto_deseq2_pca" in pca and "KALLISTO DESeq2 PCA" in pca,
                  "deseq2 kallisto header substitution missing")
            check((w / "results/kallisto/deseq2_qc/deseq2.qc.status").read_text() == "success\n",
                  "deseq2 kallisto status missing")
    # VST disabled branch in deseq2_qc_pseudo.
    if wanted("quantification::deseq2_qc_pseudo"):
        rule = "quantification::deseq2_qc_pseudo"
        w, entry = prepare_rule_work(rule, "pseudo_salmon_novst", name="deseq2_novst")
        tm = work_tmpdir("deseq2_novst")
        check('if [ "false" = "true" ]; then VST_FLAG="--vst TRUE"' in entry["command"],
              "deseq2 novst command lacks false VST branch")
        run_ok(w, entry["command"], "deseq2 vst false", tm)
        assert_outputs_exist(entry, "deseq2 vst false", w)
        calls = read_calls("Rscript")
        vst = [c.get("vst") for c in calls if "vst" in c]
        check(vst and vst[-1] is False, "deseq2 vst false: expected False, got %r" % vst)
        # OUTDIR shape: stale file cleared and replaced by a directory.
        w, entry = prepare_rule_work(rule, "pseudo_salmon", name="deseq2_shape_file")
        tm = work_tmpdir("deseq2_shape_file")
        outdir = w / "results/salmon/deseq2_qc"
        remove_file(outdir)
        write(outdir, "STALE-FILE\n")
        run_ok(w, entry["command"], "deseq2 stale dir shape file", tm)
        check(outdir.is_dir() and not outdir.is_symlink(),
              "deseq2 shape: OUTDIR file not replaced by dir")
        assert_outputs_exist(entry, "deseq2 shape file", w)
        # OUTDIR symlink to outside directory is unlinked; outside preserved.
        w, entry = prepare_rule_work(rule, "pseudo_salmon", name="deseq2_shape_link")
        tm = work_tmpdir("deseq2_shape_link")
        outside = TMP / "outside" / "deseq2_target"
        write(outside / "keep.txt", "KEEP\n")
        outdir = w / "results/salmon/deseq2_qc"
        remove_file(outdir)
        outdir.parent.mkdir(parents=True, exist_ok=True)
        os.symlink(str(outside), str(outdir))
        run_ok(w, entry["command"], "deseq2 stale dir symlink", tm)
        check(outside.joinpath("keep.txt").read_text() == "KEEP\n",
              "deseq2 shape: outside target modified")
        check(outdir.is_dir() and not outdir.is_symlink(),
              "deseq2 shape: OUTDIR still symlink")
        # Stale size_factors directory contents are cleared and replaced.
        w, entry = prepare_rule_work(rule, "pseudo_salmon", name="deseq2_size_stale")
        tm = work_tmpdir("deseq2_size_stale")
        sf = w / "results/salmon/deseq2_qc/size_factors"
        write(sf / "STALE.txt", "STALE\n")
        seed(sf / "deseq2.size_factors.RData", "STALE\n")
        run_ok(w, entry["command"], "deseq2 stale size_factors", tm)
        check(not (sf / "STALE.txt").exists(),
              "deseq2 stale size_factors: unrelated stale file survived")
        check((sf / "deseq2.size_factors.RData").is_file() and
              "SIZE_FACTORS" in (sf / "deseq2.size_factors.RData").read_text(),
              "deseq2 stale size_factors: RData not replaced")
    # tx2gene missing quantification directory guard.
    if wanted("quantification::tx2gene_pseudo"):
        rule = "quantification::tx2gene_pseudo"
        w, entry = prepare_rule_work(rule, "pseudo_salmon", name="tx2gene_noquant")
        tm = work_tmpdir("tx2gene_noquant")
        seed(w / outputs_of(entry)[0], "STALE\n")
        remove_file(w / "results/salmon/S1")
        out, err = run_fail(w, entry["command"], "tx2gene missing quant dir", tm,
                            token="no sample passed")
        check("quant.sf" in (out + err),
              "tx2gene missing quant dir: diagnostic does not mention quant.sf")
        check(content_not_stale(w / outputs_of(entry)[0]) is False,
              "tx2gene missing quant dir: stale output cleared before guard")


def targeted_main():
    rule = "multiqc_custom_content"
    if not wanted(rule):
        return
    # OUTDIR symlink: outside directory preserved, outputs land in real dir.
    w, entry = prepare_rule_work(rule, "default", name="multiqc_outdir_link")
    tm = work_tmpdir("multiqc_outdir_link")
    outside = TMP / "outside" / "multiqc_target"
    write(outside / "strandedness" / "S1.strandedness.txt", "forward\n")
    write(outside / "keep.txt", "KEEP\n")
    outdir = w / "results/multiqc"
    remove_file(outdir)
    os.symlink(str(outside), str(outdir))
    run_ok(w, entry["command"], "multiqc OUTDIR symlink", tm)
    check(outside.joinpath("keep.txt").read_text() == "KEEP\n",
          "multiqc OUTDIR symlink: outside target modified")
    check(outdir.is_dir() and not outdir.is_symlink(),
          "multiqc OUTDIR symlink: OUTDIR still symlink")
    assert_outputs_exist(entry, "multiqc OUTDIR symlink", w)
    # Required asset guards: missing and empty declared inputs fail closed
    # before clearing stale outputs (use a private copy of assets).
    for bad_asset, make_empty in (("assets/multiqc/multiqc_config.yml", False),
                                  ("assets/multiqc/sample_status_header.txt", True)):
        w, entry = prepare_rule_work(rule, "default",
                                     name="multiqc_asset_" +
                                     os.path.basename(bad_asset))
        tm = work_tmpdir("multiqc_asset_" + os.path.basename(bad_asset))
        remove_file(w / "assets")
        shutil.copytree(str(ROOT / "assets"), str(w / "assets"))
        for p in outputs_of(entry):
            seed(w / p, "STALE\n")
        if make_empty:
            write(w / bad_asset, "")
        else:
            remove_file(w / bad_asset)
        label = "multiqc %s %s" % ("empty" if make_empty else "missing",
                                   os.path.basename(bad_asset))
        run_fail(w, entry["command"], label, tm, token="input missing or empty")
        check(content_not_stale(w / outputs_of(entry)[0]) is False,
              "%s: stale output cleared before asset guard" % label)
    # Staging cleanup on python failure and on missing-one failure.
    for mode, label in (("fail", "multiqc failure staging cleanup"),
                        ("missing_one", "multiqc missing one staging cleanup")):
        w, entry = prepare_rule_work(rule, "default",
                                     name="multiqc_cleanup_" + mode)
        tm = work_tmpdir("multiqc_cleanup_" + mode)
        for p in outputs_of(entry):
            seed(w / p, "STALE\n")
        run_fail(w, entry["command"], label, tm, env=mode_env("python", mode))
        check(not list((w / "results").glob(".multiqc_custom_content.*")),
              "%s: staging directory leaked" % label)
        for p in outputs_of(entry):
            check(not (w / p).exists(),
                  "%s: partial output published: %s" % (label, p))


# Place a tiny helper hook used by targeted_main above.
def remove_file(path):
    p = pathlib.Path(path)
    if p.is_symlink() or p.is_file():
        p.unlink()
    elif p.is_dir():
        shutil.rmtree(str(p))


def main():
    setup_stubs()
    if "static" in SECTIONS or "plan" in SECTIONS:
        prewarm_plans()
    if "static" in SECTIONS:
        section_static()
    if "plan" in SECTIONS:
        section_plan()
    group_map = {
        "bam_qc": "bamqc", "alignment": "alignment", "fastq_qc": "fastq",
        "prepare_genome": "prepare", "quantification": "quant",
    }
    for rule in SELECTED:
        group = "main" if rule == "multiqc_custom_content" else \
            group_map[rule.split("::")[0]]
        if group not in SECTIONS or not wanted(rule):
            continue
        generic_rule_tests(rule)
    if "bamqc" in SECTIONS:
        targeted_bamqc()
    if "alignment" in SECTIONS:
        targeted_alignment()
    if "fastq" in SECTIONS:
        targeted_fastq()
    if "prepare" in SECTIONS:
        targeted_prepare()
    if "quant" in SECTIONS:
        targeted_quant()
    if "main" in SECTIONS:
        targeted_main()
    print("[phase3] rules executed: %d/%d filtered->%d" %
          (len(set(RULE_EXECUTED)), len(SELECTED),
           len([x for x in SELECTED if wanted(x)])))
    print("[phase3] shell runs: %d, failures: %d" %
          (len(SHELL_RUNS), len(FAILURES)))
    if FAILURES:
        sys.exit(1)
    print("phase3 branch tests: all executed checks passed")


if __name__ == "__main__":
    main()
