#!/usr/bin/env python3
"""Executed branch coverage for the STAR+RSEM family (aligner=star_rsem).

Covers, using the rendered production rule shells and deterministic tool stubs
(no network, no conda environments, no real aligner/quantifier binaries):
  * plan/gate matrix: all five `star_align_rsem*` read-source twins are
    mutually exclusive per config; rsem_index / rsem_calculateexpression /
    rsem_calculateexpression_umi / umitools_prepareforrsem / deseq2_qc_rsem
    activate on their supported config combinations;
  * static shell contracts (strict mode, rule-scoped stale clearing, scratch
    traps, exact upstream flags, fail-closed output checks);
  * executed star_align_rsem + _bbsplit/_sortmerna/_bowtie2/_ribodetector
    shells: exact argv/read-source selection, STAR start_rsem flags (no
    star_salmon-only flags), numeric/content outputs, stale rerun cleanup,
    failure/empty/missing/zero-size fail-closed, legitimate empty SJ.out.tab,
    scratch cleanup;
  * executed rsem_index_path_guard + rsem_index build/staging branches
    (missing/file/self/alias/overlap/external, sentinel preservation, stub
    index build success/failure/stale/scratch);
  * executed rsem_calculateexpression + _umi: exact argv, stranding
    (unstranded/reverse/forward/per-sample metadata + config fallback), RSEM
    table numeric assertions, stale/failure/empty/missing fail-closed,
    scratch cleanup;
  * executed umitools_prepareforrsem: exact argv, deterministic content,
    stale/failure/empty/zero/missing fail-closed, scratch cleanup;
  * executed deseq2_qc_rsem: exact Rscript flags/columns, VST on/off, header
    substitution and numeric table content, degenerate header-only outputs
    accepted, stale/rerun cleanup, failure/empty/missing fail-closed, scratch
    cleanup.

STAR_RSEM_ONLY=static,plan,star,index,rsem,umi,deseq2 selects sections (for
mutation cases); STAR_RSEM_FAIL_FAST=1 stops on the first failure.
"""
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import tomllib

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
OXO = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("OXO", "oxo-flow")
TMP = pathlib.Path(tempfile.mkdtemp(prefix="rnaseq-star-rsem-"))
FAILURES = []
FAIL_FAST = os.environ.get("STAR_RSEM_FAIL_FAST") == "1"
_ONLY = {s.strip() for s in os.environ.get("STAR_RSEM_ONLY", "").split(",") if s.strip()}
SECTIONS = _ONLY or {"static", "plan", "star", "index", "rsem", "umi", "deseq2"}


class TestFailure(Exception):
    pass


def check(cond, msg):
    if not cond:
        FAILURES.append(msg)
        print("FAIL:", msg, file=sys.stderr)
        if FAIL_FAST:
            raise TestFailure(msg)


def write(path, text):
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def set_config(text, key, rhs):
    pattern = re.compile(r"(?m)^%s = .*$" % re.escape(key))
    assert pattern.search(text), "config key missing: %s" % key
    return pattern.sub("%s = %s" % (key, rhs), text, count=1)


def make_variant_dir(name):
    d = TMP / name
    for sub in ("modules", "scripts", "envs", "assets"):
        shutil.copytree(ROOT / sub, d / sub)
    (d / "test").mkdir(parents=True, exist_ok=True)
    shutil.copytree(ROOT / "test" / "fixtures", d / "test" / "fixtures")
    return d


def write_variant(d, replacements=None, metadata=None):
    text = (ROOT / "main.oxoflow").read_text()
    for key, rhs in (replacements or {}).items():
        text = set_config(text, key, rhs)
    if metadata is not None:
        needle = 'version = "1.0.0"'
        assert needle in text
        text = text.replace(needle, needle + '\nmetadata_file = "meta.tsv"', 1)
        (d / "meta.tsv").write_text(metadata)
    else:
        meta = d / "meta.tsv"
        if meta.exists():
            meta.unlink()
    (d / "main.oxoflow").write_text(text)


def debug_shells(d):
    p = subprocess.run(
        [OXO, "debug", "main.oxoflow"], cwd=d, capture_output=True,
        text=True, timeout=240,
    )
    if p.returncode != 0:
        raise RuntimeError("debug failed in %s: %s" % (d, (p.stderr + p.stdout)[-1500:]))
    text = p.stdout + "\n" + p.stderr
    lines = text.splitlines()
    shells = {}
    for idx, line in enumerate(lines):
        m = re.match(r"^── Rule: (.+) ──$", line)
        if not m:
            continue
        name = m.group(1)
        j = idx + 1
        while j < len(lines) and not lines[j].startswith("── Rule: "):
            if lines[j].startswith("  Shell (expanded): "):
                out = [lines[j][len("  Shell (expanded): "):]]
                j += 1
                while (j < len(lines) and
                       not lines[j].startswith("  Dependencies:") and
                       not lines[j].startswith("── Rule: ")):
                    out.append(lines[j])
                    j += 1
                while out and out[-1].strip() == "":
                    out.pop()
                shells[name] = "\n".join(out) + "\n"
                break
            j += 1
    return shells


def dry_plan(overrides):
    p = subprocess.run(
        [OXO, "dry-run", "--json", "--samples", "first:1", "main.oxoflow"] + list(overrides),
        cwd=ROOT, capture_output=True, text=True, timeout=360,
    )
    if p.returncode != 0:
        raise RuntimeError("dry-run failed for %s: %s" % (overrides, p.stderr[-1500:]))
    return {x["name"]: x for x in json.loads(p.stdout)["plan"]}


def is_run(by, name):
    return by.get(name, {}).get("status") == "run"


def link_repo_utils(w):
    if not (w / "scripts").exists():
        os.symlink(ROOT / "scripts", w / "scripts")
    if not (w / "assets").exists():
        os.symlink(ROOT / "assets", w / "assets")


def run_shell(w, command, env_extra=None, tmpdir=None, timeout=240):
    script = w / ".run.sh"
    script.write_text(command)
    env = dict(os.environ)
    env["PATH"] = "%s:%s" % (TMP / "bin", env.get("PATH", ""))
    if tmpdir is not None:
        tmpdir = pathlib.Path(tmpdir)
        tmpdir.mkdir(parents=True, exist_ok=True)
        env["TMPDIR"] = str(tmpdir)
    if env_extra:
        env.update(env_extra)
    return subprocess.run(
        ["bash", str(script)], cwd=w, env=env, capture_output=True,
        text=True, timeout=timeout,
    )


def new_work(name):
    w = TMP / ("work_" + name)
    w.mkdir(parents=True, exist_ok=True)
    return w


def new_tmpdir(name):
    d = TMP / ("tmpdir_" + name)
    d.mkdir(parents=True, exist_ok=True)
    return d


def check_tmpdir_empty(d, label):
    entries = sorted(p.name for p in pathlib.Path(d).iterdir())
    check(entries == [], "%s: scratch directory not cleaned (%r)" % (label, entries))


def read_stub_log(path):
    calls = []
    cur = None
    for line in pathlib.Path(path).read_text().splitlines():
        if line == "CALL":
            cur = []
            calls.append(cur)
        elif line.startswith("ARG\t") and cur is not None:
            cur.append(line.split("\t", 1)[1])
        elif line.startswith("ARG") and cur is not None:
            cur.append("")
    return calls[-1] if calls else []


def last_args(path):
    args = read_stub_log(path)
    check(args != [], "stub log empty: %s" % path)
    return args


# ---------------------------------------------------------------------------
# Stubs
# ---------------------------------------------------------------------------
STAR_STUB = r'''#!/usr/bin/env bash
set -euo pipefail
log=${STUB_STAR_LOG:?}
printf 'CALL\n' >> "$log"
for a in "$@"; do printf 'ARG\t%s\n' "$a" >> "$log"; done
mode=${STUB_STAR_MODE:-ok}
prefix=""; r1=""; r2=""; reads=0; prev=""
for a in "$@"; do
  if [ "$prev" = "--outFileNamePrefix" ]; then prefix="$a"; fi
  if [ "$prev" = "--readFilesIn" ]; then r1="$a"; reads=1
  elif [ "$reads" = 1 ]; then r2="$a"; reads=2
  fi
  prev="$a"
done
[ -n "$prefix" ] || { echo "stub STAR: missing --outFileNamePrefix" >&2; exit 2; }
[ -n "$r1" ] && [ -n "$r2" ] || { echo "stub STAR: missing --readFilesIn" >&2; exit 2; }
[ -s "$r1" ] || { echo "stub STAR: missing read1 $r1" >&2; exit 2; }
[ -s "$r2" ] || { echo "stub STAR: missing read2 $r2" >&2; exit 2; }
src1=$(head -n1 "$r1"); src2=$(head -n1 "$r2")
mkdir -p "$(dirname "$prefix")" "${prefix}_STARtmp"
printf 'tmp\n' > "${prefix}_STARtmp/scratch.tmp"
if [ "$mode" = "fail" ]; then
  printf 'partial final log\n' > "${prefix}Log.final.out"
  echo "stub STAR failure diagnostic" >&2
  exit 3
fi
if [ "$mode" = "empty" ]; then exit 0; fi
{
  printf 'Uniquely mapped reads %%\t|\t90.00%%\n'
  printf 'source_r1=%s\n' "$src1"
  printf 'source_r2=%s\n' "$src2"
} > "${prefix}Log.final.out"
printf 'Log.out source=%s\n' "$src1" > "${prefix}Log.out"
printf 'progress\n' > "${prefix}Log.progress.out"
if [ "$mode" = "empty_sj" ]; then
  : > "${prefix}SJ.out.tab"
else
  printf 'chr1\t1\t100\t1\t1\t0\t0\t0\t0\n' > "${prefix}SJ.out.tab"
fi
bam="STUB_BAM r1=${src1} r2=${src2}"
printf '%s\n' "$bam" > "${prefix}Aligned.out.bam"
if [ "$mode" = "missing_tx_bam" ]; then
  :
elif [ "$mode" = "zero_bam" ]; then
  : > "${prefix}Aligned.toTranscriptome.out.bam"
else
  printf '%s\n' "$bam" > "${prefix}Aligned.toTranscriptome.out.bam"
fi
'''

RSEM_STUB = r'''#!/usr/bin/env bash
set -euo pipefail
log=${STUB_RSEM_LOG:?}
printf 'CALL\n' >> "$log"
for a in "$@"; do printf 'ARG\t%s\n' "$a" >> "$log"; done
mode=${STUB_RSEM_MODE:-ok}
args=("$@"); n=${#args[@]}
[ "$n" -ge 3 ] || { echo "stub rsem: too few args" >&2; exit 2; }
prefix=${args[$((n-1))]}; index=${args[$((n-2))]}; input=${args[$((n-3))]}
[ -s "$input" ] || { echo "stub rsem: missing input $input" >&2; exit 2; }
[ -s "${index}.grp" ] || { echo "stub rsem: missing index ${index}.grp" >&2; exit 2; }
tmp=""; prev=""
for a in "$@"; do
  if [ "$prev" = "--temporary-folder" ]; then tmp="$a"; fi
  prev="$a"
done
[ -n "$tmp" ] && [ -d "$tmp" ] || { echo "stub rsem: temporary folder missing" >&2; exit 2; }
printf 'temp\n' > "${tmp}rsem_temp.tmp"
if [ "$mode" = "fail" ]; then
  printf 'partial\n' > "${prefix}.genes.results"
  echo "stub rsem failure diagnostic" >&2
  exit 4
fi
if [ "$mode" = "empty" ]; then exit 0; fi
echo "RSEM stub log input=${input} index=${index}"
printf 'gene_id\ttranscript_id(s)\tlength\teffective_length\texpected_count\tTPM\tFPKM\n' > "${prefix}.genes.results"
printf 'G1\tT1,T2\t1000.00\t900.50\t42.00\t123.45\t10.00\n' >> "${prefix}.genes.results"
printf 'G2\tT3\t500.00\t400.25\t7.00\t20.00\t1.50\n' >> "${prefix}.genes.results"
printf 'transcript_id\tgene_id\tlength\teffective_length\texpected_count\tTPM\tFPKM\tIsoPct\n' > "${prefix}.isoforms.results"
printf 'T1\tG1\t1000.00\t900.50\t30.00\t88.00\t7.00\t71.43\n' >> "${prefix}.isoforms.results"
printf 'T2\tG1\t1000.00\t900.50\t12.00\t35.45\t2.99\t28.57\n' >> "${prefix}.isoforms.results"
printf 'T3\tG2\t500.00\t400.25\t7.00\t20.00\t1.50\t100.00\n' >> "${prefix}.isoforms.results"
sample_token=$(basename "$prefix")
mkdir -p "${prefix}.stat"
printf '0 5 2 7\n4 1 0\n7 3\n0 0\n1 1\n2 2\nInf 2\n' > "${prefix}.stat/${sample_token}.cnt"
printf 'model\n' > "${prefix}.stat/${sample_token}.model"
mkdir -p "${prefix}_rsem_tmp"
printf 'tmp\n' > "${prefix}_rsem_tmp/x"
if [ "$mode" = "no_stat" ]; then
  mv "${prefix}.stat" "${prefix}.stat.absent"
elif [ "$mode" = "no_cnt" ]; then
  find "${prefix}.stat" -name "*.cnt" -delete
elif [ "$mode" = "zero_cnt" ]; then
  : > "${prefix}.stat/${sample_token}.cnt"
elif [ "$mode" = "stat_file" ]; then
  rm -rf "${prefix}.stat"
  printf 'legacy stat file\n' > "${prefix}.stat"
elif [ "$mode" = "zero_genes" ]; then
  : > "${prefix}.genes.results"
elif [ "$mode" = "no_isoforms" ]; then
  mv "${prefix}.isoforms.results" "${prefix}.isoforms.absent"
fi
exit 0
'''

RSEM_PREP_STUB = r'''#!/usr/bin/env bash
set -euo pipefail
log=${STUB_RSEM_PREP_LOG:?}
printf 'CALL\n' >> "$log"
for a in "$@"; do printf 'ARG\t%s\n' "$a" >> "$log"; done
mode=${STUB_RSEM_PREP_MODE:-ok}
args=("$@"); n=${#args[@]}
prefix=${args[$((n-1))]}
dir=$(dirname "$prefix")
[ -d "$dir" ] || { echo "stub rsem-prepare-reference: missing output dir $dir" >&2; exit 2; }
if [ "$mode" = "fail" ]; then
  printf 'partial\n' > "${prefix}.grp"
  echo "stub rsem-prepare-reference failure diagnostic" >&2
  exit 5
fi
if [ "$mode" = "empty" ]; then exit 0; fi
printf 'grp\n' > "${prefix}.grp"
printf 'idx\n' > "${prefix}.idx.fa"
printf 'ti\n' > "${prefix}.ti"
'''

UMI_STUB = r'''#!/usr/bin/env bash
set -euo pipefail
log=${STUB_UMI_LOG:?}
printf 'CALL\n' >> "$log"
for a in "$@"; do printf 'ARG\t%s\n' "$a" >> "$log"; done
mode=${STUB_UMI_MODE:-ok}
[ "${1:-}" = "prepare-for-rsem" ] || { echo "stub umi_tools: unexpected subcommand ${1:-}" >&2; exit 2; }
stdin_path=""; stdout_path=""; log_path=""
for a in "$@"; do
  case "$a" in
    --stdin=*) stdin_path=${a#--stdin=} ;;
    --stdout=*) stdout_path=${a#--stdout=} ;;
    --log=*) log_path=${a#--log=} ;;
  esac
done
[ -n "$stdin_path" ] && [ -s "$stdin_path" ] || { echo "stub umi_tools: missing stdin $stdin_path" >&2; exit 2; }
[ -n "$stdout_path" ] && [ -n "$log_path" ] || { echo "stub umi_tools: missing stdout/log" >&2; exit 2; }
input_line=$(head -n1 "$stdin_path")
if [ "$mode" = "fail" ]; then
  printf 'partial\n' > "$stdout_path"
  echo "stub umi_tools failure diagnostic" > "$log_path"
  exit 6
fi
if [ "$mode" = "empty" ]; then exit 0; fi
printf 'FILTERED_BAM from=%s\n' "$input_line" > "$stdout_path"
printf '# output generated by umi_tools prepare-for-rsem\nsource=%s\n' "$input_line" > "$log_path"
printf 'scratch\n' > "${stdout_path}.umitools.tmp"
if [ "$mode" = "zero_bam" ]; then : > "$stdout_path"; fi
if [ "$mode" = "zero_log" ]; then : > "$log_path"; fi
if [ "$mode" = "missing_log" ]; then mv "$log_path" "${log_path}.absent"; fi
exit 0
'''

RSCRIPT_STUB = r'''#!/usr/bin/env bash
set -euo pipefail
log=${STUB_RSCRIPT_LOG:?}
printf 'CALL\n' >> "$log"
for a in "$@"; do printf 'ARG\t%s\n' "$a" >> "$log"; done
[ "${1:-}" = "scripts/deseq2_qc.r" ] || { echo "stub Rscript: unexpected script ${1:-}" >&2; exit 2; }
shift
count_file=""; outdir=""; outprefix="deseq2"; vst="false"
id_col="1"; count_col="3"; suffix="__UNSET__"; cores=""
while [ "$#" -gt 0 ]; do
  case "$1" in
    --count_file) count_file=$2; shift 2 ;;
    --outdir) outdir=$2; shift 2 ;;
    --outprefix) outprefix=$2; shift 2 ;;
    --cores) cores=$2; shift 2 ;;
    --id_col) id_col=$2; shift 2 ;;
    --count_col) count_col=$2; shift 2 ;;
    --sample_suffix) suffix=$2; shift 2 ;;
    --vst) vst=$2; shift 2 ;;
    *) echo "stub Rscript: unexpected arg $1" >&2; exit 2 ;;
  esac
done
[ -n "$count_file" ] && [ -s "$count_file" ] || { echo "stub Rscript: missing count file" >&2; exit 2; }
[ -n "$outdir" ] && [ -d "$outdir" ] || { echo "stub Rscript: outdir missing" >&2; exit 2; }
[ "$cores" = "6" ] || { echo "stub Rscript: unexpected cores $cores" >&2; exit 2; }
[ "$id_col" = "1" ] || { echo "stub Rscript: unexpected id_col $id_col" >&2; exit 2; }
[ "$count_col" = "3" ] || { echo "stub Rscript: unexpected count_col $count_col" >&2; exit 2; }
[ "$suffix" = "" ] || { echo "stub Rscript: unexpected sample_suffix $suffix" >&2; exit 2; }
mode=${STUB_RSCRIPT_MODE:-ok}
mkdir -p "$outdir/size_factors"
if [ "$mode" = "fail" ]; then
  printf 'partial\n' > "$outdir/deseq2.dds.RData"
  echo "stub Rscript failure diagnostic" >&2
  exit 7
fi
if [ "$mode" = "empty" ]; then exit 0; fi
printf 'dds\n' > "$outdir/$outprefix.dds.RData"
printf 'sample\tPC1\tPC2\nS1\t-1.25\t0.5\nS2\t1.25\t-0.5\n' > "$outdir/$outprefix.pca.vals.txt"
printf '%%PDF-1.4\nstub pdf\n' > "$outdir/$outprefix.plots.pdf"
printf 'sample\tS1\tS2\nS1\t0.00\t2.50\nS2\t2.50\t0.00\n' > "$outdir/$outprefix.sample.dists.txt"
printf 'sf\n' > "$outdir/size_factors/deseq2.size_factors.RData"
printf '0.707107\n' > "$outdir/size_factors/S1.txt"
printf '1.414214\n' > "$outdir/size_factors/S2.txt"
printf 'R version 4.x stub\n' > "$outdir/R_sessionInfo.log"
printf 'ok\treason=none\tsamples=2\tgenes=3\n' > "$outdir/deseq2.qc.status"
printf 'scratch\n' > "$outdir/stub_scratch.tmp"
case "$mode" in
  no_status) mv "$outdir/deseq2.qc.status" "$outdir/deseq2.qc.status.absent" ;;
  zero_status) : > "$outdir/deseq2.qc.status" ;;
  no_session) mv "$outdir/R_sessionInfo.log" "$outdir/R_sessionInfo.log.absent" ;;
  zero_dds) : > "$outdir/$outprefix.dds.RData" ;;
  no_pca) mv "$outdir/$outprefix.pca.vals.txt" "$outdir/$outprefix.pca.vals.txt.absent" ;;
  zero_pca) : > "$outdir/$outprefix.pca.vals.txt" ;;
  no_dists) mv "$outdir/$outprefix.sample.dists.txt" "$outdir/$outprefix.sample.dists.txt.absent" ;;
  zero_dists) : > "$outdir/$outprefix.sample.dists.txt" ;;
  no_sizefactors) mv "$outdir/size_factors/deseq2.size_factors.RData" "$outdir/size_factors/deseq2.size_factors.RData.absent" ;;
  degenerate)
    printf 'sample\tPC1\tPC2\n' > "$outdir/$outprefix.pca.vals.txt"
    printf 'sample\n' > "$outdir/$outprefix.sample.dists.txt"
    printf 'skipped\treason=not_enough_samples_or_genes\tsamples=1\tgenes=1\n' > "$outdir/deseq2.qc.status"
    ;;
esac
exit 0
'''


def install_stubs():
    b = TMP / "bin"
    b.mkdir(parents=True, exist_ok=True)
    for name, text in [
        ("STAR", STAR_STUB),
        ("rsem-calculate-expression", RSEM_STUB),
        ("rsem-prepare-reference", RSEM_PREP_STUB),
        ("umi_tools", UMI_STUB),
        ("Rscript", RSCRIPT_STUB),
    ]:
        p = b / name
        p.write_text(text)
        p.chmod(0o755)


# ---------------------------------------------------------------------------
# Shared fixtures
# ---------------------------------------------------------------------------
STAR_RULES = [
    "alignment::star_align_rsem_samples_S1",
    "alignment::star_align_rsem_bbsplit_samples_S1",
    "alignment::star_align_rsem_sortmerna_samples_S1",
    "alignment::star_align_rsem_bowtie2_samples_S1",
    "alignment::star_align_rsem_ribodetector_samples_S1",
]
STAR_SOURCES = {
    "alignment::star_align_rsem_samples_S1": [
        "results/trimgalore/S1_trimmed_1_val_1.fq.gz",
        "results/trimgalore/S1_trimmed_2_val_2.fq.gz",
    ],
    "alignment::star_align_rsem_bbsplit_samples_S1": [
        "results/bbsplit/S1_primary_1.fastq.gz",
        "results/bbsplit/S1_primary_2.fastq.gz",
    ],
    "alignment::star_align_rsem_sortmerna_samples_S1": [
        "results/sortmerna/S1_1.non_rRNA.fastq.gz",
        "results/sortmerna/S1_2.non_rRNA.fastq.gz",
    ],
    "alignment::star_align_rsem_bowtie2_samples_S1": [
        "results/bowtie2_rrna/S1.bowtie2_filtered_1.fastq.gz",
        "results/bowtie2_rrna/S1.bowtie2_filtered_2.fastq.gz",
    ],
    "alignment::star_align_rsem_ribodetector_samples_S1": [
        "results/ribodetector/S1_1.non_rRNA.fastq.gz",
        "results/ribodetector/S1_2.non_rRNA.fastq.gz",
    ],
}
STAR_INPUT_TEMPLATES = {
    "star_align_rsem": [
        "{config.out_dir}/trimgalore/{sample}_trimmed_1_val_1.fq.gz",
        "{config.out_dir}/trimgalore/{sample}_trimmed_2_val_2.fq.gz",
    ],
    "star_align_rsem_bbsplit": [
        "{config.out_dir}/bbsplit/{sample}_primary_1.fastq.gz",
        "{config.out_dir}/bbsplit/{sample}_primary_2.fastq.gz",
    ],
    "star_align_rsem_sortmerna": [
        "{config.out_dir}/sortmerna/{sample}_1.non_rRNA.fastq.gz",
        "{config.out_dir}/sortmerna/{sample}_2.non_rRNA.fastq.gz",
    ],
    "star_align_rsem_bowtie2": [
        "{config.out_dir}/bowtie2_rrna/{sample}.bowtie2_filtered_1.fastq.gz",
        "{config.out_dir}/bowtie2_rrna/{sample}.bowtie2_filtered_2.fastq.gz",
    ],
    "star_align_rsem_ribodetector": [
        "{config.out_dir}/ribodetector/{sample}_1.non_rRNA.fastq.gz",
        "{config.out_dir}/ribodetector/{sample}_2.non_rRNA.fastq.gz",
    ],
}
STAR_OUTPUT_TEMPLATES = [
    "{config.out_dir}/{config.aligner}/log/{sample}.Log.final.out",
    "{config.out_dir}/{config.aligner}/log/{sample}.Log.out",
    "{config.out_dir}/{config.aligner}/log/{sample}.Log.progress.out",
    "{config.out_dir}/{config.aligner}/log/{sample}.SJ.out.tab",
    "{config.out_dir}/{config.aligner}/{sample}.Aligned.out.bam",
    "{config.out_dir}/{config.aligner}/{sample}.Aligned.toTranscriptome.out.bam",
]
STAR_OUTPUTS = [
    "results/star_rsem/log/S1.Log.final.out",
    "results/star_rsem/log/S1.Log.out",
    "results/star_rsem/log/S1.Log.progress.out",
    "results/star_rsem/log/S1.SJ.out.tab",
    "results/star_rsem/S1.Aligned.out.bam",
    "results/star_rsem/S1.Aligned.toTranscriptome.out.bam",
]


def star_fixture_w(prefix_name):
    w = new_work(prefix_name)
    write(w / "results/reference/star_index/SAindex", "idx\n")
    write(w / "results/reference/gtf.processed.gtf",
          'chr1\tsrc\texon\t1\t4\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n')
    write(w / "logs/trim_gate/S1.pass", "1\n")
    for rule, (p1, p2) in STAR_SOURCES.items():
        tag = rule.split("::")[1].replace("_samples_S1", "")
        write(w / p1, "@%s_1\nACGT\n+\nIIII\n" % tag.upper())
        write(w / p2, "@%s_2\nACGT\n+\nIIII\n" % tag.upper())
    return w


def rsem_fixture_w(name, s1_reads=11, s2_reads=None):
    w = new_work(name)
    write(w / "results/star_rsem/S1.Aligned.toTranscriptome.out.bam",
          "ALIGNED_TRANSCRIPTOME_READS=%d\n" % s1_reads)
    write(w / "results/star_rsem/S1.umi_dedup.transcriptome.filtered.bam",
          "UMI_FILTERED_READS=%d\n" % (7 if s2_reads is None else s2_reads))
    if s2_reads is not None:
        write(w / "results/star_rsem/S2.Aligned.toTranscriptome.out.bam",
              "ALIGNED_TRANSCRIPTOME_READS=%d\n" % s2_reads)
    write(w / "results/reference/rsem_index/genome.grp", "GRP\n")
    write(w / "results/reference/rsem_index/genome.idx.fa", "IDX\n")
    write(w / "logs/trim_gate/S1.pass", "1\n")
    write(w / "logs/trim_gate/S2.pass", "1\n")
    write(w / "logs/mapped_gate/S1.pass", "1\n")
    write(w / "logs/mapped_gate/S2.pass", "1\n")
    link_repo_utils(w)
    return w


RSEM_GENES = (
    "gene_id\ttranscript_id(s)\tlength\teffective_length\texpected_count\tTPM\tFPKM\n"
    "G1\tT1,T2\t1000.00\t900.50\t42.00\t123.45\t10.00\n"
    "G2\tT3\t500.00\t400.25\t7.00\t20.00\t1.50\n"
)
RSEM_ISOFORMS = (
    "transcript_id\tgene_id\tlength\teffective_length\texpected_count\tTPM\tFPKM\tIsoPct\n"
    "T1\tG1\t1000.00\t900.50\t30.00\t88.00\t7.00\t71.43\n"
    "T2\tG1\t1000.00\t900.50\t12.00\t35.45\t2.99\t28.57\n"
    "T3\tG2\t500.00\t400.25\t7.00\t20.00\t1.50\t100.00\n"
)
RSEM_CNT = "0 5 2 7\n4 1 0\n7 3\n0 0\n1 1\n2 2\nInf 2\n"
RSEM_MODEL = "model\n"


def seed_stale_rsem_outputs(w):
    """Seed every declared RSEM output, including a real .stat/ directory."""
    write(w / "results/star_rsem/S1.genes.results", "STALE\n")
    write(w / "results/star_rsem/S1.isoforms.results", "STALE\n")
    write(w / "results/star_rsem/log/S1.log", "STALE\n")
    stat = w / "results/star_rsem/S1.stat"
    stat.mkdir(parents=True, exist_ok=True)
    (stat / "S1.cnt").write_text("STALE_CNT\n")
    (stat / "S1.model").write_text("STALE_MODEL\n")
    (stat / "STALE_ONLY.txt").write_text("STALE_EXTRA\n")


# ---------------------------------------------------------------------------
# 1. Static contract
# ---------------------------------------------------------------------------
def static_section():
    rules = {}
    for path in [ROOT / "main.oxoflow"] + sorted((ROOT / "modules").glob("*.oxoflow")):
        for rule in tomllib.loads(path.read_text()).get("rules", []):
            rules[rule["name"]] = rule
    marker_gate = ("regex_extract('logs/trim_gate/{sample}.pass', '([01])', 1) == 1")
    star_expected_when = {
        "star_align_rsem":
            "(config.aligner == 'star_rsem' && !config.skip_alignment && config.skip_bbsplit && !config.remove_ribo_rna) && (%s)" % marker_gate,
        "star_align_rsem_bbsplit":
            "(config.aligner == 'star_rsem' && !config.skip_alignment && !config.skip_bbsplit && !config.remove_ribo_rna) && (%s)" % marker_gate,
        "star_align_rsem_sortmerna":
            "(config.aligner == 'star_rsem' && !config.skip_alignment && config.remove_ribo_rna && config.ribo_removal_tool == 'sortmerna') && (%s)" % marker_gate,
        "star_align_rsem_bowtie2":
            "(config.aligner == 'star_rsem' && !config.skip_alignment && config.remove_ribo_rna && config.ribo_removal_tool == 'bowtie2') && (%s)" % marker_gate,
        "star_align_rsem_ribodetector":
            "(config.aligner == 'star_rsem' && !config.skip_alignment && config.remove_ribo_rna && config.ribo_removal_tool == 'ribodetector') && (%s)" % marker_gate,
    }
    required_flags = [
        "--genomeDir {input[2]}",
        "--readFilesIn {input[0]} {input[1]}",
        "--runThreadN {effective_threads}",
        '--outFileNamePrefix "$SCRATCH/{sample}."',
        "--sjdbGTFfile {input[3]}",
        "--outSAMattrRGline 'ID:{sample}' 'SM:{sample}'",
        "--quantMode TranscriptomeSAM",
        "--outSAMtype BAM Unsorted",
        "--outSAMattributes NH HI AS NM MD",
        "--readFilesCommand zcat",
        "--outSAMunmapped Within",
        "--outFilterType BySJout",
        "--outFilterMultimapNmax 20",
        "--outFilterMismatchNmax 999",
        "--outFilterMismatchNoverLmax 0.04",
        "--alignIntronMin 20",
        "--alignIntronMax 1000000",
        "--alignMatesGapMax 1000000",
        "--alignSJoverhangMin 8",
        "--alignSJDBoverhangMin 1",
        "--sjdbScore 1",
        "--limitBAMsortRAM $(( {effective_memory_mb} * 1000000 ))",
    ]
    for rule_name, when in star_expected_when.items():
        r = rules[rule_name]
        sh = r["shell"]
        check(r["when"] == when, "%s when gate changed: %r" % (rule_name, r["when"]))
        for tok in ("set -euo pipefail", 'mktemp -d "${TMPDIR:-/tmp}/star_rsem.{sample}.XXXXXX"',
                    "trap 'rm -rf \"$SCRATCH\"' EXIT",
                    'rm -f "$LOGDIR/{sample}.Log.final.out"',
                    '[ -f "$SCRATCH/$f" ]',
                    '[ -s "$SCRATCH/$f" ]'):
            check(tok in sh, "%s shell missing %r" % (rule_name, tok))
        for flag in required_flags:
            check(flag in sh, "%s shell missing STAR flag %r" % (rule_name, flag))
        for bad in ("--twopassMode", "--runRNGseed", "--outSAMstrandField",
                    "--quantTranscriptomeSAMoutput"):
            check(bad not in sh, "%s shell unexpectedly has star_salmon flag %s" % (rule_name, bad))
        inputs = r["input"]
        check(inputs[:2] == STAR_INPUT_TEMPLATES[rule_name],
              "%s read-source inputs wrong: %r" % (rule_name, inputs[:2]))
        check(r["output"] == STAR_OUTPUT_TEMPLATES,
              "%s outputs wrong: %r" % (rule_name, r["output"]))

    guard = rules["rsem_index_path_guard"]
    check("output" not in guard, "rsem_index_path_guard must be output-less")
    check(guard["when"] == "config.aligner == 'star_rsem' && !config.skip_alignment && config.rsem_index != ''",
          "rsem_index_path_guard when gate unexpected: %r" % guard["when"])
    for tok in ("set -euo pipefail", "python3 scripts/check_staging_paths.py",
                '--source "{config.rsem_index}"',
                '--target "{config.out_dir}/reference/rsem_index"',
                "--kind dir", "--label config.rsem_index"):
        check(tok in guard["shell"], "rsem_index_path_guard shell missing %r" % tok)
    rsem_idx = rules["rsem_index"]
    check("rsem_index_path_guard" in rsem_idx.get("depends_on", []),
          "rsem_index must depend on rsem_index_path_guard")
    for tok in ("set -euo pipefail", ". scripts/stage_path_canonical.sh",
                'mktemp -d "${TMPDIR:-/tmp}/rsem_index.XXXXXX"',
                "trap 'rm -rf \"$SCRATCH\"' EXIT",
                "rm -rf {config.out_dir}/reference/rsem_index",
                'rsem-prepare-reference --gtf {input[1]} --num-threads 12 {input[0]} "$SCRATCH/rsem/genome"',
                'ls -A "$SCRATCH/rsem"'):
        check(tok in rsem_idx["shell"], "rsem_index shell missing %r" % tok)

    rsem_base = rules["rsem_calculateexpression"]
    rsem_umi = rules["rsem_calculateexpression_umi"]
    check(rsem_base["when"] ==
          "(config.aligner == 'star_rsem' && !config.skip_alignment && !config.with_umi) && (%s) && (%s)" % (marker_gate, marker_gate.replace("trim_gate", "mapped_gate")),
          "rsem_calculateexpression when gate unexpected: %r" % rsem_base["when"])
    check(rsem_umi["when"] ==
          "(config.aligner == 'star_rsem' && !config.skip_alignment && config.with_umi) && (%s) && (%s)" % (marker_gate, marker_gate.replace("trim_gate", "mapped_gate")),
          "rsem_calculateexpression_umi when gate unexpected: %r" % rsem_umi["when"])
    check(rsem_base["input"][0] ==
          "{config.out_dir}/{config.aligner}/{sample}.Aligned.toTranscriptome.out.bam",
          "rsem_calculateexpression input wrong: %r" % rsem_base["input"])
    check(rsem_umi["input"][0] ==
          "{config.out_dir}/{config.aligner}/{sample}.umi_dedup.transcriptome.filtered.bam",
          "rsem_calculateexpression_umi input wrong: %r" % rsem_umi["input"])
    for rname, r in (("rsem_calculateexpression", rsem_base),
                     ("rsem_calculateexpression_umi", rsem_umi)):
        sh = r["shell"]
        for tok in ("set -euo pipefail", ". scripts/stage_path_canonical.sh",
                    'mktemp -d "${TMPDIR:-/tmp}/rsem.{sample}.XXXXXX"',
                    "trap 'rm -rf \"$SCRATCH\"' EXIT",
                    'STAT_OUT="$OUTDIR/{sample}.stat"',
                    'stage_canonical "$STAT_OUT"',
                    'for protected_input in {input[0]} {input[1]}; do',
                    'INPUT_ABS=$(stage_canonical "$protected_input")',
                    'ERROR: RSEM input lies inside stale output path',
                    'if [ -L "$STAT_OUT" ]; then',
                    'elif [ -d "$STAT_OUT" ]; then',
                    'rm -rf "$STAT_OUT"',
                    'rm -f "$OUTDIR/{sample}.genes.results"',
                    "[ -n \"$INDEX\" ]",
                    "--num-threads 12",
                    '--temporary-folder "$SCRATCH/"',
                    "--alignments",
                    "$STRAND",
                    "--paired-end",
                    "--estimate-rspd",
                    "--no-bam-output",
                    '"$SCRATCH/{sample}" > "$SCRATCH/{sample}.log" 2>&1',
                    'for f in {sample}.genes.results {sample}.isoforms.results {sample}.log; do',
                    '[ -s "$SCRATCH/$f" ]',
                    '[ -d "$SCRATCH/{sample}.stat" ]',
                    '[ -s "$SCRATCH/{sample}.stat/{sample}.cnt" ]'):
            check(tok in sh, "%s shell missing %r" % (rname, tok))
        check('rm -f "$OUTDIR/{sample}.stat"' not in sh,
              "%s still uses rm -f on the .stat directory path" % rname)

    umi = rules["umitools_prepareforrsem"]
    check(umi["when"] ==
          "(config.with_umi && !config.skip_alignment && (config.aligner == 'star_salmon' || config.aligner == 'star_rsem' || config.aligner == 'bowtie2_salmon')) && (%s) && (%s)" % (marker_gate, marker_gate.replace("trim_gate", "mapped_gate")),
          "umitools_prepareforrsem when gate unexpected: %r" % umi["when"])
    for tok in ("set -euo pipefail",
                'mktemp -d "${TMPDIR:-/tmp}/umitools_prepareforrsem.{sample}.XXXXXX"',
                "trap 'rm -rf \"$SCRATCH\"' EXIT",
                'rm -f "$OUTDIR/{sample}.umi_dedup.transcriptome.filtered.bam"',
                'umi_tools prepare-for-rsem --stdin={input[0]} --stdout="$SCRATCH/{sample}.umi_dedup.transcriptome.filtered.bam" --log="$SCRATCH/{sample}.umi_dedup.transcriptome.filtered.prepare_for_rsem.log"',
                '[ -s "$SCRATCH/$f" ]'):
        check(tok in umi["shell"], "umitools_prepareforrsem shell missing %r" % tok)

    dq = rules["deseq2_qc_rsem"]
    check(dq["when"] ==
          "config.aligner == 'star_rsem' && !config.skip_alignment && !config.skip_qc && !config.skip_deseq2_qc && !config.skip_quantification_merge",
          "deseq2_qc_rsem when gate unexpected: %r" % dq["when"])
    check("aligner == 'star_rsem'" not in rules["deseq2_qc"]["when"],
          "deseq2_qc unexpectedly gates on star_rsem")
    for tok in ("set -euo pipefail", 'mktemp -d "${TMPDIR:-/tmp}/deseq2_qc.XXXXXX"',
                "trap 'rm -rf \"$SCRATCH\"' EXIT",
                'rm -f "$OUTDIR/deseq2.dds.RData"',
                'rm -rf "$OUTDIR/size_factors"',
                "--count_file {input[0]}",
                "--cores 6",
                "--outprefix deseq2",
                "--id_col 1",
                "--sample_suffix ''",
                "--count_col 3",
                '$VST_FLAG',
                'if [ "{config.deseq2_vst}" = "true" ]; then',
                'VST_FLAG="--vst TRUE"',
                "ERROR: deseq2_qc.r output missing or empty",
                's/deseq2_pca/{config.aligner}_deseq2_pca/g',
                's/DESeq2 PCA/STAR_RSEM DESeq2 PCA/g',
                's/deseq2_clustering/{config.aligner}_deseq2_clustering/g',
                's/DESeq2 sample/STAR_RSEM DESeq2 sample/g',
                'rm -rf {config.out_dir}/{config.aligner}/deseq2_qc/size_factors'):
        check(tok in dq["shell"], "deseq2_qc_rsem shell missing %r" % tok)
    print("  STAR+RSEM static shell/gate contracts PASS")


# ---------------------------------------------------------------------------
# 2. Plan / gate matrix
# ---------------------------------------------------------------------------
def plan_section():
    configs = [
        (["aligner=star_rsem"], "alignment::star_align_rsem_samples_S1"),
        (["aligner=star_rsem", "skip_bbsplit=false"],
         "alignment::star_align_rsem_bbsplit_samples_S1"),
        (["aligner=star_rsem", "remove_ribo_rna=true", "ribo_removal_tool=sortmerna"],
         "alignment::star_align_rsem_sortmerna_samples_S1"),
        (["aligner=star_rsem", "remove_ribo_rna=true", "ribo_removal_tool=bowtie2"],
         "alignment::star_align_rsem_bowtie2_samples_S1"),
        (["aligner=star_rsem", "remove_ribo_rna=true", "ribo_removal_tool=ribodetector"],
         "alignment::star_align_rsem_ribodetector_samples_S1"),
    ]
    for overrides, expected in configs:
        by = dry_plan(overrides)
        active = {name for name in STAR_RULES if is_run(by, name)}
        check(active == {expected},
              "plan %s: active star_align_rsem twins %r, expected only %s"
              % (overrides, sorted(active), expected))
        cmd = by.get(expected, {}).get("command", "")
        src = STAR_SOURCES[expected]
        check(("--readFilesIn %s %s" % (src[0], src[1])) in cmd,
              "plan %s: %s command does not use its filtered read source" % (overrides, expected))
        for rule in ("quantification::rsem_index",
                     "quantification::rsem_calculateexpression_samples_S1",
                     "quantification::deseq2_qc_rsem",
                     "quantification::tx2gene_rsem",
                     "quantification::tximport_rsem",
                     "quantification::rsem_merge_counts",
                     "quantification::summarizedexperiment_rsem"):
            check(is_run(by, rule), "plan %s: expected %s to run" % (overrides, rule))
        check(not is_run(by, "quantification::deseq2_qc"),
              "plan %s: star_salmon deseq2_qc unexpectedly runs" % overrides)
        check(not is_run(by, "quantification::rsem_index_path_guard"),
              "plan %s: rsem_index_path_guard runs with empty rsem_index" % overrides)
        check(not is_run(by, "quantification::rsem_calculateexpression_umi_samples_S1"),
              "plan %s: umi RSEM quantification unexpectedly runs without with_umi" % overrides)
        check(not is_run(by, "quantification::umitools_prepareforrsem_samples_S1"),
              "plan %s: umitools_prepareforrsem unexpectedly runs without with_umi" % overrides)
        print("  plan %s: only %s active among STAR+RSEM read-source twins PASS"
              % (" ".join(overrides), expected.split("::")[1]))

    by = dry_plan(["aligner=star_rsem", "with_umi=true"])
    check(is_run(by, "alignment::star_align_rsem_samples_S1"),
          "plan with_umi: star_align_rsem not run")
    check(is_run(by, "quantification::umitools_prepareforrsem_samples_S1"),
          "plan with_umi: umitools_prepareforrsem not run")
    check(is_run(by, "quantification::rsem_calculateexpression_umi_samples_S1"),
          "plan with_umi: rsem_calculateexpression_umi not run")
    check(not is_run(by, "quantification::rsem_calculateexpression_samples_S1"),
          "plan with_umi: non-UMI rsem_calculateexpression unexpectedly runs")
    check(is_run(by, "quantification::deseq2_qc_rsem"),
          "plan with_umi: deseq2_qc_rsem not run")
    print("  plan with_umi=true: UMI prepare + _umi RSEM active, base RSEM skipped PASS")

    # User-supplied rsem_index: guard and the staging branch of rsem_index must
    # run, and the downstream RSEM/DESeq2 chain must still plan.
    by = dry_plan(["aligner=star_rsem", "rsem_index=test/fixtures/reference"])
    check(is_run(by, "quantification::rsem_index_path_guard"),
          "plan rsem_index=user: rsem_index_path_guard not run")
    check(is_run(by, "quantification::rsem_index"),
          "plan rsem_index=user: rsem_index staging rule not run")
    check(is_run(by, "quantification::rsem_calculateexpression_samples_S1"),
          "plan rsem_index=user: rsem_calculateexpression not run")
    check(is_run(by, "quantification::deseq2_qc_rsem"),
          "plan rsem_index=user: deseq2_qc_rsem not run")
    guard_cmd = by.get("quantification::rsem_index_path_guard", {}).get("command", "")
    check("check_staging_paths.py" in guard_cmd
          and "test/fixtures/reference" in guard_cmd
          and "--kind dir" in guard_cmd,
          "plan rsem_index=user: guard command does not target user path: %r" % guard_cmd)
    stage_cmd = by.get("quantification::rsem_index", {}).get("command", "")
    check("stage_path_canonical.sh" in stage_cmd
          and "test/fixtures/reference" in stage_cmd,
          "plan rsem_index=user: rsem_index does not stage user path: %r" % stage_cmd)
    print("  plan rsem_index=user: guard+staging active, RSEM chain active PASS")


# ---------------------------------------------------------------------------
# 3. STAR read-source variants executed
# ---------------------------------------------------------------------------
def expected_star_args(inputs, prefix, threads, ram):
    return [
        "--genomeDir", "results/reference/star_index",
        "--readFilesIn", inputs[0], inputs[1],
        "--runThreadN", threads,
        "--outFileNamePrefix", prefix,
        "--sjdbGTFfile", "results/reference/gtf.processed.gtf",
        "--outSAMattrRGline", "ID:S1", "SM:S1",
        "--quantMode", "TranscriptomeSAM",
        "--outSAMtype", "BAM", "Unsorted",
        "--outSAMattributes", "NH", "HI", "AS", "NM", "MD",
        "--readFilesCommand", "zcat",
        "--outSAMunmapped", "Within",
        "--outFilterType", "BySJout",
        "--outFilterMultimapNmax", "20",
        "--outFilterMismatchNmax", "999",
        "--outFilterMismatchNoverLmax", "0.04",
        "--alignIntronMin", "20",
        "--alignIntronMax", "1000000",
        "--alignMatesGapMax", "1000000",
        "--alignSJoverhangMin", "8",
        "--alignSJDBoverhangMin", "1",
        "--sjdbScore", "1",
        "--limitBAMsortRAM", ram,
    ]


def star_section():
    variant = make_variant_dir("var_star_rsem")
    write_variant(variant, {"aligner": '"star_rsem"'})
    shells = debug_shells(variant)
    base_argv_tail = None
    for rule in STAR_RULES:
        name = rule
        check(name in shells, "debug output missing rule %s" % name)
        if name not in shells:
            continue
        w = star_fixture_w("star_ok_" + name.split("::")[1])
        tmpdir = new_tmpdir("star_ok_" + name.split("::")[1])
        log = TMP / ("star_%s.log" % name.split("::")[1])
        log.write_text("")
        # stale outputs from an earlier run must be removed/replaced
        for out in STAR_OUTPUTS:
            write(w / out, "STALE\n")
        p = run_shell(w, shells[name], {"STUB_STAR_LOG": str(log)}, tmpdir=tmpdir)
        check(p.returncode == 0, "%s ok run failed: %s" % (name, (p.stdout + p.stderr)[-1200:]))
        args = last_args(log)
        src = STAR_SOURCES[name]
        check(len(args) >= 4, "%s stub did not log STAR argv" % name)
        # exact flags, with only thread count / output prefix / RAM dynamic
        if args:
            try:
                ti = args.index("--runThreadN")
                threads = args[ti + 1]
                check(threads.isdigit() and int(threads) >= 1,
                      "%s invalid --runThreadN %r" % (name, threads))
                pi = args.index("--outFileNamePrefix")
                prefix = args[pi + 1]
                check(prefix.startswith(str(tmpdir) + "/star_rsem.S1.")
                      and prefix.endswith("/S1."),
                      "%s STAR prefix not in private scratch: %r" % (name, prefix))
                ri = args.index("--limitBAMsortRAM")
                ram = args[ri + 1]
                check(ram.isdigit() and int(ram) > 0 and int(ram) % 1000000 == 0,
                      "%s invalid --limitBAMsortRAM %r" % (name, ram))
                exp = expected_star_args(src, prefix, threads, ram)
                check(args == exp,
                      "%s STAR argv mismatch\ngot: %r\nexp: %r" % (name, args, exp))
                # compare twin flags against base run (ignoring read-source/prefix/RAM/threads)
                tail = []
                ai = 0
                while ai < len(args):
                    if args[ai] in ("--runThreadN", "--outFileNamePrefix",
                                    "--limitBAMsortRAM"):
                        tail.append(args[ai]); tail.append("<DYNAMIC>"); ai += 2
                    elif args[ai] == "--readFilesIn":
                        tail.append(args[ai]); tail.append("<R1>"); tail.append("<R2>"); ai += 3
                    else:
                        tail.append(args[ai]); ai += 1
                if base_argv_tail is None:
                    base_argv_tail = tail
                else:
                    check(tail == base_argv_tail,
                          "%s STAR flag tail differs from base star_align_rsem" % name)
            except ValueError as exc:
                check(False, "%s argv missing expected flag: %s (%r)" % (name, exc, args))
        tag1 = ("@" + name.split("::")[1].replace("_samples_S1", "").upper() + "_1")
        tag2 = ("@" + name.split("::")[1].replace("_samples_S1", "").upper() + "_2")
        final = (w / "results/star_rsem/log/S1.Log.final.out").read_text()
        check("90.00%" in final and ("source_r1=" + tag1) in final
              and ("source_r2=" + tag2) in final,
              "%s Log.final.out content wrong: %r" % (name, final))
        check((w / "results/star_rsem/log/S1.Log.out").read_text() ==
              "Log.out source=%s\n" % tag1, "%s Log.out content wrong" % name)
        check((w / "results/star_rsem/log/S1.Log.progress.out").read_text() == "progress\n",
              "%s Log.progress.out content wrong" % name)
        check((w / "results/star_rsem/log/S1.SJ.out.tab").read_text() ==
              "chr1\t1\t100\t1\t1\t0\t0\t0\t0\n", "%s SJ.out.tab content wrong" % name)
        bam_exp = "STUB_BAM r1=%s r2=%s\n" % (tag1, tag2)
        check((w / "results/star_rsem/S1.Aligned.out.bam").read_text() == bam_exp,
              "%s Aligned.out.bam content wrong" % name)
        check((w / "results/star_rsem/S1.Aligned.toTranscriptome.out.bam").read_text() == bam_exp,
              "%s Aligned.toTranscriptome.out.bam content wrong" % name)
        for out in STAR_OUTPUTS:
            check((w / out).exists(), "%s missing output %s" % (name, out))
        check(not any(p.name.startswith(("S1.", "STAR")) for p in w.iterdir()),
              "%s left cwd outputs: %r" % (name, sorted(p.name for p in w.iterdir())))
        check_tmpdir_empty(tmpdir, "%s ok" % name)
        print("  executed %s: argv/read-source/content/stale/scratch PASS" % name)

    # legitimate empty SJ.out.tab must NOT be rejected
    name = STAR_RULES[0]
    w = star_fixture_w("star_empty_sj")
    tmpdir = new_tmpdir("star_empty_sj")
    log = TMP / "star_empty_sj.log"
    log.write_text("")
    p = run_shell(w, shells[name], {"STUB_STAR_LOG": str(log),
                                    "STUB_STAR_MODE": "empty_sj"}, tmpdir=tmpdir)
    check(p.returncode == 0, "STAR legitimate empty SJ.out.tab was rejected: %s"
          % (p.stdout + p.stderr)[-1000:])
    sj = w / "results/star_rsem/log/S1.SJ.out.tab"
    check(sj.exists() and sj.stat().st_size == 0, "empty SJ.out.tab not published as empty")
    check_tmpdir_empty(tmpdir, "STAR empty_sj")
    print("  STAR legitimate empty SJ.out.tab accepted PASS")

    # failure injection + stale clearing + fail-closed output validation + scratch cleanup
    for mode in ("fail", "empty", "missing_tx_bam", "zero_bam"):
        w = star_fixture_w("star_fail_" + mode)
        tmpdir = new_tmpdir("star_fail_" + mode)
        log = TMP / ("star_fail_%s.log" % mode)
        log.write_text("")
        for out in STAR_OUTPUTS:
            write(w / out, "STALE\n")
        p = run_shell(w, shells[name], {"STUB_STAR_LOG": str(log),
                                        "STUB_STAR_MODE": mode}, tmpdir=tmpdir)
        check(p.returncode != 0, "STAR mode=%s unexpectedly succeeded" % mode)
        for out in STAR_OUTPUTS:
            check(not (w / out).exists(),
                  "STAR mode=%s left stale/partial target output %s" % (mode, out))
        err = p.stdout + p.stderr
        if mode == "fail":
            check("stub STAR failure diagnostic" in err,
                  "STAR failure diagnostic not surfaced")
        elif mode == "empty":
            check("STAR did not produce output" in err,
                  "STAR empty-mode missing-output error absent: %r" % err[-800:])
        elif mode == "missing_tx_bam":
            check("STAR did not produce output" in err and "Aligned.toTranscriptome.out.bam" in err,
                  "STAR missing-bam error absent: %r" % err[-800:])
        elif mode == "zero_bam":
            check("STAR produced empty output" in err and "Aligned.toTranscriptome.out.bam" in err,
                  "STAR zero-bam error absent: %r" % err[-800:])
        check(not any(p.name.startswith(("S1.", "STAR")) for p in w.iterdir()),
              "STAR mode=%s left cwd debris" % mode)
        check_tmpdir_empty(tmpdir, "STAR %s" % mode)
        print("  STAR mode=%s: fail-closed + stale cleanup + scratch cleanup PASS" % mode)


# ---------------------------------------------------------------------------
# 4. rsem_index_path_guard + rsem_index
# ---------------------------------------------------------------------------
RSEM_IDX_SCENARIOS = [
    ("missing", "missing_rsem", False, "not a populated directory"),
    ("file", "not_a_dir", False, "not a populated directory"),
    ("self", "results/reference/rsem_index", True, None),
    ("alias", "alias_rsem", True, None),
    ("parent_overlap", "results/reference", False, "overlap"),
    ("child_overlap", "results/reference/rsem_index/nested_supplied", False,
     "overlap"),
    ("external", None, True, None),
]


def index_section():
    variant = make_variant_dir("var_rsem_index")
    # Build branch (rsem_index empty): stub rsem-prepare-reference.
    write_variant(variant, {"aligner": '"star_rsem"'})
    shells = debug_shells(variant)
    build_shell = shells["quantification::rsem_index"]
    for label, mode, expect_rc0, err_tok in [
        ("ok", "ok", True, None),
        ("fail", "fail", False, "stub rsem-prepare-reference failure diagnostic"),
        ("empty", "empty", False, "produced no index files"),
    ]:
        w = new_work("idx_build_" + label)
        write(w / "results/reference/genome.fa", ">chr1\nACGT\n")
        write(w / "results/reference/gtf.processed.gtf",
              'chr1\tsrc\texon\t1\t4\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n')
        write(w / "results/reference/rsem_index/OLD_STALE", "stale\n")
        link_repo_utils(w)
        tmpdir = new_tmpdir("idx_build_" + label)
        log = TMP / ("idx_build_%s.log" % label)
        log.write_text("")
        p = run_shell(w, build_shell,
                      {"STUB_RSEM_PREP_LOG": str(log),
                       "STUB_RSEM_PREP_MODE": mode}, tmpdir=tmpdir)
        if expect_rc0:
            check(p.returncode == 0, "rsem_index build ok failed: %s"
                  % (p.stdout + p.stderr)[-1200:])
            args = last_args(log)
            check(len(args) >= 6 and args[:4] ==
                  ["--gtf", "results/reference/gtf.processed.gtf", "--num-threads", "12"]
                  and args[4] == "results/reference/genome.fa",
                  "rsem_index build argv wrong: %r" % args)
            check(args[5].startswith(str(tmpdir) + "/rsem_index.")
                  and args[5].endswith("/rsem/genome"),
                  "rsem_index build prefix not in scratch: %r" % args[5])
            out = w / "results/reference/rsem_index"
            check(out.is_dir() and not out.is_symlink(), "rsem_index build output not a dir")
            for fn, content in (("genome.grp", "grp\n"),
                                ("genome.idx.fa", "idx\n"),
                                ("genome.ti", "ti\n")):
                fp = out / fn
                check(fp.is_file() and fp.read_text() == content,
                      "rsem_index build output %s missing/wrong" % fn)
            check(not (out / "OLD_STALE").exists(), "rsem_index stale output survived rebuild")
            check(not (w / "rsem").exists(), "rsem_index left fixed cwd rsem dir")
            check_tmpdir_empty(tmpdir, "rsem_index build " + label)
        else:
            check(p.returncode != 0, "rsem_index build mode=%s unexpectedly succeeded" % mode)
            out = w / "results/reference/rsem_index"
            check(not out.exists(), "rsem_index build mode=%s left stale/partial output" % mode)
            check(err_tok in (p.stdout + p.stderr),
                  "rsem_index build mode=%s error %r missing: %r"
                  % (mode, err_tok, (p.stdout + p.stderr)[-800:]))
            check(not (w / "rsem").exists(), "rsem_index mode=%s left cwd rsem dir" % mode)
            check_tmpdir_empty(tmpdir, "rsem_index build " + mode)
        print("  rsem_index build %s: argv/stale/fail-closed/scratch PASS" % label)

    # Guard + staging scenarios.
    for label, source, expect_ok, err_tok in RSEM_IDX_SCENARIOS:
        w = TMP / ("idx_scenario_" + label)
        w.mkdir(parents=True, exist_ok=True)
        target = w / "results/reference/rsem_index"
        write(target / "SENTINEL.txt", "SENTINEL-%s\n" % label)
        write(target / "genome.grp", "USERGRP\n")
        link_repo_utils(w)
        if label == "file":
            write(w / "not_a_dir", "file\n")
            source_value = "not_a_dir"
        elif label == "alias":
            os.symlink("results/reference/rsem_index", w / "alias_rsem")
            source_value = "alias_rsem"
        elif label == "parent_overlap":
            write(w / "results/reference/PARENT_SENTINEL.txt", "PARENT\n")
            source_value = "results/reference"
        elif label == "child_overlap":
            write(w / "results/reference/rsem_index/nested_supplied/SOURCE_SENTINEL.txt", "NESTED\n")
            source_value = "results/reference/rsem_index/nested_supplied"
        elif label == "external":
            ext = TMP / "ext_rsem_index"
            write(ext / "genome.grp", "EXTGRP\n")
            write(ext / "SENTINEL.txt", "EXTERNAL\n")
            source_value = str(ext)
        else:
            source_value = source
        write_variant(variant, {"aligner": '"star_rsem"',
                                "rsem_index": json.dumps(source_value)})
        local_shells = debug_shells(variant)
        guard_cmd = local_shells["quantification::rsem_index_path_guard"]
        stage_cmd = local_shells["quantification::rsem_index"]
        g = run_shell(w, guard_cmd)
        if expect_ok:
            check(g.returncode == 0, "guard %s unexpectedly failed: %s"
                  % (label, (g.stdout + g.stderr)[-800:]))
            s = run_shell(w, stage_cmd)
            check(s.returncode == 0, "rsem_index staging %s unexpectedly failed: %s"
                  % (label, (s.stdout + s.stderr)[-800:]))
        else:
            check(g.returncode != 0, "guard %s unexpectedly accepted source" % label)
            check(err_tok in (g.stdout + g.stderr),
                  "guard %s error %r missing: %r"
                  % (label, err_tok, (g.stdout + g.stderr)[-800:]))
            s = run_shell(w, stage_cmd)
            check(s.returncode != 0, "rsem_index staging %s unexpectedly succeeded" % label)
            check((target / "SENTINEL.txt").read_text() == "SENTINEL-%s\n" % label,
                  "staging %s destroyed target sentinel" % label)
        if label == "self":
            check(target.is_dir() and not target.is_symlink(),
                  "self staging replaced target dir")
            check((target / "SENTINEL.txt").read_text() == "SENTINEL-self\n",
                  "self staging changed sentinel")
            check((target / "genome.grp").read_text() == "USERGRP\n",
                  "self staging changed user genome.grp")
        elif label == "alias":
            check(target.is_dir() and not target.is_symlink(),
                  "alias staging replaced target dir")
            check((target / "SENTINEL.txt").read_text() == "SENTINEL-alias\n",
                  "alias staging changed sentinel")
            check((w / "alias_rsem").is_symlink(), "alias symlink removed")
        elif label == "parent_overlap":
            check((w / "results/reference/PARENT_SENTINEL.txt").read_text() == "PARENT\n",
                  "parent overlap source sentinel lost")
        elif label == "child_overlap":
            check((w / "results/reference/rsem_index/nested_supplied/SOURCE_SENTINEL.txt").read_text()
                  == "NESTED\n", "child overlap nested source lost")
        elif label == "external":
            check(target.is_symlink(), "external staging not a symlink")
            check((target / "SENTINEL.txt").read_text() == "EXTERNAL\n",
                  "external staged content wrong")
            check(target.resolve() == pathlib.Path(source_value).resolve(),
                  "external staging resolves to wrong source")
            check(pathlib.Path(source_value).is_dir(),
                  "external source removed")
        print("  rsem_index guard/staging %s: FAIL_CLOSED/PRESERVE PASS" % label)

    # Empty source guard is a no-op (rule skipped in plan); it must not touch target.
    write_variant(variant, {"aligner": '"star_rsem"'})
    guard_cmd = debug_shells(variant)["quantification::rsem_index_path_guard"]
    w = TMP / "idx_guard_empty"
    write(w / "results/reference/rsem_index/SENTINEL.txt", "EMPTY\n")
    link_repo_utils(w)
    g = run_shell(w, guard_cmd)
    check(g.returncode == 0, "empty-source guard failed: %s"
          % (g.stdout + g.stderr)[-500:])
    check((w / "results/reference/rsem_index/SENTINEL.txt").read_text() == "EMPTY\n",
          "empty-source guard touched target")
    print("  rsem_index_path_guard empty source no-op PASS")


# ---------------------------------------------------------------------------
# 5. rsem_calculateexpression (+ _umi)
# ---------------------------------------------------------------------------
def rsem_expected_args(input_path, prefix, strand=None):
    args = ["--num-threads", "12", "--temporary-folder",
            str(pathlib.Path(prefix).parent) + "/",
            "--alignments"]
    if strand:
        args += ["--strandedness", strand]
    args += ["--paired-end", "--estimate-rspd", "--no-bam-output", input_path,
             "results/reference/rsem_index/genome", prefix]
    return args


def check_rsem_outputs(w, label):
    out = w / "results/star_rsem"
    check((out / "S1.genes.results").read_text() == RSEM_GENES,
          "%s genes.results content wrong" % label)
    check((out / "S1.isoforms.results").read_text() == RSEM_ISOFORMS,
          "%s isoforms.results content wrong" % label)
    stat_dir = out / "S1.stat"
    check(stat_dir.is_dir(), "%s .stat output is not a directory" % label)
    check((stat_dir / "S1.cnt").read_text() == RSEM_CNT,
          "%s .stat/S1.cnt content wrong" % label)
    check((stat_dir / "S1.model").read_text() == RSEM_MODEL,
          "%s .stat/S1.model content wrong" % label)
    check(not (stat_dir / "S1.stat").exists(),
          "%s nested .stat directory published" % label)
    check(not (stat_dir / "STALE_ONLY.txt").exists(),
          "%s stale extra file survived inside .stat directory" % label)
    log_text = (out / "log/S1.log").read_text()
    check("RSEM stub log input=results/star_rsem/S1." in log_text
          and "index=results/reference/rsem_index/genome" in log_text,
          "%s log content wrong: %r" % (label, log_text))
    check(not (out / "S1.model").exists(),
          "%s stray model file published from scratch" % label)
    check(not (out / "S1.genes.results").read_text().startswith("STALE"),
          "%s stale output survived" % label)
    check(not any(p.name.startswith(("S1.", "rsem")) for p in w.iterdir()),
          "%s left cwd rsem debris: %r" % (label, sorted(p.name for p in w.iterdir())))


def rsem_section():
    variant = make_variant_dir("var_rsem_calc")
    write_variant(variant, {"aligner": '"star_rsem"'})
    shells = debug_shells(variant)
    base_cmd = shells["quantification::rsem_calculateexpression_samples_S1"]
    umi_cmd = shells["quantification::rsem_calculateexpression_umi_samples_S1"]

    for label, cmd, input_path in [
        ("base", base_cmd, "results/star_rsem/S1.Aligned.toTranscriptome.out.bam"),
        ("umi", umi_cmd, "results/star_rsem/S1.umi_dedup.transcriptome.filtered.bam"),
    ]:
        w = rsem_fixture_w("rsem_ok_" + label)
        tmpdir = new_tmpdir("rsem_ok_" + label)
        log = TMP / ("rsem_ok_%s.log" % label)
        log.write_text("")
        seed_stale_rsem_outputs(w)
        p = run_shell(w, cmd, {"STUB_RSEM_LOG": str(log)}, tmpdir=tmpdir)
        check(p.returncode == 0, "rsem_calculateexpression %s failed: %s"
              % (label, (p.stdout + p.stderr)[-1200:]))
        args = last_args(log)
        tmp_arg = args[args.index("--temporary-folder") + 1] if "--temporary-folder" in args else ""
        check(tmp_arg.startswith(str(tmpdir) + "/rsem.S1.") and tmp_arg.endswith("/"),
              "rsem %s temporary-folder not private scratch: %r" % (label, tmp_arg))
        prefix = tmp_arg[:-1] + "/S1"
        exp = rsem_expected_args(input_path, prefix, None)
        check(args == exp, "rsem %s argv mismatch\ngot: %r\nexp: %r" % (label, args, exp))
        check_rsem_outputs(w, "rsem " + label)
        check_tmpdir_empty(tmpdir, "rsem " + label)
        print("  rsem_calculateexpression %s: argv/content/stale/scratch PASS" % label)

    # Strandedness: global reverse, and per-sample metadata with config fallback.
    write_variant(variant, {"aligner": '"star_rsem"', "strandedness": '"reverse"'})
    rev_shells = debug_shells(variant)
    w = rsem_fixture_w("rsem_reverse")
    tmpdir = new_tmpdir("rsem_reverse")
    log = TMP / "rsem_reverse.log"
    log.write_text("")
    p = run_shell(w, rev_shells["quantification::rsem_calculateexpression_samples_S1"],
                  {"STUB_RSEM_LOG": str(log)}, tmpdir=tmpdir)
    check(p.returncode == 0, "rsem reverse shell failed: %s"
          % (p.stdout + p.stderr)[-1000:])
    args = last_args(log)
    tmp_arg = args[args.index("--temporary-folder") + 1]
    check(args == rsem_expected_args(
        "results/star_rsem/S1.Aligned.toTranscriptome.out.bam",
        tmp_arg[:-1] + "/S1", "reverse"),
        "rsem reverse argv wrong: %r" % args)
    check_rsem_outputs(w, "rsem reverse")
    check_tmpdir_empty(tmpdir, "rsem reverse")

    write_variant(variant, {"aligner": '"star_rsem"', "strandedness": '"reverse"'},
                  metadata="sample\tstrandedness\nS1\tforward\nS2\tauto\n")
    meta_shells = debug_shells(variant)
    meta_cmd_s1 = meta_shells["quantification::rsem_calculateexpression_samples_S1"]
    meta_cmd_s2 = meta_shells["quantification::rsem_calculateexpression_samples_S2"]
    for sid, expected_strand, cmd in (("S1", "forward", meta_cmd_s1),
                                      ("S2", "reverse", meta_cmd_s2)):
        w = new_work("rsem_meta_" + sid)
        link_repo_utils(w)
        write(w / ("results/star_rsem/%s.Aligned.toTranscriptome.out.bam" % sid),
              "ALIGNED_TRANSCRIPTOME_READS=11\n")
        write(w / "results/reference/rsem_index/genome.grp", "GRP\n")
        write(w / ("logs/trim_gate/%s.pass" % sid), "1\n")
        write(w / ("logs/mapped_gate/%s.pass" % sid), "1\n")
        tmpdir = new_tmpdir("rsem_meta_" + sid)
        log = TMP / ("rsem_meta_%s.log" % sid)
        log.write_text("")
        p = run_shell(w, cmd, {"STUB_RSEM_LOG": str(log)}, tmpdir=tmpdir)
        check(p.returncode == 0, "rsem metadata %s failed: %s"
              % (sid, (p.stdout + p.stderr)[-1000:])
              )
        args = last_args(log)
        tmp_arg = args[args.index("--temporary-folder") + 1]
        exp = rsem_expected_args(
            "results/star_rsem/%s.Aligned.toTranscriptome.out.bam" % sid,
            tmp_arg[:-1] + "/" + sid, expected_strand)
        check(args == exp, "rsem metadata %s argv mismatch\ngot: %r\nexp: %r"
              % (sid, args, exp))
        check((w / ("results/star_rsem/%s.genes.results" % sid)).read_text() == RSEM_GENES,
              "rsem metadata %s genes content wrong" % sid)
        check_tmpdir_empty(tmpdir, "rsem meta " + sid)
    print("  rsem strandedness: default unstranded + reverse + metadata forward/auto-fallback PASS")

    # Stale .stat replacement also covers legacy regular-file and symlink shapes;
    # a symlink target outside the declared output must remain untouched.
    w = rsem_fixture_w("rsem_stale_legacy_file")
    write(w / "results/star_rsem/S1.stat", "LEGACY_STALE\n")
    write(w / "results/star_rsem/S1.genes.results", "STALE\n")
    tmpdir = new_tmpdir("rsem_stale_legacy_file")
    log = TMP / "rsem_stale_legacy_file.log"
    log.write_text("")
    p = run_shell(w, base_cmd, {"STUB_RSEM_LOG": str(log)}, tmpdir=tmpdir)
    check(p.returncode == 0, "rsem legacy stale .stat file failed: %s"
          % (p.stdout + p.stderr)[-1000:])
    check_rsem_outputs(w, "rsem legacy stale file")
    check_tmpdir_empty(tmpdir, "rsem legacy stale file")

    w = rsem_fixture_w("rsem_stale_symlink")
    link_target = w / "external_stat_target"
    link_target.mkdir()
    (link_target / "S1.cnt").write_text("EXTERNAL_SENTINEL\n")
    (w / "results/star_rsem/S1.stat").symlink_to(link_target)
    tmpdir = new_tmpdir("rsem_stale_symlink")
    log = TMP / "rsem_stale_symlink.log"
    log.write_text("")
    p = run_shell(w, base_cmd, {"STUB_RSEM_LOG": str(log)}, tmpdir=tmpdir)
    check(p.returncode == 0, "rsem stale .stat symlink failed: %s"
          % (p.stdout + p.stderr)[-1000:])
    check_rsem_outputs(w, "rsem stale symlink")
    check((link_target / "S1.cnt").read_text() == "EXTERNAL_SENTINEL\n",
          "rsem stale .stat symlink removal touched external target")
    check_tmpdir_empty(tmpdir, "rsem stale symlink")
    print("  rsem stale .stat directory/file/symlink replacement PASS")

    # Input-inside-output guard: injected rendered input path inside stale .stat
    # must abort before deleting either the input or other stale outputs.
    guarded_cmd = base_cmd.replace(
        "results/star_rsem/S1.Aligned.toTranscriptome.out.bam",
        "results/star_rsem/S1.stat/S1.Aligned.toTranscriptome.out.bam")
    w = rsem_fixture_w("rsem_guard_input_inside_stat")
    stat_dir = w / "results/star_rsem/S1.stat"
    stat_dir.mkdir(parents=True)
    protected = stat_dir / "S1.Aligned.toTranscriptome.out.bam"
    protected.write_text("PROTECTED_INPUT\n")
    write(w / "results/star_rsem/S1.genes.results", "STALE\n")
    tmpdir = new_tmpdir("rsem_guard_input_inside_stat")
    log = TMP / "rsem_guard_input_inside_stat.log"
    log.write_text("")
    p = run_shell(w, guarded_cmd, {"STUB_RSEM_LOG": str(log)}, tmpdir=tmpdir)
    check(p.returncode != 0
          and "RSEM input lies inside stale output path" in (p.stdout + p.stderr),
          "rsem input-inside-output guard did not fail closed: %r"
          % (p.stdout + p.stderr)[-700:])
    check(protected.read_text() == "PROTECTED_INPUT\n",
          "rsem input-inside-output guard deleted the input")
    check((w / "results/star_rsem/S1.genes.results").exists(),
          "rsem input-inside-output guard cleared outputs before aborting")
    check_tmpdir_empty(tmpdir, "rsem guard input inside stat")
    print("  rsem input-inside-.stat-output guard PASS")

    # Canonicalization catches a symlinked index whose target lies inside .stat.
    w = rsem_fixture_w("rsem_guard_index_symlink_inside_stat")
    idx_link = w / "results/reference/rsem_index"
    shutil.rmtree(idx_link)
    stat_idx = w / "results/star_rsem/S1.stat/rsem_index"
    stat_idx.mkdir(parents=True)
    (stat_idx / "genome.grp").write_text("PROTECTED_INDEX\n")
    idx_link.symlink_to(stat_idx)
    tmpdir = new_tmpdir("rsem_guard_index_symlink_inside_stat")
    log = TMP / "rsem_guard_index_symlink_inside_stat.log"
    log.write_text("")
    p = run_shell(w, base_cmd, {"STUB_RSEM_LOG": str(log)}, tmpdir=tmpdir)
    check(p.returncode != 0
          and "RSEM input lies inside stale output path" in (p.stdout + p.stderr),
          "rsem symlinked index-inside-output guard did not fail closed: %r"
          % (p.stdout + p.stderr)[-700:])
    check((stat_idx / "genome.grp").read_text() == "PROTECTED_INDEX\n",
          "rsem symlinked index-inside-output guard deleted the index")
    check_tmpdir_empty(tmpdir, "rsem guard index symlink inside stat")
    print("  rsem symlinked-index-inside-.stat-output guard PASS")

    for mode, err_tok in [
        ("fail", "stub rsem failure diagnostic"),
        ("empty", "RSEM output missing or empty for S1: S1.genes.results"),
        ("no_stat", "RSEM .stat directory missing for S1: S1.stat"),
        ("no_cnt", "RSEM .stat count file missing or empty for S1: S1.stat/S1.cnt"),
        ("zero_cnt", "RSEM .stat count file missing or empty for S1: S1.stat/S1.cnt"),
        ("stat_file", "RSEM .stat directory missing for S1: S1.stat"),
        ("zero_genes", "RSEM output missing or empty for S1: S1.genes.results"),
        ("no_isoforms", "RSEM output missing or empty for S1: S1.isoforms.results"),
    ]:
        w = rsem_fixture_w("rsem_fail_" + mode)
        tmpdir = new_tmpdir("rsem_fail_" + mode)
        log = TMP / ("rsem_fail_%s.log" % mode)
        log.write_text("")
        seed_stale_rsem_outputs(w)
        p = run_shell(w, base_cmd,
                      {"STUB_RSEM_LOG": str(log), "STUB_RSEM_MODE": mode},
                      tmpdir=tmpdir)
        check(p.returncode != 0, "rsem mode=%s unexpectedly succeeded" % mode)
        err = p.stdout + p.stderr
        check(err_tok in err, "rsem mode=%s error %r missing: %r"
              % (mode, err_tok, err[-900:]))
        for out in ("results/star_rsem/S1.genes.results",
                    "results/star_rsem/S1.isoforms.results",
                    "results/star_rsem/S1.stat",
                    "results/star_rsem/log/S1.log"):
            check(not (w / out).exists(),
                  "rsem mode=%s left stale/partial output %s" % (mode, out))
        check(not any(p.name.startswith(("S1.", "rsem")) for p in w.iterdir()),
              "rsem mode=%s left cwd debris" % mode)
        check_tmpdir_empty(tmpdir, "rsem " + mode)
        print("  rsem mode=%s: fail-closed + stale cleanup + scratch PASS" % mode)

    # Missing index fails closed and clears stale outputs.
    w = rsem_fixture_w("rsem_missing_index")
    (w / "results/reference/rsem_index/genome.grp").unlink()
    tmpdir = new_tmpdir("rsem_missing_index")
    log = TMP / "rsem_missing_index.log"
    log.write_text("")
    seed_stale_rsem_outputs(w)
    p = run_shell(w, base_cmd, {"STUB_RSEM_LOG": str(log)}, tmpdir=tmpdir)
    check(p.returncode != 0 and "RSEM index files not found" in (p.stdout + p.stderr),
          "rsem missing .grp index did not fail closed: %r" % (p.stdout + p.stderr)[-700:])
    check(not (w / "results/star_rsem/S1.genes.results").exists()
          and not (w / "results/star_rsem/S1.stat").exists(),
          "rsem missing index left stale outputs")
    check_tmpdir_empty(tmpdir, "rsem missing_index")
    print("  rsem missing index: fail-closed + stale cleanup PASS")


# ---------------------------------------------------------------------------
# 6. umitools_prepareforrsem
# ---------------------------------------------------------------------------
def umi_section():
    variant = make_variant_dir("var_umi_prep")
    write_variant(variant, {"aligner": '"star_rsem"'})
    cmd = debug_shells(variant)["quantification::umitools_prepareforrsem_samples_S1"]
    out_bam = "results/star_rsem/S1.umi_dedup.transcriptome.filtered.bam"
    out_log = ("results/star_rsem/umitools/prepare_for_quantification_log/"
               "S1.umi_dedup.transcriptome.filtered.prepare_for_rsem.log")
    for label, mode, expect_rc0, err_tok in [
        ("ok", "ok", True, None),
        ("fail", "fail", False, "stub umi_tools failure diagnostic"),
        ("empty", "empty", False, "umi_tools prepare-for-rsem output missing or empty"),
        ("zero_bam", "zero_bam", False, "S1.umi_dedup.transcriptome.filtered.bam"),
        ("zero_log", "zero_log", False,
         "S1.umi_dedup.transcriptome.filtered.prepare_for_rsem.log"),
        ("missing_log", "missing_log", False,
         "S1.umi_dedup.transcriptome.filtered.prepare_for_rsem.log"),
    ]:
        w = new_work("umi_" + label)
        link_repo_utils(w)
        write(w / "results/star_rsem/S1.umi_dedup.transcriptome.bam",
              "UMI_INPUT_READS=17\n")
        write(w / "logs/trim_gate/S1.pass", "1\n")
        write(w / "logs/mapped_gate/S1.pass", "1\n")
        write(w / out_bam, "STALE\n")
        write(w / out_log, "STALE\n")
        tmpdir = new_tmpdir("umi_" + label)
        log = TMP / ("umi_%s.log" % label)
        log.write_text("")
        p = run_shell(w, cmd, {"STUB_UMI_LOG": str(log), "STUB_UMI_MODE": mode},
                      tmpdir=tmpdir)
        if expect_rc0:
            check(p.returncode == 0, "umi prepare ok failed: %s"
                  % (p.stdout + p.stderr)[-1200:])
            args = last_args(log)
            check(len(args) == 4 and args[0] == "prepare-for-rsem"
                  and args[1] == "--stdin=results/star_rsem/S1.umi_dedup.transcriptome.bam",
                  "umi prepare argv wrong: %r" % args)
            stdout_arg = args[2][len("--stdout="):] if args[2].startswith("--stdout=") else ""
            log_arg = args[3][len("--log="):] if args[3].startswith("--log=") else ""
            check(stdout_arg.startswith(str(tmpdir) + "/umitools_prepareforrsem.S1.")
                  and stdout_arg.endswith("/S1.umi_dedup.transcriptome.filtered.bam"),
                  "umi stdout not private scratch: %r" % stdout_arg)
            check(log_arg == stdout_arg.replace(".bam", ".prepare_for_rsem.log"),
                  "umi log path mismatch: %r vs %r" % (log_arg, stdout_arg))
            check((w / out_bam).read_text() == "FILTERED_BAM from=UMI_INPUT_READS=17\n",
                  "umi BAM content wrong: %r" % (w / out_bam).read_text())
            check((w / out_log).read_text() ==
                  "# output generated by umi_tools prepare-for-rsem\nsource=UMI_INPUT_READS=17\n",
                  "umi log content wrong: %r" % (w / out_log).read_text())
            check(not (w / (out_bam + ".umitools.tmp")).exists()
                  and not (w / (out_log + ".umitools.tmp")).exists(),
                  "umi scratch temp published")
            check(not any(p.name.startswith("S1.umi_dedup") for p in w.iterdir()),
                  "umi left cwd outputs: %r" % sorted(p.name for p in w.iterdir()))
        else:
            check(p.returncode != 0, "umi mode=%s unexpectedly succeeded" % mode)
            check(err_tok in (p.stdout + p.stderr),
                  "umi mode=%s error %r missing: %r"
                  % (mode, err_tok, (p.stdout + p.stderr)[-800:]))
            check(not (w / out_bam).exists() and not (w / out_log).exists(),
                  "umi mode=%s left stale/partial outputs" % mode)
        check_tmpdir_empty(tmpdir, "umi " + label)
        print("  umitools_prepareforrsem %s: argv/content/fail-closed/scratch PASS" % label)


# ---------------------------------------------------------------------------
# 7. deseq2_qc_rsem
# ---------------------------------------------------------------------------
DSEQ_INPUT = (
    "gene_id\tgene_name\tS1\tS2\n"
    "G1\tGN1\t10\t20\n"
    "G2\tGN2\t30\t60\n"
    "G3\tGN3\t50\t100\n"
)
DSEQ_OUT_FILES = [
    "deseq2.dds.RData",
    "deseq2.pca.vals.txt",
    "deseq2.plots.pdf",
    "deseq2.sample.dists.txt",
    "star_rsem.pca.vals_mqc.tsv",
    "star_rsem.sample.dists_mqc.tsv",
    "R_sessionInfo.log",
    "deseq2.qc.status",
]


def dseq_fixture_w(name):
    w = new_work(name)
    write(w / "results/star_rsem/rsem.merged.gene_counts_length_scaled.tsv", DSEQ_INPUT)
    link_repo_utils(w)
    return w


def dseq_seed_stale(w):
    out = w / "results/star_rsem/deseq2_qc"
    for f in DSEQ_OUT_FILES:
        write(out / f, "STALE\n")
    write(out / "size_factors/deseq2.size_factors.RData", "STALE\n")
    write(out / "size_factors/S9.txt", "STALE\n")


def check_dseq_cleared(w, label):
    out = w / "results/star_rsem/deseq2_qc"
    for f in DSEQ_OUT_FILES:
        check(not (out / f).exists(),
              "%s left stale/partial declared output %s" % (label, f))
    sf = out / "size_factors"
    check(not sf.exists() or not any(sf.iterdir()),
          "%s left stale size_factors directory" % label)


def deseq2_section():
    variant = make_variant_dir("var_deseq_rsem")
    write_variant(variant, {"aligner": '"star_rsem"'})
    cmd = debug_shells(variant)["quantification::deseq2_qc_rsem"]

    for label, mode, expect_rc0, err_tok in [
        ("ok", "ok", True, None),
        ("vst_off", "ok", True, None),
        ("degenerate", "degenerate", True, None),
        ("fail", "fail", False, "stub Rscript failure diagnostic"),
        ("empty", "empty", False, "deseq2.dds.RData"),
        ("no_status", "no_status", False, "deseq2.qc.status"),
        ("zero_status", "zero_status", False, "deseq2.qc.status"),
        ("no_session", "no_session", False, "R_sessionInfo.log"),
        ("zero_dds", "zero_dds", False, "deseq2.dds.RData"),
        ("no_pca", "no_pca", False, "deseq2.pca.vals.txt"),
        ("zero_pca", "zero_pca", False, "deseq2.pca.vals.txt"),
        ("no_dists", "no_dists", False, "deseq2.sample.dists.txt"),
        ("zero_dists", "zero_dists", False, "deseq2.sample.dists.txt"),
        ("no_sizefactors", "no_sizefactors", False, "size_factors"),
    ]:
        run_cmd = cmd
        if label == "vst_off":
            write_variant(variant, {"aligner": '"star_rsem"', "deseq2_vst": "false"})
            run_cmd = debug_shells(variant)["quantification::deseq2_qc_rsem"]
        w = dseq_fixture_w("deseq_" + label)
        dseq_seed_stale(w)
        tmpdir = new_tmpdir("deseq_" + label)
        log = TMP / ("deseq_%s.log" % label)
        log.write_text("")
        p = run_shell(w, run_cmd,
                      {"STUB_RSCRIPT_LOG": str(log), "STUB_RSCRIPT_MODE": mode},
                      tmpdir=tmpdir)
        out = w / "results/star_rsem/deseq2_qc"
        if expect_rc0:
            check(p.returncode == 0, "deseq2_qc_rsem %s failed: %s"
                  % (label, (p.stdout + p.stderr)[-1200:]))
            args = last_args(log)
            outdir_arg = args[args.index("--outdir") + 1] if "--outdir" in args else ""
            check(outdir_arg.startswith(str(tmpdir) + "/deseq2_qc."),
                  "deseq2 outdir not private scratch: %r" % outdir_arg)
            exp = ["scripts/deseq2_qc.r",
                   "--count_file", "results/star_rsem/rsem.merged.gene_counts_length_scaled.tsv",
                   "--outdir", outdir_arg,
                   "--cores", "6",
                   "--outprefix", "deseq2",
                   "--id_col", "1",
                   "--sample_suffix", "",
                   "--count_col", "3"]
            if label != "vst_off":
                exp += ["--vst", "TRUE"]
            check(args == exp, "deseq2 %s argv mismatch\ngot: %r\nexp: %r"
                  % (label, args, exp))
            if label == "degenerate":
                check((out / "deseq2.qc.status").read_text() ==
                      "skipped\treason=not_enough_samples_or_genes\tsamples=1\tgenes=1\n",
                      "degenerate status wrong")
                pca = (out / "star_rsem.pca.vals_mqc.tsv").read_text()
                check(pca.endswith("sample\tPC1\tPC2\n"), "degenerate pca table wrong")
                check("S1\t" not in pca, "degenerate pca fabricated PC rows")
                dists = (out / "star_rsem.sample.dists_mqc.tsv").read_text()
                check(dists.endswith("sample\n"), "degenerate dists table wrong")
                check("#id: 'star_rsem_deseq2_pca'" in pca,
                      "degenerate pca header substitution missing")
                print("  deseq2_qc_rsem degenerate header-only outputs accepted PASS")
            else:
                for f in DSEQ_OUT_FILES:
                    check((out / f).is_file() and (out / f).stat().st_size > 0,
                          "deseq2 %s missing/empty output %s" % (label, f))
                check((out / "deseq2.qc.status").read_text() ==
                      "ok\treason=none\tsamples=2\tgenes=3\n",
                      "deseq2 status content wrong")
                check((out / "deseq2.dds.RData").read_text() == "dds\n",
                      "deseq2 dds content wrong")
                check((out / "deseq2.plots.pdf").read_text().startswith("%PDF-1.4\n"),
                      "deseq2 plots pdf content wrong")
                check((out / "R_sessionInfo.log").read_text() ==
                      "R version 4.x stub\n", "deseq2 session log wrong")
                check((out / "size_factors/deseq2.size_factors.RData").read_text() == "sf\n"
                      and (out / "size_factors/S1.txt").read_text() == "0.707107\n"
                      and (out / "size_factors/S2.txt").read_text() == "1.414214\n",
                      "deseq2 size_factors contents wrong")
                check(not (out / "size_factors/S9.txt").exists(),
                      "deseq2 stale size_factors/S9.txt survived rerun")
                check(not (out / "stub_scratch.tmp").exists(),
                      "deseq2 scratch temp published")
                pca = (out / "star_rsem.pca.vals_mqc.tsv").read_text()
                check("#id: 'star_rsem_deseq2_pca'" in pca
                      and "#section_name: 'STAR_RSEM DESeq2 PCA plot'" in pca
                      and "#anchor: 'star_rsem_deseq2_pca'" in pca
                      and pca.endswith("sample\tPC1\tPC2\nS1\t-1.25\t0.5\nS2\t1.25\t-0.5\n"),
                      "deseq2 pca mqc table/header wrong")
                check("#id: 'deseq2_pca'" not in pca, "deseq2 raw header id survived")
                dists = (out / "star_rsem.sample.dists_mqc.tsv").read_text()
                check("#id: 'star_rsem_deseq2_clustering'" in dists
                      and "#section_name: 'STAR_RSEM DESeq2 sample similarity'" in dists
                      and dists.endswith(
                          "sample\tS1\tS2\nS1\t0.00\t2.50\nS2\t2.50\t0.00\n"),
                      "deseq2 sample dists mqc table/header wrong")
                print("  deseq2_qc_rsem %s: argv/tables/headers/stale/scratch PASS" % label)
        else:
            check(p.returncode != 0, "deseq2 %s unexpectedly succeeded" % label)
            check(err_tok in (p.stdout + p.stderr),
                  "deseq2 %s error %r missing: %r"
                  % (label, err_tok, (p.stdout + p.stderr)[-900:]))
            check_dseq_cleared(w, "deseq2 " + label)
            if label == "fail":
                check("stub Rscript failure diagnostic" in (p.stdout + p.stderr),
                      "deseq2 failure diagnostic not surfaced")
        check_tmpdir_empty(tmpdir, "deseq2 " + label)
    print("  deseq2_qc_rsem failure matrix (missing/empty/stale/scratch) PASS")


# ---------------------------------------------------------------------------
def main():
    try:
        install_stubs()
        if "static" in SECTIONS:
            static_section()
        if "plan" in SECTIONS:
            plan_section()
        if "star" in SECTIONS:
            star_section()
        if "index" in SECTIONS:
            index_section()
        if "rsem" in SECTIONS:
            rsem_section()
        if "umi" in SECTIONS:
            umi_section()
        if "deseq2" in SECTIONS:
            deseq2_section()
    except TestFailure:
        pass
    except Exception as exc:
        FAILURES.append("unexpected exception: %r" % (exc,))
        print("FAIL: unexpected exception: %r" % (exc,), file=sys.stderr)
        raise
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    if FAILURES:
        print("\n%d STAR+RSEM TEST FAILURE(S)" % len(FAILURES), file=sys.stderr)
        for f in FAILURES:
            print(" -", f, file=sys.stderr)
        return 1
    print("star_rsem_test PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
