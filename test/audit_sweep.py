#!/usr/bin/env python3
"""Round-2 audit sweep tests for oxo-flow-rnaseq.

Covers:
  * path-ownership guards for every user-supplied staging rule (self, symlink
    alias, overlap, valid external staging) with sentinel preservation;
  * invalid strandedness values in strandedness_meta and multiqc wrapper;
  * executed GENCODE branches: salmon_index --gencode, gtf_additional, transcript_fasta;
  * success + failure copies for all 8 Salmon quant rule variants.
"""

import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import threading

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
OXO = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("OXO", "oxo-flow")
TMP = pathlib.Path(tempfile.mkdtemp(prefix="rnaseq-audit-sweep-"))
FAILURES = []
FAIL_FAST = os.environ.get("AUDIT_SWEEP_FAIL_FAST") == "1"
SWEEP_ONLY = {s for s in os.environ.get("AUDIT_SWEEP_ONLY", "").split(",") if s}
if not SWEEP_ONLY:
    SWEEP_ONLY = {"strandedness", "gencode", "salmon", "staging"}
STAGING_RULES = {s for s in os.environ.get("AUDIT_SWEEP_STAGING_RULES", "").split(",") if s}


class AuditFailure(Exception):
    pass


_FAIL_LOCK = threading.Lock()


def check(cond, msg):
    if not cond:
        with _FAIL_LOCK:
            FAILURES.append(msg)
            print("FAIL:", msg, file=sys.stderr)
        if FAIL_FAST:
            raise AuditFailure(msg)


def fail_exit(msg):
    print("FAIL [audit_sweep]: %s" % msg, file=sys.stderr)
    shutil.rmtree(TMP, ignore_errors=True)
    sys.exit(1)


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def set_config(text, key, rhs):
    pattern = re.compile(r"(?m)^%s = .*$" % re.escape(key))
    assert pattern.search(text), "config key missing: %s" % key
    return pattern.sub("%s = %s" % (key, rhs), text, count=1)


def link_repo_dirs(dest, extra=()):
    for name in ("modules", "scripts", "envs", "assets") + tuple(extra):
        src = ROOT / name
        dst = dest / name
        if not dst.exists():
            shutil.copytree(src, dst)
    fixtures = dest / "test" / "fixtures"
    if not fixtures.exists():
        shutil.copytree(ROOT / "test" / "fixtures", fixtures)


def dry_json(workdir, *args):
    p = subprocess.run(
        [OXO, "dry-run", "--json", "main.oxoflow", "--samples", "first:1"] + list(args),
        cwd=workdir, capture_output=True, text=True, timeout=180,
    )
    if p.returncode != 0:
        fail_exit("dry-run failed in %s: %s\n%s" % (workdir, " ".join(args), p.stderr[-2000:]))
    return json.loads(p.stdout)


def run_shell(workdir, command, extra_env=None, path_prefix=None):
    cmd_file = workdir / ".cmd.sh"
    cmd_file.write_text(command)
    env = dict(os.environ)
    if path_prefix:
        env["PATH"] = "%s:%s" % (path_prefix, env.get("PATH", ""))
    if extra_env:
        env.update(extra_env)
    return subprocess.run(
        ["bash", str(cmd_file)], cwd=workdir, env=env,
        capture_output=True, text=True, timeout=180,
    )


def variant_with_main(workdir, main_text):
    workdir.mkdir(parents=True, exist_ok=True)
    link_repo_dirs(workdir)
    (workdir / "main.oxoflow").write_text(main_text)
    return workdir


def cli_dry(settings=None, *extra_args):
    """Run dry-run on the real main.oxoflow with CLI overrides."""
    args = []
    for k, v in (settings or {}).items():
        args.append("%s=%s" % (k, v))
    return dry_json(ROOT, *(args + list(extra_args)))


def write_cmd(plan, name, workdir, filename="cmd.sh"):
    by = {p["name"]: p for p in plan["plan"]}
    assert name in by, "rule %s missing from plan (have %s)" % (
        name, [n for n in by if name.split("::")[-1][:12] in n])
    path = workdir / filename
    path.write_text(by[name]["command"])
    return by[name]


# ---------------------------------------------------------------------------
# 1. Path-ownership sweep across every user-supplied staging rule
# ---------------------------------------------------------------------------
STAGING = [
    dict(rule="hisat2_index", ns="alignment", kind="dir",
         target="results/reference/hisat2_index", key="hisat2_index",
         settings={"aligner": '"hisat2"'}),
    dict(rule="bowtie2_index", ns="alignment", kind="dir",
         target="results/reference/bowtie2_index", key="bowtie2_index",
         settings={"aligner": '"bowtie2_salmon"'}),
    dict(rule="rsem_index", ns="quantification", kind="dir",
         target="results/reference/rsem_index", key="rsem_index",
         settings={"aligner": '"star_rsem"'}),
    dict(rule="salmon_index", ns="quantification", kind="dir",
         target="results/reference/salmon_index", key="salmon_index",
         settings={"pseudo_aligner": '"salmon"'}),
    dict(rule="kallisto_index", ns="quantification", kind="file",
         target="results/reference/kallisto", key="kallisto_index",
         settings={"pseudo_aligner": '"kallisto"'}),
    dict(rule="bbsplit_index", ns="fastq_qc", kind="archive-or-dir",
         target="results/reference/bbsplit_index", key="bbsplit_index",
         settings={"skip_bbsplit": "false"}),
    dict(rule="sortmerna_index", ns="fastq_qc", kind="archive-or-dir",
         target="results/reference/sortmerna_index", key="sortmerna_index",
         settings={"remove_ribo_rna": "true", "ribo_removal_tool": '"sortmerna"'}),
    dict(rule="gene_bed", ns="prepare_genome", kind="file",
         target="results/reference/gene.bed", key="gene_bed",
         settings={}),
    dict(rule="chrom_sizes", ns="prepare_genome", kind="file",
         target="results/reference/chrom_sizes.txt", key="chrom_sizes",
         settings={}),
    dict(rule="transcript_fasta", ns="prepare_genome", kind="file",
         target="results/reference/transcripts.fa", key="transcript_fasta",
         settings={}),
]


def render_staging_case(spec, source_value, extra_settings=None, metadata=None):
    work = TMP / ("variant_%s_%s" % (spec["rule"], abs(hash((source_value, str(extra_settings), metadata)))))
    work.mkdir(parents=True, exist_ok=True)
    link_repo_dirs(work)
    text = (ROOT / "main.oxoflow").read_text()
    settings = dict(spec["settings"])
    settings.update(extra_settings or {})
    for k, rhs in settings.items():
        text = set_config(text, k, rhs)
    text = set_config(text, spec["key"], json.dumps(source_value))
    if metadata is not None:
        assert 'version = "1.0.0"' in text
        text = text.replace('version = "1.0.0"',
                            'version = "1.0.0"\nmetadata_file = "meta.tsv"', 1)
        (work / "meta.tsv").write_text(metadata)
    (work / "main.oxoflow").write_text(text)
    guard_name = "%s::%s_path_guard" % (spec["ns"], spec["rule"])
    rule_name = "%s::%s" % (spec["ns"], spec["rule"])
    # Target only the guard + staging rule (+ their producer chain): the
    # rendered commands are identical to the full workflow plan, but the
    # engine avoids planning the rest of the 295-rule DAG for each of the
    # ~47 staging scenarios (huge speedup, same assertions).
    plan = dry_json(work, "--target", guard_name, "--target", rule_name)
    guard = {p["name"]: p for p in plan["plan"]}.get(guard_name)
    rule = {p["name"]: p for p in plan["plan"]}.get(rule_name)
    check(guard is not None, "guard %s missing from plan for %s" % (guard_name, spec["rule"]))
    check(rule is not None, "rule %s missing from plan for %s" % (rule_name, spec["rule"]))
    if guard is None or rule is None:
        return None
    if guard.get("status") != "run":
        fail_exit("guard %s not run for %s (status=%s)" % (guard_name, spec["rule"], guard.get("status")))
    return work, guard["command"], rule["command"]


def make_staging_work(spec):
    work = pathlib.Path(tempfile.mkdtemp(prefix="work_%s_" % spec["rule"], dir=str(TMP)))
    link_repo_dirs(work)
    return work


def seed_target(work, spec):
    target = work / spec["target"]
    if spec["kind"] in ("dir", "archive-or-dir") and not target.name.endswith((".tar.gz", ".tgz", ".tar")):
        target.mkdir(parents=True, exist_ok=True)
        (target / "SENTINEL.txt").write_text("SENTINEL-%s\n" % spec["rule"])
        (target / "index.marker").write_text("index\n")
    else:
        write(target, "SENTINEL-%s\n" % spec["rule"])
    return target


def assert_sentinel(target, spec, label):
    if target.is_dir():
        p = target / "SENTINEL.txt"
        check(p.is_file() and p.read_text() == "SENTINEL-%s\n" % spec["rule"],
              "%s %s: target dir sentinel lost/changed" % (spec["rule"], label))
        check(not target.is_symlink(), "%s %s: target became symlink" % (spec["rule"], label))
    else:
        check(target.is_file() and not target.is_symlink(), "%s %s: target not regular file" % (spec["rule"], label))
        check(target.exists() and target.read_text() == "SENTINEL-%s\n" % spec["rule"],
              "%s %s: target file sentinel lost/changed" % (spec["rule"], label))


def sweep_one_staging_spec(spec):
    # (a) self source == declared target: guard and rule preserve sentinel.
    rendered = render_staging_case(spec, spec["target"])
    if rendered is None:
        return
    _, guard_cmd, rule_cmd = rendered
    w = make_staging_work(spec)
    target = seed_target(w, spec)
    g = run_shell(w, guard_cmd)
    check(g.returncode == 0, "%s self: guard failed: %s" % (spec["rule"], g.stderr[-800:]))
    if g.returncode == 0:
        r = run_shell(w, rule_cmd)
        check(r.returncode == 0, "%s self: rule failed: %s" % (spec["rule"], r.stderr[-800:]))
    assert_sentinel(target, spec, "self")

    # (b) symlink alias source -> target: guard and rule preserve sentinel.
    alias = "alias_%s" % spec["rule"]
    rendered = render_staging_case(spec, alias)
    if rendered is None:
        return
    _, guard_cmd, rule_cmd = rendered
    w = make_staging_work(spec)
    target = seed_target(w, spec)
    os.symlink(spec["target"], w / alias)
    g = run_shell(w, guard_cmd)
    check(g.returncode == 0, "%s alias: guard failed: %s" % (spec["rule"], g.stderr[-800:]))
    if g.returncode == 0:
        r = run_shell(w, rule_cmd)
        check(r.returncode == 0, "%s alias: rule failed: %s" % (spec["rule"], r.stderr[-800:]))
    assert_sentinel(target, spec, "alias")
    check((w / alias).is_symlink(), "%s alias: alias symlink removed" % spec["rule"])

    # (c) parent-directory overlap (source contains target): guard and rule fail closed.
    rendered = render_staging_case(spec, "results/reference")
    if rendered is None:
        return
    _, guard_cmd, rule_cmd = rendered
    w = make_staging_work(spec)
    target = seed_target(w, spec)
    g = run_shell(w, guard_cmd)
    check(g.returncode != 0, "%s parent-overlap: guard unexpectedly passed" % spec["rule"])
    r = run_shell(w, rule_cmd)
    check(r.returncode != 0, "%s parent-overlap: rule shell unexpectedly passed" % spec["rule"])
    assert_sentinel(target, spec, "parent-overlap")

    # (d) target contains source (directory kinds): guard and rule fail closed.
    if spec["kind"] in ("dir", "archive-or-dir"):
        nested = "%s/nested_supplied" % spec["target"]
        rendered = render_staging_case(spec, nested)
        if rendered is not None:
            _, guard_cmd, rule_cmd = rendered
            w = make_staging_work(spec)
            target = seed_target(w, spec)
            (w / nested).mkdir(parents=True, exist_ok=True)
            (w / nested / "SOURCE_SENTINEL.txt").write_text("NESTED\n")
            g = run_shell(w, guard_cmd)
            check(g.returncode != 0, "%s child-overlap: guard unexpectedly passed" % spec["rule"])
            r = run_shell(w, rule_cmd)
            check(r.returncode != 0, "%s child-overlap: rule shell unexpectedly passed" % spec["rule"])
            assert_sentinel(target, spec, "child-overlap")
            check((w / nested / "SOURCE_SENTINEL.txt").is_file(),
                  "%s child-overlap: nested source deleted" % spec["rule"])

    # (e) valid external staging still works and preserves the source sentinel.
    ext = "supplied_%s" % spec["rule"]
    if spec["kind"] == "file":
        ext_path = TMP / ("ext_file_%s" % spec["rule"])
        ext_path.parent.mkdir(parents=True, exist_ok=True)
        ext_path.write_text("EXTERNAL-%s\n" % spec["rule"])
        source_val = str(ext_path)
    elif spec["rule"] == "sortmerna_index":
        # exercise archive staging on one archive-or-dir rule
        src_dir = TMP / ("ext_archive_src_%s" % spec["rule"])
        src_dir.mkdir(parents=True, exist_ok=True)
        (src_dir / "idx.marker").write_text("ARCHIVE-%s\n" % spec["rule"])
        ext_path = TMP / ("ext_%s.tar.gz" % spec["rule"])
        subprocess.run(["tar", "-czf", str(ext_path), "-C", str(src_dir), "idx.marker"],
                       check=True, timeout=30)
        source_val = str(ext_path)
    else:
        ext_path = TMP / ext
        ext_path.mkdir(parents=True, exist_ok=True)
        (ext_path / "SENTINEL.txt").write_text("EXTERNAL-%s\n" % spec["rule"])
        source_val = str(ext_path)
    rendered = render_staging_case(spec, source_val)
    if rendered is None:
        return
    _, guard_cmd, rule_cmd = rendered
    w = make_staging_work(spec)
    g = run_shell(w, guard_cmd)
    check(g.returncode == 0, "%s external: guard failed: %s" % (spec["rule"], g.stderr[-800:]))
    if g.returncode == 0:
        r = run_shell(w, rule_cmd)
        check(r.returncode == 0, "%s external: rule failed: %s" % (spec["rule"], r.stderr[-800:]))
    target = w / spec["target"]
    check(target.exists(), "%s external: target missing" % spec["rule"])
    if spec["rule"] == "sortmerna_index":
        check((target / "idx.marker").read_text() == "ARCHIVE-%s\n" % spec["rule"],
              "sortmerna archive staging content wrong")
        check(ext_path.is_file(), "sortmerna archive source removed")
    else:
        if spec["kind"] == "file":
            check(target.read_text() == "EXTERNAL-%s\n" % spec["rule"],
                  "%s external: staged file content wrong" % spec["rule"])
            check(target.is_symlink(), "%s external: staged file not symlink" % spec["rule"])
        else:
            check((target / "SENTINEL.txt").read_text() == "EXTERNAL-%s\n" % spec["rule"],
                  "%s external: staged dir content wrong" % spec["rule"])
            check(target.is_symlink(), "%s external: staged dir not symlink" % spec["rule"])
        check(ext_path.exists(), "%s external: source removed" % spec["rule"])


def sweep_staging_paths():
    specs = [s for s in STAGING if not STAGING_RULES or s["rule"] in STAGING_RULES]
    assert specs, "AUDIT_SWEEP_STAGING_RULES matched no staging rule"
    workers = int(os.environ.get("AUDIT_SWEEP_JOBS", "0") or 0)
    if workers <= 0:
        workers = min(4, os.cpu_count() or 1)
    if workers <= 1 or len(specs) == 1:
        for spec in specs:
            sweep_one_staging_spec(spec)
    else:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = [pool.submit(sweep_one_staging_spec, spec) for spec in specs]
            for future in futures:
                future.result()

    # transcript_fasta gencode=true self-path/direct-shell: cannot preprocess in place.
    if "transcript_fasta" in {s["rule"] for s in specs}:
        tf = next(s for s in STAGING if s["rule"] == "transcript_fasta")
        rendered = render_staging_case(tf, tf["target"], extra_settings={"gencode": "true"})
        if rendered is not None:
            _, guard_cmd, rule_cmd = rendered
            w = make_staging_work(tf)
            target = seed_target(w, tf)
            g = run_shell(w, guard_cmd)
            check(g.returncode != 0, "transcript_fasta gencode self: guard unexpectedly passed")
            r = run_shell(w, rule_cmd)
            check(r.returncode != 0, "transcript_fasta gencode self: rule shell unexpectedly passed")
            assert_sentinel(target, tf, "gencode-self")

    print("  staging path-ownership sweep (%d rule%s, self/alias/overlap/external) PASS" %
          (len(specs), "" if len(specs) == 1 else "s"))


def make_custom_variant(settings=None, metadata=None):
    work = pathlib.Path(tempfile.mkdtemp(prefix="custom_", dir=str(TMP)))
    link_repo_dirs(work)
    text = (ROOT / "main.oxoflow").read_text()
    for k, rhs in (settings or {}).items():
        text = set_config(text, k, rhs)
    if metadata is not None:
        assert 'version = "1.0.0"' in text
        text = text.replace('version = "1.0.0"',
                            'version = "1.0.0"\nmetadata_file = "meta.tsv"', 1)
        (work / "meta.tsv").write_text(metadata)
    (work / "main.oxoflow").write_text(text)
    return work


def run_infer_forward(path):
    write(path, 'Fraction of reads failed to determine: 0.0100\n'
                'Fraction of reads explained by "++,--": 0.9000\n'
                'Fraction of reads explained by "+-,-+": 0.0900\n')


def run_strandedness_invalid():
    # strandedness_meta invalid metadata value
    meta = "sample\tstrandedness\nS1\tbogus\n"
    work = make_custom_variant(metadata=meta)
    # dry_json always passes first:1; use S1 explicitly via samples
    p = subprocess.run(
        [OXO, "dry-run", "--json", "main.oxoflow", "--samples", "S1"],
        cwd=work, capture_output=True, text=True, timeout=180,
    )
    check(p.returncode == 0, "metadata bogus dry-run failed: %s" % p.stderr[-1000:])
    if p.returncode == 0:
        by = {x["name"]: x for x in json.loads(p.stdout)["plan"]}
        cmd = by["strandedness_meta_samples_S1"]["command"]
        w = TMP / "strand_invalid_meta_work"
        w.mkdir()
        r = run_shell(w, cmd)
        check(r.returncode != 0, "strandedness_meta accepted invalid metadata value")
        check("unsupported strandedness" in (r.stdout + r.stderr),
              "strandedness_meta invalid metadata diagnostic missing: %s" % r.stderr[-800:])

    # strandedness_meta invalid global config (fallback path)
    work = make_custom_variant(settings={"strandedness": '"bogus"'})
    cmd = {x["name"]: x for x in dry_json(work)["plan"]}["strandedness_meta_samples_S1"]["command"]
    w = TMP / "strand_invalid_global_work"
    w.mkdir()
    r = run_shell(w, cmd)
    check(r.returncode != 0, "strandedness_meta accepted invalid global strandedness")
    check("unsupported strandedness" in (r.stdout + r.stderr),
          "strandedness_meta invalid global diagnostic missing: %s" % r.stderr[-800:])

    # wrapper: invalid global value (SystemExit branch)
    w = TMP / "wrapper_invalid_global"
    w.mkdir()
    args = [
        sys.executable, str(ROOT / "scripts" / "multiqc_custom_content.py"),
        "--out-dir", str(w / "results" / "multiqc"),
        "--aligner", "star_salmon", "--samples", "S1",
        "--reads-dir", str(w / "reads"), "--strandedness", "bogus",
        "--min-trimmed-reads", "0", "--min-mapped-reads", "0",
        "--stranded-threshold", "0.8", "--unstranded-threshold", "0.1",
        "--status-header", str(ROOT / "assets/multiqc/sample_status_header.txt"),
        "--summary-asset", str(ROOT / "assets/multiqc/strand_check_summary.yaml"),
        "--composition-asset", str(ROOT / "assets/multiqc/strand_check_composition.yaml"),
        "--engine-version", "0.38.0",
    ]
    r = subprocess.run(args, cwd=w, capture_output=True, text=True, timeout=120)
    check(r.returncode != 0, "multiqc wrapper accepted invalid global strandedness")
    check("unsupported strandedness" in (r.stdout + r.stderr),
          "multiqc wrapper invalid global diagnostic missing: %s" % r.stderr[-800:])

    # wrapper: invalid per-sample file value
    w = TMP / "wrapper_invalid_sample"
    w.mkdir()
    run_infer_forward(w / "results/star_salmon/rseqc/infer_experiment/S1.infer_experiment.txt")
    write(w / "results/multiqc/strandedness/S1.strandedness.txt", "bogus\n")
    args = [
        sys.executable, str(ROOT / "scripts" / "multiqc_custom_content.py"),
        "--out-dir", str(w / "results" / "multiqc"),
        "--aligner", "star_salmon", "--samples", "S1",
        "--reads-dir", str(w / "reads"), "--strandedness", "unstranded",
        "--strandedness-dir", str(w / "results/multiqc/strandedness"),
        "--min-trimmed-reads", "0", "--min-mapped-reads", "0",
        "--stranded-threshold", "0.8", "--unstranded-threshold", "0.1",
        "--status-header", str(ROOT / "assets/multiqc/sample_status_header.txt"),
        "--summary-asset", str(ROOT / "assets/multiqc/strand_check_summary.yaml"),
        "--composition-asset", str(ROOT / "assets/multiqc/strand_check_composition.yaml"),
        "--engine-version", "0.38.0",
    ]
    r = subprocess.run(args, cwd=w, capture_output=True, text=True, timeout=120)
    check(r.returncode != 0, "multiqc wrapper accepted invalid per-sample strandedness")
    check("unsupported strandedness" in (r.stdout + r.stderr),
          "multiqc wrapper invalid per-sample diagnostic missing: %s" % r.stderr[-800:])
    print("  invalid strandedness branches (producer + wrapper global/per-sample) PASS")


def make_salmon_stub():
    stub_dir = TMP / "bin_salmon"
    stub_dir.mkdir(exist_ok=True)
    stub = stub_dir / "salmon"
    stub.write_text('''#!/usr/bin/env bash
set -euo pipefail
printf '%s\\n' "$*" >> "${STUB_SALMON_LOG:?}"
if [ "${1:-}" = "index" ]; then
    out=""; prev=""
    for a in "$@"; do
        [ "$prev" = "-i" ] && out="$a"
        prev="$a"
    done
    [ -n "$out" ] || { echo "stub salmon index: missing -i" >&2; exit 1; }
    mkdir -p "$out"
    printf 'index\\n' > "$out/index.marker"
    exit 0
fi
out=""; prev=""
for a in "$@"; do
    [ "$prev" = "-o" ] && out="$a"
    prev="$a"
done
[ -n "$out" ] || { echo "stub salmon quant: missing -o" >&2; exit 1; }
mkdir -p "$out/logs" "$out/aux_info"
mode=${STUB_SALMON_MODE:-ok}
if [ "$mode" = "fail" ]; then
    echo "salmon failure diagnostic" >&2
    exit 3
fi
printf 'quant\\n' > "$out/quant.sf"
printf 'genes\\n' > "$out/quant.genes.sf"
printf 'salmon log\\n' > "$out/logs/salmon_quant.log"
if [ "$mode" != "no-meta" ]; then
    printf '{"sample":"stub-meta"}\\n' > "$out/aux_info/meta_info.json"
fi
if [ "$mode" != "no-fmt" ]; then
    printf '{"lib":"stub-format"}\\n' > "$out/lib_format_counts.json"
fi
''')
    stub.chmod(0o755)
    return stub_dir


def run_gencode_branches():
    stub_dir = make_salmon_stub()
    pybin = TMP / "bin_py"
    pybin.mkdir(exist_ok=True)
    py = pybin / "python"
    if not py.exists():
        os.symlink(sys.executable, py)

    # salmon_index --gencode executed for true and false
    for gencode, expect_flag in (("true", True), ("false", False)):
        plan = cli_dry(None, "pseudo_aligner=salmon", "gencode=%s" % gencode)
        by = {p["name"]: p for p in plan["plan"]}
        cmd = by["quantification::salmon_index"]["command"]
        w = TMP / ("salmon_index_gencode_%s" % gencode)
        w.mkdir()
        link_repo_dirs(w)
        write(w / "results/reference/transcripts.fa", ">tx1\nACGT\n")
        write(w / "results/reference/genome.fa", ">chr1\nACGT\n")
        log = TMP / ("salmon_index_%s.log" % gencode)
        log.write_text("")
        r = run_shell(w, cmd, {"STUB_SALMON_LOG": str(log)}, path_prefix=str(stub_dir))
        check(r.returncode == 0, "salmon_index gencode=%s failed: %s" % (gencode, r.stderr[-800:]))
        args = log.read_text()
        check(("--gencode" in args) == expect_flag,
              "salmon_index gencode=%s --gencode presence wrong: %s" % (gencode, args))
        check((w / "results/reference/salmon_index/index.marker").is_file(),
              "salmon_index gencode=%s did not publish index" % gencode)

    # gtf_additional GENCODE vs default biotype, executed through fasta2gtf.py
    add_fa = TMP / "additional.fa"
    add_fa.write_text(">ERCC1\nACGTACGT\n")
    for gencode, expect in (("true", 'gene_type "transgene"'),
                            ("false", 'gene_biotype "transgene"')):
        plan = cli_dry(None, "additional_fasta=%s" % add_fa, "gencode=%s" % gencode)
        cmd = {p["name"]: p for p in plan["plan"]}["prepare_genome::gtf_additional"]["command"]
        w = TMP / ("gtf_additional_%s" % gencode)
        w.mkdir()
        link_repo_dirs(w)
        write(w / "results/reference/gtf.filtered.gtf",
              'chr1\tsrc\texon\t1\t4\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n')
        r = run_shell(w, cmd, path_prefix=str(pybin))
        check(r.returncode == 0, "gtf_additional gencode=%s failed: %s" % (gencode, r.stderr[-800:]))
        out = (w / "results/reference/gtf.processed.gtf").read_text()
        check('gene_id "g1"' in out, "gtf_additional lost input GTF line")
        check(expect in out, "gtf_additional gencode=%s missing %s in output: %s" %
              (gencode, expect, out[-500:]))

    # transcript_fasta GENCODE header preprocessing, executed; source untouched
    src = TMP / "gencode_transcripts.fa"
    src.write_text(">ENST0001.1|ENSG0001|OTTHUMG1|GENE1|-|-\nACGTACGT\n")
    before = src.read_text()
    plan = cli_dry(None, "transcript_fasta=%s" % src, "gencode=true")
    cmd = {p["name"]: p for p in plan["plan"]}["prepare_genome::transcript_fasta"]["command"]
    w = TMP / "transcript_fasta_gencode"
    w.mkdir()
    link_repo_dirs(w)
    r = run_shell(w, cmd)
    check(r.returncode == 0, "transcript_fasta gencode=true failed: %s" % r.stderr[-800:])
    out = (w / "results/reference/transcripts.fa").read_text()
    check(out.splitlines()[0] == ">ENST0001.1",
          "transcript_fasta gencode=true header not truncated: %r" % out.splitlines()[:1])
    check("ACGTACGT" in out, "transcript_fasta gencode=true lost sequence")
    check(src.read_text() == before, "transcript_fasta gencode=true modified its source")
    print("  GENCODE executed branches (salmon_index/gtf_additional/transcript_fasta) PASS")


def populate_salmon_inputs(w, entry):
    """Create the declared inputs/markers a hardened salmon_quant shell guards."""
    for raw in entry.get("inputs_expanded", []):
        rel = str(raw)
        if not rel or rel.startswith("assets/"):
            continue
        path = w / rel
        if rel.endswith(".pass"):
            write(path, "1\n")
        elif rel.endswith("/salmon_index") or path.is_dir():
            path.mkdir(parents=True, exist_ok=True)
            write(path / "index.marker", "index\n")
        else:
            write(path, "fixture\n")
    logs = w / "logs"
    write(logs / "trim_gate" / "S1.pass", "1\n")
    write(logs / "mapped_gate" / "S1.pass", "1\n")


def run_salmon_matrix():
    stub_dir = make_salmon_stub()
    plan = cli_dry(None, "pseudo_aligner=salmon")
    entries = [p for p in plan["plan"] if p["name"].startswith("quantification::salmon_quant")]
    check(len(entries) == 8, "expected 8 salmon quant plan entries, got %d: %s" %
          (len(entries), [e["name"] for e in entries]))
    for idx, entry in enumerate(sorted(entries, key=lambda e: e["name"])):
        name = entry["name"]
        cmd = entry["command"]
        outs = entry["outputs_expanded"]
        w = TMP / ("salmon_ok_%d" % idx)
        w.mkdir()
        populate_salmon_inputs(w, entry)
        # Seed stale output files to prove the rule clears its own outputs.
        stale_dir = w / (outs[0].split("/quant.sf")[0] if outs[0].endswith("quant.sf") else "results")
        write(stale_dir / "stale.txt", "STALE\n")
        log = TMP / ("salmon_ok_%d.log" % idx)
        log.write_text("")
        r = run_shell(w, cmd, {"STUB_SALMON_LOG": str(log)}, path_prefix=str(stub_dir))
        check(r.returncode == 0, "Salmon success failed for %s: %s" % (name, r.stderr[-800:]))
        check(not (stale_dir / "stale.txt").exists(),
              "Salmon stale output survived rerun for %s" % name)
        for rel in outs:
            p = w / rel
            check(p.is_file() and p.stat().st_size > 0,
                  "Salmon output missing/empty for %s: %s" % (name, rel))
        meta_outs = [o for o in outs if o.endswith("_meta_info.json")]
        fmt_outs = [o for o in outs if o.endswith("_lib_format_counts.json")]
        check(len(meta_outs) == 1 and len(fmt_outs) == 1,
              "Salmon meta/lib outputs missing from plan for %s: %s" % (name, outs))
        check("-o /" in log.read_text(),
              "Salmon %s did not write into scratch: %s" % (name, log.read_text()))

        mode = "no-meta" if idx % 2 == 0 else "no-fmt"
        wf = TMP / ("salmon_fail_%d" % idx)
        wf.mkdir()
        populate_salmon_inputs(wf, entry)
        logf = TMP / ("salmon_fail_%d.log" % idx)
        logf.write_text("")
        rf = run_shell(wf, cmd, {"STUB_SALMON_LOG": str(logf), "STUB_SALMON_MODE": mode},
                       path_prefix=str(stub_dir))
        check(rf.returncode != 0, "Salmon failure mode %s did not fail for %s" % (mode, name))
        for rel in meta_outs + fmt_outs:
            check(not (wf / rel).exists(),
                  "Salmon failure published %s for %s (%s)" % (rel, name, mode))
        check(not (wf / outs[0]).exists(),
              "Salmon failure published %s for %s (%s)" % (outs[0], name, mode))
        expected = "meta_info.json missing" if mode == "no-meta" else "lib_format_counts.json missing"
        check(expected in (rf.stdout + rf.stderr),
              "Salmon failure diagnostic %r missing for %s: %s" % (expected, name, rf.stderr[-800:]))
    print("  Salmon all-8 success + failure copies matrix PASS")


def main():
    # Run the fast targeted sections before the broad staging sweep. Mutation
    # self-tests set AUDIT_SWEEP_FAIL_FAST=1 so a targeted defect fails at the
    # first assertion instead of paying for the full 47-case sweep; normal runs
    # execute every section and assertion.
    try:
        if "strandedness" in SWEEP_ONLY:
            run_strandedness_invalid()
        if "gencode" in SWEEP_ONLY:
            run_gencode_branches()
        if "salmon" in SWEEP_ONLY:
            run_salmon_matrix()
        if "staging" in SWEEP_ONLY:
            sweep_staging_paths()
    except AuditFailure:
        pass
    if FAILURES:
        print("\n%d AUDIT SWEEP FAILURE(S)" % len(FAILURES), file=sys.stderr)
        for f in FAILURES:
            print(" -", f, file=sys.stderr)
        shutil.rmtree(TMP, ignore_errors=True)
        return 1
    print("audit_sweep_test PASS")
    shutil.rmtree(TMP, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
