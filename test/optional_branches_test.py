#!/usr/bin/env python3
"""Executed branch coverage for phase-2 optional/gated branches.

Covers, using the rendered production rule shells and deterministic tool stubs
(no network, no conda environments, no real bioinformatics binaries):
  * contaminant screening: kraken2 (default + save assignments/unassigned
    branches, report/optional-output validation, stale/rerun, failure matrix,
    scratch cleanup), bracken (-l precision, -w kraken-style report, both
    declared outputs, invalid precision, stale/rerun, failure matrix), sylph
    profile and sylph-tax (exact argv/env, single .sylphmpa output, generated
    cwd scratch cleanup, stale/rerun, failure matrix);
  * bigWig chain: genomecov forward/reverse/combined (exact bedtools/sort argv,
    numeric sorted bedGraph content, legitimate empty bedGraph, failure matrix,
    stale/rerun, unrelated outputs preserved), bedClip fw/rev/combined (numeric
    clipping, empty accepted, failure matrix), bedGraphToBigWig fw/rev/combined
    (numeric content, empty/missing rejected, failure matrix);
  * rRNA removal / BBSplit consumers: rrna_fastas_prepare (plain+gzip FASTA
    staging, blank lines/trailing no-newline manifest, manifest/entry
    inside-output guards, failure matrix), sortmerna + _bbsplit (exact argv,
    read-source twins, gzip validation, alternate .fastq.gz glob, legitimate
    empty FASTQ, failure matrix), bowtie2_align_rrna + _bbsplit (exact argv,
    .bt2/.bt2l index resolution, samtools thread count, piped failure
    propagation, empty log/BAM rejection), samtools_view_rrna and
    samtools_fastq_rrna (exact argv, numeric records, corruption/missing
    failures, legitimate empty gzip), ribodetector + _bbsplit (upstream
    `-e rrna`, read-length rounding/fallback branches, gzip validation,
    failure matrix), bbsplit (jshell timestamp staging fail-closed, exact
    bbmap argv, basename outputs, gzip/stats/log validation, failure matrix);
  * plan/gate matrix: contaminant screening modes + skip_qc; rRNA tool twins
    (sortmerna/bowtie2/ribodetector × bbsplit on/off); bigWig strandedness and
    skip_bigwig gates;
  * static shell contracts (strict mode, function-form cleanup traps,
    rule-scoped stale clearing, scratch mktemp, no masked failures or process
    substitution, upstream flags and declared outputs).

OPTIONAL_BRANCHES_ONLY=static,plan,contaminant,bigwig,rrna selects sections
(for mutation cases); OPTIONAL_BRANCHES_FAIL_FAST=1 stops on the first failure.
"""
import gzip
import json
import math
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
TMP = pathlib.Path(tempfile.mkdtemp(prefix="rnaseq-optional-branches-"))
LOG_DIR = TMP / "stublogs"
BIN_DIR = TMP / "bin"
FAILURES = []
FAIL_FAST = os.environ.get("OPTIONAL_BRANCHES_FAIL_FAST") == "1"
_ONLY = {s.strip() for s in os.environ.get("OPTIONAL_BRANCHES_ONLY", "").split(",") if s.strip()}
SECTIONS = _ONLY or {"static", "plan", "contaminant", "bigwig", "rrna"}


def _logical_cpu_count():
    """Match num_cpus::logical_cpus() (affinity, then online CPUs)."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        pass
    try:
        return max(1, os.cpu_count() or 1)
    except Exception:
        return 1


def _parse_cgroup_subsys(text):
    """Parse /proc/self/cgroup exactly like num_cpus::Subsys::load_cpu."""
    found = None
    for line in text.splitlines():
        fields = line.split(":")
        if len(fields) < 3:
            continue
        sub_systems = fields[1]
        if sub_systems == "":
            version = "v2"
        else:
            version = "v1"
            if "cpu" not in sub_systems.split(","):
                continue
        if found is not None and found[0] == "v1" and version == "v2":
            continue
        # Use the same 3rd split field num_cpus reads (fields.next()).
        found = (version, fields[2])
    return found


def _parse_mountinfo_cpu(text, version):
    """Return (root, mount_point) for the cpu cgroup mount, like num_cpus."""
    for line in text.splitlines():
        fields = line.split(" ")
        if len(fields) < 7:
            continue
        mnt_root, mnt_point = fields[3], fields[4]
        try:
            sep = fields.index("-", 5)
        except ValueError:
            continue
        if sep + 1 >= len(fields):
            continue
        fstype = fields[sep + 1]
        if version == "v1":
            if fstype != "cgroup":
                continue
            if sep + 3 >= len(fields):
                continue
            super_opts = fields[sep + 3]
            if "cpu" not in super_opts.split(","):
                continue
        elif version == "v2":
            if fstype != "cgroup2":
                continue
        else:
            continue
        return mnt_root, mnt_point
    return None


def _cgroup_quota_cpus(cgroup_dir, version):
    """Read only the process's own cgroup dir (num_cpus does not walk up)."""
    d = pathlib.Path(cgroup_dir)
    try:
        if version == "v1":
            quota_s = d.joinpath("cpu.cfs_quota_us").read_text().strip()
            period_s = d.joinpath("cpu.cfs_period_us").read_text().strip()
            if not (quota_s.isdigit() and period_s.isdigit()):
                return None
            quota, period = int(quota_s), int(period_s)
        elif version == "v2":
            raw = d.joinpath("cpu.max").read_text()
            first = raw.splitlines()[0] if raw.splitlines() else ""
            parts = first.split(" ")
            if len(parts) < 2 or not (parts[0].isdigit() and parts[1].isdigit()):
                return None
            quota, period = int(parts[0]), int(parts[1])
        else:
            return None
    except (OSError, ValueError):
        return None
    if period == 0:
        return None
    # num_cpus uses ceil(quota_us / period_us) to saturate available CPUs.
    return math.ceil(quota / period)


def _detect_effective_threads(cgroup_text=None, mountinfo_text=None,
                              fs_root="/", logical=None):
    """Mirror num_cpus::get(): cgroup quota (own cgroup only) capped by logical CPUs."""
    if logical is None:
        logical = _logical_cpu_count()
    logical = max(1, logical)
    if cgroup_text is None or mountinfo_text is None:
        try:
            cgroup_text = cgroup_text if cgroup_text is not None else pathlib.Path("/proc/self/cgroup").read_text()
            mountinfo_text = mountinfo_text if mountinfo_text is not None else pathlib.Path("/proc/self/mountinfo").read_text()
        except OSError:
            return logical
    subsys = _parse_cgroup_subsys(cgroup_text)
    if subsys is None:
        return logical
    version, base = subsys
    mount = _parse_mountinfo_cpu(mountinfo_text, version)
    if mount is None:
        return logical
    mnt_root, mnt_point = mount
    try:
        rel = pathlib.PurePosixPath(base).relative_to(pathlib.PurePosixPath(mnt_root))
    except ValueError:
        return logical
    if fs_root in ("", "/"):
        root = pathlib.Path("/")
        mnt_path = pathlib.Path(mnt_point)
    else:
        root = pathlib.Path(fs_root)
        mnt_path = root / mnt_point.lstrip("/")
    cgroup_dir = mnt_path if str(rel) in ("", ".") else mnt_path / rel
    quota = _cgroup_quota_cpus(cgroup_dir, version)
    if quota is None or quota <= 0:
        return logical
    return max(1, min(quota, logical))


def _effective_threads_value(declared, **kwargs):
    return min(declared, max(1, _detect_effective_threads(**kwargs)))


def expected_effective_threads(declared):
    """Mirror the engine's machine clamp for `{effective_threads}`.

    Rules that use `{effective_threads}` (kraken2, sylph_profile) render
    min(declared, detected CPUs); GitHub runners detect fewer CPUs than a
    developer host, so a literal 8 would fail on CI.  Match num_cpus::get()
    (affinity plus the process's own cgroup v1/v2 CPU quota, ceil division).
    """
    return str(_effective_threads_value(declared))


def _thread_clamp_self_test():
    """Unit checks for the num_cpus mirror (including malformed cgroup inputs)."""
    import tempfile
    with tempfile.TemporaryDirectory(prefix="thread-clamp-") as td:
        root = pathlib.Path(td)
        cg = root / "sys/fs/cgroup/work"
        cg.mkdir(parents=True)
        cg_text = "0::/work\n"
        mi_v2 = "30 25 0:26 / /sys/fs/cgroup rw,nosuid - cgroup2 cgroup2 rw\n"
        (cg / "cpu.max").write_text("250000 100000\n")
        check(_detect_effective_threads(cg_text, mi_v2, fs_root=root, logical=8) == 3,
              "thread clamp helper: v2 quota ceiling != 3")
        check(_detect_effective_threads(cg_text, mi_v2, fs_root=root, logical=2) == 2,
              "thread clamp helper: v2 quota did not cap to logical")
        # Ancestor cpu.max must be ignored (num_cpus reads the process cgroup only).
        (root / "sys/fs/cgroup/cpu.max").write_text("100000 100000\n")
        check(_detect_effective_threads(cg_text, mi_v2, fs_root=root, logical=8) == 3,
              "thread clamp helper: ancestor cpu.max leaked into quota")
        for bad in ["", "100000", "garbage 100000", "100000 0",
                    "100000  100000", "max 100000", " 100000 100000"]:
            (cg / "cpu.max").write_text(bad)
            check(_parse_cgroup_subsys(cg_text) is not None,
                  "thread clamp helper: cgroup subsys parse broke")
            check(_detect_effective_threads(cg_text, mi_v2, fs_root=root,
                                            logical=8) == 8,
                  "thread clamp helper: malformed cpu.max %r did not fall back" % bad)
        # v1 quota/period with ceiling and super_opts cpu filtering; v1 wins v2.
        # mount root /docker maps base /docker/abc to mount_point + "abc"
        cg1 = root / "sys/fs/cgroup/cpu,cpuacct/abc"
        cg1.mkdir(parents=True)
        (cg1 / "cpu.cfs_quota_us").write_text("250000\n")
        (cg1 / "cpu.cfs_period_us").write_text("100000\n")
        (cg1 / "cpu.max").write_text("100000 100000\n")
        cg1_text = "11:cpu,cpuacct:/docker/abc\n0::/work\n"
        mi_v1 = ("30 25 0:26 /docker /sys/fs/cgroup/cpu,cpuacct rw - "
                 "cgroup cgroup rw,cpu,cpuacct\n")
        check(_detect_effective_threads(cg1_text, mi_v1, fs_root=root, logical=8) == 3,
              "thread clamp helper: v1 quota ceiling/wiring wrong")
        check(_detect_effective_threads(cg1_text, mi_v1, fs_root=root, logical=2) == 2,
              "thread clamp helper: v1 quota did not cap to logical")
        for q, p in [("0", "100000"), ("-1", "100000"), ("100000", "0")]:
            (cg1 / "cpu.cfs_quota_us").write_text(q + "\n")
            (cg1 / "cpu.cfs_period_us").write_text(p + "\n")
            check(_detect_effective_threads(cg1_text, mi_v1, fs_root=root,
                                            logical=8) == 8,
                  "thread clamp helper: v1 %r/%r did not fall back" % (q, p))
        # Non-cpu v1 mount is skipped; root mismatch falls back to logical.
        mi_no_cpu = ("30 25 0:26 /docker /sys/fs/cgroup/cpu rw - "
                     "cgroup cgroup rw,memory\n")
        check(_detect_effective_threads(cg1_text, mi_no_cpu, fs_root=root,
                                        logical=8) == 8,
              "thread clamp helper: non-cpu v1 mount accepted")
        mi_other_root = ("30 25 0:26 /other /sys/fs/cgroup/cpu,cpuacct rw - "
                         "cgroup cgroup rw,cpu\n")
        check(_detect_effective_threads(cg1_text, mi_other_root, fs_root=root,
                                        logical=8) == 8,
              "thread clamp helper: mismatched mount root accepted")
        # Declaration cap.
        (cg / "cpu.max").write_text("400000 100000\n")
        check(_effective_threads_value(3, cgroup_text=cg_text,
                                       mountinfo_text=mi_v2, fs_root=root,
                                       logical=8) == 3,
              "thread clamp helper: declared cap not applied")
        check(_effective_threads_value(8, cgroup_text="0::/missing\n",
                                       mountinfo_text=mi_v2, fs_root=root,
                                       logical=8) == 8,
              "thread clamp helper: missing cgroup dir did not fall back")
    print("  thread clamp helper unit checks PASS")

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
    if isinstance(text, bytes):
        path.write_bytes(text)
    else:
        path.write_text(text)
    return path


def set_config(text, key, rhs):
    pattern = re.compile(r"(?m)^%s = .*$" % re.escape(key))
    assert pattern.search(text), "config key missing: %s" % key
    return pattern.sub("%s = %s" % (key, rhs), text, count=1)


def read_calls(tool):
    p = LOG_DIR / (tool + ".jsonl")
    if not p.exists():
        return []
    return [json.loads(line) for line in p.read_text().splitlines() if line.strip()]


def reset_logs():
    for p in LOG_DIR.glob("*.jsonl"):
        p.unlink()


def dry_plan(overrides, cwd=None):
    p = subprocess.run(
        [OXO, "dry-run", "--json", "--samples", "first:1", "main.oxoflow"] + list(overrides),
        cwd=cwd or ROOT, capture_output=True, text=True, timeout=360,
    )
    if p.returncode != 0:
        raise RuntimeError("dry-run failed for %s: %s"
                           % (overrides, (p.stderr + p.stdout)[-1500:]))
    return {x["name"]: x for x in json.loads(p.stdout)["plan"]}


_PLAN_CACHE = {}


def plan_for(overrides):
    key = tuple(overrides)
    if key not in _PLAN_CACHE:
        _PLAN_CACHE[key] = dry_plan(overrides)
    return _PLAN_CACHE[key]


def rule_cmd(overrides, name):
    by = plan_for(overrides)
    check(name in by, "rule %s missing from plan %s" % (name, overrides))
    if name not in by:
        raise TestFailure("missing rule " + name)
    return by[name]["command"]


def is_run(by, name):
    return by.get(name, {}).get("status") == "run"


def new_work(name):
    w = (TMP / ("work_" + name)).resolve()
    w.mkdir(parents=True, exist_ok=True)
    if not (w / "scripts").exists():
        os.symlink(ROOT / "scripts", w / "scripts")
    return w


def new_tmpdir(name):
    d = (TMP / ("tmpdir_" + name)).resolve()
    d.mkdir(parents=True, exist_ok=True)
    return d


def run_shell(w, command, env_extra=None, tmpdir=None, timeout=120):
    script = w / ".run.sh"
    script.write_text(command)
    env = dict(os.environ)
    env["PATH"] = "%s:%s" % (BIN_DIR, env.get("PATH", ""))
    env["STUB_LOG_DIR"] = str(LOG_DIR)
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


def check_tmpdir_empty(d, label):
    entries = sorted(p.name for p in pathlib.Path(d).iterdir())
    check(entries == [], "%s: scratch directory not cleaned (%r)" % (label, entries))


def gz_bytes(text):
    return gzip.compress(text.encode() if isinstance(text, str) else text)


def gz_text(path):
    return gzip.decompress(pathlib.Path(path).read_bytes()).decode()


def seed(path, text="STALE\n"):
    return write(path, text)


def check_outputs_absent(paths, label):
    for p in paths:
        check(not pathlib.Path(p).exists(), "%s: output survived failure: %s" % (label, p))


def run_ok(w, cmd, label, tmpdir, env=None):
    reset_logs()
    p = run_shell(w, cmd, env, tmpdir)
    check(p.returncode == 0, "%s: shell failed rc=%s: %s"
          % (label, p.returncode, (p.stderr or p.stdout)[-1000:]))
    check_tmpdir_empty(tmpdir, label)
    return p


def run_fail(w, cmd, label, tmpdir, token=None, env=None):
    reset_logs()
    p = run_shell(w, cmd, env, tmpdir)
    text = (p.stdout or "") + (p.stderr or "")
    check(p.returncode != 0, "%s: shell unexpectedly succeeded" % label)
    if token is not None:
        check(token in text, "%s: error token %r missing: %r" % (label, token, text[-1000:]))
    check_tmpdir_empty(tmpdir, label)
    return p


# ---------------------------------------------------------------------------
# Stubs
# ---------------------------------------------------------------------------
STUB_KRAKEN2 = r'''#!/usr/bin/env python3
import json, os, pathlib, sys
led = os.environ.get("STUB_LOG_DIR")
if led:
    with open(os.path.join(led, "kraken2.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd()}) + "\n")
args = sys.argv[1:]
mode = os.environ.get("STUB_KRAKEN2_MODE", "ok")
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
report = opt("--report")
out = opt("--output")
uncl = opt("--unclassified-out")
reads = args[args.index("--paired") + 1:] if "--paired" in args else []
for r in reads:
    p = pathlib.Path(r)
    if not p.is_file() or p.stat().st_size == 0:
        sys.stderr.write("stub kraken2: missing read %s\n" % r)
        sys.exit(2)
def wplain(path, data):
    pathlib.Path(path).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(path).write_bytes(data)
# Kraken2 2.1.6 writes --unclassified-out as PLAIN FASTQ even with
# --gzip-compressed (which only decompresses inputs); emulate that contract.
if uncl and (uncl.endswith(".gz") or "#" not in uncl):
    sys.stderr.write(
        "stub kraken2: --unclassified-out must be a plain .fastq '#' template "
        "(Kraken2 2.1.6 does not gzip FASTQ output): %s\n" % uncl)
    sys.exit(4)
if mode == "fail":
    if report:
        pathlib.Path(report).write_text("partial report\n")
    sys.stderr.write("stub kraken2 failure diagnostic\n")
    sys.exit(3)
if mode != "missing" and report:
    pathlib.Path(report).parent.mkdir(parents=True, exist_ok=True)
    if mode == "empty":
        pathlib.Path(report).write_text("")
    else:
        pathlib.Path(report).write_text(
            " 99.00\t10\t10\tS\t1\tS1\tcontaminant\n"
            "  1.00\t0\t0\tS1\t12960\tS1\tunclassified\n")
if out and out != "/dev/null":
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    if mode == "empty_classified":
        pathlib.Path(out).write_text("")
    else:
        pathlib.Path(out).write_text("C\tread1\t1\t1\tS1\n")
if uncl:
    p = pathlib.Path(uncl)
    def mate(suffix):
        return p.with_name(p.name.replace("#", suffix))
    if mode == "missing_unclassified":
        wplain(mate("_1"), b"@r/1\nA\n+\nI\n")
    elif mode == "empty_unclassified":
        wplain(mate("_1"), b"")
        wplain(mate("_2"), b"")
    else:
        wplain(mate("_1"), b"@r/1\nA\n+\nI\n")
        wplain(mate("_2"), b"@r/2\nA\n+\nI\n")
'''

STUB_PIGZ = r'''#!/usr/bin/env python3
import gzip, json, os, pathlib, sys
led = os.environ.get("STUB_LOG_DIR")
if led:
    with open(os.path.join(led, "pigz.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd()}) + "\n")
args = sys.argv[1:]
mode = os.environ.get("STUB_PIGZ_MODE", "ok")
def test_gz(files):
    for name in files:
        p = pathlib.Path(name)
        try:
            if not p.is_file():
                raise OSError("missing")
            gzip.decompress(p.read_bytes())
        except (OSError, EOFError, ValueError) as exc:
            sys.stderr.write("stub pigz: not valid gzip: %s (%s)\n" % (name, exc))
            return 1
    return 0
if "-t" in args:
    files = [a for a in args if a != "-t"]
    sys.exit(test_gz(files))
threads = None
files = []
i = 0
while i < len(args):
    if args[i] == "-p" and i + 1 < len(args):
        threads = args[i + 1]
        i += 2
        continue
    if args[i].startswith("-"):
        sys.stderr.write("stub pigz: unsupported flag %s\n" % args[i])
        sys.exit(2)
    files.append(args[i])
    i += 1
if not threads or not files:
    sys.stderr.write("stub pigz: expected -p N and files\n")
    sys.exit(2)
if mode == "fail":
    first = pathlib.Path(files[0])
    first.with_name(first.name + ".gz").write_bytes(b"partial")
    sys.stderr.write("stub pigz failure diagnostic\n")
    sys.exit(3)
for name in files:
    p = pathlib.Path(name)
    if not p.is_file():
        sys.stderr.write("stub pigz: missing input %s\n" % name)
        sys.exit(2)
    data = p.read_bytes()
    gz = p.with_name(p.name + ".gz")
    if mode == "corrupt":
        gz.write_bytes(b"not-a-gzip-stream")
    else:
        gz.write_bytes(gzip.compress(data))
    p.unlink()
sys.exit(0)
'''

STUB_BRACKEN = r'''#!/usr/bin/env python3
import json, os, pathlib, sys
led = os.environ.get("STUB_LOG_DIR")
if led:
    with open(os.path.join(led, "bracken.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd()}) + "\n")
args = sys.argv[1:]
mode = os.environ.get("STUB_BRACKEN_MODE", "ok")
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
inp, out, rep = opt("-i"), opt("-o"), opt("-w")
if not inp or not pathlib.Path(inp).is_file() or pathlib.Path(inp).stat().st_size == 0:
    sys.stderr.write("stub bracken: missing input report %s\n" % inp)
    sys.exit(2)
def w(path, text):
    if path:
        pathlib.Path(path).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(path).write_text(text)
if mode == "fail":
    w(out, "partial\n")
    sys.stderr.write("stub bracken failure diagnostic\n")
    sys.exit(3)
if mode not in ("empty_tsv", "missing_tsv"):
    w(out, "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
           "S1_species\t123\tS\t10\t2\t12\t0.6000\n")
elif mode == "empty_tsv":
    w(out, "")
if mode not in ("empty_report", "missing_report"):
    if mode != "missing_tsv":
        w(rep, "  12\t12\tS\t1\tS1_species\tS1\n")
elif mode == "empty_report":
    w(rep, "")
'''

STUB_SYLPH = r'''#!/usr/bin/env python3
import json, os, pathlib, sys
led = os.environ.get("STUB_LOG_DIR")
if led:
    with open(os.path.join(led, "sylph.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd()}) + "\n")
args = sys.argv[1:]
mode = os.environ.get("STUB_SYLPH_MODE", "ok")
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
if not args or args[0] != "profile":
    sys.stderr.write("stub sylph: expected profile subcommand\n")
    sys.exit(2)
db = opt("-u")
if not db or not pathlib.Path(db).exists():
    sys.stderr.write("stub sylph: missing db %s\n" % db)
    sys.exit(2)
for flag in ("-1", "-2"):
    p = pathlib.Path(opt(flag) or "")
    if not p.is_file() or p.stat().st_size == 0:
        sys.stderr.write("stub sylph: missing reads %s\n" % p)
        sys.exit(2)
out = opt("-o")
if mode == "fail":
    if out:
        pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(out).write_text("partial\n")
    sys.stderr.write("stub sylph failure diagnostic\n")
    sys.exit(4)
if mode != "missing":
    if out:
        pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
        if mode == "empty":
            pathlib.Path(out).write_text("")
        else:
            pathlib.Path(out).write_text(
                "#Sylph profile v0.9\n"
                "S1_species\t123\tS1_db\t10\t1000\n")
'''

STUB_SYLPH_TAX = r'''#!/usr/bin/env python3
import json, os, pathlib, sys
led = os.environ.get("STUB_LOG_DIR")
tax_env = os.environ.get("SYLPH_TAXONOMY_CONFIG")
if led:
    with open(os.path.join(led, "sylphtax.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd(),
                            "taxonomy_env": tax_env}) + "\n")
args = sys.argv[1:]
mode = os.environ.get("STUB_SYLPH_TAX_MODE", "ok")
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
if not args or args[0] != "taxprof":
    sys.stderr.write("stub sylph-tax: expected taxprof subcommand\n")
    sys.exit(2)
profile = args[1] if len(args) > 1 else ""
tax = opt("-t")
for label, p in (("profile", profile), ("taxonomy", tax)):
    if not p or not pathlib.Path(p).is_file() or pathlib.Path(p).stat().st_size == 0:
        sys.stderr.write("stub sylph-tax: missing %s %s\n" % (label, p))
        sys.exit(2)
if tax_env != tax:
    sys.stderr.write("stub sylph-tax: SYLPH_TAXONOMY_CONFIG %r != -t %r\n" % (tax_env, tax))
    sys.exit(2)
if mode == "fail":
    pathlib.Path("S1.sylphmpa").write_text("partial\n")
    sys.stderr.write("stub sylph-tax failure diagnostic\n")
    sys.exit(5)
content = "#taxonomy_profile\nS1\td__Bacteria\t100.0\n"
if mode == "missing":
    sys.exit(0)
if mode == "multiple":
    pathlib.Path("S1.sylphmpa").write_text(content)
    pathlib.Path("S2.sylphmpa").write_text(content)
elif mode == "empty":
    pathlib.Path("S1.sylphmpa").write_text("")
else:
    pathlib.Path("S1.sylphmpa").write_text(content)
'''

STUB_BEDTOOLS = r'''#!/usr/bin/env python3
import json, os, pathlib, sys
led = os.environ.get("STUB_LOG_DIR")
if led:
    with open(os.path.join(led, "bedtools.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd()}) + "\n")
args = sys.argv[1:]
mode = os.environ.get("STUB_BEDTOOLS_MODE", "ok")
if not args or args[0] != "genomecov" or "-ibam" not in args:
    sys.stderr.write("stub bedtools: expected genomecov -ibam\n")
    sys.exit(2)
bam = args[args.index("-ibam") + 1]
p = pathlib.Path(bam)
if not p.is_file() or p.stat().st_size == 0:
    sys.stderr.write("stub bedtools: missing bam %s\n" % bam)
    sys.exit(2)
if mode == "fail":
    sys.stdout.write("chr1\t0\t5\t1\n")
    sys.stderr.write("stub bedtools failure diagnostic\n")
    sys.exit(6)
if mode == "empty":
    sys.exit(0)
strand = args[args.index("-strand") + 1] if "-strand" in args else None
if strand == "+":
    sys.stdout.write("chr2\t5\t10\t2\nchr1\t20\t30\t1\nchr1\t5\t10\t3\n")
elif strand == "-":
    sys.stdout.write("chr2\t0\t5\t4\nchr1\t10\t20\t1\n")
else:
    sys.stdout.write("chr2\t5\t10\t2\nchr1\t5\t10\t3\nchr1\t20\t30\t1\n")
'''

STUB_SORT = r'''#!/usr/bin/env python3
import json, os, pathlib, sys
led = os.environ.get("STUB_LOG_DIR")
args = sys.argv[1:]
if led:
    with open(os.path.join(led, "sort.jsonl"), "a") as f:
        f.write(json.dumps({"argv": args, "cwd": os.getcwd(),
                            "lc_all": os.environ.get("LC_ALL")}) + "\n")
mode = os.environ.get("STUB_SORT_MODE", "ok")
if args != ["--parallel=1", "--buffer-size=3G", "-k1,1", "-k2,2n"]:
    sys.stderr.write("stub sort: unexpected args %r\n" % (args,))
    sys.exit(2)
data = sys.stdin.read()
if mode == "fail":
    sys.stderr.write("stub sort failure diagnostic\n")
    sys.exit(7)
lines = [l for l in data.splitlines() if l != ""]
def key(line):
    f = line.split("\t")
    return (f[0], int(f[1]) if len(f) > 1 else 0)
lines.sort(key=key)
if lines:
    sys.stdout.write("\n".join(lines) + "\n")
'''

STUB_BEDCLIP = r'''#!/usr/bin/env python3
import json, os, pathlib, sys
led = os.environ.get("STUB_LOG_DIR")
if led:
    with open(os.path.join(led, "bedClip.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd()}) + "\n")
args = sys.argv[1:]
mode = os.environ.get("STUB_BEDCLIP_MODE", "ok")
if len(args) != 3:
    sys.stderr.write("stub bedClip: expected 3 args\n")
    sys.exit(2)
inp, sizes, out = args
p = pathlib.Path(inp)
if not p.is_file():
    sys.stderr.write("stub bedClip: missing input %s\n" % inp)
    sys.exit(2)
s = pathlib.Path(sizes)
if not s.is_file() or s.stat().st_size == 0:
    sys.stderr.write("stub bedClip: missing sizes %s\n" % sizes)
    sys.exit(2)
chrom = {}
for line in s.read_text().splitlines():
    f = line.split()
    if len(f) >= 2:
        chrom[f[0]] = int(f[1])
plain = {}
if mode == "fail":
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(out).write_text("partial\n")
    sys.stderr.write("stub bedClip failure diagnostic\n")
    sys.exit(8)
if mode == "missing_output":
    sys.exit(0)
if mode == "empty" or p.stat().st_size == 0:
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(out).write_text("")
    sys.exit(0)
out_lines = []
for line in p.read_text().splitlines():
    f = line.split()
    if len(f) < 4 or f[0] not in chrom:
        continue
    start, end = int(f[1]), int(f[2])
    end = min(end, chrom[f[0]])
    if start < end:
        out_lines.append("%s\t%d\t%d\t%s" % (f[0], start, end, f[3]))
pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
pathlib.Path(out).write_text("\n".join(out_lines) + ("\n" if out_lines else ""))
'''

STUB_BIGWIG = r'''#!/usr/bin/env python3
import json, os, pathlib, sys
led = os.environ.get("STUB_LOG_DIR")
if led:
    with open(os.path.join(led, "bedGraphToBigWig.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd()}) + "\n")
args = sys.argv[1:]
mode = os.environ.get("STUB_BEDGRAPHTOBIGWIG_MODE", "ok")
if len(args) != 3:
    sys.stderr.write("stub bedGraphToBigWig: expected 3 args\n")
    sys.exit(2)
graph, sizes, out = args
p = pathlib.Path(graph)
if not p.is_file():
    sys.stderr.write("stub bedGraphToBigWig: missing graph %s\n" % graph)
    sys.exit(2)
s = pathlib.Path(sizes)
if not s.is_file() or s.stat().st_size == 0:
    sys.stderr.write("stub bedGraphToBigWig: missing sizes %s\n" % sizes)
    sys.exit(2)
if mode == "fail":
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(out).write_text("partial\n")
    sys.stderr.write("stub bedGraphToBigWig failure diagnostic\n")
    sys.exit(9)
if mode == "missing":
    sys.exit(0)
if mode == "empty":
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(out).write_text("")
    sys.exit(0)
lines = [l for l in p.read_text().splitlines() if l.strip()]
if not lines:
    sys.stderr.write("stub bedGraphToBigWig: empty bedGraph has no data\n")
    sys.exit(10)
pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
pathlib.Path(out).write_text(
    "BIGWIG_MAGIC\tlines=%d\tfirst=%s\n" % (len(lines), lines[0]))
'''

STUB_SORTMERNA = r'''#!/usr/bin/env python3
import gzip, json, os, pathlib, sys
led = os.environ.get("STUB_LOG_DIR")
if led:
    with open(os.path.join(led, "sortmerna.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd()}) + "\n")
args = sys.argv[1:]
mode = os.environ.get("STUB_SORTMERNA_MODE", "ok")
def opt(flag, default=None):
    return args[args.index(flag) + 1] if flag in args else default
refs = []
for i, a in enumerate(args):
    if a == "--ref":
        refs.append(args[i + 1])
reads = []
for i, a in enumerate(args):
    if a == "--reads":
        reads.append(args[i + 1])
idx = opt("--idx-dir")
workdir = opt("--workdir", ".")
if not refs or not all(pathlib.Path(r).is_file() and pathlib.Path(r).stat().st_size > 0 for r in refs):
    sys.stderr.write("stub sortmerna: missing refs %r\n" % (refs,))
    sys.exit(2)
if not idx or not pathlib.Path(idx).is_dir():
    sys.stderr.write("stub sortmerna: missing idx dir %s\n" % idx)
    sys.exit(2)
if len(reads) != 2 or not all(pathlib.Path(r).is_file() and pathlib.Path(r).stat().st_size > 0 for r in reads):
    sys.stderr.write("stub sortmerna: missing reads %r\n" % (reads,))
    sys.exit(2)
if os.path.realpath(workdir) != os.getcwd():
    sys.stderr.write("stub sortmerna: workdir %s != cwd %s\n" % (workdir, os.getcwd()))
    sys.exit(2)
other = opt("--other", "non_rRNA_reads")
aligned = opt("--aligned", "rRNA_reads")
def wgz(path, data):
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(gzip.compress(data))
ext = ".fastq.gz" if mode == "fastq_ext" else ".fq.gz"
fwd = other + "_fwd" + ext
rev = other + "_rev" + ext
log = aligned + ".log"
if mode == "fail":
    wgz(fwd, b"@partial/1\nA\n+\nI\n")
    sys.stderr.write("stub sortmerna failure diagnostic\n")
    sys.exit(11)
fwd_data = b"@S1_non_rRNA/1\nACGT\n+\nIIII\n"
rev_data = b"@S1_non_rRNA/2\nTGCA\n+\nIIII\n"
if mode == "empty_file":
    pathlib.Path(fwd).write_bytes(b"")
    wgz(rev, rev_data)
elif mode == "corrupt_gz":
    pathlib.Path(fwd).write_bytes(b"not-a-gzip-stream")
    wgz(rev, rev_data)
elif mode == "missing_rev":
    wgz(fwd, fwd_data)
elif mode == "multiple_fwd":
    wgz(fwd, fwd_data)
    wgz(other + "_fwd.fastq.gz", fwd_data)
    wgz(rev, rev_data)
elif mode == "ok_empty_reads":
    wgz(fwd, b"")
    wgz(rev, b"")
elif mode == "missing_log":
    wgz(fwd, fwd_data)
    wgz(rev, rev_data)
    sys.exit(0)
else:
    wgz(fwd, fwd_data)
    wgz(rev, rev_data)
if mode == "empty_log":
    pathlib.Path(log).write_text("")
else:
    pathlib.Path(log).write_text(
        "total_reads=10\nrRNA_reads=4\nnon_rRNA_reads=6\n")
'''

STUB_BOWTIE2 = r'''#!/usr/bin/env python3
import json, os, pathlib, sys
led = os.environ.get("STUB_LOG_DIR")
if led:
    with open(os.path.join(led, "bowtie2.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd()}) + "\n")
args = sys.argv[1:]
mode = os.environ.get("STUB_BOWTIE2_MODE", "ok")
def opt(flag, default=None):
    return args[args.index(flag) + 1] if flag in args else default
idx = opt("-x")
r1, r2 = opt("-1"), opt("-2")
ok_idx = False
if idx:
    for ext in (".rev.1.bt2", ".rev.1.bt2l"):
        if pathlib.Path(idx + ext).is_file():
            ok_idx = True
if not ok_idx:
    sys.stderr.write("stub bowtie2: missing index %s\n" % idx)
    sys.exit(2)
for r in (r1, r2):
    p = pathlib.Path(r or "")
    if not p.is_file() or p.stat().st_size == 0:
        sys.stderr.write("stub bowtie2: missing reads %s\n" % r)
        sys.exit(2)
if mode == "fail":
    sys.stdout.write("@HD\tVN:1.6\tSO:unsorted\n")
    sys.stderr.write("stub bowtie2 failure diagnostic\n")
    sys.exit(12)
if mode != "empty_log":
    sys.stderr.write(
        "10 reads; of these:\n"
        "  6 (60.00%) aligned 0 times\n"
        "  4 (40.00%) aligned 1 time\n")
sys.stdout.write(
    "@HD\tVN:1.6\tSO:unsorted\n"
    "r1\t99\tchr1\t10\t42\t4M\t=\t20\t14\tACGT\tIIII\n"
    "r2\t99\tchr1\t20\t42\t4M\t=\t10\t-14\tTGCA\tIIII\n")
'''

STUB_SAMTOOLS = r'''#!/usr/bin/env python3
import gzip, json, os, pathlib, re, sys
led = os.environ.get("STUB_LOG_DIR")
args = sys.argv[1:]
sub = args[0] if args else ""
if led:
    with open(os.path.join(led, "samtools.jsonl"), "a") as f:
        f.write(json.dumps({"argv": args, "cwd": os.getcwd()}) + "\n")
mode = os.environ.get("STUB_SAMTOOLS_MODE", "ok")
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
def gz_write(path, text):
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(gzip.compress(text.encode()))
if sub == "view":
    threads = opt("--threads") or "1"
    flag = opt("-f") or "0"
    out = opt("-o")
    inp = args[-1]
    if mode == "fail":
        sys.stderr.write("stub samtools view failure diagnostic\n")
        sys.exit(13)
    if inp == "-":
        data = sys.stdin.read()
        lines = [l for l in data.splitlines() if l.strip()]
        content = ("BAM_MAGIC\n"
                   "threads=%s\n"
                   "first=%s\n"
                   "source_lines=%d\n"
                   "PAIRS=2\n" % (threads, lines[0] if lines else "", len(lines)))
    else:
        p = pathlib.Path(inp)
        if not p.is_file() or p.stat().st_size == 0:
            sys.stderr.write("stub samtools view: missing input %s\n" % inp)
            sys.exit(2)
        data = p.read_text()
        m = re.search(r"^PAIRS=(\d+)$", data, re.M)
        pairs = m.group(1) if m else "0"
        lines = [l for l in data.splitlines() if l.strip()]
        content = ("UNMAPPED_BAM\n"
                   "threads=%s\n"
                   "flag=%s\n"
                   "source=%s\n"
                   "input_PAIRS=%s\n"
                   "source_lines=%d\n"
                   "PAIRS=%s\n" % (threads, flag, p.name, pairs, len(lines), pairs))
    if mode == "empty_output":
        if out:
            pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
            pathlib.Path(out).write_bytes(b"")
        sys.exit(0)
    if mode == "missing_output":
        sys.exit(0)
    if out:
        pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(out).write_text(content)
    else:
        sys.stdout.write(content)
    sys.exit(0)
if sub == "fastq":
    threads = opt("--threads") or "1"
    p0, p1, p2, ps = opt("-0"), opt("-1"), opt("-2"), opt("-s")
    value_flags = {"--threads", "-0", "-1", "-2", "-s"}
    inp = None
    skip = False
    for a in args[1:]:
        if skip:
            skip = False
            continue
        if a in value_flags:
            skip = True
            continue
        if a.startswith("-"):
            continue
        inp = a
        break
    if not inp or not pathlib.Path(inp).is_file() or pathlib.Path(inp).stat().st_size == 0:
        sys.stderr.write("stub samtools fastq: missing input %s\n" % inp)
        sys.exit(2)
    data = pathlib.Path(inp).read_text()
    m = re.search(r"^PAIRS=(\d+)$", data, re.M)
    n = int(m.group(1)) if m else 2
    sample = pathlib.Path(inp).name.split(".")[0]
    if mode == "fail":
        if p1:
            gz_write(p1, "")
        sys.stderr.write("stub samtools fastq failure diagnostic\n")
        sys.exit(14)
    def recs(mate):
        return "".join("@%s_unmapped_pair%d/%s\nACGT\n+\nIIII\n"
                       % (sample, i, mate) for i in range(1, n + 1))
    if p0:
        gz_write(p0, "")
    if ps:
        gz_write(ps, "")
    if mode == "missing_1":
        gz_write(p2, recs("2"))
        sys.exit(0)
    if mode == "missing_2":
        gz_write(p1, recs("1"))
        sys.exit(0)
    if mode == "corrupt_gz":
        pathlib.Path(p1).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(p1).write_bytes(b"not-a-gzip-stream")
        gz_write(p2, recs("2"))
        sys.exit(0)
    if mode == "zero_2":
        gz_write(p1, recs("1"))
        pathlib.Path(p2).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(p2).write_bytes(b"")
        sys.exit(0)
    if mode == "empty_gz":
        gz_write(p1, "")
        gz_write(p2, "")
        sys.exit(0)
    gz_write(p1, recs("1"))
    gz_write(p2, recs("2"))
    sys.exit(0)
sys.stderr.write("stub samtools: unexpected subcommand %s\n" % sub)
sys.exit(2)
'''

STUB_RIBODETECTOR = r'''#!/usr/bin/env python3
import gzip, json, os, pathlib, sys
led = os.environ.get("STUB_LOG_DIR")
if led:
    with open(os.path.join(led, "ribodetector_cpu.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd()}) + "\n")
args = sys.argv[1:]
mode = os.environ.get("STUB_RIBODETECTOR_MODE", "ok")
def opt(flag, n=1):
    i = args.index(flag) if flag in args else -1
    if i < 0:
        return None if n == 1 else []
    return args[i + 1] if n == 1 else args[i + 1:i + 1 + n]
reads = opt("-i", 2) or []
outs = opt("-o", 2) or []
length = opt("-l")
log = opt("--log")
for r in reads:
    p = pathlib.Path(r)
    if not p.is_file() or p.stat().st_size == 0:
        sys.stderr.write("stub ribodetector: missing reads %s\n" % r)
        sys.exit(2)
if len(outs) != 2 or not length or not log:
    sys.stderr.write("stub ribodetector: bad -o/-l/--log\n")
    sys.exit(2)
def wgz(path, data):
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(gzip.compress(data))
if mode == "fail":
    if outs:
        wgz(outs[0], b"@partial/1\nA\n+\nI\n")
    sys.stderr.write("stub ribodetector failure diagnostic\n")
    sys.exit(15)
if mode == "missing_o2":
    wgz(outs[0], b"@S1_nonrRNA/1\nACGT\n+\nIIII\n")
    pathlib.Path(log).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(log).write_text("total_reads=10\nrRNA_reads=2\nnon_rRNA_reads=8\nread_length=%s\n" % length)
    sys.exit(0)
if mode == "empty_out":
    pathlib.Path(outs[0]).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(outs[0]).write_text("")
    wgz(outs[1], b"@S1_nonrRNA/2\nTGCA\n+\nIIII\n")
elif mode == "corrupt_gz":
    pathlib.Path(outs[0]).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(outs[0]).write_bytes(b"not-a-gzip-stream")
    wgz(outs[1], b"@S1_nonrRNA/2\nTGCA\n+\nIIII\n")
elif mode == "ok_empty":
    wgz(outs[0], b"")
    wgz(outs[1], b"")
else:
    wgz(outs[0], b"@S1_nonrRNA/1\nACGT\n+\nIIII\n")
    wgz(outs[1], b"@S1_nonrRNA/2\nTGCA\n+\nIIII\n")
pathlib.Path(log).parent.mkdir(parents=True, exist_ok=True)
if mode == "empty_log":
    pathlib.Path(log).write_text("")
else:
    pathlib.Path(log).write_text(
        "total_reads=10\nrRNA_reads=2\nnon_rRNA_reads=8\nread_length=%s\n" % length)
'''

STUB_JSHELL = r'''#!/usr/bin/env python3
import json, os, pathlib, re, sys
led = os.environ.get("STUB_LOG_DIR")
stdin = sys.stdin.read()
if led:
    with open(os.path.join(led, "jshell.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd(),
                            "stdin": stdin}) + "\n")
mode = os.environ.get("STUB_JSHELL_MODE", "ok")
if mode == "fail":
    sys.stderr.write("stub jshell failed\n")
    sys.exit(1)
if mode == "no_number":
    print("Welcome to jshell stub")
    sys.exit(0)
m = re.search(r'Paths\.get\("([^"]+)"\)', stdin)
if not m:
    sys.stderr.write("stub jshell: no Paths.get in stdin\n")
    sys.exit(2)
target = m.group(1)
if not pathlib.Path(target).exists():
    sys.stderr.write("stub jshell: path missing %s\n" % target)
    sys.exit(2)
print("Welcome to jshell stub")
print("1700000000000")
'''

STUB_BBSPLIT = r'''#!/usr/bin/env python3
import gzip, json, os, pathlib, re, sys
led = os.environ.get("STUB_LOG_DIR")
if led:
    with open(os.path.join(led, "bbsplit.jsonl"), "a") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd()}) + "\n")
args = sys.argv[1:]
mode = os.environ.get("STUB_BBSPLIT_MODE", "ok")
kv = {}
flags = []
for a in args:
    if "=" in a:
        k, v = a.split("=", 1)
        kv[k] = v
    else:
        flags.append(a)
path = kv.get("path")
if not path or not pathlib.Path(path).is_dir():
    sys.stderr.write("stub bbsplit: missing path= %s\n" % path)
    sys.exit(2)
summary = pathlib.Path(path) / "ref" / "genome" / "summary.txt"
if not summary.is_file():
    sys.stderr.write("stub bbsplit: missing staged summary\n")
    sys.exit(2)
st = summary.read_text()
if not re.search(r"^last modified\t[0-9]{12,14}$", st, re.M):
    sys.stderr.write("stub bbsplit: staged summary timestamp not updated: %r\n" % st)
    sys.exit(2)
for key in ("in", "in2"):
    p = pathlib.Path(kv.get(key, ""))
    if not p.is_file() or p.stat().st_size == 0:
        sys.stderr.write("stub bbsplit: missing %s\n" % key)
        sys.exit(2)
base = kv.get("basename", "")
stats = kv.get("refstats", "")
if mode == "fail":
    sys.stderr.write("stub bbsplit failure diagnostic\n")
    sys.exit(16)
if mode == "missing_primary":
    if stats:
        pathlib.Path(stats).write_text("stats\n")
    sys.exit(0)
def name(mate):
    n = base.replace("%", "primary").replace("#", mate)
    if not n.endswith(".fastq.gz"):
        n = "S1_primary_%s.fastq.gz" % mate
    return n
def wgz(path, data):
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(gzip.compress(data))
if mode == "empty_primary":
    pathlib.Path(name("1")).write_bytes(b"")
    wgz(name("2"), b"@S1_primary/2\nTGCA\n+\nIIII\n")
elif mode == "corrupt_gz":
    wgz(name("1"), b"@S1_primary/1\nACGT\n+\nIIII\n")
    pathlib.Path(name("2")).write_bytes(b"not-a-gzip-stream")
else:
    wgz(name("1"), b"@S1_primary/1\nACGT\n+\nIIII\n")
    wgz(name("2"), b"@S1_primary/2\nTGCA\n+\nIIII\n")
if stats:
    p = pathlib.Path(stats)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("" if mode == "empty_stats" else
                 "#name\t%unambiguous_reads\t%ambiguous_reads\nS1_primary\t100\t10\n")
sys.stderr.write("BBSplit stub reads=110\n")
'''


def install_stubs():
    BIN_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    for name, body in {
        "kraken2": STUB_KRAKEN2,
        "pigz": STUB_PIGZ,
        "bracken": STUB_BRACKEN,
        "sylph": STUB_SYLPH,
        "sylph-tax": STUB_SYLPH_TAX,
        "bedtools": STUB_BEDTOOLS,
        "sort": STUB_SORT,
        "bedClip": STUB_BEDCLIP,
        "bedGraphToBigWig": STUB_BIGWIG,
        "sortmerna": STUB_SORTMERNA,
        "bowtie2": STUB_BOWTIE2,
        "samtools": STUB_SAMTOOLS,
        "ribodetector_cpu": STUB_RIBODETECTOR,
        "jshell": STUB_JSHELL,
        "bbsplit.sh": STUB_BBSPLIT,
    }.items():
        p = BIN_DIR / name
        p.write_text(body)
        p.chmod(0o755)


# ---------------------------------------------------------------------------
# Static contracts
# ---------------------------------------------------------------------------
def load_rules(rel):
    return {r["name"]: r for r in tomllib.load(open(ROOT / rel, "rb"))["rules"]}


def static_section():
    contam = load_rules("modules/contaminant_screening.oxoflow")
    bw = load_rules("modules/bigwig.oxoflow")
    fq = load_rules("modules/fastq_qc.oxoflow")
    selected = (
        [("contaminant", n) for n in
         ("kraken2", "bracken", "sylph_profile", "sylphtax_taxprof")]
        + [("bigwig", n) for n in bw if n in (
            "genomecov_fw", "genomecov_rev", "genomecov_combined",
            "bedclip_fw", "bedclip_rev", "bedclip_combined",
            "bigwig_fw", "bigwig_rev", "bigwig_combined")]
        + [("fastq_qc", n) for n in
           ("rrna_fastas_prepare", "bbsplit", "sortmerna", "sortmerna_bbsplit",
            "bowtie2_align_rrna", "bowtie2_align_rrna_bbsplit",
            "samtools_view_rrna", "samtools_fastq_rrna",
            "ribodetector", "ribodetector_bbsplit")]
    )
    check(len(selected) == 23, "selected rule inventory is %d, expected 23" % len(selected))
    for mod, name in selected:
        rules = {"contaminant": contam, "bigwig": bw, "fastq_qc": fq}[mod]
        check(name in rules, "selected rule missing: %s::%s" % (mod, name))
        if name not in rules:
            continue
        sh = rules[name]["shell"]
        tag = "%s::%s" % (mod, name)
        check(sh.lstrip().startswith("set -euo pipefail"), tag + ": not strict mode")
        check('mktemp -d "${TMPDIR:-/tmp}/' in sh and '.XXXXXX"' in sh,
              tag + ": missing per-rule mktemp scratch")
        check(re.search(r"cleanup_[A-Za-z0-9_]+\(\) \{", sh) is not None,
              tag + ": missing function-form cleanup")
        check(re.search(r"trap cleanup_[A-Za-z0-9_]+ EXIT", sh) is not None,
              tag + ": missing function-form EXIT trap")
        check('rm -rf "$SCRATCH"' in sh, tag + ": cleanup does not remove SCRATCH")
        check("|| true" not in sh, tag + ": masked failure '|| true' present")
        check("2>| >(" not in sh, tag + ": process-substitution masking present")
        has_cd = re.search(r"(^|[;&|(]\s*|\$\(\s*)cd\s", sh, re.M) is not None
        check(not has_cd or name in ("bbsplit", "sortmerna", "sortmerna_bbsplit",
                                     "sylphtax_taxprof"),
              tag + ": unexpected cd in shell")
        if name == "rrna_fastas_prepare":
            check('rm -rf "$TARGET"' in sh and "stage_path_canonical.sh" in sh,
                  tag + ": dir-shaped stale clear/guard missing")
        else:
            check("rm -f " in sh, tag + ": rule-scoped stale clearing missing")

    k = contam["kraken2"]["shell"]
    for needle in ["--gzip-compressed", "--confidence 0.05",
                   "--minimum-hit-groups 3", "--paired",
                   "$SCRATCH/{sample}.kraken2.unclassified#.fastq",
                   "pigz -p {effective_threads}",
                   'pigz -t "$SCRATCH/{sample}.kraken2.unclassified_1.fastq.gz"',
                   "    --paired \\\n    {input[0]} {input[1]}"]:
        check(needle in k, "kraken2 static contract missing: %r" % needle)
    check(".unclassified#.fastq.gz" not in k,
          "kraken2 must request plain --unclassified-out FASTQ (Kraken2 never gzips it)")
    check('gzip -t "$SCRATCH/{sample}.kraken2.unclassified' not in k,
          "kraken2 must not assume Kraken2 gzips unclassified FASTQs")
    kenv = (ROOT / "envs/kraken2.yaml").read_text()
    for spec in ("bioconda::kraken2=2.1.6", "coreutils=9.5", "pigz=2.8"):
        check(spec in kenv, "kraken2 env missing upstream pin: %s" % spec)
    b = contam["bracken"]
    check("-l {config.bracken_precision}" in b["shell"],
          "bracken must pass -l from config.bracken_precision")
    check('-w "$SCRATCH/{sample}.kraken2.report_bracken.txt"' in b["shell"],
          "bracken must write -w kraken-style report")
    check(any(o.endswith("{sample}.kraken2.report_bracken.txt") for o in b["output"]),
          "bracken declared outputs missing report_bracken")
    check("D|P|C|O|F|G|S" in b["shell"], "bracken precision validation missing")
    sp = contam["sylph_profile"]["shell"]
    check("-c 100" in sp and "-u \\\n    {input[2]}" in sp,
          "sylph_profile upstream args changed")
    st = contam["sylphtax_taxprof"]["shell"]
    for needle in ["export SYLPH_TAXONOMY_CONFIG", '"$COUNT" -eq 1',
                   'taxprof \\\n    "$PROFILE" \\\n    -t "$TAXONOMY"']:
        check(needle in st, "sylphtax static contract missing: %r" % needle)
    for name, flag in (("genomecov_fw", "-strand +"), ("genomecov_rev", "-strand -")):
        check(flag in bw[name]["shell"], "%s missing %s" % (name, flag))
        check("-du" in bw[name]["shell"], name + " missing -du")
    check("-strand" not in bw["genomecov_combined"]["shell"],
          "genomecov_combined must not pass -strand")
    for name in ("genomecov_fw", "genomecov_rev", "genomecov_combined"):
        check("bedtools genomecov -ibam {input[0]} -split" in bw[name]["shell"],
              name + ": bedtools argv template changed")
        check("LC_ALL=C sort --parallel=1 --buffer-size=3G -k1,1 -k2,2n"
              in bw[name]["shell"], name + ": sort argv changed")
        check('[ -f "$SCRATCH/{sample}' in bw[name]["shell"],
              name + ": must accept legitimate empty bedGraph (-f, not -s)")
    for name in ("bedclip_fw", "bedclip_rev", "bedclip_combined"):
        check("bedClip {input[0]} {input[1]}" in bw[name]["shell"],
              name + ": bedClip argv template changed")
        check('[ -f "$SCRATCH/{sample}' in bw[name]["shell"],
              name + ": must accept legitimate empty clipped bedGraph")
    for name in ("bigwig_fw", "bigwig_rev", "bigwig_combined"):
        check("bedGraphToBigWig {input[0]} {input[1]}" in bw[name]["shell"],
              name + ": bedGraphToBigWig argv template changed")
        check('[ -s "$SCRATCH/{sample}' in bw[name]["shell"],
              name + ": bigWig must reject empty output (-s)")
    for name in ("sortmerna", "sortmerna_bbsplit"):
        sh = fq[name]["shell"]
        for needle in ["--paired_in", "--out2", "--num_alignments 1",
                       "-v --index 0", "--threads 12", "gzip -t",
                       'stage_path_canonical.sh', 'rm -f "$OUT_DIR/']:
            check(needle in sh, "%s static contract missing %r" % (name, needle))
    for name in ("bowtie2_align_rrna", "bowtie2_align_rrna_bbsplit"):
        sh = fq[name]["shell"]
        for needle in ["--very-sensitive-local",
                       "--rg-id {sample}.bowtie2_rrna --rg SM:{sample}.bowtie2_rrna",
                       "samtools view --threads 12",
                       'find -L {input[2]} -name "*.rev.1.bt2"',
                       "Bowtie2 index files not found",
                       "multiple Bowtie2 rRNA index basenames"]:
            check(needle in sh, "%s static contract missing %r" % (name, needle))
        check("--threads 11" not in sh, name + ": samtools threads 11 reverted")
    sv = fq["samtools_view_rrna"]["shell"]
    check("--threads 1" in sv and "-f 12" in sv, "samtools_view_rrna flags changed")
    sf = fq["samtools_fastq_rrna"]["shell"]
    for needle in ["--threads 1", "-0 ", "-1 ", "-2 ", "-s ", "gzip -t"]:
        check(needle in sf, "samtools_fastq_rrna static contract missing %r" % needle)
    for name in ("ribodetector", "ribodetector_bbsplit"):
        sh = fq[name]["shell"]
        for needle in ["-e rrna", '-l "$LENGTH"', "-t 6", "avg_len", "else print 100",
                       "(sum + n / 2) / n", "gzip -t"]:
            check(needle in sh, "%s static contract missing %r" % (name, needle))
    bb = fq["bbsplit"]["shell"]
    for needle in ["jshell timestamp probe failed", "jshell returned no timestamp",
                   "basename={sample}_%_#.fastq.gz", "ambiguous2=all",
                   "maxindel=150000 ow=f", "gzip -t", "bbsplit failed for {sample}"]:
        check(needle in bb, "bbsplit static contract missing %r" % needle)
    main = (ROOT / "main.oxoflow").read_text()
    check('bracken_precision = "S"' in main, "main.oxoflow missing bracken_precision default")
    print("  static shell contracts (23 rules: strict/cleanup/stale/flags) PASS")


# ---------------------------------------------------------------------------
# Plan / gate matrix
# ---------------------------------------------------------------------------
def plan_section():
    # default: all selected optional rules off except combined bigWig
    by = plan_for([])
    for name in ("contaminant::kraken2_samples_S1",
                 "contaminant::bracken_samples_S1",
                 "contaminant::sylph_profile_samples_S1",
                 "contaminant::sylphtax_taxprof_samples_S1",
                 "fastq_qc::rrna_fastas_prepare",
                 "fastq_qc::sortmerna_samples_S1",
                 "fastq_qc::sortmerna_bbsplit_samples_S1",
                 "fastq_qc::bbsplit_samples_S1",
                 "fastq_qc::bowtie2_align_rrna_samples_S1",
                 "fastq_qc::samtools_view_rrna_samples_S1",
                 "fastq_qc::samtools_fastq_rrna_samples_S1",
                 "fastq_qc::ribodetector_samples_S1",
                 "fastq_qc::ribodetector_bbsplit_samples_S1",
                 "bigwig::genomecov_fw_samples_S1",
                 "bigwig::genomecov_rev_samples_S1",
                 "bigwig::bigwig_fw_samples_S1",
                 "bigwig::bigwig_rev_samples_S1"):
        check(not is_run(by, name), "default plan unexpectedly runs %s" % name)
    check(is_run(by, "bigwig::genomecov_combined_samples_S1")
          and is_run(by, "bigwig::bedclip_combined_samples_S1")
          and is_run(by, "bigwig::bigwig_combined_samples_S1"),
          "default unstranded bigWig combined chain not scheduled")

    # contaminant screen modes
    kd = ["kraken_db=test/fixtures/db"]
    by = plan_for(["contaminant_screening=kraken2"] + kd)
    check(is_run(by, "contaminant::kraken2_samples_S1"),
          "kraken2 screening did not schedule kraken2")
    check(not is_run(by, "contaminant::bracken_samples_S1"),
          "kraken2-only screening scheduled bracken")
    check(not is_run(by, "contaminant::sylph_profile_samples_S1"),
          "kraken2 screening scheduled sylph")
    by = plan_for(["contaminant_screening=kraken2_bracken"] + kd)
    check(is_run(by, "contaminant::kraken2_samples_S1")
          and is_run(by, "contaminant::bracken_samples_S1"),
          "kraken2_bracken screening must schedule kraken2 + bracken")
    check(not is_run(by, "contaminant::sylph_profile_samples_S1"),
          "kraken2_bracken scheduled sylph")
    syl = ["sylph_db=test/fixtures/sylph.db",
           "sylph_taxonomy=test/fixtures/taxonomy.json"]
    by = plan_for(["contaminant_screening=sylph"] + syl)
    check(is_run(by, "contaminant::sylph_profile_samples_S1")
          and is_run(by, "contaminant::sylphtax_taxprof_samples_S1"),
          "sylph screening must schedule sylph_profile + sylphtax_taxprof")
    check(not is_run(by, "contaminant::kraken2_samples_S1")
          and not is_run(by, "contaminant::bracken_samples_S1"),
          "sylph screening scheduled kraken2/bracken")
    by = plan_for(["contaminant_screening=kraken2_bracken", "skip_qc=true"] + kd)
    for name in ("contaminant::kraken2_samples_S1", "contaminant::bracken_samples_S1"):
        check(not is_run(by, name), "skip_qc=true still schedules %s" % name)

    # rRNA tool twins (non-bbsplit vs bbsplit, exclusive per config)
    by = plan_for(["remove_ribo_rna=true", "ribo_removal_tool=sortmerna"])
    check(is_run(by, "fastq_qc::rrna_fastas_prepare")
          and is_run(by, "fastq_qc::sortmerna_index"),
          "sortmerna rRNA branch missing prepare/index")
    check(is_run(by, "fastq_qc::sortmerna_samples_S1"),
          "sortmerna non-bbsplit rule not scheduled")
    check(not is_run(by, "fastq_qc::sortmerna_bbsplit_samples_S1"),
          "sortmerna_bbsplit scheduled with default skip_bbsplit=true")
    check(not is_run(by, "fastq_qc::bowtie2_align_rrna_samples_S1")
          and not is_run(by, "fastq_qc::ribodetector_samples_S1"),
          "sortmerna branch scheduled other tools")

    by = plan_for(["remove_ribo_rna=true", "ribo_removal_tool=sortmerna",
                   "skip_bbsplit=false"])
    check(is_run(by, "fastq_qc::bbsplit_samples_S1"),
          "skip_bbsplit=false did not schedule bbsplit")
    check(is_run(by, "fastq_qc::sortmerna_bbsplit_samples_S1"),
          "skip_bbsplit=false did not schedule sortmerna_bbsplit")
    check(not is_run(by, "fastq_qc::sortmerna_samples_S1"),
          "skip_bbsplit=false still schedules non-bbsplit sortmerna")

    by = plan_for(["remove_ribo_rna=true", "ribo_removal_tool=bowtie2"])
    check(is_run(by, "fastq_qc::bowtie2_rrna_index")
          and is_run(by, "fastq_qc::bowtie2_align_rrna_samples_S1")
          and is_run(by, "fastq_qc::samtools_view_rrna_samples_S1")
          and is_run(by, "fastq_qc::samtools_fastq_rrna_samples_S1"),
          "bowtie2 rRNA branch not fully scheduled")
    check(not is_run(by, "fastq_qc::bowtie2_align_rrna_bbsplit_samples_S1")
          and not is_run(by, "fastq_qc::sortmerna_samples_S1")
          and not is_run(by, "fastq_qc::ribodetector_samples_S1"),
          "bowtie2 branch scheduled other rRNA tools")

    by = plan_for(["remove_ribo_rna=true", "ribo_removal_tool=ribodetector"])
    check(is_run(by, "fastq_qc::seqkit_stats_samples_S1")
          and is_run(by, "fastq_qc::ribodetector_samples_S1"),
          "ribodetector rRNA branch not fully scheduled")
    check(not is_run(by, "fastq_qc::ribodetector_bbsplit_samples_S1")
          and not is_run(by, "fastq_qc::rrna_fastas_prepare")
          and not is_run(by, "fastq_qc::sortmerna_samples_S1")
          and not is_run(by, "fastq_qc::bowtie2_align_rrna_samples_S1"),
          "ribodetector branch scheduled other rRNA rules")

    by = plan_for(["remove_ribo_rna=true", "ribo_removal_tool=ribodetector",
                   "skip_bbsplit=false"])
    check(is_run(by, "fastq_qc::ribodetector_bbsplit_samples_S1")
          and is_run(by, "fastq_qc::seqkit_stats_bbsplit_samples_S1"),
          "ribodetector_bbsplit branch not scheduled with skip_bbsplit=false")
    check(not is_run(by, "fastq_qc::ribodetector_samples_S1"),
          "skip_bbsplit=false still schedules non-bbsplit ribodetector")

    # bigWig strandedness / skip_bigwig gates
    by = plan_for(["strandedness=forward"])
    for name in ("genomecov_fw", "genomecov_rev", "bedclip_fw", "bedclip_rev",
                 "bigwig_fw", "bigwig_rev", "genomecov_combined",
                 "bedclip_combined", "bigwig_combined"):
        check(is_run(by, "bigwig::%s_samples_S1" % name),
              "strandedness=forward did not schedule bigwig::%s" % name)
    by = plan_for(["skip_bigwig=true"])
    for name in ("genomecov_fw", "genomecov_rev", "genomecov_combined",
                 "bedclip_fw", "bedclip_rev", "bedclip_combined",
                 "bigwig_fw", "bigwig_rev", "bigwig_combined"):
        check(not is_run(by, "bigwig::%s_samples_S1" % name),
              "skip_bigwig=true still schedules bigwig::%s" % name)
    print("  plan/gate matrix (contaminant/rRNA/bigwig twins) PASS")


# ---------------------------------------------------------------------------
# Contaminant screening (kraken2, bracken, sylph_profile, sylphtax_taxprof)
# ---------------------------------------------------------------------------
CONTAM_BASE = ["contaminant_screening=kraken2_bracken", "kraken_db=test/fixtures/db"]
CONTAM_OPT = CONTAM_BASE + ["save_kraken_assignments=true",
                            "save_kraken_unassigned=true"]
CONTAM_G = CONTAM_BASE + ["bracken_precision=G"]
CONTAM_BAD = CONTAM_BASE + ["bracken_precision=X"]
CONTAM_SYLPH = ["contaminant_screening=sylph",
                "sylph_db=test/fixtures/sylph.db",
                "sylph_taxonomy=test/fixtures/taxonomy.json"]


def contam_work(name, *, db=True):
    w = new_work(name)
    if not (w / "test").exists() and db:
        os.symlink(ROOT / "test", w / "test")
    write(w / "results/trimgalore/S1_trimmed_1_val_1.fq.gz", gz_bytes("@S1/1\nACGT\n+\nIIII\n"))
    write(w / "results/trimgalore/S1_trimmed_2_val_2.fq.gz", gz_bytes("@S1/2\nTGCA\n+\nIIII\n"))
    return w


def contaminant_section():
    # --- kraken2 default branch ---
    cmd = rule_cmd(CONTAM_BASE, "contaminant::kraken2_samples_S1")
    w = contam_work("kraken_default")
    tmp = new_tmpdir("kraken_default")
    outdir = w / "results/contaminant_screening/kraken2"
    seed(outdir / "S1.kraken2.report.txt", "STALE\n")
    write(outdir / "keep.txt", "keep\n")
    p = run_ok(w, cmd, "kraken2 default", tmp, {"STUB_KRAKEN2_MODE": "ok"})
    rep = outdir / "S1.kraken2.report.txt"
    check(rep.is_file() and "99.00\t10" in rep.read_text(),
          "kraken2 report content wrong/missing")
    check("STALE" not in rep.read_text(), "kraken2 stale report not replaced")
    check((outdir / "keep.txt").read_text() == "keep\n",
          "kraken2 removed unrelated output-dir file")
    check(not (outdir / "S1.kraken2.classifiedreads.txt").exists()
          and not (outdir / "S1.kraken2.unclassified_1.fastq.gz").exists(),
          "kraken2 default branch wrote optional outputs")
    calls = read_calls("kraken2")
    check(len(calls) == 1, "kraken2 expected 1 call, got %d" % len(calls))
    if calls:
        a = calls[0]["argv"]
        check(a[:2] == ["--db", "test/fixtures/db"], "kraken2 --db wrong: %r" % a[:2])
        check(a[2:4] == ["--threads", expected_effective_threads(8)],
              "kraken2 --threads wrong")
        check(a[4] == "--report" and a[5].startswith(str(tmp))
              and a[5].endswith("kraken2.S1.XXXXXX/S1.kraken2.report.txt") is False
              and "kraken2.S1." in a[5] and a[5].endswith("/S1.kraken2.report.txt"),
              "kraken2 report is not staged in scratch: %r" % (a[5] if len(a) > 5 else None))
        check(a[6:12] == ["--gzip-compressed", "--confidence", "0.05",
                          "--minimum-hit-groups", "3", "--output"], "kraken2 flags wrong")
        check(a[12] == "/dev/null", "kraken2 default --output must be /dev/null")
        check("--unclassified-out" not in a, "kraken2 default passed --unclassified-out")
        check(a[-4:] == ["--paired", "results/trimgalore/S1_trimmed_1_val_1.fq.gz",
                         "results/trimgalore/S1_trimmed_2_val_2.fq.gz"]
              or (a[-3] == "--paired" and a[-2:] == [
                  "results/trimgalore/S1_trimmed_1_val_1.fq.gz",
                  "results/trimgalore/S1_trimmed_2_val_2.fq.gz"]),
              "kraken2 paired read argv wrong: %r" % a[-4:])

    # --- kraken2 failure matrix (default branch) ---
    for label, mode, token in [
        ("fail", "fail", "stub kraken2 failure diagnostic"),
        ("empty", "empty", "kraken2 report missing or empty"),
        ("missing", "missing", "kraken2 report missing or empty"),
    ]:
        w = contam_work("kraken_" + label)
        tmp = new_tmpdir("kraken_" + label)
        out = w / "results/contaminant_screening/kraken2/S1.kraken2.report.txt"
        seed(out, "STALE\n")
        run_fail(w, cmd, "kraken2 " + label, tmp, token=token,
                 env={"STUB_KRAKEN2_MODE": mode})
        if label == "fail":
            check_outputs_absent([out], "kraken2 fail")

    # --- kraken2 optional assignments/unassigned branches ---
    cmd_opt = rule_cmd(CONTAM_OPT, "contaminant::kraken2_samples_S1")
    w = contam_work("kraken_opt")
    tmp = new_tmpdir("kraken_opt")
    od = w / "results/contaminant_screening/kraken2"
    seed(od / "S1.kraken2.unclassified_1.fastq.gz", "STALE\n")
    seed(od / "S1.kraken2.unclassified_2.fastq.gz", "STALE\n")
    seed(od / "S1.kraken2.classifiedreads.txt", "STALE\n")
    run_ok(w, cmd_opt, "kraken2 optional ok", tmp, {"STUB_KRAKEN2_MODE": "ok"})
    check((od / "S1.kraken2.classifiedreads.txt").read_text() == "C\tread1\t1\t1\tS1\n",
          "kraken2 classified reads content wrong/stale")
    check(gz_text(od / "S1.kraken2.unclassified_1.fastq.gz") == "@r/1\nA\n+\nI\n"
          and gz_text(od / "S1.kraken2.unclassified_2.fastq.gz") == "@r/2\nA\n+\nI\n",
          "kraken2 unclassified paired FASTQ content wrong (stale not replaced)")
    calls = read_calls("kraken2")
    if calls:
        a = calls[0]["argv"]
        check("--output" in a and a[a.index("--output") + 1].endswith(
            "/S1.kraken2.classifiedreads.txt")
              and "kraken2.S1." in a[a.index("--output") + 1],
              "kraken2 optional classified output not staged in scratch")
        uncl_arg = a[a.index("--unclassified-out") + 1] if "--unclassified-out" in a else ""
        check(uncl_arg.endswith("/S1.kraken2.unclassified#.fastq")
              and "kraken2.S1." in uncl_arg,
              "kraken2 optional unclassified output must be plain staged '#' FASTQ template: %r"
              % uncl_arg)
    pcalls = read_calls("pigz")
    comp = [c for c in pcalls if "-t" not in c["argv"]]
    tst = [c for c in pcalls if "-t" in c["argv"]]
    check(len(comp) == 1 and len(tst) == 1,
          "kraken2 expected one pigz compress + one pigz -t call, got %r" % [c["argv"] for c in pcalls])
    if comp:
        a = comp[0]["argv"]
        check(a[:2] == ["-p", expected_effective_threads(8)]
              and len(a) == 4
              and a[2].endswith("/S1.kraken2.unclassified_1.fastq")
              and a[3].endswith("/S1.kraken2.unclassified_2.fastq")
              and "kraken2.S1." in a[2] and "kraken2.S1." in a[3],
              "kraken2 pigz compression argv wrong: %r" % a)
    if tst:
        a = tst[0]["argv"]
        check(a[0] == "-t" and len(a) == 3
              and a[1].endswith("/S1.kraken2.unclassified_1.fastq.gz")
              and a[2].endswith("/S1.kraken2.unclassified_2.fastq.gz"),
              "kraken2 pigz -t argv wrong: %r" % a)

    # empty plain FASTQ -> valid empty gzip streams accepted
    w = contam_work("kraken_opt_empty")
    tmp = new_tmpdir("kraken_opt_empty")
    run_ok(w, cmd_opt, "kraken2 empty unclassified gz", tmp,
           {"STUB_KRAKEN2_MODE": "empty_unclassified"})
    od = w / "results/contaminant_screening/kraken2"
    for mate in ("_1", "_2"):
        f = od / ("S1.kraken2.unclassified" + mate + ".fastq.gz")
        check(f.is_file() and gz_text(f) == "", "kraken2 empty unclassified gz wrong")
    for label, env, token in [
        ("missing_unclassified", {"STUB_KRAKEN2_MODE": "missing_unclassified"},
         "unclassified paired FASTQs missing"),
        ("empty_classified", {"STUB_KRAKEN2_MODE": "empty_classified"},
         "classified reads output missing or empty"),
        ("pigz_fail", {"STUB_KRAKEN2_MODE": "ok", "STUB_PIGZ_MODE": "fail"},
         "failed to compress unclassified FASTQs"),
        ("pigz_corrupt", {"STUB_KRAKEN2_MODE": "ok", "STUB_PIGZ_MODE": "corrupt"},
         "not valid gzip"),
    ]:
        w = contam_work("kraken_opt_" + label)
        tmp = new_tmpdir("kraken_opt_" + label)
        seed(w / "results/contaminant_screening/kraken2/S1.kraken2.unclassified_1.fastq.gz", "STALE\n")
        seed(w / "results/contaminant_screening/kraken2/S1.kraken2.unclassified_2.fastq.gz", "STALE\n")
        run_fail(w, cmd_opt, "kraken2 optional " + label, tmp, token=token, env=env)
        check_outputs_absent([
            w / "results/contaminant_screening/kraken2/S1.kraken2.unclassified_1.fastq.gz",
            w / "results/contaminant_screening/kraken2/S1.kraken2.unclassified_2.fastq.gz",
        ], "kraken2 optional " + label)

    # --- bracken S / G / invalid precision ---
    w = contam_work("bracken_s")
    write(w / "results/contaminant_screening/kraken2/S1.kraken2.report.txt",
          " 10\t10\tS\t1\tS1\n")
    tmp = new_tmpdir("bracken_s")
    bcmd = rule_cmd(CONTAM_BASE, "contaminant::bracken_samples_S1")
    bd = w / "results/contaminant_screening/bracken"
    seed(bd / "S1.tsv", "STALE\n")
    seed(bd / "S1.kraken2.report_bracken.txt", "STALE\n")
    write(bd / "keep.txt", "keep\n")
    run_ok(w, bcmd, "bracken S", tmp, {"STUB_BRACKEN_MODE": "ok"})
    tsv = bd / "S1.tsv"
    rep = bd / "S1.kraken2.report_bracken.txt"
    check("S1_species\t123\tS\t10\t2\t12\t0.6000" in tsv.read_text(),
          "bracken tsv numeric content wrong")
    check("STALE" not in tsv.read_text() and "STALE" not in rep.read_text(),
          "bracken stale outputs not replaced")
    check("12\t12\tS\t1\tS1_species\tS1" in rep.read_text(),
          "bracken report_bracken content wrong")
    check((bd / "keep.txt").read_text() == "keep\n",
          "bracken removed unrelated output-dir file")
    calls = read_calls("bracken")
    if calls:
        a = calls[0]["argv"]
        check(a[:2] == ["-l", "S"], "bracken default -l S wrong: %r" % a[:4])
        check(a[2:4] == ["-d", "test/fixtures/db"], "bracken -d wrong")
        check(a[4:6] == ["-i", "results/contaminant_screening/kraken2/S1.kraken2.report.txt"],
              "bracken -i wrong")
        check("-o" in a and a[a.index("-o") + 1].endswith("/S1.tsv")
              and "bracken.S1." in a[a.index("-o") + 1],
              "bracken -o not staged in scratch")
        check("-w" in a and a[a.index("-w") + 1].endswith(
            "/S1.kraken2.report_bracken.txt")
              and "bracken.S1." in a[a.index("-w") + 1],
              "bracken -w not staged in scratch")

    w = contam_work("bracken_g")
    write(w / "results/contaminant_screening/kraken2/S1.kraken2.report.txt",
          " 10\t10\tS\t1\tS1\n")
    tmp = new_tmpdir("bracken_g")
    run_ok(w, rule_cmd(CONTAM_G, "contaminant::bracken_samples_S1"),
           "bracken G", tmp, {"STUB_BRACKEN_MODE": "ok"})
    calls = read_calls("bracken")
    check(calls and calls[0]["argv"][:2] == ["-l", "G"],
          "bracken precision config not passed to -l: %r"
          % (calls[0]["argv"][:4] if calls else None))

    w = contam_work("bracken_invalid")
    write(w / "results/contaminant_screening/kraken2/S1.kraken2.report.txt",
          " 10\t10\tS\t1\tS1\n")
    tmp = new_tmpdir("bracken_invalid")
    run_fail(w, rule_cmd(CONTAM_BAD, "contaminant::bracken_samples_S1"),
             "bracken invalid precision", tmp, token="not a valid Bracken taxonomic level")

    # bracken failure matrix
    for label, mode, token, seed_bracken in [
        ("fail", "fail", "stub bracken failure diagnostic", True),
        ("empty_tsv", "empty_tsv", "bracken report missing or empty", False),
        ("missing_tsv", "missing_tsv", "bracken report missing or empty", False),
        ("empty_report", "empty_report", "bracken kraken-style report missing or empty", False),
        ("missing_report", "missing_report", "bracken kraken-style report missing or empty", False),
    ]:
        w = contam_work("bracken_" + label)
        write(w / "results/contaminant_screening/kraken2/S1.kraken2.report.txt",
              " 10\t10\tS\t1\tS1\n")
        tmp = new_tmpdir("bracken_" + label)
        bd = w / "results/contaminant_screening/bracken"
        if seed_bracken:
            seed(bd / "S1.tsv")
            seed(bd / "S1.kraken2.report_bracken.txt")
        run_fail(w, bcmd, "bracken " + label, tmp, token=token,
                 env={"STUB_BRACKEN_MODE": mode})
        if seed_bracken:
            check_outputs_absent([bd / "S1.tsv", bd / "S1.kraken2.report_bracken.txt"],
                                 "bracken fail")
    w = contam_work("bracken_missing_input")
    tmp = new_tmpdir("bracken_missing_input")
    run_fail(w, bcmd, "bracken missing input", tmp,
             token="kraken2 report missing or empty")

    # --- sylph_profile ---
    w = contam_work("sylph")
    tmp = new_tmpdir("sylph")
    scmd = rule_cmd(CONTAM_SYLPH, "contaminant::sylph_profile_samples_S1")
    sd = w / "results/contaminant_screening/sylph"
    seed(sd / "S1.tsv")
    write(sd / "keep.txt", "keep\n")
    run_ok(w, scmd, "sylph profile", tmp, {"STUB_SYLPH_MODE": "ok"})
    check("#Sylph profile v0.9" in (sd / "S1.tsv").read_text()
          and "S1_species\t123\tS1_db\t10\t1000" in (sd / "S1.tsv").read_text(),
          "sylph profile content wrong")
    check("STALE" not in (sd / "S1.tsv").read_text(), "sylph stale output not replaced")
    check((sd / "keep.txt").read_text() == "keep\n", "sylph removed unrelated file")
    calls = read_calls("sylph")
    if calls:
        a = calls[0]["argv"]
        check(a[:7] == ["profile", "-t", expected_effective_threads(8), "-c", "100", "-u",
                        "test/fixtures/sylph.db"],
              "sylph argv wrong: %r" % a[:8])
        check("-1" in a and a[a.index("-1") + 1] == "results/trimgalore/S1_trimmed_1_val_1.fq.gz",
              "sylph -1 wrong")
        check("-2" in a and a[a.index("-2") + 1] == "results/trimgalore/S1_trimmed_2_val_2.fq.gz",
              "sylph -2 wrong")
        check("-o" in a and a[a.index("-o") + 1].endswith("/S1.tsv")
              and "sylph_profile.S1." in a[a.index("-o") + 1],
              "sylph -o not staged in scratch")
    for label, mode, token, seed_out in [
        ("fail", "fail", "stub sylph failure diagnostic", True),
        ("empty", "empty", "sylph profile missing or empty", False),
        ("missing", "missing", "sylph profile missing or empty", False),
    ]:
        w = contam_work("sylph_" + label)
        tmp = new_tmpdir("sylph_" + label)
        if seed_out:
            seed(w / "results/contaminant_screening/sylph/S1.tsv")
        run_fail(w, scmd, "sylph " + label, tmp, token=token,
                 env={"STUB_SYLPH_MODE": mode})
        if seed_out:
            check_outputs_absent([w / "results/contaminant_screening/sylph/S1.tsv"],
                                 "sylph fail")
    w = contam_work("sylph_no_db", db=False)
    tmp = new_tmpdir("sylph_no_db")
    run_fail(w, scmd, "sylph missing db", tmp, token="sylph_db missing")

    # --- sylphtax_taxprof ---
    w = contam_work("sylphtax")
    tmp = new_tmpdir("sylphtax")
    tcmd = rule_cmd(CONTAM_SYLPH, "contaminant::sylphtax_taxprof_samples_S1")
    sd = w / "results/contaminant_screening/sylph"
    write(sd / "S1.tsv", "#Sylph profile v0.9\nS1_species\t123\tS1_db\t10\t1000\n")
    seed(sd / "S1.sylphmpa")
    run_ok(w, tcmd, "sylphtax", tmp, {"STUB_SYLPH_TAX_MODE": "ok"})
    check((sd / "S1.sylphmpa").read_text() ==
          "#taxonomy_profile\nS1\td__Bacteria\t100.0\n",
          "sylphtax output content wrong")
    calls = read_calls("sylphtax")
    check(len(calls) == 1, "sylphtax expected 1 call")
    if calls:
        c = calls[0]
        a = c["argv"]
        prof = str((w / "results/contaminant_screening/sylph/S1.tsv").resolve())
        tax = str((ROOT / "test/fixtures/taxonomy.json").resolve())
        # work has symlink test -> ROOT/test; resolve may follow either path
        check(a[0] == "taxprof" and a[1].endswith(
            "/results/contaminant_screening/sylph/S1.tsv")
              and a[2:4] == ["-t", a[3]] and a[3].endswith("/test/fixtures/taxonomy.json"),
              "sylphtax argv wrong: %r" % a)
        check(c.get("taxonomy_env") == a[3], "SYLPH_TAXONOMY_CONFIG != -t taxonomy")
        check(c["cwd"].startswith(str(tmp)) and "sylphtax_taxprof.S1." in c["cwd"],
              "sylphtax not run in rule scratch: %r" % c["cwd"])
    for label, mode, token in [
        ("fail", "fail", "stub sylph-tax failure diagnostic"),
        ("empty", "empty", "sylph-tax output missing or empty"),
        ("missing", "missing", "produced 0 .sylphmpa"),
        ("multiple", "multiple", "produced 2 .sylphmpa"),
    ]:
        w = contam_work("sylphtax_" + label)
        tmp = new_tmpdir("sylphtax_" + label)
        sd = w / "results/contaminant_screening/sylph"
        write(sd / "S1.tsv", "#Sylph profile v0.9\nS1_species\t123\tS1_db\t10\t1000\n")
        run_fail(w, tcmd, "sylphtax " + label, tmp, token=token,
                 env={"STUB_SYLPH_TAX_MODE": mode})
    w = contam_work("sylphtax_no_profile")
    tmp = new_tmpdir("sylphtax_no_profile")
    run_fail(w, tcmd, "sylphtax missing profile", tmp,
             token="sylph profile input missing or empty")
    print("  contaminant screening (kraken2/bracken/sylph/sylphtax) executed PASS")


# ---------------------------------------------------------------------------
# BigWig chain (genomecov/bedclip/bigwig fw/rev/combined)
# ---------------------------------------------------------------------------
BW_CONFIG = ["strandedness=forward"]
BW_INPUTS = {
    "fw": "results/star_salmon/S1.forward.bedGraph",
    "rev": "results/star_salmon/S1.reverse.bedGraph",
    "combined": "results/star_salmon/S1.bedGraph",
}
BW_CLIPS = {
    "fw": "results/star_salmon/S1.clip.forward.bedGraph",
    "rev": "results/star_salmon/S1.clip.reverse.bedGraph",
    "combined": "results/star_salmon/S1.clip.bedGraph",
}
BW_OUT = {
    "fw": "results/star_salmon/bigwig/S1.forward.bigWig",
    "rev": "results/star_salmon/bigwig/S1.reverse.bigWig",
    "combined": "results/star_salmon/bigwig/S1.bigWig",
}


def bigwig_work(name):
    w = new_work(name)
    write(w / "results/star_salmon/S1.markdup.sorted.bam", "BAMCONTENT\n")
    write(w / "results/reference/chrom_sizes.txt", "chr1\t25\nchr2\t20\n")
    write(w / "logs/trim_gate/S1.pass", "1\n")
    write(w / "logs/mapped_gate/S1.pass", "1\n")
    return w


def bigwig_section():
    cmd = {k: rule_cmd(BW_CONFIG, "bigwig::genomecov_%s_samples_S1" % k)
           for k in ("fw", "rev", "combined")}
    clip = {k: rule_cmd(BW_CONFIG, "bigwig::bedclip_%s_samples_S1" % k)
            for k in ("fw", "rev", "combined")}
    wig = {k: rule_cmd(BW_CONFIG, "bigwig::bigwig_%s_samples_S1" % k)
           for k in ("fw", "rev", "combined")}

    expected_bg = {
        "fw": "chr1\t5\t10\t3\nchr1\t20\t30\t1\nchr2\t5\t10\t2\n",
        "rev": "chr1\t10\t20\t1\nchr2\t0\t5\t4\n",
        "combined": "chr1\t5\t10\t3\nchr1\t20\t30\t1\nchr2\t5\t10\t2\n",
    }
    bw_label = {"fw": "forward", "rev": "reverse", "combined": ""}
    expected_bedtools = {
        "fw": ["genomecov", "-ibam", "results/star_salmon/S1.markdup.sorted.bam",
               "-split", "-du", "-strand", "+", "-bg"],
        "rev": ["genomecov", "-ibam", "results/star_salmon/S1.markdup.sorted.bam",
                "-split", "-du", "-strand", "-", "-bg"],
        "combined": ["genomecov", "-ibam", "results/star_salmon/S1.markdup.sorted.bam",
                     "-split", "-bg"],
    }
    for k in ("fw", "rev", "combined"):
        w = bigwig_work("genomecov_" + k)
        tmp = new_tmpdir("genomecov_" + k)
        if k == "combined":
            final = w / "results/star_salmon/S1.bedGraph"
        else:
            final = w / ("results/star_salmon/S1.%s.bedGraph" % bw_label[k])
        seed(final)
        write(w / "results/star_salmon/keep.txt", "keep\n")
        run_ok(w, cmd[k], "genomecov " + k, tmp, {"STUB_BEDTOOLS_MODE": "ok"})
        check(final.read_text() == expected_bg[k],
              "genomecov %s bedGraph content wrong: %r" % (k, final.read_text()))
        check((w / "results/star_salmon/keep.txt").read_text() == "keep\n",
              "genomecov %s removed unrelated file" % k)
        bcalls = read_calls("bedtools")
        check(bcalls and bcalls[0]["argv"] == expected_bedtools[k],
              "genomecov %s bedtools argv wrong: %r"
              % (k, bcalls[0]["argv"] if bcalls else None))
        scalls = read_calls("sort")
        check(len(scalls) == 1 and scalls[0]["argv"] == [
            "--parallel=1", "--buffer-size=3G", "-k1,1", "-k2,2n"]
              and scalls[0]["lc_all"] == "C",
              "genomecov %s sort argv/env wrong: %r" % (k, scalls))

    # legitimate empty bedGraph accepted; failure matrix for genomecov
    w = bigwig_work("genomecov_empty")
    tmp = new_tmpdir("genomecov_empty")
    final = w / "results/star_salmon/S1.forward.bedGraph"
    run_ok(w, cmd["fw"], "genomecov empty", tmp, {"STUB_BEDTOOLS_MODE": "empty"})
    check(final.is_file() and final.stat().st_size == 0,
          "genomecov legitimate empty bedGraph not published as empty file")
    for label, mode, token, seed_out in [
        ("tool_fail", "fail", "stub bedtools failure diagnostic", True),
        ("sort_fail", None, "stub sort failure diagnostic", True),
    ]:
        w = bigwig_work("genomecov_" + label)
        tmp = new_tmpdir("genomecov_" + label)
        final = w / "results/star_salmon/S1.forward.bedGraph"
        if seed_out:
            seed(final)
        env = {"STUB_BEDTOOLS_MODE": "ok"}
        if mode:
            env["STUB_BEDTOOLS_MODE"] = mode
        else:
            env["STUB_SORT_MODE"] = "fail"
        run_fail(w, cmd["fw"], "genomecov " + label, tmp, token=token, env=env)
        if seed_out:
            check_outputs_absent([final], "genomecov " + label)
    w = bigwig_work("genomecov_no_bam")
    (w / "results/star_salmon/S1.markdup.sorted.bam").unlink()
    tmp = new_tmpdir("genomecov_no_bam")
    run_fail(w, cmd["fw"], "genomecov missing bam", tmp,
             token="genomecov input BAM missing or empty")
    w = bigwig_work("genomecov_empty_bam")
    write(w / "results/star_salmon/S1.markdup.sorted.bam", "")
    tmp = new_tmpdir("genomecov_empty_bam")
    run_fail(w, cmd["fw"], "genomecov empty bam", tmp,
             token="genomecov input BAM missing or empty")

    # --- bedClip fw/rev/combined ---
    graph = {
        "fw": "chr1\t20\t30\t1\nchr1\t5\t10\t3\nchrZ\t0\t5\t9\nchr2\t5\t10\t2\n",
        "rev": "chr2\t0\t99\t4\nchr1\t10\t20\t1\n",
        "combined": "chr1\t20\t30\t1\nchr1\t5\t10\t3\nchrZ\t0\t5\t9\nchr2\t5\t10\t2\n",
    }
    clipped = {
        "fw": "chr1\t20\t25\t1\nchr1\t5\t10\t3\nchr2\t5\t10\t2\n",
        "rev": "chr2\t0\t20\t4\nchr1\t10\t20\t1\n",
        "combined": "chr1\t20\t25\t1\nchr1\t5\t10\t3\nchr2\t5\t10\t2\n",
    }
    for k in ("fw", "rev", "combined"):
        w = bigwig_work("bedclip_" + k)
        tmp = new_tmpdir("bedclip_" + k)
        write(w / BW_INPUTS[k], graph[k])
        final = w / BW_CLIPS[k]
        seed(final)
        write(w / "results/star_salmon/keep.txt", "keep\n")
        run_ok(w, clip[k], "bedclip " + k, tmp, {"STUB_BEDCLIP_MODE": "ok"})
        check(final.read_text() == clipped[k],
              "bedclip %s content wrong: %r" % (k, final.read_text()))
        check((w / "results/star_salmon/keep.txt").read_text() == "keep\n",
              "bedclip %s removed unrelated file" % k)
        calls = read_calls("bedClip")
        check(len(calls) == 1 and calls[0]["argv"][:2] == [
            BW_INPUTS[k], "results/reference/chrom_sizes.txt"]
              and str(tmp) in calls[0]["argv"][2]
              and calls[0]["argv"][2].endswith(
                  "/S1.clip.%s.bedGraph" % bw_label[k]
                  if k != "combined" else "/S1.clip.bedGraph"),
              "bedclip %s argv wrong: %r" % (k, calls[0]["argv"] if calls else None))

    w = bigwig_work("bedclip_empty")
    tmp = new_tmpdir("bedclip_empty")
    write(w / BW_INPUTS["fw"], "")
    final = w / BW_CLIPS["fw"]
    run_ok(w, clip["fw"], "bedclip empty input", tmp, {"STUB_BEDCLIP_MODE": "ok"})
    check(final.is_file() and final.stat().st_size == 0,
          "bedclip empty input not published as empty file")
    w = bigwig_work("bedclip_tool_empty")
    tmp = new_tmpdir("bedclip_tool_empty")
    write(w / BW_INPUTS["fw"], graph["fw"])
    final = w / BW_CLIPS["fw"]
    run_ok(w, clip["fw"], "bedclip tool empty output", tmp,
           {"STUB_BEDCLIP_MODE": "empty"})
    check(final.is_file() and final.stat().st_size == 0,
          "bedclip legitimate empty output rejected")
    for label, mode, token in [
        ("tool_fail", "fail", "stub bedClip failure diagnostic"),
        ("missing_output", "missing_output", "bedClip produced no clipped"),
    ]:
        w = bigwig_work("bedclip_" + label)
        tmp = new_tmpdir("bedclip_" + label)
        write(w / BW_INPUTS["fw"], graph["fw"])
        final = w / BW_CLIPS["fw"]
        seed(final)
        run_fail(w, clip["fw"], "bedclip " + label, tmp, token=token,
                 env={"STUB_BEDCLIP_MODE": mode})
        check_outputs_absent([final], "bedclip " + label)
    w = bigwig_work("bedclip_missing_input")
    tmp = new_tmpdir("bedclip_missing_input")
    run_fail(w, clip["fw"], "bedclip missing input", tmp,
             token="bedClip input bedGraph missing")
    w = bigwig_work("bedclip_missing_chrom")
    write(w / BW_INPUTS["fw"], graph["fw"])
    (w / "results/reference/chrom_sizes.txt").unlink()
    tmp = new_tmpdir("bedclip_missing_chrom")
    run_fail(w, clip["fw"], "bedclip missing chrom sizes", tmp,
             token="chrom_sizes missing or empty")

    # --- bedGraphToBigWig fw/rev/combined ---
    clip_bg = {
        "fw": "chr1\t5\t10\t3\nchr1\t20\t25\t1\n",
        "rev": "chr1\t10\t20\t1\n",
        "combined": "chr1\t5\t10\t3\nchr1\t20\t25\t1\n",
    }
    for k in ("fw", "rev", "combined"):
        w = bigwig_work("bigwig_" + k)
        tmp = new_tmpdir("bigwig_" + k)
        write(w / BW_CLIPS[k], clip_bg[k])
        final = w / BW_OUT[k]
        seed(final)
        write(w / "results/star_salmon/bigwig/keep.txt", "keep\n")
        run_ok(w, wig[k], "bigWig " + k, tmp, {"STUB_BEDGRAPHTOBIGWIG_MODE": "ok"})
        lines = clip_bg[k].splitlines()
        check(final.read_text() == "BIGWIG_MAGIC\tlines=%d\tfirst=%s\n"
              % (len(lines), lines[0]),
              "bigWig %s content wrong: %r" % (k, final.read_text()))
        check((w / "results/star_salmon/bigwig/keep.txt").read_text() == "keep\n",
              "bigWig %s removed unrelated file" % k)
        calls = read_calls("bedGraphToBigWig")
        check(len(calls) == 1 and calls[0]["argv"][:2] == [
            BW_CLIPS[k], "results/reference/chrom_sizes.txt"]
              and str(tmp) in calls[0]["argv"][2]
              and calls[0]["argv"][2].endswith(
                  "/S1.%s.bigWig" % bw_label[k]
                  if k != "combined" else "/S1.bigWig"),
              "bigWig %s argv wrong: %r" % (k, calls[0]["argv"] if calls else None))

    for k in ("fw", "rev", "combined"):
        for label, mode, token, seed_input in [
            ("empty", "empty", "missing or empty", False),
            ("missing", "missing", "missing or empty", False),
            ("fail", "fail", "stub bedGraphToBigWig failure diagnostic", False),
            ("missing_input", "ok", "input bedGraph missing", True),
        ]:
            w = bigwig_work("bigwig_%s_%s" % (k, label))
            tmp = new_tmpdir("bigwig_%s_%s" % (k, label))
            if not seed_input:
                write(w / BW_CLIPS[k], clip_bg[k])
            final = w / BW_OUT[k]
            seed(final)
            run_fail(w, wig[k], "bigWig %s %s" % (k, label), tmp, token=token,
                     env={"STUB_BEDGRAPHTOBIGWIG_MODE": mode})
            if not seed_input:
                check_outputs_absent([final], "bigWig %s %s" % (k, label))
    print("  bigWig chain (genomecov/bedClip/bedGraphToBigWig fw/rev/combined) executed PASS")


# ---------------------------------------------------------------------------
# rRNA removal / BBSplit consumers
# ---------------------------------------------------------------------------
RR_CONFIG = ["remove_ribo_rna=true", "ribo_removal_tool=sortmerna",
             "skip_bbsplit=false"]


def rr_fixtures(w, *, index_kind="bt2", manifest_text=None,
                stats_text=None, bowtie_twins=True):
    if not (w / "scripts").exists():
        os.symlink(ROOT / "scripts", w / "scripts")
    write(w / "assets/rrna-db-defaults.txt",
          manifest_text if manifest_text is not None else
          "\nrefdata/rrna_a.fa\n\nrefdata/rrna_b.fa.gz")
    write(w / "refdata/rrna_a.fa", ">rrna_a\nACGTACGT\n")
    write(w / "refdata/rrna_b.fa.gz", gz_bytes(">rrna_b\nGGGGCCCC\n"))
    write(w / "results/reference/rrna_fastas/rrna_a.fa", ">rrna_a\nACGTACGT\n")
    write(w / "results/reference/rrna_fastas/rrna_b.fa", ">rrna_b\nGGGGCCCC\n")
    write(w / "results/reference/sortmerna_index/idx.marker", "IDX\n")
    write(w / "results/trimgalore/S1_trimmed_1_val_1.fq.gz",
          gz_bytes("@S1_trim/1\nACGT\n+\nIIII\n"))
    write(w / "results/trimgalore/S1_trimmed_2_val_2.fq.gz",
          gz_bytes("@S1_trim/2\nTGCA\n+\nIIII\n"))
    write(w / "results/bbsplit/S1_primary_1.fastq.gz",
          gz_bytes("@S1_bb/1\nAAAA\n+\nIIII\n"))
    write(w / "results/bbsplit/S1_primary_2.fastq.gz",
          gz_bytes("@S1_bb/2\nTTTT\n+\nIIII\n"))
    if stats_text is None:
        stats_text = ("file\tformat\ttype\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\n"
                      "r1.fq\tFASTQ\trevcomp\t5\t502\t50\t100.4\t150\n"
                      "r2.fq\tFASTQ\trevcomp\t5\t598\t50\t100.6\t150\n")
    write(w / "results/ribodetector/S1.seqkit_stats.tsv", stats_text)
    idx = w / "results/reference/bowtie2_rrna_index"
    write(idx / "rrna.1.bt2", "1\n")
    write(idx / "rrna.2.bt2", "2\n")
    write(idx / "rrna.3.bt2", "3\n")
    write(idx / "rrna.4.bt2", "4\n")
    ext = ".bt2" if index_kind == "bt2" else ".bt2l"
    for suffix in ("rev.1", "rev.2"):
        p = idx / ("rrna.%s%s" % (suffix, ext))
        if index_kind != "bt2" or suffix == "rev.1":
            write(p, "index\n")
    if index_kind == "bt2":
        write(idx / "rrna.rev.2.bt2", "index\n")
    write(w / "results/reference/bbsplit_index/ref/genome/genome.fa", ">g\nACGT\n")
    write(w / "results/reference/bbsplit_index/ref/genome/summary.txt",
          "#summary\nsource\t/mnt/ref/bbsplit_index/ref/genome/genome.fa\n"
          "last modified\t0\n")
    return w


def rr_work(name, **kw):
    return rr_fixtures(new_work(name), **kw)


def rrna_section():
    cmd_prepare = rule_cmd(RR_CONFIG, "fastq_qc::rrna_fastas_prepare")
    cmds = {
        "sortmerna": rule_cmd(RR_CONFIG, "fastq_qc::sortmerna_samples_S1"),
        "sortmerna_bbsplit": rule_cmd(RR_CONFIG, "fastq_qc::sortmerna_bbsplit_samples_S1"),
        "bowtie2": rule_cmd(RR_CONFIG, "fastq_qc::bowtie2_align_rrna_samples_S1"),
        "bowtie2_bbsplit": rule_cmd(RR_CONFIG, "fastq_qc::bowtie2_align_rrna_bbsplit_samples_S1"),
        "samtools_view": rule_cmd(RR_CONFIG, "fastq_qc::samtools_view_rrna_samples_S1"),
        "samtools_fastq": rule_cmd(RR_CONFIG, "fastq_qc::samtools_fastq_rrna_samples_S1"),
        "ribodetector": rule_cmd(RR_CONFIG, "fastq_qc::ribodetector_samples_S1"),
        "ribodetector_bbsplit": rule_cmd(RR_CONFIG, "fastq_qc::ribodetector_bbsplit_samples_S1"),
        "bbsplit": rule_cmd(RR_CONFIG, "fastq_qc::bbsplit_samples_S1"),
    }

    # --- rrna_fastas_prepare: plain+gz staging, blank lines, no trailing newline ---
    w = rr_work("rrna_prepare")
    tmp = new_tmpdir("rrna_prepare")
    target = w / "results/reference/rrna_fastas"
    seed(target / "stale.txt", "STALE\n")
    write(w / "results/reference/keep.txt", "keep\n")
    run_ok(w, cmd_prepare, "rrna_fastas_prepare", tmp)
    check((target / "rrna_a.fa").read_text() == ">rrna_a\nACGTACGT\n",
          "rrna_fastas_prepare plain FASTA content wrong")
    check((target / "rrna_b.fa").read_text() == ">rrna_b\nGGGGCCCC\n",
          "rrna_fastas_prepare gz FASTA content wrong")
    check(not (target / "rrna_b.fa.gz").exists()
          and not (target / "stale.txt").exists(),
          "rrna_fastas_prepare stale/gz naming wrong")
    check((w / "results/reference/keep.txt").read_text() == "keep\n",
          "rrna_fastas_prepare removed unrelated parent file")

    # entry inside output guard: sentinel preserved, target untouched
    w = rr_work("rrna_guard_entry", manifest_text="refdata/rrna_a.fa\n"
                "results/reference/rrna_fastas/member.fa\n")
    write(w / "results/reference/rrna_fastas/member.fa", ">m\nAAAA\n")
    write(w / "results/reference/rrna_fastas/SENTINEL.txt", "KEEP\n")
    tmp = new_tmpdir("rrna_guard_entry")
    run_fail(w, cmd_prepare, "rrna entry guard", tmp,
             token="rRNA FASTA entry lies inside the declared output path")
    check((w / "results/reference/rrna_fastas/SENTINEL.txt").read_text() == "KEEP\n",
          "rrna entry guard deleted target sentinel")
    check((w / "results/reference/rrna_fastas/member.fa").is_file(),
          "rrna entry guard removed the source entry")

    # manifest symlink resolving inside output guard
    w = rr_work("rrna_guard_manifest")
    target = w / "results/reference/rrna_fastas"
    write(target / "manifest.txt", "refdata/rrna_a.fa\n")
    write(target / "SENTINEL.txt", "KEEP\n")
    (w / "assets/rrna-db-defaults.txt").unlink()
    os.symlink(target / "manifest.txt", w / "assets/rrna-db-defaults.txt")
    tmp = new_tmpdir("rrna_guard_manifest")
    run_fail(w, cmd_prepare, "rrna manifest guard", tmp,
             token="ribo_database_manifest lies inside the declared output path")
    check((target / "SENTINEL.txt").read_text() == "KEEP\n",
          "rrna manifest guard deleted target sentinel")

    # failure matrix
    for label, mutate, token in [
        ("missing_manifest", lambda w: (w / "assets/rrna-db-defaults.txt").unlink(),
         "ribo_database_manifest missing or empty"),
        ("empty_manifest", lambda w: write(w / "assets/rrna-db-defaults.txt", ""),
         "ribo_database_manifest missing or empty"),
        ("blank_manifest", lambda w: write(w / "assets/rrna-db-defaults.txt", "\n\n"),
         "contains no rRNA FASTA entries"),
        ("missing_entry", lambda w: write(w / "assets/rrna-db-defaults.txt",
                                          "refdata/nope.fa\n"),
         "rRNA FASTA entry missing or empty"),
        ("empty_entry", lambda w: write(w / "refdata/rrna_a.fa", ""),
         "rRNA FASTA entry missing or empty"),
        ("corrupt_gz", lambda w: write(w / "refdata/rrna_b.fa.gz", b"not-gzip"),
         None),
        ("empty_gz", lambda w: write(w / "refdata/rrna_b.fa.gz", gz_bytes(b"")),
         "rRNA FASTA staging produced empty output"),
    ]:
        w = rr_work("rrna_" + label)
        write(w / "results/reference/rrna_fastas/SENTINEL.txt", "KEEP\n")
        mutate(w)
        tmp = new_tmpdir("rrna_" + label)
        run_fail(w, cmd_prepare, "rrna_fastas_prepare " + label, tmp, token=token)
        check((w / "results/reference/rrna_fastas/SENTINEL.txt").read_text() == "KEEP\n",
              "rrna_fastas_prepare %s deleted target on failure" % label)

    # --- sortmerna + bbsplit twin ---
    sort_calls_expected = None
    for label, mode in [("ok", "ok"), ("fastq_ext", "fastq_ext")]:
        w = rr_work("sortmerna_" + label)
        tmp = new_tmpdir("sortmerna_" + label)
        out = w / "results/sortmerna"
        seed(out / "S1_1.non_rRNA.fastq.gz", "stale")
        seed(out / "S1_2.non_rRNA.fastq.gz", "stale")
        seed(out / "S1.sortmerna.log", "stale")
        write(out / "keep.txt", "keep\n")
        run_ok(w, cmds["sortmerna"], "sortmerna " + label, tmp,
               {"STUB_SORTMERNA_MODE": mode})
        check(gz_text(out / "S1_1.non_rRNA.fastq.gz") == "@S1_non_rRNA/1\nACGT\n+\nIIII\n",
              "sortmerna fwd content wrong (%s)" % label)
        check(gz_text(out / "S1_2.non_rRNA.fastq.gz") == "@S1_non_rRNA/2\nTGCA\n+\nIIII\n",
              "sortmerna rev content wrong (%s)" % label)
        check((out / "S1.sortmerna.log").read_text() ==
              "total_reads=10\nrRNA_reads=4\nnon_rRNA_reads=6\n",
              "sortmerna log content wrong (%s)" % label)
        check((out / "keep.txt").read_text() == "keep\n",
              "sortmerna %s removed unrelated output file" % label)
        calls = read_calls("sortmerna")
        check(len(calls) == 1, "sortmerna expected 1 call (%s)" % label)
        if calls:
            c = calls[0]
            a = c["argv"]
            refs = [str((w / "results/reference/rrna_fastas" / f).resolve())
                    for f in ("rrna_a.fa", "rrna_b.fa")]
            idx = str((w / "results/reference/sortmerna_index").resolve())
            r1 = str((w / "results/trimgalore/S1_trimmed_1_val_1.fq.gz").resolve())
            r2 = str((w / "results/trimgalore/S1_trimmed_2_val_2.fq.gz").resolve())
            expected = [
                "--ref", refs[0], "--ref", refs[1],
                "--idx-dir", idx,
                "--reads", r1, "--reads", r2,
                "--threads", "12", "--workdir", ".",
                "--aligned", "rRNA_reads", "--fastx", "--other", "non_rRNA_reads",
                "--paired_in", "--out2", "--num_alignments", "1", "-v", "--index", "0",
            ]
            check(a == expected, "sortmerna argv wrong (%s): %r" % (label, a))
            check(c["cwd"].startswith(str(tmp)) and "sortmerna.S1." in c["cwd"],
                  "sortmerna not run in rule scratch (%s): %r" % (label, c["cwd"]))

    # bbsplit twin reads BBSplit primary reads and publishes same declared outputs
    w = rr_work("sortmerna_bb")
    tmp = new_tmpdir("sortmerna_bb")
    run_ok(w, cmds["sortmerna_bbsplit"], "sortmerna_bbsplit", tmp,
           {"STUB_SORTMERNA_MODE": "ok"})
    calls = read_calls("sortmerna")
    if calls:
        a = calls[0]["argv"]
        reads = [a[i + 1] for i, x in enumerate(a) if x == "--reads"]
        check(len(reads) == 2 and all("results/bbsplit/S1_primary_" in r for r in reads),
              "sortmerna_bbsplit reads wrong: %r" % reads)
        check(not any("results/trimgalore" in r for r in reads),
              "sortmerna_bbsplit read trimmed instead of BBSplit primary reads")
    check((w / "results/sortmerna/S1_1.non_rRNA.fastq.gz").is_file(),
          "sortmerna_bbsplit did not publish outputs")

    # failure matrix for sortmerna
    for label, mode, token, seed_out in [
        ("fail", "fail", "stub sortmerna failure diagnostic", True),
        ("empty_file", "empty_file", "missing or empty output", False),
        ("corrupt_gz", "corrupt_gz", "not valid gzip", False),
        ("missing_rev", "missing_rev", "produced 0 reverse non-rRNA FASTQs", False),
        ("multiple_fwd", "multiple_fwd", "produced 2 forward non-rRNA FASTQs", False),
        ("missing_log", "missing_log", "did not produce rRNA_reads.log", False),
        ("empty_log", "empty_log", "sortmerna log missing or empty", False),
    ]:
        w = rr_work("sortmerna_" + label)
        tmp = new_tmpdir("sortmerna_" + label)
        out = w / "results/sortmerna"
        if seed_out:
            seed(out / "S1_1.non_rRNA.fastq.gz")
            seed(out / "S1_2.non_rRNA.fastq.gz")
            seed(out / "S1.sortmerna.log")
        run_fail(w, cmds["sortmerna"], "sortmerna " + label, tmp, token=token,
                 env={"STUB_SORTMERNA_MODE": mode})
        if seed_out:
            check_outputs_absent([out / "S1_1.non_rRNA.fastq.gz",
                                  out / "S1_2.non_rRNA.fastq.gz",
                                  out / "S1.sortmerna.log"], "sortmerna fail")

    w = rr_work("sortmerna_empty_reads")
    tmp = new_tmpdir("sortmerna_empty_reads")
    run_ok(w, cmds["sortmerna"], "sortmerna empty reads", tmp,
           {"STUB_SORTMERNA_MODE": "ok_empty_reads"})
    out = w / "results/sortmerna"
    check(gz_text(out / "S1_1.non_rRNA.fastq.gz") == ""
          and gz_text(out / "S1_2.non_rRNA.fastq.gz") == "",
          "sortmerna legitimate empty FASTQ not accepted")

    for label, mutate, token in [
        ("missing_input", lambda w: (w / "results/trimgalore/S1_trimmed_1_val_1.fq.gz").unlink(),
         "sortmerna input missing or empty"),
        ("empty_input", lambda w: write(w / "results/trimgalore/S1_trimmed_1_val_1.fq.gz", ""),
         "sortmerna input missing or empty"),
        ("missing_index", lambda w: shutil.rmtree(w / "results/reference/sortmerna_index"),
         "sortmerna_index missing"),
        ("missing_refs_dir", lambda w: shutil.rmtree(w / "results/reference/rrna_fastas"),
         "rrna_fastas missing"),
        ("empty_refs_dir", lambda w: [
            (w / "results/reference/rrna_fastas" / f).unlink()
            for f in ("rrna_a.fa", "rrna_b.fa")],
         "no rRNA reference FASTAs"),
    ]:
        w = rr_work("sortmerna_" + label)
        mutate(w)
        tmp = new_tmpdir("sortmerna_" + label)
        run_fail(w, cmds["sortmerna"], "sortmerna " + label, tmp, token=token)

    # input-inside-output symlink alias guard
    w = rr_work("sortmerna_alias")
    out = w / "results/sortmerna"
    write(out / "S1_trimmed_1_val_1.fq.gz", gz_bytes("@x\nA\n+\nI\n"))
    write(out / "S1_trimmed_2_val_2.fq.gz", gz_bytes("@x\nA\n+\nI\n"))
    shutil.rmtree(w / "results/trimgalore")
    os.symlink(out, w / "results/trimgalore")
    tmp = new_tmpdir("sortmerna_alias")
    run_fail(w, cmds["sortmerna"], "sortmerna input alias", tmp,
             token="lies inside stale output path")

    # --- bowtie2_align_rrna + bbsplit twin ---
    bow_expected = [
        "-x", "results/reference/bowtie2_rrna_index/rrna",
        "-1", "results/trimgalore/S1_trimmed_1_val_1.fq.gz",
        "-2", "results/trimgalore/S1_trimmed_2_val_2.fq.gz",
        "--threads", "12",
        "--rg-id", "S1.bowtie2_rrna", "--rg", "SM:S1.bowtie2_rrna",
        "--very-sensitive-local",
    ]
    for label, kind in [("bt2", "bt2"), ("bt2l", "bt2l")]:
        w = rr_work("bowtie2_" + label, index_kind=kind)
        tmp = new_tmpdir("bowtie2_" + label)
        out = w / "results/bowtie2_rrna"
        seed(out / "S1.bowtie2_rrna.bam")
        seed(out / "S1.bowtie2_rrna.log")
        write(out / "keep.txt", "keep\n")
        run_ok(w, cmds["bowtie2"], "bowtie2 " + label, tmp, {"STUB_BOWTIE2_MODE": "ok"})
        bam = out / "S1.bowtie2_rrna.bam"
        log = out / "S1.bowtie2_rrna.log"
        check("BAM_MAGIC" in bam.read_text() and "threads=12" in bam.read_text()
              and "source_lines=3" in bam.read_text() and "PAIRS=2" in bam.read_text(),
              "bowtie2/samtools piped BAM content wrong (%s): %r"
              % (label, bam.read_text()))
        check("10 reads; of these:" in log.read_text()
              and "4 (40.00%) aligned 1 time" in log.read_text(),
              "bowtie2 log content wrong (%s)" % label)
        check((out / "keep.txt").read_text() == "keep\n",
              "bowtie2 %s removed unrelated output file" % label)
        bcalls = read_calls("bowtie2")
        check(len(bcalls) == 1 and bcalls[0]["argv"] == bow_expected,
              "bowtie2 argv wrong (%s): %r" % (label, bcalls[0]["argv"] if bcalls else None))
        scalls = read_calls("samtools")
        check(len(scalls) == 1 and scalls[0]["argv"][:4] == [
            "view", "--threads", "12", "-o"]
              and scalls[0]["argv"][4].startswith(str(tmp))
              and scalls[0]["argv"][4].endswith("/S1.bowtie2_rrna.bam")
              and scalls[0]["argv"][5] == "-",
              "bowtie2 pipeline samtools argv wrong: %r"
              % (scalls[0]["argv"] if scalls else None))

    # bbsplit twin reads primary inputs and publishes same declared paths
    w = rr_work("bowtie2_bb")
    tmp = new_tmpdir("bowtie2_bb")
    run_ok(w, cmds["bowtie2_bbsplit"], "bowtie2_bbsplit", tmp,
           {"STUB_BOWTIE2_MODE": "ok"})
    bcalls = read_calls("bowtie2")
    if bcalls:
        a = bcalls[0]["argv"]
        check(a[a.index("-1") + 1] == "results/bbsplit/S1_primary_1.fastq.gz"
              and a[a.index("-2") + 1] == "results/bbsplit/S1_primary_2.fastq.gz",
              "bowtie2_bbsplit reads wrong: %r" % a)
    check((w / "results/bowtie2_rrna/S1.bowtie2_rrna.bam").is_file(),
          "bowtie2_bbsplit did not publish BAM")

    for label, env, token, seed_out in [
        ("bowtie_fail", {"STUB_BOWTIE2_MODE": "fail"},
         "stub bowtie2 failure diagnostic", True),
        ("empty_log", {"STUB_BOWTIE2_MODE": "empty_log"},
         "bowtie2 rRNA log missing or empty", False),
        ("samtools_fail", {"STUB_SAMTOOLS_MODE": "fail"},
         "bowtie2 rRNA alignment pipeline failed", False),
        ("samtools_empty", {"STUB_SAMTOOLS_MODE": "empty_output"},
         "bowtie2 rRNA BAM missing or empty", False),
        ("samtools_missing", {"STUB_SAMTOOLS_MODE": "missing_output"},
         "bowtie2 rRNA BAM missing or empty", False),
    ]:
        w = rr_work("bowtie2_" + label)
        tmp = new_tmpdir("bowtie2_" + label)
        out = w / "results/bowtie2_rrna"
        if seed_out:
            seed(out / "S1.bowtie2_rrna.bam")
            seed(out / "S1.bowtie2_rrna.log")
        run_fail(w, cmds["bowtie2"], "bowtie2 " + label, tmp, token=token, env=env)
        if seed_out:
            check_outputs_absent([out / "S1.bowtie2_rrna.bam",
                                  out / "S1.bowtie2_rrna.log"], "bowtie2 " + label)

    w = rr_work("bowtie2_no_index")
    shutil.rmtree(w / "results/reference/bowtie2_rrna_index")
    tmp = new_tmpdir("bowtie2_no_index")
    run_fail(w, cmds["bowtie2"], "bowtie2 missing index", tmp,
             token="bowtie2 rRNA index missing")
    w = rr_work("bowtie2_empty_index")
    for f in (w / "results/reference/bowtie2_rrna_index").iterdir():
        f.unlink()
    tmp = new_tmpdir("bowtie2_empty_index")
    run_fail(w, cmds["bowtie2"], "bowtie2 no index files", tmp,
             token="Bowtie2 index files not found")
    w = rr_work("bowtie2_multi_index")
    write(w / "results/reference/bowtie2_rrna_index/other.rev.1.bt2", "x\n")
    tmp = new_tmpdir("bowtie2_multi_index")
    run_fail(w, cmds["bowtie2"], "bowtie2 multiple indexes", tmp,
             token="multiple Bowtie2 rRNA index basenames")
    w = rr_work("bowtie2_missing_read")
    (w / "results/trimgalore/S1_trimmed_1_val_1.fq.gz").unlink()
    tmp = new_tmpdir("bowtie2_missing_read")
    run_fail(w, cmds["bowtie2"], "bowtie2 missing read", tmp,
             token="bowtie2 rRNA read 1 missing or empty")

    # --- samtools_view_rrna ---
    view_expected_prefix = ["view", "--threads", "1", "-f", "12", "-o"]
    for label, pairs in [("pairs2", 2), ("pairs0", 0)]:
        w = rr_work("samview_" + label)
        tmp = new_tmpdir("samview_" + label)
        out = w / "results/bowtie2_rrna"
        write(out / "S1.bowtie2_rrna.bam",
              "BAM_MAGIC\nthreads=12\nPAIRS=%d\nsource_lines=3\n" % pairs)
        seed(out / "S1.bowtie2_unmapped.bam")
        write(out / "keep.txt", "keep\n")
        run_ok(w, cmds["samtools_view"], "samtools_view " + label, tmp,
               {"STUB_SAMTOOLS_MODE": "ok"})
        final = out / "S1.bowtie2_unmapped.bam"
        txt = final.read_text()
        check("UNMAPPED_BAM" in txt and "threads=1" in txt and "flag=12" in txt
              and "source=S1.bowtie2_rrna.bam" in txt
              and "input_PAIRS=%d" % pairs in txt,
              "samtools_view content wrong (%s): %r" % (label, txt))
        check((out / "keep.txt").read_text() == "keep\n",
              "samtools_view %s removed unrelated file" % label)
        calls = read_calls("samtools")
        check(len(calls) == 1 and calls[0]["argv"][:6] == view_expected_prefix
              and calls[0]["argv"][6].startswith(str(tmp))
              and calls[0]["argv"][6].endswith("/S1.bowtie2_unmapped.bam")
              and calls[0]["argv"][7] == "results/bowtie2_rrna/S1.bowtie2_rrna.bam",
              "samtools_view argv wrong: %r" % (calls[0]["argv"] if calls else None))

    for label, mode, token, seed_out in [
        ("fail", "fail", "stub samtools view failure diagnostic", True),
        ("empty_output", "empty_output", "produced missing or empty", False),
        ("missing_output", "missing_output", "produced missing or empty", False),
    ]:
        w = rr_work("samview_" + label)
        tmp = new_tmpdir("samview_" + label)
        out = w / "results/bowtie2_rrna"
        write(out / "S1.bowtie2_rrna.bam", "BAM_MAGIC\nPAIRS=2\n")
        if seed_out:
            seed(out / "S1.bowtie2_unmapped.bam")
        run_fail(w, cmds["samtools_view"], "samtools_view " + label, tmp,
                 token=token, env={"STUB_SAMTOOLS_MODE": mode})
        if seed_out:
            check_outputs_absent([out / "S1.bowtie2_unmapped.bam"],
                                 "samtools_view " + label)
    w = rr_work("samview_missing_input")
    tmp = new_tmpdir("samview_missing_input")
    run_fail(w, cmds["samtools_view"], "samtools_view missing input", tmp,
             token="bowtie2 rRNA BAM missing or empty")

    # --- samtools_fastq_rrna ---
    fastq_expected_tail = ["--threads", "1"]
    for label, pairs in [("pairs2", 2), ("pairs0", 0)]:
        w = rr_work("samfastq_" + label)
        tmp = new_tmpdir("samfastq_" + label)
        out = w / "results/bowtie2_rrna"
        write(out / "S1.bowtie2_unmapped.bam",
              "UNMAPPED_BAM\nflag=12\nPAIRS=%d\n" % pairs)
        seed(out / "S1.bowtie2_filtered_1.fastq.gz")
        seed(out / "S1.bowtie2_filtered_2.fastq.gz")
        write(out / "keep.txt", "keep\n")
        run_ok(w, cmds["samtools_fastq"], "samtools_fastq " + label, tmp,
               {"STUB_SAMTOOLS_MODE": "ok"})
        f1 = out / "S1.bowtie2_filtered_1.fastq.gz"
        f2 = out / "S1.bowtie2_filtered_2.fastq.gz"
        exp1 = "".join("@S1_unmapped_pair%d/1\nACGT\n+\nIIII\n" % i
                       for i in range(1, pairs + 1))
        exp2 = "".join("@S1_unmapped_pair%d/2\nACGT\n+\nIIII\n" % i
                       for i in range(1, pairs + 1))
        check(gz_text(f1) == exp1 and gz_text(f2) == exp2,
              "samtools_fastq content wrong (%s): %r / %r"
              % (label, gz_text(f1), gz_text(f2)))
        check((out / "keep.txt").read_text() == "keep\n",
              "samtools_fastq %s removed unrelated file" % label)
        calls = read_calls("samtools")
        if calls:
            a = calls[0]["argv"]
            check(a[:2] == ["fastq", "--threads"] and a[2] == "1",
                  "samtools_fastq threads != 1: %r" % a[:4])
            check("-0" in a and a[a.index("-0") + 1].startswith(str(tmp))
                  and a[a.index("-0") + 1].endswith("/S1.bowtie2_filtered_other.fastq.gz"),
                  "samtools_fastq -0 not staged in scratch")
            check("-1" in a and a[a.index("-1") + 1].startswith(str(tmp))
                  and a[a.index("-1") + 1].endswith("/S1.bowtie2_filtered_1.fastq.gz"),
                  "samtools_fastq -1 not staged in scratch")
            check("-2" in a and a[a.index("-2") + 1].startswith(str(tmp))
                  and a[a.index("-2") + 1].endswith("/S1.bowtie2_filtered_2.fastq.gz"),
                  "samtools_fastq -2 not staged in scratch")
            check("-s" in a and a[a.index("-s") + 1].startswith(str(tmp))
                  and a[a.index("-s") + 1].endswith("/S1.bowtie2_filtered_singleton.fastq.gz"),
                  "samtools_fastq -s not staged in scratch")
            pos = [x for x in a if not x.startswith("-") and
                   x not in ("fastq", "1", a[a.index("-0") + 1],
                             a[a.index("-1") + 1], a[a.index("-2") + 1],
                             a[a.index("-s") + 1])]
            check(pos == ["results/bowtie2_rrna/S1.bowtie2_unmapped.bam"],
                  "samtools_fastq input positional wrong: %r" % pos)

    for label, mode, token, seed_out in [
        ("fail", "fail", "stub samtools fastq failure diagnostic", True),
        ("corrupt_gz", "corrupt_gz", "not valid gzip", False),
        ("missing_1", "missing_1", "did not produce", False),
        ("missing_2", "missing_2", "did not produce", False),
        ("zero_2", "zero_2", "not valid gzip", False),
    ]:
        w = rr_work("samfastq_" + label)
        tmp = new_tmpdir("samfastq_" + label)
        out = w / "results/bowtie2_rrna"
        write(out / "S1.bowtie2_unmapped.bam", "UNMAPPED_BAM\nPAIRS=2\n")
        if seed_out:
            seed(out / "S1.bowtie2_filtered_1.fastq.gz")
            seed(out / "S1.bowtie2_filtered_2.fastq.gz")
        run_fail(w, cmds["samtools_fastq"], "samtools_fastq " + label, tmp,
                 token=token, env={"STUB_SAMTOOLS_MODE": mode})
        if seed_out:
            check_outputs_absent([out / "S1.bowtie2_filtered_1.fastq.gz",
                                  out / "S1.bowtie2_filtered_2.fastq.gz"],
                                 "samtools_fastq " + label)
    w = rr_work("samfastq_empty_gz")
    tmp = new_tmpdir("samfastq_empty_gz")
    out = w / "results/bowtie2_rrna"
    write(out / "S1.bowtie2_unmapped.bam", "UNMAPPED_BAM\nPAIRS=0\n")
    run_ok(w, cmds["samtools_fastq"], "samtools_fastq empty gz", tmp,
           {"STUB_SAMTOOLS_MODE": "empty_gz"})
    check(gz_text(out / "S1.bowtie2_filtered_1.fastq.gz") == ""
          and gz_text(out / "S1.bowtie2_filtered_2.fastq.gz") == "",
          "samtools_fastq legitimate empty gz rejected")
    w = rr_work("samfastq_missing_input")
    tmp = new_tmpdir("samfastq_missing_input")
    run_fail(w, cmds["samtools_fastq"], "samtools_fastq missing input", tmp,
             token="bowtie2 unmapped-pair BAM missing or empty")

    # --- ribodetector + bbsplit twin (read-length derivation branches) ---
    ribo_stats_cases = [
        ("round_half_up", None, "101"),
        ("fallback_header_only",
         "file\tformat\ttype\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\n", "100"),
        ("fallback_no_avg_len",
         "file\tformat\ttype\tnum_seqs\tsum_len\tmin_len\tmax_len\n"
         "r1.fq\tFASTQ\trevcomp\t5\t500\t50\t150\n", "100"),
        ("single_row",
         "file\tformat\ttype\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\n"
         "r1.fq\tFASTQ\trevcomp\t5\t750\t50\t150\t150\n", "150"),
        ("mean_round",
         "file\tformat\ttype\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\n"
         "r1.fq\tFASTQ\trevcomp\t5\t250\t50\t50\t150\n"
         "r2.fq\tFASTQ\trevcomp\t5\t302\t50\t60.4\t150\n", "55"),
    ]
    for label, stats, exp_len in ribo_stats_cases:
        w = rr_work("ribo_" + label, stats_text=stats)
        tmp = new_tmpdir("ribo_" + label)
        out = w / "results/ribodetector"
        seed(out / "S1_1.non_rRNA.fastq.gz", "stale")
        seed(out / "S1_2.non_rRNA.fastq.gz", "stale")
        seed(out / "S1.log", "stale")
        write(out / "keep.txt", "keep\n")
        run_ok(w, cmds["ribodetector"], "ribodetector " + label, tmp,
               {"STUB_RIBODETECTOR_MODE": "ok"})
        check(gz_text(out / "S1_1.non_rRNA.fastq.gz") == "@S1_nonrRNA/1\nACGT\n+\nIIII\n"
              and gz_text(out / "S1_2.non_rRNA.fastq.gz") == "@S1_nonrRNA/2\nTGCA\n+\nIIII\n",
              "ribodetector output content wrong (%s)" % label)
        check((out / "S1.log").read_text() ==
              "total_reads=10\nrRNA_reads=2\nnon_rRNA_reads=8\nread_length=%s\n" % exp_len,
              "ribodetector log/read_length wrong (%s): %r"
              % (label, (out / "S1.log").read_text()))
        check((out / "keep.txt").read_text() == "keep\n",
              "ribodetector %s removed unrelated file" % label)
        calls = read_calls("ribodetector_cpu")
        check(len(calls) == 1, "ribodetector expected 1 call (%s)" % label)
        if calls:
            a = calls[0]["argv"]
            check("-i" in a and a[a.index("-i") + 1: a.index("-i") + 3] == [
                "results/trimgalore/S1_trimmed_1_val_1.fq.gz",
                "results/trimgalore/S1_trimmed_2_val_2.fq.gz"],
                "ribodetector -i wrong: %r" % a)
            check("-e" in a and a[a.index("-e") + 1] == "rrna",
                  "ribodetector missing upstream -e rrna: %r" % a)
            check("-l" in a and a[a.index("-l") + 1] == exp_len,
                  "ribodetector -l expected %s got %r" % (exp_len, a))
            check("-t" in a and a[a.index("-t") + 1] == "6",
                  "ribodetector -t wrong")
            check("-o" in a and a[a.index("-o") + 1].startswith(str(tmp))
                  and a[a.index("-o") + 1].endswith("/S1_1.nonrna.1.fastq.gz")
                  and a[a.index("-o") + 2].startswith(str(tmp))
                  and a[a.index("-o") + 2].endswith("/S1_2.nonrna.2.fastq.gz"),
                  "ribodetector -o not staged in scratch: %r" % a)
            check("--log" in a and a[a.index("--log") + 1].startswith(str(tmp))
                  and a[a.index("--log") + 1].endswith("/S1.log"),
                  "ribodetector --log not staged in scratch")

    # bbsplit twin reads BBSplit primary FASTQs
    w = rr_work("ribo_bb")
    tmp = new_tmpdir("ribo_bb")
    run_ok(w, cmds["ribodetector_bbsplit"], "ribodetector_bbsplit", tmp,
           {"STUB_RIBODETECTOR_MODE": "ok"})
    calls = read_calls("ribodetector_cpu")
    if calls:
        a = calls[0]["argv"]
        check(a[a.index("-i") + 1: a.index("-i") + 3] == [
            "results/bbsplit/S1_primary_1.fastq.gz",
            "results/bbsplit/S1_primary_2.fastq.gz"],
            "ribodetector_bbsplit -i wrong: %r" % a)
    check((w / "results/ribodetector/S1_1.non_rRNA.fastq.gz").is_file(),
          "ribodetector_bbsplit did not publish output")

    for label, mode, token, seed_out in [
        ("fail", "fail", "stub ribodetector failure diagnostic", True),
        ("empty_out", "empty_out", "did not produce", False),
        ("corrupt_gz", "corrupt_gz", "not valid gzip", False),
        ("missing_o2", "missing_o2", "did not produce", False),
        ("empty_log", "empty_log", "log missing or empty", False),
    ]:
        w = rr_work("ribo_" + label)
        tmp = new_tmpdir("ribo_" + label)
        out = w / "results/ribodetector"
        if seed_out:
            seed(out / "S1_1.non_rRNA.fastq.gz")
            seed(out / "S1_2.non_rRNA.fastq.gz")
            seed(out / "S1.log")
        run_fail(w, cmds["ribodetector"], "ribodetector " + label, tmp,
                 token=token, env={"STUB_RIBODETECTOR_MODE": mode})
        if seed_out:
            check_outputs_absent([out / "S1_1.non_rRNA.fastq.gz",
                                  out / "S1_2.non_rRNA.fastq.gz",
                                  out / "S1.log"], "ribodetector fail")
    w = rr_work("ribo_empty_gz")
    tmp = new_tmpdir("ribo_empty_gz")
    run_ok(w, cmds["ribodetector"], "ribodetector empty gz", tmp,
           {"STUB_RIBODETECTOR_MODE": "ok_empty"})
    out = w / "results/ribodetector"
    check(gz_text(out / "S1_1.non_rRNA.fastq.gz") == ""
          and gz_text(out / "S1_2.non_rRNA.fastq.gz") == "",
          "ribodetector legitimate empty FASTQ rejected")
    for label, mutate, token in [
        ("missing_read", lambda w: (w / "results/trimgalore/S1_trimmed_1_val_1.fq.gz").unlink(),
         "ribodetector input FASTQ missing or empty"),
        ("empty_read", lambda w: write(w / "results/trimgalore/S1_trimmed_1_val_1.fq.gz", ""),
         "ribodetector input FASTQ missing or empty"),
        ("missing_stats", lambda w: (w / "results/ribodetector/S1.seqkit_stats.tsv").unlink(),
         "ribodetector seqkit stats missing or empty"),
        ("empty_stats", lambda w: write(w / "results/ribodetector/S1.seqkit_stats.tsv", ""),
         "ribodetector seqkit stats missing or empty"),
    ]:
        w = rr_work("ribo_" + label)
        mutate(w)
        tmp = new_tmpdir("ribo_" + label)
        run_fail(w, cmds["ribodetector"], "ribodetector " + label, tmp, token=token)

    # --- bbsplit ---
    w = rr_work("bbsplit")
    tmp = new_tmpdir("bbsplit")
    out = w / "results/bbsplit"
    seed(out / "S1_primary_1.fastq.gz", "stale")
    seed(out / "S1_primary_2.fastq.gz", "stale")
    seed(out / "S1.stats.txt", "stale")
    seed(out / "log/S1.log", "stale")
    write(out / "keep.txt", "keep\n")
    write(out / "log/keep.txt", "keep\n")
    run_ok(w, cmds["bbsplit"], "bbsplit", tmp, {"STUB_BBSPLIT_MODE": "ok"})
    check(gz_text(out / "S1_primary_1.fastq.gz") == "@S1_primary/1\nACGT\n+\nIIII\n"
          and gz_text(out / "S1_primary_2.fastq.gz") == "@S1_primary/2\nTGCA\n+\nIIII\n",
          "bbsplit primary FASTQ content wrong")
    check((out / "S1.stats.txt").read_text() ==
          "#name\t%unambiguous_reads\t%ambiguous_reads\nS1_primary\t100\t10\n",
          "bbsplit stats content wrong")
    check((out / "log/S1.log").read_text() == "BBSplit stub reads=110\n",
          "bbsplit log content wrong")
    check((out / "keep.txt").read_text() == "keep\n"
          and (out / "log/keep.txt").read_text() == "keep\n",
          "bbsplit removed unrelated files")
    summary = w / "results/reference/bbsplit_index/ref/genome/summary.txt"
    check("last modified\t0" in summary.read_text(),
          "bbsplit mutated the staged reference index summary")
    calls = read_calls("bbsplit")
    check(len(calls) == 1, "bbsplit expected 1 call")
    if calls:
        c = calls[0]
        a = c["argv"]
        m = re.search(r"XMX=\$\(\( (\d+) \* 8 / 10 \)\)", cmds["bbsplit"])
        xmx = ("-Xmx%dM" % (int(m.group(1)) * 8 // 10)) if m else "-Xmx?"
        r1 = str((w / "results/trimgalore/S1_trimmed_1_val_1.fq.gz").resolve())
        r2 = str((w / "results/trimgalore/S1_trimmed_2_val_2.fq.gz").resolve())
        expected = [
            xmx, "path=index_writable", "threads=12",
            "in=" + r1, "in2=" + r2,
            "basename=S1_%_#.fastq.gz", "refstats=S1.stats.txt",
            "build=1", "ambiguous2=all", "maxindel=150000", "ow=f",
        ]
        check(a == expected, "bbsplit argv wrong: %r (expected %r)" % (a, expected))
        check(c["cwd"].startswith(str(tmp)) and "bbsplit.S1." in c["cwd"],
              "bbsplit not run in rule scratch: %r" % c["cwd"])
    jcalls = read_calls("jshell")
    check(len(jcalls) == 1 and jcalls[0]["argv"] == [
        "-J-Djdk.lang.Process.launchMechanism=vfork", "-"]
          and 'Paths.get("index_writable/ref/genome/genome.fa")' in jcalls[0]["stdin"],
          "bbsplit jshell probe args/stdin wrong: %r" % (jcalls[0] if jcalls else None))

    for label, mode, token, seed_out in [
        ("jshell_fail", None, "jshell timestamp probe failed", True),
        ("jshell_no_number", None, "jshell returned no timestamp", True),
        ("fail", "fail", "bbsplit failed for S1", True),
        ("missing_primary", "missing_primary", "bbsplit did not produce", False),
        ("empty_primary", "empty_primary", "bbsplit did not produce", False),
        ("corrupt_gz", "corrupt_gz", "not valid gzip", False),
        ("empty_stats", "empty_stats", "bbsplit stats missing or empty", False),
    ]:
        w = rr_work("bbsplit_" + label)
        tmp = new_tmpdir("bbsplit_" + label)
        out = w / "results/bbsplit"
        if seed_out:
            seed(out / "S1_primary_1.fastq.gz")
            seed(out / "S1_primary_2.fastq.gz")
            seed(out / "S1.stats.txt")
            seed(out / "log/S1.log")
        env = {}
        if label == "jshell_fail":
            env["STUB_JSHELL_MODE"] = "fail"
        elif label == "jshell_no_number":
            env["STUB_JSHELL_MODE"] = "no_number"
        else:
            env["STUB_BBSPLIT_MODE"] = mode
        run_fail(w, cmds["bbsplit"], "bbsplit " + label, tmp, token=token, env=env)
        if label in ("jshell_fail", "jshell_no_number"):
            check(read_calls("bbsplit") == [], "bbsplit ran after jshell probe failed")
        if seed_out:
            check_outputs_absent([out / "S1_primary_1.fastq.gz",
                                  out / "S1_primary_2.fastq.gz",
                                  out / "S1.stats.txt", out / "log/S1.log"],
                                 "bbsplit " + label)
    w = rr_work("bbsplit_fail_diag")
    tmp = new_tmpdir("bbsplit_fail_diag")
    p = run_fail(w, cmds["bbsplit"], "bbsplit diagnostic", tmp,
                 token="stub bbsplit failure diagnostic",
                 env={"STUB_BBSPLIT_MODE": "fail"})
    check("ERROR: bbsplit failed for S1" in (p.stderr + p.stdout),
          "bbsplit failure context not surfaced")
    for label, mutate, token in [
        ("missing_input", lambda w: (w / "results/trimgalore/S1_trimmed_1_val_1.fq.gz").unlink(),
         "bbsplit input read missing or empty"),
        ("missing_index", lambda w: shutil.rmtree(w / "results/reference/bbsplit_index"),
         "bbsplit index directory missing ref/"),
    ]:
        w = rr_work("bbsplit_" + label)
        mutate(w)
        tmp = new_tmpdir("bbsplit_" + label)
        run_fail(w, cmds["bbsplit"], "bbsplit " + label, tmp, token=token)
    print("  rRNA/BBSplit chain (rrna_fastas_prepare/sortmerna/bowtie2/samtools/ribodetector/bbsplit) executed PASS")


# ---------------------------------------------------------------------------
def main():
    try:
        install_stubs()
        _thread_clamp_self_test()
        if "static" in SECTIONS:
            static_section()
        if "plan" in SECTIONS:
            plan_section()
        if "contaminant" in SECTIONS:
            contaminant_section()
        if "bigwig" in SECTIONS:
            bigwig_section()
        if "rrna" in SECTIONS:
            rrna_section()
    except TestFailure:
        pass
    except Exception as exc:
        FAILURES.append("unexpected exception: %r" % (exc,))
        print("FAIL: unexpected exception: %r" % (exc,), file=sys.stderr)
        import traceback
        traceback.print_exc()
        return 1
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    if FAILURES:
        print("\n%d OPTIONAL BRANCH TEST FAILURE(S)" % len(FAILURES), file=sys.stderr)
        for f in FAILURES:
            print(" -", f, file=sys.stderr)
        return 1
    print("optional_branches_test PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
