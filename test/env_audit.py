#!/usr/bin/env python3
"""Environment-pin audit + full container sweep for oxo-flow-rnaseq.

Checks:
  * every rule declares a conda environment spec under envs/ and it exists;
  * every envs/*.yaml is referenced by at least one rule (no dead envs);
  * every ordinary dependency in every env spec is exactly version-pinned
    (no floating ranges, no pip subsections, no unpinned transitive add-ons);
  * no rule/environment/reference uses container/docker/singularity
    directives (all execution resolves to pinned conda specs).
"""
import glob
import os
import re
import sys
import tomllib

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
errors = []


def fail(msg):
    errors.append(msg)


def load_rules():
    rules = []
    for path in [os.path.join(ROOT, "main.oxoflow")] + sorted(
        glob.glob(os.path.join(ROOT, "modules", "*.oxoflow"))
    ):
        with open(path, "rb") as fh:
            data = tomllib.load(fh)
        for rule in data.get("rules", []):
            rules.append((os.path.relpath(path, ROOT), rule))
    return rules


def parse_pin(deps, pkg_name):
    """Return the version of an exact `pkg_name=<version>` dependency, or None."""
    for dep in deps:
        body = dep.split("::", 1)[-1]
        if "=" not in body:
            continue
        name, ver = body.split("=", 1)
        if name == pkg_name:
            return ver.split("=", 1)[0]
    return None


def pysam_samtools_compat(deps):
    """Known conda incompatibility: upstream pysam=0.22.0 caps libzlib <1.3.0a0
    while samtools >=1.22 (via htslib) needs libzlib >=1.3.1, so an env pinning
    both is unsatisfiable (observed: host env-prebuild solve failure)."""
    issues = []
    pysam = parse_pin(deps, "pysam")
    samtools = parse_pin(deps, "samtools")
    if pysam == "0.22.0" and samtools:
        m = re.match(r"(\d+)\.(\d+)", samtools)
        if m and (int(m.group(1)), int(m.group(2))) >= (1, 22):
            issues.append(
                f"unsolvable pin combination: pysam=0.22.0 (libzlib <1.3.0a0) "
                f"with samtools={samtools} (needs libzlib >=1.3.1 for samtools >=1.22); "
                "use samtools=1.21 or newer pysam"
            )
    return issues


def parse_env(path):
    with open(path) as fh:
        lines = [ln.rstrip("\n") for ln in fh]
    deps = []
    channels = []
    section = None
    for raw in lines:
        line = raw.split("#", 1)[0].rstrip()
        if not line.strip():
            continue
        if not line.startswith(" "):
            if line.startswith("channels:"):
                section = "channels"
            elif line.startswith("dependencies:"):
                section = "dependencies"
            else:
                section = None
            continue
        stripped = line.strip()
        if stripped.startswith("- "):
            item = stripped[2:].strip()
            if section == "channels":
                channels.append(item)
            elif section == "dependencies":
                deps.append(item)
    return channels, deps


# 1. Rule -> conda env resolution + container sweep.
rules = load_rules()
used_envs = set()
for rel, rule in rules:
    name = rule.get("name", "<unnamed>")
    env = rule.get("environment") or {}
    if any(k in env for k in ("container", "docker", "singularity", "image")):
        fail(f"{rel}:{name}: container directive present in rule environment: {env}")
    conda = env.get("conda")
    if not conda:
        fail(f"{rel}:{name}: rule has no pinned conda environment (env_group/system not allowed)")
        continue
    if not isinstance(conda, str) or not conda.startswith("envs/"):
        fail(f"{rel}:{name}: conda env spec must live under envs/: {conda!r}")
        continue
    spec = os.path.normpath(os.path.join(ROOT, conda))
    if not os.path.isfile(spec):
        fail(f"{rel}:{name}: env spec missing: {conda}")
        continue
    used_envs.add(os.path.relpath(spec, ROOT))

# 2. No container/docker/singularity directives anywhere in workflow files.
for path in [os.path.join(ROOT, "main.oxoflow")] + sorted(
    glob.glob(os.path.join(ROOT, "modules", "*.oxoflow"))
):
    rel = os.path.relpath(path, ROOT)
    with open(path) as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.split("#", 1)[0]
            if re.search(r"\b(container|docker|singularity|apptainer)\b", line, re.I):
                fail(f"{rel}:{lineno}: container directive in workflow text: {raw.strip()[:120]}")

# 3. Env spec pin audit + reference coverage.
env_files = sorted(glob.glob(os.path.join(ROOT, "envs", "*.yaml")))
referenced = set()
pin_re = re.compile(r"^(?:[A-Za-z0-9_.-]+::)?[A-Za-z0-9_.-]+=[^=<>!\s]+(?:=[^\s]+)?$")
for path in env_files:
    rel = os.path.relpath(path, ROOT)
    referenced.add(rel)
    if rel not in used_envs:
        fail(f"{rel}: env spec is not referenced by any rule")
    channels, deps = parse_env(path)
    if not channels:
        fail(f"{rel}: no conda channels declared")
    if not deps:
        fail(f"{rel}: no dependencies declared")
    if any(d in ("pip", "pip:") for d in deps):
        fail(f"{rel}: pip subsection present; all deps must be exact conda pins")
    for dep in deps:
        if not pin_re.match(dep):
            fail(f"{rel}: dependency is not an exact conda pin: {dep!r}")
    for issue in pysam_samtools_compat(deps):
        fail(f"{rel}: {issue}")
unreferenced = used_envs - referenced
for rel in sorted(unreferenced):
    fail(f"{rel}: referenced env spec not found")

# 4. No rule may rely on implicit system environment: already enforced in (1).

# Self-test for the pin-compatibility guard: it must flag the reverted
# umitools.yaml combination and accept the fixed one (so a future edit that
# restores samtools=1.25 with pysam=0.22.0 fails this audit, and the guard
# itself cannot silently become a no-op).
_selftest_bad = ["bioconda::umi_tools=1.1.6", "bioconda::pysam=0.22.0",
                 "bioconda::samtools=1.25"]
_selftest_fixed = ["bioconda::umi_tools=1.1.6", "bioconda::pysam=0.22.0",
                   "bioconda::samtools=1.21"]
_selftest_no_pysam = ["bioconda::umicollapse=1.1.0", "bioconda::samtools=1.25"]
if not pysam_samtools_compat(_selftest_bad):
    fail("env_audit self-test: pysam_samtools_compat failed to flag samtools=1.25 with pysam=0.22.0")
if pysam_samtools_compat(_selftest_fixed):
    fail("env_audit self-test: pysam_samtools_compat flagged compatible samtools=1.21")
if pysam_samtools_compat(_selftest_no_pysam):
    fail("env_audit self-test: pysam_samtools_compat flagged an env without pysam")

if errors:
    for e in errors:
        print(f"FAIL [env_audit]: {e}", file=sys.stderr)
    sys.exit(1)

print(
    f"  env audit: {len(rules)} rules -> {len(env_files)} pinned conda specs, "
    "all direct deps exact-pinned, pin-compatibility self-test, no container/docker/singularity directives PASS"
)
