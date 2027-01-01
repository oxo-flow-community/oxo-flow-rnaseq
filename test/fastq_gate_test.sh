#!/usr/bin/env bash
# Branch-matrix + executed tests for the min_trimmed_reads marker-gated
# fastqc_filtered rules, skip_trimming/skip_markduplicates passthrough
# rewiring, and the filtered-read FastQC symlink handling.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
OXO=${1:-${OXO:-oxo-flow}}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# ---------------------------------------------------------------------------
# 1. Gate structure + real-engine marker-boundary checks + bypass
# ---------------------------------------------------------------------------
python3 - "$ROOT/modules/fastq_qc.oxoflow" "$TMP" "$OXO" <<'PY'
import json, os, shutil, subprocess, sys, tomllib
rules = tomllib.load(open(sys.argv[1], "rb"))["rules"]
by_name = {r["name"]: r for r in rules}
gate_expr = ("regex_extract('logs/trim_gate/{sample}.pass', '([01])', 1) == 1")
expected = {
    "fastqc_filtered_bbsplit": (
        "!config.skip_fastqc && !config.skip_bbsplit && !config.remove_ribo_rna",
        {"skip_fastqc": False, "skip_bbsplit": False, "remove_ribo_rna": False,
         "ribo_removal_tool": "sortmerna", "skip_trimming": False},
    ),
    "fastqc_filtered_sortmerna": (
        "!config.skip_fastqc && config.remove_ribo_rna && config.ribo_removal_tool == 'sortmerna'",
        {"skip_fastqc": False, "skip_bbsplit": True, "remove_ribo_rna": True,
         "ribo_removal_tool": "sortmerna", "skip_trimming": False},
    ),
    "fastqc_filtered_bowtie2": (
        "!config.skip_fastqc && config.remove_ribo_rna && config.ribo_removal_tool == 'bowtie2'",
        {"skip_fastqc": False, "skip_bbsplit": True, "remove_ribo_rna": True,
         "ribo_removal_tool": "bowtie2", "skip_trimming": False},
    ),
    "fastqc_filtered_ribodetector": (
        "!config.skip_fastqc && config.remove_ribo_rna && config.ribo_removal_tool == 'ribodetector'",
        {"skip_fastqc": False, "skip_bbsplit": True, "remove_ribo_rna": True,
         "ribo_removal_tool": "ribodetector", "skip_trimming": False},
    ),
}
tmp = sys.argv[2]
oxo = sys.argv[3]
if os.sep in oxo:
    oxo = os.path.abspath(oxo)
else:
    oxo = shutil.which(oxo) or oxo

def engine_plan(work, when, cfg):
    values = {
        "out_dir": "results",
        "skip_fastqc": False,
        "skip_bbsplit": True,
        "remove_ribo_rna": False,
        "ribo_removal_tool": "sortmerna",
        "skip_trimming": False,
        "min_trimmed_reads": 10,
    }
    values.update(cfg)
    cfg_toml = "\n".join(f"{k} = {json.dumps(v)}" for k, v in values.items())
    text = f"""[workflow]
name = "trim-gate-marker"

[config]
{cfg_toml}

[[rules]]
name = "gate"
output = ["gate.txt"]
when = {json.dumps(when)}
shell = "printf ok > gate.txt"
"""
    wf = os.path.join(work, "w.oxoflow")
    with open(wf, "w") as f:
        f.write(text)
    p = subprocess.run(
        [oxo, "dry-run", "--json", "w.oxoflow"],
        cwd=work, capture_output=True, text=True, timeout=60,
    )
    assert p.returncode == 0, f"dry-run failed: {p.stderr[-1000:]}"
    plan = {r["name"]: r for r in json.loads(p.stdout)["plan"]}
    assert "gate" in plan, f"gate missing from plan: {plan}"
    return plan["gate"]["status"]

for i, (name, (preconditions, branch_cfg)) in enumerate(expected.items()):
    when = by_name[name]["when"]
    assert when.count(gate_expr) == 1, f"{name}: shared trim gate missing/duplicated: {when}"
    assert "reads_count(" not in when, f"{name}: stale branch reads_count gate remains: {when}"
    assert preconditions in when, f"{name}: branch preconditions lost: {when}"
    work = os.path.join(tmp, f"gate_engine_{i}")
    os.makedirs(os.path.join(work, "logs", "trim_gate"))
    rendered = when.replace("{sample}", "S1")
    marker = os.path.join(work, "logs", "trim_gate", "S1.pass")
    results = {}
    for value in ("0", "1", "missing", "invalid"):
        if value == "missing":
            if os.path.exists(marker):
                os.remove(marker)
        elif value == "invalid":
            open(marker, "w").write("yes\n")
        else:
            open(marker, "w").write(value + "\n")
        results[value] = engine_plan(work, rendered, branch_cfg)
    assert results == {"0": "skip", "1": "run", "missing": "run", "invalid": "skip"}, (name, results)
print("  fastqc_filtered gates: shared trim-gate marker contract + engine marker boundary PASS")
PY

# ---------------------------------------------------------------------------
# 2. Full skip_trimming x filter-source branch matrix (engine dry-run plan)
# ---------------------------------------------------------------------------
check_plan() {
    local json="$1" branch="$2" skip_trim="$3"
    python3 - "$json" "$branch" "$skip_trim" <<'PY'
import json, sys
j = json.load(open(sys.argv[1]))
branch, skip = sys.argv[2], sys.argv[3] == "true"
plan = {p["name"]: p for p in j["plan"]}
fq = f"fastq_qc::fastqc_filtered_{branch}_samples_S1"
assert fq in plan, f"expected {fq} in plan"
assert plan[fq]["status"] == "run", f"{fq} status={plan[fq]['status']} reason={plan[fq]['reason']}"
pt = "fastq_qc::trim_skip_passthrough_samples_S1"
tg = "fastq_qc::trimgalore_samples_S1"
if skip:
    assert pt in plan and plan[pt]["status"] == "run", "trim_skip_passthrough not scheduled"
    assert tg not in plan or plan[tg]["status"] != "run", "trimgalore ran under skip_trimming"
else:
    assert tg in plan and plan[tg]["status"] == "run", "trimgalore not scheduled"
    assert pt not in plan or plan[pt]["status"] != "run", "passthrough ran without skip_trimming"
# Downstream chain remains wired under skip_trimming via the passthrough paths.
if branch == "bbsplit":
    assert plan["alignment::star_align_bbsplit_samples_S1"]["status"] == "run"
elif branch in ("sortmerna", "bowtie2", "ribodetector"):
    assert plan["alignment::star_align_" + branch + "_samples_S1"]["status"] == "run"
# MultiQC must not be pruned and the fq_lint trimmed producer must follow
# its when gate under skip_trimming (raw lint always runs when linting is on).
assert plan["multiqc"]["status"] == "run", f"multiqc not scheduled under skip_trimming={skip}: {plan.get('multiqc')}"
assert plan["fastq_qc::fq_lint_raw_samples_S1"]["status"] == "run", "raw fq_lint not scheduled"
lnt = plan.get("fastq_qc::fq_lint_trimmed_samples_S1")
if skip:
    assert lnt is None or lnt["status"] != "run", "fq_lint_trimmed ran under skip_trimming=true"
else:
    assert lnt is not None and lnt["status"] == "run", "fq_lint_trimmed not scheduled without skip_trimming"
PY
}

run_branch() {
    local branch="$1" skip="$2"; shift 2
    local json="$TMP/plan_${branch}_${skip}.json"
    "$OXO" dry-run --json "$ROOT/main.oxoflow" --samples first:1 skip_trimming="$skip" "$@" > "$json" 2>/dev/null \
        || fail "dry-run failed for branch=$branch skip_trimming=$skip"
    check_plan "$json" "$branch" "$skip"
}

run_branch bbsplit false skip_bbsplit=false bbsplit_fasta_list=test/fixtures/reference/genome.fa
run_branch bbsplit true  skip_bbsplit=false bbsplit_fasta_list=test/fixtures/reference/genome.fa
run_branch sortmerna false remove_ribo_rna=true ribo_removal_tool=sortmerna ribo_database_manifest=assets/rrna-db-defaults.txt
run_branch sortmerna true  remove_ribo_rna=true ribo_removal_tool=sortmerna ribo_database_manifest=assets/rrna-db-defaults.txt
run_branch bowtie2 false remove_ribo_rna=true ribo_removal_tool=bowtie2 ribo_database_manifest=assets/rrna-db-defaults.txt
run_branch bowtie2 true  remove_ribo_rna=true ribo_removal_tool=bowtie2 ribo_database_manifest=assets/rrna-db-defaults.txt
run_branch ribodetector false remove_ribo_rna=true ribo_removal_tool=ribodetector
run_branch ribodetector true  remove_ribo_rna=true ribo_removal_tool=ribodetector
# Combined BBSplit + rRNA-removal branch: the final filtered source is rRNA output.
run_branch sortmerna false skip_bbsplit=false bbsplit_fasta_list=test/fixtures/reference/genome.fa \
    remove_ribo_rna=true ribo_removal_tool=sortmerna ribo_database_manifest=assets/rrna-db-defaults.txt
run_branch sortmerna true skip_bbsplit=false bbsplit_fasta_list=test/fixtures/reference/genome.fa \
    remove_ribo_rna=true ribo_removal_tool=sortmerna ribo_database_manifest=assets/rrna-db-defaults.txt
echo "  skip_trimming x filter-source branch matrix (10 configs incl. BBSplit+rRNA) PASS"

# skip_trimming + with_umi routes the UMI-extracted reads through the passthrough twin.
V="$TMP/umi_variant"
mkdir -p "$V"
cp -R "$ROOT/modules" "$V/modules"; cp -R "$ROOT/scripts" "$V/scripts"
cp -R "$ROOT/envs" "$V/envs"; cp -R "$ROOT/assets" "$V/assets"
mkdir -p "$V/test"; cp -R "$ROOT/test/fixtures" "$V/test/fixtures"
sed -e 's|^skip_trimming = false$|skip_trimming = true|' \
    -e 's|^with_umi = false$|with_umi = true|' \
    "$ROOT/main.oxoflow" > "$V/main.oxoflow"
( cd "$V" && "$OXO" dry-run --json main.oxoflow --samples first:1 > plan.json 2>/dev/null ) \
    || fail "skip_trimming+with_umi dry-run failed"
python3 - "$V/plan.json" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
assert plan["fastq_qc::umitools_extract_umis_samples_S1"]["status"] == "run"
assert plan["fastq_qc::trim_skip_passthrough_umi_samples_S1"]["status"] == "run"
tg = plan.get("fastq_qc::trimgalore_umi_samples_S1")
assert tg is None or tg["status"] != "run"
assert plan["fastq_qc::trim_skip_passthrough_samples_S1"]["status"] != "run"
assert plan["alignment::star_align_samples_S1"]["status"] == "run"
PY
echo "  skip_trimming + with_umi uses trim_skip_passthrough_umi PASS"

# skip_markduplicates rewires the markdup consumers through the sorted BAM.
( cd "$ROOT" && "$OXO" dry-run --json main.oxoflow --samples first:1 skip_markduplicates=true > "$TMP/plan_md.json" 2>/dev/null ) \
    || fail "skip_markduplicates dry-run failed"
python3 - "$TMP/plan_md.json" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
md = plan["alignment::markdup_skip_passthrough_samples_S1"]
assert md["status"] == "run"
assert plan["alignment::picard_markduplicates_samples_S1"]["status"] != "run"
for consumer in ("bam_qc::featurecounts_samples_S1", "quantification::stringtie_samples_S1",
                 "bam_qc::qualimap_rnaseq_samples_S1", "bam_qc::rseqc_bam_stat_samples_S1",
                 "bigwig::genomecov_combined_samples_S1"):
    assert consumer in plan and plan[consumer]["status"] == "run", f"{consumer} not scheduled"
assert plan["multiqc"]["status"] == "run"
PY
echo "  skip_markduplicates passthrough rewires downstream consumers PASS"

# ---------------------------------------------------------------------------
# 3. Executed shell tests: passthrough rules + filtered FastQC symlink refresh
# ---------------------------------------------------------------------------
extract_rule_shell() {
    local wf="$1" rule="$2" out="$3"
    "$OXO" debug "$wf" --rule "$rule" > "$TMP/debug.txt" 2>&1 \
        || { cat "$TMP/debug.txt" >&2; fail "debug failed for $rule"; }
    awk -v rule="$rule" '
        $0 == "── Rule: " rule " ──" { in_rule = 1; next }
        in_rule && /^── Rule: / { exit }
        in_rule && /^  Shell \(expanded\): / {
            in_shell = 1; line = $0
            sub(/^  Shell \(expanded\): /, "", line)
            print line; next
        }
        in_shell && /^  Dependencies:/ { exit }
        in_shell { print }
    ' "$TMP/debug.txt" > "$out"
    test -s "$out" || fail "could not extract shell for $rule"
}

# ---------------------------------------------------------------------------
# 3a. Rendered MultiQC shell under skip_trimming (default skip_linting=false).
# The rendered shell receives fq_lint/trimmed paths via expand_inputs even
# though fq_lint_trimmed is skipped; stage_multiqc.sh must classify them
# optional while keeping fq_lint/raw required.
# ---------------------------------------------------------------------------
mkdir -p "$TMP/bin"
cat > "$TMP/bin/multiqc" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
fn=""; stage=""; prev=""
for a in "$@"; do
    [ "$prev" = "--filename" ] && fn="$a"
    prev="$a"; stage="$a"
done
[ -n "$fn" ] || { echo "multiqc stub: --filename missing" >&2; exit 1; }
d=$(dirname "$fn")
mkdir -p "$d/multiqc_report_data" "$d/multiqc_report_plots"
printf 'html\n' > "$fn"
printf 'data\n' > "$d/multiqc_report_data/data.txt"
printf 'plot\n' > "$d/multiqc_report_plots/plot.txt"
[ -n "${STUB_MULTIQC_LIST:-}" ] && find "$stage" -type f | sort > "$STUB_MULTIQC_LIST"
STUB
chmod +x "$TMP/bin/multiqc"

make_mqc_fixture_from_shell() {
    local shell="$1" work="$2"
    rm -rf "$work"
    mkdir -p "$work"
    cp -R "$ROOT/scripts" "$work/scripts"
    cp -R "$ROOT/assets" "$work/assets"
    python3 - "$shell" "$work" <<'PY'
import os, re, sys
shell, work = sys.argv[1], sys.argv[2]
line = None
for raw in open(shell):
    if raw.startswith("    -- "):
        line = raw.strip()[3:]
        break
assert line is not None, "rendered MultiQC shell has no -- inputs line"
for rel in line.split():
    if rel.startswith("assets/"):
        continue
    path = os.path.join(work, rel)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(f"data {rel}\n")
PY
    # Simulate the skipped fq_lint_trimmed producer (no trimmed lint outputs).
    rm -f "$work"/results/fq_lint/trimmed/*.fq_lint.txt
}

# default skip_trimming=true, skip_linting=false
V="$TMP/mqc_skip_variant"
mkdir -p "$V"
cp -R "$ROOT/modules" "$V/modules"; cp -R "$ROOT/scripts" "$V/scripts"
cp -R "$ROOT/envs" "$V/envs"; cp -R "$ROOT/assets" "$V/assets"
mkdir -p "$V/test"; cp -R "$ROOT/test/fixtures" "$V/test/fixtures"
sed 's|^skip_trimming = false$|skip_trimming = true|' "$ROOT/main.oxoflow" > "$V/main.oxoflow"
extract_rule_shell "$V/main.oxoflow" "multiqc" "$TMP/mqc_skip.shell"
grep -F -q -- '--skip-trimming "true"' "$TMP/mqc_skip.shell" || fail "rendered MultiQC shell missing skip-trimming true"
grep -F -q -- '--skip-linting "false"' "$TMP/mqc_skip.shell" || fail "rendered MultiQC shell missing skip-linting false"
grep -F -q 'results/fq_lint/trimmed/S1.fq_lint.txt' "$TMP/mqc_skip.shell" || fail "rendered MultiQC shell lost trimmed fq_lint gather input"
W="$TMP/mqc_skip_work"
make_mqc_fixture_from_shell "$TMP/mqc_skip.shell" "$W"
export STUB_MULTIQC_LIST="$TMP/mqc_skip_stage_files.txt"; : > "$STUB_MULTIQC_LIST"
( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/mqc_skip.shell" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "rendered MultiQC shell failed under skip_trimming=true, skip_linting=false"; }
grep -F -q 'skip_trimming=true' "$W/run.log" || fail "staging warning lacked skip_trimming=true explanation"
grep -F -q 'results/fq_lint/trimmed/S1.fq_lint.txt' "$W/run.log" || fail "staging did not report skipped trimmed fq_lint contributor"
grep -F -q 'S1.fq_lint.txt' "$STUB_MULTIQC_LIST" || fail "raw fq_lint table was not staged into MultiQC"
test -s "$W/results/multiqc/star_salmon/multiqc_report.html" || fail "rendered MultiQC shell did not publish report"
test -d "$W/results/multiqc/star_salmon/multiqc_report_data" || fail "rendered MultiQC shell did not publish report_data"
test -d "$W/results/multiqc/star_salmon/multiqc_report_plots" || fail "rendered MultiQC shell did not publish report_plots"
# raw lint remains required under skip_trimming=true, skip_linting=false.
rm "$W/results/fq_lint/raw/S1.fq_lint.txt"
set +e
( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/mqc_skip.shell" ) > "$W/missing_raw.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "rendered MultiQC shell succeeded with missing required raw fq_lint"
grep -F -q 'required MultiQC contributor is missing: results/fq_lint/raw/S1.fq_lint.txt' "$W/missing_raw.log" \
    || fail "missing raw fq_lint did not fail closed with expected message"
echo "  rendered MultiQC shell: skip_trimming=true skips trimmed lint, keeps raw lint required PASS"

# combined skip_trimming + with_umi + BBSplit + SortMeRNA + skip_markduplicates
V2="$TMP/mqc_combined_variant"
mkdir -p "$V2"
cp -R "$ROOT/modules" "$V2/modules"; cp -R "$ROOT/scripts" "$V2/scripts"
cp -R "$ROOT/envs" "$V2/envs"; cp -R "$ROOT/assets" "$V2/assets"
mkdir -p "$V2/test"; cp -R "$ROOT/test/fixtures" "$V2/test/fixtures"
sed -e 's|^skip_trimming = false$|skip_trimming = true|' \
    -e 's|^with_umi = false$|with_umi = true|' \
    -e 's|^skip_bbsplit = true$|skip_bbsplit = false|' \
    -e 's|^bbsplit_fasta_list = ""$|bbsplit_fasta_list = "test/fixtures/reference/genome.fa"|' \
    -e 's|^remove_ribo_rna = false$|remove_ribo_rna = true|' \
    -e 's|^skip_markduplicates = false$|skip_markduplicates = true|' \
    "$ROOT/main.oxoflow" > "$V2/main.oxoflow"
( cd "$V2" && "$OXO" dry-run --json --samples first:1 main.oxoflow > plan.json 2>/dev/null ) \
    || fail "combined skip_trimming dry-run failed"
python3 - "$V2/plan.json" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
assert plan["multiqc"]["status"] == "run", "combined: multiqc not scheduled"
assert plan["fastq_qc::fq_lint_raw_samples_S1"]["status"] == "run"
lnt = plan.get("fastq_qc::fq_lint_trimmed_samples_S1")
assert lnt is None or lnt["status"] != "run", "combined: fq_lint_trimmed ran under skip_trimming"
PY
extract_rule_shell "$V2/main.oxoflow" "multiqc" "$TMP/mqc_combined.shell"
for needle in '--skip-trimming "true"' '--skip-linting "false"' '--with-umi "true"' '--skip-markduplicates "true"'; do
    grep -F -q -- "$needle" "$TMP/mqc_combined.shell" || fail "combined rendered MultiQC shell missing $needle"
done
grep -F -q 'results/fq_lint/raw/S1.fq_lint.txt' "$TMP/mqc_combined.shell" || fail "combined shell lost raw fq_lint path"
grep -F -q 'results/fq_lint/trimmed/S1.fq_lint.txt' "$TMP/mqc_combined.shell" || fail "combined shell lost trimmed fq_lint path"
W="$TMP/mqc_combined_work"
make_mqc_fixture_from_shell "$TMP/mqc_combined.shell" "$W"
export STUB_MULTIQC_LIST="$TMP/mqc_combined_stage_files.txt"; : > "$STUB_MULTIQC_LIST"
( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/mqc_combined.shell" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "combined rendered MultiQC shell failed"; }
grep -F -q 'skip_trimming=true' "$W/run.log" || fail "combined staging warning lacked skip_trimming=true"
grep -F -q 'S1.fq_lint.txt' "$STUB_MULTIQC_LIST" || fail "combined raw fq_lint not staged"
test -s "$W/results/multiqc/star_salmon/multiqc_report.html" || fail "combined report not published"
echo "  rendered MultiQC shell: combined skip_trimming+with_umi+BBSplit+SortMeRNA+skip_markduplicates PASS"

# pseudo MultiQC variant under skip_trimming (shared staging, pseudo inputs)
V3="$TMP/mqc_pseudo_skip_variant"
mkdir -p "$V3"
cp -R "$ROOT/modules" "$V3/modules"; cp -R "$ROOT/scripts" "$V3/scripts"
cp -R "$ROOT/envs" "$V3/envs"; cp -R "$ROOT/assets" "$V3/assets"
mkdir -p "$V3/test"; cp -R "$ROOT/test/fixtures" "$V3/test/fixtures"
sed -e 's|^skip_trimming = false$|skip_trimming = true|' \
    -e 's|^pseudo_aligner = ""$|pseudo_aligner = "salmon"|' \
    "$ROOT/main.oxoflow" > "$V3/main.oxoflow"
extract_rule_shell "$V3/main.oxoflow" "multiqc_pseudo" "$TMP/mqc_pseudo_skip.shell"
grep -F -q -- '--skip-trimming "true"' "$TMP/mqc_pseudo_skip.shell" || fail "pseudo rendered shell missing skip-trimming true"
grep -F -q -- '--skip-linting "false"' "$TMP/mqc_pseudo_skip.shell" || fail "pseudo rendered shell missing skip-linting false"
grep -F -q 'results/fq_lint/trimmed/S1.fq_lint.txt' "$TMP/mqc_pseudo_skip.shell" || fail "pseudo shell lost trimmed fq_lint gather input"
W="$TMP/mqc_pseudo_skip_work"
make_mqc_fixture_from_shell "$TMP/mqc_pseudo_skip.shell" "$W"
export STUB_MULTIQC_LIST="$TMP/mqc_pseudo_skip_stage_files.txt"; : > "$STUB_MULTIQC_LIST"
( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/mqc_pseudo_skip.shell" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "pseudo rendered MultiQC shell failed under skip_trimming"; }
grep -F -q 'skip_trimming=true' "$W/run.log" || fail "pseudo staging warning lacked skip_trimming=true"
grep -F -q 'S1.fq_lint.txt' "$STUB_MULTIQC_LIST" || fail "pseudo raw fq_lint not staged"
test -s "$W/results/multiqc/star_salmon/multiqc_report.html" || fail "pseudo report not published"
echo "  rendered multiqc_pseudo shell: skip_trimming=true skips trimmed lint PASS"

# skip_trimming raw passthrough shell: creates links, refreshes stale links.
V="$TMP/skip_trim_variant"
mkdir -p "$V"
cp -R "$ROOT/modules" "$V/modules"; cp -R "$ROOT/scripts" "$V/scripts"
cp -R "$ROOT/envs" "$V/envs"; cp -R "$ROOT/assets" "$V/assets"
mkdir -p "$V/test"; cp -R "$ROOT/test/fixtures" "$V/test/fixtures"
sed 's|^skip_trimming = false$|skip_trimming = true|' "$ROOT/main.oxoflow" > "$V/main.oxoflow"
extract_rule_shell "$V/main.oxoflow" "fastq_qc::trim_skip_passthrough_samples_S1" "$TMP/pt.shell"
W="$TMP/pt_work"
mkdir -p "$W/results/read_merging" "$W/results/trimgalore"
printf 'r1\n' > "$W/results/read_merging/S1_1.merged.fastq.gz"
printf 'r2\n' > "$W/results/read_merging/S1_2.merged.fastq.gz"
ln -s /nonexistent/stale "$W/results/trimgalore/S1_trimmed_1_val_1.fq.gz"
( cd "$W" && bash "$TMP/pt.shell" ) > "$W/run.log" 2>&1 || { cat "$W/run.log" >&2; fail "passthrough shell failed"; }
[ "$(readlink "$W/results/trimgalore/S1_trimmed_1_val_1.fq.gz")" = "$W/results/read_merging/S1_1.merged.fastq.gz" ] \
    || fail "passthrough R1 link not refreshed to absolute raw path"
[ "$(readlink "$W/results/trimgalore/S1_trimmed_2_val_2.fq.gz")" = "$W/results/read_merging/S1_2.merged.fastq.gz" ] \
    || fail "passthrough R2 link not refreshed to absolute raw path"
echo "  trim_skip_passthrough shell links + stale-symlink refresh PASS"

# UMI passthrough shell.
V="$TMP/umi_variant"
extract_rule_shell "$V/main.oxoflow" "fastq_qc::trim_skip_passthrough_umi_samples_S1" "$TMP/pt_umi.shell"
W="$TMP/pt_umi_work"
mkdir -p "$W/results/umitools"
printf 'u1\n' > "$W/results/umitools/S1.umi_extract_1.fastq.gz"
printf 'u2\n' > "$W/results/umitools/S1.umi_extract_2.fastq.gz"
( cd "$W" && bash "$TMP/pt_umi.shell" ) > "$W/run.log" 2>&1 || { cat "$W/run.log" >&2; fail "UMI passthrough shell failed"; }
[ "$(readlink "$W/results/trimgalore/S1_trimmed_1_val_1.fq.gz")" = "$W/results/umitools/S1.umi_extract_1.fastq.gz" ] \
    || fail "UMI passthrough link wrong"
echo "  trim_skip_passthrough_umi shell links UMI-extracted reads PASS"

# skip_markduplicates passthrough shell.
V="$TMP/md_variant"
mkdir -p "$V"
cp -R "$ROOT/modules" "$V/modules"; cp -R "$ROOT/scripts" "$V/scripts"
cp -R "$ROOT/envs" "$V/envs"; cp -R "$ROOT/assets" "$V/assets"
mkdir -p "$V/test"; cp -R "$ROOT/test/fixtures" "$V/test/fixtures"
sed 's|^skip_markduplicates = false$|skip_markduplicates = true|' "$ROOT/main.oxoflow" > "$V/main.oxoflow"
extract_rule_shell "$V/main.oxoflow" "alignment::markdup_skip_passthrough_samples_S1" "$TMP/md.shell"
W="$TMP/md_work"
mkdir -p "$W/results/star_salmon" "$W/logs/trim_gate" "$W/logs/mapped_gate"
printf '1\n' > "$W/logs/trim_gate/S1.pass"
printf '1\n' > "$W/logs/mapped_gate/S1.pass"
printf 'bam\n' > "$W/results/star_salmon/S1.sorted.bam"
printf 'bai\n' > "$W/results/star_salmon/S1.sorted.bam.bai"
( cd "$W" && bash "$TMP/md.shell" ) > "$W/run.log" 2>&1 || { cat "$W/run.log" >&2; fail "markdup passthrough shell failed"; }
[ "$(readlink "$W/results/star_salmon/S1.markdup.sorted.bam")" = "$W/results/star_salmon/S1.sorted.bam" ] \
    || fail "markdup passthrough BAM link wrong"
[ -s "$W/results/star_salmon/S1.markdup.sorted.bam.bai" ] || fail "markdup passthrough BAI missing"
echo "  markdup_skip_passthrough shell links sorted BAM + index PASS"

# fastqc_filtered_bbsplit shell: refreshes stale filtered symlinks and publishes.
V="$TMP/fqc_variant"
mkdir -p "$V"
cp -R "$ROOT/modules" "$V/modules"; cp -R "$ROOT/scripts" "$V/scripts"
cp -R "$ROOT/envs" "$V/envs"; cp -R "$ROOT/assets" "$V/assets"
mkdir -p "$V/test"; cp -R "$ROOT/test/fixtures" "$V/test/fixtures"
sed -e 's|^skip_bbsplit = true$|skip_bbsplit = false|' \
    -e 's|^bbsplit_fasta_list = ""$|bbsplit_fasta_list = "test/fixtures/reference/genome.fa"|' \
    "$ROOT/main.oxoflow" > "$V/main.oxoflow"
extract_rule_shell "$V/main.oxoflow" "fastq_qc::fastqc_filtered_bbsplit_samples_S1" "$TMP/fqc.shell"
mkdir -p "$TMP/bin"
cat > "$TMP/bin/fastqc" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "${STUB_FASTQC_LOG:?}"
for a in "$@"; do
    [ -f "$a" ] || continue
    base=${a%.fastq.gz}
    printf 'html\n' > "${base}_fastqc.html"
    printf 'zip\n' > "${base}_fastqc.zip"
done
STUB
chmod +x "$TMP/bin/fastqc"
W="$TMP/fqc_work"
mkdir -p "$W/results/bbsplit" "$W/results/fastqc/filtered" "$W/logs/trim_gate" "$W/tmp"
printf 'p1\n' > "$W/results/bbsplit/S1_primary_1.fastq.gz"
printf 'p2\n' > "$W/results/bbsplit/S1_primary_2.fastq.gz"
printf '1\n' > "$W/logs/trim_gate/S1.pass"
for f in S1_filtered_1_fastqc.html S1_filtered_1_fastqc.zip S1_filtered_2_fastqc.html S1_filtered_2_fastqc.zip; do
    printf 'STALE\n' > "$W/results/fastqc/filtered/$f"
done
export STUB_FASTQC_LOG="$TMP/fastqc.log"; : > "$STUB_FASTQC_LOG"
( cd "$W" && TMPDIR="$W/tmp" PATH="$TMP/bin:$PATH" bash "$TMP/fqc.shell" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "fastqc_filtered_bbsplit shell failed"; }
for f in S1_filtered_1_fastqc.html S1_filtered_1_fastqc.zip S1_filtered_2_fastqc.html S1_filtered_2_fastqc.zip; do
    [ -s "$W/results/fastqc/filtered/$f" ] || fail "filtered FastQC output missing: $f"
    [ "$(cat "$W/results/fastqc/filtered/$f")" != "STALE" ] || fail "filtered FastQC stale output survived: $f"
done
[ -z "$(ls -A "$W/tmp")" ] || fail "fastqc_filtered_bbsplit scratch directory leaked"
grep -F -q 'S1_filtered_1.fastq.gz S1_filtered_2.fastq.gz' "$STUB_FASTQC_LOG" || fail "fastqc args wrong"
echo "  fastqc_filtered_bbsplit shell scratch links + stale-output publish PASS"

# cat_reads executed multi-pair merge (arrays/quoting + sorted concat).
V="$TMP/cat_variant"
mkdir -p "$V"
cp -R "$ROOT/modules" "$V/modules"; cp -R "$ROOT/scripts" "$V/scripts"
cp -R "$ROOT/envs" "$V/envs"; cp -R "$ROOT/assets" "$V/assets"
mkdir -p "$V/test"; cp -R "$ROOT/test/fixtures" "$V/test/fixtures"
mkdir -p "$V/test/fixtures"
cp -R "$ROOT/test/fixtures/raw" "$V/test/fixtures/raw"
sed 's|^samples = \["S1", "S2"\]$|samples = ["S1", "S7"]|' "$ROOT/main.oxoflow" > "$V/main.oxoflow"
grep -q 'samples = \["S1", "S7"\]' "$V/main.oxoflow" || fail "cat variant sample list override failed"
extract_rule_shell "$V/main.oxoflow" "fastq_qc::cat_reads_S7" "$TMP/cat.shell"
( cd "$V" && bash "$TMP/cat.shell" ) > "$TMP/cat.log" 2>&1 || { cat "$TMP/cat.log" >&2; fail "cat_reads S7 shell failed"; }
cat "$V/test/fixtures/raw/S7_R1_001.fastq.gz" "$V/test/fixtures/raw/S7_R1_002.fastq.gz" > "$TMP/s7_r1_expected.fq.gz"
cat "$V/test/fixtures/raw/S7_R2_001.fastq.gz" "$V/test/fixtures/raw/S7_R2_002.fastq.gz" > "$TMP/s7_r2_expected.fq.gz"
cmp -s "$V/results/read_merging/S7_1.merged.fastq.gz" "$TMP/s7_r1_expected.fq.gz" || fail "cat_reads S7 R1 merge differs from sorted concatenation"
cmp -s "$V/results/read_merging/S7_2.merged.fastq.gz" "$TMP/s7_r2_expected.fq.gz" || fail "cat_reads S7 R2 merge differs from sorted concatenation"
echo "  cat_reads multi-pair S7 merge byte-identical to sorted cat PASS"

echo "  fastq_gate_test PASS"
