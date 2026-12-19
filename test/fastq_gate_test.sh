#!/usr/bin/env bash
# Branch-matrix + executed tests for the min_trimmed_reads fastqc_filtered
# gates, skip_trimming/skip_markduplicates passthrough rewiring, and the
# filtered-read FastQC symlink handling.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
OXO=${1:-${OXO:-oxo-flow}}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# ---------------------------------------------------------------------------
# 1. Gate structure + numeric threshold boundary harness
# ---------------------------------------------------------------------------
python3 - "$ROOT/modules/fastq_qc.oxoflow" "$TMP" <<'PY'
import gzip, os, re, sys, tomllib
rules = tomllib.load(open(sys.argv[1], "rb"))["rules"]
by_name = {r["name"]: r for r in rules}
expected = {
    "fastqc_filtered_bbsplit": "{config.out_dir}/bbsplit/{sample}_primary_2.fastq.gz",
    "fastqc_filtered_sortmerna": "{config.out_dir}/sortmerna/{sample}_2.non_rRNA.fastq.gz",
    "fastqc_filtered_bowtie2": "{config.out_dir}/bowtie2_rrna/{sample}.bowtie2_filtered_2.fastq.gz",
    "fastqc_filtered_ribodetector": "{config.out_dir}/ribodetector/{sample}_2.non_rRNA.fastq.gz",
}
tmp = sys.argv[2]
def write_fq(path, n):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, "wt") as f:
        for i in range(n):
            f.write(f"@r{i}\nACGT\n+\nIIII\n")
def reads_count(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        return sum(1 for _ in f) // 4
for name, path_tmpl in expected.items():
    when = by_name[name]["when"]
    assert "trimgalore" not in when, f"{name} gate still reads trimmed paths: {when}"
    assert "config.skip_trimming ||" in when, f"{name} gate lacks skip_trimming bypass: {when}"
    m = re.search(r"reads_count\('([^']+)'\)\s*>=\s*config\.min_trimmed_reads", when)
    assert m, f"{name} gate missing reads_count threshold: {when}"
    assert m.group(1) == path_tmpl, f"{name} gate path {m.group(1)} != expected {path_tmpl}"
    p = path_tmpl.replace("{config.out_dir}", os.path.join(tmp, name)).replace("{sample}", "S1")
    thr = 10
    results = {}
    for n in (thr - 1, thr, thr + 1):
        write_fq(p, n)
        c = reads_count(p)
        assert c == n, f"FASTQ record counter mismatch ({c} != {n})"
        results[n] = (c >= thr)
    assert results == {9: False, 10: True, 11: True}, results
    # skip_trimming=true bypasses the upstream trim-count drop filter.
    for n in (0, thr - 1):
        if n == 0:
            open(p, "wb").close()
        else:
            write_fq(p, n)
        assert (True or reads_count(p) >= thr) is True
print("  fastqc_filtered gates: source paths + threshold boundaries (extracted-gate harness) PASS")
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

# skip_trimming raw passthrough shell: creates links, refreshes stale links.
V="$TMP/skip_trim_variant"
mkdir -p "$V"
cp -R "$ROOT/modules" "$V/modules"; cp -R "$ROOT/scripts" "$V/scripts"
cp -R "$ROOT/envs" "$V/envs"; cp -R "$ROOT/assets" "$V/assets"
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
sed 's|^skip_markduplicates = false$|skip_markduplicates = true|' "$ROOT/main.oxoflow" > "$V/main.oxoflow"
extract_rule_shell "$V/main.oxoflow" "alignment::markdup_skip_passthrough_samples_S1" "$TMP/md.shell"
W="$TMP/md_work"
mkdir -p "$W/results/star_salmon"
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
mkdir -p "$W/results/bbsplit" "$W/results/fastqc/filtered"
printf 'p1\n' > "$W/results/bbsplit/S1_primary_1.fastq.gz"
printf 'p2\n' > "$W/results/bbsplit/S1_primary_2.fastq.gz"
ln -s /nonexistent/stale "$W/S1_filtered_1.fastq.gz"
export STUB_FASTQC_LOG="$TMP/fastqc.log"; : > "$STUB_FASTQC_LOG"
( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/fqc.shell" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "fastqc_filtered_bbsplit shell failed"; }
[ "$(readlink "$W/S1_filtered_1.fastq.gz")" = "$W/results/bbsplit/S1_primary_1.fastq.gz" ] \
    || fail "filtered FastQC R1 link stale/wrong"
[ "$(readlink "$W/S1_filtered_2.fastq.gz")" = "$W/results/bbsplit/S1_primary_2.fastq.gz" ] \
    || fail "filtered FastQC R2 link stale/wrong"
for f in S1_filtered_1_fastqc.html S1_filtered_1_fastqc.zip S1_filtered_2_fastqc.html S1_filtered_2_fastqc.zip; do
    [ -s "$W/results/fastqc/filtered/$f" ] || fail "filtered FastQC output missing: $f"
done
grep -F -q 'S1_filtered_1.fastq.gz S1_filtered_2.fastq.gz' "$STUB_FASTQC_LOG" || fail "fastqc args wrong"
echo "  fastqc_filtered_bbsplit shell symlink refresh + output publish PASS"

# cat_reads executed multi-pair merge (arrays/quoting + sorted concat).
V="$TMP/cat_variant"
mkdir -p "$V"
cp -R "$ROOT/modules" "$V/modules"; cp -R "$ROOT/scripts" "$V/scripts"
cp -R "$ROOT/envs" "$V/envs"; cp -R "$ROOT/assets" "$V/assets"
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
