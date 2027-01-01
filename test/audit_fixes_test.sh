#!/usr/bin/env bash
# Executed regression tests for the G1 audit findings (fresh-clone checks):
#   - GENCODE featureCounts grouping + numeric stub counts
#   - STAR index source/output collision guard + sentinel preservation
#   - per-sample/auto strandedness producer + MultiQC strand comparison
#   - UMICollapse dynamic jar resolution + algorithm validation
#   - Salmon meta_info / lib_format_counts published outputs
#   - Kallisto synchronous log, private scratch, stale clearing, rerun/failure
#   - StringTie private scratch, stale clearing, skip_alignment gate
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
OXO=${1:-${OXO:-oxo-flow}}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
fail() { echo "FAIL [audit_fixes]: $*" >&2; exit 1; }

# Full suite runs every section by default. Mutation self-tests set
# AUDIT_FIXES_ONLY=<n> to execute just the section that owns the mutated
# assertion (same checks, avoiding unrelated engine dry-runs).
ONLY_SECTION=${AUDIT_FIXES_ONLY:-all}
want_section() { [ "$ONLY_SECTION" = all ] || [ "$ONLY_SECTION" = "$1" ]; }
mkdir -p "$TMP/bin"

# Shared samtools stub for shells that index/validate BAMs inside scratch.
cat > "$TMP/bin/samtools" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
if [ "${1:-}" = "index" ]; then
    out=""; prev=""
    for a in "$@"; do
        [ "$prev" = "-o" ] && out="$a"
        prev="$a"
    done
    [ -n "$out" ] && printf 'BAI\n' > "$out"
    exit 0
fi
cat > /dev/null
printf 'BAM\n'
STUB
chmod +x "$TMP/bin/samtools"

dry_json() {
    local out="$1"; shift
    "$OXO" dry-run --json "$ROOT/main.oxoflow" --samples first:1 "$@" > "$out" 2>/dev/null \
        || fail "dry-run failed: $*"
}

cmd_for() {
    python3 - "$1" "$2" "$3" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
if sys.argv[2] not in plan:
    raise SystemExit("rule missing from plan: %s" % sys.argv[2])
open(sys.argv[3], "w").write(plan[sys.argv[2]]["command"])
PY
}

make_variant() {
    local v="$1"
    mkdir -p "$v"
    cp -R "$ROOT/modules" "$v/modules"
    cp -R "$ROOT/scripts" "$v/scripts"
    cp -R "$ROOT/envs" "$v/envs"
    cp -R "$ROOT/assets" "$v/assets"
    mkdir -p "$v/test"; cp -R "$ROOT/test/fixtures" "$v/test/fixtures"
    cp "$ROOT/main.oxoflow" "$v/main.oxoflow"
}

# ---------------------------------------------------------------------------
if want_section 1; then
# 1. GENCODE featureCounts grouping (-g gene_type) + numeric count assertion
# ---------------------------------------------------------------------------
dry_json "$TMP/gencode.json" gencode=true
dry_json "$TMP/default.json"
cmd_for "$TMP/gencode.json" "bam_qc::featurecounts_samples_S1" "$TMP/fc_gencode.sh"
cmd_for "$TMP/default.json" "bam_qc::featurecounts_samples_S1" "$TMP/fc_default.sh"
grep -F -q 'if [ "true" = "true" ]' "$TMP/fc_gencode.sh" || fail "gencode featureCounts switch missing"
grep -F -q 'GROUP_TYPE="gene_type"' "$TMP/fc_gencode.sh" || fail "gencode featureCounts group_type not gene_type"
grep -F -q 'if [ "false" = "true" ]' "$TMP/fc_default.sh" || fail "default featureCounts gencode gate wrong"

mkdir -p "$TMP/bin"
cat > "$TMP/bin/featureCounts" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "${STUB_FC_LOG:?}"
out=""; group=""; gtf=""; prev=""
for a in "$@"; do
    [ "$prev" = "-o" ] && out="$a"
    [ "$prev" = "-g" ] && group="$a"
    [ "$prev" = "-a" ] && gtf="$a"
    prev="$a"
done
[ -n "$out" ] && [ -n "$group" ] && [ -s "$gtf" ] || { echo "stub featureCounts: bad args $*" >&2; exit 1; }
mkdir -p "$(dirname "$out")"
case "$group" in
    gene_type)
        printf 'Geneid\tChr\tStart\tEnd\tStrand\tLength\tS1.bam\nprotein_coding\tchr1\t1\t100\t+\t100\t42\nlncRNA\tchr1\t101\t200\t+\t100\t8\n' > "$out"
        ;;
    gene_biotype)
        printf 'Geneid\tChr\tStart\tEnd\tStrand\tLength\tS1.bam\nprotein_coding\tchr1\t1\t100\t+\t100\t13\n' > "$out"
        ;;
    *)
        printf 'Geneid\tChr\tStart\tEnd\tStrand\tLength\tS1.bam\n%s\tchr1\t1\t100\t+\t100\t7\n' "$group" > "$out"
        ;;
esac
printf 'Status\tS1.bam\nAssigned\t50\n' > "$out.summary"
STUB
chmod +x "$TMP/bin/featureCounts"

run_fc() {
    local script="$1" work="$2" log="$3"
    mkdir -p "$work/results/reference" "$work/results/star_salmon" "$work/logs/trim_gate" "$work/logs/mapped_gate"
    printf '1\n' > "$work/logs/trim_gate/S1.pass"
    printf '1\n' > "$work/logs/mapped_gate/S1.pass"
    printf 'chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n' > "$work/results/reference/gtf.processed.gtf"
    printf 'bam\n' > "$work/results/star_salmon/S1.markdup.sorted.bam"
    ( cd "$work" && PATH="$TMP/bin:$PATH" STUB_FC_LOG="$log" bash "$script" ) > "$work/run.log" 2>&1 \
        || { cat "$work/run.log" >&2; fail "featureCounts rendered shell failed"; }
}

WT="$TMP/fc_work_default"; : > "$TMP/fc_default.log"
run_fc "$TMP/fc_default.sh" "$WT" "$TMP/fc_default.log"
grep -F -q -- '-g gene_biotype' "$TMP/fc_default.log" || fail "default featureCounts did not use gene_biotype"
grep -F -q $'protein_coding\tchr1\t1\t100\t+\t100\t13' "$WT/results/star_salmon/featurecounts/S1.featureCounts.tsv" \
    || fail "default featureCounts numeric count output wrong"

WG="$TMP/fc_work_gencode"; : > "$TMP/fc_gencode.log"
run_fc "$TMP/fc_gencode.sh" "$WG" "$TMP/fc_gencode.log"
grep -F -q -- '-g gene_type' "$TMP/fc_gencode.log" || fail "gencode featureCounts did not use -g gene_type"
grep -F -q $'protein_coding\tchr1\t1\t100\t+\t100\t42' "$WG/results/star_salmon/featurecounts/S1.featureCounts.tsv" \
    || fail "gencode featureCounts protein_coding numeric count wrong"
grep -F -q $'lncRNA\tchr1\t101\t200\t+\t100\t8' "$WG/results/star_salmon/featurecounts/S1.featureCounts.tsv" \
    || fail "gencode featureCounts lncRNA numeric count wrong"

# gencode=true must NOT rewrite tx2gene's gene-id mapping (upstream keeps
# gtf_group_features=gene_id for tx2gene/tximport; -g gene_type applies to
# featureCounts/biotype grouping only). Verify the rendered tx2gene command.
cmd_for "$TMP/gencode.json" "quantification::tx2gene" "$TMP/tx2gene_gencode.sh"
grep -F -q -- '--gene-id "gene_id"' "$TMP/tx2gene_gencode.sh" || fail "gencode changed tx2gene --gene-id (must stay gene_id)"
grep -F -q -- '--gene-name "gene_name"' "$TMP/tx2gene_gencode.sh" || fail "gencode changed tx2gene --gene-name"

# Salmon pseudo index carries upstream --gencode when gencode=true.
dry_json "$TMP/sidx_gencode.json" pseudo_aligner=salmon gencode=true
cmd_for "$TMP/sidx_gencode.json" "quantification::salmon_index" "$TMP/sidx_gencode.sh"
grep -F -q -- '--gencode' "$TMP/sidx_gencode.sh" || fail "gencode salmon_index missing --gencode"
echo "  GENCODE featureCounts grouping + numeric counts + tx2gene preservation PASS"
fi

# ---------------------------------------------------------------------------
if want_section 2; then
# 2. STAR index source/output ownership guard + sentinel preservation
# ---------------------------------------------------------------------------
variant_star() {
    local v="$1" src="$2"
    make_variant "$v"
    python3 - "$v/main.oxoflow" "$src" <<'PY'
import pathlib, sys
p = pathlib.Path(sys.argv[1])
t = p.read_text()
old = 'star_index = ""'
assert old in t
p.write_text(t.replace(old, 'star_index = "%s"' % sys.argv[2], 1))
PY
}

star_setup() {
    local w="$1"
    rm -rf "$w"
    mkdir -p "$w/results/reference" "$w/results/reference/star_index"
    printf '>chr1\nACGT\n' > "$w/results/reference/genome.fa"
    printf 'chr1\tsrc\texon\t1\t4\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n' > "$w/results/reference/gtf.processed.gtf"
    ln -sfn "$ROOT/scripts" "$w/scripts"
}

# Static contract: guard is output-less and precedes star_index.
python3 - "$ROOT/modules/prepare_genome.oxoflow" <<'PY'
import sys, tomllib
data = tomllib.load(open(sys.argv[1], "rb"))
rules = {r["name"]: r for r in data["rules"]}
guard = rules["star_index_path_guard"]
assert "output" not in guard, "star_index_path_guard must have no output"
assert "star_index_path_guard" in rules["star_index"].get("depends_on", []), "star_index missing guard dependency"
assert "scripts/check_star_index_paths.py" in guard["shell"]
PY

VS="$TMP/star_variant_same"
variant_star "$VS" "results/reference/star_index"
( cd "$VS" && "$OXO" dry-run --json main.oxoflow --samples first:1 > plan.json 2>/dev/null ) \
    || fail "star same-path variant dry-run failed"
cmd_for "$VS/plan.json" "prepare_genome::star_index_path_guard" "$TMP/star_guard_same.sh"
cmd_for "$VS/plan.json" "prepare_genome::star_index" "$TMP/star_same.sh"

W="$TMP/star_same_work"
star_setup "$W"
printf 'SENTINEL\n' > "$W/results/reference/star_index/SENTINEL.txt"
printf 'user-saindex\n' > "$W/results/reference/star_index/SAindex"
( cd "$W" && bash "$TMP/star_guard_same.sh" ) > "$W/guard.log" 2>&1 \
    || { cat "$W/guard.log" >&2; fail "valid same-path STAR source guard failed"; }
( cd "$W" && bash "$TMP/star_same.sh" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "valid same-path STAR staging failed"; }
grep -F -x -q 'SENTINEL' "$W/results/reference/star_index/SENTINEL.txt" \
    || fail "same-path STAR staging destroyed/erased sentinel"
[ -d "$W/results/reference/star_index" ] && [ ! -L "$W/results/reference/star_index" ] \
    || fail "same-path STAR staging replaced source directory"
grep -F -x -q 'user-saindex' "$W/results/reference/star_index/SAindex" \
    || fail "same-path STAR staging modified source SAindex"

# Symlink alias resolving to the declared output path must be treated the same.
VS2="$TMP/star_variant_alias"
variant_star "$VS2" "index_alias"
( cd "$VS2" && "$OXO" dry-run --json main.oxoflow --samples first:1 > plan.json 2>/dev/null ) \
    || fail "star alias variant dry-run failed"
cmd_for "$VS2/plan.json" "prepare_genome::star_index_path_guard" "$TMP/star_guard_alias.sh"
cmd_for "$VS2/plan.json" "prepare_genome::star_index" "$TMP/star_alias.sh"
W="$TMP/star_alias_work"
star_setup "$W"
ln -s results/reference/star_index "$W/index_alias"
printf 'SENTINEL-ALIAS\n' > "$W/results/reference/star_index/SENTINEL.txt"
printf 'user-saindex\n' > "$W/results/reference/star_index/SAindex"
( cd "$W" && bash "$TMP/star_guard_alias.sh" ) > "$W/guard.log" 2>&1 \
    || { cat "$W/guard.log" >&2; fail "symlink-alias STAR source guard failed"; }
( cd "$W" && bash "$TMP/star_alias.sh" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "symlink-alias STAR staging failed"; }
grep -F -x -q 'SENTINEL-ALIAS' "$W/results/reference/star_index/SENTINEL.txt" \
    || fail "symlink-alias STAR staging destroyed sentinel"

# Same path without SAindex: guard fails closed and sentinel survives; direct
# rule shell also validates before cleaning.
W="$TMP/star_invalid_same_work"
star_setup "$W"
printf 'SENTINEL-INVALID\n' > "$W/results/reference/star_index/SENTINEL.txt"
set +e
( cd "$W" && bash "$TMP/star_guard_same.sh" ) > "$W/guard.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "same-path STAR guard accepted missing SAindex"
grep -F -q 'SAindex' "$W/guard.log" || fail "same-path STAR guard error lacks SAindex message"
grep -F -x -q 'SENTINEL-INVALID' "$W/results/reference/star_index/SENTINEL.txt" \
    || fail "same-path STAR guard destroyed sentinel"
set +e
( cd "$W" && bash "$TMP/star_same.sh" ) > "$W/run.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "star_index accepted same-path source without SAindex"
grep -F -x -q 'SENTINEL-INVALID' "$W/results/reference/star_index/SENTINEL.txt" \
    || fail "star_index direct shell destroyed same-path sentinel on failure"

# Overlap (source contains target): guard refuses before cleanup and sentinel
# survives both guard and direct rule shell.
VS3="$TMP/star_variant_parent"
variant_star "$VS3" "results/reference"
( cd "$VS3" && "$OXO" dry-run --json main.oxoflow --samples first:1 > plan.json 2>/dev/null ) \
    || fail "star parent-overlap variant dry-run failed"
cmd_for "$VS3/plan.json" "prepare_genome::star_index_path_guard" "$TMP/star_guard_parent.sh"
cmd_for "$VS3/plan.json" "prepare_genome::star_index" "$TMP/star_parent.sh"
W="$TMP/star_parent_work"
star_setup "$W"
printf 'SENTINEL-PARENT\n' > "$W/results/reference/star_index/SENTINEL.txt"
printf 'user-saindex\n' > "$W/results/reference/star_index/SAindex"
set +e
( cd "$W" && bash "$TMP/star_guard_parent.sh" ) > "$W/guard.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "overlapping STAR source guard unexpectedly succeeded"
grep -F -q 'overlap' "$W/guard.log" || fail "overlap STAR guard error message missing"
grep -F -x -q 'SENTINEL-PARENT' "$W/results/reference/star_index/SENTINEL.txt" \
    || fail "overlap STAR guard destroyed sentinel"
set +e
( cd "$W" && bash "$TMP/star_parent.sh" ) > "$W/run.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "star_index accepted overlapping source"
grep -F -x -q 'SENTINEL-PARENT' "$W/results/reference/star_index/SENTINEL.txt" \
    || fail "star_index direct shell destroyed sentinel on overlap"
echo "  STAR index source/output guard + sentinel preservation PASS"
fi

# ---------------------------------------------------------------------------
if want_section 3; then
# 3. Per-sample / auto strandedness: producer + MultiQC wrapper comparison
# ---------------------------------------------------------------------------
make_infer() {
    local path="$1" kind="$2"
    mkdir -p "$(dirname "$path")"
    case "$kind" in
        forward)
            printf 'Fraction of reads failed to determine: 0.0100\nFraction of reads explained by "++,--": 0.9000\nFraction of reads explained by "+-,-+": 0.0900\n' > "$path" ;;
        reverse)
            printf 'Fraction of reads failed to determine: 0.0100\nFraction of reads explained by "++,--": 0.0900\nFraction of reads explained by "+-,-+": 0.9000\n' > "$path" ;;
        unstranded)
            printf 'Fraction of reads failed to determine: 0.1000\nFraction of reads explained by "++,--": 0.4500\nFraction of reads explained by "+-,-+": 0.4500\n' > "$path" ;;
        *) fail "unknown infer kind $kind" ;;
    esac
}

# Fast targeted path for the mutation self-test that reverts the wrapper's
# per-sample strandedness lookup (AUDIT_FIXES_ONLY=3 normally exercises the
# full producer + wrapper matrix; this path runs the same wrapper assertion
# without the two-sample engine dry-runs).
if [ "${AUDIT_FIXES_WRAPPER_ONLY:-}" = "strandedness" ]; then
    W="$TMP/wrapper_strandedness_only"
    mkdir -p "$W/results/star_salmon/rseqc/infer_experiment" \
        "$W/results/multiqc/strandedness" "$W/reads"
    make_infer "$W/results/star_salmon/rseqc/infer_experiment/S1.infer_experiment.txt" forward
    make_infer "$W/results/star_salmon/rseqc/infer_experiment/S2.infer_experiment.txt" reverse
    printf 'forward\n' > "$W/results/multiqc/strandedness/S1.strandedness.txt"
    printf 'reverse\n' > "$W/results/multiqc/strandedness/S2.strandedness.txt"
    python3 "$ROOT/scripts/multiqc_custom_content.py" \
        --out-dir "$W/results/multiqc" --aligner star_salmon --samples S1,S2 \
        --reads-dir "$W/reads" --strandedness unstranded \
        --strandedness-dir "$W/results/multiqc/strandedness" \
        --min-trimmed-reads 0 --min-mapped-reads 0 \
        --stranded-threshold 0.8 --unstranded-threshold 0.1 \
        --status-header "$ROOT/assets/multiqc/sample_status_header.txt" \
        --summary-asset "$ROOT/assets/multiqc/strand_check_summary.yaml" \
        --composition-asset "$ROOT/assets/multiqc/strand_check_composition.yaml" \
        --engine-version 0.38.0 > "$W/wrapper.log" 2>&1 \
        || { cat "$W/wrapper.log" >&2; fail "MultiQC wrapper failed on wrapper-only per-sample strandedness"; }
    python3 - "$W/results/multiqc/strand_check_summary_mqc.json" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))["data"]
assert d["S1"]["provided"] == "forward", d["S1"]
assert d["S1"]["status"] == "pass", d["S1"]
assert d["S2"]["provided"] == "reverse", d["S2"]
assert d["S2"]["status"] == "pass", d["S2"]
PY
    echo "  wrapper per-sample strandedness assertion PASS"
    exit 0
fi

variant_meta() {
    local v="$1" meta="$2" global="$3"
    make_variant "$v"
    python3 - "$v/main.oxoflow" "$meta" "$global" <<'PY'
import pathlib, sys
p = pathlib.Path(sys.argv[1])
t = p.read_text()
assert 'version = "1.0.0"' in t
t = t.replace('version = "1.0.0"', 'version = "1.0.0"\nmetadata_file = "%s"' % sys.argv[2], 1)
old = 'strandedness = "unstranded"'
assert old in t
t = t.replace(old, 'strandedness = "%s"' % sys.argv[3], 1)
p.write_text(t)
PY
}

run_meta_producer() {
    local v="$1" w="$2" sample="$3"
    rm -rf "$w"
    mkdir -p "$w"
    python3 - "$v/plan.json" "strandedness_meta_samples_$sample" "$w/cmd.sh" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
assert sys.argv[2] in plan, "missing producer %s" % sys.argv[2]
open(sys.argv[3], "w").write(plan[sys.argv[2]]["command"])
PY
    ( cd "$w" && bash cmd.sh ) > "$w/run.log" 2>&1 \
        || { cat "$w/run.log" >&2; fail "strandedness_meta shell failed for $sample"; }
}

# Mixed metadata: S1 forward, S2 reverse, global unstranded.
VM="$TMP/meta_mixed"
variant_meta "$VM" "meta.tsv" "unstranded"
printf 'sample\tstrandedness\nS1\tforward\nS2\treverse\n' > "$VM/meta.tsv"
( cd "$VM" && "$OXO" dry-run --json main.oxoflow --samples S1,S2 > plan.json 2>dry.err ) \
    || { cat "$VM/dry.err" >&2; fail "mixed strandedness metadata dry-run failed"; }
python3 - "$VM/plan.json" <<'PY'
import json, sys
plan = json.load(open(sys.argv[1]))["plan"]
names = [p["name"] for p in plan]
by = {p["name"]: p for p in plan}
for s in ("S1", "S2"):
    assert "strandedness_meta_samples_%s" % s in by, "missing strandedness_meta for %s" % s
assert names.index("strandedness_meta_samples_S1") < names.index("multiqc_custom_content")
assert names.index("strandedness_meta_samples_S2") < names.index("multiqc_custom_content")
assert "--strandedness-dir results/multiqc/strandedness" in by["multiqc_custom_content"]["command"]
PY
WM="$TMP/meta_mixed_work"
mkdir -p "$WM"
# Put both producer outputs into one shared workdir (instances write distinct files).
for s in S1 S2; do
    python3 - "$VM/plan.json" "strandedness_meta_samples_$s" "$WM/${s}.sh" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
open(sys.argv[3], "w").write(plan[sys.argv[2]]["command"])
PY
    ( cd "$WM" && bash "${s}.sh" ) > "$WM/${s}.log" 2>&1 \
        || { cat "$WM/${s}.log" >&2; fail "strandedness_meta shell failed for $s"; }
done
[ "$(cat "$WM/results/multiqc/strandedness/S1.strandedness.txt")" = "forward" ] || fail "S1 producer did not emit forward"
[ "$(cat "$WM/results/multiqc/strandedness/S2.strandedness.txt")" = "reverse" ] || fail "S2 producer did not emit reverse"
make_infer "$WM/results/star_salmon/rseqc/infer_experiment/S1.infer_experiment.txt" forward
make_infer "$WM/results/star_salmon/rseqc/infer_experiment/S2.infer_experiment.txt" reverse
python3 "$ROOT/scripts/multiqc_custom_content.py" \
    --out-dir "$WM/results/multiqc" --aligner star_salmon --samples S1,S2 \
    --reads-dir "$WM/reads" --strandedness unstranded \
    --strandedness-dir "$WM/results/multiqc/strandedness" \
    --min-trimmed-reads 0 --min-mapped-reads 0 \
    --stranded-threshold 0.8 --unstranded-threshold 0.1 \
    --status-header "$ROOT/assets/multiqc/sample_status_header.txt" \
    --summary-asset "$ROOT/assets/multiqc/strand_check_summary.yaml" \
    --composition-asset "$ROOT/assets/multiqc/strand_check_composition.yaml" \
    --engine-version 0.38.0 > "$WM/wrapper.log" 2>&1 \
    || { cat "$WM/wrapper.log" >&2; fail "MultiQC wrapper failed on mixed metadata"; }
python3 - "$WM/results/multiqc/strand_check_summary_mqc.json" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))["data"]
assert d["S1"]["provided"] == "forward", d["S1"]
assert d["S1"]["status"] == "pass", d["S1"]
assert d["S2"]["provided"] == "reverse", d["S2"]
assert d["S2"]["status"] == "pass", d["S2"]
PY

# Per-sample auto/empty cells fall back to config.strandedness (reverse).
VA="$TMP/meta_auto_fallback"
variant_meta "$VA" "meta_auto.tsv" "reverse"
printf 'sample\tstrandedness\nS1\tauto\nS2\t\n' > "$VA/meta_auto.tsv"
( cd "$VA" && "$OXO" dry-run --json main.oxoflow --samples S1,S2 > plan.json 2>dry.err ) \
    || { cat "$VA/dry.err" >&2; fail "auto-fallback metadata dry-run failed"; }
WA="$TMP/meta_auto_work"
mkdir -p "$WA"
python3 - "$VA/plan.json" "$WA" <<'PY'
import json, sys, pathlib
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
for s in ("S1", "S2"):
    pathlib.Path(sys.argv[2], "%s.sh" % s).write_text(plan["strandedness_meta_samples_%s" % s]["command"])
PY
for s in S1 S2; do
    ( cd "$WA" && bash "${s}.sh" ) > "$WA/${s}.log" 2>&1 \
        || { cat "$WA/${s}.log" >&2; fail "auto-fallback producer shell failed for $s"; }
    [ "$(cat "$WA/results/multiqc/strandedness/${s}.strandedness.txt")" = "reverse" ] \
        || fail "auto/empty metadata did not fall back to config reverse for $s"
done
make_infer "$WA/results/star_salmon/rseqc/infer_experiment/S1.infer_experiment.txt" reverse
make_infer "$WA/results/star_salmon/rseqc/infer_experiment/S2.infer_experiment.txt" reverse
python3 "$ROOT/scripts/multiqc_custom_content.py" \
    --out-dir "$WA/results/multiqc" --aligner star_salmon --samples S1,S2 \
    --reads-dir "$WA/reads" --strandedness reverse \
    --strandedness-dir "$WA/results/multiqc/strandedness" \
    --min-trimmed-reads 0 --min-mapped-reads 0 \
    --stranded-threshold 0.8 --unstranded-threshold 0.1 \
    --status-header "$ROOT/assets/multiqc/sample_status_header.txt" \
    --summary-asset "$ROOT/assets/multiqc/strand_check_summary.yaml" \
    --composition-asset "$ROOT/assets/multiqc/strand_check_composition.yaml" \
    --engine-version 0.38.0 > "$WA/wrapper.log" 2>&1 \
    || { cat "$WA/wrapper.log" >&2; fail "MultiQC wrapper failed on auto-fallback metadata"; }
python3 - "$WA/results/multiqc/strand_check_summary_mqc.json" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))["data"]
for s in ("S1", "S2"):
    assert d[s]["provided"] == "reverse", d[s]
    assert d[s]["status"] == "pass", d[s]
PY

# Global auto accepted by wrapper and treated as the rule else-branch unstranded.
VG="$TMP/meta_global_auto"
sed 's|^strandedness = "unstranded"$|strandedness = "auto"|' "$ROOT/main.oxoflow" > "$VG.oxoflow.tmp"
mkdir -p "$VG"
mv "$VG.oxoflow.tmp" "$VG/main.oxoflow"
cp -R "$ROOT/modules" "$ROOT/scripts" "$ROOT/envs" "$ROOT/assets" "$VG/"
mkdir -p "$VG/test"; cp -R "$ROOT/test/fixtures" "$VG/test/fixtures"
( cd "$VG" && "$OXO" dry-run --json main.oxoflow --samples first:1 > plan.json 2>dry.err ) \
    || { cat "$VG/dry.err" >&2; fail "global auto strandedness dry-run failed"; }
WG="$TMP/meta_global_auto_work"
mkdir -p "$WG"
python3 - "$VG/plan.json" "$WG/gen.sh" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
open(sys.argv[2], "w").write(plan["strandedness_meta_samples_S1"]["command"])
PY
( cd "$WG" && bash gen.sh ) > "$WG/gen.log" 2>&1 || { cat "$WG/gen.log" >&2; fail "global auto producer shell failed"; }
[ "$(cat "$WG/results/multiqc/strandedness/S1.strandedness.txt")" = "unstranded" ] \
    || fail "global auto did not resolve to effective unstranded"
make_infer "$WG/results/star_salmon/rseqc/infer_experiment/S1.infer_experiment.txt" unstranded
python3 "$ROOT/scripts/multiqc_custom_content.py" \
    --out-dir "$WG/results/multiqc" --aligner star_salmon --samples S1 \
    --reads-dir "$WG/reads" --strandedness auto \
    --min-trimmed-reads 0 --min-mapped-reads 0 \
    --stranded-threshold 0.8 --unstranded-threshold 0.1 \
    --status-header "$ROOT/assets/multiqc/sample_status_header.txt" \
    --summary-asset "$ROOT/assets/multiqc/strand_check_summary.yaml" \
    --composition-asset "$ROOT/assets/multiqc/strand_check_composition.yaml" \
    --engine-version 0.38.0 > "$WG/wrapper.log" 2>&1 \
    || { cat "$WG/wrapper.log" >&2; fail "MultiQC wrapper rejected global auto"; }
python3 - "$WG/results/multiqc/strand_check_summary_mqc.json" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))["data"]
assert d["S1"]["provided"] == "unstranded", d["S1"]
assert d["S1"]["status"] == "pass", d["S1"]
PY
echo "  per-sample/auto strandedness producer + MultiQC comparison PASS"
fi

# ---------------------------------------------------------------------------
if want_section 4; then
# 4. UMICollapse: dynamic jar resolution + algorithm validation
# ---------------------------------------------------------------------------
cat > "$TMP/bin/java" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "${STUB_JAVA_LOG:?}"
jar=""; out=""; prev=""
for a in "$@"; do
    [ "$prev" = "-jar" ] && jar="$a"
    [ "$prev" = "-o" ] && out="$a"
    prev="$a"
done
[ -n "$jar" ] && [ -s "$jar" ] || { echo "stub java: missing jar '$jar'" >&2; exit 1; }
[ -n "$out" ] || { echo "stub java: missing -o" >&2; exit 1; }
printf 'STUB_BAM\n' > "$out"
printf 'stub umicollapse log\n'
STUB
chmod +x "$TMP/bin/java"
UP="$TMP/umi_prefix"
mkdir -p "$UP/bin" "$UP/share/umicollapse-1.1.0-2"
cat > "$UP/bin/umicollapse" <<'STUB'
#!/usr/bin/env bash
exit 0
STUB
chmod +x "$UP/bin/umicollapse"
printf 'jar\n' > "$UP/share/umicollapse-1.1.0-2/umicollapse.jar"

dry_json "$TMP/umi_cluster.json" with_umi=true umi_dedup_tool=umicollapse \
    umitools_grouping_method=cluster umitools_umi_separator=:
cmd_for "$TMP/umi_cluster.json" "alignment::bam_dedup_genome_umicollapse_samples_S1" "$TMP/umi_genome.sh"
cmd_for "$TMP/umi_cluster.json" "quantification::bam_dedup_transcriptome_umicollapse_samples_S1" "$TMP/umi_transcriptome.sh"
grep -F -q 'find "$UMICOLLAPSE_SHARE" -maxdepth 2 -name umicollapse.jar' "$TMP/umi_genome.sh" \
    || fail "genome umicollapse does not resolve jar dynamically"
grep -F -q 'find "$UMICOLLAPSE_SHARE" -maxdepth 2 -name umicollapse.jar' "$TMP/umi_transcriptome.sh" \
    || fail "transcriptome umicollapse does not resolve jar dynamically"
if grep -F -q 'umicollapse-1.1.0-0' "$TMP/umi_genome.sh" "$TMP/umi_transcriptome.sh"; then
    fail "umicollapse shell still hardcodes build _0"
fi

run_umi() {
    local script="$1" work="$2" log="$3" prefix="${4:-$UP}"
    mkdir -p "$work/results/star_salmon" "$work/logs/trim_gate" "$work/logs/mapped_gate"
    printf '1\n' > "$work/logs/trim_gate/S1.pass"
    printf '1\n' > "$work/logs/mapped_gate/S1.pass"
    printf 'bam\n' > "$work/results/star_salmon/S1.sorted.bam"
    printf 'bai\n' > "$work/results/star_salmon/S1.sorted.bam.bai"
    printf 'bam\n' > "$work/results/star_salmon/S1.transcriptome.sorted.bam"
    ( cd "$work" && PATH="$prefix/bin:$TMP/bin:$PATH" STUB_JAVA_LOG="$log" bash "$script" ) \
        > "$work/run.log" 2>&1
}

WU="$TMP/umi_genome_work"; : > "$TMP/umi_genome.java.log"
run_umi "$TMP/umi_genome.sh" "$WU" "$TMP/umi_genome.java.log" \
    || { cat "$WU/run.log" >&2; fail "genome umicollapse shell failed"; }
grep -F -q "$UP/share/umicollapse-1.1.0-2/umicollapse.jar" "$TMP/umi_genome.java.log" \
    || fail "genome umicollapse did not pass dynamically located jar"
grep -F -q -- '--algo cc' "$TMP/umi_genome.java.log" || fail "genome umicollapse algo mapping wrong"
grep -F -q -- '--umi-sep=:' "$TMP/umi_genome.java.log" || fail "genome umicollapse separator missing"
[ -s "$WU/results/star_salmon/S1.markdup.sorted.bam" ] || fail "genome umicollapse BAM missing"

WUT="$TMP/umi_transcriptome_work"; : > "$TMP/umi_transcriptome.java.log"
run_umi "$TMP/umi_transcriptome.sh" "$WUT" "$TMP/umi_transcriptome.java.log" \
    || { cat "$WUT/run.log" >&2; fail "transcriptome umicollapse shell failed"; }
grep -F -q "$UP/share/umicollapse-1.1.0-2/umicollapse.jar" "$TMP/umi_transcriptome.java.log" \
    || fail "transcriptome umicollapse did not pass dynamically located jar"
[ -s "$WUT/results/star_salmon/S1.umi_dedup.transcriptome.sorted.bam" ] \
    || fail "transcriptome umicollapse BAM missing"
[ ! -e "$WUT/results/star_salmon/S1.transcriptome.sorted.bam.bai" ] \
    || fail "transcriptome umicollapse wrote undeclared BAI beside the shared input"

# Missing jar fails closed rather than invoking java with a bogus path.
UP_BAD="$TMP/umi_prefix_bad"
mkdir -p "$UP_BAD/bin" "$UP_BAD/share"
cp "$UP/bin/umicollapse" "$UP_BAD/bin/umicollapse"
WUB="$TMP/umi_badjar_work"; : > "$TMP/umi_badjar.java.log"
set +e
run_umi "$TMP/umi_genome.sh" "$WUB" "$TMP/umi_badjar.java.log" "$UP_BAD" > "$WUB.outer.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "umicollapse missing jar unexpectedly succeeded"
grep -F -q 'umicollapse.jar not found' "$WUB/run.log" || fail "missing-jar error message absent"
[ ! -s "$TMP/umi_badjar.java.log" ] || fail "java was invoked despite missing umicollapse.jar"

# Unsupported grouping methods (umitools-only unique/percentile) fail closed.
for method in unique percentile; do
    dry_json "$TMP/umi_${method}.json" with_umi=true umi_dedup_tool=umicollapse \
        umitools_grouping_method="$method"
    cmd_for "$TMP/umi_${method}.json" "alignment::bam_dedup_genome_umicollapse_samples_S1" "$TMP/umi_${method}.sh"
    W="$TMP/umi_${method}_work"; : > "$TMP/umi_${method}.java.log"
    set +e
    run_umi "$TMP/umi_${method}.sh" "$W" "$TMP/umi_${method}.java.log" > "$W.outer.log" 2>&1
    rc=$?
    set -e
    [ "$rc" -ne 0 ] || fail "umicollapse accepted unsupported method $method"
    grep -F -q 'supports only umitools_grouping_method' "$W/run.log" \
        || fail "unsupported method error missing for $method"
    [ ! -s "$TMP/umi_${method}.java.log" ] || fail "java ran for unsupported method $method"
done
# Existing UMI-tools behavior still accepts unique/percentile and runs.
dry_json "$TMP/umi_tools_unique.json" with_umi=true umi_dedup_tool=umitools \
    umitools_grouping_method=unique
cmd_for "$TMP/umi_tools_unique.json" "alignment::bam_dedup_genome_umitools_samples_S1" "$TMP/umi_tools_unique.sh"
grep -F -q -- '--method="$UMI_METHOD"' "$TMP/umi_tools_unique.sh" \
    || fail "umi_tools lost --method handling"
echo "  UMICollapse dynamic jar + method validation + gated branch PASS"
fi

# ---------------------------------------------------------------------------
if want_section 5; then
# 5. Salmon publishes *_meta_info.json and *_lib_format_counts.json
# ---------------------------------------------------------------------------
cat > "$TMP/bin/salmon" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "${STUB_SALMON_LOG:?}"
out=""; prev=""
for a in "$@"; do
    [ "$prev" = "-o" ] && out="$a"
    prev="$a"
done
[ -n "$out" ] || { echo "stub salmon: missing -o" >&2; exit 1; }
mkdir -p "$out/logs" "$out/aux_info"
mode=${STUB_SALMON_MODE:-ok}
[ "$mode" = "fail" ] && exit 1
printf 'quant\n' > "$out/quant.sf"
printf 'genes\n' > "$out/quant.genes.sf"
printf 'salmon log\n' > "$out/logs/salmon_quant.log"
if [ "$mode" != "no-meta" ]; then
    printf '{"sample":"stub-meta"}\n' > "$out/aux_info/meta_info.json"
fi
if [ "$mode" != "no-fmt" ]; then
    printf '{"lib":"stub-format"}\n' > "$out/lib_format_counts.json"
fi
STUB
chmod +x "$TMP/bin/salmon"

python3 - "$ROOT/modules/quantification.oxoflow" <<'PY'
import sys, tomllib
rules = tomllib.load(open(sys.argv[1], "rb"))["rules"]
salmon = [r for r in rules if r["name"].startswith("salmon_quant")]
assert len(salmon) == 8, len(salmon)
for r in salmon:
    outputs = r["output"]
    assert any(o.endswith("{sample}_meta_info.json") for o in outputs), r["name"]
    assert any(o.endswith("{sample}_lib_format_counts.json") for o in outputs), r["name"]
    assert "cp " in r["shell"] and "_meta_info.json" in r["shell"], r["name"]
    assert "lib_format_counts.json" in r["shell"], r["name"]
    assert "mktemp -d" in r["shell"] and "clear_rule_output()" in r["shell"], r["name"]
    assert "trap cleanup_" in r["shell"], r["name"]
    assert '-o "$SCRATCH/quant"' in r["shell"], r["name"]
PY

[ -f "$TMP/default.json" ] || dry_json "$TMP/default.json"
cmd_for "$TMP/default.json" "quantification::salmon_quant_samples_S1" "$TMP/salmon_align.sh"
dry_json "$TMP/salmon_pseudo.json" pseudo_aligner=salmon
cmd_for "$TMP/salmon_pseudo.json" "quantification::salmon_quant_pseudo_samples_S1" "$TMP/salmon_pseudo.sh"

salmon_inputs() {
    local w="$1"
    mkdir -p "$w/results/reference" "$w/results/star_salmon" "$w/results/trimgalore" \
        "$w/logs/trim_gate" "$w/logs/mapped_gate"
    printf 'bam\n' > "$w/results/star_salmon/S1.Aligned.toTranscriptome.out.bam"
    printf 'gtf\n' > "$w/results/reference/gtf.processed.gtf"
    printf 'fa\n' > "$w/results/reference/transcripts.fa"
    mkdir -p "$w/results/reference/salmon_index"
    printf 'idx\n' > "$w/results/reference/salmon_index/index.marker"
    printf 'r1\n' > "$w/results/trimgalore/S1_trimmed_1_val_1.fq.gz"
    printf 'r2\n' > "$w/results/trimgalore/S1_trimmed_2_val_2.fq.gz"
    printf '1\n' > "$w/logs/trim_gate/S1.pass"
    printf '1\n' > "$w/logs/mapped_gate/S1.pass"
}

WA="$TMP/salmon_align_work"; salmon_inputs "$WA"; : > "$TMP/salmon_align.log"
mkdir -p "$WA/results/star_salmon/S1"
printf 'STALE\n' > "$WA/results/star_salmon/S1/stale.txt"
printf 'STALE\n' > "$WA/results/star_salmon/S1_meta_info.json"
printf 'STALE\n' > "$WA/results/star_salmon/S1_lib_format_counts.json"
( cd "$WA" && PATH="$TMP/bin:$PATH" STUB_SALMON_LOG="$TMP/salmon_align.log" bash "$TMP/salmon_align.sh" ) \
    > "$WA/run.log" 2>&1 || { cat "$WA/run.log" >&2; fail "alignment salmon shell failed"; }
[ -s "$WA/results/star_salmon/S1_meta_info.json" ] || fail "alignment salmon meta_info copy missing"
[ -s "$WA/results/star_salmon/S1_lib_format_counts.json" ] || fail "alignment salmon lib_format_counts copy missing"
[ -s "$WA/results/star_salmon/S1/quant.sf" ] || fail "alignment salmon quant dir not published"
[ ! -e "$WA/results/star_salmon/S1/stale.txt" ] || fail "alignment salmon stale output survived rerun"
grep -F -q 'stub-meta' "$WA/results/star_salmon/S1_meta_info.json" || fail "alignment salmon meta_info content wrong"
grep -F -q 'stub-format' "$WA/results/star_salmon/S1_lib_format_counts.json" || fail "alignment salmon lib_format content wrong"
grep -F -q -- '-o /' "$TMP/salmon_align.log" || fail "alignment salmon -o not scratch-absolute"
grep -F -q -- 'salmon_quant.S1.' "$TMP/salmon_align.log" || fail "alignment salmon -o not per-rule scratch"
! grep -F -q -- '-o results/star_salmon/S1' "$TMP/salmon_align.log" || fail "alignment salmon -o wrote directly to out_dir"

WP="$TMP/salmon_pseudo_work"; salmon_inputs "$WP"; : > "$TMP/salmon_pseudo.log"
mkdir -p "$WP/results/salmon/S1"
printf 'STALE\n' > "$WP/results/salmon/S1/stale.txt"
( cd "$WP" && PATH="$TMP/bin:$PATH" STUB_SALMON_LOG="$TMP/salmon_pseudo.log" bash "$TMP/salmon_pseudo.sh" ) \
    > "$WP/run.log" 2>&1 || { cat "$WP/run.log" >&2; fail "pseudo salmon shell failed"; }
[ -s "$WP/results/salmon/S1_meta_info.json" ] || fail "pseudo salmon meta_info copy missing"
[ -s "$WP/results/salmon/S1_lib_format_counts.json" ] || fail "pseudo salmon lib_format_counts copy missing"
[ -s "$WP/results/salmon/S1/quant.sf" ] || fail "pseudo salmon quant dir not published"
[ ! -e "$WP/results/salmon/S1/stale.txt" ] || fail "pseudo salmon stale output survived rerun"
grep -F -q 'stub-meta' "$WP/results/salmon/S1_meta_info.json" || fail "pseudo salmon meta_info content wrong"
grep -F -q -- 'salmon_quant_pseudo.S1.' "$TMP/salmon_pseudo.log" || fail "pseudo salmon -o not per-rule scratch"

for mode in no-meta no-fmt; do
    W="$TMP/salmon_${mode}_work"; salmon_inputs "$W"; : > "$TMP/salmon_${mode}.log"
    mkdir -p "$W/results/star_salmon/S1"
    printf 'STALE\n' > "$W/results/star_salmon/S1/quant.sf"
    printf 'STALE\n' > "$W/results/star_salmon/S1_meta_info.json"
    printf 'STALE\n' > "$W/results/star_salmon/S1_lib_format_counts.json"
    set +e
    ( cd "$W" && PATH="$TMP/bin:$PATH" STUB_SALMON_LOG="$TMP/salmon_${mode}.log" \
        STUB_SALMON_MODE="$mode" bash "$TMP/salmon_align.sh" ) > "$W/run.log" 2>&1
    rc=$?
    set -e
    [ "$rc" -ne 0 ] || fail "salmon missing $mode unexpectedly succeeded"
    [ ! -e "$W/results/star_salmon/S1_meta_info.json" ] || fail "salmon published meta_info despite $mode"
    [ ! -e "$W/results/star_salmon/S1_lib_format_counts.json" ] || fail "salmon published lib_format despite $mode"
    [ ! -e "$W/results/star_salmon/S1/quant.sf" ] || fail "salmon published quant.sf despite $mode"
done
echo "  Salmon meta_info + lib_format_counts published and fail-closed PASS"
fi

# ---------------------------------------------------------------------------
if want_section 6; then
# 6. Kallisto: synchronous log, private scratch, stale clearing, rerun/failure
# ---------------------------------------------------------------------------
cat > "$TMP/bin/kallisto" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
[ "${1:-}" = "quant" ] || { echo "stub kallisto: expected quant" >&2; exit 1; }
printf '%s\n' "$*" >> "${STUB_KAL_LOG:?}"
out=""; prev=""
for a in "$@"; do
    [ "$prev" = "-o" ] && out="$a"
    prev="$a"
done
[ -n "$out" ] || { echo "stub kallisto: missing -o" >&2; exit 1; }
mkdir -p "$out"
mode=${STUB_KAL_MODE:-ok}
run=${STUB_KAL_RUN:-1}
if [ "$mode" = "fail" ]; then
    printf 'partial\n' > "$out/abundance.tsv"
    echo "kallisto failure diagnostic run $run" >&2
    exit 3
fi
if [ "$mode" = "empty" ]; then
    echo "kallisto empty run $run" >&2
    exit 0
fi
printf 'target_id\tlength\teff_length\test_counts\ttpm\nT1\t100\t90\t7\t10\n' > "$out/abundance.tsv"
printf 'h5\n' > "$out/abundance.h5"
printf '{"n_targets":1}\n' > "$out/run_info.json"
echo "kallisto stderr run $run" >&2
STUB
chmod +x "$TMP/bin/kallisto"

python3 - "$ROOT/modules/quantification.oxoflow" <<'PY'
import sys, tomllib
rules = {r["name"]: r for r in tomllib.load(open(sys.argv[1], "rb"))["rules"]}
kal = [r for n, r in rules.items() if n.startswith("kallisto_quant_pseudo")]
assert len(kal) == 5, len(kal)
for r in kal:
    sh = r["shell"]
    assert "2> >(" not in sh and "tee -a" not in sh, r["name"]
    assert 'rm -rf "$OUTDIR"' in sh, r["name"]
    assert '2> "$SCRATCH/kallisto_quant.log"' in sh, r["name"]
    assert "mktemp -d" in sh, r["name"]
PY

dry_json "$TMP/kallisto.json" pseudo_aligner=kallisto
python3 - "$TMP/kallisto.json" "$TMP" <<'PY'
import json, pathlib, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
names = sorted(n for n in plan if n.startswith("quantification::kallisto_quant_pseudo"))
assert len(names) == 5, names
root = pathlib.Path(sys.argv[2])
(root / "kallisto_rules.txt").write_text("\n".join(names) + "\n")
for i, name in enumerate(names):
    (root / ("kal_%d.sh" % i)).write_text(plan[name]["command"])
PY

kal_inputs() {
    local w="$1"
    mkdir -p "$w/results/reference" "$w/results/trimgalore" "$w/results/bbsplit" \
        "$w/results/sortmerna" "$w/results/bowtie2_rrna" "$w/results/ribodetector"
    printf 'idx\n' > "$w/results/reference/kallisto"
    printf 'gtf\n' > "$w/results/reference/gtf.processed.gtf"
    for f in S1_trimmed_1_val_1.fq.gz S1_trimmed_2_val_2.fq.gz; do printf 'r\n' > "$w/results/trimgalore/$f"; done
    for f in S1_primary_1.fastq.gz S1_primary_2.fastq.gz; do printf 'r\n' > "$w/results/bbsplit/$f"; done
    for f in S1_1.non_rRNA.fastq.gz S1_2.non_rRNA.fastq.gz; do
        printf 'r\n' > "$w/results/sortmerna/$f"
        printf 'r\n' > "$w/results/ribodetector/$f"
    done
    for f in S1.bowtie2_filtered_1.fastq.gz S1.bowtie2_filtered_2.fastq.gz; do
        printf 'r\n' > "$w/results/bowtie2_rrna/$f"
    done
}

idx=0
while IFS= read -r rule; do
    W="$TMP/kal_work_$idx"
    rm -rf "$W" "$TMP/kal_tmp_$idx"
    mkdir -p "$W" "$TMP/kal_tmp_$idx"
    kal_inputs "$W"
    # Precreate stale per-sample outputs/log to prove rule-scoped clearing.
    mkdir -p "$W/results/kallisto/S1"
    printf 'STALE-OLD\n' > "$W/results/kallisto/S1/STALE.txt"
    printf 'OLD LOG\n' > "$W/results/kallisto/S1/kallisto_quant.log"
    printf 'STALE_COUNTS\n' > "$W/results/kallisto/S1/abundance.tsv"
    : > "$TMP/kal_${idx}.log"
    ( cd "$W" && PATH="$TMP/bin:$PATH" TMPDIR="$TMP/kal_tmp_$idx" \
        STUB_KAL_LOG="$TMP/kal_${idx}.log" STUB_KAL_RUN=1 \
        bash "$TMP/kal_${idx}.sh" ) > "$W/run1.log" 2>&1 \
        || { cat "$W/run1.log" >&2; fail "kallisto shell failed for $rule"; }
    [ ! -e "$W/results/kallisto/S1/STALE.txt" ] || fail "kallisto stale file survived for $rule"
    grep -F -q $'T1\t100\t90\t7\t10' "$W/results/kallisto/S1/abundance.tsv" \
        || fail "kallisto numeric abundance wrong for $rule"
    [ "$(wc -l < "$W/results/kallisto/S1/kallisto_quant.log")" -eq 1 ] \
        || fail "kallisto log line count wrong after run 1 for $rule"
    grep -F -x -q 'kallisto stderr run 1' "$W/results/kallisto/S1/kallisto_quant.log" \
        || fail "kallisto log content wrong after run 1 for $rule"
    [ -z "$(find "$TMP/kal_tmp_$idx" -mindepth 1 -print -quit)" ] \
        || fail "kallisto scratch leaked for $rule"
    # Rerun: log is overwritten synchronously (not appended), no stale debris.
    ( cd "$W" && PATH="$TMP/bin:$PATH" TMPDIR="$TMP/kal_tmp_$idx" \
        STUB_KAL_LOG="$TMP/kal_${idx}.log" STUB_KAL_RUN=2 \
        bash "$TMP/kal_${idx}.sh" ) > "$W/run2.log" 2>&1 \
        || { cat "$W/run2.log" >&2; fail "kallisto rerun failed for $rule"; }
    [ "$(wc -l < "$W/results/kallisto/S1/kallisto_quant.log")" -eq 1 ] \
        || fail "kallisto log appended/duplicated on rerun for $rule"
    grep -F -x -q 'kallisto stderr run 2' "$W/results/kallisto/S1/kallisto_quant.log" \
        || fail "kallisto log not overwritten on rerun for $rule"
    if [ "$idx" -eq 0 ]; then
        # Failure after clearing: no stale or partial output may remain.
        printf 'STALE-OLD\n' > "$W/results/kallisto/S1/STALE.txt"
        set +e
        ( cd "$W" && PATH="$TMP/bin:$PATH" TMPDIR="$TMP/kal_tmp_$idx" \
            STUB_KAL_LOG="$TMP/kal_${idx}.log" STUB_KAL_MODE=fail STUB_KAL_RUN=3 \
            bash "$TMP/kal_${idx}.sh" ) > "$W/run3.log" 2>&1
        rc=$?
        set -e
        [ "$rc" -ne 0 ] || fail "kallisto failure injection succeeded"
        [ "$rc" -eq 3 ] || fail "kallisto failure exit code not preserved (got $rc)"
        grep -F -q 'kallisto failure diagnostic run 3' "$W/run3.log" \
            || fail "kallisto tool diagnostic was not surfaced on failure"
        [ ! -e "$W/results/kallisto/S1" ] || fail "kallisto failure left target outputs/debris"
        [ -z "$(find "$TMP/kal_tmp_$idx" -mindepth 1 -print -quit)" ] \
            || fail "kallisto scratch leaked on failure"
        # Empty successful invocation fails closed on missing abundance.tsv.
        set +e
        ( cd "$W" && PATH="$TMP/bin:$PATH" TMPDIR="$TMP/kal_tmp_$idx" \
            STUB_KAL_LOG="$TMP/kal_${idx}.log" STUB_KAL_MODE=empty STUB_KAL_RUN=4 \
            bash "$TMP/kal_${idx}.sh" ) > "$W/run4.log" 2>&1
        rc=$?
        set -e
        [ "$rc" -ne 0 ] || fail "kallisto empty output unexpectedly succeeded"
        grep -F -q 'abundance.tsv missing' "$W/run4.log" || fail "kallisto empty-output error missing"
        grep -F -q 'kallisto empty run 4' "$W/run4.log" \
            || fail "kallisto stderr diagnostic not surfaced on empty-output failure"
        [ ! -e "$W/results/kallisto/S1" ] || fail "kallisto empty-output left outputs"
    fi
    idx=$((idx + 1))
done < "$TMP/kallisto_rules.txt"
echo "  Kallisto synchronous log + scratch + stale clearing + rerun/failure PASS"
fi

# ---------------------------------------------------------------------------
if want_section 7; then
# 7. StringTie: private scratch, stale clearing, by-value cleanup, skip_alignment
# ---------------------------------------------------------------------------
cat > "$TMP/bin/stringtie" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "${STUB_ST_LOG:?}"
out=""; abundance=""; cov=""; bg=""; prev=""
for a in "$@"; do
    case "$prev" in
        -o) out="$a" ;;
        -A) abundance="$a" ;;
        -C) cov="$a" ;;
        -b) bg="$a" ;;
    esac
    prev="$a"
done
[ -n "$out" ] && [ -n "$abundance" ] && [ -n "$cov" ] && [ -n "$bg" ] \
    || { echo "stub stringtie: bad args $*" >&2; exit 1; }
if [ "${STUB_ST_MODE:-ok}" = "fail" ]; then
    printf 'partial\n' > "$out"
    echo "stringtie fail" >&2
    exit 1
fi
run=${STUB_ST_RUN:-1}
printf 'transcripts run %s\n' "$run" > "$out"
printf 'abundance run %s\n' "$run" > "$abundance"
printf 'coverage run %s\n' "$run" > "$cov"
mkdir -p "$bg"
printf 'ballgown run %s\n' "$run" > "$bg/tracking.txt"
echo "stringtie stderr run $run" >&2
STUB
chmod +x "$TMP/bin/stringtie"

python3 - "$ROOT/modules/quantification.oxoflow" <<'PY'
import sys, tomllib
rules = {r["name"]: r for r in tomllib.load(open(sys.argv[1], "rb"))["rules"]}
st = rules["stringtie"]
assert "!config.skip_alignment" in st["when"], st["when"]
assert "mktemp -d" in st["shell"]
assert 'rm -f "$OUTDIR/{sample}.transcripts.gtf"' in st["shell"]
PY

[ -f "$TMP/default.json" ] || dry_json "$TMP/default.json"
cmd_for "$TMP/default.json" "quantification::stringtie_samples_S1" "$TMP/stringtie.sh"
st_inputs() {
    local w="$1"
    mkdir -p "$w/results/star_salmon" "$w/results/reference" "$w/logs/trim_gate" "$w/logs/mapped_gate"
    printf '1\n' > "$w/logs/trim_gate/S1.pass"
    printf '1\n' > "$w/logs/mapped_gate/S1.pass"
    printf 'bam\n' > "$w/results/star_salmon/S1.markdup.sorted.bam"
    printf 'gtf\n' > "$w/results/reference/gtf.processed.gtf"
    mkdir -p "$w/results/star_salmon/stringtie/S1.ballgown"
    printf 'STALE-TRANSCRIPT\n' > "$w/results/star_salmon/stringtie/S1.transcripts.gtf"
    printf 'STALE-ABUND\n' > "$w/results/star_salmon/stringtie/S1.gene.abundance.txt"
    printf 'STALE-COV\n' > "$w/results/star_salmon/stringtie/S1.coverage.gtf"
    printf 'STALE-BG\n' > "$w/results/star_salmon/stringtie/S1.ballgown/tracking.txt"
}

WS="$TMP/st_work"; rm -rf "$WS" "$TMP/st_tmp"; mkdir -p "$WS" "$TMP/st_tmp"
st_inputs "$WS"
: > "$TMP/st.log"
( cd "$WS" && PATH="$TMP/bin:$PATH" TMPDIR="$TMP/st_tmp" STUB_ST_LOG="$TMP/st.log" STUB_ST_RUN=1 \
    bash "$TMP/stringtie.sh" ) > "$WS/run1.log" 2>&1 \
    || { cat "$WS/run1.log" >&2; fail "stringtie shell failed"; }
grep -F -q "$TMP/st_tmp/stringtie.S1." "$TMP/st.log" || fail "stringtie outputs not staged in private scratch"
[ ! -e "$WS/S1.transcripts.gtf" ] && [ ! -e "$WS/S1.ballgown" ] \
    || fail "stringtie leaked intermediates into shared cwd"
grep -F -x -q 'transcripts run 1' "$WS/results/star_salmon/stringtie/S1.transcripts.gtf" \
    || fail "stringtie transcripts output stale/wrong"
grep -F -x -q 'ballgown run 1' "$WS/results/star_salmon/stringtie/S1.ballgown/tracking.txt" \
    || fail "stringtie ballgown stale/wrong"
[ -z "$(find "$TMP/st_tmp" -mindepth 1 -print -quit)" ] || fail "stringtie scratch leaked"
# Rerun overwrites cleanly without shared-cwd intermediates.
( cd "$WS" && PATH="$TMP/bin:$PATH" TMPDIR="$TMP/st_tmp" STUB_ST_LOG="$TMP/st.log" STUB_ST_RUN=2 \
    bash "$TMP/stringtie.sh" ) > "$WS/run2.log" 2>&1 \
    || { cat "$WS/run2.log" >&2; fail "stringtie rerun failed"; }
grep -F -x -q 'transcripts run 2' "$WS/results/star_salmon/stringtie/S1.transcripts.gtf" \
    || fail "stringtie rerun did not replace transcripts output"
[ ! -e "$WS/S1.transcripts.gtf" ] && [ ! -e "$WS/S1.ballgown" ] \
    || fail "stringtie rerun leaked intermediates into shared cwd"
# Failure injection: stale outputs/ballgown cleared, scratch removed.
st_inputs "$WS"
set +e
( cd "$WS" && PATH="$TMP/bin:$PATH" TMPDIR="$TMP/st_tmp" STUB_ST_LOG="$TMP/st.log" STUB_ST_MODE=fail \
    bash "$TMP/stringtie.sh" ) > "$WS/run3.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "stringtie failure injection succeeded"
for f in S1.transcripts.gtf S1.gene.abundance.txt S1.coverage.gtf S1.ballgown; do
    [ ! -e "$WS/results/star_salmon/stringtie/$f" ] || fail "stringtie stale $f survived failure"
done
[ -z "$(find "$TMP/st_tmp" -mindepth 1 -print -quit)" ] || fail "stringtie scratch leaked on failure"

# skip_alignment=true must prune StringTie (not merely leave it unrunnable).
VSA="$TMP/st_skip_variant"
make_variant "$VSA"
sed -i.bak 's|^skip_alignment = false$|skip_alignment = true|' "$VSA/main.oxoflow"
grep -q '^skip_alignment = true$' "$VSA/main.oxoflow" || fail "skip_alignment variant sed failed"
( cd "$VSA" && "$OXO" dry-run --json main.oxoflow --samples first:1 > plan.json 2>dry.err ) \
    || { cat "$VSA/dry.err" >&2; fail "skip_alignment dry-run failed"; }
python3 - "$VSA/plan.json" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
st = plan.get("quantification::stringtie_samples_S1")
assert st is None or st["status"] != "run", "stringtie ran under skip_alignment=true"
PY
echo "  StringTie private scratch + stale clearing + skip_alignment gate PASS"
fi

# ---------------------------------------------------------------------------
if want_section 8; then
# 8. Salmon index -k (pseudo_aligner_kmer_size) + salmon_quant_libtype
#    validation/upstream fallback (all 8 quant shells).
# ---------------------------------------------------------------------------
mkdir -p "$TMP/bin8"
cat > "$TMP/bin8/salmon" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "${STUB_SALMON8_LOG:?}"
if [ "${1:-}" = "index" ]; then
    out=""; prev=""
    for a in "$@"; do
        [ "$prev" = "-i" ] && out="$a"
        prev="$a"
    done
    [ -n "$out" ] || { echo "stub salmon index: missing -i" >&2; exit 1; }
    mkdir -p "$out"
    printf 'index\n' > "$out/index.marker"
    exit 0
fi
out=""; prev=""
for a in "$@"; do
    [ "$prev" = "-o" ] && out="$a"
    prev="$a"
done
[ -n "$out" ] || { echo "stub salmon quant: missing -o" >&2; exit 1; }
mkdir -p "$out/logs" "$out/aux_info"
printf 'quant\n' > "$out/quant.sf"
printf 'genes\n' > "$out/quant.genes.sf"
printf 'salmon log\n' > "$out/logs/salmon_quant.log"
printf '{"sample":"stub-meta"}\n' > "$out/aux_info/meta_info.json"
printf '{"lib":"stub-format"}\n' > "$out/lib_format_counts.json"
STUB
chmod +x "$TMP/bin8/salmon"

python3 - "$ROOT/modules/quantification.oxoflow" <<'PY'
import sys, tomllib
rules = {r["name"]: r for r in tomllib.load(open(sys.argv[1], "rb"))["rules"]}
salmon = [r for r in rules.values() if r["name"].startswith("salmon_quant")]
assert len(salmon) == 8, len(salmon)
for r in salmon:
    sh = r["shell"]
    assert "Invalid library type specified" in sh, r["name"]
    assert "defaulting to auto-detection with '--libType=A'." in sh, r["name"]
    assert "A|U|SF|SR|IS|IU|ISF|ISR|OS|OU|OSF|OSR|MS|MU|MSF|MSR" in sh, r["name"]
    assert 'LIBTYPE="A"' in sh, r["name"]
    assert "mktemp -d" in sh and '-o "$SCRATCH/quant"' in sh, r["name"]
idx = rules["salmon_index"]["shell"]
assert 'KMER_FLAG="-k {config.pseudo_aligner_kmer_size}"' in idx, idx[:400]
PY

# salmon_index passes -k from pseudo_aligner_kmer_size, and omits it when empty.
dry_json "$TMP/salmon_kmer.json" pseudo_aligner=salmon pseudo_aligner_kmer_size=25
cmd_for "$TMP/salmon_kmer.json" "quantification::salmon_index" "$TMP/salmon_index_kmer.sh"
grep -F -q -- 'KMER_FLAG="-k 25"' "$TMP/salmon_index_kmer.sh" \
    || fail "salmon_index did not render pseudo_aligner_kmer_size -k 25"
WSI="$TMP/salmon_index_work"; mkdir -p "$WSI/results/reference" "$WSI/tmp"
ln -sfn "$ROOT/scripts" "$WSI/scripts"
printf '>tx1\nACGT\n' > "$WSI/results/reference/transcripts.fa"
printf '>chr1\nACGT\n' > "$WSI/results/reference/genome.fa"
: > "$TMP/salmon8_index.log"
( cd "$WSI" && PATH="$TMP/bin8:$PATH" TMPDIR="$WSI/tmp" \
    STUB_SALMON8_LOG="$TMP/salmon8_index.log" bash "$TMP/salmon_index_kmer.sh" ) \
    > "$WSI/run.log" 2>&1 || { cat "$WSI/run.log" >&2; fail "salmon_index kmer shell failed"; }
grep -F -q -- '-k 25' "$TMP/salmon8_index.log" || fail "salmon_index did not pass -k 25 argv"
[ -s "$WSI/results/reference/salmon_index/index.marker" ] || fail "salmon_index kmer index not published"
[ -z "$(find "$WSI/tmp" -mindepth 1 -print -quit)" ] || fail "salmon_index scratch leaked"
python3 - "$TMP/salmon_index_kmer.sh" "$TMP/salmon_index_nokmer.sh" <<'PY'
import sys, pathlib
t = pathlib.Path(sys.argv[1]).read_text()
assert 'KMER_FLAG="-k 25"' in t
pathlib.Path(sys.argv[2]).write_text(t.replace('KMER_FLAG="-k 25"', 'KMER_FLAG=""', 1))
PY
WSI2="$TMP/salmon_index_nokmer_work"; mkdir -p "$WSI2/results/reference" "$WSI2/tmp"
ln -sfn "$ROOT/scripts" "$WSI2/scripts"
printf '>tx1\nACGT\n' > "$WSI2/results/reference/transcripts.fa"
printf '>chr1\nACGT\n' > "$WSI2/results/reference/genome.fa"
: > "$TMP/salmon8_nokmer.log"
( cd "$WSI2" && PATH="$TMP/bin8:$PATH" TMPDIR="$WSI2/tmp" \
    STUB_SALMON8_LOG="$TMP/salmon8_nokmer.log" bash "$TMP/salmon_index_nokmer.sh" ) \
    > "$WSI2/run.log" 2>&1 || { cat "$WSI2/run.log" >&2; fail "salmon_index no-kmer shell failed"; }
! grep -F -q -- '-k ' "$TMP/salmon8_nokmer.log" || fail "salmon_index passed -k when kmer size empty"

# salmon_quant_libtype: valid override, invalid upstream fallback to A, empty derives strandedness.
dry_json "$TMP/libtype_isr.json" salmon_quant_libtype=ISR
cmd_for "$TMP/libtype_isr.json" "quantification::salmon_quant_samples_S1" "$TMP/salmon_libtype_isr.sh"
grep -F -q 'CONFIGURED_LIBTYPE="ISR"' "$TMP/salmon_libtype_isr.sh" \
    || fail "salmon_quant_libtype=ISR not rendered into salmon_quant shell"
python3 - "$TMP/salmon_libtype_isr.sh" "$TMP/salmon_libtype_bogus.sh" "$TMP/salmon_libtype_empty.sh" <<'PY'
import sys, pathlib
t = pathlib.Path(sys.argv[1]).read_text()
assert 'CONFIGURED_LIBTYPE="ISR"' in t
pathlib.Path(sys.argv[2]).write_text(t.replace('CONFIGURED_LIBTYPE="ISR"', 'CONFIGURED_LIBTYPE="BOGUS"', 1))
pathlib.Path(sys.argv[3]).write_text(t.replace('CONFIGURED_LIBTYPE="ISR"', 'CONFIGURED_LIBTYPE=""', 1))
PY

salmon_quant_inputs() {
    local w="$1"
    mkdir -p "$w/results/reference" "$w/results/star_salmon" "$w/results/trimgalore" \
        "$w/logs/trim_gate" "$w/logs/mapped_gate" "$w/tmp"
    printf 'bam\n' > "$w/results/star_salmon/S1.Aligned.toTranscriptome.out.bam"
    printf 'gtf\n' > "$w/results/reference/gtf.processed.gtf"
    printf 'fa\n' > "$w/results/reference/transcripts.fa"
    mkdir -p "$w/results/reference/salmon_index"
    printf 'idx\n' > "$w/results/reference/salmon_index/index.marker"
    printf 'r1\n' > "$w/results/trimgalore/S1_trimmed_1_val_1.fq.gz"
    printf 'r2\n' > "$w/results/trimgalore/S1_trimmed_2_val_2.fq.gz"
    printf '1\n' > "$w/logs/trim_gate/S1.pass"
    printf '1\n' > "$w/logs/mapped_gate/S1.pass"
}

run_libtype_case() {
    local label="$1" script="$2" want_lib="$3" want_msg="$4"
    local w="$TMP/libtype_${label}_work"
    salmon_quant_inputs "$w"
    local log="$TMP/libtype_${label}.log"; : > "$log"
    ( cd "$w" && PATH="$TMP/bin8:$PATH" TMPDIR="$w/tmp" STUB_SALMON8_LOG="$log" \
        bash "$script" ) > "$w/run.log" 2>&1 \
        || { cat "$w/run.log" >&2; fail "salmon libtype $label shell failed"; }
    grep -F -q -- "--libType=$want_lib" "$log" \
        || fail "salmon libtype $label argv wrong: $(cat "$log")"
    if [ "$want_msg" = "yes" ]; then
        grep -F -q -- "[Salmon Quant] Invalid library type specified '--libType=BOGUS', defaulting to auto-detection with '--libType=A'." "$w/run.log" \
            || fail "salmon libtype $label missing upstream fallback message: $(cat "$w/run.log")"
    else
        ! grep -F -q 'Invalid library type specified' "$w/run.log" \
            || fail "salmon libtype $label printed unexpected fallback warning"
    fi
    [ -s "$w/results/star_salmon/S1/quant.sf" ] || fail "salmon libtype $label quant not published"
    [ -s "$w/results/star_salmon/S1_meta_info.json" ] || fail "salmon libtype $label meta copy missing"
    [ -z "$(find "$w/tmp" -mindepth 1 -print -quit)" ] || fail "salmon libtype $label scratch leaked"
}
run_libtype_case isr "$TMP/salmon_libtype_isr.sh" ISR no
run_libtype_case bogus "$TMP/salmon_libtype_bogus.sh" A yes
run_libtype_case empty "$TMP/salmon_libtype_empty.sh" IU no

# Pseudo salmon shell also validates/falls back through the rendered config key.
dry_json "$TMP/libtype_pseudo_bogus.json" pseudo_aligner=salmon salmon_quant_libtype=BOGUS
cmd_for "$TMP/libtype_pseudo_bogus.json" "quantification::salmon_quant_pseudo_samples_S1" "$TMP/salmon_libtype_pseudo_bogus.sh"
WP="$TMP/libtype_pseudo_work"
mkdir -p "$WP/results/reference/salmon_index" "$WP/results/trimgalore" "$WP/logs/trim_gate" "$WP/tmp"
ln -sfn "$ROOT/scripts" "$WP/scripts"
printf 'gtf\n' > "$WP/results/reference/gtf.processed.gtf"
printf 'idx\n' > "$WP/results/reference/salmon_index/index.marker"
printf 'r1\n' > "$WP/results/trimgalore/S1_trimmed_1_val_1.fq.gz"
printf 'r2\n' > "$WP/results/trimgalore/S1_trimmed_2_val_2.fq.gz"
printf '1\n' > "$WP/logs/trim_gate/S1.pass"
: > "$TMP/libtype_pseudo.log"
( cd "$WP" && PATH="$TMP/bin8:$PATH" TMPDIR="$WP/tmp" STUB_SALMON8_LOG="$TMP/libtype_pseudo.log" \
    bash "$TMP/salmon_libtype_pseudo_bogus.sh" ) > "$WP/run.log" 2>&1 \
    || { cat "$WP/run.log" >&2; fail "pseudo salmon invalid libtype shell failed"; }
grep -F -q -- '--libType=A' "$TMP/libtype_pseudo.log" || fail "pseudo salmon invalid libtype did not fall back to A"
grep -F -q -- "[Salmon Quant] Invalid library type specified '--libType=BOGUS', defaulting to auto-detection with '--libType=A'." "$WP/run.log" \
    || fail "pseudo salmon invalid libtype fallback message missing"
[ -s "$WP/results/salmon/S1/quant.sf" ] || fail "pseudo salmon invalid libtype quant not published"
echo "  Salmon index -k + libtype validation/fallback (all 8 static, alignment+pseudo executed) PASS"
fi

echo "  audit_fixes_test PASS"
