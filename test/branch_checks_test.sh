#!/usr/bin/env bash
# Executed branch checks for the audit sweep:
# - MultiQC survives skip_deseq2_qc / skip_qc / skip_quantification_merge /
#   skip_alignment+pseudo (finding 4);
# - UMI grouping-method / separator knobs are honored; umi_discard_read fails
#   closed; contaminant_screening_input fails closed; skip_qc gates screening;
# - gtf_group_features / gtf_extra_attributes reach tx2gene.py;
# - HISAT2 strand block is single and executes FR/RF from metadata_file;
# - MultiQC custom content parses HISAT2 alignment logs;
# - fail-closed helper scripts (mqc_features_stat.py, gtffilter.py,
#   gtf2bed.pl, fasta2gtf.py) reject bad inputs instead of exiting green.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
OXO=${1:-${OXO:-oxo-flow}}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# Full suite runs every section by default. Mutation self-tests set
# BRANCH_CHECKS_ONLY=<n> to execute just the section that owns the mutated
# assertion (same checks, no duplicated run of unrelated engine dry-runs).
ONLY_SECTION=${BRANCH_CHECKS_ONLY:-all}
want_section() { [ "$ONLY_SECTION" = all ] || [ "$ONLY_SECTION" = "$1" ]; }
mkdir -p "$TMP/bin"
# Shared samtools stub: section 5 executes the HISAT2 shell standalone, which
# calls samtools; keep the stub at top level so every section selector works
# in isolation (the full run still uses the same stub).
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

# Static wiring checks: all 5 HISAT2 variants carry the strand block once;
# all 3 SummarizedExperiment variants use upstream matrix order + augmented
# transcript rowData.
python3 - "$ROOT/modules/alignment.oxoflow" "$ROOT/modules/quantification.oxoflow" <<'PY'
import sys, tomllib
aln = {r["name"]: r for r in tomllib.load(open(sys.argv[1], "rb"))["rules"]}
for name in ["hisat2_align", "hisat2_align_bbsplit", "hisat2_align_sortmerna",
             "hisat2_align_bowtie2", "hisat2_align_ribodetector"]:
    sh = aln[name]["shell"]
    assert sh.count('STRANDEDNESS="{meta.strandedness}"') == 1, name
    assert sh.count('if [ -z "$STRANDEDNESS" ]') == 1, name
quant = {r["name"]: r for r in tomllib.load(open(sys.argv[2], "rb"))["rules"]}
for name, prefix, path in [
    ("summarizedexperiment", "salmon.merged", "{config.out_dir}/{config.aligner}/"),
    ("summarizedexperiment_rsem", "rsem.merged", "{config.out_dir}/{config.aligner}/"),
    ("summarizedexperiment_pseudo", "{config.pseudo_aligner}.merged", "{config.out_dir}/{config.pseudo_aligner}/"),
]:
    sh = quant[name]["shell"]
    for files, names in [
        (["gene_counts.tsv", "gene_counts_length_scaled.tsv", "gene_counts_scaled.tsv",
          "gene_lengths.tsv", "gene_tpm.tsv"],
         "--assay-names counts,counts_length_scaled,counts_scaled,lengths,tpm"),
        (["transcript_counts.tsv", "transcript_lengths.tsv", "transcript_tpm.tsv"],
         "--assay-names counts,lengths,tpm"),
    ]:
        ordered = " ".join(f"{path}{prefix}.{f}" for f in files)
        assert ordered in sh, f"{name}: matrix order mismatch: {ordered}"
        assert names in sh, f"{name}: missing {names}"
    rowdata_path = f"{path}{prefix}.tx2gene_augmented.tsv"
    assert (f"--rowdata {rowdata_path}" in sh
            or f"--rowdata \"{rowdata_path}\"" in sh), f"{name}: augmented rowData missing"
PY

dry_json() {
    local out="$1"; shift
    "$OXO" dry-run --json "$ROOT/main.oxoflow" --samples first:1 "$@" > "$out" 2>/dev/null \
        || fail "dry-run failed: $*"
}

cmd_for() {
    python3 - "$1" "$2" "$3" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
name = sys.argv[2]
if name not in plan:
    raise SystemExit(f"rule {name} missing from plan")
open(sys.argv[3], "w").write(plan[name]["command"])
PY
}

# ---------------------------------------------------------------------------
if want_section 1; then
# 1. MultiQC consumer remains planned when DESeq2 QC producers are skipped
# ---------------------------------------------------------------------------
for cfg in skip_deseq2_qc=true skip_qc=true skip_quantification_merge=true; do
    dry_json "$TMP/mqc_${cfg%%=*}.json" "$cfg"
    python3 - "$TMP/mqc_${cfg%%=*}.json" "$cfg" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
assert "multiqc" in plan, f"multiqc pruned under {sys.argv[2]}"
assert plan["multiqc"]["status"] == "run", plan["multiqc"]
dq = plan.get("quantification::deseq2_qc")
assert dq is None or dq["status"] != "run", f"deseq2_qc unexpectedly runs under {sys.argv[2]}"
PY
done
# Pseudo branch with skip_alignment: multiqc_pseudo must not be pruned by the
# absent alignment DESeq2 tables.
dry_json "$TMP/mqc_pseudo_skipalg.json" pseudo_aligner=salmon skip_alignment=true
python3 - "$TMP/mqc_pseudo_skipalg.json" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
assert "multiqc_pseudo" in plan and plan["multiqc_pseudo"]["status"] == "run"
PY
# Pseudo branch under skip_trimming: multiqc_pseudo stays scheduled while the
# trimmed fq_lint producer is skipped (staging handles its optional table).
dry_json "$TMP/mqc_pseudo_skiptrim.json" pseudo_aligner=salmon skip_trimming=true
python3 - "$TMP/mqc_pseudo_skiptrim.json" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
assert plan["multiqc_pseudo"]["status"] == "run", "multiqc_pseudo pruned under skip_trimming"
assert plan["fastq_qc::fq_lint_raw_samples_S1"]["status"] == "run"
lnt = plan.get("fastq_qc::fq_lint_trimmed_samples_S1")
assert lnt is None or lnt["status"] != "run", "fq_lint_trimmed ran under skip_trimming"
PY
# One-sample pilot still plans DESeq2 QC (whose script now handles the
# degenerate matrix) and the MultiQC consumer.
dry_json "$TMP/one_sample.json"
python3 - "$TMP/one_sample.json" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
assert plan["quantification::deseq2_qc"]["status"] == "run"
assert plan["multiqc"]["status"] == "run"
PY
echo "  MultiQC planned across skip_deseq2/skip_qc/skip_quant_merge/pseudo/skip_trimming + one-sample PASS"
fi

# ---------------------------------------------------------------------------
if want_section 2; then
# 2. UMI config knobs: grouping method + separator (executed with stubs)
# ---------------------------------------------------------------------------
mkdir -p "$TMP/bin"
cat > "$TMP/bin/samtools" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
if [ "${1:-}" = "quickcheck" ]; then
    count=0
    if [ -n "${STUB_SAMTOOLS_QC_COUNT:-}" ]; then
        [ -f "$STUB_SAMTOOLS_QC_COUNT" ] && count=$(cat "$STUB_SAMTOOLS_QC_COUNT")
        count=$((count + 1))
        printf '%s\n' "$count" > "$STUB_SAMTOOLS_QC_COUNT"
    fi
    case "${STUB_SAMTOOLS_FAIL_QC:-}" in
        input) [ "$count" -eq 1 ] && exit 1 ;;
        output) [ "$count" -eq 2 ] && exit 1 ;;
    esac
    exit 0
fi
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
cat > "$TMP/bin/umi_tools" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "${STUB_UMI_LOG:?}"
if [ "${1:-}" = "extract" ]; then
    out1=""; out2=""
    prev=""
    for a in "$@"; do
        [ "$prev" = "-S" ] && out1="$a"
        [ "$prev" = "--read2-out" ] && out2="$a"
        case "$a" in --read2-out=*) out2="${a#--read2-out=}" ;; esac
        prev="$a"
    done
    [ -n "${STUB_UMI_FAIL:-}" ] && { echo "stub extract failure" >&2; exit 1; }
    [ -n "$out1" ] && printf '@r1\nACGT\n+\nIIII\n' | gzip -c > "$out1"
    [ -n "$out2" ] && printf '@r2\nACGT\n+\nIIII\n' | gzip -c > "$out2"
    echo "extract log"
    exit 0
fi
out=""; log=""
prev=""
for a in "$@"; do
    [ "$prev" = "-S" ] && out="$a"
    [ "$prev" = "-L" ] && log="$a"
    prev="$a"
done
[ -n "${STUB_UMI_FAIL:-}" ] && { echo "stub dedup failure" >&2; exit 1; }
[ -n "$out" ] && printf 'bam\n' > "$out"
[ -n "$log" ] && printf 'log\n' > "$log"
STUB
chmod +x "$TMP/bin/umi_tools"
cat > "$TMP/bin/umicollapse" <<'STUB'
#!/usr/bin/env bash
exit 0
STUB
chmod +x "$TMP/bin/umicollapse"
mkdir -p "$TMP/share/umicollapse-1.1.0-1"
printf 'jar\n' > "$TMP/share/umicollapse-1.1.0-1/umicollapse.jar"
cat > "$TMP/bin/java" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "${STUB_JAVA_LOG:?}"
out=""
prev=""
for a in "$@"; do
    [ "$prev" = "-o" ] && out="$a"
    prev="$a"
done
[ -n "${STUB_JAVA_FAIL:-}" ] && { echo "stub java failure" >&2; exit 1; }
[ -n "$out" ] && printf 'bam\n' > "$out"
echo "umicollapse log"
STUB
chmod +x "$TMP/bin/java"

# umi_tools dedup: adjacency + ':' separator, genome and transcriptome.
dry_json "$TMP/umi_tools.json" with_umi=true umi_dedup_tool=umitools \
    umitools_grouping_method=adjacency umitools_umi_separator=:
cmd_for "$TMP/umi_tools.json" "alignment::bam_dedup_genome_umitools_samples_S1" "$TMP/umi_genome.sh"
cmd_for "$TMP/umi_tools.json" "quantification::bam_dedup_transcriptome_umitools_samples_S1" "$TMP/umi_transcriptome.sh"
for kind in genome transcriptome; do
    W="$TMP/umi_${kind}_work"
    mkdir -p "$W/results/star_salmon" "$W/logs/trim_gate" "$W/logs/mapped_gate"
    printf '1\n' > "$W/logs/trim_gate/S1.pass"
    printf '1\n' > "$W/logs/mapped_gate/S1.pass"
    if [ "$kind" = genome ]; then
        printf 'bam\n' > "$W/results/star_salmon/S1.sorted.bam"
        printf 'bai\n' > "$W/results/star_salmon/S1.sorted.bam.bai"
    else
        printf 'bam\n' > "$W/results/star_salmon/S1.transcriptome.sorted.bam"
    fi
    export STUB_UMI_LOG="$TMP/umi_${kind}.log"; : > "$STUB_UMI_LOG"
    ( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/umi_${kind}.sh" ) > "$W/run.log" 2>&1 \
        || { cat "$W/run.log" >&2; fail "umi_tools $kind shell failed"; }
    grep -F -q -- '--method=adjacency' "$STUB_UMI_LOG" || fail "umi_tools $kind ignored grouping method"
    grep -F -q -- '--umi-separator=:' "$STUB_UMI_LOG" || fail "umi_tools $kind ignored separator"
    grep -F -q -- '--paired' "$STUB_UMI_LOG" || fail "umi_tools $kind lost --paired"
    if [ "$kind" = genome ]; then
        test -s "$W/results/star_salmon/S1.markdup.sorted.bam" || fail "genome umitools BAM not published"
        test -s "$W/results/star_salmon/umitools/genomic_dedup_log/S1.umi_dedup.sorted.log" || fail "genome umitools log not published"
        # Rerun replaces stale declared outputs.
        printf 'STALE\n' > "$W/results/star_salmon/S1.markdup.sorted.bam"
        printf 'STALE\n' > "$W/results/star_salmon/umitools/genomic_dedup_log/S1.umi_dedup.sorted.log"
        ( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/umi_genome.sh" ) > "$W/rerun.log" 2>&1 \
            || { cat "$W/rerun.log" >&2; fail "umi_tools genome rerun failed"; }
        ! grep -F -q 'STALE' "$W/results/star_salmon/S1.markdup.sorted.bam" || fail "stale genome dedup BAM survived rerun"
        ! grep -F -q 'STALE' "$W/results/star_salmon/umitools/genomic_dedup_log/S1.umi_dedup.sorted.log" || fail "stale genome dedup log survived rerun"
        # Tool failure fails closed, clears stale declared outputs before
        # running, and publishes nothing (non-vacuous stale-clear check).
        printf 'STALE\n' > "$W/results/star_salmon/S1.markdup.sorted.bam"
        printf 'STALE\n' > "$W/results/star_salmon/umitools/genomic_dedup_log/S1.umi_dedup.sorted.log"
        set +e
        ( cd "$W" && PATH="$TMP/bin:$PATH" STUB_UMI_FAIL=1 bash "$TMP/umi_genome.sh" ) > "$W/fail.log" 2>&1
        rc=$?
        set -e
        [ "$rc" -ne 0 ] || fail "failing umi_tools stub unexpectedly succeeded"
        grep -F -q 'stub dedup failure' "$W/fail.log" || fail "umi_tools failure not propagated"
        [ ! -e "$W/results/star_salmon/S1.markdup.sorted.bam" ] || fail "failing genome umi_tools left stale BAM"
        [ ! -e "$W/results/star_salmon/umitools/genomic_dedup_log/S1.umi_dedup.sorted.log" ] || fail "failing genome umi_tools left stale log"
        # Missing gate marker fails closed before running the tool.
        rm "$W/logs/mapped_gate/S1.pass"
        set +e
        ( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/umi_genome.sh" ) > "$W/nomarker.log" 2>&1
        rc=$?
        set -e
        [ "$rc" -ne 0 ] || fail "genome umitools without mapped marker unexpectedly succeeded"
        grep -F -q 'mapped-read gate marker missing' "$W/nomarker.log" || fail "missing mapped marker guard message missing"
    else
        test -s "$W/results/star_salmon/S1.umi_dedup.transcriptome.sorted.bam" || fail "transcriptome umitools BAM not published"
        test -s "$W/results/star_salmon/umitools/transcriptomic_dedup_log/S1.umi_dedup.transcriptome.sorted.log" || fail "transcriptome umitools log not published"
        [ ! -e "$W/results/star_salmon/S1.transcriptome.sorted.bam.bai" ] || fail "transcriptome umitools wrote undeclared BAI beside input"
        # Rerun replaces stale declared outputs.
        printf 'STALE\n' > "$W/results/star_salmon/S1.umi_dedup.transcriptome.sorted.bam"
        printf 'STALE\n' > "$W/results/star_salmon/umitools/transcriptomic_dedup_log/S1.umi_dedup.transcriptome.sorted.log"
        ( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/umi_transcriptome.sh" ) > "$W/rerun.log" 2>&1 \
            || { cat "$W/rerun.log" >&2; fail "umi_tools transcriptome rerun failed"; }
        ! grep -F -q 'STALE' "$W/results/star_salmon/S1.umi_dedup.transcriptome.sorted.bam" || fail "stale transcriptome dedup BAM survived rerun"
        ! grep -F -q 'STALE' "$W/results/star_salmon/umitools/transcriptomic_dedup_log/S1.umi_dedup.transcriptome.sorted.log" || fail "stale transcriptome dedup log survived rerun"
        # Tool failure clears stale declared outputs and publishes nothing.
        printf 'STALE\n' > "$W/results/star_salmon/S1.umi_dedup.transcriptome.sorted.bam"
        printf 'STALE\n' > "$W/results/star_salmon/umitools/transcriptomic_dedup_log/S1.umi_dedup.transcriptome.sorted.log"
        set +e
        ( cd "$W" && PATH="$TMP/bin:$PATH" STUB_UMI_FAIL=1 bash "$TMP/umi_transcriptome.sh" ) > "$W/fail.log" 2>&1
        rc=$?
        set -e
        [ "$rc" -ne 0 ] || fail "failing transcriptome umi_tools stub unexpectedly succeeded"
        grep -F -q 'stub dedup failure' "$W/fail.log" || fail "transcriptome umi_tools failure not propagated"
        [ ! -e "$W/results/star_salmon/S1.umi_dedup.transcriptome.sorted.bam" ] || fail "failing transcriptome umi_tools left stale BAM"
        [ ! -e "$W/results/star_salmon/umitools/transcriptomic_dedup_log/S1.umi_dedup.transcriptome.sorted.log" ] || fail "failing transcriptome umi_tools left stale log"
    fi
done
# umicollapse: cluster -> cc + ':' separator.
dry_json "$TMP/umi_collapse.json" with_umi=true umi_dedup_tool=umicollapse \
    umitools_grouping_method=cluster umitools_umi_separator=:
cmd_for "$TMP/umi_collapse.json" "alignment::bam_dedup_genome_umicollapse_samples_S1" "$TMP/umi_collapse.sh"
W="$TMP/umi_collapse_work"
mkdir -p "$W/results/star_salmon" "$W/logs/trim_gate" "$W/logs/mapped_gate"
printf '1\n' > "$W/logs/trim_gate/S1.pass"
printf '1\n' > "$W/logs/mapped_gate/S1.pass"
printf 'bam\n' > "$W/results/star_salmon/S1.sorted.bam"
printf 'bai\n' > "$W/results/star_salmon/S1.sorted.bam.bai"
export STUB_JAVA_LOG="$TMP/java.log"; : > "$STUB_JAVA_LOG"
( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/umi_collapse.sh" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "umicollapse shell failed"; }
grep -F -q -- '--algo cc' "$STUB_JAVA_LOG" || fail "umicollapse ignored grouping method mapping"
grep -F -q -- '--umi-sep=:' "$STUB_JAVA_LOG" || fail "umicollapse ignored separator"
test -s "$W/results/star_salmon/S1.markdup.sorted.bam" || fail "umicollapse genome BAM not published"
test -s "$W/results/star_salmon/umicollapse/genomic_dedup_log/S1.umi_dedup.sorted_UMICollapse.log" || fail "umicollapse genome log not published"
# Rerun replaces stale declared outputs.
printf 'STALE\n' > "$W/results/star_salmon/S1.markdup.sorted.bam"
printf 'STALE\n' > "$W/results/star_salmon/umicollapse/genomic_dedup_log/S1.umi_dedup.sorted_UMICollapse.log"
( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/umi_collapse.sh" ) > "$W/rerun.log" 2>&1 \
    || { cat "$W/rerun.log" >&2; fail "genome umicollapse rerun failed"; }
! grep -F -q 'STALE' "$W/results/star_salmon/S1.markdup.sorted.bam" || fail "stale genome umicollapse BAM survived rerun"
! grep -F -q 'STALE' "$W/results/star_salmon/umicollapse/genomic_dedup_log/S1.umi_dedup.sorted_UMICollapse.log" || fail "stale genome umicollapse log survived rerun"
# Tool failure clears stale declared outputs and publishes nothing.
printf 'STALE\n' > "$W/results/star_salmon/S1.markdup.sorted.bam"
printf 'STALE\n' > "$W/results/star_salmon/umicollapse/genomic_dedup_log/S1.umi_dedup.sorted_UMICollapse.log"
set +e
( cd "$W" && PATH="$TMP/bin:$PATH" STUB_JAVA_FAIL=1 bash "$TMP/umi_collapse.sh" ) > "$W/fail.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "failing genome umicollapse stub unexpectedly succeeded"
grep -F -q 'stub java failure' "$W/fail.log" || fail "genome umicollapse failure not propagated"
[ ! -e "$W/results/star_salmon/S1.markdup.sorted.bam" ] || fail "failing genome umicollapse left stale BAM"
[ ! -e "$W/results/star_salmon/umicollapse/genomic_dedup_log/S1.umi_dedup.sorted_UMICollapse.log" ] || fail "failing genome umicollapse left stale log"
# Transcriptome umicollapse: scratch-indexed transcriptome BAM, no BAI beside input.
cmd_for "$TMP/umi_collapse.json" "quantification::bam_dedup_transcriptome_umicollapse_samples_S1" "$TMP/umi_collapse_tx.sh"
W="$TMP/umi_collapse_tx_work"
mkdir -p "$W/results/star_salmon" "$W/logs/trim_gate" "$W/logs/mapped_gate"
printf '1\n' > "$W/logs/trim_gate/S1.pass"
printf '1\n' > "$W/logs/mapped_gate/S1.pass"
printf 'bam\n' > "$W/results/star_salmon/S1.transcriptome.sorted.bam"
export STUB_JAVA_LOG="$TMP/java_tx.log"; : > "$STUB_JAVA_LOG"
( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/umi_collapse_tx.sh" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "transcriptome umicollapse shell failed"; }
grep -F -q -- '--algo cc' "$STUB_JAVA_LOG" || fail "transcriptome umicollapse ignored grouping method mapping"
grep -F -q -- '--umi-sep=:' "$STUB_JAVA_LOG" || fail "transcriptome umicollapse ignored separator"
test -s "$W/results/star_salmon/S1.umi_dedup.transcriptome.sorted.bam" || fail "transcriptome umicollapse BAM not published"
test -s "$W/results/star_salmon/umicollapse/transcriptomic_dedup_log/S1.umi_dedup.transcriptome.sorted_UMICollapse.log" || fail "transcriptome umicollapse log not published"
[ ! -e "$W/results/star_salmon/S1.transcriptome.sorted.bam.bai" ] || fail "transcriptome umicollapse wrote undeclared BAI beside input"
# Rerun replaces stale declared outputs.
printf 'STALE\n' > "$W/results/star_salmon/S1.umi_dedup.transcriptome.sorted.bam"
printf 'STALE\n' > "$W/results/star_salmon/umicollapse/transcriptomic_dedup_log/S1.umi_dedup.transcriptome.sorted_UMICollapse.log"
( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/umi_collapse_tx.sh" ) > "$W/rerun.log" 2>&1 \
    || { cat "$W/rerun.log" >&2; fail "transcriptome umicollapse rerun failed"; }
! grep -F -q 'STALE' "$W/results/star_salmon/S1.umi_dedup.transcriptome.sorted.bam" || fail "stale transcriptome umicollapse BAM survived rerun"
! grep -F -q 'STALE' "$W/results/star_salmon/umicollapse/transcriptomic_dedup_log/S1.umi_dedup.transcriptome.sorted_UMICollapse.log" || fail "stale transcriptome umicollapse log survived rerun"
# Tool failure clears stale declared outputs and publishes nothing.
printf 'STALE\n' > "$W/results/star_salmon/S1.umi_dedup.transcriptome.sorted.bam"
printf 'STALE\n' > "$W/results/star_salmon/umicollapse/transcriptomic_dedup_log/S1.umi_dedup.transcriptome.sorted_UMICollapse.log"
set +e
( cd "$W" && PATH="$TMP/bin:$PATH" STUB_JAVA_FAIL=1 bash "$TMP/umi_collapse_tx.sh" ) > "$W/fail.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "failing transcriptome umicollapse stub unexpectedly succeeded"
grep -F -q 'stub java failure' "$W/fail.log" || fail "transcriptome umicollapse failure not propagated"
[ ! -e "$W/results/star_salmon/S1.umi_dedup.transcriptome.sorted.bam" ] || fail "failing transcriptome umicollapse left stale BAM"
[ ! -e "$W/results/star_salmon/umicollapse/transcriptomic_dedup_log/S1.umi_dedup.transcriptome.sorted_UMICollapse.log" ] || fail "failing transcriptome umicollapse left stale log"
# umi_discard_read=1 fails closed before running umi_tools.
dry_json "$TMP/umi_discard.json" with_umi=true umi_discard_read=1
cmd_for "$TMP/umi_discard.json" "fastq_qc::umitools_extract_umis_samples_S1" "$TMP/umi_extract.sh"
W="$TMP/umi_discard_work"; mkdir -p "$W/results/read_merging"
printf 'r1\n' > "$W/results/read_merging/S1_1.merged.fastq.gz"
printf 'r2\n' > "$W/results/read_merging/S1_2.merged.fastq.gz"
set +e
( cd "$W" && bash "$TMP/umi_extract.sh" ) > "$W/run.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "umi_discard_read=1 unexpectedly succeeded"
grep -F -q 'umi_discard_read=1' "$W/run.log" || fail "umi_discard_read guard message missing"
# Extract argv: default extract-method=string plus explicit non-default
# --extract-method / --umi-separator pass-through, rerun overwrite, gzip
# validation, and failure injection.
dry_json "$TMP/umi_extract_default.json" with_umi=true
cmd_for "$TMP/umi_extract_default.json" "fastq_qc::umitools_extract_umis_samples_S1" "$TMP/umi_extract_default.sh"
dry_json "$TMP/umi_extract_knobs.json" with_umi=true \
    umitools_extract_method=regex umitools_umi_separator=:
cmd_for "$TMP/umi_extract_knobs.json" "fastq_qc::umitools_extract_umis_samples_S1" "$TMP/umi_extract_knobs.sh"
for spec in "default:$TMP/umi_extract_default.sh:--extract-method=string" \
            "knobs:$TMP/umi_extract_knobs.sh:--extract-method=regex"; do
    label="${spec%%:*}"; rest="${spec#*:}"; script="${rest%%:*}"; expect="${rest#*:}"
    W="$TMP/umi_extract_${label}_work"
    mkdir -p "$W/results/read_merging"
    printf 'r1\n' > "$W/results/read_merging/S1_1.merged.fastq.gz"
    printf 'r2\n' > "$W/results/read_merging/S1_2.merged.fastq.gz"
    export STUB_UMI_LOG="$TMP/umi_extract_${label}.log"; : > "$STUB_UMI_LOG"
    ( cd "$W" && PATH="$TMP/bin:$PATH" bash "$script" ) > "$W/run.log" 2>&1 \
        || { cat "$W/run.log" >&2; fail "umitools extract $label shell failed"; }
    grep -F -q -- "$expect" "$STUB_UMI_LOG" || fail "umitools extract $label missing $expect"
    grep -F -q -- '--bc-pattern NNNNNN' "$STUB_UMI_LOG" || fail "umitools extract $label lost --bc-pattern"
    gzip -t "$W/results/umitools/S1.umi_extract_1.fastq.gz" || fail "extract $label R1 not valid gzip"
    gzip -t "$W/results/umitools/S1.umi_extract_2.fastq.gz" || fail "extract $label R2 not valid gzip"
    test -s "$W/results/umitools/S1.umi_extract.log" || fail "extract $label log missing"
    if [ "$label" = knobs ]; then
        grep -F -q -- '--umi-separator=:' "$STUB_UMI_LOG" || fail "umitools extract ignored umi separator"
    fi
done
# Extract rerun clears stale outputs and replaces them.
W="$TMP/umi_extract_knobs_work"
printf 'STALE\n' > "$W/results/umitools/S1.umi_extract_1.fastq.gz"
printf 'STALE\n' > "$W/results/umitools/S1.umi_extract.log"
( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/umi_extract_knobs.sh" ) > "$W/rerun.log" 2>&1 \
    || { cat "$W/rerun.log" >&2; fail "umitools extract rerun failed"; }
! grep -F -q 'STALE' "$W/results/umitools/S1.umi_extract_1.fastq.gz" || fail "extract stale R1 survived rerun"
! grep -F -q 'STALE' "$W/results/umitools/S1.umi_extract.log" || fail "extract stale log survived rerun"
gzip -t "$W/results/umitools/S1.umi_extract_1.fastq.gz" || fail "extract rerun R1 not valid gzip"
# Extract failure: stub produces invalid gzip -> fail closed, no stale publish.
W="$TMP/umi_extract_fail_work"
mkdir -p "$W/results/read_merging"
printf 'r1\n' > "$W/results/read_merging/S1_1.merged.fastq.gz"
printf 'r2\n' > "$W/results/read_merging/S1_2.merged.fastq.gz"
python3 - "$TMP/bin/umi_tools" "$TMP/bin/umi_tools_badgzip" <<'PY'
import pathlib, sys
t = pathlib.Path(sys.argv[1]).read_text()
t = t.replace("| gzip -c > \"$out1\"", "> \"$out1\"")
assert "> \"$out1\"" in t and "gzip -c" not in t.split("extract")[1].split("exit 0")[0]
pathlib.Path(sys.argv[2]).write_text(t)
PY
chmod +x "$TMP/bin/umi_tools_badgzip"
mkdir -p "$TMP/bin_badgzip"; cp "$TMP/bin/umi_tools_badgzip" "$TMP/bin_badgzip/umi_tools"; chmod +x "$TMP/bin_badgzip/umi_tools"
set +e
( cd "$W" && PATH="$TMP/bin_badgzip:$PATH" bash "$TMP/umi_extract_knobs.sh" ) > "$W/fail.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "extract invalid gzip unexpectedly succeeded"
grep -F -q 'invalid gzip FASTQ' "$W/fail.log" || fail "extract gzip validation message missing"
[ ! -e "$W/results/umitools/S1.umi_extract_1.fastq.gz" ] || fail "invalid gzip output was published"
# quickcheck failure injection for all four hardened shells: input BAM failure
# aborts before running the dedup tool, and deduplicated BAM failure aborts
# before publishing the declared output (clearing stale declared outputs).
for spec in \
    "genome_umitools:$TMP/umi_genome.sh:genome:star_salmon/S1.sorted.bam:star_salmon/S1.markdup.sorted.bam" \
    "transcriptome_umitools:$TMP/umi_transcriptome.sh:tx:star_salmon/S1.transcriptome.sorted.bam:star_salmon/S1.umi_dedup.transcriptome.sorted.bam" \
    "genome_umicollapse:$TMP/umi_collapse.sh:genome:star_salmon/S1.sorted.bam:star_salmon/S1.markdup.sorted.bam" \
    "transcriptome_umicollapse:$TMP/umi_collapse_tx.sh:tx:star_salmon/S1.transcriptome.sorted.bam:star_salmon/S1.umi_dedup.transcriptome.sorted.bam"; do
    label=${spec%%:*}; rest=${spec#*:}
    script=${rest%%:*}; rest=${rest#*:}
    kind=${rest%%:*}; rest=${rest#*:}
    input_rel=${rest%%:*}; out_rel=${rest#*:}
    for qc_mode in input output; do
        W="$TMP/umi_qc_${label}_${qc_mode}"
        mkdir -p "$W/results/star_salmon" "$W/logs/trim_gate" "$W/logs/mapped_gate"
        printf '1\n' > "$W/logs/trim_gate/S1.pass"
        printf '1\n' > "$W/logs/mapped_gate/S1.pass"
        printf 'bam\n' > "$W/results/$input_rel"
        if [ "$kind" = genome ]; then
            printf 'bai\n' > "$W/results/star_salmon/S1.sorted.bam.bai"
        fi
        if [ "$qc_mode" = output ]; then
            printf 'STALE\n' > "$W/results/$out_rel"
        fi
        export STUB_UMI_LOG="$W/umi.log"; : > "$STUB_UMI_LOG"
        export STUB_JAVA_LOG="$W/java.log"; : > "$STUB_JAVA_LOG"
        set +e
        ( cd "$W" && PATH="$TMP/bin:$PATH" STUB_SAMTOOLS_FAIL_QC="$qc_mode" \
            STUB_SAMTOOLS_QC_COUNT="$W/qc.count" bash "$script" ) > "$W/run.log" 2>&1
        rc=$?
        set -e
        [ "$rc" -ne 0 ] || fail "$label $qc_mode quickcheck failure unexpectedly succeeded"
        if [ "$qc_mode" = input ]; then
            grep -F -q 'input BAM failed samtools quickcheck' "$W/run.log" \
                || fail "$label input quickcheck failure message missing"
            [ ! -s "$STUB_UMI_LOG" ] || fail "$label umi_tools ran despite input quickcheck failure"
            [ ! -s "$STUB_JAVA_LOG" ] || fail "$label java ran despite input quickcheck failure"
        else
            grep -F -q 'deduplicated BAM failed samtools quickcheck' "$W/run.log" \
                || fail "$label output quickcheck failure message missing"
            [ ! -e "$W/results/$out_rel" ] \
                || fail "$label quickcheck output failure left stale/published BAM"
        fi
        if [ "$kind" = tx ]; then
            [ ! -e "$W/results/star_salmon/S1.transcriptome.sorted.bam.bai" ] \
                || fail "$label wrote undeclared BAI beside transcriptome input"
        fi
    done
done
echo "  UMI grouping/separator knobs honored (umitools + umicollapse, genome + transcriptome); stale-clear rerun/failure for all four shells; extract flags/rerun/failure; quickcheck failure injection all four shells; umi_discard_read fail-closed PASS"
fi

# ---------------------------------------------------------------------------
if want_section 3; then
# 3. Contaminant screening: skip_qc gate + input-mode guard
# ---------------------------------------------------------------------------
dry_json "$TMP/contam_on.json" contaminant_screening=kraken2 kraken_db=test/fixtures/db
dry_json "$TMP/contam_skipqc.json" contaminant_screening=kraken2 kraken_db=test/fixtures/db skip_qc=true
python3 - "$TMP/contam_on.json" "$TMP/contam_skipqc.json" <<'PY'
import json, sys
on = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
off = {p["name"]: p for p in json.load(open(sys.argv[2]))["plan"]}
assert on["contaminant::kraken2_samples_S1"]["status"] == "run"
k = off.get("contaminant::kraken2_samples_S1")
assert k is None or k["status"] != "run", "kraken2 ran under skip_qc=true"
PY
dry_json "$TMP/contam_unmapped.json" contaminant_screening=kraken2 kraken_db=test/fixtures/db contaminant_screening_input=unmapped
cmd_for "$TMP/contam_unmapped.json" "contaminant::kraken2_samples_S1" "$TMP/kraken_bad.sh"
W="$TMP/contam_bad_work"; mkdir -p "$W"
set +e
( cd "$W" && bash "$TMP/kraken_bad.sh" ) > "$W/run.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "contaminant_screening_input=unmapped unexpectedly succeeded"
grep -F -q "only 'trimmed' is wired" "$W/run.log" || fail "contaminant input guard message missing"
# trimmed mode executes against a stubbed kraken2 and publishes the report.
cat > "$TMP/bin/kraken2" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$@" > kraken2.args
rep=""; prev=""; paired=0
for a in "$@"; do
    [ "$prev" = "--report" ] && rep="$a"
    [ "$a" = "--paired" ] && paired=1
    prev="$a"
done
[ "$paired" -eq 1 ] || { echo "kraken2 stub: --paired missing on paired FASTQ inputs" >&2; exit 1; }
[ -n "$rep" ] && printf 'report\n' > "$rep"
STUB
chmod +x "$TMP/bin/kraken2"
dry_json "$TMP/contam_trimmed.json" contaminant_screening=kraken2 kraken_db=test/fixtures/db
cmd_for "$TMP/contam_trimmed.json" "contaminant::kraken2_samples_S1" "$TMP/kraken_ok.sh"
W="$TMP/contam_ok_work"; mkdir -p "$W"
( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/kraken_ok.sh" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "kraken2 trimmed shell failed"; }
test -s "$W/results/contaminant_screening/kraken2/S1.kraken2.report.txt" || fail "kraken2 report not published"
grep -Fxq -- '--paired' "$W/kraken2.args" || fail "kraken2 invocation missing --paired"
[ "$(tail -n 2 "$W/kraken2.args" | head -n 1)" = "results/trimgalore/S1_trimmed_1_val_1.fq.gz" ] \
    || fail "kraken2 R1 input is not the trimmed paired read"
[ "$(tail -n 2 "$W/kraken2.args" | tail -n 1)" = "results/trimgalore/S1_trimmed_2_val_2.fq.gz" ] \
    || fail "kraken2 R2 input is not the trimmed paired read"
echo "  contaminant skip_qc gate + input-mode guard + paired trimmed execution PASS"
fi

# ---------------------------------------------------------------------------
if want_section 4; then
# 4. gtf_group_features / gtf_extra_attributes reach tx2gene.py
# ---------------------------------------------------------------------------
dry_json "$TMP/gtfattrs.json" gtf_group_features=gene_name gtf_extra_attributes=gene_id
cmd_for "$TMP/gtfattrs.json" "quantification::tx2gene" "$TMP/tx2gene.sh"
grep -F -q -- '--gene-id "gene_name"' "$TMP/tx2gene.sh" || fail "gtf_group_features not passed to tx2gene"
grep -F -q -- '--gene-name "gene_id"' "$TMP/tx2gene.sh" || fail "gtf_extra_attributes not passed to tx2gene"
W="$TMP/tx2gene_work"
mkdir -p "$W/results/reference" "$W/results/star_salmon/S1" "$W/logs/trim_gate" "$W/logs/mapped_gate" "$TMP/bin_py"
printf '1\n' > "$W/logs/trim_gate/S1.pass"
printf '1\n' > "$W/logs/mapped_gate/S1.pass"
ln -sfn "$ROOT/scripts" "$W/scripts"
printf 'chr1\tsrc\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "GN1"; transcript_id "T1";\n' \
    > "$W/results/reference/gtf.processed.gtf"
printf 'Name\tLength\tEffectiveLength\tTPM\tNumReads\nT1\t100\t90\t10\t5\n' \
    > "$W/results/star_salmon/S1/quant.sf"
ln -sfn "$(command -v python3)" "$TMP/bin_py/python"
( cd "$W" && PATH="$TMP/bin_py:$PATH" bash "$TMP/tx2gene.sh" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "tx2gene shell failed"; }
head -1 "$W/results/star_salmon/salmon.merged.tx2gene.tsv" | grep -F -q $'transcript_id\tgene_name\tgene_id' \
    || fail "tx2gene output header did not use configured attributes"
grep -F -q $'T1\tGN1\tG1' "$W/results/star_salmon/salmon.merged.tx2gene.tsv" \
    || fail "tx2gene mapping values wrong for configured attributes"
echo "  gtf_group_features / gtf_extra_attributes wired through tx2gene PASS"

# tx2gene_rsem uses private scratch (no fixed cwd qfirst), clears stale
# outputs, and fails closed when the first sample's isoforms.results is absent.
dry_json "$TMP/rsem_tx2gene.json" aligner=star_rsem
cmd_for "$TMP/rsem_tx2gene.json" "quantification::tx2gene_rsem" "$TMP/tx2gene_rsem.sh"
W="$TMP/tx2gene_rsem_work"
mkdir -p "$W/results/reference" "$W/results/star_rsem" "$W/qfirst" "$W/logs/trim_gate" "$W/logs/mapped_gate" "$TMP/bin_py"
printf '1\n' > "$W/logs/trim_gate/S1.pass"
printf '1\n' > "$W/logs/mapped_gate/S1.pass"
ln -sfn "$ROOT/scripts" "$W/scripts"
ln -sfn "$(command -v python3)" "$TMP/bin_py/python"
printf 'chr1\tsrc\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "GN1"; transcript_id "T1";\n' \
    > "$W/results/reference/gtf.processed.gtf"
printf 'transcript_id\tgene_id\tlength\tTPM\tFPKM\nT1\tG1\t100\t10\t5\n' \
    > "$W/results/star_rsem/S1.isoforms.results"
printf 'stale qfirst file\n' > "$W/qfirst/OLD.isoforms.results"
printf 'STALE OUTPUT\n' > "$W/results/star_rsem/rsem.merged.tx2gene.tsv"
( cd "$W" && PATH="$TMP/bin_py:$PATH" bash "$TMP/tx2gene_rsem.sh" ) > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "tx2gene_rsem shell failed"; }
[ -s "$W/qfirst/OLD.isoforms.results" ] || fail "tx2gene_rsem modified pre-existing qfirst"
grep -F -q 'stale qfirst file' "$W/qfirst/OLD.isoforms.results" || fail "tx2gene_rsem changed pre-existing qfirst content"
[ ! -e "$W/qfirst/S1.isoforms.results" ] || fail "tx2gene_rsem wrote into fixed cwd qfirst"
[ ! -e "$W/qfirst/tx2gene.tsv" ] || fail "tx2gene_rsem wrote scratch into fixed cwd qfirst"
head -1 "$W/results/star_rsem/rsem.merged.tx2gene.tsv" | grep -F -q $'transcript_id\tgene_id\tgene_name' \
    || fail "tx2gene_rsem header wrong"
grep -F -q $'T1\tG1\tGN1' "$W/results/star_rsem/rsem.merged.tx2gene.tsv" \
    || fail "tx2gene_rsem mapping value wrong"
[ "$(wc -l < "$W/results/star_rsem/rsem.merged.tx2gene.tsv")" -eq 2 ] || fail "tx2gene_rsem output row count wrong"
if grep -F -q 'STALE OUTPUT' "$W/results/star_rsem/rsem.merged.tx2gene.tsv"; then
    fail "tx2gene_rsem stale output survived rerun"
fi
# Missing first-sample input fails closed and removes stale output.
rm "$W/results/star_rsem/S1.isoforms.results"
printf 'STALE OUTPUT 2\n' > "$W/results/star_rsem/rsem.merged.tx2gene.tsv"
set +e
( cd "$W" && PATH="$TMP/bin_py:$PATH" bash "$TMP/tx2gene_rsem.sh" ) > "$W/missing.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "tx2gene_rsem with missing isoforms.results unexpectedly succeeded"
grep -F -q 'no sample passed' "$W/missing.log" || fail "tx2gene_rsem fail-closed message missing"
grep -F -q 'isoforms.results' "$W/missing.log" || fail "tx2gene_rsem fail-closed message does not name isoforms.results"
[ ! -e "$W/results/star_rsem/rsem.merged.tx2gene.tsv" ] || fail "tx2gene_rsem did not clear stale output on failed input"
echo "  tx2gene_rsem private scratch + stale cleanup + missing-input fail-closed PASS"

# User-supplied single-file kallisto index and directory salmon index stage correctly.
printf 'kidx\n' > "$TMP/user_kallisto.idx"
dry_json "$TMP/kidx.json" pseudo_aligner=kallisto kallisto_index="$TMP/user_kallisto.idx"
cmd_for "$TMP/kidx.json" "quantification::kallisto_index" "$TMP/kidx.sh"
W="$TMP/kidx_work"; mkdir -p "$W"; ln -sfn "$ROOT/scripts" "$W/scripts"
( cd "$W" && bash "$TMP/kidx.sh" ) > "$W/run.log" 2>&1 || { cat "$W/run.log" >&2; fail "kallisto_index user-file shell failed"; }
[ "$(readlink "$W/results/reference/kallisto")" = "$TMP/user_kallisto.idx" ] || fail "kallisto user index not symlinked"
mkdir -p "$TMP/user_salmon_idx" && printf 'sal\n' > "$TMP/user_salmon_idx/info.json"
dry_json "$TMP/sidx.json" pseudo_aligner=salmon salmon_index="$TMP/user_salmon_idx"
cmd_for "$TMP/sidx.json" "quantification::salmon_index" "$TMP/sidx.sh"
W="$TMP/sidx_work"; mkdir -p "$W"; ln -sfn "$ROOT/scripts" "$W/scripts"
( cd "$W" && bash "$TMP/sidx.sh" ) > "$W/run.log" 2>&1 || { cat "$W/run.log" >&2; fail "salmon_index user-dir shell failed"; }
[ "$(readlink "$W/results/reference/salmon_index")" = "$TMP/user_salmon_idx" ] || fail "salmon user index not symlinked"
echo "  user-supplied kallisto file + salmon directory index staging PASS"
fi

# ---------------------------------------------------------------------------
if want_section 5; then
# 5. HISAT2 strand block: no duplicate, FR/RF from [workflow] metadata_file
# ---------------------------------------------------------------------------
V="$TMP/hisat_variant"
mkdir -p "$V"
cp -R "$ROOT/modules" "$V/modules"; cp -R "$ROOT/scripts" "$V/scripts"
cp -R "$ROOT/envs" "$V/envs"; cp -R "$ROOT/assets" "$V/assets"
mkdir -p "$V/test"; cp -R "$ROOT/test/fixtures" "$V/test/fixtures"
printf 'sample\tstrandedness\nS1\tforward\nS2\treverse\n' > "$V/meta.tsv"
sed 's|^version = "1.0.0"$|version = "1.0.0"\nmetadata_file = "meta.tsv"|' "$ROOT/main.oxoflow" > "$V/main.oxoflow"
( cd "$V" && "$OXO" dry-run --json main.oxoflow --samples S1,S2 aligner=hisat2 > hisat.json 2>/dev/null ) \
    || fail "hisat2 metadata dry-run failed"
python3 - "$V/hisat.json" <<'PY'
import json, sys
plan = {p["name"]: p for p in json.load(open(sys.argv[1]))["plan"]}
c1 = plan["alignment::hisat2_align_samples_S1"]["command"]
c2 = plan["alignment::hisat2_align_samples_S2"]["command"]
assert c1.count('STRANDEDNESS="forward"') == 1, "duplicate/absent forward strand block"
assert c2.count('STRANDEDNESS="reverse"') == 1, "duplicate/absent reverse strand block"
assert "STRAND=\"--rna-strandness FR\"" in c1
assert "STRAND=\"--rna-strandness RF\"" in c2
PY
cat > "$TMP/bin/hisat2" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "${STUB_HISAT2_LOG:?}"
sum=""; prev=""
for a in "$@"; do [ "$prev" = "--summary-file" ] && sum="$a"; prev="$a"; done
[ -n "$sum" ] && printf 'Overall alignment rate: 90.0%%\n' > "$sum"
printf 'BAM\n'
STUB
chmod +x "$TMP/bin/hisat2"
for s in S1 S2; do
    cmd_for "$V/hisat.json" "alignment::hisat2_align_samples_$s" "$TMP/hisat_$s.sh"
    W="$TMP/hisat_work_$s"
    mkdir -p "$W/results/reference/hisat2_index" "$W/results/trimgalore" "$W/results/hisat2/log"
    printf 'idx\n' > "$W/results/reference/hisat2_index/genes.1.ht2"
    printf 'ss\n' > "$W/results/reference/genes.splice_sites.txt"
    printf 'r1\n' > "$W/results/trimgalore/${s}_trimmed_1_val_1.fq.gz"
    printf 'r2\n' > "$W/results/trimgalore/${s}_trimmed_2_val_2.fq.gz"
    export STUB_HISAT2_LOG="$TMP/hisat_$s.log"; : > "$STUB_HISAT2_LOG"
    ( cd "$W" && PATH="$TMP/bin:$PATH" bash "$TMP/hisat_$s.sh" ) > "$W/run.log" 2>&1 \
        || { cat "$W/run.log" >&2; fail "hisat2 shell failed for $s"; }
    test -s "$W/results/hisat2/${s}.bam" || fail "hisat2 BAM missing for $s"
    test -s "$W/results/hisat2/log/${s}.hisat2.summary.log" || fail "hisat2 summary log missing for $s"
done
grep -F -q -- '--rna-strandness FR' "$TMP/hisat_S1.log" || fail "HISAT2 S1 did not receive FR"
grep -F -q -- '--rna-strandness RF' "$TMP/hisat_S2.log" || fail "HISAT2 S2 did not receive RF"
if grep -F -q -- '--rna-strandness' "$TMP/hisat_S1.log" && grep -F -q -- ' RF' "$TMP/hisat_S1.log"; then
    fail "HISAT2 S1 received RF as well as FR"
fi
echo "  HISAT2 single strand block + executed FR/RF branches from metadata_file PASS"
fi

# ---------------------------------------------------------------------------
if want_section 6; then
# 6. MultiQC custom content parses HISAT2 fail_mapped rows
# ---------------------------------------------------------------------------
W="$TMP/mqc_custom"
mkdir -p "$W/results/hisat2/log" "$W/reads"
printf 'Overall alignment rate: 80.0%%\n' > "$W/results/hisat2/log/S1.hisat2.summary.log"
run_custom_mqc() {
    local min_mapped="$1" out="$2"
    python3 "$ROOT/scripts/multiqc_custom_content.py" \
        --out-dir "$W/results/multiqc" --aligner hisat2 --samples S1 \
        --reads-dir "$W/reads" --strandedness unstranded \
        --min-trimmed-reads 10000 --min-mapped-reads "$min_mapped" \
        --stranded-threshold 0.8 --unstranded-threshold 0.1 \
        --status-header "$ROOT/assets/multiqc/sample_status_header.txt" \
        --summary-asset "$ROOT/assets/multiqc/strand_check_summary.yaml" \
        --composition-asset "$ROOT/assets/multiqc/strand_check_composition.yaml" \
        --engine-version 0.38.0 --config aligner=hisat2 > "$out" 2>&1
}
run_custom_mqc 90 "$TMP/mqc_custom_90.log" || { cat "$TMP/mqc_custom_90.log" >&2; fail "custom content failed"; }
grep -F -q $'Sample\tHISAT2 overall alignment rate (%)' "$W/results/multiqc/fail_mapped_samples_mqc.tsv" \
    || fail "HISAT2 fail_mapped header missing aligner display name"
grep -F -q $'S1\t80.0' "$W/results/multiqc/fail_mapped_samples_mqc.tsv" || fail "HISAT2 fail_mapped row missing"
run_custom_mqc 70 "$TMP/mqc_custom_70.log" || { cat "$TMP/mqc_custom_70.log" >&2; fail "custom content failed (threshold 70)"; }
if grep -F -q $'S1\t' "$W/results/multiqc/fail_mapped_samples_mqc.tsv"; then
    fail "HISAT2 fail_mapped row present when above threshold"
fi
# Missing/malformed HISAT2 summary fails closed when alignment is expected;
# skip_alignment=true permits an absent log (no alignment was run).
for hisat2_case in missing malformed; do
    W="$TMP/mqc_hisat2_$hisat2_case"
    mkdir -p "$W/results/hisat2/log" "$W/reads"
    if [ "$hisat2_case" = malformed ]; then
        printf 'summary without an alignment rate\n' > "$W/results/hisat2/log/S1.hisat2.summary.log"
    fi
    set +e
    python3 "$ROOT/scripts/multiqc_custom_content.py" \
        --out-dir "$W/results/multiqc" --aligner hisat2 --samples S1 \
        --reads-dir "$W/reads" --strandedness unstranded \
        --min-trimmed-reads 10000 --min-mapped-reads 90 \
        --stranded-threshold 0.8 --unstranded-threshold 0.1 \
        --status-header "$ROOT/assets/multiqc/sample_status_header.txt" \
        --summary-asset "$ROOT/assets/multiqc/strand_check_summary.yaml" \
        --composition-asset "$ROOT/assets/multiqc/strand_check_composition.yaml" \
        --engine-version 0.38.0 --config aligner=hisat2 > "$W/run.log" 2>&1
    rc=$?
    set -e
    [ "$rc" -ne 0 ] || fail "HISAT2 $hisat2_case summary unexpectedly succeeded"
    if [ "$hisat2_case" = missing ]; then
        grep -F -q 'missing HISAT2 alignment summary log for S1' "$W/run.log" \
            || { cat "$W/run.log" >&2; fail "missing HISAT2 summary diagnostic missing"; }
    else
        grep -F -q "has no 'Overall alignment rate' line" "$W/run.log" \
            || { cat "$W/run.log" >&2; fail "malformed HISAT2 summary diagnostic missing"; }
    fi
    [ ! -e "$W/results/multiqc/fail_mapped_samples_mqc.tsv" ] \
        || fail "HISAT2 $hisat2_case summary failure still published fail_mapped table"
done
W="$TMP/mqc_hisat2_skip_alignment"
mkdir -p "$W/results/hisat2/log" "$W/reads"
python3 "$ROOT/scripts/multiqc_custom_content.py" \
    --out-dir "$W/results/multiqc" --aligner hisat2 --skip-alignment true --samples S1 \
    --reads-dir "$W/reads" --strandedness unstranded \
    --min-trimmed-reads 10000 --min-mapped-reads 90 \
    --stranded-threshold 0.8 --unstranded-threshold 0.1 \
    --status-header "$ROOT/assets/multiqc/sample_status_header.txt" \
    --summary-asset "$ROOT/assets/multiqc/strand_check_summary.yaml" \
    --composition-asset "$ROOT/assets/multiqc/strand_check_composition.yaml" \
    --engine-version 0.38.0 --config aligner=hisat2 > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "HISAT2 custom content rejected skip_alignment=true without a log"; }
grep -F -q $'Sample\tHISAT2 overall alignment rate (%)' "$W/results/multiqc/fail_mapped_samples_mqc.tsv" \
    || fail "HISAT2 skip_alignment header missing"
if grep -F -q $'S1\t' "$W/results/multiqc/fail_mapped_samples_mqc.tsv"; then
    fail "HISAT2 skip_alignment unexpectedly produced a sample row"
fi
# bowtie2_salmon uses its own aligner_display_name header (README row 24).
W="$TMP/mqc_bowtie2"
mkdir -p "$W/results/bowtie2_salmon/log" "$W/reads"
printf '80.0%% overall alignment rate\n' > "$W/results/bowtie2_salmon/log/S1.bowtie2.log"
python3 "$ROOT/scripts/multiqc_custom_content.py" \
    --out-dir "$W/results/multiqc" --aligner bowtie2_salmon --samples S1 \
    --reads-dir "$W/reads" --strandedness unstranded \
    --min-trimmed-reads 10000 --min-mapped-reads 90 \
    --stranded-threshold 0.8 --unstranded-threshold 0.1 \
    --status-header "$ROOT/assets/multiqc/sample_status_header.txt" \
    --summary-asset "$ROOT/assets/multiqc/strand_check_summary.yaml" \
    --composition-asset "$ROOT/assets/multiqc/strand_check_composition.yaml" \
    --engine-version 0.38.0 --config aligner=bowtie2_salmon > "$W/run.log" 2>&1 \
    || { cat "$W/run.log" >&2; fail "custom content bowtie2 failed"; }
grep -F -q $'Sample\tBowtie2 overall alignment rate (%)' "$W/results/multiqc/fail_mapped_samples_mqc.tsv" \
    || fail "bowtie2_salmon fail_mapped header missing aligner display name"
grep -F -q $'S1\t80.0' "$W/results/multiqc/fail_mapped_samples_mqc.tsv" \
    || fail "bowtie2_salmon fail_mapped row missing"
echo "  MultiQC custom content HISAT2/Bowtie2 fail_mapped numeric threshold + headers; HISAT2 missing/malformed fail-closed + skip_alignment branch PASS"
fi

# ---------------------------------------------------------------------------
if want_section 7; then
# 7. Fail-closed helper scripts
# ---------------------------------------------------------------------------
# mqc_features_stat.py: valid numeric rRNA percentage + nonzero on bad data.
W="$TMP/biotype"; mkdir -p "$W"
cat > "$W/fc.tsv" <<'EOF'
# Program:featureCounts
Geneid	Chr	Start	End	Strand	Length	/tmp/S1.bam
rRNA	chr1	1	100	+	100	25
protein_coding	chr1	101	200	+	100	75
EOF
python3 "$ROOT/scripts/mqc_features_stat.py" "$W/fc.tsv" "$ROOT/assets/multiqc/biotypes_header.txt" S1 "$W" > "$W/ok.log" 2>&1 \
    || fail "mqc_features_stat valid run failed"
grep -q $'\'S1\'\t25.0' "$W/S1.biotype_counts_rrna_mqc.tsv" || fail "rRNA percentage assertion failed"
printf 'Geneid\tChr\tStart\tEnd\tStrand\tLength\tcount\nrRNA\tchr1\t1\t100\t+\t100\t0\n' > "$W/zero.tsv"
head -1 "$W/fc.tsv" | cat - "$W/zero.tsv" > "$W/zero2.tsv"
set +e
python3 "$ROOT/scripts/mqc_features_stat.py" "$W/zero2.tsv" "$ROOT/assets/multiqc/biotypes_header.txt" S1 "$W" > "$W/zero.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "mqc_features_stat zero-total unexpectedly succeeded"
{ head -2 "$W/fc.tsv"; for i in $(seq 1 101); do printf 'B%s\tchr1\t1\t100\t+\t100\t1\n' "$i"; done; } > "$W/many.tsv"
set +e
python3 "$ROOT/scripts/mqc_features_stat.py" "$W/many.tsv" "$ROOT/assets/multiqc/biotypes_header.txt" S1 "$W" > "$W/many.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "mqc_features_stat >100 biotypes unexpectedly succeeded"

# gtffilter.py: valid filtering numeric + OSError fails closed.
W="$TMP/gtff"; mkdir -p "$W"
printf '>chr1\nACGTACGT\n' > "$W/genome.fa"
printf 'chr1\tsrc\texon\t1\t4\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\nchr9\tsrc\texon\t1\t4\t.\t+\t.\tgene_id "g9"; transcript_id "t9";\n' > "$W/in.gtf"
python3 "$ROOT/scripts/gtffilter.py" "$W/in.gtf" "$W/genome.fa" "$W/out.gtf" > "$W/ok.log" 2>&1 \
    || fail "gtffilter valid run failed"
[ "$(grep -c 'chr1' "$W/out.gtf")" -eq 1 ] && [ "$(grep -c 'chr9' "$W/out.gtf")" -eq 0 ] \
    || fail "gtffilter did not filter chr9"
set +e
python3 "$ROOT/scripts/gtffilter.py" "$W/in.gtf" "$W/genome.fa" "$W/no_such_dir/out.gtf" > "$W/bad.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "gtffilter OSError unexpectedly succeeded"

# gtf2bed.pl: missing input fails closed; valid input writes a BED line.
W="$TMP/gtfbed"; mkdir -p "$W"
set +e
perl "$ROOT/scripts/gtf2bed.pl" "$W/missing.gtf" "$W/out" > "$W/bad.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "gtf2bed.pl missing input unexpectedly succeeded"
printf 'chr1\tsrc\texon\t1\t4\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\nchr1\tsrc\texon\t11\t14\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n' > "$W/in.gtf"
perl "$ROOT/scripts/gtf2bed.pl" "$W/in.gtf" "$W/out" > "$W/ok.log" 2>&1 || fail "gtf2bed.pl valid run failed"
grep -q $'^chr1\t0\t14\tt1\t' "$W/out.bed" || fail "gtf2bed.pl output coordinates wrong"

# fasta2gtf.py: empty FASTA fails closed; valid FASTA creates a transgene line.
W="$TMP/f2g"; mkdir -p "$W"
: > "$W/empty.fa"
set +e
python3 "$ROOT/scripts/fasta2gtf.py" "$W/empty.fa" --biotype gene_biotype --out "$W/empty.gtf" > "$W/bad.log" 2>&1
rc=$?
set -e
[ "$rc" -ne 0 ] || fail "fasta2gtf empty FASTA unexpectedly succeeded"
printf '>ERCC1\nACGTACGT\n' > "$W/add.fa"
python3 "$ROOT/scripts/fasta2gtf.py" "$W/add.fa" --biotype gene_biotype --out "$W/add.gtf" > "$W/ok.log" 2>&1 \
    || fail "fasta2gtf valid run failed"
grep -F -q $'ERCC1\ttransgene\texon\t1\t8\t' "$W/add.gtf" || fail "fasta2gtf line wrong"
echo "  fail-closed helper scripts (biotype/gtffilter/gtf2bed/fasta2gtf) PASS"
fi

echo "  branch_checks_test PASS"
