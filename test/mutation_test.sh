#!/usr/bin/env bash
# Mutation self-tests: each mutation reintroduces an audited defect in a
# throwaway copy of the repo; the targeted executed test MUST fail.
#
# Usage: ./test/mutation_test.sh [OXO] [SHARD]
# Optional MUTATION_SHARD=K/N (or second argument K/N) runs every Nth case;
# MUTATION_JOBS=N runs N cases concurrently (each case has its own repo copy
# and temp workspace; audit_sweep mutation cases are pinned to one worker per
# case when MUTATION_JOBS>1 to avoid nested oversubscription).
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
OXO=${1:-${OXO:-oxo-flow}}
SHARD_SPEC=${2:-${MUTATION_SHARD:-}}
MUTATION_JOBS=${MUTATION_JOBS:-1}
TMP=$(mktemp -d)
trap 'for p in $(jobs -p 2>/dev/null || true); do kill "$p" 2>/dev/null || true; done; rm -rf "$TMP"' EXIT
fail() { echo "FAIL [mutation]: $*" >&2; exit 1; }

# Fail once up front if the engine is missing: every mutation case is
# expected to exit non-zero, so an unresolvable OXO would otherwise look
# like 133 caught mutations.
if ! command -v "$OXO" >/dev/null 2>&1 && [ ! -x "$OXO" ]; then
    fail "oxo-flow binary not available: $OXO"
fi

SHARD_K=1
SHARD_N=1
if [ -n "$SHARD_SPEC" ]; then
    case "$SHARD_SPEC" in
        */*) ;;
        *) fail "invalid MUTATION_SHARD '$SHARD_SPEC' (expected K/N)" ;;
    esac
    SHARD_K=${SHARD_SPEC%%/*}
    SHARD_N=${SHARD_SPEC##*/}
    case "$SHARD_K$SHARD_N" in
        ''|*[!0-9]*) fail "invalid MUTATION_SHARD '$SHARD_SPEC' (expected positive integers K/N)" ;;
    esac
    [ "$SHARD_N" -ge 1 ] && [ "$SHARD_K" -ge 1 ] && [ "$SHARD_K" -le "$SHARD_N" ] \
        || fail "invalid MUTATION_SHARD '$SHARD_SPEC' (need 1 <= K <= N)"
fi
[ "$MUTATION_JOBS" -ge 1 ] || fail "MUTATION_JOBS must be >= 1"
CASE_INDEX=0
CAUGHT=0
PIDS=()
NAMES=()

copy_repo() {
    local dest="$1"
    cp -R "$ROOT/." "$dest/"
    rm -rf "$dest/.git" "$dest/results" "$dest/.oxo-flow" "$dest/logs"
}

test_script_runner() {
    case "$1" in
        *.py) echo python3 ;;
        *) echo bash ;;
    esac
}

validate_test_script_syntax() {
    local script="$1"
    case "$script" in
        *.py)
            python3 - "$script" <<'PY'
import ast, sys
try:
    ast.parse(open(sys.argv[1], encoding="utf-8").read(), sys.argv[1])
except SyntaxError as exc:
    sys.stderr.write("Python syntax error in %s: %s\n" % (sys.argv[1], exc))
    sys.exit(1)
PY
            ;;
        *)
            bash -n "$script"
            ;;
    esac
}

# Return 0 (with a reason on stdout) when the observed nonzero status is a
# harness/interpreter failure rather than a genuine assertion failure. Test
# scripts signal assertion failures with rc=1 plus diagnostic output; a
# parse/usage error (rc=2), missing output, or shell parse error must never be
# counted as a caught mutation.
mutation_failure_error() {
    local rc="$1" out="$2"
    if [ "$rc" -eq 0 ]; then
        echo "mutation was not caught"
        return 0
    fi
    if [ "$rc" -ne 1 ]; then
        echo "test runner exited $rc (expected rc=1 assertion failure)"
        return 0
    fi
    if [ ! -s "$out" ]; then
        echo "test produced no failure output"
        return 0
    fi
    if grep -Eq 'syntax error near unexpected token|syntax error: unexpected end of file|unexpected EOF while looking for matching' "$out"; then
        echo "test harness reported a shell parse error"
        return 0
    fi
    return 1
}

mutation_harness_selftest() {
    local badsh="$TMP/selftest_bad_syntax.sh"
    local badpy="$TMP/selftest_bad_syntax.py"
    local good="$TMP/selftest_good.sh"
    local empty="$TMP/selftest_empty.out"
    local parseout="$TMP/selftest_parse.out"
    printf 'if true; then\n' > "$badsh"
    if validate_test_script_syntax "$badsh" >/dev/null 2>&1; then
        fail "mutation harness self-test: bash -n accepted a syntax-error script"
    fi
    printf 'def broken(:\n' > "$badpy"
    if validate_test_script_syntax "$badpy" >/dev/null 2>&1; then
        fail "mutation harness self-test: Python syntax check accepted an invalid script"
    fi
    printf 'echo "FAIL: expected assertion failure" >&2\nexit 1\n' > "$good"
    validate_test_script_syntax "$good" || fail "mutation harness self-test: rejected a valid script"
    local pydispatch="$TMP/selftest_dispatch.py"
    printf 'import sys\nassert sys.argv[1] == "OXO_ARG"\n' > "$pydispatch"
    [ "$(test_script_runner "$pydispatch")" = "python3" ] \
        || fail "mutation harness self-test: .py test script not dispatched to python3"
    "$(test_script_runner "$pydispatch")" "$pydispatch" "OXO_ARG" \
        || fail "mutation harness self-test: .py dispatch did not pass OXO argument"
    : > "$empty"
    if ! mutation_failure_error 1 "$empty" >/dev/null; then
        fail "mutation harness self-test: empty failure output was accepted"
    fi
    if ! mutation_failure_error 2 "$good" >/dev/null; then
        fail "mutation harness self-test: rc=2 harness crash was accepted"
    fi
    printf "%s\n" "script.sh: line 1: syntax error near unexpected token '('" > "$parseout"
    if ! mutation_failure_error 1 "$parseout" >/dev/null; then
        fail "mutation harness self-test: shell parse error was accepted"
    fi
    if mutation_failure_error 1 "$good" >/dev/null; then
        fail "mutation harness self-test: genuine rc=1 assertion failure was rejected"
    fi
    echo "  mutation harness self-test: syntax-error/rc=2/empty-output failures rejected PASS"
}

run_mutation_one() {
    local name="$1" test_script="$2" mutator="$3"
    local dir="$TMP/$name"
    mkdir -p "$dir"
    copy_repo "$dir"
    python3 - "$dir" <<PY
import pathlib, sys
root = pathlib.Path(sys.argv[1])
$mutator
PY
    # Mutations are expected to fail; audit_sweep uses fail-fast mode and one
    # sweep worker per case so a targeted defect stops at its first assertion
    # (and parallel mutation workers do not nest thread pools).
    local sweep_jobs="${AUDIT_SWEEP_JOBS:-1}"
    # Each mutation runs the test section that owns its targeted assertion
    # (the full suite still executes every section when run normally). This
    # keeps the 133-case mutation matrix practical on ubuntu-latest without
    # dropping any assertion.
    local case_env=""
    case "$name" in
        multiqc_deseq_hard_input) case_env="BRANCH_CHECKS_ONLY=1" ;;
        tx2gene_rsem_fixed_qfirst) case_env="BRANCH_CHECKS_ONLY=4" ;;
        kraken2_paired_dropped) case_env="BRANCH_CHECKS_ONLY=3" ;;
        multiqc_custom_hisat2_bug) case_env="BRANCH_CHECKS_ONLY=6" ;;
        gtffilter_oserror_swallowed) case_env="BRANCH_CHECKS_ONLY=7" ;;
        gencode_featurecounts_group_reverted) case_env="AUDIT_FIXES_ONLY=1" ;;
        star_index_rm_source_before_check) case_env="AUDIT_FIXES_ONLY=2" ;;
        strandedness_ignore_per_sample)
            case_env="AUDIT_FIXES_ONLY=3 AUDIT_FIXES_WRAPPER_ONLY=strandedness" ;;
        umi_hardcoded_jar_build|umi_accepts_unsupported_methods) case_env="AUDIT_FIXES_ONLY=4" ;;
        salmon_meta_copy_removed) case_env="AUDIT_FIXES_ONLY=5" ;;
        kallisto_stale_clear_removed|kallisto_async_log_reverted|kallisto_diagnostics_suppressed)
            case_env="AUDIT_FIXES_ONLY=6" ;;
        stringtie_skip_alignment_gate_removed|stringtie_stale_clear_removed)
            case_env="AUDIT_FIXES_ONLY=7" ;;
        trim_gate_skip_trimming_bypass_removed)
            case_env="TRIM_GATE_ONLY=unit" ;;
        trim_gate_chain_wide_align_gate_removed)
            case_env="TRIM_GATE_ONLY=static" ;;
        staging_self_rm_hisat2|staging_overlap_guard_bypassed)
            case_env="AUDIT_SWEEP_ONLY=staging AUDIT_SWEEP_STAGING_RULES=hisat2_index" ;;
        staging_file_rm_gene_bed)
            case_env="AUDIT_SWEEP_ONLY=staging AUDIT_SWEEP_STAGING_RULES=gene_bed" ;;
        strandedness_meta_invalid_accepts|resolve_strandedness_invalid_accepts)
            case_env="AUDIT_SWEEP_ONLY=strandedness" ;;
        salmon_index_gencode_flag_dropped|gtf_additional_gencode_reverted|transcript_fasta_gencode_truncation_dropped)
            case_env="AUDIT_SWEEP_ONLY=gencode" ;;
        salmon_pseudo_meta_copy_removed)
            case_env="AUDIT_SWEEP_ONLY=salmon" ;;
        star_rsem_stale_clear_removed|star_rsem_empty_output_check_removed|star_rsem_bbsplit_input_reverted)
            case_env="STAR_RSEM_ONLY=star STAR_RSEM_FAIL_FAST=1" ;;
        star_rsem_bbsplit_gate_unconditional)
            case_env="STAR_RSEM_ONLY=static STAR_RSEM_FAIL_FAST=1" ;;
        rsem_index_stale_rm_removed|rsem_index_output_check_removed)
            case_env="STAR_RSEM_ONLY=index STAR_RSEM_FAIL_FAST=1" ;;
        rsem_stale_clear_removed|rsem_nonempty_check_removed|rsem_stat_cnt_check_removed|rsem_estimate_rspd_flag_removed)
            case_env="STAR_RSEM_ONLY=rsem STAR_RSEM_FAIL_FAST=1" ;;
        umi_nonempty_check_removed)
            case_env="STAR_RSEM_ONLY=umi STAR_RSEM_FAIL_FAST=1" ;;
        deseq2_rsem_stale_clear_removed|deseq2_rsem_raw_check_removed|deseq2_rsem_header_substitution_dropped)
            case_env="STAR_RSEM_ONLY=deseq2 STAR_RSEM_FAIL_FAST=1" ;;
        kraken2_stale_clear_removed|kraken2_report_empty_check_removed|kraken2_unclassified_gz_template|bracken_precision_flag_hardcoded|bracken_report_w_check_weakened|sylphtax_multi_output_check_removed)
            case_env="OPTIONAL_BRANCHES_ONLY=contaminant OPTIONAL_BRANCHES_FAIL_FAST=1" ;;
        genomecov_empty_bedgraph_rejected|bigwig_empty_output_check_removed|genomecov_stale_clear_removed)
            case_env="OPTIONAL_BRANCHES_ONLY=bigwig OPTIONAL_BRANCHES_FAIL_FAST=1" ;;
        sortmerna_gzip_check_removed|sortmerna_stale_clear_removed|bowtie2_very_sensitive_flag_dropped|bowtie2_empty_bam_check_removed|ribodetector_err_correction_flag_dropped|bbsplit_stale_clear_removed|ribodetector_length_rounding_reverted|rrna_fastas_entry_guard_removed)
            case_env="OPTIONAL_BRANCHES_ONLY=rrna OPTIONAL_BRANCHES_FAIL_FAST=1" ;;
        phase3_bamqc_stale_clear_removed|phase3_bamqc_input_guard_weakened)
            case_env="PHASE3_ONLY=bamqc PHASE3_RULES=rseqc_bam_stat PHASE3_FAIL_FAST=1" ;;
        phase3_bamqc_ownership_guard_removed)
            case_env="PHASE3_ONLY=alignment PHASE3_RULES=biotype_multiqc PHASE3_FAIL_FAST=1" ;;
        phase3_bamqc_dupr_strand_forward)
            case_env="PHASE3_ONLY=bamqc PHASE3_RULES=dupradar PHASE3_FAIL_FAST=1" ;;
        phase3_bamqc_qualimap_heap_formula)
            case_env="PHASE3_ONLY=bamqc PHASE3_RULES=qualimap_rnaseq PHASE3_FAIL_FAST=1" ;;
        phase3_bamqc_junction_empty_bed_rejected)
            case_env="PHASE3_ONLY=bamqc PHASE3_RULES=rseqc_junction_annotation PHASE3_FAIL_FAST=1" ;;
        phase3_alignment_sort_ref_relative)
            case_env="PHASE3_ONLY=alignment PHASE3_RULES=samtools_sort_hisat2 PHASE3_FAIL_FAST=1" ;;
        phase3_alignment_umi_gate_guard_removed|phase3_alignment_umi_method_validation_removed|phase3_alignment_umi_scratch_input_bypassed)
            case_env="PHASE3_ONLY=alignment PHASE3_RULES=bam_dedup_genome_umitools_primary PHASE3_FAIL_FAST=1" ;;
        phase3_alignment_index_threads_mismatch)
            case_env="PHASE3_ONLY=alignment PHASE3_RULES=samtools_index_sorted PHASE3_FAIL_FAST=1" ;;
        phase3_fastq_fq_lint_empty_rejected)
            case_env="PHASE3_ONLY=fastq PHASE3_RULES=fq_lint_raw PHASE3_FAIL_FAST=1" ;;
        phase3_fastq_fastqc_threads_mismatch)
            case_env="PHASE3_ONLY=fastq PHASE3_RULES=fastqc_raw PHASE3_FAIL_FAST=1" ;;
        phase3_fastq_filtered_gate_removed)
            case_env="PHASE3_ONLY=fastq PHASE3_RULES=fastqc_filtered_bbsplit PHASE3_FAIL_FAST=1" ;;
        phase3_fastq_trimgalore_fastqc_args_dropped)
            case_env="PHASE3_ONLY=fastq PHASE3_RULES=trimgalore PHASE3_FAIL_FAST=1" ;;
        phase3_prepare_gffread_gz_cat)
            case_env="PHASE3_ONLY=prepare PHASE3_RULES=gffread_gtf PHASE3_FAIL_FAST=1" ;;
        phase3_prepare_fa_additional_gz_cat)
            case_env="PHASE3_ONLY=prepare PHASE3_RULES=fa_additional PHASE3_FAIL_FAST=1" ;;
        phase3_prepare_gtf_pass_stale_clear_removed)
            case_env="PHASE3_ONLY=prepare PHASE3_RULES=gtf_filter_pass PHASE3_FAIL_FAST=1" ;;
        phase3_quant_deseq2_vst_hardcoded)
            case_env="PHASE3_ONLY=quant PHASE3_RULES=deseq2_qc_pseudo PHASE3_FAIL_FAST=1" ;;
        phase3_quant_tx2gene_missing_quant_guard)
            case_env="PHASE3_ONLY=quant PHASE3_RULES=tx2gene_pseudo PHASE3_FAIL_FAST=1" ;;
        phase3_quant_summarized_assay_order_swapped)
            case_env="PHASE3_ONLY=quant PHASE3_RULES=summarizedexperiment_pseudo PHASE3_FAIL_FAST=1" ;;
        phase3_quant_umi_stats_index_beside_input)
            case_env="PHASE3_ONLY=quant PHASE3_RULES=bam_dedup_transcriptome_umitools_stats PHASE3_FAIL_FAST=1" ;;
        phase3_main_*)
            case_env="PHASE3_ONLY=main PHASE3_RULES=multiqc_custom_content PHASE3_FAIL_FAST=1" ;;
        phase3_static_strict_mode_removed)
            case_env="PHASE3_ONLY=static PHASE3_FAIL_FAST=1" ;;
        phase3_plan_rseqc_gate_removed)
            case_env="PHASE3_ONLY=plan PHASE3_FAIL_FAST=1" ;;
        mapped_gate_threshold_exclusive|mapped_gate_missing_star_default_pass|mapped_gate_hisat2_missing_filtered)
            case_env="TRIM_GATE_ONLY=mapped-unit" ;;
        mapped_gate_static_rule_ungated)
            case_env="TRIM_GATE_ONLY=mapped-static" ;;
        mapped_gate_engine_leak)
            case_env="TRIM_GATE_ONLY=mapped-engine" ;;
        tx2gene_ignores_trim_gate|tx2gene_ignores_mapped_gate)
            case_env="TRIM_GATE_ONLY=tx2gene" ;;
        salmon_index_kmer_flag_dropped|salmon_libtype_invalid_no_fallback)
            case_env="AUDIT_FIXES_ONLY=8" ;;
        umi_transcriptome_index_beside_input|umitools_extract_method_flag_dropped|umitools_extract_separator_flag_dropped|umitools_extract_gzip_validation_removed|umi_quickcheck_input_removed|umi_quickcheck_output_removed|umi_genome_umitools_stale_clear_removed|umi_transcriptome_umitools_stale_clear_removed|umi_genome_umicollapse_stale_clear_removed|umi_transcriptome_umicollapse_stale_clear_removed|umi_transcriptome_quickcheck_removed|umi_genome_umicollapse_quickcheck_removed|umi_transcriptome_umicollapse_quickcheck_removed|umi_input_quickcheck_before_stale_clear)
            case_env="BRANCH_CHECKS_ONLY=2" ;;
        multiqc_custom_hisat2_missing_log_skipped|multiqc_custom_hisat2_malformed_accepted)
            case_env="BRANCH_CHECKS_ONLY=6" ;;
        multiqc_custom_hisat2_input_removed|multiqc_custom_skip_alignment_flag_dropped)
            case_env="TRIM_GATE_ONLY=hisat2-engine" ;;
    esac
    if ! validate_test_script_syntax "$dir/$test_script"; then
        fail "mutation '$name': test script $test_script has a syntax error (harness error)"
    fi
    local runner
    runner=$(test_script_runner "$test_script")
    set +e
    env $case_env AUDIT_SWEEP_JOBS="$sweep_jobs" AUDIT_SWEEP_FAIL_FAST=1 \
        "$runner" "$dir/$test_script" "$OXO" > "$dir/test.out" 2>&1
    local rc=$?
    set -e
    if [ "$rc" -eq 0 ]; then
        cat "$dir/test.out" >&2
        fail "mutation '$name' was NOT caught by $test_script"
    fi
    local harness_error
    if harness_error=$(mutation_failure_error "$rc" "$dir/test.out"); then
        cat "$dir/test.out" >&2
        fail "mutation '$name' produced a harness error ($harness_error) running $test_script; not counted as caught"
    fi
    local failure_line
    failure_line=$(grep -m1 '^FAIL' "$dir/test.out" | cut -c1-200 || true)
    if [ -n "$failure_line" ]; then
        echo "  mutation caught: $name ($test_script rc=$rc: $failure_line)"
    else
        echo "  mutation caught: $name ($test_script rc=$rc)"
    fi
}

wait_one() {
    # Reap whichever worker finishes first (macOS ships bash 3.2, which has no
    # `wait -n`): poll liveness with kill -0, then collect the job's status
    # with wait. Waiting strictly on the oldest worker starved the pool behind
    # slow R/dry-run cases, so every completed slot is refilled immediately.
    local idx pid name rc p
    while true; do
        for idx in "${!PIDS[@]}"; do
            pid="${PIDS[$idx]}"
            if ! kill -0 "$pid" 2>/dev/null || [ -s "$TMP/${NAMES[$idx]}.result" ]; then
                name="${NAMES[$idx]}"
                rc=0
                wait "$pid" || rc=$?
                cat "$TMP/$name.result" 2>/dev/null || true
                PIDS=("${PIDS[@]:0:$idx}" "${PIDS[@]:$((idx + 1))}")
                NAMES=("${NAMES[@]:0:$idx}" "${NAMES[@]:$((idx + 1))}")
                if [ "$rc" -ne 0 ]; then
                    for p in "${PIDS[@]}"; do kill "$p" 2>/dev/null || true; done
                    fail "mutation '$name' failed (see output above)"
                fi
                CAUGHT=$((CAUGHT + 1))
                return 0
            fi
        done
        sleep 1
    done
}

run_mutation() {
    local name="$1" test_script="$2" mutator="$3"
    CASE_INDEX=$((CASE_INDEX + 1))
    if [ "$SHARD_N" -gt 1 ] && [ $(( (CASE_INDEX - 1) % SHARD_N )) -ne $((SHARD_K - 1)) ]; then
        return 0
    fi
    if [ "$MUTATION_JOBS" -gt 1 ]; then
        run_mutation_one "$name" "$test_script" "$mutator" > "$TMP/$name.result" 2>&1 &
        PIDS+=("$!")
        NAMES+=("$name")
        if [ "${#PIDS[@]}" -ge "$MUTATION_JOBS" ]; then
            wait_one
        fi
    else
        run_mutation_one "$name" "$test_script" "$mutator"
        CAUGHT=$((CAUGHT + 1))
    fi
}

mutation_harness_selftest

# 1. deseq2_qc.r: restore the upstream early quit before placeholder outputs.
run_mutation "deseq2_early_quit" "test/r_scripts_test.sh" '
p = root / "scripts/deseq2_qc.r"
t = p.read_text()
needle = "    warning(\"Not enough samples or genes in counts file for PCA.\", call.=FALSE)\n"
assert needle in t
p.write_text(t.replace(needle, needle + "    quit(save = \"no\", status = 0, runLast = FALSE)\n", 1))
'

# 2. fastqc_filtered gate points back at the trimmed path (skip_trimming bug).
run_mutation "fastqc_gate_trimmed_path" "test/fastq_gate_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "(!config.skip_fastqc && !config.skip_bbsplit && !config.remove_ribo_rna) && (regex_extract(\x27logs/trim_gate/{sample}.pass\x27, \x27([01])\x27, 1) == 1)"
new = "(!config.skip_fastqc && !config.skip_bbsplit && !config.remove_ribo_rna) && (config.skip_trimming || reads_count(\x27{config.out_dir}/bbsplit/{sample}_primary_2.fastq.gz\x27) >= config.min_trimmed_reads)"
assert old in t, "fastqc_filtered shared trim gate missing"
p.write_text(t.replace(old, new, 1))
'

# 3. STAR builder drops stale-output cleanup (stale index file survives).
run_mutation "star_index_no_stale_cleanup" "test/star_index_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
needle = "rm -rf \"$TARGET\"\nSCRATCH=$(mktemp"
assert needle in t
p.write_text(t.replace(needle, "SCRATCH=$(mktemp", 1))
'

# 4. STAR builder hardcodes the fixture genome instead of {input[0]}.
run_mutation "star_index_fixture_hardcode" "test/star_index_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
old = "--genomeFastaFiles {input[0]} --sjdbGTFfile {input[1]}"
new = "--genomeFastaFiles test/fixtures/reference/genome.fa --sjdbGTFfile test/fixtures/reference/genes.gtf"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 5. MultiQC deseq2 tables moved back to HARD static input and removed from
# expand_inputs (the original engine-pruning defect).
run_mutation "multiqc_deseq_hard_input" "test/branch_checks_test.sh" '
p = root / "main.oxoflow"
t = p.read_text()
for pat in [
    "    { pattern = \"{config.out_dir}/{config.aligner}/deseq2_qc/{config.aligner}.pca.vals_mqc.tsv\" },\n",
    "    { pattern = \"{config.out_dir}/{config.aligner}/deseq2_qc/{config.aligner}.sample.dists_mqc.tsv\" },\n",
    "    { pattern = \"{config.out_dir}/{config.pseudo_aligner}/deseq2_qc/{config.pseudo_aligner}.pca.vals_mqc.tsv\" },\n",
    "    { pattern = \"{config.out_dir}/{config.pseudo_aligner}/deseq2_qc/{config.pseudo_aligner}.sample.dists_mqc.tsv\" },\n",
]:
    assert pat in t, pat
    t = t.replace(pat, "")
needle = "    \"{config.out_dir}/multiqc/methods_description_mqc.yaml\",\n    \"assets/multiqc/multiqc_config.yml\",\n]"
add = "    \"{config.out_dir}/multiqc/methods_description_mqc.yaml\",\n    \"{config.out_dir}/{config.aligner}/deseq2_qc/{config.aligner}.pca.vals_mqc.tsv\",\n    \"{config.out_dir}/{config.aligner}/deseq2_qc/{config.aligner}.sample.dists_mqc.tsv\",\n    \"assets/multiqc/multiqc_config.yml\",\n]"
assert t.count(needle) == 2
p.write_text(t.replace(needle, add, 2))
'

# 6. stage_multiqc.sh ignores the deseq2.qc.status skipped marker again.
run_mutation "stage_ignores_deseq_status" "test/multiqc_stage_test.sh" '
p = root / "scripts/stage_multiqc.sh"
t = p.read_text()
old = "                && [ \"$SAMPLE_COUNT\" -ge 2 ] \\\n                && ! deseq2_qc_skipped \"$rel\"; then"
new = "                && [ \"$SAMPLE_COUNT\" -ge 2 ]; then"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 7. summarizedexperiment gene matrix order reverted (assay labels mis-mapped).
run_mutation "se_assay_order_revert" "test/r_scripts_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "--matrix-files \"{config.out_dir}/{config.aligner}/salmon.merged.gene_counts.tsv {config.out_dir}/{config.aligner}/salmon.merged.gene_counts_length_scaled.tsv {config.out_dir}/{config.aligner}/salmon.merged.gene_counts_scaled.tsv {config.out_dir}/{config.aligner}/salmon.merged.gene_lengths.tsv {config.out_dir}/{config.aligner}/salmon.merged.gene_tpm.tsv\""
new = "--matrix-files \"{config.out_dir}/{config.aligner}/salmon.merged.gene_counts.tsv {config.out_dir}/{config.aligner}/salmon.merged.gene_tpm.tsv {config.out_dir}/{config.aligner}/salmon.merged.gene_lengths.tsv {config.out_dir}/{config.aligner}/salmon.merged.gene_counts_scaled.tsv {config.out_dir}/{config.aligner}/salmon.merged.gene_counts_length_scaled.tsv\""
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 8. multiqc_custom_content HISAT2 branch reverted to the bowtie2 fallback bug.
run_mutation "multiqc_custom_hisat2_bug" "test/branch_checks_test.sh" '
p = root / "scripts/multiqc_custom_content.py"
t = p.read_text()
old = "if not star_log and args.aligner == \"hisat2\" and os.path.exists(hisat2_log):"
new = "if False and not star_log and args.aligner == \"hisat2\" and os.path.exists(hisat2_log):"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 9. gtffilter.py swallows OSError again (fail-open).
run_mutation "gtffilter_oserror_swallowed" "test/branch_checks_test.sh" '
p = root / "scripts/gtffilter.py"
t = p.read_text()
old = "    except OSError as e:\n        logger.error(f\"File operation failed: {e}\")\n        raise"
new = "    except OSError as e:\n        logger.error(f\"File operation failed: {e}\")\n        return"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 10. MultiQC staging ignores skip_trimming for fq_lint/trimmed (B1 regression).
run_mutation "stage_fq_lint_trimmed_ignores_skip_trimming" "test/multiqc_stage_test.sh" '
p = root / "scripts/stage_multiqc.sh"
t = p.read_text()
old = "if [ \"$SKIP_LINTING\" != \"true\" ] && [ \"$SKIP_TRIMMING\" != \"true\" ]; then"
new = "if [ \"$SKIP_LINTING\" != \"true\" ]; then"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 11. fastqc_filtered gate loses the skip_trimming bypass.
run_mutation "trim_gate_skip_trimming_bypass_removed" "test/trim_gate_test.sh" '
p = root / "scripts/trim_gate.py"
t = p.read_text()
old = "    if args.skip_trimming == \"true\":\n        value = 1\n"
new = "    if False:\n        value = 1\n"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 12. tx2gene_rsem returns to fixed cwd qfirst scratch.
run_mutation "tx2gene_rsem_fixed_qfirst" "test/branch_checks_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "SCRATCH=$(mktemp -d \"${TMPDIR:-/tmp}/tx2gene_rsem.XXXXXX\")"
new = "SCRATCH=qfirst\nmkdir -p qfirst"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 13. Kraken2 loses --paired on paired FASTQ inputs.
run_mutation "kraken2_paired_dropped" "test/branch_checks_test.sh" '
p = root / "modules/contaminant_screening.oxoflow"
t = p.read_text()
old = "    --paired \\\\\n    {input[0]} {input[1]}"
new = "    {input[0]} {input[1]}"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 14. GENCODE featureCounts grouping reverted to featurecounts_group_type.
run_mutation "gencode_featurecounts_group_reverted" "test/audit_fixes_test.sh" '
p = root / "modules/bam_qc.oxoflow"
t = p.read_text()
old = "GROUP_TYPE=\"{config.featurecounts_group_type}\"\nif [ \"{config.gencode}\" = \"true\" ]; then\n    GROUP_TYPE=\"gene_type\"\nfi\n"
new = "GROUP_TYPE=\"{config.featurecounts_group_type}\"\n"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 15. STAR rule returns to rm -rf before checking user-supplied source.
run_mutation "star_index_rm_source_before_check" "test/audit_fixes_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
old = "mkdir -p {config.out_dir}/reference\nTARGET=\"{config.out_dir}/reference/star_index\""
new = "mkdir -p {config.out_dir}/reference\nrm -rf \"{config.out_dir}/reference/star_index\"\nTARGET=\"{config.out_dir}/reference/star_index\""
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 16. MultiQC wrapper ignores per-sample metadata again.
run_mutation "strandedness_ignore_per_sample" "test/audit_fixes_test.sh" '
p = root / "scripts/multiqc_custom_content.py"
t = p.read_text()
old = "provided = resolve_strandedness(sample_strandedness.get(sid), args.strandedness)"
new = "provided = resolve_strandedness(args.strandedness)"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 17. UMICollapse returns to hardcoded build _0 jar path.
run_mutation "umi_hardcoded_jar_build" "test/audit_fixes_test.sh" '
for rel in ("modules/alignment.oxoflow", "modules/quantification.oxoflow"):
    p = root / rel
    t = p.read_text()
    old = "UMICOLLAPSE_JAR=$(find \"$UMICOLLAPSE_SHARE\" -maxdepth 2 -name umicollapse.jar -print -quit)"
    new = "UMICOLLAPSE_JAR=$(dirname $(which umicollapse))/../share/umicollapse-1.1.0-0/umicollapse.jar"
    assert old in t, rel
    p.write_text(t.replace(old, new, 1))
'

# 18. UMICollapse accepts umitools-only unique/percentile with empty --algo.
run_mutation "umi_accepts_unsupported_methods" "test/audit_fixes_test.sh" '
for rel in ("modules/alignment.oxoflow", "modules/quantification.oxoflow"):
    p = root / rel
    t = p.read_text()
    old = "    *) echo \"ERROR: umicollapse supports only umitools_grouping_method directional, adjacency or cluster (got: {config.umitools_grouping_method})\" >&2; exit 1 ;;"
    new = "    unique|percentile) ALGO=\"\" ;;\n" + old
    assert old in t, rel
    p.write_text(t.replace(old, new, 1))
'

# 19. Salmon drops the *_meta_info.json copy in the alignment rule.
run_mutation "salmon_meta_copy_removed" "test/audit_fixes_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "cp \"$OUTDIR/aux_info/meta_info.json\" \"{config.out_dir}/{config.aligner}/{sample}_meta_info.json\"\n"
assert old in t
p.write_text(t.replace(old, "", 1))
'

# 20. Kallisto stops clearing its per-sample output directory.
run_mutation "kallisto_stale_clear_removed" "test/audit_fixes_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "rm -rf \"$OUTDIR\"\n"
assert old in t
p.write_text(t.replace(old, ":\n", 1))
'

# 21. Kallisto returns to asynchronous process-substitution log append.
run_mutation "kallisto_async_log_reverted" "test/audit_fixes_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "2> \"$SCRATCH/kallisto_quant.log\""
new = "2> >(tee -a \"$OUTDIR/kallisto_quant.log\" >&2)"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 22. StringTie ignores skip_alignment in its when gate.
run_mutation "stringtie_skip_alignment_gate_removed" "test/audit_fixes_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "(!config.skip_stringtie && !config.skip_alignment) && (regex_extract(\x27logs/trim_gate/{sample}.pass\x27, \x27([01])\x27, 1) == 1)"
new = "(!config.skip_stringtie) && (regex_extract(\x27logs/trim_gate/{sample}.pass\x27, \x27([01])\x27, 1) == 1)"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 23. StringTie drops rule-scoped stale-output clearing.
run_mutation "stringtie_stale_clear_removed" "test/audit_fixes_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "rm -f \"$OUTDIR/{sample}.transcripts.gtf\" \"$OUTDIR/{sample}.gene.abundance.txt\" \"$OUTDIR/{sample}.coverage.gtf\"\n"
assert old in t
p.write_text(t.replace(old, "# stale clearing removed\n", 1))
'

# 24. Staging rule removes target before self-path safety check (hisat2).
run_mutation "staging_self_rm_hisat2" "test/audit_sweep_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
old = "    [ -d \"$SRC_CAN\" ] || { echo \"ERROR: config.hisat2_index is not a populated directory: {config.hisat2_index}\" >&2; exit 1; }\n    if [ \"$SRC_CAN\" = \"$TGT_CAN\" ]; then\n        exit 0\n    fi\n"
new = old.replace("    if [ \"$SRC_CAN\" = \"$TGT_CAN\" ]; then", "    rm -rf \"$TARGET\"\n    if [ \"$SRC_CAN\" = \"$TGT_CAN\" ]; then", 1)
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 25. File staging rule removes target before self-path safety check (gene_bed).
run_mutation "staging_file_rm_gene_bed" "test/audit_sweep_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
old = "    [ -f \"$SRC_CAN\" ] && [ -s \"$SRC_CAN\" ] || { echo \"ERROR: config.gene_bed missing or empty: {config.gene_bed}\" >&2; exit 1; }\n    if [ \"$SRC_CAN\" = \"$TGT_CAN\" ]; then\n        exit 0\n    fi\n"
new = old.replace("    if [ \"$SRC_CAN\" = \"$TGT_CAN\" ]; then", "    rm -rf \"$TARGET\"\n    if [ \"$SRC_CAN\" = \"$TGT_CAN\" ]; then", 1)
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 26. Staging guard no longer rejects source/target overlap.
run_mutation "staging_overlap_guard_bypassed" "test/audit_sweep_test.sh" '
p = root / "scripts/check_staging_paths.py"
t = p.read_text()
old = "    if within(source, target) or within(target, source):"
new = "    if False:"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 27. Kallisto failure diagnostics are no longer surfaced before scratch cleanup.
run_mutation "kallisto_diagnostics_suppressed" "test/audit_fixes_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "        cat \"$SCRATCH/kallisto_quant.log\" >&2\n"
assert old in t
p.write_text(t.replace(old, "        :\n"))
'

# 28. strandedness_meta accepts unsupported metadata values as unstranded.
run_mutation "strandedness_meta_invalid_accepts" "test/audit_sweep_test.sh" '
p = root / "main.oxoflow"
t = p.read_text()
old = "    *) echo \"ERROR: unsupported strandedness for {sample}: $STRANDEDNESS (expected forward, reverse, unstranded or auto)\" >&2; exit 1 ;;"
new = "    *) STRANDEDNESS=\"unstranded\" ;;"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 29. MultiQC resolve_strandedness accepts unsupported values as unstranded.
run_mutation "resolve_strandedness_invalid_accepts" "test/audit_sweep_test.sh" '
p = root / "scripts/multiqc_custom_content.py"
t = p.read_text()
old = "    raise SystemExit(\n        \"ERROR: unsupported strandedness %r (expected forward, reverse, unstranded or auto)\"\n        % (value,)\n    )"
new = "    return \"unstranded\""
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 30. salmon_index drops the GENCODE --gencode flag.
run_mutation "salmon_index_gencode_flag_dropped" "test/audit_sweep_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "    GENCODE_FLAG=\"--gencode\""
new = "    GENCODE_FLAG=\"\""
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 31. gtf_additional reverts to featurecounts_group_type even for gencode=true.
run_mutation "gtf_additional_gencode_reverted" "test/audit_sweep_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
old = "if [ \"{config.gencode}\" = \"true\" ]; then\n    BIOTYPE=\"gene_type\"\nelse\n    BIOTYPE=\"{config.featurecounts_group_type}\"\nfi"
new = "BIOTYPE=\"{config.featurecounts_group_type}\""
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 32. transcript_fasta GENCODE branch no longer truncates | headers.
run_mutation "transcript_fasta_gencode_truncation_dropped" "test/audit_sweep_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
old = "            *) cat \"$SRC_CAN\" | cut -d \"|\" -f1 > \"$SCRATCH/transcript.fa\" ;;"
new = "            *) cat \"$SRC_CAN\" > \"$SCRATCH/transcript.fa\" ;;"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 33. Salmon pseudo rule drops the meta_info copy (all-variant matrix).
run_mutation "salmon_pseudo_meta_copy_removed" "test/audit_sweep_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "cp \"$OUTDIR/aux_info/meta_info.json\" \"{config.out_dir}/{config.pseudo_aligner}/{sample}_meta_info.json\"\n"
assert old in t
p.write_text(t.replace(old, "", 1))
'

# 34. Chain-wide min_trimmed_reads gate removed from the aligner: the static
#     contract catches the missing aligner gate (the selector below runs only
#     TRIM_GATE_ONLY=static; the executed low-read drop test is the separate
#     chain-wide engine run in trim_gate_test.py).
run_mutation "trim_gate_chain_wide_align_gate_removed" "test/trim_gate_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
old = "when = \"(config.aligner == \x27star_salmon\x27 && !config.skip_alignment && config.skip_bbsplit && !config.remove_ribo_rna) && (regex_extract(\x27logs/trim_gate/{sample}.pass\x27, \x27([01])\x27, 1) == 1)\""
new = "when = \"(config.aligner == \x27star_salmon\x27 && !config.skip_alignment && config.skip_bbsplit && !config.remove_ribo_rna)\""
assert old in t, "star_align gated when missing"
p.write_text(t.replace(old, new, 1))
'

# 35. STAR+RSEM aligner drops rule-scoped stale-output clearing.
run_mutation "star_rsem_stale_clear_removed" "test/star_rsem_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
old = "rm -f \"$LOGDIR/{sample}.Log.final.out\" \"$LOGDIR/{sample}.Log.out\" \"$LOGDIR/{sample}.Log.progress.out\" \"$LOGDIR/{sample}.SJ.out.tab\" \"$OUTDIR/{sample}.Aligned.out.bam\" \"$OUTDIR/{sample}.Aligned.toTranscriptome.out.bam\"\n"
assert old in t
p.write_text(t.replace(old, "# stale clearing removed\n", 1))
'

# 36. STAR+RSEM aligner no longer rejects empty BAM/log outputs.
run_mutation "star_rsem_empty_output_check_removed" "test/star_rsem_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
old = "for f in {sample}.Log.final.out {sample}.Log.out {sample}.Aligned.out.bam {sample}.Aligned.toTranscriptome.out.bam; do\n    [ -s \"$SCRATCH/$f\" ] || { echo \"ERROR: STAR produced empty output for {sample}: $f\" >&2; exit 1; }\ndone\n"
assert old in t
p.write_text(t.replace(old, ":\n", 1))
'

# 37. STAR+RSEM bbsplit twin loses its !skip_bbsplit exclusivity gate.
run_mutation "star_rsem_bbsplit_gate_unconditional" "test/star_rsem_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
old = "when = \"(config.aligner == \x27star_rsem\x27 && !config.skip_alignment && !config.skip_bbsplit && !config.remove_ribo_rna) && (regex_extract(\x27logs/trim_gate/{sample}.pass\x27, \x27([01])\x27, 1) == 1)\""
new = "when = \"(config.aligner == \x27star_rsem\x27 && !config.skip_alignment && !config.remove_ribo_rna) && (regex_extract(\x27logs/trim_gate/{sample}.pass\x27, \x27([01])\x27, 1) == 1)\""
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 38. STAR+RSEM bbsplit twin consumes trimmed reads instead of BBSplit reads.
run_mutation "star_rsem_bbsplit_input_reverted" "test/star_rsem_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
marker = "name = \"star_align_rsem_bbsplit\""
idx = t.index(marker)
head, tail = t[:idx], t[idx:]
old = "\"{config.out_dir}/bbsplit/{sample}_primary_1.fastq.gz\""
new = "\"{config.out_dir}/trimgalore/{sample}_trimmed_1_val_1.fq.gz\""
assert old in tail
p.write_text(head + tail.replace(old, new, 1))
'

# 39. rsem_index build drops its pre-build stale target removal.
run_mutation "rsem_index_stale_rm_removed" "test/star_rsem_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "rm -rf {config.out_dir}/reference/rsem_index\n"
assert old in t
p.write_text(t.replace(old, "# stale clearing removed\n", 1))
'

# 40. rsem_index build accepts an empty scratch directory as a built index.
run_mutation "rsem_index_output_check_removed" "test/star_rsem_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "[ -n \"$(ls -A \"$SCRATCH/rsem\")\" ] || { echo \"ERROR: rsem-prepare-reference produced no index files\" >&2; exit 1; }\n"
assert old in t
p.write_text(t.replace(old, ":\n", 1))
'

# 41. rsem_calculateexpression drops rule-scoped stale .stat clearing.
run_mutation "rsem_stale_clear_removed" "test/star_rsem_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "if [ -L \"$STAT_OUT\" ]; then\n    rm -f \"$STAT_OUT\"\nelif [ -d \"$STAT_OUT\" ]; then\n    rm -rf \"$STAT_OUT\"\nelif [ -e \"$STAT_OUT\" ]; then\n    rm -f \"$STAT_OUT\"\nfi\n"
assert old in t
p.write_text(t.replace(old, "# stale .stat clearing removed\n", 1))
'

# 42. rsem_calculateexpression accepts missing/zero-size results files.
run_mutation "rsem_nonempty_check_removed" "test/star_rsem_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "    [ -s \"$SCRATCH/$f\" ] || { echo \"ERROR: RSEM output missing or empty for {sample}: $f\" >&2; exit 1; }\n"
assert old in t
p.write_text(t.replace(old, "    :\n", 1))
'

# 43. umitools_prepareforrsem accepts empty/missing filtered BAM and log.
run_mutation "umi_nonempty_check_removed" "test/star_rsem_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "    [ -s \"$SCRATCH/$f\" ] || { echo \"ERROR: umi_tools prepare-for-rsem output missing or empty for {sample}: $f\" >&2; exit 1; }\n"
assert old in t
p.write_text(t.replace(old, "    :\n", 1))
'

# 44. deseq2_qc_rsem drops rule-scoped stale-output clearing.
run_mutation "deseq2_rsem_stale_clear_removed" "test/star_rsem_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "rm -f \"$OUTDIR/deseq2.dds.RData\" \"$OUTDIR/deseq2.pca.vals.txt\" \"$OUTDIR/deseq2.plots.pdf\" \"$OUTDIR/deseq2.sample.dists.txt\" \"$OUTDIR/{config.aligner}.pca.vals_mqc.tsv\" \"$OUTDIR/{config.aligner}.sample.dists_mqc.tsv\" \"$OUTDIR/R_sessionInfo.log\" \"$OUTDIR/deseq2.qc.status\"\n"
assert old in t
p.write_text(t.replace(old, "# stale clearing removed\n", 1))
'

# 45. deseq2_qc_rsem accepts zero-size raw R outputs.
run_mutation "deseq2_rsem_raw_check_removed" "test/star_rsem_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "    [ -s \"$SCRATCH/$f\" ] || { echo \"ERROR: deseq2_qc.r output missing or empty: $f\" >&2; exit 1; }\n"
assert old in t
p.write_text(t.replace(old, "    :\n", 1))
'

# 46. deseq2_qc_rsem stops relabelling the PCA MultiQC section header.
run_mutation "deseq2_rsem_header_substitution_dropped" "test/star_rsem_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "sed \"s/DESeq2 PCA/STAR_RSEM DESeq2 PCA/g\" \"$SCRATCH/pca_header.tmp\" > \"$SCRATCH/pca_header.labelled.tmp\""
new = "cp \"$SCRATCH/pca_header.tmp\" \"$SCRATCH/pca_header.labelled.tmp\""
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 47. rsem_calculateexpression accepts an empty .stat directory/missing .cnt.
run_mutation "rsem_stat_cnt_check_removed" "test/star_rsem_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "[ -s \"$SCRATCH/{sample}.stat/{sample}.cnt\" ] || { echo \"ERROR: RSEM .stat count file missing or empty for {sample}: {sample}.stat/{sample}.cnt\" >&2; exit 1; }\n"
assert old in t
p.write_text(t.replace(old, ":\n", 1))
'

# 48. rsem_calculateexpression drops the upstream --estimate-rspd flag.
run_mutation "rsem_estimate_rspd_flag_removed" "test/star_rsem_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "    --estimate-rspd \\\\\n"
assert old in t
p.write_text(t.replace(old, "", 1))
'

# 49. stage_multiqc.sh stops validating a real RSEM .stat directory count file.
run_mutation "stage_multiqc_stat_dir_validation_removed" "test/multiqc_stage_test.sh" '
p = root / "scripts/stage_multiqc.sh"
t = p.read_text()
old = "                [ -s \"$f/$stat_cnt\" ] || die \"required MultiQC contributor is missing/empty RSEM .stat count file: $f/$stat_cnt ($REASON)\"\n"
assert old in t
p.write_text(t.replace(old, "                :\n", 1))
'

# 50. stage_multiqc.sh copies .stat directories as files (cannot find .cnt).
run_mutation "stage_multiqc_stat_dir_copy_reverted" "test/multiqc_stage_test.sh" '
p = root / "scripts/stage_multiqc.sh"
t = p.read_text()
old = "                cp -RL \"$f\" \"$STAGE_DIR/\"\n"
new = "                cp -L \"$f\" \"$STAGE_DIR/\"\n"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 51. contaminant::kraken2 drops rule-scoped stale report clearing.
run_mutation "kraken2_stale_clear_removed" "test/optional_branches_test.sh" '
p = root / "modules/contaminant_screening.oxoflow"
t = p.read_text()
old = "rm -f \"$OUTDIR/{sample}.kraken2.report.txt\"\n"
assert old in t
p.write_text(t.replace(old, "# stale clearing removed\n", 1))
'

# 52. contaminant::kraken2 accepts a missing/empty report.
run_mutation "kraken2_report_empty_check_removed" "test/optional_branches_test.sh" '
p = root / "modules/contaminant_screening.oxoflow"
t = p.read_text()
old = "[ -s \"$SCRATCH/{sample}.kraken2.report.txt\" ] || { echo \"ERROR: kraken2 report missing or empty for {sample}\" >&2; exit 1; }\n"
assert old in t
p.write_text(t.replace(old, ":\n", 1))
'

# 53. contaminant::bracken hardcodes -l S instead of config.bracken_precision.
run_mutation "bracken_precision_flag_hardcoded" "test/optional_branches_test.sh" '
p = root / "modules/contaminant_screening.oxoflow"
t = p.read_text()
old = "    -l {config.bracken_precision} \\\\\n"
assert old in t
p.write_text(t.replace(old, "    -l S \\\\\n", 1))
'

# 54. contaminant::bracken weakens the -w report validation from non-empty to exists.
run_mutation "bracken_report_w_check_weakened" "test/optional_branches_test.sh" '
p = root / "modules/contaminant_screening.oxoflow"
t = p.read_text()
old = "[ -s \"$SCRATCH/{sample}.kraken2.report_bracken.txt\" ]"
new = "[ -f \"$SCRATCH/{sample}.kraken2.report_bracken.txt\" ]"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 55. contaminant::sylphtax_taxprof stops requiring exactly one .sylphmpa output.
run_mutation "sylphtax_multi_output_check_removed" "test/optional_branches_test.sh" '
p = root / "modules/contaminant_screening.oxoflow"
t = p.read_text()
old = "[ \"$COUNT\" -eq 1 ] || { echo \"ERROR: sylph-tax produced $COUNT .sylphmpa files for {sample} (expected 1)\" >&2; exit 1; }\n"
assert old in t
p.write_text(t.replace(old, ":\n", 1))
'

# 56. bigwig genomecov rejects legitimate empty bedGraph (-f weakened to -s).
run_mutation "genomecov_empty_bedgraph_rejected" "test/optional_branches_test.sh" '
p = root / "modules/bigwig.oxoflow"
t = p.read_text()
old = "[ -f \"$SCRATCH/{sample}.forward.bedGraph\" ]"
new = "[ -s \"$SCRATCH/{sample}.forward.bedGraph\" ]"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 57. bigwig bigWig rule accepts missing/empty bigWig (-s weakened to -f).
run_mutation "bigwig_empty_output_check_removed" "test/optional_branches_test.sh" '
p = root / "modules/bigwig.oxoflow"
t = p.read_text()
old = "[ -s \"$SCRATCH/{sample}.forward.bigWig\" ]"
new = "[ -f \"$SCRATCH/{sample}.forward.bigWig\" ]"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 58. bigwig genomecov_fw drops rule-scoped stale bedGraph clearing.
run_mutation "genomecov_stale_clear_removed" "test/optional_branches_test.sh" '
p = root / "modules/bigwig.oxoflow"
t = p.read_text()
old = "rm -f \"$OUTDIR/{sample}.forward.bedGraph\"\n"
assert old in t
p.write_text(t.replace(old, "# stale clearing removed\n", 1))
'

# 59. fastq_qc sortmerna stops validating gzip integrity of its FASTQ outputs.
run_mutation "sortmerna_gzip_check_removed" "test/optional_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "    gzip -t \"$SCRATCH/$f\" || { echo \"ERROR: sortmerna output is not valid gzip for {sample}: $f\" >&2; exit 1; }\n"
assert old in t
p.write_text(t.replace(old, "    :\n", 1))
'

# 60. fastq_qc sortmerna drops rule-scoped stale output clearing.
run_mutation "sortmerna_stale_clear_removed" "test/optional_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "rm -f \"$OUT_DIR/{sample}_1.non_rRNA.fastq.gz\" \"$OUT_DIR/{sample}_2.non_rRNA.fastq.gz\" \"$OUT_DIR/{sample}.sortmerna.log\"\n"
assert old in t
p.write_text(t.replace(old, "# stale clearing removed\n", 1))
'

# 61. fastq_qc bowtie2_align_rrna drops the upstream --very-sensitive-local flag.
run_mutation "bowtie2_very_sensitive_flag_dropped" "test/optional_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "    --very-sensitive-local \\\\\n"
assert old in t
p.write_text(t.replace(old, "", 1))
'

# 62. fastq_qc bowtie2_align_rrna accepts a missing/empty BAM (-s weakened to -f).
run_mutation "bowtie2_empty_bam_check_removed" "test/optional_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "[ -s \"$SCRATCH/{sample}.bowtie2_rrna.bam\" ]"
new = "[ -f \"$SCRATCH/{sample}.bowtie2_rrna.bam\" ]"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 63. fastq_qc ribodetector drops the upstream -e rrna flag.
run_mutation "ribodetector_err_correction_flag_dropped" "test/optional_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "    -e rrna \\\\\n"
assert old in t
p.write_text(t.replace(old, "", 1))
'

# 64. fastq_qc bbsplit drops rule-scoped stale output clearing.
run_mutation "bbsplit_stale_clear_removed" "test/optional_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "rm -f \"$OUT_DIR/{sample}_primary_1.fastq.gz\" \"$OUT_DIR/{sample}_primary_2.fastq.gz\" \"$OUT_DIR/{sample}.stats.txt\" \"$OUT_DIR/log/{sample}.log\"\n"
assert old in t
p.write_text(t.replace(old, "# stale clearing removed\n", 1))
'

# 65. fastq_qc ribodetector reverts upstream half-up read-length rounding.
run_mutation "ribodetector_length_rounding_reverted" "test/optional_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "(sum + n / 2) / n"
new = "sum / n"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 66. fastq_qc rrna_fastas_prepare drops the input-inside-output guard.
run_mutation "rrna_fastas_entry_guard_removed" "test/optional_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "    case \"$ENTRY_CAN\" in\n        \"$TGT_CAN\"|\"$TGT_CAN\"/*) echo \"ERROR: rRNA FASTA entry lies inside the declared output path; refusing to clean it: $f\" >&2; exit 1 ;;\n    esac\n"
assert old in t
p.write_text(t.replace(old, "    :\n", 1))
'

# 67. contaminant::kraken2 regresses to a .fastq.gz --unclassified-out
# template, which real Kraken2 2.1.6 never writes (it always emits plain
# FASTQ); the stub rejects the template and the executed optional branch fails.
run_mutation "kraken2_unclassified_gz_template" "test/optional_branches_test.sh" '
p = root / "modules/contaminant_screening.oxoflow"
t = p.read_text()
old = "    UNCLASS=\"--unclassified-out $SCRATCH/{sample}.kraken2.unclassified#.fastq\""
new = "    UNCLASS=\"--unclassified-out $SCRATCH/{sample}.kraken2.unclassified#.fastq.gz\""
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 68. phase-3 bam_qc rseqc_bam_stat drops rule-scoped stale-output clearing.
run_mutation "phase3_bamqc_stale_clear_removed" "test/phase3_branches_test.sh" '
p = root / "modules/bam_qc.oxoflow"
t = p.read_text()
rule = "rseqc_bam_stat"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "clear_rule_output \"{output[0]}\""
assert old in block, rule
block = block.replace(old, ":", 1)
p.write_text(t[:start] + block + t[end:])
'

# 69. phase-3 bam_qc rseqc_bam_stat weakens the non-empty input guard.
run_mutation "phase3_bamqc_input_guard_weakened" "test/phase3_branches_test.sh" '
p = root / "modules/bam_qc.oxoflow"
t = p.read_text()
rule = "rseqc_bam_stat"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "[ -s \"{input[0]}\" ]"
new = "[ -f \"{input[0]}\" ]"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 70. phase-3 bam_qc biotype_multiqc bypasses the out_dir ownership guard.
run_mutation "phase3_bamqc_ownership_guard_removed" "test/phase3_branches_test.sh" '
p = root / "modules/bam_qc.oxoflow"
t = p.read_text()
rule = "biotype_multiqc"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "*) echo \"ERROR: refusing to clear path outside out_dir: $1\" >&2; exit 1 ;;"
new = "*) : ;;"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 71. phase-3 bam_qc dupradar forward strand maps to the wrong STRANDED code.
run_mutation "phase3_bamqc_dupr_strand_forward" "test/phase3_branches_test.sh" '
p = root / "modules/bam_qc.oxoflow"
t = p.read_text()
rule = "dupradar"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "forward) export STRANDED=1 ;;"
new = "forward) export STRANDED=2 ;;"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 72. phase-3 bam_qc qualimap_rnaseq changes the effective-memory heap formula.
run_mutation "phase3_bamqc_qualimap_heap_formula" "test/phase3_branches_test.sh" '
p = root / "modules/bam_qc.oxoflow"
t = p.read_text()
rule = "qualimap_rnaseq"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "XMX=$(( {effective_memory_mb} * 8 / 10 ))"
new = "XMX=$(( {effective_memory_mb} * 9 / 10 ))"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 73. phase-3 bam_qc junction_annotation rejects a legitimate empty BED.
run_mutation "phase3_bamqc_junction_empty_bed_rejected" "test/phase3_branches_test.sh" '
p = root / "modules/bam_qc.oxoflow"
t = p.read_text()
rule = "rseqc_junction_annotation"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "[ -f \"$PREFIX_ABS.junction.bed\" ] || { echo \"ERROR: junction_annotation.py produced no junction.bed for {sample}\" >&2; exit 1; }"
new = old.replace("[ -f \"$PREFIX_ABS.junction.bed\" ]", "[ -s \"$PREFIX_ABS.junction.bed\" ]", 1)
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 74. phase-3 alignment samtools_sort_hisat2 passes a workdir-relative reference.
run_mutation "phase3_alignment_sort_ref_relative" "test/phase3_branches_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
rule = "samtools_sort_hisat2"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "--reference \"$REF_ABS\""
new = "--reference \"results/reference/genome.fa\""
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 75. phase-3 alignment UMI primary shell drops the trim-gate input[2] guard.
run_mutation "phase3_alignment_umi_gate_guard_removed" "test/phase3_branches_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
rule = "bam_dedup_genome_umitools_primary"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "[ -f \"{input[2]}\" ] || { echo \"ERROR: input missing or empty: {input[2]}\" >&2; exit 1; }"
assert old in block, rule
block = block.replace(old, ":", 1)
p.write_text(t[:start] + block + t[end:])
'

# 76. phase-3 alignment UMI primary accepts unsupported grouping methods.
run_mutation "phase3_alignment_umi_method_validation_removed" "test/phase3_branches_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
rule = "bam_dedup_genome_umitools_primary"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "*) echo \"ERROR: unsupported umitools_grouping_method: {config.umitools_grouping_method}\" >&2; exit 1 ;;"
assert old in block, rule
block = block.replace(old, "*) ;;", 1)
p.write_text(t[:start] + block + t[end:])
'

# 77. phase-3 alignment UMI primary reads the input beside the workdir instead
# of the scratch symlink.
run_mutation "phase3_alignment_umi_scratch_input_bypassed" "test/phase3_branches_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
rule = "bam_dedup_genome_umitools_primary"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "-I \"$SCRATCH/input.bam\""
new = "-I \"$BAM_ABS\""
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 78. phase-3 alignment samtools_index_sorted changes the index thread count.
run_mutation "phase3_alignment_index_threads_mismatch" "test/phase3_branches_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
rule = "samtools_index_sorted"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "samtools index -@ 2 -o \"$SCRATCH/index.bai\" \"{input[0]}\""
new = "samtools index -@ 4 -o \"$SCRATCH/index.bai\" \"{input[0]}\""
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 79. phase-3 fastq fq_lint_raw rejects the tool legitimate empty output.
run_mutation "phase3_fastq_fq_lint_empty_rejected" "test/phase3_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
rule = "fq_lint_raw"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "[ -f \"$SCRATCH/{sample}.fq_lint.txt\" ]"
new = "[ -s \"$SCRATCH/{sample}.fq_lint.txt\" ]"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 80. phase-3 fastq fastqc_raw changes the fastqc thread flag.
run_mutation "phase3_fastq_fastqc_threads_mismatch" "test/phase3_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
rule = "fastqc_raw"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "--threads 2 --memory 6000"
new = "--threads 1 --memory 6000"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 81. phase-3 fastq fastqc_filtered_bbsplit drops the trim-gate input[2] guard.
run_mutation "phase3_fastq_filtered_gate_removed" "test/phase3_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
rule = "fastqc_filtered_bbsplit"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "[ -f \"{input[2]}\" ] || { echo \"ERROR: input missing or empty: {input[2]}\" >&2; exit 1; }"
assert old in block, rule
block = block.replace(old, ":", 1)
p.write_text(t[:start] + block + t[end:])
'

# 82. phase-3 fastq trimgalore passes wrong internal FastQC threads.
run_mutation "phase3_fastq_trimgalore_fastqc_args_dropped" "test/phase3_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
rule = "trimgalore"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "--fastqc_args \x27-t 8\x27"
new = "--fastqc_args \x27-t 4\x27"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 83. phase-3 prepare gffread_gtf copies gzip input without decompressing.
run_mutation "phase3_prepare_gffread_gz_cat" "test/phase3_branches_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
rule = "gffread_gtf"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "*.gz) gzip -dc \"{input[0]}\" > \"$SCRATCH/gffread_in.gff\" ;;"
new = "*.gz) cp \"{input[0]}\" \"$SCRATCH/gffread_in.gff\" ;;"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 84. phase-3 prepare fa_additional copies gzip additional FASTA without
# decompressing.
run_mutation "phase3_prepare_fa_additional_gz_cat" "test/phase3_branches_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
rule = "fa_additional"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "*.gz) gzip -dc \"{input[1]}\" >> \"$SCRATCH/genome_plain.fa\" ;;"
new = "*.gz) cat \"{input[1]}\" >> \"$SCRATCH/genome_plain.fa\" ;;"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 85. phase-3 prepare gtf_filter_pass drops stale-output clearing.
run_mutation "phase3_prepare_gtf_pass_stale_clear_removed" "test/phase3_branches_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
rule = "gtf_filter_pass"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "clear_rule_output \"{output[0]}\""
assert old in block, rule
block = block.replace(old, ":", 1)
p.write_text(t[:start] + block + t[end:])
'

# 86. phase-3 quant deseq2_qc_pseudo hardcodes VST on.
run_mutation "phase3_quant_deseq2_vst_hardcoded" "test/phase3_branches_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
rule = "deseq2_qc_pseudo"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "if [ \"{config.deseq2_vst}\" = \"true\" ]; then"
new = "if [ \"true\" = \"true\" ]; then"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 87. phase-3 quant tx2gene_pseudo drops the quantification-directory guard.
run_mutation "phase3_quant_tx2gene_missing_quant_guard" "test/phase3_branches_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
rule = "tx2gene_pseudo"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
lines = block.splitlines(True)
prefix = "[ -n \"$SELECTED\" ] || { echo \"ERROR: tx2gene_pseudo:"
hits = [i for i, line in enumerate(lines) if line.startswith(prefix)]
assert len(hits) == 1, rule
lines[hits[0]] = ":\n"
block = "".join(lines)
p.write_text(t[:start] + block + t[end:])
'

# 88. phase-3 quant summarizedexperiment_pseudo swaps positional assay names.
run_mutation "phase3_quant_summarized_assay_order_swapped" "test/phase3_branches_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
rule = "summarizedexperiment_pseudo"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "--assay-names counts,counts_length_scaled,counts_scaled,lengths,tpm"
new = "--assay-names counts,counts_scaled,counts_length_scaled,lengths,tpm"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 89. phase-3 quant transcriptome UMI stats writes the scratch index beside
# the input BAM instead of inside scratch.
run_mutation "phase3_quant_umi_stats_index_beside_input" "test/phase3_branches_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
rule = "bam_dedup_transcriptome_umitools_stats"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "samtools index -@ 2 -o \"$SCRATCH/input.bam.bai\" \"$SCRATCH/input.bam\""
new = "samtools index -@ 2 -o \"{input[0]}.bai\" \"$SCRATCH/input.bam\""
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 90. phase-3 main multiqc_custom_content leaks the staging directory on exit.
run_mutation "phase3_main_multiqc_stage_cleanup_removed" "test/phase3_branches_test.sh" '
p = root / "main.oxoflow"
t = p.read_text()
rule = "multiqc_custom_content"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "cleanup_multiqc_custom_content() { rm -rf \"$SCRATCH\"; if [ -n \"$STAGE_OUT\" ]; then rm -rf \"$STAGE_OUT\"; fi; }"
new = "cleanup_multiqc_custom_content() { rm -rf \"$SCRATCH\"; }"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 91. phase-3 main multiqc_custom_content weakens the asset non-empty guard.
run_mutation "phase3_main_multiqc_asset_guard_weakened" "test/phase3_branches_test.sh" '
p = root / "main.oxoflow"
t = p.read_text()
rule = "multiqc_custom_content"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "[ -s \"assets/multiqc/sample_status_header.txt\" ]"
new = "[ -f \"assets/multiqc/sample_status_header.txt\" ]"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 92. phase-3 main multiqc_custom_content stops replacing an OUTDIR symlink.
run_mutation "phase3_main_multiqc_outdir_symlink_guard_removed" "test/phase3_branches_test.sh" '
p = root / "main.oxoflow"
t = p.read_text()
rule = "multiqc_custom_content"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "if [ -L \"$OUTDIR\" ] || { [ -e \"$OUTDIR\" ] && [ ! -d \"$OUTDIR\" ]; }; then clear_rule_output \"$OUTDIR\"; fi"
assert old in block, rule
block = block.replace(old, ":", 1)
p.write_text(t[:start] + block + t[end:])
'

# 93. phase-3 main multiqc_custom_content hardcodes the engine version.
run_mutation "phase3_main_multiqc_engine_version_hardcoded" "test/phase3_branches_test.sh" '
p = root / "main.oxoflow"
t = p.read_text()
rule = "multiqc_custom_content"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "if command -v oxo-flow >/dev/null 2>&1; then"
new = "if false; then"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 94. phase-3 main multiqc_custom_content stages outside results/.
run_mutation "phase3_main_multiqc_stage_out_tmp" "test/phase3_branches_test.sh" '
p = root / "main.oxoflow"
t = p.read_text()
rule = "multiqc_custom_content"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "STAGE_OUT=$(mktemp -d \"$OUT_ROOT/.multiqc_custom_content.XXXXXX\")"
new = "STAGE_OUT=$(mktemp -d \"${TMPDIR:-/tmp}/multiqc_custom_content.XXXXXX\")"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 95. phase-3 static contract rejects a shell without strict mode.
run_mutation "phase3_static_strict_mode_removed" "test/phase3_branches_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
rule = "fastqc_raw"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "set -euo pipefail"
new = "# strict mode removed"
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 96. phase-3 plan matrix catches a disabled rule gate.
run_mutation "phase3_plan_rseqc_gate_removed" "test/phase3_branches_test.sh" '
p = root / "modules/bam_qc.oxoflow"
t = p.read_text()
rule = "rseqc_bam_stat"
start = t.index("name = \"" + rule + "\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "when = \"(!config.skip_qc) && ("
new = "when = \"(false) && ("
assert old in block, rule
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'


# 97. STAR builder drops the computed upstream --genomeSAindexNbases flag.
run_mutation "star_index_nbases_flag_dropped" "test/star_index_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
old = " --genomeSAindexNbases \"$NUM_BASES\""
assert old in t
p.write_text(t.replace(old, "", 1))
'

# 98. STAR builder derives --limitGenomeGenerateRAM from 80% instead of 90%.
run_mutation "star_index_limit_ram_formula_reverted" "test/star_index_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
old = "LIMIT_GENOME_GENERATE_RAM=$(( {effective_memory_mb} * 1048576 * 9 / 10 ))"
new = "LIMIT_GENOME_GENERATE_RAM=$(( {effective_memory_mb} * 1048576 * 8 / 10 ))"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 99. STAR builder reverts to the old 8 CPU / 16 GB resource request.
run_mutation "star_index_resources_underbudget" "test/star_index_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
start = t.index("name = \"star_index\"")
end = t.find("\n[[rules]]", start)
if end == -1:
    end = len(t)
block = t[start:end]
old = "threads = 12\nmemory = \"72G\""
new = "threads = 8\nmemory = \"16G\""
assert old in block
block = block.replace(old, new, 1)
p.write_text(t[:start] + block + t[end:])
'

# 100. mapped_gate.py treats the min_mapped_reads threshold as exclusive.
run_mutation "mapped_gate_threshold_exclusive" "test/trim_gate_test.py" '
p = root / "scripts/mapped_gate.py"
t = p.read_text()
old = "percent >= args.min_mapped_reads"
new = "percent > args.min_mapped_reads"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 101. mapped_gate.py defaults a missing STAR/Bowtie2 rate to passing.
run_mutation "mapped_gate_missing_star_default_pass" "test/trim_gate_test.py" '
p = root / "scripts/mapped_gate.py"
t = p.read_text()
old = "        return 0.0\n"
new = "        return 50.0\n"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 102. mapped_gate.py drops HISAT2 samples whose summary lacks a rate.
run_mutation "mapped_gate_hisat2_missing_filtered" "test/trim_gate_test.py" '
p = root / "scripts/mapped_gate.py"
t = p.read_text()
old = "    if percent is None:\n        value = 1\n"
new = "    if percent is None:\n        value = 0\n"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 103. A gated alignment rule loses its when-level mapped-read gate.
run_mutation "mapped_gate_static_rule_ungated" "test/trim_gate_test.py" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
old = " && (regex_extract(\x27logs/mapped_gate/{sample}.pass\x27, \x27([01])\x27, 1) == 1)"
assert old in t
p.write_text(t.replace(old, "", 1))
'

# 104. mapped_gate.py always writes a passing marker (engine-level leak).
run_mutation "mapped_gate_engine_leak" "test/trim_gate_test.py" '
p = root / "scripts/mapped_gate.py"
t = p.read_text()
old = "value = 1 if percent >= args.min_mapped_reads else 0"
new = "value = 1"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 105. tx2gene/tx2gene_rsem/tx2gene_pseudo ignore the trim-gate value.
run_mutation "tx2gene_ignores_trim_gate" "test/trim_gate_test.py" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "[ \"$(cat \"$trim\")\" = \"1\" ] || continue"
assert t.count(old) == 3, t.count(old)
p.write_text(t.replace(old, ":"))
'

# 106. tx2gene/tx2gene_rsem ignore the mapped-read gate value.
run_mutation "tx2gene_ignores_mapped_gate" "test/trim_gate_test.py" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "[ \"$(cat \"$mapped\")\" = \"1\" ] || continue"
assert t.count(old) >= 2, t.count(old)
p.write_text(t.replace(old, ":", 2))
'

# 107. MultiQC staging makes the HISAT2 summary log optional under hisat2.
run_mutation "stage_hisat2_summary_not_required" "test/multiqc_stage_test.sh" '
p = root / "scripts/stage_multiqc.sh"
t = p.read_text()
old = "if [ \"$ALIGNER\" = \"hisat2\" ] && [ \"$SKIP_ALIGNMENT\" != \"true\" ]; then"
new = "if false; then"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 108. MultiQC staging requires the Kraken2 report regardless of active mode.
run_mutation "stage_contaminant_kraken_ungated" "test/multiqc_stage_test.sh" '
p = root / "scripts/stage_multiqc.sh"
t = p.read_text()
old = "if [ \"$CONTAMINANT_SCREENING\" = \"kraken2\" ] && [ \"$SKIP_QC\" != \"true\" ]; then"
new = "if true; then"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 109. MultiQC staging mixes the Bracken abundance .tsv into the report.
run_mutation "stage_bracken_tsv_staged" "test/multiqc_stage_test.sh" '
p = root / "scripts/stage_multiqc.sh"
t = p.read_text()
old = "        contaminant_screening/bracken/*.tsv)\n            REQUIRED=0; REASON=\"Bracken abundance .tsv is not a MultiQC channel (upstream main.nf:764 mixes BRACKEN.out.txt, the kraken-style .kraken2.report_bracken.txt)\"\n"
new = "        contaminant_screening/bracken/*.tsv)\n            REQUIRED=1; REASON=\"Bracken abundance .tsv\"\n"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 110. MultiQC staging inverts the mapped-drop marker test.
run_mutation "stage_mapped_drop_disabled" "test/multiqc_stage_test.sh" '
p = root / "scripts/stage_multiqc.sh"
t = p.read_text()
old = "sample_mapped_dropped() {\n    local s=\"$1\"\n    local marker=\"logs/mapped_gate/$s.pass\"\n    local value=\"\"\n    [ -f \"$marker\" ] || return 1\n    IFS= read -r value < \"$marker\" || true\n    [ \"$value\" = \"0\" ]\n}"
new = old.replace("[ \"$value\" = \"0\" ]", "[ \"$value\" = \"1\" ]", 1)
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 111. MultiQC staging drops the pre-filter exemption for contaminant outputs.
run_mutation "stage_mapped_drop_prefilter_removed" "test/multiqc_stage_test.sh" '
p = root / "scripts/stage_multiqc.sh"
t = p.read_text()
old = "        contaminant_screening/*) return 0 ;;\n"
assert old in t
p.write_text(t.replace(old, "", 1))
'

# 112. Main MultiQC loses the HISAT2 summary gather input.
run_mutation "main_multiqc_hisat2_pattern_removed" "test/multiqc_stage_test.sh" '
p = root / "main.oxoflow"
t = p.read_text()
old = "    { pattern = \"{config.out_dir}/{config.aligner}/log/{sample}.hisat2.summary.log\", variables = { sample = \"config.samples_list\" } },\n"
assert t.count(old) == 3, t.count(old)
p.write_text(t.replace(old, "", 1))
'

# 113. Main MultiQC loses the contaminant-screening gather inputs.
run_mutation "main_multiqc_contaminant_patterns_removed" "test/multiqc_stage_test.sh" '
p = root / "main.oxoflow"
t = p.read_text()
for old in (
    "    { pattern = \"{config.out_dir}/contaminant_screening/kraken2/{sample}.kraken2.report.txt\", variables = { sample = \"config.samples_list\" } },\n",
    "    { pattern = \"{config.out_dir}/contaminant_screening/bracken/{sample}.kraken2.report_bracken.txt\", variables = { sample = \"config.samples_list\" } },\n",
    "    { pattern = \"{config.out_dir}/contaminant_screening/sylph/{sample}.sylphmpa\", variables = { sample = \"config.samples_list\" } },\n",
):
    assert t.count(old) == 2, old
    t = t.replace(old, "", 1)
p.write_text(t)
'

# 114. salmon_index stops passing the rendered -k flag to salmon index.
run_mutation "salmon_index_kmer_flag_dropped" "test/audit_fixes_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
lines = t.splitlines(True)
hits = [i for i, line in enumerate(lines) if line.strip().startswith("$KMER_FLAG ") and "GENCODE_FLAG" not in line]
assert len(hits) == 1, hits
lines[hits[0]] = ""
p.write_text("".join(lines))
'

# 115. salmon_quant accepts an invalid libtype instead of falling back to A.
run_mutation "salmon_libtype_invalid_no_fallback" "test/audit_fixes_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "            LIBTYPE=\"A\""
new = "            LIBTYPE=\"$CONFIGURED_LIBTYPE\""
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 116. Transcriptome UMI-tools writes its input BAI beside the shared BAM.
run_mutation "umi_transcriptome_index_beside_input" "test/branch_checks_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
old = "samtools index -@ 2 -o \"$SCRATCH/input.bam.bai\" \"$SCRATCH/input.bam\""
new = "samtools index -@ 2 -o \"{input[0]}.bai\" \"$SCRATCH/input.bam\""
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 117. umi_tools extract drops the --extract-method pass-through.
run_mutation "umitools_extract_method_flag_dropped" "test/branch_checks_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "    EXTRACT_METHOD_FLAG=\"--extract-method={config.umitools_extract_method}\""
new = "    EXTRACT_METHOD_FLAG=\"\""
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 118. umi_tools extract drops the --umi-separator pass-through.
run_mutation "umitools_extract_separator_flag_dropped" "test/branch_checks_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "    UMI_SEP_FLAG=\"--umi-separator={config.umitools_umi_separator}\""
new = "    UMI_SEP_FLAG=\"\""
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 119. umi_tools extract stops validating output gzip integrity.
run_mutation "umitools_extract_gzip_validation_removed" "test/branch_checks_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "    gzip -t \"$SCRATCH/$f\" || { echo \"ERROR: umi_tools extract produced an invalid gzip FASTQ for {sample}: $f\" >&2; exit 1; }\n"
assert old in t
p.write_text(t.replace(old, "    :\n", 1))
'

# 120. Non-primary genome umi_tools stops checking the input BAM.
run_mutation "umi_quickcheck_input_removed" "test/branch_checks_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
old = "samtools quickcheck \"$SCRATCH/input.bam\" || { echo \"ERROR: input BAM failed samtools quickcheck for {sample}\" >&2; exit 1; }\n"
assert old in t
p.write_text(t.replace(old, ":\n", 1))
'

# 121. Non-primary genome umi_tools stops checking the deduplicated BAM.
run_mutation "umi_quickcheck_output_removed" "test/branch_checks_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
old = "samtools quickcheck \"$SCRATCH/{sample}.markdup.sorted.bam\" || { echo \"ERROR: deduplicated BAM failed samtools quickcheck for {sample}\" >&2; exit 1; }\n"
assert old in t
p.write_text(t.replace(old, ":\n", 1))
'

# 122. Non-primary genome UMI-tools skips stale declared-output clearing.
run_mutation "umi_genome_umitools_stale_clear_removed" "test/branch_checks_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
rule = "bam_dedup_genome_umitools"
old = """clear_rule_output "{config.out_dir}/{config.aligner}/{sample}.markdup.sorted.bam"
mkdir -p "$(dirname "{config.out_dir}/{config.aligner}/umitools/genomic_dedup_log/{sample}.umi_dedup.sorted.log")"
clear_rule_output "{config.out_dir}/{config.aligner}/umitools/genomic_dedup_log/{sample}.umi_dedup.sorted.log"
"""
new = """mkdir -p "$(dirname "{config.out_dir}/{config.aligner}/umitools/genomic_dedup_log/{sample}.umi_dedup.sorted.log")"
"""
start = t.index("name = \"%s\"\n" % rule)
end = t.find("\n[[rules]]", start)
assert end > start
block = t[start:end]
assert block.count(old) == 1
p.write_text(t[:start] + block.replace(old, new, 1) + t[end:])
'

# 123. Transcriptome UMI-tools skips stale declared-output clearing.
run_mutation "umi_transcriptome_umitools_stale_clear_removed" "test/branch_checks_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
rule = "bam_dedup_transcriptome_umitools"
old = """clear_rule_output "{config.out_dir}/{config.aligner}/{sample}.umi_dedup.transcriptome.sorted.bam"
mkdir -p "$(dirname "{config.out_dir}/{config.aligner}/umitools/transcriptomic_dedup_log/{sample}.umi_dedup.transcriptome.sorted.log")"
clear_rule_output "{config.out_dir}/{config.aligner}/umitools/transcriptomic_dedup_log/{sample}.umi_dedup.transcriptome.sorted.log"
"""
new = """mkdir -p "$(dirname "{config.out_dir}/{config.aligner}/umitools/transcriptomic_dedup_log/{sample}.umi_dedup.transcriptome.sorted.log")"
"""
start = t.index("name = \"%s\"\n" % rule)
end = t.find("\n[[rules]]", start)
assert end > start
block = t[start:end]
assert block.count(old) == 1
p.write_text(t[:start] + block.replace(old, new, 1) + t[end:])
'

# 124. Genome UMICollapse skips stale declared-output clearing.
run_mutation "umi_genome_umicollapse_stale_clear_removed" "test/branch_checks_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
rule = "bam_dedup_genome_umicollapse"
old = """clear_rule_output "{config.out_dir}/{config.aligner}/{sample}.markdup.sorted.bam"
mkdir -p "$(dirname "{config.out_dir}/{config.aligner}/umicollapse/genomic_dedup_log/{sample}.umi_dedup.sorted_UMICollapse.log")"
clear_rule_output "{config.out_dir}/{config.aligner}/umicollapse/genomic_dedup_log/{sample}.umi_dedup.sorted_UMICollapse.log"
"""
new = """mkdir -p "$(dirname "{config.out_dir}/{config.aligner}/umicollapse/genomic_dedup_log/{sample}.umi_dedup.sorted_UMICollapse.log")"
"""
start = t.index("name = \"%s\"\n" % rule)
end = t.find("\n[[rules]]", start)
assert end > start
block = t[start:end]
assert block.count(old) == 1
p.write_text(t[:start] + block.replace(old, new, 1) + t[end:])
'

# 125. Transcriptome UMICollapse skips stale declared-output clearing.
run_mutation "umi_transcriptome_umicollapse_stale_clear_removed" "test/branch_checks_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
rule = "bam_dedup_transcriptome_umicollapse"
old = """clear_rule_output "{config.out_dir}/{config.aligner}/{sample}.umi_dedup.transcriptome.sorted.bam"
mkdir -p "$(dirname "{config.out_dir}/{config.aligner}/umicollapse/transcriptomic_dedup_log/{sample}.umi_dedup.transcriptome.sorted_UMICollapse.log")"
clear_rule_output "{config.out_dir}/{config.aligner}/umicollapse/transcriptomic_dedup_log/{sample}.umi_dedup.transcriptome.sorted_UMICollapse.log"
"""
new = """mkdir -p "$(dirname "{config.out_dir}/{config.aligner}/umicollapse/transcriptomic_dedup_log/{sample}.umi_dedup.transcriptome.sorted_UMICollapse.log")"
"""
start = t.index("name = \"%s\"\n" % rule)
end = t.find("\n[[rules]]", start)
assert end > start
block = t[start:end]
assert block.count(old) == 1
p.write_text(t[:start] + block.replace(old, new, 1) + t[end:])
'

# 126. Transcriptome UMI-tools drops both input and output samtools quickcheck.
run_mutation "umi_transcriptome_quickcheck_removed" "test/branch_checks_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
rule = "bam_dedup_transcriptome_umitools"
in_line = "samtools quickcheck \"$SCRATCH/input.bam\" || { echo \"ERROR: input BAM failed samtools quickcheck for {sample}\" >&2; exit 1; }\n"
out_line = "samtools quickcheck \"$SCRATCH/{sample}.umi_dedup.transcriptome.sorted.bam\" || { echo \"ERROR: deduplicated BAM failed samtools quickcheck for {sample}\" >&2; exit 1; }\n"
start = t.index("name = \"%s\"\n" % rule)
end = t.find("\n[[rules]]", start)
assert end > start
block = t[start:end]
assert block.count(in_line) == 1 and block.count(out_line) == 1
block = block.replace(in_line, ":\n", 1).replace(out_line, ":\n", 1)
p.write_text(t[:start] + block + t[end:])
'

# 127. Genome UMICollapse drops both input and output samtools quickcheck.
run_mutation "umi_genome_umicollapse_quickcheck_removed" "test/branch_checks_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
rule = "bam_dedup_genome_umicollapse"
in_line = "samtools quickcheck \"$SCRATCH/input.bam\" || { echo \"ERROR: input BAM failed samtools quickcheck for {sample}\" >&2; exit 1; }\n"
out_line = "samtools quickcheck \"$SCRATCH/{sample}.markdup.sorted.bam\" || { echo \"ERROR: deduplicated BAM failed samtools quickcheck for {sample}\" >&2; exit 1; }\n"
start = t.index("name = \"%s\"\n" % rule)
end = t.find("\n[[rules]]", start)
assert end > start
block = t[start:end]
assert block.count(in_line) == 1 and block.count(out_line) == 1
block = block.replace(in_line, ":\n", 1).replace(out_line, ":\n", 1)
p.write_text(t[:start] + block + t[end:])
'

# 128. Transcriptome UMICollapse drops both input and output samtools quickcheck.
run_mutation "umi_transcriptome_umicollapse_quickcheck_removed" "test/branch_checks_test.sh" '
p = root / "modules/quantification.oxoflow"
t = p.read_text()
rule = "bam_dedup_transcriptome_umicollapse"
in_line = "samtools quickcheck \"$SCRATCH/input.bam\" || { echo \"ERROR: input BAM failed samtools quickcheck for {sample}\" >&2; exit 1; }\n"
out_line = "samtools quickcheck \"$SCRATCH/{sample}.umi_dedup.transcriptome.sorted.bam\" || { echo \"ERROR: deduplicated BAM failed samtools quickcheck for {sample}\" >&2; exit 1; }\n"
start = t.index("name = \"%s\"\n" % rule)
end = t.find("\n[[rules]]", start)
assert end > start
block = t[start:end]
assert block.count(in_line) == 1 and block.count(out_line) == 1
block = block.replace(in_line, ":\n", 1).replace(out_line, ":\n", 1)
p.write_text(t[:start] + block + t[end:])
'

# 129. multiqc_custom_content drops the HISAT2 summary expand_inputs wiring.
run_mutation "multiqc_custom_hisat2_input_removed" "test/trim_gate_test.py" '
p = root / "main.oxoflow"
t = p.read_text()
old = """    # HISAT2 alignment summary (upstream getHisat2PercentMapped, workflows/rnaseq/main.nf:365):
    # keeping this in expand_inputs makes the DAG pull the HISAT2 alignment chain
    # even when a targeted run only requests multiqc_custom_content (e.g. with
    # skip_qc=true) and the fail_mapped table needs the real summary log.
    { pattern = "{config.out_dir}/{config.aligner}/log/{sample}.hisat2.summary.log", variables = { sample = "config.samples_list" } },
"""
assert t.count(old) == 1
p.write_text(t.replace(old, "", 1))
'

# 130. multiqc_custom_content silently skips a missing HISAT2 summary log.
run_mutation "multiqc_custom_hisat2_missing_log_skipped" "test/branch_checks_test.sh" '
p = root / "scripts/multiqc_custom_content.py"
t = p.read_text()
old = """            if args.aligner == "hisat2" and args.skip_alignment != "true":
                raise SystemExit(
                    f"ERROR: missing HISAT2 alignment summary log for {sid}: {hisat2_log}"
                )
            continue"""
new = """            continue"""
assert t.count(old) == 1
p.write_text(t.replace(old, new, 1))
'

# 131. multiqc_custom_content drops the --skip-alignment config plumbing.
run_mutation "multiqc_custom_skip_alignment_flag_dropped" "test/trim_gate_test.py" '
p = root / "main.oxoflow"
t = p.read_text()
old = "    --skip-alignment \"{config.skip_alignment}\" \\\n"
assert t.count(old) == 1, t.count(old)
p.write_text(t.replace(old, "", 1))
'

# 132. multiqc_custom_content accepts a malformed HISAT2 summary log.
run_mutation "multiqc_custom_hisat2_malformed_accepted" "test/branch_checks_test.sh" '
p = root / "scripts/multiqc_custom_content.py"
t = p.read_text()
old = """        if percent is None and args.aligner == "hisat2" and not star_log and args.skip_alignment != "true":
            raise SystemExit(
                f"ERROR: HISAT2 alignment summary log for {sid} has no \x27Overall alignment rate\x27 line: {log}"
            )
"""
new = """        pass
"""
assert t.count(old) == 1, t.count(old)
p.write_text(t.replace(old, new, 1))
'

# 133. UMI shells clear declared outputs only after input quickcheck (stale
# outputs survive an input-BAM quickcheck failure).
run_mutation "umi_input_quickcheck_before_stale_clear" "test/branch_checks_test.sh" '
targets = {
    "modules/alignment.oxoflow": [
        "bam_dedup_genome_umitools",
        "bam_dedup_genome_umicollapse",
    ],
    "modules/quantification.oxoflow": [
        "bam_dedup_transcriptome_umitools",
        "bam_dedup_transcriptome_umicollapse",
    ],
}
moved = 0
for rel, rules in targets.items():
    p = root / rel
    t = p.read_text()
    for rule in rules:
        start = t.index("name = \"%s\"\n" % rule)
        end = t.find("\n[[rules]]", start)
        if end == -1:
            end = len(t)
        assert end > start
        block = t[start:end]
        lines = block.splitlines(keepends=True)
        ci = next(i for i, line in enumerate(lines)
                  if line.startswith("mkdir -p \"$(dirname \"{config.out_dir}"))
        clear = lines[ci:ci + 4]
        assert len(clear) == 4 and clear[0].startswith("mkdir -p ") \
            and clear[1].startswith("clear_rule_output \"{config.out_dir}/") \
            and clear[2].startswith("mkdir -p ") \
            and clear[3].startswith("clear_rule_output \"{config.out_dir}/"), rule
        del lines[ci:ci + 4]
        qi = next(i for i, line in enumerate(lines)
                  if "samtools quickcheck \"$SCRATCH/input.bam\"" in line)
        lines[qi + 1:qi + 1] = clear
        t = t[:start] + "".join(lines) + t[end:]
        moved += 1
    p.write_text(t)
assert moved == 4, moved
'

while [ "${#PIDS[@]}" -gt 0 ]; do
    wait_one
done
# Fixed mutation-registry contract: deleting or disabling a run_mutation case
# must fail CI rather than silently lowering the expected caught count.
TOTAL_MUTATIONS=133
if [ "$CASE_INDEX" -ne "$TOTAL_MUTATIONS" ]; then
    fail "mutation registry has $CASE_INDEX cases, expected $TOTAL_MUTATIONS"
fi
EXPECTED=0
for ((i = 1; i <= TOTAL_MUTATIONS; i++)); do
    if [ $(( (i - 1) % SHARD_N )) -eq $((SHARD_K - 1)) ]; then
        EXPECTED=$((EXPECTED + 1))
    fi
done
if [ "$CAUGHT" -ne "$EXPECTED" ]; then
    fail "expected $EXPECTED mutations, caught $CAUGHT"
fi
if [ -n "$SHARD_SPEC" ]; then
    echo "  mutation_test PASS ($CAUGHT mutations caught in shard $SHARD_SPEC)"
else
    echo "  mutation_test PASS ($CAUGHT mutations caught)"
fi
