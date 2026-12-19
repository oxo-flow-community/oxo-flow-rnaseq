#!/usr/bin/env bash
# Mutation self-tests: each mutation reintroduces an audited defect in a
# throwaway copy of the repo; the targeted executed test MUST fail.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
OXO=${1:-${OXO:-oxo-flow}}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
fail() { echo "FAIL [mutation]: $*" >&2; exit 1; }

copy_repo() {
    local dest="$1"
    cp -R "$ROOT/." "$dest/"
    rm -rf "$dest/.git" "$dest/results" "$dest/.oxo-flow" "$dest/logs"
}

run_mutation() {
    local name="$1" test_script="$2" mutator="$3"
    local dir="$TMP/$name"
    mkdir -p "$dir"
    copy_repo "$dir"
    python3 - "$dir" <<PY
import pathlib, sys
root = pathlib.Path(sys.argv[1])
$mutator
PY
    set +e
    bash "$dir/$test_script" "$OXO" > "$dir/test.out" 2>&1
    rc=$?
    set -e
    if [ "$rc" -eq 0 ]; then
        cat "$dir/test.out" >&2
        fail "mutation '$name' was NOT caught by $test_script"
    fi
    echo "  mutation caught: $name ($test_script rc=$rc)"
}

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
old = "reads_count(\x27{config.out_dir}/bbsplit/{sample}_primary_2.fastq.gz\x27)"
new = "reads_count(\x27{config.out_dir}/trimgalore/{sample}_trimmed_2_val_2.fq.gz\x27)"
assert old in t
p.write_text(t.replace(old, new, 1))
'

# 3. STAR builder drops stale-output cleanup (stale index file survives).
run_mutation "star_index_no_stale_cleanup" "test/star_index_test.sh" '
p = root / "modules/prepare_genome.oxoflow"
t = p.read_text()
needle = "rm -rf {config.out_dir}/reference/star_index\nif [ -n"
assert needle in t
p.write_text(t.replace(needle, "if [ -n", 1))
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
run_mutation "fastqc_gate_bypass_removed" "test/fastq_gate_test.sh" '
p = root / "modules/fastq_qc.oxoflow"
t = p.read_text()
old = "(config.skip_trimming || reads_count(\x27{config.out_dir}/bbsplit/{sample}_primary_2.fastq.gz\x27) >= config.min_trimmed_reads)"
new = "(reads_count(\x27{config.out_dir}/bbsplit/{sample}_primary_2.fastq.gz\x27) >= config.min_trimmed_reads)"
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

echo "  mutation_test PASS (13 mutations caught)"
