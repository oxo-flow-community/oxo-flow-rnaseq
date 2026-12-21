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
old = "cp {config.out_dir}/{config.aligner}/{sample}/aux_info/meta_info.json {config.out_dir}/{config.aligner}/{sample}_meta_info.json\n"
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
old = "cp {config.out_dir}/{config.pseudo_aligner}/{sample}/aux_info/meta_info.json {config.out_dir}/{config.pseudo_aligner}/{sample}_meta_info.json\n"
assert old in t
p.write_text(t.replace(old, "", 1))
'

# 34. Chain-wide min_trimmed_reads gate removed from the aligner: a low-read
#     sample leaks into alignment and the executed drop test must catch it.
run_mutation "trim_gate_chain_wide_align_gate_removed" "test/trim_gate_test.sh" '
p = root / "modules/alignment.oxoflow"
t = p.read_text()
old = "when = \"(config.aligner == \x27star_salmon\x27 && !config.skip_alignment && config.skip_bbsplit && !config.remove_ribo_rna) && (regex_extract(\x27logs/trim_gate/{sample}.pass\x27, \x27([01])\x27, 1) == 1)\""
new = "when = \"(config.aligner == \x27star_salmon\x27 && !config.skip_alignment && config.skip_bbsplit && !config.remove_ribo_rna)\""
assert old in t, "star_align gated when missing"
p.write_text(t.replace(old, new, 1))
'

echo "  mutation_test PASS (34 mutations caught)"
