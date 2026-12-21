#!/usr/bin/env bash
# Acceptance test for the oxo-flow-rnaseq port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}

# The suite asserts `[run` plan states, but oxo-flow's freshness gate skips a
# rule when its complete output set already exists on disk. results/ is
# gitignored, so leftovers from a previous live run silently flip those
# assertions on re-runs (CI-fresh clones are unaffected) — start every suite
# from a clean slate.
rm -rf results .oxo-flow logs

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config"
# oxo-flow v0.11.0 prints the plan to stderr; capture both streams
"$OXO" dry-run main.oxoflow --samples first:1 > /tmp/oxo-dryrun-$$.txt 2>&1
grep -q "To execute:" /tmp/oxo-dryrun-$$.txt

echo "dry-run plan lines: $(wc -l < /tmp/oxo-dryrun-$$.txt)"

echo "==> DAG ordering: MultiQC rules come after their producers"
# The dry-run prints rules in DAG execution order ("  N. name  [run: ...]").
# multiqc has an input edge to every producer (featureCounts, RSeQC, Salmon,
# StringTie, DESeq2 QC) so it must be scheduled last; multiqc_custom_content
# must precede it. Regression guard for the {config.out_dir} expand_inputs
# wiring (literal-prefix patterns keep the DAG edges exact).
producers="bam_qc::featurecounts bam_qc::rseqc_bam_stat quantification::salmon_quant quantification::stringtie quantification::deseq2_qc"
for p in $producers; do
    pline=$(grep -nE "^  [0-9]+\. ${p}[^ ]*(  \[run.*)? *$" /tmp/oxo-dryrun-$$.txt | head -1 | cut -d: -f1 || true)
    [ -n "$pline" ] || { echo "producer rule '$p' missing from dry-run"; exit 1; }
    mline=$(grep -nE "^  [0-9]+\. multiqc(  \[run.*)? *$" /tmp/oxo-dryrun-$$.txt | head -1 | cut -d: -f1 || true)
    [ -n "$mline" ] || { echo "multiqc rule missing from dry-run"; exit 1; }
    [ "$pline" -lt "$mline" ] || { echo "multiqc scheduled before producer '$p' (line $pline vs $mline)"; exit 1; }
done
cc_line=$(grep -nE "^  [0-9]+\. multiqc_custom_content(  \[run.*)? *$" /tmp/oxo-dryrun-$$.txt | head -1 | cut -d: -f1 || true)
[ -n "$cc_line" ] || { echo "multiqc_custom_content rule missing from dry-run"; exit 1; }
[ "$cc_line" -lt "$mline" ] || { echo "multiqc_custom_content not scheduled before multiqc"; exit 1; }
echo "  multiqc_custom_content (line $cc_line) < multiqc (line $mline); all producers precede multiqc"

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow > /tmp/oxo-debug-$$.txt 2>&1
if grep -F -q '{sample}' /tmp/oxo-debug-$$.txt; then
    echo "unexpanded wildcards in debug output"
    rm -f /tmp/oxo-debug-$$.txt
    exit 1
fi

echo "==> debug: no shared fixed-name scratch or hardcoded Qualimap heap"
for pat in 'mkdir -p tmp' 'mkdir .tmp' 'TMPDIR=.tmp' 'TMP_DIR tmp' 'java-mem-size=29491M' 'temporary-folder ./tmp' '> stdout.txt' 'rm -rf bowtie2' 'mkdir bowtie2' 'rm -rf prefixed converted rrna_combined_dna.fasta bowtie2'; do
    if grep -F -q "$pat" /tmp/oxo-debug-$$.txt; then
        echo "rendered commands contain shared scratch / hardcoded heap: $pat"
        rm -f /tmp/oxo-debug-$$.txt
        exit 1
    fi
done
grep -F -q 'mktemp -d' /tmp/oxo-debug-$$.txt || { echo "per-instance mktemp scratch missing from debug output"; rm -f /tmp/oxo-debug-$$.txt; exit 1; }
for pat in 'mktemp -d "${TMPDIR:-/tmp}/bowtie2_index.XXXXXX"' 'mktemp -d "${TMPDIR:-/tmp}/bowtie2_rrna_index.XXXXXX"'; do
    grep -F -q "$pat" /tmp/oxo-debug-$$.txt || { echo "bowtie2 staging scratch missing: $pat"; rm -f /tmp/oxo-debug-$$.txt; exit 1; }
done
grep -F -q 'bash scripts/stage_multiqc.sh' /tmp/oxo-debug-$$.txt || { echo "MultiQC staging script not wired in rendered shells"; rm -f /tmp/oxo-debug-$$.txt; exit 1; }
rm -f /tmp/oxo-debug-$$.txt

echo "==> ribodetector branch: dry-run with remove_ribo_rna + ribo_removal_tool=ribodetector"
# Exclusive-gate sanity: flipping the ribo config to ribodetector must activate
# the seqkit_stats/ribodetector producers and the _ribodetector read-source
# twins instead of the default-path rules (no silent no-op like before the
# ribodetector wiring).
sed -e 's/^remove_ribo_rna = false$/remove_ribo_rna = true/' \
    -e 's/^ribo_removal_tool = "sortmerna"$/ribo_removal_tool = "ribodetector"/' \
    main.oxoflow > .ribodetector-test-tmp.oxoflow
grep -q '^remove_ribo_rna = true$' .ribodetector-test-tmp.oxoflow
grep -q '^ribo_removal_tool = "ribodetector"$' .ribodetector-test-tmp.oxoflow
trap 'rm -f .ribodetector-test-tmp.oxoflow' EXIT
"$OXO" dry-run .ribodetector-test-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-ribo-$$.txt 2>&1
# Plan lines instantiate wildcards (e.g. fastq_qc::ribodetector_samples_S1),
# so match rule-name prefixes and require [run state for the positive checks.
grep -qE "^  [0-9]+\. fastq_qc::seqkit_stats[^ ]*  \[run" /tmp/oxo-dryrun-ribo-$$.txt \
    || { echo "ribodetector branch: seqkit_stats not scheduled"; cat /tmp/oxo-dryrun-ribo-$$.txt | tail -30; exit 1; }
grep -qE "^  [0-9]+\. fastq_qc::ribodetector[^ ]*  \[run" /tmp/oxo-dryrun-ribo-$$.txt \
    || { echo "ribodetector branch: ribodetector not scheduled"; exit 1; }
if grep -qE "^  [0-9]+\. fastq_qc::sortmerna[^ ]*  \[run" /tmp/oxo-dryrun-ribo-$$.txt; then
    echo "ribodetector branch: sortmerna unexpectedly scheduled"; exit 1
fi
seq_line=$(grep -nE "^  [0-9]+\. fastq_qc::seqkit_stats[^ ]*  \[run" /tmp/oxo-dryrun-ribo-$$.txt | head -1 | cut -d: -f1)
rd_line=$(grep -nE "^  [0-9]+\. fastq_qc::ribodetector[^ ]*  \[run" /tmp/oxo-dryrun-ribo-$$.txt | head -1 | cut -d: -f1)
[ "$seq_line" -lt "$rd_line" ] || { echo "ribodetector scheduled before seqkit_stats (line $rd_line vs $seq_line)"; exit 1; }
rm -f .ribodetector-test-tmp.oxoflow
trap - EXIT
echo "  seqkit_stats (line $seq_line) < ribodetector (line $rd_line); sortmerna off"

echo "==> Contaminant screening branch: dry-run with contaminant_screening"
# Upstream workflows/rnaseq/main.nf: params.contaminant_screening in
# ['kraken2','kraken2_bracken','sylph'] (default null) selects the branch,
# reading post-trim reads (params.contaminant_screening_input; the port
# fixes it to 'trimmed' — STAR unmapped-reads emission is not ported).
sed -e 's/^contaminant_screening = ""$/contaminant_screening = "kraken2_bracken"/' \
    -e 's/^kraken_db = ""$/kraken_db = "test\/fixtures\/db"/' \
    main.oxoflow > .cs-test-tmp.oxoflow
trap 'rm -f .cs-test-tmp.oxoflow' EXIT
"$OXO" dry-run .cs-test-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-cs-$$.txt 2>&1
grep -qE "^  [0-9]+\. contaminant::kraken2_samples[^ ]*  \[run" /tmp/oxo-dryrun-cs-$$.txt \
    || { echo "contaminant branch: kraken2 not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. contaminant::bracken_samples[^ ]*  \[run" /tmp/oxo-dryrun-cs-$$.txt \
    || { echo "contaminant branch: bracken not scheduled"; exit 1; }
if grep -qE "^  [0-9]+\. (bam_qc|fastq_qc)::(sortmerna|bbsplit)[^ ]*  \[run" /tmp/oxo-dryrun-cs-$$.txt; then
    echo "contaminant branch: unexpected ribo/bbsplit rule scheduled"; exit 1
fi
rm -f .cs-test-tmp.oxoflow
trap - EXIT

# sylph variant — sylph_db + sylph_taxonomy flip the branch to SYLPH_PROFILE
# + SYLPHTAX_TAXPROF and kraken2 must not schedule.
sed -e 's/^contaminant_screening = ""$/contaminant_screening = "sylph"/' \
    -e 's/^sylph_db = ""$/sylph_db = "test\/fixtures\/sylph.db"/' \
    -e 's/^sylph_taxonomy = ""$/sylph_taxonomy = "test\/fixtures\/taxonomy.json"/' \
    main.oxoflow > .cs-sylph-test-tmp.oxoflow
trap 'rm -f .cs-sylph-test-tmp.oxoflow' EXIT
"$OXO" dry-run .cs-sylph-test-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-cs-sylph-$$.txt 2>&1
grep -qE "^  [0-9]+\. contaminant::sylph_profile_samples[^ ]*  \[run" /tmp/oxo-dryrun-cs-sylph-$$.txt \
    || { echo "contaminant branch (sylph): sylph_profile not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. contaminant::sylphtax_taxprof_samples[^ ]*  \[run" /tmp/oxo-dryrun-cs-sylph-$$.txt \
    || { echo "contaminant branch (sylph): sylphtax_taxprof not scheduled"; exit 1; }
if grep -qE "^  [0-9]+\. contaminant::kraken2_samples[^ ]*  \[run" /tmp/oxo-dryrun-cs-sylph-$$.txt; then
    echo "contaminant branch (sylph): kraken2 unexpectedly scheduled"; exit 1
fi
rm -f .cs-sylph-test-tmp.oxoflow
trap - EXIT
# Default config: no screening rule may run (guard against regressions).
if grep -qE "^  [0-9]+\. contaminant::(kraken2|bracken|sylph)[^ ]*  \[run" /tmp/oxo-dryrun-$$.txt; then
    echo "contaminant branch: rule scheduled with default config"; exit 1
fi
echo "  kraken2_bracken + sylph branches on when configured; off by default"

echo "==> MultiQC staging: fail-closed core, optional/conditional skip"
bash test/multiqc_stage_test.sh

echo "==> MultiQC publish: idempotent rerun and stale nested debris cleanup"
bash test/multiqc_publish_test.sh "$OXO"

echo "==> Environment pin audit + full container sweep"
python3 test/env_audit.py

echo "==> R scripts: deseq2 degenerate inputs, wrapper, SummarizedExperiment assay mapping"
bash test/r_scripts_test.sh "$OXO"

echo "==> STAR index builder: config-driven reference, stale/failure/user-index branches"
bash test/star_index_test.sh "$OXO"

echo "==> fastq QC gates + skip_trimming/skip_markduplicates rewiring"
bash test/fastq_gate_test.sh "$OXO"

echo "==> Chain-wide min_trimmed_reads drop gate (marker rule, low-read run, mutation)"
bash test/trim_gate_test.sh "$OXO"

echo "==> Branch/config sweep: UMI knobs, contaminant guard, HISAT2 strand, MultiQC custom content, fail-closed scripts"
bash test/branch_checks_test.sh "$OXO"

echo "==> G1 audit-fix executed tests (gencode, STAR guard, strandedness, UMI, Salmon, Kallisto, StringTie)"
bash test/audit_fixes_test.sh "$OXO"

echo "==> Round-2 audit sweep: staging ownership guards, invalid strandedness, GENCODE branches, all Salmon failure copies"
bash test/audit_sweep_test.sh "$OXO"

echo "==> Mutation self-tests (each reintroduced defect must be caught)"
bash test/mutation_test.sh "$OXO"

echo "PASS"
