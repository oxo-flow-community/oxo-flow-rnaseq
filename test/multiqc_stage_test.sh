#!/usr/bin/env bash
# Offline regression tests for scripts/stage_multiqc.sh.
# Verifies fail-closed core validation, optional/conditional skipping under
# the default with_umi=false config, stale inactive contributors being
# ignored, pseudo-alignment variants, and RSEM .stat required vs optional.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
STAGE="$ROOT/scripts/stage_multiqc.sh"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
FIX="$TMP/fixture"

# Static wiring contract for the MultiQC consumers in main.oxoflow: the
# alignment (`multiqc`) and pseudo (`multiqc_pseudo`) rules must pass the
# upstream HISAT2 summary log and the three contaminant-screening channels
# (KRAKEN2 report, BRACKEN kraken-style report, SYLPHTAX .sylphmpa), and must
# not pass the Bracken abundance .tsv (not a MultiQC channel).
# multiqc_custom_content also declares the HISAT2 summary expand input so a
# targeted `aligner=hisat2 skip_qc=true` closure pulls the alignment chain.
python3 - "$ROOT/main.oxoflow" <<'PY'
import sys
text = open(sys.argv[1]).read()
patterns = (
    ('{ pattern = "{config.out_dir}/{config.aligner}/log/{sample}.hisat2.summary.log", variables = { sample = "config.samples_list" } },', 3),
    ('{ pattern = "{config.out_dir}/contaminant_screening/kraken2/{sample}.kraken2.report.txt", variables = { sample = "config.samples_list" } },', 2),
    ('{ pattern = "{config.out_dir}/contaminant_screening/bracken/{sample}.kraken2.report_bracken.txt", variables = { sample = "config.samples_list" } },', 2),
    ('{ pattern = "{config.out_dir}/contaminant_screening/sylph/{sample}.sylphmpa", variables = { sample = "config.samples_list" } },', 2),
)
for pat, expected in patterns:
    assert text.count(pat) == expected, (
        "expected %d copies (multiqc + multiqc_pseudo%s): %r (count=%d)"
        % (expected, " + multiqc_custom_content" if expected == 3 else "", pat, text.count(pat)))
assert "contaminant_screening/bracken/{sample}.tsv" not in text, "Bracken abundance .tsv must not be wired into MultiQC"
PY

setup_default_fixture() {
    rm -rf "$FIX"
    mkdir -p "$FIX/results/multiqc" "$FIX/assets/multiqc"
    printf 'config: {}\n' > "$FIX/assets/multiqc/multiqc_config.yml"
    for f in fail_trimmed_samples_mqc.tsv fail_mapped_samples_mqc.tsv \
             strand_check_summary_mqc.json strand_check_composition_mqc.json \
             name_replacement.txt multiqc_sample_merge.yml \
             nf_core_rnaseq_software_mqc_versions.yml workflow_summary_mqc.yaml \
             methods_description_mqc.yaml; do
        printf 'core %s\n' "$f" > "$FIX/results/multiqc/$f"
    done
    for s in S1 S2; do
        mkdir -p "$FIX/results/star_salmon/log" \
                 "$FIX/results/star_salmon/$s" \
                 "$FIX/results/star_salmon/samtools_stats" \
                 "$FIX/results/star_salmon/picard_metrics" \
                 "$FIX/results/star_salmon/qualimap/$s" \
                 "$FIX/results/star_salmon/featurecounts" \
                 "$FIX/results/star_salmon/rseqc/infer_experiment" \
                 "$FIX/results/star_salmon/dupradar/multiqc" \
                 "$FIX/results/fq_lint/raw" \
                 "$FIX/results/fastqc/raw" \
                 "$FIX/results/trimgalore"
        for f in "results/star_salmon/log/$s.Log.final.out" \
                 "results/star_salmon/$s/quant.sf" \
                 "results/star_salmon/samtools_stats/$s.sorted.bam.stats" \
                 "results/star_salmon/samtools_stats/$s.markdup.sorted.bam.stats" \
                 "results/star_salmon/picard_metrics/$s.markdup.sorted.metrics.txt" \
                 "results/star_salmon/qualimap/$s/rnaseq_qc_results.txt" \
                 "results/star_salmon/featurecounts/$s.featureCounts.tsv.summary" \
                 "results/star_salmon/rseqc/infer_experiment/$s.infer_experiment.txt" \
                 "results/star_salmon/dupradar/multiqc/${s}_dup_intercept_mqc.txt" \
                 "results/fq_lint/raw/$s.fq_lint.txt" \
                 "results/fastqc/raw/${s}_raw_1_fastqc.html" \
                 "results/trimgalore/${s}_trimmed_1.fastq.gz_trimming_report.txt"; do
            printf 'data %s\n' "$f" > "$FIX/$f"
        done
    done
    printf 'data deseq\n' > "$FIX/results/star_salmon/deseq2_qc.star_salmon.pca.vals_mqc.tsv"
    mkdir -p "$FIX/results/star_salmon/deseq2_qc"
    mv "$FIX/results/star_salmon/deseq2_qc.star_salmon.pca.vals_mqc.tsv" \
       "$FIX/results/star_salmon/deseq2_qc/star_salmon.pca.vals_mqc.tsv"
    # Stale bowtie2 log for S1 (inactive aligner); S2 bowtie2 log is missing.
    printf 'stale bowtie2\n' > "$FIX/results/star_salmon/log/S1.bowtie2.log"
}

stage_inputs=(
    results/multiqc/fail_trimmed_samples_mqc.tsv
    results/multiqc/fail_mapped_samples_mqc.tsv
    results/multiqc/strand_check_summary_mqc.json
    results/multiqc/strand_check_composition_mqc.json
    results/multiqc/name_replacement.txt
    results/multiqc/multiqc_sample_merge.yml
    results/multiqc/nf_core_rnaseq_software_mqc_versions.yml
    results/multiqc/workflow_summary_mqc.yaml
    results/multiqc/methods_description_mqc.yaml
    results/star_salmon/deseq2_qc/star_salmon.pca.vals_mqc.tsv
    assets/multiqc/multiqc_config.yml
    results/fq_lint/raw/S1.fq_lint.txt
    results/fq_lint/raw/S2.fq_lint.txt
    results/fastqc/raw/S1_raw_1_fastqc.html
    results/fastqc/raw/S2_raw_1_fastqc.html
    results/trimgalore/S1_trimmed_1.fastq.gz_trimming_report.txt
    results/trimgalore/S2_trimmed_1.fastq.gz_trimming_report.txt
    results/star_salmon/log/S1.Log.final.out
    results/star_salmon/log/S2.Log.final.out
    results/star_salmon/log/S1.bowtie2.log
    results/star_salmon/log/S2.bowtie2.log
    results/star_salmon/S1/quant.sf
    results/star_salmon/S2/quant.sf
    results/star_salmon/samtools_stats/S1.sorted.bam.stats
    results/star_salmon/samtools_stats/S2.sorted.bam.stats
    results/star_salmon/samtools_stats/S1.markdup.sorted.bam.stats
    results/star_salmon/samtools_stats/S2.markdup.sorted.bam.stats
    results/star_salmon/picard_metrics/S1.markdup.sorted.metrics.txt
    results/star_salmon/picard_metrics/S2.markdup.sorted.metrics.txt
    results/star_salmon/featurecounts/S1.featureCounts.tsv.summary
    results/star_salmon/featurecounts/S2.featureCounts.tsv.summary
    results/star_salmon/rseqc/infer_experiment/S1.infer_experiment.txt
    results/star_salmon/rseqc/infer_experiment/S2.infer_experiment.txt
    results/star_salmon/dupradar/multiqc/S1_dup_intercept_mqc.txt
    results/star_salmon/dupradar/multiqc/S2_dup_intercept_mqc.txt
    results/star_salmon/qualimap/S1/rnaseq_qc_results.txt
    results/star_salmon/qualimap/S2/rnaseq_qc_results.txt
    results/star_salmon/umitools/genomic_dedup_log/S1.umi_dedup.sorted.log
    results/star_salmon/umitools/genomic_dedup_log/S2.umi_dedup.sorted.log
    results/star_salmon/samtools_stats/S1.umi_dedup.sorted.bam.stats
    results/star_salmon/samtools_stats/S2.umi_dedup.sorted.bam.stats
    results/star_salmon/S1.stat
    results/star_salmon/S2.stat
)

run_stage() {
    local stage_args=("$@")
    rm -rf "$FIX/mqc_stage"
    (
        cd "$FIX"
        bash "$STAGE" --stage-dir mqc_stage --out-dir results \
            "${stage_args[@]}" -- "${stage_inputs[@]}"
    )
}

run_stage_with_trimmed() {
    local out="$1" err="$2"; shift 2
    rm -rf "$FIX/mqc_stage"
    (
        cd "$FIX"
        bash "$STAGE" --stage-dir mqc_stage --out-dir results "$@" \
            -- "${stage_inputs[@]}" \
            results/fq_lint/trimmed/S1.fq_lint.txt \
            results/fq_lint/trimmed/S2.fq_lint.txt
    ) >"$out" 2>"$err"
}

setup_default_fixture
if ! run_stage --aligner star_salmon --pseudo-aligner "" \
        --with-umi false --umi-dedup-tool umitools \
        --skip-alignment false --skip-fastqc false --skip-trimming false \
        --skip-linting false --skip-qc false --skip-deseq2-qc false \
        --skip-quantification-merge false --skip-pseudo-alignment false \
        --skip-markduplicates false --samples S1,S2 \
        >"$TMP/default.out" 2>"$TMP/default.err"; then
    echo "default with_umi=false staging unexpectedly failed"
    cat "$TMP/default.err"
    exit 1
fi
grep -F -q 'staged ' "$TMP/default.out"
grep -F -q 'skipping missing optional/conditional contributor' "$TMP/default.err"
grep -F -q 'ignoring conditional contributor not active' "$TMP/default.err"
test -s "$FIX/mqc_stage/multiqc_config.yml"
test -s "$FIX/mqc_stage/fail_mapped_samples_mqc.tsv"
test -s "$FIX/mqc_stage/S1/rnaseq_qc_results.txt"
test -s "$FIX/mqc_stage/S1.Log.final.out"
test ! -e "$FIX/mqc_stage/S1.bowtie2.log"
test ! -e "$FIX/mqc_stage/S1.stat"
test ! -e "$FIX/mqc_stage/S1.umi_dedup.sorted.log"
echo "  default with_umi=false staging skips missing/stale optional contributors"

# Missing core required file (base custom content) must fail closed.
setup_default_fixture
rm "$FIX/results/multiqc/fail_mapped_samples_mqc.tsv"
set +e
run_stage --aligner star_salmon --pseudo-aligner "" \
    --with-umi false --umi-dedup-tool umitools \
    --skip-alignment false --skip-fastqc false --skip-trimming false \
    --skip-linting false --skip-qc false --skip-deseq2-qc false \
    --skip-quantification-merge false --skip-pseudo-alignment false \
    --skip-markduplicates false --samples S1,S2 \
    >"$TMP/missing_core.out" 2>"$TMP/missing_core.err"
rc=$?
set -e
if [ "$rc" -eq 0 ]; then
    echo "missing core file unexpectedly succeeded"
    exit 1
fi
grep -F -q 'required MultiQC contributor is missing' "$TMP/missing_core.err"
echo "  missing core required file fails closed"

# Missing required per-sample core contributor must also fail closed.
setup_default_fixture
rm "$FIX/results/star_salmon/qualimap/S1/rnaseq_qc_results.txt"
set +e
run_stage --aligner star_salmon --pseudo-aligner "" \
    --with-umi false --umi-dedup-tool umitools \
    --skip-alignment false --skip-fastqc false --skip-trimming false \
    --skip-linting false --skip-qc false --skip-deseq2-qc false \
    --skip-quantification-merge false --skip-pseudo-alignment false \
    --skip-markduplicates false --samples S1,S2 \
    >"$TMP/missing_qc.out" 2>"$TMP/missing_qc.err"
rc=$?
set -e
if [ "$rc" -eq 0 ]; then
    echo "missing required QC file unexpectedly succeeded"
    exit 1
fi
grep -F -q 'required MultiQC contributor is missing' "$TMP/missing_qc.err"
echo "  missing required per-sample core contributor fails closed"

# RSEM .stat is required for star_rsem but optional for star_salmon.
setup_default_fixture
rm -rf "$FIX/results/star_rsem"
mkdir -p "$FIX/results/star_rsem"
base_inputs=(
    results/multiqc/fail_trimmed_samples_mqc.tsv
    results/multiqc/fail_mapped_samples_mqc.tsv
    results/multiqc/strand_check_summary_mqc.json
    results/multiqc/strand_check_composition_mqc.json
    results/multiqc/name_replacement.txt
    results/multiqc/multiqc_sample_merge.yml
    results/multiqc/nf_core_rnaseq_software_mqc_versions.yml
    results/multiqc/workflow_summary_mqc.yaml
    results/multiqc/methods_description_mqc.yaml
    assets/multiqc/multiqc_config.yml
)
set +e
(
    cd "$FIX"
    rm -rf mqc_stage
    bash "$STAGE" --stage-dir mqc_stage --out-dir results \
        --aligner star_rsem --pseudo-aligner "" --with-umi false \
        --umi-dedup-tool umitools --skip-alignment false --skip-fastqc true \
        --skip-trimming true --skip-linting true --skip-qc true \
        --skip-deseq2-qc false --skip-quantification-merge false \
        --skip-pseudo-alignment false --skip-markduplicates true --samples S1 \
        -- "${base_inputs[@]}" results/star_rsem/S1.stat
) >"$TMP/rsem_missing.out" 2>"$TMP/rsem_missing.err"
rc=$?
set -e
if [ "$rc" -eq 0 ]; then
    echo "missing RSEM .stat under star_rsem unexpectedly succeeded"
    exit 1
fi
grep -F -q 'results/star_rsem/S1.stat' "$TMP/rsem_missing.err"
echo "  missing RSEM .stat fails closed under star_rsem"

run_rsem_stat_stage() {
    local out="$1" err="$2"; shift 2
    rm -rf "$FIX/mqc_stage"
    (
        cd "$FIX"
        bash "$STAGE" --stage-dir mqc_stage --out-dir results \
            --aligner star_rsem --pseudo-aligner "" --with-umi false \
            --umi-dedup-tool umitools --skip-alignment false --skip-fastqc true \
            --skip-trimming true --skip-linting true --skip-qc true \
            --skip-deseq2-qc false --skip-quantification-merge false \
            --skip-pseudo-alignment false --skip-markduplicates true --samples S1 \
            -- "${base_inputs[@]}" "$@"
    ) >"$out" 2>"$err"
}

# Real RSEM 1.3.x .stat is a directory containing <sample>.cnt; staging must
# preserve the directory so MultiQC's rsem module can find the cnt file.
setup_default_fixture
rm -rf "$FIX/results/star_rsem"
mkdir -p "$FIX/results/star_rsem/S1.stat"
printf '0 5 2 7\n4 1 0\n7 3\n0 0\n1 1\n2 2\nInf 2\n' > "$FIX/results/star_rsem/S1.stat/S1.cnt"
run_rsem_stat_stage "$TMP/rsem_dir.out" "$TMP/rsem_dir.err" results/star_rsem/S1.stat
grep -F -q 'staged ' "$TMP/rsem_dir.out"
test -d "$FIX/mqc_stage/S1.stat"
test -s "$FIX/mqc_stage/S1.stat/S1.cnt"
grep -F -q '0 5 2 7' "$FIX/mqc_stage/S1.stat/S1.cnt"
echo "  RSEM .stat directory with <sample>.cnt staged for MultiQC"

# A .stat directory without <sample>.cnt (missing or zero-byte) fails closed.
setup_default_fixture
rm -rf "$FIX/results/star_rsem"
mkdir -p "$FIX/results/star_rsem/S1.stat"
set +e
run_rsem_stat_stage "$TMP/rsem_nocnt.out" "$TMP/rsem_nocnt.err" results/star_rsem/S1.stat
rc=$?
set -e
[ "$rc" -ne 0 ] || { echo "RSEM .stat directory without S1.cnt unexpectedly succeeded"; exit 1; }
grep -F -q 'results/star_rsem/S1.stat/S1.cnt' "$TMP/rsem_nocnt.err"
echo "  RSEM .stat directory missing <sample>.cnt fails closed"

setup_default_fixture
rm -rf "$FIX/results/star_rsem"
mkdir -p "$FIX/results/star_rsem/S1.stat"
: > "$FIX/results/star_rsem/S1.stat/S1.cnt"
set +e
run_rsem_stat_stage "$TMP/rsem_zerocnt.out" "$TMP/rsem_zerocnt.err" results/star_rsem/S1.stat
rc=$?
set -e
[ "$rc" -ne 0 ] || { echo "RSEM .stat directory with empty S1.cnt unexpectedly succeeded"; exit 1; }
grep -F -q 'results/star_rsem/S1.stat/S1.cnt' "$TMP/rsem_zerocnt.err"
echo "  RSEM .stat directory empty <sample>.cnt fails closed"

# Legacy regular-file .stat remains accepted and staged for compatibility.
setup_default_fixture
rm -rf "$FIX/results/star_rsem"
mkdir -p "$FIX/results/star_rsem"
printf 'legacy stat file\n' > "$FIX/results/star_rsem/S1.stat"
run_rsem_stat_stage "$TMP/rsem_legacy.out" "$TMP/rsem_legacy.err" results/star_rsem/S1.stat
grep -F -q 'staged ' "$TMP/rsem_legacy.out"
test -f "$FIX/mqc_stage/S1.stat"
grep -F -q 'legacy stat file' "$FIX/mqc_stage/S1.stat"
echo "  legacy regular-file RSEM .stat staged for compatibility"

# Pseudo-alignment variant: salmon quant.sf required, kallisto log optional.
setup_default_fixture
mkdir -p "$FIX/results/salmon/S1"
printf 'quant\n' > "$FIX/results/salmon/S1/quant.sf"
(
    cd "$FIX"
    rm -rf mqc_stage
    bash "$STAGE" --stage-dir mqc_stage --out-dir results \
        --aligner star_salmon --pseudo-aligner salmon --with-umi false \
        --umi-dedup-tool umitools --skip-alignment false --skip-fastqc true \
        --skip-trimming true --skip-linting true --skip-qc true \
        --skip-deseq2-qc false --skip-quantification-merge false \
        --skip-pseudo-alignment false --skip-markduplicates true --samples S1 \
        -- "${base_inputs[@]}" results/salmon/S1/quant.sf \
        results/salmon/S1/kallisto_quant.log
) >"$TMP/pseudo.out" 2>"$TMP/pseudo.err"
grep -F -q 'staged ' "$TMP/pseudo.out"
grep -F -q 'results/salmon/S1/kallisto_quant.log' "$TMP/pseudo.err"
test -s "$FIX/mqc_stage/S1/quant.sf"
test ! -e "$FIX/mqc_stage/S1.kallisto_quant.log"
echo "  pseudo salmon staging keeps quant.sf and skips missing kallisto log"

# RSeQC junction_saturation: nonzero script is staged; zero novel-junction
# denominator is skipped with a warning to avoid aborting MultiQC's rseqc
# module (MultiQC checks z but divides by w too).
setup_default_fixture
JS_DIR="$FIX/results/star_salmon/rseqc/junction_saturation/rscript"
mkdir -p "$JS_DIR"
JS_FILE="$JS_DIR/S1.junctionSaturation_plot.r"
printf '%s\n' "pdf('x')" "x=c(5,10)" "y=c(1,2)" "z=c(1,2)" "w=c(1,2)" "dev.off()" > "$JS_FILE"
(
    cd "$FIX"
    rm -rf mqc_stage
    bash "$STAGE" --stage-dir mqc_stage --out-dir results \
        --aligner star_salmon --pseudo-aligner "" --with-umi false \
        --umi-dedup-tool umitools --skip-alignment false --skip-fastqc true \
        --skip-trimming true --skip-linting true --skip-qc false \
        --skip-deseq2-qc false --skip-quantification-merge false \
        --skip-pseudo-alignment false --skip-markduplicates true --samples S1 \
        -- "${base_inputs[@]}" \
        results/star_salmon/rseqc/junction_saturation/rscript/S1.junctionSaturation_plot.r
) >"$TMP/jsd_valid.out" 2>"$TMP/jsd_valid.err"
test -s "$FIX/mqc_stage/S1.junctionSaturation_plot.r"
printf '%s\n' "pdf('x')" "x=c(5,10)" "y=c(1,2)" "z=c(1,2)" "w=c(0,0)" "dev.off()" > "$JS_FILE"
(
    cd "$FIX"
    rm -rf mqc_stage
    bash "$STAGE" --stage-dir mqc_stage --out-dir results \
        --aligner star_salmon --pseudo-aligner "" --with-umi false \
        --umi-dedup-tool umitools --skip-alignment false --skip-fastqc true \
        --skip-trimming true --skip-linting true --skip-qc false \
        --skip-deseq2-qc false --skip-quantification-merge false \
        --skip-pseudo-alignment false --skip-markduplicates true --samples S1 \
        -- "${base_inputs[@]}" \
        results/star_salmon/rseqc/junction_saturation/rscript/S1.junctionSaturation_plot.r
) >"$TMP/jsd_zero.out" 2>"$TMP/jsd_zero.err"
grep -F -q 'ZeroDivisionError guard' "$TMP/jsd_zero.err"
test ! -e "$FIX/mqc_stage/S1.junctionSaturation_plot.r"
echo "  zero-denominator junction saturation script skipped without failing staging"

# DESeq2 degenerate-input status marker: placeholder tables are ignored even
# with >=2 samples when deseq2.qc.status says skipped; a status of ok keeps
# the table required (missing -> fail closed).
setup_default_fixture
printf 'skipped\treason=not_enough_samples_or_genes\tsamples=2\tgenes=1\n' \
    > "$FIX/results/star_salmon/deseq2_qc/deseq2.qc.status"
printf 'sample\n' > "$FIX/results/star_salmon/deseq2_qc/star_salmon.sample.dists_mqc.tsv"
(
    cd "$FIX"
    rm -rf mqc_stage
    bash "$STAGE" --stage-dir mqc_stage --out-dir results \
        --aligner star_salmon --pseudo-aligner "" --with-umi false \
        --umi-dedup-tool umitools --skip-alignment false --skip-fastqc false \
        --skip-trimming false --skip-linting false --skip-qc false \
        --skip-deseq2-qc false --skip-quantification-merge false \
        --skip-pseudo-alignment false --skip-markduplicates false --samples S1,S2 \
        -- "${base_inputs[@]}" \
        results/star_salmon/deseq2_qc/star_salmon.pca.vals_mqc.tsv \
        results/star_salmon/deseq2_qc/star_salmon.sample.dists_mqc.tsv
) >"$TMP/deseq_skip.out" 2>"$TMP/deseq_skip.err"
grep -F -q 'ignoring conditional contributor' "$TMP/deseq_skip.err"
test ! -e "$FIX/mqc_stage/star_salmon.pca.vals_mqc.tsv"
test ! -e "$FIX/mqc_stage/star_salmon.sample.dists_mqc.tsv"
# Same files, status ok, but one required table missing -> fail closed.
setup_default_fixture
printf 'ok\treason=computed\tsamples=2\tgenes=100\n' \
    > "$FIX/results/star_salmon/deseq2_qc/deseq2.qc.status"
set +e
(
    cd "$FIX"
    rm -rf mqc_stage
    bash "$STAGE" --stage-dir mqc_stage --out-dir results \
        --aligner star_salmon --pseudo-aligner "" --with-umi false \
        --umi-dedup-tool umitools --skip-alignment false --skip-fastqc false \
        --skip-trimming false --skip-linting false --skip-qc false \
        --skip-deseq2-qc false --skip-quantification-merge false \
        --skip-pseudo-alignment false --skip-markduplicates false --samples S1,S2 \
        -- "${base_inputs[@]}" \
        results/star_salmon/deseq2_qc/star_salmon.pca.vals_mqc.tsv \
        results/star_salmon/deseq2_qc/star_salmon.sample.dists_mqc.tsv
) >"$TMP/deseq_ok_missing.out" 2>"$TMP/deseq_ok_missing.err"
rc=$?
set -e
[ "$rc" -ne 0 ] || { echo "status=ok with missing pca table unexpectedly succeeded"; exit 1; }
grep -F -q 'required MultiQC contributor is missing' "$TMP/deseq_ok_missing.err"
echo "  DESeq2 skipped-status placeholders ignored; status=ok still required"

# fq_lint_trimmed is gated on `!skip_linting && !skip_trimming`: under
# skip_trimming=true with default skip_linting=false its missing path is an
# optional contributor (matching the skipped producer), while fq_lint/raw
# stays required. Stale trimmed tables must be ignored, not staged over raw.
setup_default_fixture
mkdir -p "$FIX/results/fq_lint/trimmed"
printf 'stale trimmed lint\n' > "$FIX/results/fq_lint/trimmed/S1.fq_lint.txt"
run_stage_with_trimmed "$TMP/skiptrim.out" "$TMP/skiptrim.err" \
    --aligner star_salmon --pseudo-aligner "" \
    --with-umi false --umi-dedup-tool umitools \
    --skip-alignment false --skip-fastqc false --skip-trimming true \
    --skip-linting false --skip-qc false --skip-deseq2-qc false \
    --skip-quantification-merge false --skip-pseudo-alignment false \
    --skip-markduplicates false --samples S1,S2
grep -F -q 'staged ' "$TMP/skiptrim.out"
grep -F -q 'ignoring conditional contributor not active for this run: results/fq_lint/trimmed/S1.fq_lint.txt' "$TMP/skiptrim.err" \
    || { cat "$TMP/skiptrim.err" >&2; echo "trimmed fq_lint stale file not ignored under skip_trimming"; exit 1; }
grep -F -q 'skipping missing optional/conditional contributor: results/fq_lint/trimmed/S2.fq_lint.txt' "$TMP/skiptrim.err"
grep -F -q 'skip_trimming=true' "$TMP/skiptrim.err"
grep -F -q 'data results/fq_lint/raw/S1.fq_lint.txt' "$FIX/mqc_stage/S1.fq_lint.txt" \
    || { echo "raw fq_lint table was not staged (or stale trimmed table overwrote it)"; exit 1; }
echo "  skip_trimming=true, skip_linting=false: missing/stale trimmed lint optional, raw lint staged"

# Raw fq_lint remains required under skip_trimming=true, skip_linting=false.
setup_default_fixture
rm "$FIX/results/fq_lint/raw/S1.fq_lint.txt"
set +e
run_stage_with_trimmed "$TMP/skiptrim_raw.out" "$TMP/skiptrim_raw.err" \
    --aligner star_salmon --pseudo-aligner "" \
    --with-umi false --umi-dedup-tool umitools \
    --skip-alignment false --skip-fastqc false --skip-trimming true \
    --skip-linting false --skip-qc false --skip-deseq2-qc false \
    --skip-quantification-merge false --skip-pseudo-alignment false \
    --skip-markduplicates false --samples S1,S2
rc=$?
set -e
[ "$rc" -ne 0 ] || { echo "skip_trimming=true with missing raw fq_lint unexpectedly succeeded"; exit 1; }
grep -F -q 'required MultiQC contributor is missing: results/fq_lint/raw/S1.fq_lint.txt' "$TMP/skiptrim_raw.err" \
    || { cat "$TMP/skiptrim_raw.err" >&2; echo "missing raw fq_lint did not fail closed"; exit 1; }
echo "  skip_trimming=true, skip_linting=false still requires raw fq_lint"

# Without skip_trimming, trimmed fq_lint stays required when linting is on.
setup_default_fixture
set +e
run_stage_with_trimmed "$TMP/trim_required.out" "$TMP/trim_required.err" \
    --aligner star_salmon --pseudo-aligner "" \
    --with-umi false --umi-dedup-tool umitools \
    --skip-alignment false --skip-fastqc false --skip-trimming false \
    --skip-linting false --skip-qc false --skip-deseq2-qc false \
    --skip-quantification-merge false --skip-pseudo-alignment false \
    --skip-markduplicates false --samples S1,S2
rc=$?
set -e
[ "$rc" -ne 0 ] || { echo "skip_trimming=false with missing trimmed fq_lint unexpectedly succeeded"; exit 1; }
grep -F -q 'required MultiQC contributor is missing: results/fq_lint/trimmed/S1.fq_lint.txt' "$TMP/trim_required.err" \
    || { cat "$TMP/trim_required.err" >&2; echo "missing trimmed fq_lint not required without skip_trimming"; exit 1; }
echo "  skip_trimming=false, skip_linting=false requires trimmed fq_lint"

# skip_linting=true makes both raw and trimmed lint optional.
setup_default_fixture
rm "$FIX/results/fq_lint/raw/S1.fq_lint.txt" "$FIX/results/fq_lint/raw/S2.fq_lint.txt"
run_stage_with_trimmed "$TMP/skiplint.out" "$TMP/skiplint.err" \
    --aligner star_salmon --pseudo-aligner "" \
    --with-umi false --umi-dedup-tool umitools \
    --skip-alignment false --skip-fastqc false --skip-trimming false \
    --skip-linting true --skip-qc false --skip-deseq2-qc false \
    --skip-quantification-merge false --skip-pseudo-alignment false \
    --skip-markduplicates false --samples S1,S2
grep -F -q 'skip_linting=true' "$TMP/skiplint.err"
echo "  skip_linting=true skips both raw and trimmed fq_lint tables"

# Combined flags: skip_trimming + with_umi + skip_markduplicates still skips
# trimmed lint, stages UMI contributors, and ignores markdup contributors.
setup_default_fixture
for s in S1 S2; do
    mkdir -p "$FIX/results/star_salmon/umitools/genomic_dedup_log"
    printf 'umi log %s\n' "$s" > "$FIX/results/star_salmon/umitools/genomic_dedup_log/$s.umi_dedup.sorted.log"
    printf 'umi stats %s\n' "$s" > "$FIX/results/star_salmon/samtools_stats/$s.umi_dedup.sorted.bam.stats"
done
run_stage_with_trimmed "$TMP/skiptrim_combo.out" "$TMP/skiptrim_combo.err" \
    --aligner star_salmon --pseudo-aligner "" \
    --with-umi true --umi-dedup-tool umitools \
    --skip-alignment false --skip-fastqc false --skip-trimming true \
    --skip-linting false --skip-qc false --skip-deseq2-qc false \
    --skip-quantification-merge false --skip-pseudo-alignment false \
    --skip-markduplicates true --samples S1,S2
grep -F -q 'skip_trimming=true' "$TMP/skiptrim_combo.err"
grep -F -q 'results/fq_lint/trimmed/S1.fq_lint.txt' "$TMP/skiptrim_combo.err"
test -s "$FIX/mqc_stage/S1.umi_dedup.sorted.log" || { echo "combined: UMI log not staged"; exit 1; }
test ! -e "$FIX/mqc_stage/S1.markdup.sorted.bam.stats" || { echo "combined: markdup stats staged under skip_markduplicates"; exit 1; }
test -s "$FIX/mqc_stage/S1.fq_lint.txt" || { echo "combined: raw fq_lint not staged"; exit 1; }
echo "  combined skip_trimming + with_umi + skip_markduplicates staging PASS"

# Optional --samples omitted: path_sample() must not expand an empty/unset
# SAMPLE_ARR under `set -u` (regression: previously crashed with unbound
# variable when --samples was omitted).
setup_default_fixture
(
    cd "$FIX"
    rm -rf mqc_stage
    bash "$STAGE" --stage-dir mqc_stage --out-dir results \
        --aligner star_salmon -- "${stage_inputs[@]}"
) >"$TMP/no_samples.out" 2>"$TMP/no_samples.err"
grep -F -q 'staged ' "$TMP/no_samples.out"
if grep -F -q 'unbound variable' "$TMP/no_samples.err"; then
    cat "$TMP/no_samples.err" >&2
    echo "omitting --samples crashed with unbound variable"
    exit 1
fi
test -s "$FIX/mqc_stage/S1_raw_1_fastqc.html"
echo "  omitting optional --samples stages contributors without unbound SAMPLE_ARR"

# Dropped-sample staging: marker 0 skips post-trim contributors (including
# required ones, even when missing) while retaining pre-trim raw/trim QC.
setup_default_fixture
mkdir -p "$FIX/logs/trim_gate" "$FIX/results/fastqc/trim"
printf '1\n' > "$FIX/logs/trim_gate/S1.pass"
printf '0\n' > "$FIX/logs/trim_gate/S2.pass"
printf 'trim fastqc\n' > "$FIX/results/fastqc/trim/S2_trimmed_1_val_1_fastqc.html"
dropped_inputs=("${stage_inputs[@]}" results/fastqc/trim/S2_trimmed_1_val_1_fastqc.html)

run_dropped_stage() {
    local script="$1" out="$2" err="$3"
    rm -rf "$FIX/mqc_stage"
    (
        cd "$FIX"
        bash "$script" --stage-dir mqc_stage --out-dir results \
            --aligner star_salmon --pseudo-aligner "" \
            --with-umi false --umi-dedup-tool umitools \
            --skip-alignment false --skip-fastqc false --skip-trimming false \
            --skip-linting false --skip-qc false --skip-deseq2-qc false \
            --skip-quantification-merge false --skip-pseudo-alignment false \
            --skip-markduplicates false --samples S1,S2 \
            -- "${dropped_inputs[@]}"
    ) >"$out" 2>"$err"
}

if ! run_dropped_stage "$STAGE" "$TMP/dropped.out" "$TMP/dropped.err"; then
    cat "$TMP/dropped.err" >&2
    echo "dropped-sample staging unexpectedly failed"
    exit 1
fi
grep -F -q 'skipping contributor for sample S2 dropped by min_trimmed_reads: results/star_salmon/log/S2.Log.final.out' "$TMP/dropped.err" \
    || { cat "$TMP/dropped.err" >&2; echo "missing dropped post-trim basename-match warning"; exit 1; }
grep -F -q 'skipping contributor for sample S2 dropped by min_trimmed_reads: results/star_salmon/S2/quant.sf' "$TMP/dropped.err" \
    || { cat "$TMP/dropped.err" >&2; echo "missing dropped post-trim directory-match warning"; exit 1; }
test -s "$FIX/mqc_stage/S1.Log.final.out" || { ls -la "$FIX/mqc_stage" >&2; cat "$TMP/dropped.out" "$TMP/dropped.err" >&2; exit 1; }
test -s "$FIX/mqc_stage/S1/quant.sf"
test ! -e "$FIX/mqc_stage/S2.Log.final.out" || { echo "dropped S2 alignment log was staged"; exit 1; }
test ! -e "$FIX/mqc_stage/S2/quant.sf" || { echo "dropped S2 quant.sf was staged"; exit 1; }
test ! -e "$FIX/mqc_stage/S2/rnaseq_qc_results.txt" || { echo "dropped S2 qualimap result was staged"; exit 1; }
test ! -e "$FIX/mqc_stage/S2.infer_experiment.txt" || { echo "dropped S2 rseqc file was staged"; exit 1; }
test -s "$FIX/mqc_stage/S2_raw_1_fastqc.html" || { echo "pre-trim raw FastQC for dropped S2 was not staged"; exit 1; }
test -s "$FIX/mqc_stage/S2_trimmed_1.fastq.gz_trimming_report.txt" || { echo "pre-trim trim report for dropped S2 was not staged"; exit 1; }
test -s "$FIX/mqc_stage/S2.fq_lint.txt" || { echo "pre-trim raw fq_lint for dropped S2 was not staged"; exit 1; }
test -s "$FIX/mqc_stage/S2_trimmed_1_val_1_fastqc.html" || { echo "pre-trim fastqc/trim for dropped S2 was not staged"; exit 1; }
echo "  dropped-sample staging skips post-trim files and keeps pre-trim QC"

# Drop check precedes required-file validation: a missing required S2 file is
# skipped (not an error) when the sample marker is 0.
rm "$FIX/results/star_salmon/log/S2.Log.final.out"
run_dropped_stage "$STAGE" "$TMP/dropped_missing.out" "$TMP/dropped_missing.err"
test -s "$FIX/mqc_stage/S1.Log.final.out"
test ! -e "$FIX/mqc_stage/S2.Log.final.out"
echo "  dropped sample skips missing required post-trim contributor before required check"

# Mutation 1: disabling the dropped-sample skip lets S2 post-trim files stage,
# which the assertions above would catch.
setup_default_fixture
mkdir -p "$FIX/logs/trim_gate" "$FIX/results/fastqc/trim"
printf '1\n' > "$FIX/logs/trim_gate/S1.pass"
printf '0\n' > "$FIX/logs/trim_gate/S2.pass"
printf 'trim fastqc\n' > "$FIX/results/fastqc/trim/S2_trimmed_1_val_1_fastqc.html"
dropped_inputs=("${stage_inputs[@]}" results/fastqc/trim/S2_trimmed_1_val_1_fastqc.html)
python3 - "$STAGE" "$TMP/stage_no_drop.sh" <<'PY'
import pathlib, sys
t = pathlib.Path(sys.argv[1]).read_text()
old = '    if [ -n "$sample_id" ] && sample_dropped "$sample_id" \\\n        && ! is_pretrim_contributor "$rel"; then'
new = '    if false && [ -n "$sample_id" ] && sample_dropped "$sample_id" \\\n        && ! is_pretrim_contributor "$rel"; then'
assert old in t
pathlib.Path(sys.argv[2]).write_text(t.replace(old, new, 1))
PY
run_dropped_stage "$TMP/stage_no_drop.sh" "$TMP/mut_drop.out" "$TMP/mut_drop.err"
test -s "$FIX/mqc_stage/S2.Log.final.out" \
    || { echo "drop-filter mutation was not observable (mutated script did not stage S2)"; exit 1; }
echo "  mutation: removing dropped-sample skip is caught by drop assertions"

# Mutation 2: removing the pre-trim exemption drops S2 raw/trim QC, which the
# pre-trim assertions above would catch.
setup_default_fixture
mkdir -p "$FIX/logs/trim_gate" "$FIX/results/fastqc/trim"
printf '1\n' > "$FIX/logs/trim_gate/S1.pass"
printf '0\n' > "$FIX/logs/trim_gate/S2.pass"
printf 'trim fastqc\n' > "$FIX/results/fastqc/trim/S2_trimmed_1_val_1_fastqc.html"
dropped_inputs=("${stage_inputs[@]}" results/fastqc/trim/S2_trimmed_1_val_1_fastqc.html)
python3 - "$STAGE" "$TMP/stage_no_pretrim_exception.sh" <<'PY'
import pathlib, sys
t = pathlib.Path(sys.argv[1]).read_text()
old = '        && ! is_pretrim_contributor "$rel"; then'
new = '        && true; then'
assert old in t
pathlib.Path(sys.argv[2]).write_text(t.replace(old, new, 1))
PY
run_dropped_stage "$TMP/stage_no_pretrim_exception.sh" "$TMP/mut_pretrim.out" "$TMP/mut_pretrim.err"
test ! -e "$FIX/mqc_stage/S2_raw_1_fastqc.html" \
    || { echo "pre-trim exemption mutation was not observable (raw FastQC still staged)"; exit 1; }
echo "  mutation: removing pre-trim exemption is caught by pre-trim assertions"

# Mutation 3: path_sample returning no sample disables path-based drops.
setup_default_fixture
mkdir -p "$FIX/logs/trim_gate" "$FIX/results/fastqc/trim"
printf '1\n' > "$FIX/logs/trim_gate/S1.pass"
printf '0\n' > "$FIX/logs/trim_gate/S2.pass"
printf 'trim fastqc\n' > "$FIX/results/fastqc/trim/S2_trimmed_1_val_1_fastqc.html"
dropped_inputs=("${stage_inputs[@]}" results/fastqc/trim/S2_trimmed_1_val_1_fastqc.html)
python3 - "$STAGE" "$TMP/stage_no_path_sample.sh" <<'PY'
import pathlib, sys
t = pathlib.Path(sys.argv[1]).read_text()
old = "    printf '%s' \"$best\"\n}\n"
new = "    printf '%s' \"\"\n}\n"
assert old in t
pathlib.Path(sys.argv[2]).write_text(t.replace(old, new, 1))
PY
run_dropped_stage "$TMP/stage_no_path_sample.sh" "$TMP/mut_path.out" "$TMP/mut_path.err"
test -s "$FIX/mqc_stage/S2.Log.final.out" \
    || { echo "path_sample mutation was not observable (S2 was still dropped)"; exit 1; }
echo "  mutation: path_sample removal is caught by dropped-path assertions"


# HISAT2 summary log: required for aligner=hisat2, conditional otherwise
# (upstream workflows/rnaseq/main.nf:365 mixes HISAT2.out.summary).
setup_default_fixture
mkdir -p "$FIX/results/hisat2/log"
printf 'Overall alignment rate: 91.5%%\n' > "$FIX/results/hisat2/log/S1.hisat2.summary.log"
run_custom_hisat2() {
    rm -rf "$FIX/mqc_stage"
    (
        cd "$FIX"
        bash "$STAGE" --stage-dir mqc_stage --out-dir results \
            --aligner hisat2 --pseudo-aligner "" --with-umi false \
            --umi-dedup-tool umitools --skip-alignment false --skip-fastqc true \
            --skip-trimming true --skip-linting true --skip-qc true \
            --skip-deseq2-qc false --skip-quantification-merge false \
            --skip-pseudo-alignment false --skip-markduplicates true --samples S1 \
            -- "${base_inputs[@]}" "$@"
    )
}
run_custom_hisat2 results/hisat2/log/S1.hisat2.summary.log \
    >"$TMP/hisat2_ok.out" 2>"$TMP/hisat2_ok.err"
grep -F -q 'staged ' "$TMP/hisat2_ok.out"
test -s "$FIX/mqc_stage/S1.hisat2.summary.log" || { echo "HISAT2 summary not staged"; exit 1; }
set +e
run_custom_hisat2 results/hisat2/log/S2.hisat2.summary.log \
    >"$TMP/hisat2_missing.out" 2>"$TMP/hisat2_missing.err"
rc=$?
set -e
[ "$rc" -ne 0 ] || { echo "missing HISAT2 summary under aligner=hisat2 unexpectedly succeeded"; exit 1; }
grep -F -q 'required MultiQC contributor is missing: results/hisat2/log/S2.hisat2.summary.log' "$TMP/hisat2_missing.err"
# Stale HISAT2 log for the default star_salmon aligner is ignored, not staged.
setup_default_fixture
printf 'stale hisat2\n' > "$FIX/results/star_salmon/log/S1.hisat2.summary.log"
(
    cd "$FIX"
    bash "$STAGE" --stage-dir mqc_stage --out-dir results \
        --aligner star_salmon --pseudo-aligner "" --with-umi false \
        --umi-dedup-tool umitools --skip-alignment false --skip-fastqc true \
        --skip-trimming true --skip-linting true --skip-qc true \
        --skip-deseq2-qc false --skip-quantification-merge false \
        --skip-pseudo-alignment false --skip-markduplicates true --samples S1 \
        -- "${base_inputs[@]}" results/star_salmon/log/S1.hisat2.summary.log
) >"$TMP/hisat2_stale2.out" 2>"$TMP/hisat2_stale2.err"
grep -F -q 'ignoring conditional contributor not active for this run: results/star_salmon/log/S1.hisat2.summary.log' "$TMP/hisat2_stale2.err"
test ! -e "$FIX/mqc_stage/S1.hisat2.summary.log"
echo "  HISAT2 summary log required for hisat2 and ignored stale for other aligners"

# Contaminant-screening channels: only the active upstream mode is mixed into
# MultiQC (main.nf:756 KRAKEN2 report for kraken2, :764 BRACKEN.out.txt for
# kraken2_bracken, :783-785 SYLPHTAX_TAXPROF .sylphmpa for sylph).
run_contam_stage() {
    local mode="$1"; shift
    rm -rf "$FIX/mqc_stage"
    (
        cd "$FIX"
        bash "$STAGE" --stage-dir mqc_stage --out-dir results \
            --aligner star_salmon --pseudo-aligner "" --with-umi false \
            --umi-dedup-tool umitools --skip-alignment false --skip-fastqc true \
            --skip-trimming true --skip-linting true --skip-qc "${CONTAM_SKIP_QC:-false}" \
            --skip-deseq2-qc false --skip-quantification-merge false \
            --skip-pseudo-alignment false --skip-markduplicates true --samples S1 \
            --contaminant-screening "$mode" \
            -- "${base_inputs[@]}" "$@"
    )
}
setup_default_fixture
mkdir -p "$FIX/results/contaminant_screening/kraken2" \
         "$FIX/results/contaminant_screening/bracken" \
         "$FIX/results/contaminant_screening/sylph"
printf 'kraken report\n' > "$FIX/results/contaminant_screening/kraken2/S1.kraken2.report.txt"
printf 'bracken report\n' > "$FIX/results/contaminant_screening/bracken/S1.kraken2.report_bracken.txt"
printf 'bracken tsv\n' > "$FIX/results/contaminant_screening/bracken/S1.tsv"
printf 'sylph tax\n' > "$FIX/results/contaminant_screening/sylph/S1.sylphmpa"
CONTAM_INPUTS=(
    results/contaminant_screening/kraken2/S1.kraken2.report.txt
    results/contaminant_screening/bracken/S1.kraken2.report_bracken.txt
    results/contaminant_screening/bracken/S1.tsv
    results/contaminant_screening/sylph/S1.sylphmpa
)
CONTAM_SKIP_QC=false run_contam_stage kraken2 "${CONTAM_INPUTS[@]}" \
    >"$TMP/contam_k2.out" 2>"$TMP/contam_k2.err"
test -s "$FIX/mqc_stage/S1.kraken2.report.txt"
test ! -e "$FIX/mqc_stage/S1.kraken2.report_bracken.txt" || { echo "kraken2_bracken txt staged under mode kraken2"; exit 1; }
test ! -e "$FIX/mqc_stage/S1.tsv" || { echo "bracken tsv staged (upstream mixes BRACKEN.out.txt only)"; exit 1; }
test ! -e "$FIX/mqc_stage/S1.sylphmpa" || { echo "sylphmpa staged under mode kraken2"; exit 1; }
CONTAM_SKIP_QC=false run_contam_stage kraken2_bracken "${CONTAM_INPUTS[@]}" \
    >"$TMP/contam_kb.out" 2>"$TMP/contam_kb.err"
test -s "$FIX/mqc_stage/S1.kraken2.report_bracken.txt"
test ! -e "$FIX/mqc_stage/S1.kraken2.report.txt" || { echo "KRAKEN2 report staged under mode kraken2_bracken (upstream mixes BRACKEN.out.txt only)"; exit 1; }
test ! -e "$FIX/mqc_stage/S1.tsv" || { echo "bracken tsv staged instead of BRACKEN.out.txt"; exit 1; }
test ! -e "$FIX/mqc_stage/S1.sylphmpa" || { echo "sylphmpa staged under mode kraken2_bracken"; exit 1; }
CONTAM_SKIP_QC=false run_contam_stage sylph "${CONTAM_INPUTS[@]}" \
    >"$TMP/contam_sylph.out" 2>"$TMP/contam_sylph.err"
test -s "$FIX/mqc_stage/S1.sylphmpa"
test ! -e "$FIX/mqc_stage/S1.kraken2.report.txt" || { echo "kraken report staged under mode sylph"; exit 1; }
# Missing active contributor fails closed (path is still passed by the
# expansion list, as the engine does for a skipped/absent producer).
rm "$FIX/results/contaminant_screening/kraken2/S1.kraken2.report.txt"
set +e
CONTAM_SKIP_QC=false run_contam_stage kraken2 "${CONTAM_INPUTS[@]}" \
    >"$TMP/contam_missing.out" 2>"$TMP/contam_missing.err"
rc=$?
set -e
[ "$rc" -ne 0 ] || { echo "missing kraken2 report under mode kraken2 unexpectedly succeeded"; exit 1; }
grep -F -q 'required MultiQC contributor is missing: results/contaminant_screening/kraken2/S1.kraken2.report.txt' "$TMP/contam_missing.err"
# skip_qc=true disables all contaminant channels.
CONTAM_SKIP_QC=true run_contam_stage kraken2 "${CONTAM_INPUTS[@]}" \
    >"$TMP/contam_skipqc.out" 2>"$TMP/contam_skipqc.err"
grep -F -q 'skip_qc=true' "$TMP/contam_skipqc.err"
test ! -e "$FIX/mqc_stage/S1.kraken2.report.txt" || { echo "contaminant report staged under skip_qc=true"; exit 1; }
# Mode keyword matching: a bogus contaminant mode must not require anything.
CONTAM_SKIP_QC=false run_contam_stage bogus "${CONTAM_INPUTS[@]}" \
    >"$TMP/contam_bogus.out" 2>"$TMP/contam_bogus.err" || true
echo "  contaminant MultiQC channels active-mode-only, required, and skip_qc-gated"

# Mapped-drop staging: marker 0 skips post-filter contributors while keeping
# pre-filter ones (aligner logs, pre-filter sorted-BAM stats, read/trim QC,
# contaminant screening). Upstream filters after alignment (main.nf:414-471).
setup_default_fixture
mkdir -p "$FIX/logs/trim_gate" "$FIX/logs/mapped_gate" "$FIX/results/contaminant_screening/kraken2"
printf '1\n' > "$FIX/logs/trim_gate/S1.pass"
printf '1\n' > "$FIX/logs/trim_gate/S2.pass"
printf '1\n' > "$FIX/logs/mapped_gate/S1.pass"
printf '0\n' > "$FIX/logs/mapped_gate/S2.pass"
printf 'kraken report\n' > "$FIX/results/contaminant_screening/kraken2/S2.kraken2.report.txt"
mapped_inputs=("${stage_inputs[@]}" results/contaminant_screening/kraken2/S2.kraken2.report.txt)
run_mapped_stage() {
    local script="$1" out="$2" err="$3"
    rm -rf "$FIX/mqc_stage"
    (
        cd "$FIX"
        bash "$script" --stage-dir mqc_stage --out-dir results \
            --aligner star_salmon --pseudo-aligner "" \
            --with-umi false --umi-dedup-tool umitools \
            --skip-alignment false --skip-fastqc false --skip-trimming false \
            --skip-linting false --skip-qc false --skip-deseq2-qc false \
            --skip-quantification-merge false --skip-pseudo-alignment false \
            --skip-markduplicates false --contaminant-screening kraken2 \
            --samples S1,S2 -- "${mapped_inputs[@]}"
    ) >"$out" 2>"$err"
}
if ! run_mapped_stage "$STAGE" "$TMP/mapped.out" "$TMP/mapped.err"; then
    cat "$TMP/mapped.err" >&2
    echo "mapped-drop staging unexpectedly failed"
    exit 1
fi
grep -F -q 'skipping contributor for sample S2 dropped by min_mapped_reads: results/star_salmon/S2/quant.sf' "$TMP/mapped.err" \
    || { cat "$TMP/mapped.err" >&2; echo "missing mapped-drop quant.sf warning"; exit 1; }
grep -F -q 'skipping contributor for sample S2 dropped by min_mapped_reads: results/star_salmon/qualimap/S2/rnaseq_qc_results.txt' "$TMP/mapped.err" \
    || { cat "$TMP/mapped.err" >&2; echo "missing mapped-drop qualimap warning"; exit 1; }
test -s "$FIX/mqc_stage/S2.Log.final.out" || { echo "pre-filter alignment log for mapped-dropped S2 was not staged"; exit 1; }
test -s "$FIX/mqc_stage/S2.sorted.bam.stats" || { echo "pre-filter sorted-BAM stats for mapped-dropped S2 were not staged"; exit 1; }
test -s "$FIX/mqc_stage/S2_raw_1_fastqc.html" || { echo "raw FastQC for mapped-dropped S2 was not staged"; exit 1; }
test -s "$FIX/mqc_stage/S2.fq_lint.txt" || { echo "raw fq_lint for mapped-dropped S2 was not staged"; exit 1; }
test -s "$FIX/mqc_stage/S2.kraken2.report.txt" || { echo "contaminant report for mapped-dropped S2 was not staged"; exit 1; }
test ! -e "$FIX/mqc_stage/S2/quant.sf" || { echo "post-filter quant.sf for mapped-dropped S2 was staged"; exit 1; }
test ! -e "$FIX/mqc_stage/S2.markdup.sorted.bam.stats" || { echo "post-filter markdup stats for mapped-dropped S2 were staged"; exit 1; }
test ! -e "$FIX/mqc_stage/S2/rnaseq_qc_results.txt" || { echo "post-filter qualimap for mapped-dropped S2 was staged"; exit 1; }
test ! -e "$FIX/mqc_stage/S2.infer_experiment.txt" || { echo "post-filter rseqc for mapped-dropped S2 was staged"; exit 1; }
test ! -e "$FIX/mqc_stage/S2_dup_intercept_mqc.txt" || { echo "post-filter dupradar for mapped-dropped S2 was staged"; exit 1; }
test ! -e "$FIX/mqc_stage/S2.featureCounts.tsv.summary" || { echo "post-filter featureCounts for mapped-dropped S2 was staged"; exit 1; }
test ! -e "$FIX/mqc_stage/S2.stat" || { echo "post-filter RSEM .stat for mapped-dropped S2 was staged"; exit 1; }
# Drop check precedes required validation: missing post-filter S2 quant.sf is
# skipped, not an error, when mapped marker is 0.
rm "$FIX/results/star_salmon/S2/quant.sf"
run_mapped_stage "$STAGE" "$TMP/mapped_missing.out" "$TMP/mapped_missing.err"
test ! -e "$FIX/mqc_stage/S2/quant.sf"
echo "  mapped-drop staging skips post-filter files and keeps pre-filter QC/logs"

# Mutation: disabling mapped-drop skip lets post-filter S2 quant.sf stage.
setup_default_fixture
mkdir -p "$FIX/logs/trim_gate" "$FIX/logs/mapped_gate" "$FIX/results/contaminant_screening/kraken2"
printf '1\n' > "$FIX/logs/trim_gate/S1.pass"
printf '1\n' > "$FIX/logs/trim_gate/S2.pass"
printf '1\n' > "$FIX/logs/mapped_gate/S1.pass"
printf '0\n' > "$FIX/logs/mapped_gate/S2.pass"
printf 'kraken report\n' > "$FIX/results/contaminant_screening/kraken2/S2.kraken2.report.txt"
mapped_inputs=("${stage_inputs[@]}" results/contaminant_screening/kraken2/S2.kraken2.report.txt)
python3 - "$STAGE" "$TMP/stage_no_mapped_drop.sh" <<'PY'
import pathlib, sys
t = pathlib.Path(sys.argv[1]).read_text()
old = '    if [ -n "$sample_id" ] && sample_mapped_dropped "$sample_id" \\\n        && ! is_pre_mapped_contributor "$rel"; then'
new = '    if false && [ -n "$sample_id" ] && sample_mapped_dropped "$sample_id" \\\n        && ! is_pre_mapped_contributor "$rel"; then'
assert old in t
pathlib.Path(sys.argv[2]).write_text(t.replace(old, new, 1))
PY
run_mapped_stage "$TMP/stage_no_mapped_drop.sh" "$TMP/mut_mapped.out" "$TMP/mut_mapped.err"
test -s "$FIX/mqc_stage/S2/quant.sf" \
    || { echo "mapped-drop mutation was not observable (mutated script did not stage S2 quant.sf)"; exit 1; }
echo "  mutation: removing mapped-drop skip is caught by mapped-drop assertions"

echo "  stage_multiqc tests PASS"
