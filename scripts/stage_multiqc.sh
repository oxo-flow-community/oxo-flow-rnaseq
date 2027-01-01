#!/usr/bin/env bash
# Stage MultiQC contributors into a flat directory, failing closed on
# required/core inputs while skipping missing optional or conditional
# contributors with an explicit warning.
#
# oxo-flow-rnaseq runs one shared MultiQC rule for every aligner/pseudo/
# UMI/rRNA combination. The input list therefore contains paths produced
# only by some branches. Upstream nf-core/rnaseq collects a channel, so
# inactive branches simply contribute nothing; previously this port copied
# every path unconditionally (tolerated only because the shell lacked
# pipefail). This script restores the channel semantics: a missing file is
# an error unless the active config says its producer branch is inactive.
set -euo pipefail

STAGE_DIR=""
OUT_DIR=""
ALIGNER=""
PSEUDO_ALIGNER=""
WITH_UMI=false
UMI_DEDUP_TOOL="umitools"
SKIP_ALIGNMENT=false
SKIP_FASTQC=false
SKIP_TRIMMING=false
SKIP_LINTING=false
SKIP_QC=false
SKIP_DESEQ2_QC=false
SKIP_QUANTIFICATION_MERGE=false
SKIP_PSEUDO_ALIGNMENT=false
SKIP_MARKDUPLICATES=false
CONTAMINANT_SCREENING=""
SAMPLES=""

die() { echo "ERROR [stage_multiqc]: $*" >&2; exit 1; }
warn() { echo "WARNING [stage_multiqc]: $*" >&2; }

while [ "$#" -gt 0 ]; do
    case "$1" in
        --stage-dir) STAGE_DIR="$2"; shift 2 ;;
        --out-dir) OUT_DIR="$2"; shift 2 ;;
        --aligner) ALIGNER="$2"; shift 2 ;;
        --pseudo-aligner) PSEUDO_ALIGNER="$2"; shift 2 ;;
        --with-umi) WITH_UMI="$2"; shift 2 ;;
        --umi-dedup-tool) UMI_DEDUP_TOOL="$2"; shift 2 ;;
        --skip-alignment) SKIP_ALIGNMENT="$2"; shift 2 ;;
        --skip-fastqc) SKIP_FASTQC="$2"; shift 2 ;;
        --skip-trimming) SKIP_TRIMMING="$2"; shift 2 ;;
        --skip-linting) SKIP_LINTING="$2"; shift 2 ;;
        --skip-qc) SKIP_QC="$2"; shift 2 ;;
        --skip-deseq2-qc) SKIP_DESEQ2_QC="$2"; shift 2 ;;
        --skip-quantification-merge) SKIP_QUANTIFICATION_MERGE="$2"; shift 2 ;;
        --skip-pseudo-alignment) SKIP_PSEUDO_ALIGNMENT="$2"; shift 2 ;;
        --skip-markduplicates) SKIP_MARKDUPLICATES="$2"; shift 2 ;;
        --contaminant-screening) CONTAMINANT_SCREENING="$2"; shift 2 ;;
        --samples) SAMPLES="$2"; shift 2 ;;
        --) shift; break ;;
        *) die "unknown argument: $1" ;;
    esac
done

[ -n "$STAGE_DIR" ] || die "--stage-dir is required"
[ -n "$OUT_DIR" ] || die "--out-dir is required"
[ -n "$ALIGNER" ] || die "--aligner is required"

SAMPLE_COUNT=0
SAMPLE_ARR=()
if [ -n "$SAMPLES" ]; then
    IFS=',' read -r -a SAMPLE_ARR <<< "$SAMPLES"
    for s in "${SAMPLE_ARR[@]}"; do
        if [ -n "$s" ]; then SAMPLE_COUNT=$((SAMPLE_COUNT + 1)); fi
    done
fi

mkdir -p "$STAGE_DIR"
OUT_PREFIX="${OUT_DIR%/}/"

# Per-sample min_trimmed_reads drop markers (written by the trim_gate rule:
# logs/trim_gate/<sample>.pass = 1 pass / 0 dropped). A dropped sample is
# excluded from the downstream chain upstream 3.28-style; its raw/trim QC
# contributors still stage when present, while post-trim contributors are
# skipped even if stale files linger from an earlier run.
sample_dropped() {
    local s="$1"
    local marker="logs/trim_gate/$s.pass"
    local value=""
    [ -f "$marker" ] || return 1
    IFS= read -r value < "$marker" || true
    [ "$value" = "0" ]
}

# Per-sample min_mapped_reads drop markers (written by mapped_read_gate_*:
# logs/mapped_gate/<sample>.pass = 1 pass / 0 dropped from the alignment-
# dependent branches, upstream workflows/rnaseq/main.nf:414-471). Pre-filter
# contributors (read/trim QC, aligner logs, sorted-BAM stats, contaminant
# screening, pseudo-alignment from trimmed reads) are still staged; every
# post-filter contributor is skipped even if stale files linger.
sample_mapped_dropped() {
    local s="$1"
    local marker="logs/mapped_gate/$s.pass"
    local value=""
    [ -f "$marker" ] || return 1
    IFS= read -r value < "$marker" || true
    [ "$value" = "0" ]
}

path_sample() {
    local rel="$1" base="${1##*/}" s best="" bestlen=0 match
    # Empty SAMPLE_ARR cannot be expanded under `set -u` on bash 3.2; with no
    # --samples there is no per-sample identity to match.
    [ -n "$SAMPLES" ] || { printf '%s' "$best"; return 0; }
    for s in "${SAMPLE_ARR[@]}"; do
        [ -n "$s" ] || continue
        match=0
        case "/$rel/" in *"/$s/"*) match=1 ;; esac
        case "$base" in
            "$s"|"$s".*|"$s"_*) match=1 ;;
        esac
        if [ "$match" -eq 1 ] && [ "${#s}" -gt "$bestlen" ]; then
            best="$s"
            bestlen="${#s}"
        fi
    done
    printf '%s' "$best"
}

is_pretrim_contributor() {
    case "$1" in
        fastqc/raw/*|fastqc/trim/*|trimgalore/*|fq_lint/raw/*) return 0 ;;
        *) return 1 ;;
    esac
}

# Contributors produced upstream BEFORE the min_mapped_reads filter (upstream
# main.nf:414-471 filters genome_bam/transcriptome_bam after alignment; the
# aligner logs, pre-filter sorted-BAM stats, read/trim QC, contaminant
# screening on trimmed reads and pseudo-alignment from trimmed reads are not
# filtered).
is_pre_mapped_contributor() {
    case "$1" in
        fastqc/raw/*|fastqc/trim/*|trimgalore/*|fq_lint/*) return 0 ;;
        contaminant_screening/*) return 0 ;;
        */log/*.Log.final.out|*/log/*.bowtie2.log|*/log/*.hisat2.summary.log) return 0 ;;
        */samtools_stats/*)
            case "${1##*/}" in
                *.markdup.sorted.bam.*|*.umi_dedup.sorted.bam.*) return 1 ;;
                *.sorted.bam.stats|*.sorted.bam.flagstat|*.sorted.bam.idxstats) return 0 ;;
            esac
            ;;
    esac
    if [ -n "$PSEUDO_ALIGNER" ]; then
        case "$1" in
            "$PSEUDO_ALIGNER"/*/quant.sf|"$PSEUDO_ALIGNER"/*/kallisto_quant.log) return 0 ;;
        esac
    fi
    return 1
}

# DESeq2 QC writes a status marker next to its tables. `ok` is a computed
# result; `skipped` marks the degenerate-input placeholders (<=1 sample or
# <=1 gene) that keep the rule's declared outputs satisfiable but must not
# be staged into MultiQC as real PCA/distance data.
deseq2_qc_skipped() {
    local rel="$1"
    case "$rel" in
        */deseq2_qc/*)
            local qc_dir="${rel%%/deseq2_qc/*}"
            local status="$OUT_DIR/$qc_dir/deseq2_qc/deseq2.qc.status"
            [ -f "$status" ] && head -n 1 "$status" | grep -q '^skipped'
            ;;
        *) return 1 ;;
    esac
}

# Sets REQUIRED (1/0) and REASON for a path relative to OUT_DIR (unchanged
# for repo assets such as assets/multiqc/multiqc_config.yml).
classify() {
    local rel="$1"
    REQUIRED=1
    REASON="core contributor"

    case "$rel" in
        multiqc/fail_trimmed_samples_mqc.tsv|multiqc/fail_mapped_samples_mqc.tsv|\
        multiqc/strand_check_summary_mqc.json|multiqc/strand_check_composition_mqc.json|\
        multiqc/name_replacement.txt|multiqc/multiqc_sample_merge.yml|\
        multiqc/nf_core_rnaseq_software_mqc_versions.yml|multiqc/workflow_summary_mqc.yaml|\
        multiqc/methods_description_mqc.yaml|assets/multiqc/multiqc_config.yml)
            REQUIRED=1
            REASON="core MultiQC config/custom content"
            return 0
            ;;
    esac

    # Pseudo-alignment branch files (only present in multiqc_pseudo's list).
    if [ -n "$PSEUDO_ALIGNER" ]; then
        case "$rel" in
            "$PSEUDO_ALIGNER"/*/quant.sf)
                if [ "$PSEUDO_ALIGNER" = "salmon" ] && [ "$SKIP_PSEUDO_ALIGNMENT" != "true" ]; then
                    REQUIRED=1
                    REASON="pseudo-alignment Salmon quant.sf"
                else
                    REQUIRED=0
                    REASON="pseudo-alignment Salmon quant.sf inactive (pseudo_aligner=$PSEUDO_ALIGNER, skip_pseudo_alignment=$SKIP_PSEUDO_ALIGNMENT)"
                fi
                return 0
                ;;
            "$PSEUDO_ALIGNER"/*/kallisto_quant.log)
                if [ "$PSEUDO_ALIGNER" = "kallisto" ] && [ "$SKIP_PSEUDO_ALIGNMENT" != "true" ]; then
                    REQUIRED=1
                    REASON="pseudo-alignment Kallisto log"
                else
                    REQUIRED=0
                    REASON="pseudo-alignment Kallisto log inactive (pseudo_aligner=$PSEUDO_ALIGNER, skip_pseudo_alignment=$SKIP_PSEUDO_ALIGNMENT)"
                fi
                return 0
                ;;
            "$PSEUDO_ALIGNER"/deseq2_qc/*)
                if { [ "$PSEUDO_ALIGNER" = "salmon" ] || [ "$PSEUDO_ALIGNER" = "kallisto" ]; } \
                    && [ "$SKIP_PSEUDO_ALIGNMENT" != "true" ] \
                    && [ "$SKIP_QC" != "true" ] \
                    && [ "$SKIP_DESEQ2_QC" != "true" ] \
                    && [ "$SKIP_QUANTIFICATION_MERGE" != "true" ] \
                    && [ "$SAMPLE_COUNT" -ge 2 ] \
                    && ! deseq2_qc_skipped "$rel"; then
                    REQUIRED=1
                    REASON="pseudo-alignment DESeq2 QC table"
                else
                    REQUIRED=0
                    REASON="pseudo-alignment DESeq2 QC table inactive/not applicable (or skipped for degenerate input)"
                fi
                return 0
                ;;
        esac
    fi

    # Alignment branch files.
    case "$rel" in
        "$ALIGNER"/log/*.Log.final.out)
            if { [ "$ALIGNER" = "star_salmon" ] || [ "$ALIGNER" = "star_rsem" ]; } && [ "$SKIP_ALIGNMENT" != "true" ]; then
                REQUIRED=1; REASON="STAR Log.final.out"
            else
                REQUIRED=0; REASON="STAR Log.final.out not produced for aligner=$ALIGNER"
            fi
            return 0
            ;;
        "$ALIGNER"/log/*.bowtie2.log)
            if [ "$ALIGNER" = "bowtie2_salmon" ] && [ "$SKIP_ALIGNMENT" != "true" ]; then
                REQUIRED=1; REASON="Bowtie2 alignment log"
            else
                REQUIRED=0; REASON="Bowtie2 alignment log not produced for aligner=$ALIGNER"
            fi
            return 0
            ;;
        "$ALIGNER"/log/*.hisat2.summary.log)
            if [ "$ALIGNER" = "hisat2" ] && [ "$SKIP_ALIGNMENT" != "true" ]; then
                REQUIRED=1; REASON="HISAT2 alignment summary log"
            else
                REQUIRED=0; REASON="HISAT2 alignment summary log not produced for aligner=$ALIGNER"
            fi
            return 0
            ;;
        "$ALIGNER"/*/quant.sf)
            if { [ "$ALIGNER" = "star_salmon" ] || [ "$ALIGNER" = "bowtie2_salmon" ]; } && [ "$SKIP_ALIGNMENT" != "true" ]; then
                REQUIRED=1; REASON="Salmon alignment-mode quant.sf"
            else
                REQUIRED=0; REASON="Salmon alignment-mode quant.sf not produced for aligner=$ALIGNER or skip_alignment=$SKIP_ALIGNMENT"
            fi
            return 0
            ;;
        "$ALIGNER"/*.stat)
            if [ "$ALIGNER" = "star_rsem" ] && [ "$SKIP_ALIGNMENT" != "true" ]; then
                REQUIRED=1; REASON="RSEM per-sample .stat output"
            else
                REQUIRED=0; REASON="RSEM-only .stat output not produced for aligner=$ALIGNER"
            fi
            return 0
            ;;
        "$ALIGNER"/deseq2_qc/*)
            if { [ "$ALIGNER" = "star_salmon" ] || [ "$ALIGNER" = "bowtie2_salmon" ] || [ "$ALIGNER" = "star_rsem" ]; } \
                && [ "$SKIP_ALIGNMENT" != "true" ] \
                && [ "$SKIP_QC" != "true" ] \
                && [ "$SKIP_DESEQ2_QC" != "true" ] \
                && [ "$SKIP_QUANTIFICATION_MERGE" != "true" ] \
                && [ "$SAMPLE_COUNT" -ge 2 ] \
                && ! deseq2_qc_skipped "$rel"; then
                REQUIRED=1; REASON="alignment DESeq2 QC table"
            else
                REQUIRED=0; REASON="alignment DESeq2 QC table inactive/not applicable (or skipped for degenerate input)"
            fi
            return 0
            ;;
    esac

    # Contaminant-screening MultiQC channels (upstream main.nf:756,764,783-785):
    # only the active mode contributes, and only when QC is enabled; the port
    # rules additionally require the trim gate, so trim-dropped samples are
    # skipped by the trim-gate check above before reaching this classification.
    case "$rel" in
        contaminant_screening/kraken2/*)
            if [ "$CONTAMINANT_SCREENING" = "kraken2" ] && [ "$SKIP_QC" != "true" ]; then
                REQUIRED=1; REASON="Kraken2 report (contaminant_screening=kraken2)"
            else
                REQUIRED=0; REASON="Kraken2 MultiQC channel inactive (contaminant_screening=$CONTAMINANT_SCREENING, skip_qc=$SKIP_QC; upstream mixes KRAKEN2 report only for mode kraken2)"
            fi
            return 0
            ;;
        contaminant_screening/bracken/*.tsv)
            REQUIRED=0; REASON="Bracken abundance .tsv is not a MultiQC channel (upstream main.nf:764 mixes BRACKEN.out.txt, the kraken-style .kraken2.report_bracken.txt)"
            return 0
            ;;
        contaminant_screening/bracken/*)
            if [ "$CONTAMINANT_SCREENING" = "kraken2_bracken" ] && [ "$SKIP_QC" != "true" ]; then
                REQUIRED=1; REASON="Bracken kraken-style report (BRACKEN.out.txt, contaminant_screening=kraken2_bracken)"
            else
                REQUIRED=0; REASON="Bracken MultiQC channel inactive (contaminant_screening=$CONTAMINANT_SCREENING, skip_qc=$SKIP_QC; upstream mixes BRACKEN.out.txt only for mode kraken2_bracken)"
            fi
            return 0
            ;;
        contaminant_screening/sylph/*)
            if [ "$CONTAMINANT_SCREENING" = "sylph" ] && [ "$SKIP_QC" != "true" ]; then
                REQUIRED=1; REASON="Sylph-tax taxprof output (contaminant_screening=sylph)"
            else
                REQUIRED=0; REASON="Sylph-tax MultiQC channel inactive (contaminant_screening=$CONTAMINANT_SCREENING, skip_qc=$SKIP_QC; upstream mixes SYLPHTAX_TAXPROF.out.taxprof_output only for mode sylph)"
            fi
            return 0
            ;;
    esac

    # UMI and markdup conditional contributors.
    case "$rel" in
        */umitools/genomic_dedup_log/*)
            if [ "$WITH_UMI" = "true" ] && [ "$UMI_DEDUP_TOOL" = "umitools" ] && [ "$SKIP_ALIGNMENT" != "true" ]; then
                REQUIRED=1; REASON="UMI-tools dedup log (with_umi=true, umi_dedup_tool=umitools)"
            else
                REQUIRED=0; REASON="UMI-tools dedup log conditional on with_umi=true and umi_dedup_tool=umitools (got with_umi=$WITH_UMI, umi_dedup_tool=$UMI_DEDUP_TOOL)"
            fi
            return 0
            ;;
        */samtools_stats/*.umi_dedup.sorted.bam.*)
            if [ "$WITH_UMI" = "true" ] && [ "$SKIP_ALIGNMENT" != "true" ]; then
                REQUIRED=1; REASON="UMI-dedup BAM stats (with_umi=true)"
            else
                REQUIRED=0; REASON="UMI-dedup BAM stats conditional on with_umi=true (got with_umi=$WITH_UMI)"
            fi
            return 0
            ;;
        */samtools_stats/*.markdup.sorted.bam.*|*/picard_metrics/*)
            if [ "$WITH_UMI" != "true" ] && [ "$SKIP_MARKDUPLICATES" != "true" ] && [ "$SKIP_ALIGNMENT" != "true" ]; then
                REQUIRED=1; REASON="markdup/Picard stats"
            else
                REQUIRED=0; REASON="markdup/Picard stats skipped (with_umi=$WITH_UMI, skip_markduplicates=$SKIP_MARKDUPLICATES)"
            fi
            return 0
            ;;
        */samtools_stats/*.sorted.bam.*)
            if [ "$SKIP_ALIGNMENT" != "true" ]; then
                REQUIRED=1; REASON="sorted BAM stats"
            else
                REQUIRED=0; REASON="sorted BAM stats skipped (skip_alignment=$SKIP_ALIGNMENT)"
            fi
            return 0
            ;;
    esac

    # QC-gated contributors (BAM-QC rules need aligned BAMs).
    case "$rel" in
        */rseqc/*|*/featurecounts/*|*/dupradar/multiqc/*|*/qualimap/*)
            if [ "$SKIP_QC" != "true" ] && [ "$SKIP_ALIGNMENT" != "true" ]; then
                REQUIRED=1; REASON="BAM QC contributor"
            else
                REQUIRED=0; REASON="BAM QC contributor skipped (skip_qc=$SKIP_QC, skip_alignment=$SKIP_ALIGNMENT)"
            fi
            return 0
            ;;
        fq_lint/trimmed/*)
            # fq_lint_trimmed is gated on `!skip_linting && !skip_trimming`
            # (modules/fastq_qc.oxoflow); skip_trimming=true therefore leaves
            # this contributor absent even when skip_linting is false.
            if [ "$SKIP_LINTING" != "true" ] && [ "$SKIP_TRIMMING" != "true" ]; then
                REQUIRED=1; REASON="fq lint table (trimmed reads)"
            else
                REQUIRED=0; REASON="trimmed fq lint table skipped (skip_linting=$SKIP_LINTING, skip_trimming=$SKIP_TRIMMING)"
            fi
            return 0
            ;;
        fq_lint/raw/*)
            # fq_lint_raw is gated only on `!skip_linting`; it stays required
            # whenever linting is enabled, including under skip_trimming=true.
            if [ "$SKIP_LINTING" != "true" ]; then
                REQUIRED=1; REASON="fq lint table (raw reads)"
            else
                REQUIRED=0; REASON="raw fq lint table skipped (skip_linting=$SKIP_LINTING)"
            fi
            return 0
            ;;
        fq_lint/*)
            if [ "$SKIP_LINTING" != "true" ]; then
                REQUIRED=1; REASON="fq lint table"
            else
                REQUIRED=0; REASON="fq lint table skipped (skip_linting=$SKIP_LINTING)"
            fi
            return 0
            ;;
        fastqc/raw/*)
            if [ "$SKIP_FASTQC" != "true" ]; then
                REQUIRED=1; REASON="FastQC raw report"
            else
                REQUIRED=0; REASON="FastQC raw report skipped (skip_fastqc=$SKIP_FASTQC)"
            fi
            return 0
            ;;
        fastqc/trim/*|trimgalore/*)
            if [ "$SKIP_TRIMMING" != "true" ]; then
                REQUIRED=1; REASON="TrimGalore/FastQC trimmed report"
            else
                REQUIRED=0; REASON="TrimGalore/FastQC trimmed report skipped (skip_trimming=$SKIP_TRIMMING)"
            fi
            return 0
            ;;
    esac

    REQUIRED=1
    REASON="core contributor"
    return 0
}

STAGED=0
SKIPPED=0
for f in "$@"; do
    rel="$f"
    case "$f" in
        "$OUT_PREFIX"*) rel="${f#"$OUT_PREFIX"}" ;;
    esac

    classify "$rel"

    sample_id=$(path_sample "$rel")
    if [ -n "$sample_id" ] && sample_dropped "$sample_id" \
        && ! is_pretrim_contributor "$rel"; then
        warn "skipping contributor for sample $sample_id dropped by min_trimmed_reads: $f"
        SKIPPED=$((SKIPPED + 1))
        continue
    fi
    if [ -n "$sample_id" ] && sample_mapped_dropped "$sample_id" \
        && ! is_pre_mapped_contributor "$rel"; then
        warn "skipping contributor for sample $sample_id dropped by min_mapped_reads: $f"
        SKIPPED=$((SKIPPED + 1))
        continue
    fi

    if [ "$REQUIRED" -ne 1 ]; then
        if [ -e "$f" ]; then
            warn "ignoring conditional contributor not active for this run: $f ($REASON)"
        else
            warn "skipping missing optional/conditional contributor: $f ($REASON)"
        fi
        SKIPPED=$((SKIPPED + 1))
        continue
    fi

    case "$f" in
        *.stat)
            # Real RSEM 1.3.x writes <prefix>.stat/ as a directory containing
            # <prefix>.cnt (MultiQC searches *.cnt recursively); keep accepting
            # a non-empty legacy regular .stat file for compatibility.
            if [ -d "$f" ]; then
                stat_cnt="$(basename "$f" .stat).cnt"
                [ -s "$f/$stat_cnt" ] || die "required MultiQC contributor is missing/empty RSEM .stat count file: $f/$stat_cnt ($REASON)"
            elif [ -L "$f" ] || [ -e "$f" ]; then
                [ -f "$f" ] || die "required MultiQC contributor is not a regular file or RSEM .stat directory: $f ($REASON)"
                [ -s "$f" ] || die "required MultiQC contributor is empty: $f ($REASON)"
            else
                die "required MultiQC contributor is missing: $f ($REASON)"
            fi
            ;;
        *)
            if [ ! -f "$f" ]; then
                die "required MultiQC contributor is missing: $f ($REASON)"
            fi
            if [ ! -s "$f" ]; then
                die "required MultiQC contributor is empty: $f ($REASON)"
            fi
            ;;
    esac

    # MultiQC 1.35's RSeQC junction_saturation parser divides by the last
    # novel-junction count and aborts the whole RSeQC module on zero (it only
    # guards the all-junctions column). Skip just that sample's plot script
    # when a denominator is zero so the remaining RSeQC sections still render;
    # normal non-zero files are staged unchanged.
    case "$f" in
        *.junctionSaturation_plot.r)
            if ! awk '
                /^[xyzw]=c\(/ {
                    key = substr($0, 1, 1)
                    val = $0
                    sub(/^[xyzw]=c\(/, "", val)
                    sub(/\)$/, "", val)
                    n = split(val, a, ",")
                    last[key] = a[n] + 0
                    seen[key] = 1
                }
                END {
                    if (seen["x"] && seen["y"] && seen["z"] && seen["w"]) {
                        if (last["y"] == 0 || last["z"] == 0 || last["w"] == 0) exit 1
                    }
                    exit 0
                }
            ' "$f"; then
                warn "skipping RSeQC junction_saturation script with zero saturation denominator (MultiQC ZeroDivisionError guard): $f"
                SKIPPED=$((SKIPPED + 1))
                continue
            fi
            ;;
    esac

    case "$f" in
        */rnaseq_qc_results.txt)
            d="$STAGE_DIR/$(basename "$(dirname "$f")")"
            mkdir -p "$d"
            cp -L "$f" "$d/"
            ;;
        */quant.sf)
            d="$STAGE_DIR/$(basename "$(dirname "$f")")"
            mkdir -p "$d"
            cp -L "$f" "$d/"
            ;;
        *.stat)
            if [ -d "$f" ]; then
                # Preserve the real RSEM .stat directory so MultiQC's rsem
                # module can find <sample>.cnt inside it.
                cp -RL "$f" "$STAGE_DIR/"
            else
                cp -L "$f" "$STAGE_DIR/"
            fi
            ;;
        */kallisto_quant.log)
            cp -L "$f" "$STAGE_DIR/$(basename "$(dirname "$f")").kallisto_quant.log"
            ;;
        *)
            cp -L "$f" "$STAGE_DIR/"
            ;;
    esac
    STAGED=$((STAGED + 1))
done

CORE_FILES=(
    multiqc_config.yml
    fail_trimmed_samples_mqc.tsv
    fail_mapped_samples_mqc.tsv
    strand_check_summary_mqc.json
    strand_check_composition_mqc.json
    name_replacement.txt
    multiqc_sample_merge.yml
    nf_core_rnaseq_software_mqc_versions.yml
    workflow_summary_mqc.yaml
    methods_description_mqc.yaml
)
for core in "${CORE_FILES[@]}"; do
    if [ "$core" = "name_replacement.txt" ]; then
        [ -f "$STAGE_DIR/$core" ] || die "staged MultiQC dir missing core file: $core"
    else
        [ -s "$STAGE_DIR/$core" ] || die "staged MultiQC dir missing/empty core file: $core"
    fi
done

if [ "$STAGED" -eq 0 ]; then
    die "no MultiQC contributors were staged"
fi
echo "staged $STAGED MultiQC contributor(s); skipped $SKIPPED optional/conditional contributor(s)"
