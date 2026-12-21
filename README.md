# oxo-flow-rnaseq — RNA-seq: alignment, quantification and QC

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-rnaseq-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-rnaseq-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-rnaseq-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> ⇄ Official port of [`nf-core/rnaseq`](https://github.com/nf-core/rnaseq) @ `3.28.0` — same tools, same versions, same commands. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Run a complete bulk RNA-seq analysis on paired-end reads: FastQC and fq lint
raw-read QC, TrimGalore adapter/quality trimming, STAR alignment, Picard
duplicate marking, Salmon alignment-mode quantification with tximport-merged
gene/transcript count tables and SummarizedExperiment R objects, StringTie
reference-guided transcript assembly and quantification, featureCounts gene
counts, RSeQC / dupRadar / Qualimap QC, DESeq2 sample-level QC (PCA, sample
distances, size factors), strand-specific bigWig tracks, and one final
MultiQC report with the nf-core/rnaseq custom content. The pipeline follows
the upstream default path (aligner `star_salmon`, trimmer `trimgalore`),
with every tool and command pinned to nf-core/rnaseq 3.28.0 — from raw
FASTQs to a single report with gene counts, transcript-level quantification
and per-sample QC.

## Installation

### 1. Install oxo-flow

This workflow requires **oxo-flow >= 0.38.0** (validated and CI-pinned on
v0.38.0 with a verified release-asset SHA-256; the STAR-index URL/missing-source
fail-closed tests rely on 0.38 behaviour). Release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz && sudo mv oxo-flow /usr/local/bin/
```

Alternatively via conda:

```bash
conda install -c bioconda oxo-flow-cli
```

(The conda package may lag behind releases; binaries for other platforms are
on the [releases page](https://github.com/Traitome/oxo-flow/releases).)

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-rnaseq.git
cd oxo-flow-rnaseq
```

### 3. Requirements

**Reference data:** `fasta` and `gtf` are required inputs. The remaining
upstream `PREPARE_GENOME` artifacts are derived from them when the config key
is empty (mirroring upstream: `gene_bed` via ea-utils gtf2bed, `chrom_sizes`
via `samtools faidx`, `transcript_fasta` via RSEM `rsem-prepare-reference`),
or provided directly:

- `fasta` — reference genome (uncompressed FASTA)
- `gtf` — gene annotation (GTF)
- `transcript_fasta` — transcriptome FASTA (upstream `--transcript_fasta`);
  used by Salmon alignment-mode quant and the bowtie2 / salmon / kallisto
  index builders; empty = derived from fasta + gtf
- `gene_bed` — 12-column BED of the same genes (RSeQC input); empty = derived
  from the GTF
- `chrom_sizes` — UCSC chrom.sizes file; empty = derived from the fasta

All branch index builders ARE ported as when-gated rules: STAR
(`prepare_genome::star_index`, from the processed `genome.fa` +
`gtf.processed.gtf`) plus HISAT2 / RSEM / Salmon / Bowtie2 (from the
transcript FASTA, upstream `BOWTIE2_BUILD`) / Kallisto. When the
corresponding `config.<tool>_index` key is **empty**, the index is built from
the configured reference (not from hardcoded fixture paths); for real data you
may also set `config.star_index` / `config.hisat2_index` /
`config.rsem_index` / `config.salmon_index` / `config.bowtie2_index` /
`config.kallisto_index` to your own index directories, which are validated and
staged instead of rebuilt.

**Reads:** `reads_dir/<sample>_R1.fastq.gz` and `reads_dir/<sample>_R2.fastq.gz` (one pair per sample). Multi-pair samples add lane-style suffixes: `reads_dir/<sample>_R1_001.fastq.gz`, `<sample>_R2_001.fastq.gz`, ... — every file matching `<sample>_R{read}*.fastq.gz` is concatenated per mate by `fastq_qc::cat_reads` into `results/read_merging/<sample>_1/2.merged.fastq.gz` in sorted order, exactly like upstream CAT_FASTQ (single-pair samples pass through byte-identically).
(paired-end only). The sample cohort is declared in `[[sample_groups]]`.

The repository ships tiny synthetic fixtures for all of the above
(`test/fixtures/`), so the default config validates and dry-runs cleanly.

**Compute:** per-rule resources reproduce the upstream process labels
(`[rules.resources]`). STAR alignment is the most demanding rule — 12 CPUs /
72 GB; the majority of rules run on 6 CPUs / 36 GB or 1 CPU / 6 GB. Plan
node capacity accordingly.

**Tool delivery:** conda environments with pinned versions. Every rule
declares `[rules.environment] conda = "envs/<tool>.yaml"` (38 environments
in `envs/`), with each package version pinned exactly to the upstream
nf-core/rnaseq 3.28.0 module environment (e.g. `star=2.7.11b`,
`salmon=2.11.0`, `multiqc=1.35`; `envs/cat_fastq.yaml` carries the upstream
CAT_FASTQ coreutils/grep/gzip/lbzip2/sed/tar pins). No containers are used —
you need conda or mamba to create and activate these environments.

## Usage

```bash
# Point OXO at your oxo-flow binary (>= 0.38.0; validated on 0.38.0)
export OXO=oxo-flow

# 1. Validate and lint the workflow
"$OXO" validate main.oxoflow
"$OXO" lint main.oxoflow

# 2. Preview the execution plan (fixtures are the default config)
"$OXO" dry-run main.oxoflow --samples first:1

# 3. Run with your own data: set reads_dir, fasta, gtf and the sample list
#    (star_index / transcript_fasta / gene_bed / chrom_sizes are derived from
#    the configured references when left empty), then
"$OXO" run main.oxoflow

# Acceptance test (validate + lint + dry-run + debug + offline executed tests):
./test/run.sh
```

### Running on your own data

> **Important — strandedness default differs from upstream.** Upstream
> nf-core/rnaseq infers each library's strandedness automatically (`auto`);
> this port defaults to `strandedness = "unstranded"` (fidelity row 1). For
> strand-specific libraries, set `strandedness=forward` or
> `strandedness=reverse` (or add a per-sample `strandedness` column via
> `metadata_file`) before running. Leaving the default on a stranded library
> silently affects HISAT2 `--rna-strandness`, featureCounts `-s`, Qualimap,
> dupRadar, Salmon, StringTie, RSEM and kallisto library types and suppresses
> the strand-specific bigWig tracks; check RSeQC `infer_experiment` in the
> MultiQC report to confirm the library strandedness.

The default config points `reads_dir`, `fasta`, `gtf`, `gene_bed`,
`chrom_sizes` and `transcript_fasta` at `test/fixtures/` (with `star_index`
left empty so the STAR builder derives it from the configured references), so
a fresh clone validates and dry-runs cleanly. For a real analysis, override
the paths and the sample list on the command line — no workflow edits needed:

```bash
# 1. Select your samples explicitly (do NOT edit [[sample_groups]] in the
#    workflow). Per-project sample lists use a samplesheet — TSV/CSV/JSON
#    with `name` and `samples` columns:
cat > samples.tsv <<'EOF'
name	samples
cohort	SRR6357072,SRR6357076,SRR6357079
EOF

# 2. Dry-run with the samplesheet + overrides to check the plan (paths
#    resolve relative to the workflow dir; absolute paths work too).
#    Run flags come BEFORE the KEY=VALUE overrides.
"$OXO" dry-run main.oxoflow --samples @samples.tsv \
    reads_dir=/data/project/reads \
    fasta=/data/ref/GRCh38.fa \
    gtf=/data/ref/gencode.v47.annotation.gtf \
    gene_bed= \
    chrom_sizes= \
    transcript_fasta= \
    gencode=true \
    featurecounts_group_type=gene_type \
    out_dir=/data/project/results
#    Optional: star_index=/data/ref/star_index stages a pre-built STAR index;
#    leave it empty (default) to build one from fasta + gtf. Per-sample
#    metadata is read from `[workflow] metadata_file` (see below), not a
#    KEY=VALUE override.

# 3. Same command with `run`:
"$OXO" run main.oxoflow --samples @samples.tsv <overrides...>

#    or filter by name / pilot size without touching the samplesheet:
"$OXO" run main.oxoflow --samples SRR6357072,SRR6357076 <overrides...>
"$OXO" run main.oxoflow --samples first:1 <overrides...>   # 1-sample pilot
```

Key points:

- **`KEY=VALUE` overrides** replace the fixture defaults per run (trailing
  positional arguments *after* the workflow file and all run flags —
  `KEY=VALUE` and `--KEY=VALUE` both work; run flags like `--samples` must
  come **before** the overrides). Set `reads_dir`, `fasta` and `gtf` at
  minimum; `star_index` (and `gene_bed` / `chrom_sizes` / `transcript_fasta`)
  can be left at their empty defaults to derive from the configured
  references (`prepare_genome` chain; see fidelity row 2) — `gene_bed` /
  `chrom_sizes` / `transcript_fasta` shipped defaults point at the fixtures,
  so an explicit empty override (`gene_bed=`) selects the derive branch
  (empty-override support requires oxo-flow >= 0.18.2, #437).
- **GENCODE references** (the dominant real-world annotation): set
  `gencode=true` (featureCounts/biotype and transgenes use `gene_type` even
  when `featurecounts_group_type` keeps its default).
  featureCounts/biotype grouping uses `-g gene_type`, `additional_fasta`
  transgenes use `gene_type`, the `transcript_fasta` derived from a GENCODE
  GTF gets its `|`-joined headers truncated automatically (upstream
  PREPROCESS_TRANSCRIPTS_FASTA_GENCODE), and the Salmon pseudo index receives
  `--gencode`. tx2gene/tximport keeps `gtf_group_features` (default
  `gene_id`) as upstream does.
- **The STAR index** is built by `prepare_genome::star_index` from the
  processed `results/reference/genome.fa` + `gtf.processed.gtf`, so it
  follows your configured `fasta` / `gtf` (including `additional_fasta`
  transgenes). To reuse a pre-built index instead, point
  `star_index=<dir>` at a directory containing `SAindex` — it is validated
  and symlinked in. `prepare_genome::star_index_path_guard` fails closed if
  the supplied path resolves to or overlaps the declared output directory, so
  a supplied index (or a sentinel inside it) is never cleaned away.
- **Every user-supplied staging path has an output-less preflight ownership
  guard** (`*_path_guard`) that canonicalizes source/target and fails closed
  before cleanup when the configured path is missing/wrong-typed, resolves to
  the declared output path, or overlaps it (source inside target or target
  inside source). This covers the other branch indexes (`hisat2_index`,
  `bowtie2_index`, `rsem_index`, `salmon_index`, `kallisto_index`),
  `bbsplit_index`, `sortmerna_index`, `gene_bed`, `chrom_sizes`, and
  `transcript_fasta`. Directory/file staging whose source already resolves to
  the valid declared target is left untouched (no self-symlink); archive
  extraction or GENCODE in-place preprocessing of a source equal to the target
  fails closed. Rule shells repeat the canonical containment/no-op checks as
  defense in depth.
- **Per-sample metadata** (e.g. `strandedness`) goes in a TSV referenced by
  `[workflow] metadata_file = "meta.tsv"` — first column = sample id,
  additional columns become `{meta.<column>}` values. This is a
  `[workflow]` table key (the engine does not accept it as a CLI
  `KEY=VALUE` override); add the line to the workflow if you need
  per-sample values (see "Per-sample strandedness" below).
- **Sample names must match the FASTQ file names**:
  `reads_dir/<sample>_R1.fastq.gz` / `<sample>_R2.fastq.gz`.

#### Sizing `--max-threads` on shared servers

The plan-time resource summary (`total N threads declared, max M
threads/rule`) adds up every rule's declared threads across the whole DAG —
it is an upper bound for a serial-queue host, not the concurrent footprint.
On a shared server, cap concurrent thread usage with:

```bash
"$OXO" run main.oxoflow --max-threads 32
```

`--max-threads` (and `--max-memory`) cap what the scheduler runs
concurrently: rules keep their declared upstream resources (STAR 12 CPUs /
72 GB is the largest), but the engine never runs more work than the cap
allows — a rule whose declared request *exceeds* the cap aborts the run
before anything executes ("resource budget too small"), so the cap must be
at least the largest single rule (STAR: 12 threads / 72 GB; the majority of
rules want 6 CPUs / 36 GB or 1 CPU / 6 GB). Rule of thumb for
interactive/shared hosts: set `--max-threads` to about half the node's
cores (≥ 12 so STAR fits) so other users keep headroom; leave `0`
(auto-detect) only on dedicated nodes. `--max-memory` works the same way in
MB (≥ 73728 for the STAR branch).

The pipeline follows the upstream default path:

```
FASTQ ──> fq lint ──> FastQC (raw) ──> TrimGalore (+FastQC trim) ──> fq lint (trimmed)
      ──> STAR (star_salmon quantifier args) ──> samtools sort + index + stats
      ──> Salmon quant (alignment mode on the toTranscriptome BAM, tx2gene
           mapping from the GTF) ──> tximport merged gene/transcript tables
           ──> SummarizedExperiment RDS objects (gene + transcript)
      ──> Picard MarkDuplicates ──> samtools index + stats (markdup)
      ──> StringTie (reference-guided assembly + gene abundance)
      ──> featureCounts (gene counts) ──> biotype MultiQC table
      ──> RSeQC (bam_stat, infer_experiment, inner_distance, junction_annotation,
                 junction_saturation, read_distribution, read_duplication)
      ──> dupRadar ──> Qualimap
      ──> DESeq2 QC (PCA, sample distances, size factors)
      ──> bigWig tracks (strand-specific for stranded libraries, combined always)
      ──> MultiQC report (with the upstream custom content: fail_trimmed /
           fail_mapped tables, strandedness checks, salmon, DESeq2, sample
           merge, versions)
```

### Configuration

All upstream `params.*` of the ported path are exposed as `[config]` keys with
the upstream defaults:

| config key | upstream | default | notes |
|---|---|---|---|
| `out_dir` | `--outdir` | `results` | |
| `reads_dir` | (samplesheet) | `test/fixtures/raw` | input FASTQs |
| `fasta` | `--fasta` | `test/fixtures/reference/genome.fa` | reference genome (uncompressed FASTA) |
| `gtf` | `--gtf` | `test/fixtures/reference/genes.gtf` | gene annotation GTF |
| `star_index` | STAR index | (empty) | empty = built by `prepare_genome::star_index` from the processed `genome.fa` + `gtf.processed.gtf`; a user-supplied directory containing `SAindex` is validated and staged, with a preflight guard refusing a source that resolves to or overlaps the declared output path |
| `metadata_file` | (samplesheet) | (empty) | **[workflow] table key** (`[workflow] metadata_file = "meta.tsv"`), not a CLI `KEY=VALUE` override: first column = sample id, additional columns become per-sample `{meta.<column>}` values; the `strandedness` column is consumed by every strandedness branch and the MultiQC strand check (see "Per-sample strandedness" below) |
| `strandedness` | samplesheet column | `unstranded` | pipeline-level default; overridden per sample by a `metadata_file` `strandedness` column (`forward` / `reverse` / `unstranded`); `auto` and empty cells fall back to this key, and an unresolved `auto`/empty resolves to the rules' unstranded else-branch. The MultiQC wrapper accepts `auto` and compares each sample's resolved value. **Differs from upstream auto-inference — see the warning under "Running on your own data"** |
| `aligner` | `--aligner` | `star_salmon` | `star_salmon` (default), `star_rsem`, `hisat2`, `bowtie2_salmon` are ported; downstream paths follow `results/<aligner>/` like upstream |
| `pseudo_aligner` | `--pseudo_aligner` | (empty) | empty = alignment-mode Salmon only; `salmon` / `kallisto` ported (see fidelity rows 24-27) |
| `bowtie2_index` | `--bowtie2_index` | (empty) | empty = built from `transcript_fasta` by the `bowtie2_index` builder when the branch is enabled; a user-supplied path is symlinked in |
| `kallisto_index` | `--kallisto_index` | (empty) | empty = built from `transcript_fasta` by the `kallisto_index` builder when the branch is enabled; a user-supplied path is symlinked in |
| `pseudo_aligner_kmer_size` | `--pseudo_aligner_kmer_size` | `31` | `kallisto index -k` (upstream default) |
| `gene_bed` | `--gene_bed` | `test/fixtures/reference/gene.bed` | 12-column BED for RSeQC; empty = derived from the GTF by `prepare_genome::gene_bed` (ea-utils gtf2bed) |
| `chrom_sizes` | `--chrom_sizes` | `test/fixtures/reference/chrom_sizes.txt` | UCSC chrom.sizes for the bigWig rules; empty = derived from the fasta by `prepare_genome::chrom_sizes` (`samtools faidx`) |
| `transcript_fasta` | `--transcript_fasta` | `test/fixtures/reference/transcripts.fa` | Salmon alignment-mode quant + the bowtie2 / salmon / kallisto index builders; empty = derived from fasta + gtf by `prepare_genome::transcript_fasta` (RSEM); plain or `.gz` paths accepted; with `gencode=true` the header `|`-joined identifiers are truncated (`cut -d '|' -f1`, upstream PREPROCESS_TRANSCRIPTS_FASTA_GENCODE) — the same truncation also applies to a user-provided transcript FASTA when `gencode=true` |
| `gff` | `--gff` | (empty) | annotation in GFF3 format; set instead of `gtf` — converted to GTF by `prepare_genome::gffread_gtf` (gffread `--keep-exon-attrs -F -T`, plain or `.gz`) |
| `additional_fasta` | `--additional_fasta` | (empty) | extra genome sequences (e.g. ERCC spike-ins): concatenated onto the genome and appended to the GTF as transgenes (fasta2gtf.py, biotype from `featurecounts_group_type` — or `gene_type` when `gencode=true`), like upstream CUSTOM_CATADDITIONALFASTA; plain or `.gz` |
| `skip_gtf_filter` | `--skip_gtf_filter` | `false` | skip CUSTOM_GTFFILTER (GTF filtered to the genome's sequence names; runs when the upstream `filter_gtf_needed` gate holds) |
| `skip_gtf_transcript_filter` | `--skip_gtf_transcript_filter` | `false` | keep GTF lines without a `transcript_id` (gtffilter.py `--skip_transcript_id_check`) |
| `gencode` | (GENCODE genome config) | `false` | **Set for GENCODE/Ensembl annotations.** Switches featureCounts/biotype grouping to `-g gene_type` (instead of `featurecounts_group_type`), sets `additional_fasta` transgenes to `gene_type`, truncates `|`-joined transcript-FASTA headers (`cut -d '|' -f1`, upstream PREPROCESS_TRANSCRIPTS_FASTA_GENCODE), and passes `--gencode` to the Salmon pseudo index. tx2gene/tximport keeps `gtf_group_features` (default `gene_id`) as upstream does |
| `salmon_quant_libtype` | `--salmon_quant_libtype` | (empty) | empty = derive from `strandedness` (forward → ISF, reverse → ISR, else IU); set e.g. `A` for auto-detection |
| `min_trimmed_reads` | `--min_trimmed_reads` | `10000` | chain-wide per-sample drop filter: `fastq_qc::trimmed_read_gate` counts each sample's trimmed R2 FASTQ once (4-line records) into `logs/trim_gate/{sample}.pass` (`1` pass / `0` drop, threshold `reads >= min_trimmed_reads`); every post-trim per-sample rule declares the marker input and gates its `when` on it, aggregation rules filter quant inputs by the marker, and `stage_multiqc.sh`/`multiqc_custom_content.py` exclude dropped samples from downstream contributors; if every sample is dropped (zero passing markers, e.g. threshold above all samples' trimmed reads), `tximport`/`tximport_rsem`/`tximport_pseudo`/`rsem_merge_counts` fail closed before R/merge with an error naming `min_trimmed_reads` and the `logs/trim_gate` markers, exit nonzero, remove stale declared outputs, and publish no empty/placeholder matrices (adjust `min_trimmed_reads` to your data or use `skip_trimming=true` where appropriate); bypassed when `skip_trimming=true` (marker `1`, upstream runs no trim-count drop filter there); also drives the MultiQC fail_trimmed table (`n <= threshold` listing quirk preserved) |
| `min_mapped_reads` | `--min_mapped_reads` | `5` | MultiQC fail_mapped table |
| `stranded_threshold` | `--stranded_threshold` | `0.8` | RSeQC strand classification |
| `unstranded_threshold` | `--unstranded_threshold` | `0.1` | RSeQC strand classification |
| `featurecounts_group_type` | `--featurecounts_group_type` | `gene_biotype` | GTF attribute used as the group feature (biotype table + `additional_fasta` transgenes); ignored for featureCounts/transgenes when `gencode=true` (uses `gene_type`) |
| `featurecounts_feature_type` | `--featurecounts_feature_type` | `exon` | |
| `extra_fqlint_args` | `--extra_fqlint_args` | `--disable-validator P001` | |
| `skip_fastqc` | `--skip_fastqc` | `false` | |
| `skip_linting` | `--skip_linting` | `false` | |
| `skip_trimming` | `--skip_trimming` | `false` | supported: `trim_skip_passthrough(_umi)` exposes raw/UMI-extracted reads at the canonical trimmed paths; trimmed FastQC/reports and the min_trimmed_reads drop filter are skipped like upstream (`trimmed_read_gate` writes `1`) |
| `skip_markduplicates` | `--skip_markduplicates` | `false` | supported: `markdup_skip_passthrough` exposes the sorted BAM + index at the canonical markdup paths; Picard metrics/markdup stats are skipped like upstream |
| `skip_qc` | `--skip_qc` | `false` | featureCounts / RSeQC / dupRadar / Qualimap / DESeq2 QC / contaminant screening |
| `skip_bigwig` | `--skip_bigwig` | `false` | |
| `skip_stringtie` | `--skip_stringtie` | `false` | |
| `skip_quantification_merge` | `--skip_quantification_merge` | `false` | skips the cross-sample tximport merge + SummarizedExperiment rules; DESeq2 QC tables live in the MultiQC rule's `expand_inputs` (not hard inputs), so the MultiQC rule still runs and staging skips the missing tables as optional contributors (fidelity row 35) |
| `skip_deseq2_qc` | `--skip_deseq2_qc` | `false` | same optional gather-channel handling as `skip_quantification_merge`: MultiQC is not pruned and staging skips the missing DESeq2 QC tables (fidelity row 35) |
| `deseq2_vst` | `--deseq2_vst` | `true` | variance stabilizing transformation for DESeq2 QC |
| `gtf_group_features` | `--gtf_group_features` | `gene_id` | GTF attribute used as the primary gene identifier by `tx2gene`/`tx2gene_rsem`/`tx2gene_pseudo` (`--gene-id`) |
| `gtf_extra_attributes` | `--gtf_extra_attributes` | `gene_name` | comma-separated extra GTF attributes for `tx2gene*` (`--gene-name`) |
| `with_umi` | `--with_umi` | `false` | UMI extraction + UMI-tools/UMICollapse dedup branch |
| `umitools_grouping_method` | `--umitools_grouping_method` | `directional` | passed to UMI-tools `--method` and mapped to UMICollapse `--algo` (`directional→dir`, `adjacency→adj`, `cluster→cc`); UMICollapse accepts only those three (umitools-only `unique`/`percentile` fail closed) and resolves its jar dynamically from the installed wrapper's share directory |
| `umitools_umi_separator` | `--umitools_umi_separator` | (empty) | when non-empty passed as `--umi-separator` (UMI-tools) / `--umi-sep` (UMICollapse) |
| `umi_discard_read` | `--umi_discard_read` | `0` | only `0` is supported; `1`/`2` (upstream R1/R2 read-discard option after UMI extraction) fail closed instead of dropping a mate |
| `contaminant_screening` | `--contaminant_screening` | (empty) | `kraken2` / `kraken2_bracken` / `sylph` branch (gated by `!skip_qc`) |
| `contaminant_screening_input` | `--contaminant_screening_input` | `trimmed` | only `trimmed` is supported; any other value fails closed |
| `save_trimmed` / `save_align_intermeds` | `--save_trimmed` / `--save_align_intermeds` | `false` | accepted for parity; trimmed FASTQs and intermediate BAMs are kept at results/ paths regardless |

### Per-sample strandedness

Add `metadata_file = "meta.tsv"` to the `[workflow]` table (relative to the
workflow directory, or an absolute path) pointing at a TSV whose first column
is the sample id and whose `strandedness` column carries per-sample values:

```toml
[workflow]
name = "oxo-flow-rnaseq"
version = "1.0.0"
metadata_file = "meta.tsv"
```

```
sample    strandedness
S1        forward
S2        unstranded
```

The engine loads `metadata_file` only from `[workflow]`; passing
`metadata_file=...` as a CLI `KEY=VALUE` override is not honored.

Every strandedness consumer (HISAT2 `--rna-strandness`, featureCounts `-s`,
dupRadar, Qualimap, Salmon `libType`, StringTie `--fr/--rf`, RSEM, kallisto,
bigWig FW/REV gating) resolves `STRANDEDNESS` per sample instance from this
column; the per-sample `strandedness_meta` rule writes the same resolved
value for `multiqc_custom_content`, which compares each sample's RSeQC
inference against its own declared value (not one global value). A missing
row/column renders an empty value and warns at plan time, then falls back to
`config.strandedness`; `auto` cells also fall back to the config value, and
an unresolved global `auto`/empty resolves to the unstranded else-branch used
by the rules. `bigwig_fw` / `bigwig_rev` run only for `forward` / `reverse`
samples (plan-time pruning). No Salmon `--libType A` inference run is
performed.

### Reference chain

`prepare_genome::*` canonicalizes the reference inputs once per run into
`results/reference/`:

```
gtf.gtf (or gffread GFF->GTF) --> gtf.filtered.gtf (CUSTOM_GTFFILTER, gated) --> gtf.processed.gtf (+ transgenes)
genome.fa (gunzipped, + additional_fasta)
transcripts.fa (RSEM-derived or preprocessed user copy)
```

All downstream rules consume the canonical artifacts, so `.gz` inputs and
`additional_fasta` work transparently. The STAR index
(`prepare_genome::star_index`) is a when-gated builder rule consuming
`reference/genome.fa` + `reference/gtf.processed.gtf` (transgenes included);
a non-empty `config.star_index` directory is validated
(`SAindex` required) and staged instead.

### Outputs

`results/` mirrors the upstream `outdir/` layout under `results/<aligner>/`
(aligner = `star_salmon`):

- `read_merging/` — `<id>_1.merged.fastq.gz` / `<id>_2.merged.fastq.gz` (CAT_FASTQ)
- `reference/` — canonical `gtf.gtf`, `gtf.filtered.gtf`, `gtf.processed.gtf`, `genome.fa`, `transcripts.fa`, `star_index/` (reference chain + STAR builder output)
- `fastqc/raw/`, `fastqc/trim/` — FastQC HTML + zip for raw and trimmed reads
- `fq_lint/raw/`, `fq_lint/trimmed/` — fq lint reports
- `trimgalore/` — trimmed FASTQs and trimming reports
- `star_salmon/` — `<id>.Aligned.out.bam`, `<id>.Aligned.toTranscriptome.out.bam`,
  `<id>.sorted.bam`(+`.bai`), `<id>.markdup.sorted.bam`(+`.bai`),
  `<id>/quant.sf`, `<id>/quant.genes.sf`, `<id>/logs/salmon_quant.log`,
  `<id>_meta_info.json`, `<id>_lib_format_counts.json` (Salmon alignment mode),
  `salmon.merged.*` (tximport tables),
  `salmon.merged.gene/transcript.SummarizedExperiment.rds` (+ their
  `.R_sessionInfo.log`), `salmon.merged.tx2gene.tsv` /
  `salmon.merged.tx2gene_augmented.tsv`
- `star_salmon/stringtie/` — `<id>.transcripts.gtf`, `<id>.gene.abundance.txt`,
  `<id>.coverage.gtf`, `<id>.ballgown/` (moved alongside but not declared as
  a rule output)
- `star_salmon/deseq2_qc/` — `deseq2.dds.RData`, `deseq2.pca.vals.txt`,
  `deseq2.plots.pdf`, `deseq2.sample.dists.txt`, `size_factors/`,
  `star_salmon.pca.vals_mqc.tsv`, `star_salmon.sample.dists_mqc.tsv`,
  `R_sessionInfo.log`, `deseq2.qc.status`. On degenerate matrices (<=1 sample
  or <=1 gene) the status file says `skipped`, PCA/distance tables are
  header-only, the PDF states the skip reason, and MultiQC staging omits the
  DESeq2 section instead of plotting fabricated coordinates (a 1-sample pilot
  still completes green).
- `star_salmon/log/` — STAR logs (`*.Log.final.out`, `*.Log.out`,
  `*.Log.progress.out`, `*.SJ.out.tab`)
- `star_salmon/samtools_stats/` — `*.sorted.bam.{stats,flagstat,idxstats}` and
  `*.markdup.sorted.bam.{stats,flagstat,idxstats}`
- `star_salmon/picard_metrics/` — `*.markdup.sorted.metrics.txt`
- `star_salmon/featurecounts/` — `*.featureCounts.tsv`(+`.summary`),
  `*.biotype_counts_mqc.tsv`, `*.biotype_counts_rrna_mqc.tsv`
- `star_salmon/rseqc/` — per-module `bam_stat/`, `infer_experiment/`,
  `inner_distance/{txt,pdf,rscript}/`, `junction_annotation/{pdf,bed,xls,log,rscript}/`,
  `junction_saturation/{pdf,rscript}/`, `read_distribution/`,
  `read_duplication/{pdf,xls,rscript}/`
- `star_salmon/dupradar/` — `scatter_plot/`, `box_plot/`, `histogram/`,
  `gene_data/`, `intercepts_slope/`, `multiqc/`, `<id>.R_sessionInfo.log`
- `star_salmon/qualimap/<id>/` — Qualimap RNA-seq QC results
- `star_salmon/bigwig/` — `<id>.forward.bigWig`, `<id>.reverse.bigWig`,
  `<id>.bigWig` (FW/REV only for stranded libraries; with the default global
  `strandedness = "unstranded"` only the single `<id>.bigWig` is produced per
  sample — the upstream test run's FW/REV bigWigs come from per-sample
  strandedness columns)
- `multiqc/` — custom content files and
  `multiqc/star_salmon/{multiqc_report.html, multiqc_report_data/, multiqc_report_plots/}`
  (data/plots exported since `export_plots: true` mirrors upstream). The mqc
  custom content feeds MultiQC from `results/multiqc/` (fail_trimmed /
  fail_mapped, strand checks, sample merge, software versions) and the
  producers' dirs (`<aligner>/deseq2_qc/`, `featurecounts/`,
  `dupradar/multiqc/`) — see fidelity row 31 for the publishing deltas vs
  upstream. No `pipeline_info/` is produced.

With `aligner = "bowtie2_salmon"` the alignment outputs land under
`results/bowtie2_salmon/` (`<id>.bam`, `<id>.sorted.bam`+`.bai`,
`<id>/quant.sf` + `salmon.merged.*` tables, `log/<id>.bowtie2.log`), and the
Salmon quant dirs are `results/bowtie2_salmon/<id>/` with `logs/salmon_quant.log`
— exactly the upstream `params.aligner`-based layout. Note (live on synthetic
fixtures, engine 0.15.0): under a contiguous aligner the ~30% spliced fixture
reads map clipped and their positional collisions dominate dupRadar's density
plot — `duprateExpDensPlot` dies with a NaN bandwidth, upstream script
unchanged. Alignment, Salmon quant and DESeq2 all pass; the dupRadar density
plot needs real-library data. With
`pseudo_aligner = "salmon"` the quant dirs are `results/salmon/<id>/` and the
quant rules also publish `results/salmon/<id>_meta_info.json` and
`results/salmon/<id>_lib_format_counts.json` (same copies as alignment mode).
With
`pseudo_aligner = "kallisto"` the quant dirs are `results/kallisto/<id>/`
(`abundance.tsv`, `abundance.h5`, `run_info.json`, `kallisto_quant.log`) and
the merged tables/SE RDS are named `kallisto.merged.*` / `kallisto.*.rds`.

## Source

Upstream: [`nf-core/rnaseq`](https://github.com/nf-core/rnaseq) @ `3.28.0`
(commit `f24c6c0e9469d04975d87c3a8bf9020800978782`), licensed MIT. Created
2026-08-15; this workflow may lag behind upstream releases. See `NOTICE.md`
for upstream attribution and the licensing of copied files.

## Fidelity

Commands mirror the upstream modules byte-for-byte under default parameters
(flag-for-flag, including upstream quirks such as `samtools stats` receiving
the `.bai` as a positional argument and RSeQC's stdout redirections). Upstream
process labels are reproduced as `[rules.resources]`. Every tool is pinned to
the exact upstream conda version (see `envs/`).

Known, documented deviations:

| # | upstream (3.28.0) | port | reason |
|---|---|---|---|
| 1 | Per-sample strandedness from the samplesheet (`auto` supported) | Ported via a `[workflow] metadata_file` `strandedness` column: `forward` / `reverse` / `unstranded` resolve per sample, empty / `auto` / missing cells fall back to `config.strandedness`, bigWig FW/REV rules prune per sample at plan time; `strandedness_meta` passes the same resolved values to the MultiQC strand check and the wrapper accepts global/per-sample `auto` | `auto` resolves to the pipeline-level value instead of a Salmon `--libType A` inference run; an unresolved global `auto`/empty uses the unstranded else-branch; runs without a `metadata_file` keep the previous single-config behavior |
| 2 | `PREPARE_GENOME` derives the reference artifacts (gene_bed via EAUTILS_GTF2BED, chrom_sizes via SAMTOOLS_FAIDX, transcript_fasta via RSEM_PREPAREREFERENCE) and builds the branch indexes (STAR / HISAT2 / RSEM / Salmon) | The artifact derivations are ported as `prepare_genome::gene_bed` / `chrom_sizes` / `transcript_fasta` builder rules (empty config key = derive from fasta + gtf like upstream; non-empty key = the user path is symlinked in); the index builders: STAR (`prepare_genome::star_index`) / HISAT2 / RSEM / Salmon / Bowtie2 / Kallisto all via when-gated builder rules consuming the configured reference artifacts | The GTF preprocessing chain is ported (CUSTOM_GTFFILTER with the upstream `filter_gtf_needed` gate, gffread GFF→GTF, additional_fasta transgenes, GENCODE preprocessing, `.gz` references — see `modules/prepare_genome.oxoflow`); fasta and gtf remain required inputs; user-supplied `bbsplit_index` / `sortmerna_index` paths are staged into the canonical dir like upstream `UNTAR_BBSPLIT_INDEX` / `UNTAR_SORTMERNA_INDEX` (`.tar.gz`/`.tgz`/`.tar` archives untarred, directories symlinked) |
| 3 | Non-default branches: `star_rsem`, `hisat2`, `bowtie2_salmon`, `--with_umi`, `--pseudo_aligner salmon`, `--pseudo_aligner kallisto` | Ported — see rows 16-27 for their deviations | RSEM runs in `--alignments` mode in every RSEM path, exactly like upstream (the nf-core `as_quantification` mode never existed in the rnaseq pipeline) |
| 4 | SALMON_QUANT (alignment mode) + CUSTOM_TX2GENE + TXIMETA_TXIMPORT + SUMMARIZEDEXPERIMENT_* — the default-path quantification chain | Ported as `quantification::salmon_quant` / `tx2gene` / `tximport` / `summarizedexperiment` | The upstream 4-process chain is mirrored as 4 rules; tx2gene runs on the first sample's quant dir (upstream `.first()`) and honors `gtf_group_features` / `gtf_extra_attributes`; the SE process runs twice (gene + transcript) inside one rule with the upstream `--assay_names` values and matching upstream matrix-file order (counts, counts_length_scaled, counts_scaled, lengths, tpm for genes; counts, lengths, tpm for transcripts), passing `tx2gene_augmented.tsv` to the transcript SE as upstream does and publishing both `*.R_sessionInfo.log` files; Salmon quant rules publish the `<id>_meta_info.json` / `<id>_lib_format_counts.json` copies declared by the upstream module |
| 5 | `min_trimmed_reads` gate drops failing samples from the downstream chain | Ported chain-wide: `fastq_qc::trimmed_read_gate` counts each sample's trimmed R2 FASTQ once into `logs/trim_gate/{sample}.pass` (4-line records; `1` when `reads >= config.min_trimmed_reads`, upstream's drop threshold; `skip_trimming=true` writes `1`). All 119 post-trim per-sample rules declare the marker input and gate `when` on `regex_extract(..., '([01])', 1) == 1` (including the `fastqc_filtered_*` variants, now at upstream's post-trim drop point instead of a second post-filter count); `tximport`/`tximport_rsem`/`tximport_pseudo`/`rsem_merge_counts` skip marker-0 quant inputs and fail closed on missing markers, missing passing-sample outputs, or zero passing samples (all samples dropped) before invoking R/paste, clearing stale declared outputs and leaving no partial matrices; `stage_multiqc.sh` skips post-trim contributors for dropped samples (raw/trim QC and fail_trimmed table still included) and `multiqc_custom_content.py` excludes their alignment/strand rows | Faithful to upstream 3.28's `FASTQ_FASTQC_UMITOOLS_TRIMGALORE` `ch_trim_reads` filter: low-read samples are trimmed and listed in `fail_trimmed_samples_mqc.tsv` but excluded from filtration/alignment/quantification/counts/DESeq2; the fail_trimmed TSV keeps the upstream `n <= threshold` listing quirk (a sample exactly at the threshold passes the drop but is still listed). Executed two-sample low-read engine test + numeric matrix/DESeq2 assertions and mutations cover the drop, the skip_trimming bypass, and all-samples-dropped fail-closed behavior for every aggregation rule/shell path (including guard-removal mutations that reproduce the cryptic R `length(files) > 0` failure and an engine rerun at the default 10000 threshold) |
| 6 | `skip_trimming` / `skip_markduplicates` rewire the downstream inputs (QC runs on raw / sorted BAM) | `trim_skip_passthrough(_umi)` links raw/UMI-extracted reads at the canonical trimmed-read paths and `markdup_skip_passthrough` links the sorted BAM + index at the canonical markdup paths (exclusive twins; no trim FastQC/reports, no Picard metrics/markdup stats, no trim-count filter) | Restores upstream skip semantics while keeping static downstream paths; downstream QC/MultiQC see the same artifacts as upstream (skip wiring covered by executed tests + mutations) |
| 7 | `save_trimmed` / `save_align_intermeds` control publication; intermediates live in workdir | Trimmed FASTQs and intermediate BAMs are always kept at `results/` paths (they double as run checkpoints) | oxo-flow re-executes from declared outputs |
| 8 | RSeQC PDFs are published upstream: `*.pdf` outputs of RSEQC_JUNCTIONANNOTATION (`splice_events.pdf`, `splice_junction.pdf`), RSEQC_JUNCTIONSATURATION (`junctionSaturation_plot.pdf`), read_duplication and inner_distance — plus two zero-byte touch placeholders (`junction.pdf`, `events.pdf`) | The same PDFs are kept under `junction_annotation/pdf/`, `junction_saturation/pdf/`, `read_duplication/pdf/`, `inner_distance/pdf/` with `<id>.`-prefixed tool-native names (e.g. `<id>.splice_events.pdf`); the zero-byte `junction.pdf` / `events.pdf` touch placeholders are not produced. `junction_annotation` also publishes `bed/<id>.junction.Interact.bed` (upstream `interact_bed` emit) | Layout only — the published artifact set is the same; the touch placeholders are upstream artifacts MultiQC ignores |
| 9 | `BEDTOOLS_GENOMECOV_FW/REV` swap their prefixes between forward and reverse libraries | `genomecov_fw` always emits `<id>.forward` (strand `+`), `genomecov_rev` always `<id>.reverse` (strand `-`) | With pipeline-level strandedness both rules never run together; the published artifact set is identical |
| 10 | `workflow_summary_mqc.yaml` and `methods_description_mqc.yaml` MultiQC sections (Nextflow-param rendered) | Generated by `scripts/multiqc_custom_content.py` (`workflow_summary_mqc.yaml`, `methods_description_mqc.yaml`) | `paramsSummaryMap` runs only over params passed as `--config` CLI flags plus hardcoded port options (`strandedness`, `reads_dir`); Core group shows the engine version / command instead of Nextflow runtime info |
| 11 | Merged-mode software versions are runtime-collated from per-process `versions.yml` | Static `nf_core_rnaseq_software_mqc_versions.yml` pinned to the env versions | Tools are pinned in `envs/*.yaml`; there are no per-process version captures in oxo-flow |
| 12 | `CUSTOM_MULTIQCCUSTOMBIOTYPE` supports `--max_biotypes` via `ext.args` | Fixed at the upstream default `100` | The upstream pipeline never sets it |
| 13 | STRINGTIE_STRINGTIE (default path, runs on the markdup BAM with `-G gtf -e`) | Ported as `quantification::stringtie` (`--fr`/`--rf` from strandedness like upstream; gated on `!skip_stringtie && !skip_alignment`) with per-rule scratch, stale rule-scoped output clearing, and synchronous publish | The `<id>.ballgown/` directory is moved into `results/` but is not declared as a rule output (upstream emits it); scratch/cleaning keeps failed or rerun attempts from leaking/reusing intermediates |
| 14 | DESEQ2_QC (default path, runs on `salmon.merged.gene_counts_length_scaled.tsv` with `--id_col 1 --sample_suffix '' --count_col 3`, `--vst TRUE` by default) | Ported as `quantification::deseq2_qc` with the upstream header sed (label `star_salmon`); the upstream script is adapted (same statistics/plotting path) to keep every declared output satisfiable on degenerate matrices: `deseq2.qc.status` marks `skipped`, PCA/distance tables are header-only, the PDF states the skip reason, and MultiQC staging omits the DESeq2 section (upstream's module marks those outputs optional and emits no files) | Blind design (`design=~1`, as upstream), with the upstream sample-name group decomposition (Group1/Group2 coldata columns split on `_` when the sample names decompose consistently); the `star_salmon.*_mqc.tsv` tables are kept in `results/` (upstream feeds them to MultiQC without publishing). `skip_deseq2_qc=true` / `skip_quantification_merge=true` / `skip_qc=true` still leave the MultiQC rule running because its DESeq2 tables are `expand_inputs` gather channels; staging skips them as optional with a warning (row 35) and the report renders without the DESeq2 section |
| 15 | UMI extraction (`umitools`), BBSplit, SortMeRNA/Bowtie2/Ribodetector rRNA removal | Ported as when-gated rules (off by default, same gates as upstream: `with_umi` / `!skip_bbsplit` / `remove_ribo_rna` + `ribo_removal_tool`) | The four trimmed-read variants each feed the aligners, quantification and MultiQC exactly like upstream; `cat_fastq` multi-pair read merging is ported as `fastq_qc::cat_reads` (input_groups, single-pair samples pass through byte-identically; `envs/cat_fastq.yaml` carries the upstream coreutils pins). UMI `umitools_grouping_method` and `umitools_umi_separator` are wired into UMI-tools/UMICollapse dedup; UMICollapse resolves its jar dynamically from the installed wrapper's share directory and accepts only `directional`/`adjacency`/`cluster` (other methods fail closed); `umi_discard_read` 1/2 (upstream R1/R2 read-discard option after UMI extraction) fails closed rather than silently dropping or keeping a mate. All three upstream `ribo_removal_tool` values are wired (row 29 for ribodetector) |
| 16 | UMI transcriptome intermediates are unpublished Nextflow work-dir files (`{id}.bam`, `{id}.sorted.bam`, `{id}.filtered.bam` from `bam_dedup_umi`'s SAMTOOLS_SORT / UMITOOLS_PREPAREFORRSEM) | Stable canonical names: `{sample}.transcriptome.sorted.bam` → `{sample}.umi_dedup.transcriptome.sorted.bam` → `{sample}.umi_dedup.transcriptome.bam` → `{sample}.umi_dedup.transcriptome.filtered.bam` | oxo-flow has no work dirs; every intermediate is a declared output. Published names are unchanged upstream (logs, stats, prepared BAM) |
| 17 | UMI dedup outputs are tool-specific upstream (`{prefix}.dedup.bam` from UMITOOLS_DEDUP, `{prefix}.UMICollapse.bam` from UMICOLLAPSE) | All four umitools variants and the umicollapse variant write the shared path `{sample}.markdup.sorted.bam` (exclusive when-gates; downstream rules resolve one path) | Duplicate-output exclusive-gate idiom — same published artifact set per config; the `.log` / `_UMICollapse.log` logs keep their tool-specific names |
| 18 | Transcriptome-side BAM stats (`samtools_stats` for `{prefix}.umi_dedup.transcriptome.sorted.bam`) | Only the dedup-side stats are ported (`{aligner}/samtools_stats/{sample}.umi_dedup.transcriptome.sorted.bam.{stats,flagstat,idxstats}`); the coordinate-sorted index + sort-side stats are not | Sort-side stats and the index are unpublished upstream unless `--save_umi_intermeds`; dedup-side stats publish unconditionally. MultiQC excludes the transcriptome stats upstream too (`bam_dedup_umi` never mixes them into `multiqc_files`) — the port mirrors that |
| 19 | `RSEM_PREPAREREFERENCE` emits `transcripts.fa` next to the index | The `rsem_index` builder does not emit it; the separate `prepare_genome::transcript_fasta` builder derives `reference/transcripts.fa` for the Salmon / bowtie2 / pseudo-alignment consumers (gated off the star_rsem branch) | Nothing in the RSEM chain consumes `transcripts.fa`; the align-mode RSEM input is the toTranscriptome BAM |
| 20 | `STAR_ALIGN` passes no `--limitBAMsortRAM` | The port adds `--limitBAMsortRAM $(( effective_memory_mb * 1000000 ))` | Without it STAR's 50 GB default sort-RAM cap can fail on small hosts; the value is derived from the rule's memory like every other engine resource |
| 21 | `HISAT2_EXTRACTSPLICESITES` names the splice-site file after the GTF (`{gtf.baseName}.splice_sites.txt`) | Fixed canonical path `reference/genes.splice_sites.txt` | The port's hisat2 index builder and align rules consume it; the align command's `--rna-strandness` is rendered via a shell branch (FR forward / RF reverse / omitted unstranded — same values as the upstream `meta.strandedness` branch) |
| 22 | `SALMON_QUANT` (alignment mode) runs without `--no-version-check` | The port adds `--no-version-check` | Pre-existing port-wide deviation kept for consistency across all salmon quant rules (bam / umi / pseudo) |
| 23 | RSEM tximport reads the flat per-sample `*.isoforms.results` files; `DESEQ2_QC_RSEM` passes `--id_col 1 --sample_suffix '' --count_col 3` via the rsem deseq2 config | `tx2gene_rsem` stages the first sample's `isoforms.results` in a private `mktemp` scratch dir, clears stale outputs, and fails closed if that input is missing or empty (same first-sample semantics as the salmon tx2gene); `deseq2_qc_rsem` passes the three args explicitly | The args equal the port script defaults but are passed explicitly for parity; the private flat staging preserves the upstream first-sample `.first()` semantics without a shared cwd `qfirst` directory |
| 24 | `bowtie2_salmon` aligner: `BOWTIE2_ALIGN` (sort_bam=false → `samtools view` keeps the query-grouped orig_bam) → `BAM_SORT_STATS_SAMTOOLS` → `QUANTIFY_BAM_SALMON` on the orig_bam; the BAM-chain prefix is hardcoded `salmon.merged` | Ported as `alignment::bowtie2_index` + `bowtie2_align` (+3 read-source variants) + `samtools_sort_bowtie2`; `quantification::salmon_quant_bowtie2` quantifies the orig_bam (`-t transcript_fasta -a orig_bam`); tx2gene/tximport/SE/DESeq2 share the star_salmon rules via widened when-gates | The upstream `salmon.merged` prefix quirk is preserved (quantify_bam_salmon.config hardcodes it for both aligners); the UMI transcriptome chain (`bam_sort_transcriptome_bowtie2` → dedup → `salmon_quant_umi`) mirrors the STAR chain; the MultiQC fail_mapped table uses upstream 3.28's `aligner_display_name` column — `Bowtie2 overall alignment rate (%)` for bowtie2_salmon (and `STAR uniquely mapped reads (%)` for STAR), with the percent parsed from `{id}.bowtie2.log` ("N% overall alignment rate") — matching upstream rather than the older hardcoded STAR header |
| 25 | `kallisto` pseudo-aligner: `KALLISTO_INDEX` (`kallisto index -k 31 -i kallisto tx.fa`, process_medium) + `KALLISTO_QUANT` (process_high, `--gtf`, `--fr/--rf-stranded` from strandedness, `2> >(tee log)`) | Ported as `quantification::kallisto_index` + `kallisto_quant_pseudo` (+4 read-source variants) reusing the salmon pseudo branch's when gates; each quant rule runs in per-rule scratch, clears rule-scoped outputs at start, and writes the log synchronously before publishing; tx2gene/tximport/SE/DESeq2 pseudo rules are shared via widened when-gates with the tool label (`--quant-type`, MultiQC `KALLISTO DESeq2 ...` labels) | The port scripts (tx2gene.py / tximport.r) already handle kallisto (`abundance.tsv`, `dropInfReps=TRUE`); `-k` comes from `config.pseudo_aligner_kmer_size` (upstream default 31); extra_kallisto_quant_args stays at the upstream default (null); synchronous scratch logging avoids the upstream tee-append race on reruns |
| 26 | `KALLISTO_QUANT` logs: upstream publishes the work-dir `{prefix}.log` (the `.run_info.json` and `.log` copies are unpublished, saveAs null) and feeds MultiQC from the work dir | The port declares `{pseudo_aligner}/<id>/kallisto_quant.log` as a rule output and stages it into MultiQC as `<id>.kallisto_quant.log` | oxo-flow has no work dirs, so the log must be a declared output to reach MultiQC; the MultiQC kallisto module matches by content ("[quant] finding pseudoalignments for the reads"), so the per-sample rename is safe |
| 27 | `DESEQ2_QC_PSEUDO` MultiQC labels come from `params.pseudo_aligner` (SALMON / KALLISTO) | The port derives the label from `config.pseudo_aligner` at render time (`tr [:lower:] [:upper:]`) | Config-derived label — same value as upstream's param-derived label |
| 28 | `PREPARE_GENOME` output (transgenes from `additional_fasta` included) feeds `STAR_GENOMEGENERATE`, so the upstream STAR index contains the transgene sequences | `prepare_genome::star_index` is a when-gated builder rule consuming `results/reference/genome.fa` + `gtf.processed.gtf` (transgenes included), so the STAR index follows the configured `fasta`/`gtf`; a user-supplied `config.star_index` directory is validated (`SAindex`) and staged instead, and the output-less `prepare_genome::star_index_path_guard` rejects a source that resolves to or overlaps the declared output path before any cleanup | Resolved in this audit: the earlier pre-DAG `[[references]]` builder used hardcoded fixture paths and could not see processed transgenes; moving it into the reference-rule chain fixes both the config-path and transgene deviations and clears stale/missing outputs fail-closed. The sentinel/ownership guard prevents `rm -rf` of a supplied index that aliases the output path |
| 29 | `RIBODETECTOR` rRNA removal (`--ribo_removal_tool ribodetector`): `SEQKIT_STATS` on the filtered reads derives the read length (`getReadLengthFromSeqkitStats`: mean of `avg_len` rounded, fallback 100), then `ribodetector_cpu` filters both reads (`-l <len> -t <cpus>`), process_medium 6/36G, conda `bioconda::ribodetector=0.3.3` (no openjdk — the CPU binary embeds its runtime) | Ported as `fastq_qc::seqkit_stats` (+`_bbsplit`) + `fastq_qc::ribodetector` (+`_bbsplit`) with the same awk mean/round/fallback read-length derivation, published as `ribodetector/{sample}_1/_2.non_rRNA.fastq.gz` + `{sample}.log`; aligner and pseudo-quantification read the ribodetector outputs via the `_ribodetector` twins (STAR ×2, HISAT2, Bowtie2, Salmon pseudo, Kallisto pseudo); `fq_lint_rrna_ribodetector` + `fastqc_filtered_ribodetector` mirror the other rRNA branches' QC | The GPU flag is dropped: upstream `--use_gpu_ribodetector` switches to the `ribodetector` binary + GPU accelerator profile; the port always runs `ribodetector_cpu` (no GPU resources in oxo-flow) — the config comment documents the divergence. Unlike SortMeRNA/Bowtie2, ribodetector is ML-based and reference-free, so `rrna_fastas` / `sortmerna_index` / `bowtie2_rrna_index` are not read on this branch (the `rrna_fastas_prepare` gate stays `sortmerna \|\| bowtie2` like upstream) |
| 30 | Contaminant screening (`--contaminant_screening kraken2 \| kraken2_bracken \| sylph`, gated on `!params.skip_qc`): Kraken2 2.1.6 (`--confidence 0.05 --minimum-hit-groups 3` + `--gzip-compressed --paired --report`), Bracken 3.1 (`-d -i -o` on the report), Sylph 0.9.0 (`profile -c 100 -u`), sylph-tax 1.2.0 (`taxprof <profiles> -t <taxonomy>`, output `.sylphmpa`) | Ported as `contaminant::kraken2` / `contaminant::bracken` / `contaminant::sylph_profile` / `contaminant::sylphtax_taxprof` (module `modules/contaminant_screening.oxoflow`, gated on `config.contaminant_screening && !config.skip_qc` like upstream, published under `contaminant_screening/`); kraken DBs, sylph DB and taxonomy config are user-provided via `config.kraken_db` / `config.sylph_db` / `config.sylph_taxonomy` (fail-style like the GTDB/geNomad conventions — the engine cannot download them mid-run) | Two divergences: `contaminant_screening_input` is fixed to `trimmed` (upstream default `unmapped` reads STAR's `Unmapped.out` reads, which the port's star_align rules do not emit; any non-`trimmed` value fails closed); a comma-separated `sylph_db` list is not supported (the port takes the whole value as one DB path) — both recorded in the config comments and Not ported. `save_kraken_assignments`/`save_kraken_unassigned` write into the Kraken2 results directory; paired FASTQ inputs are passed with `--paired` like upstream |
| 31 | `pipeline_info/` published (runtime-collated software versions + report); MultiQC custom content (`fail_trimmed` / `fail_mapped`, strand checks, deseq2 pca/dists, biotype, dupradar) is fed to MultiQC unpublished; no `reference/` or `read_merging/` top-level dirs | No `pipeline_info/` — the software-versions YAML publishes as `multiqc/nf_core_rnaseq_software_mqc_versions.yml` and feeds MultiQC from there (row 11 covers the collation gap); mqc custom content publishes to `results/multiqc/` (top level) and the producing rule's dir (`<aligner>/deseq2_qc/`, `featurecounts/`, `dupradar/multiqc/`); port-only top-level `reference/` (canonical reference chain) and `read_merging/` (CAT_FASTQ merges), `*.R_sessionInfo.log` files published next to their producers | oxo-flow re-executes from declared outputs, so every artifact MultiQC consumes stays published (rows 7/16 rationale); `pipeline_info` equivalents live next to the MultiQC inputs |
| 32 | 3.28.0 module environments add dependencies the ported rules never invoke (tag-file verified): `pigz=2.8` (`modules/nf-core/bbmap/bbsplit/environment.yml`), `conda-forge::pigz=2.8` (`modules/nf-core/bowtie2/align/environment.yml`), `coreutils=9.5` + `pigz=2.8` (`modules/nf-core/kraken2/kraken2/environment.yml`), `conda-forge::jq=1.8.2` (`modules/nf-core/tximeta/tximport/environment.yml`), the umitools py stack `future=0.18.3 / matplotlib=3.8.2 / numpy=1.26.4 / pandas=2.2.0 / pybktree=1.1 / python=3.9.18 / regex=2023.12.25 / scipy=1.12.0` (`modules/nf-core/umitools/dedup/environment.yml`) | None present in port `envs/` (grep-verified absent) | Ported rule commands never shell those binaries; carrying them would grow conda-solver surface without fidelity gain. Separately: the merged `envs/python.yaml` (cat_additional_fasta + gtffilter) follows the newer gtffilter pin `conda-forge::python=3.14.5` (tag catadditionalfasta stays 3.12.2; merged env is stdlib-only), the `envs/cat_fastq.yaml` environment was added with the upstream CAT_FASTQ pins (`coreutils=9.5 grep=3.11 gzip=1.13 lbzip2=2.5 sed=4.8 tar=1.34`) so `cat_reads` and the skip passthrough rules no longer use the system environment, and the `python=3.12.12` / `rich` entries in `envs/multiqc.yaml` are port-carried additions, not tag-sourced |
| 33 | 3.28.0 adds `conf/containers_{docker,singularity_oras,singularity_https,conda_lock_files}_{amd64,arm64}.config` profile wiring, reworks `.github` CI, and deletes `bin/fastq_dir_to_samplesheet.py` | Not ported — no oxo-flow expression | Container addressing is engine-level (`[rules.container]`) in oxo-flow, with no per-arch profile configs; cohorts come from `[[sample_groups]]`, so the samplesheet generator has no port entrypoint; the upstream `.github` surface is Nextflow-CI-specific |
| 34 | `PICARD_MARKDUPLICATES` and `QUALIMAP_RNASEQ` hardcode the 36G-label JVM heap (`-Xmx29491m` / `--java-mem-size=29491M`); `BBMAP_BBSPLIT` (`-Xmx58982M`) and `UMICOLLAPSE` (`-Xmx184320M`) likewise use fixed heaps | All four derive the heap from the rule's effective memory (clamped to the machine/cgroup): Picard uses 100% of `{effective_memory_mb}` (36864M at 36G — the port's existing behavior, higher than the upstream 80% heap); Qualimap and BBSplit use 80%; UMICollapse uses 90%. On declared budgets Qualimap/BBSplit/UMICollapse reproduce the upstream heaps (29491M for 36G, 58982M for 72G, 184320M for 200G); on a smaller host every heap scales down. | Sizes JVM rules to the cgroup/machine-clamped memory instead of assuming a 36G+/72G+/200G+ node, while leaving JVM overhead headroom and preserving the upstream heaps for Qualimap/BBSplit/UMICollapse on declared-budget nodes |
| 35 | MultiQC merged mode receives a channel of contributors; inactive branches simply contribute no files | Shared `multiqc`/`multiqc_pseudo` staging (`scripts/stage_multiqc.sh`) fails closed on required/core contributors and skips missing/inactive optional/conditional contributors with an explicit warning; `.stat` is RSEM-only (required for `aligner=star_rsem`, optional otherwise), UMI-tools logs/stats are conditional on `with_umi`/`umi_dedup_tool`, aligner-specific logs/Salmon `quant.sf` and pseudo-alignment quant/kallisto logs are selected by aligner/pseudo-aligner, `fq_lint/raw` is required when `skip_linting=false` while `fq_lint/trimmed` is optional when `skip_linting=true` or `skip_trimming=true` (matching the `fq_lint_trimmed` gate), and DESeq2 tables are optional when `skip_qc`/`skip_deseq2_qc`/`skip_quantification_merge`, when `deseq2.qc.status` marks a degenerate skip, or when <2 samples. In the `multiqc`/`multiqc_pseudo` rule declarations the DESeq2 tables are `expand_inputs` gather channels rather than HARD `input`, so a skipped DESeq2 producer no longer prunes the whole MultiQC consumer in the engine's dead-node propagation. Staged core files are validated non-empty before MultiQC and the report html/data/plots are validated after; RSeQC junction_saturation plot scripts with a zero saturation denominator are skipped with a warning (MultiQC 1.35 ZeroDivisionError guard) so the remaining RSeQC sections still render; publishing removes stale declared report outputs (html/data/plots, including nested debris from prior failed publishes) before moving fresh files, making `--rerun` idempotent. | Restores upstream channel semantics that the port's shared input list flattened; avoids strict-mode `cp` failures on absent conditional inputs while still catching genuinely missing core outputs. `tximport_pseudo` likewise filters to the active quant file type (`quant.sf` for salmon, `abundance.tsv` for kallisto) instead of copying a missing alternate |

## Not ported (metadata `excluded`)

`auto` strandedness inference without a `[workflow] metadata_file` column
(with the column, `auto` / empty values fall back to `config.strandedness` —
no Salmon `--libType A` inference run). `umi_discard_read` values 1/2
(upstream's R1/R2 read-discard option after UMI extraction) fail closed;
the port is paired-end only and does not drop a mate. The
`--use_gpu_ribodetector` flag is dropped: the port always runs
`ribodetector_cpu` (see fidelity row 29).
User-supplied `bbsplit_index` / `sortmerna_index` bundles are staged like
upstream (`.tar.gz`/`.tgz`/`.tar` archives untarred into the canonical dir,
plain directories symlinked; gtf, gff, fasta, additional_fasta and
transcript_fasta accept plain or `.gz` paths). The contaminant-screening
`unmapped` input mode is not ported and any non-`trimmed` value fails closed
(see fidelity row 30).

## Test

```bash
bash test/run.sh
```

Runs `validate` + `lint` + `dry-run` (plus DAG-ordering and wildcard-expansion
regression checks) against the default fixture config, then the offline
executed suites: environment-pin + container audit, DESeq2 degenerate-input
and SummarizedExperiment assay-mapping tests (base R with deterministic stub
packages), STAR index builder shell tests, skip_trimming / skip_markduplicates
passthrough + gate-matrix tests (including real-engine marker-boundary
checks for the shared trim_gate gate and rendered MultiQC-shell staging),
the chain-wide min_trimmed_reads gate (marker-rule/static contract, `trim_gate.py`
unit boundary, an executed target-scoped engine run with boundary stubs on a
1200-read S1 + 5-read S2 cohort asserting S2 is excluded from alignment,
Salmon, tximport counts and DESeq2 plus skip_trimming bypass and gate-removal
mutations, an all-dropped engine rerun at the default 10000 threshold asserting
a clear fail-closed error with no stale tximport outputs or cryptic R failure,
executed MultiQC custom-content dropped-sample / fail_trimmed /
fail_mapped / strand checks with mutation probes, and executed
`tximport` / `rsem_merge_counts` / `tximport_rsem` / `tximport_pseudo`
marker-filter shells with dropped-marker skip, missing-marker and
missing-passing-file fail-closed cases, all-samples-dropped fail-closed cases
with stale-output/scratch assertions, and guard-removal mutations reproducing
the cryptic R failure), MultiQC staging tests across skip flags
(including omitted `--samples` and dropped-sample pre/post-trim staging with
mutation probes), UMI/contaminant/paired Kraken2/tx2gene_rsem/HISAT2/MultiQC
branch checks, fail-closed helper-script tests, and mutation self-tests; exits
non-zero on any failure. CI pins
oxo-flow v0.38.0 (`x86_64-unknown-linux-gnu` release asset, SHA-256 verified)
and installs base R for the offline stub-package tests. The offline suite
needs `bash`, `python3` (>=3.11 for `tomllib`), `Rscript`/`R CMD INSTALL`,
and `perl`; it downloads no tool environments (the trim-gate test runs
target-scoped engine dry-runs plus one target-scoped `oxo-flow run` against
deterministic boundary stubs on PATH).

The full suite remains the default. For CI and local iteration, `test/run.sh`
accepts named shards (`core`, `branches`, `audit-fixes`, `audit-sweep`,
`mutation`, or `mutation-1` / `mutation-2`); `all` runs every shard in order.
CI runs those shards as parallel `ubuntu-latest` jobs with a 45-minute per-job
cap so the long staging sweep and mutation matrix do not time out the whole
suite. `AUDIT_SWEEP_JOBS=N` sets the staging-sweep worker count, and
`MUTATION_JOBS=N` (with `MUTATION_SHARD=K/N` for repeated-case sharding) runs
mutation cases concurrently; each mutation still executes the targeted test
section that owns its assertion.

## License

The port itself is Apache-2.0 (see `LICENSE`). The upstream nf-core/rnaseq
pipeline is MIT (see `LICENSE.upstream`); module scripts and MultiQC assets
copied from upstream keep their MIT headers/attribution (see `NOTICE.md`).
