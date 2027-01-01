# oxo-flow-rnaseq — RNA-seq: alignment, quantification and QC

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-rnaseq-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-rnaseq-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-rnaseq-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> Official port of [`nf-core/rnaseq`](https://github.com/nf-core/rnaseq) @ `3.28.0` — same tool versions and equivalent analysis steps, invoked through oxo-flow. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Run a complete bulk RNA-seq analysis on paired-end reads: FastQC and fq lint
raw-read QC, TrimGalore adapter/quality trimming, STAR alignment, Picard
duplicate marking, Salmon alignment-mode quantification with tximport-merged
gene/transcript count tables and SummarizedExperiment R objects, StringTie
reference-guided transcript assembly and quantification, featureCounts gene
counts, RSeQC / dupRadar / Qualimap QC, DESeq2 sample-level QC (PCA, sample
distances, size factors), strand-specific bigWig tracks, and one final
MultiQC report with the nf-core/rnaseq custom content. The pipeline follows
the upstream default path (aligner `star_salmon`, trimmer `trimgalore`),
with tool versions pinned to the upstream nf-core/rnaseq 3.28.0 module
environments (the few port-only additions are recorded in
[`PORTING.md`](PORTING.md)) and the port's documented command deviations
recorded in [`PORTING.md`](PORTING.md) — from raw
FASTQs to a single report with gene counts, transcript-level quantification
and per-sample QC.

## Installation

### 1. Install oxo-flow

This workflow requires **oxo-flow >= 0.38.0** (validated and CI-pinned on
v0.38.0; the STAR-index URL/missing-source fail-closed tests rely on 0.38
behaviour). Release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.0/oxo-flow-v0.38.0-x86_64-unknown-linux-gnu.tar.gz
echo "a8896481d03e1145925c1c3b58676ca8a3015d6ee657ff661d0b9ce9180cd84e  oxo-flow.tar.gz" | sha256sum -c -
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

- `fasta` — reference genome (plain or `.gz` FASTA)
- `gtf` — gene annotation (GTF, plain or `.gz`)
- `transcript_fasta` — transcriptome FASTA (upstream `--transcript_fasta`);
  used by Salmon alignment-mode quant and the bowtie2 / salmon / kallisto
  index builders; empty = derived from fasta + gtf
- `gene_bed` — 12-column BED of the same genes (RSeQC input); empty = derived
  from the GTF
- `chrom_sizes` — UCSC chrom.sizes file; empty = derived from the fasta

All branch index builders are ported as when-gated rules: STAR
(`prepare_genome::star_index`, from the processed `genome.fa` +
`gtf.processed.gtf`) plus HISAT2 / RSEM / Salmon / Bowtie2 (from the
transcript FASTA, upstream `BOWTIE2_BUILD`) / Kallisto. When the
corresponding `config.<tool>_index` key is **empty**, the index is built from
the configured reference (not from hardcoded fixture paths); for real data you
may also set `config.star_index` / `config.hisat2_index` /
`config.rsem_index` / `config.salmon_index` / `config.bowtie2_index` /
`config.kallisto_index` to your own index directories, which are validated and
staged instead of rebuilt.

`prepare_genome::star_index` mirrors upstream `STAR_GENOMEGENERATE`
(`modules/nf-core/star/genomegenerate/main.nf:6,31,48,57-58`): it indexes the
FASTA with `samtools faidx`, computes `--genomeSAindexNbases` with the upstream
`gawk` `NUM_BASES` formula (capped at 14; 10 for the 4.2 Mb fixture) and passes
`--limitGenomeGenerateRAM` equal to 90% of the rule's effective memory. The
rule requests upstream `process_high` resources (12 CPUs / 72 GB,
`conf/base.config:43-47`).

**rRNA removal reference (`remove_ribo_rna = true`):**
`ribo_database_manifest` is a local manifest file; each non-empty line must be
a **local path** to an rRNA FASTA file (plain or `.gz`).
`fastq_qc::rrna_fastas_prepare` passes each entry to `gzip -cd`/`cp` and the
engine does not fetch URLs. The shipped default
`assets/rrna-db-defaults.txt` contains a single upstream SortMeRNA download
URL, so the reference-based `sortmerna` and `bowtie2` branches cannot use it
as-is: download that FASTA locally, create a local manifest containing its
path (or point `ribo_database_manifest` at your own local manifest), and set
`ribo_database_manifest=<local-manifest>`. `ribodetector` is reference-free
and does not read the manifest.

**Reads (paired-end only):** `reads_dir/<sample>_R1.fastq.gz` and
`reads_dir/<sample>_R2.fastq.gz` (one pair per sample). Multi-pair samples add
lane-style suffixes: `reads_dir/<sample>_R1_001.fastq.gz`,
`<sample>_R2_001.fastq.gz`, ... — every file matching
`<sample>_R{read}*.fastq.gz` is concatenated per mate by
`fastq_qc::cat_reads` into `results/read_merging/<sample>_1/2.merged.fastq.gz`
in sorted order, exactly like upstream CAT_FASTQ (single-pair samples pass
through byte-identically). The sample cohort is declared in
`[[sample_groups]]` (default fixture samples `S1`, `S2`; use `--samples` or a
samplesheet, see Usage).

The repository ships tiny synthetic fixtures for all of the above
(`test/fixtures/`), so the default config validates and dry-runs cleanly.

**Compute:** per-rule resources reproduce the upstream process labels
(`[rules.resources]`). On the default `star_salmon` path, STAR alignment and the
STAR index builder are the most demanding rules — 12 CPUs / 72 GB; the majority
of rules run on 6 CPUs / 36 GB or 1 CPU / 6 GB. Gated branches declare larger rules: UMI UMICollapse
dedup (`with_umi = true`, `umi_dedup_tool = "umicollapse"`; genome and
transcriptome chains) and the HISAT2 index builder (`aligner = "hisat2"`) each
request 12 CPUs / 200 GB. Plan node capacity and `--max-memory` for the branch
you intend to run (see "Sizing" below).

**Tool delivery and environments:** conda environments with pinned versions.
Every rule declares `[rules.environment] conda = "envs/<tool>.yaml"` (38
environments in `envs/`), with each package version pinned to the upstream
nf-core/rnaseq 3.28.0 module environment where upstream provides one (e.g.
`star=2.7.11b`, `salmon=2.11.0`, `multiqc=1.35`, `subread=2.1.1`,
`ucsc-bedclip=482`, `ucsc-bedgraphtobigwig=482`, `sylph-tax=1.9.0`;
`envs/cat_fastq.yaml` carries the upstream CAT_FASTQ
coreutils/grep/gzip/lbzip2/sed/tar pins). Documented port-only additions are
`samtools=1.21` in `envs/umitools.yaml` and `samtools=1.25` in
`envs/umicollapse.yaml` (for the transcriptome scratch index and
`samtools quickcheck`; upstream runs `SAMTOOLS_INDEX` as a separate process in
its samtools environment; 1.21 is the newest samtools co-installable with the
upstream `pysam=0.22.0` pin, which caps libzlib below 1.3.0 while samtools
>=1.22 requires libzlib >=1.3.1) plus the
merged python/multiqc entries in `PORTING.md` row 32. No containers are used —
you need **conda or mamba** installed. `oxo-flow run` creates each
content-addressed conda environment (`<name>-<hash8>`, hash of the YAML
content) on first use and reuses it; no manual activation is required. To
inspect or check a workflow's environments:

```bash
oxo-flow env list main.oxoflow    # rule env specs and backend
oxo-flow env check main.oxoflow   # check backend and env specs (not built envs)
```

`env check` checks the declared environment specifications and backend
availability (for example, it fails if `conda`/`mamba` is not on `PATH`) and
detects missing/invalid specs; it does **not** build environments and does
**not** verify that the content-addressed runtime environments already exist.
A successful `env check` can therefore report every rule `ok` with zero
environments built, so it is not proof of pre-staged/offline readiness.
`oxo-flow run` creates each missing runtime environment on first use.

For pre-staged or offline hosts, create the exact runtime environments ahead
of time. The runtime name is `<spec-name>-<sha256(spec-file)[:8]>`, where
`<spec-name>` is the `name:` field inside the YAML spec (not necessarily the
filename: `envs/sylphtax.yaml` declares `name: sylph-tax`), and the hash is
the first 8 hex characters of the SHA-256 of the spec file. For example:

```bash
spec=envs/sylphtax.yaml
name=$(awk '/^name:/{print $2; exit}' "$spec")
hash=$(sha256sum "$spec" | cut -c1-8)   # macOS: shasum -a 256 "$spec" | cut -c1-8
conda env create -n "${name}-${hash}" -f "$spec"   # sylph-tax-<hash8>
```

Note that `oxo-flow env create envs/<spec>` creates a standalone plain-name
environment from a spec and is not the runtime name a workflow uses.

## Usage

```bash
# Point OXO at your oxo-flow binary (>= 0.38.0; validated on 0.38.0)
export OXO=oxo-flow

# 1. Validate, lint and check the conda/mamba environment specs
"$OXO" validate main.oxoflow
"$OXO" lint main.oxoflow
"$OXO" env check main.oxoflow

# 2. Preview the execution plan (fixtures are the default config)
"$OXO" dry-run main.oxoflow --samples first:1

# 3. Quick fixture run: the shipped fixtures have 1200 reads/sample, below the
#    default min_trimmed_reads=10000 drop threshold, so lower the threshold
#    (environments are created on first use by `run`)
"$OXO" run main.oxoflow --samples first:1 min_trimmed_reads=1000

# 4. Run your own data (see "Running on your own data" below)
#    "$OXO" run main.oxoflow --samples @samples.tsv reads_dir=... fasta=... gtf=...

# Acceptance test (validate + lint + dry-run + debug + offline executed tests).
# Pre-existing results/, .oxo-flow/ and logs/ are backed up and restored.
./test/run.sh
```

### Running on your own data

> **Important — strandedness default differs from upstream.** Upstream
> nf-core/rnaseq infers each library's strandedness automatically (`auto`);
> this port defaults to `strandedness = "unstranded"` (see "Supported
> branches and known limitations"). For strand-specific libraries, set
> `strandedness=forward` or `strandedness=reverse` (or add a per-sample
> `strandedness` column via `metadata_file`) before running. Leaving the
> default on a stranded library silently affects HISAT2 `--rna-strandness`,
> featureCounts `-s`, Qualimap, dupRadar, Salmon, StringTie, RSEM and kallisto
> library types and suppresses the strand-specific bigWig tracks; check RSeQC
> `infer_experiment` in the MultiQC report to confirm the library strandedness.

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
  references (`prepare_genome` chain; see "Reference chain") — `gene_bed` /
  `chrom_sizes` / `transcript_fasta` shipped defaults point at the fixtures,
  so an explicit empty override (`gene_bed=`) selects the derive branch.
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
- **Drop threshold:** samples with fewer than `min_trimmed_reads` trimmed reads
  (default `10000`) are dropped from the downstream chain and listed in the
  MultiQC fail_trimmed table; if every sample is dropped the run fails closed
  before quantification. The shipped fixtures have 1200 reads/sample, so a
  fixture smoke run needs a lower threshold (e.g. `min_trimmed_reads=1000`).
- **Mapped-read threshold:** `min_mapped_reads` (default `5`) is a **percentage**
  of uniquely/overall mapped reads, matching upstream
  (`nextflow_schema.json:511-516`). After alignment,
  `mapped_read_gate_star` / `_hisat2` / `_bowtie2` parse the active aligner log
  into `logs/mapped_gate/{sample}.pass` (`1` when
  `percent >= min_mapped_reads`, `0` otherwise; a missing HISAT2 rate passes
  with a warning, a missing STAR/Bowtie2 rate is treated as 0 like upstream).
  Samples with marker `0` are excluded from alignment-derived quantification,
  markdup/UMI dedup, StringTie, featureCounts, BAM QC and bigWig and from the
  tximport/DESeq2 matrices; pseudo-alignment (`salmon`/`kallisto`) is not gated
  on it (`workflows/rnaseq/main.nf:414-471`). If every sample fails a gate the
  tx2gene/aggregation rules fail closed. The MultiQC `fail_mapped` table uses
  the same threshold; `multiqc_custom_content` declares expand-input wiring
  for the active aligner log (including `.hisat2.summary.log`, so targeted
  `skip_qc=true` closures still run the alignment chain) and fails closed
  when an expected HISAT2 summary is missing or malformed
  (`skip_alignment=true` excepted).
  The shipped fixtures map at the stub rate (90% / 95%),
  so the default `min_mapped_reads=5` keeps them; set `min_mapped_reads=0` only
  when you intentionally want all aligned samples retained.

#### Sizing `--max-threads` and `--max-memory` on shared servers

The plan-time resource summary (`total N threads declared, max M
threads/rule`) adds up every rule's declared threads across the whole DAG —
it is an upper bound for a serial-queue host, not the concurrent footprint.
On a shared server, cap concurrent usage with:

```bash
"$OXO" run main.oxoflow --max-threads 32 --max-memory 73728
```

`--max-threads` (CPUs) and `--max-memory` (MB) cap what the scheduler runs
concurrently: rules keep their declared upstream resources, but the engine
never runs more work than the cap allows — a rule whose declared request
*exceeds* the cap aborts the run before anything executes ("resource budget
too small"), so the cap must cover the largest single rule in the active
branch:

| Branch | Largest rule | `--max-threads` >= | `--max-memory` >= |
|---|---|---|---|
| default `star_salmon` | STAR align | 12 | 73728 MB (72 GB) |
| `with_umi=true` + `umi_dedup_tool=umicollapse` | genome/transcriptome UMICollapse dedup | 12 | 204800 MB (200 GB) |
| `aligner=hisat2` | HISAT2 index builder | 12 | 204800 MB (200 GB) |

The majority of rules want 6 CPUs / 36 GB or 1 CPU / 6 GB. Rule of thumb for
interactive/shared hosts: set `--max-threads` to about half the node's cores
(≥ 12 so the largest rule fits) so other users keep headroom; leave `0`
(auto-detect) only on dedicated nodes or raise `--max-memory` for the UMI
UMICollapse / HISAT2 index branches when you enable them.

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

#### `[workflow]` keys

These keys live in the top-level `[workflow]` table (not `[config]`, and not
CLI `KEY=VALUE` overrides):

| workflow key | default | meaning |
|---|---|---|
| `metadata_file` | (empty) | Per-sample metadata TSV (first column = sample id; columns become `{meta.<column>}`; the `strandedness` column is consumed by every strandedness branch and the MultiQC strand check — see "Per-sample strandedness"). Add `metadata_file = "meta.tsv"` to `[workflow]` if you need per-sample values. |

The default fixture cohort is the inline `[[sample_groups]]` table
(`samples = ["S1", "S2"]`); select your own samples with
`--samples @samples.tsv` rather than editing it.

#### `[config]` keys

The parameters listed below are exposed as `[config]` keys with the upstream
defaults. Upstream parameters that are not listed here (for example
`rseqc_modules`, `tin`, `skip_preseq`, `skip_biotype_qc`, `skip_qualimap`,
`skip_dupradar`, `skip_rseqc`, `multiqc_title`, `seq_platform`, `seq_center`,
and the per-tool `extra_*_args` overrides) are not ported — see
"Supported branches and known limitations" and "Not ported". Main/default-path
keys are listed first; keys for default-off/gated branches follow in separate
tables.

| config key | upstream | default | notes |
|---|---|---|---|
| `out_dir` | `--outdir` | `results` | output root |
| `reads_dir` | (samplesheet) | `test/fixtures/raw` | input FASTQs `reads_dir/<sample>_R1.fastq.gz` / `_R2.fastq.gz` |
| `fasta` | `--fasta` | `test/fixtures/reference/genome.fa` | reference genome (uncompressed or `.gz` FASTA) |
| `gtf` | `--gtf` | `test/fixtures/reference/genes.gtf` | gene annotation GTF (plain or `.gz`) |
| `star_index` | STAR index | (empty) | empty = built by `prepare_genome::star_index` from the processed `genome.fa` + `gtf.processed.gtf`; a user-supplied directory containing `SAindex` is validated and staged, with a preflight guard refusing a source that resolves to or overlaps the declared output path |
| `strandedness` | samplesheet column | `unstranded` | pipeline-level default; overridden per sample by a `metadata_file` `strandedness` column (`forward` / `reverse` / `unstranded`); `auto` and empty cells fall back to this key, and an unresolved `auto`/empty resolves to the rules' unstranded else-branch. The MultiQC wrapper accepts `auto` and compares each sample's resolved value. **Differs from upstream auto-inference — see the warning under "Running on your own data"** |
| `aligner` | `--aligner` | `star_salmon` | `star_salmon` (default), `star_rsem`, `hisat2`, `bowtie2_salmon` are ported; downstream paths follow `results/<aligner>/` like upstream |
| `pseudo_aligner` | `--pseudo_aligner` | (empty) | empty = alignment-mode Salmon only; `salmon` / `kallisto` ported (see "Supported branches and known limitations") |
| `bowtie2_index` | `--bowtie2_index` | (empty) | empty = built from `transcript_fasta` by the `bowtie2_index` builder when the branch is enabled; a user-supplied path is symlinked in |
| `kallisto_index` | `--kallisto_index` | (empty) | empty = built from `transcript_fasta` by the `kallisto_index` builder when the branch is enabled; a user-supplied path is symlinked in |
| `pseudo_aligner_kmer_size` | `--pseudo_aligner_kmer_size` | `31` | guarded `-k` for both `kallisto index` and `salmon index` builders (`conf/modules/prepare_genome.config:101-118`, `modules/nf-core/salmon/index/main.nf:43-49`; upstream default 31) |
| `gene_bed` | `--gene_bed` | `test/fixtures/reference/gene.bed` | 12-column BED for RSeQC; empty = derived from the GTF by `prepare_genome::gene_bed` (ea-utils gtf2bed) |
| `chrom_sizes` | `--chrom_sizes` | `test/fixtures/reference/chrom_sizes.txt` | UCSC chrom.sizes for the bigWig rules; empty = derived from the fasta by `prepare_genome::chrom_sizes` (`samtools faidx`) |
| `transcript_fasta` | `--transcript_fasta` | `test/fixtures/reference/transcripts.fa` | Salmon alignment-mode quant + the bowtie2 / salmon / kallisto index builders + the `with_umi` transcriptome coordinate sort of alignment modes (including `star_rsem`); empty = derived from fasta + gtf by `prepare_genome::transcript_fasta` (RSEM); plain or `.gz` paths accepted; with `gencode=true` the header `\|`-joined identifiers are truncated (`cut -d '\|' -f1`, upstream PREPROCESS_TRANSCRIPTS_FASTA_GENCODE) — the same truncation also applies to a user-provided transcript FASTA when `gencode=true` |
| `gff` | `--gff` | (empty) | annotation in GFF3 format; set instead of `gtf` — converted to GTF by `prepare_genome::gffread_gtf` (gffread `--keep-exon-attrs -F -T`, plain or `.gz`) |
| `additional_fasta` | `--additional_fasta` | (empty) | extra genome sequences (e.g. ERCC spike-ins): concatenated onto the genome and appended to the GTF as transgenes (fasta2gtf.py, biotype from `featurecounts_group_type` — or `gene_type` when `gencode=true`), like upstream CUSTOM_CATADDITIONALFASTA; plain or `.gz` |
| `skip_gtf_filter` | `--skip_gtf_filter` | `false` | skip CUSTOM_GTFFILTER (GTF filtered to the genome's sequence names; runs when the upstream `filter_gtf_needed` gate holds) |
| `skip_gtf_transcript_filter` | `--skip_gtf_transcript_filter` | `false` | keep GTF lines without a `transcript_id` (gtffilter.py `--skip_transcript_id_check`) |
| `gencode` | (GENCODE genome config) | `false` | **Set for GENCODE/Ensembl annotations.** Switches featureCounts/biotype grouping to `-g gene_type` (instead of `featurecounts_group_type`), sets `additional_fasta` transgenes to `gene_type`, truncates `\|`-joined transcript-FASTA headers (`cut -d '\|' -f1`, upstream PREPROCESS_TRANSCRIPTS_FASTA_GENCODE), and passes `--gencode` to the Salmon pseudo index. tx2gene/tximport keeps `gtf_group_features` (default `gene_id`) as upstream does |
| `salmon_quant_libtype` | `--salmon_quant_libtype` | (empty) | empty = derive from `strandedness` (forward → ISF, reverse → ISR, else IU); set e.g. `A` for auto-detection. Values are validated against the upstream list (`A,U,SF,SR,IS,IU,ISF,ISR,OS,OU,OSF,OSR,MS,MU,MSF,MSR`); an invalid value logs the upstream warning (`[Salmon Quant] Invalid library type specified '--libType=<v>', defaulting to auto-detection with '--libType=A'.`) and falls back to `A` (`conf/modules/quantify_pseudo_alignment.config:7-24`) |
| `min_trimmed_reads` | `--min_trimmed_reads` | `10000` | chain-wide per-sample drop filter (integer read count): `fastq_qc::trimmed_read_gate` counts each sample's trimmed R2 FASTQ once (4-line records) into `logs/trim_gate/{sample}.pass` (`1` pass / `0` drop, threshold `reads >= min_trimmed_reads`); all 122 post-trim marker-gated per-sample rules declare the marker input and gate their `when` on it (58 alignment-derived rules also require the mapped-read marker), aggregation rules filter quant inputs by both markers, and `stage_multiqc.sh`/`multiqc_custom_content.py` exclude dropped samples from downstream contributors; if every sample is dropped (zero passing markers, e.g. threshold above all samples' trimmed reads), `tx2gene*`/`tximport*`/`rsem_merge_counts` fail closed before R/merge with an error naming `min_trimmed_reads`, `min_mapped_reads` and the `logs/trim_gate`/`logs/mapped_gate` markers, exit nonzero, remove stale declared outputs, and publish no empty/placeholder matrices (adjust `min_trimmed_reads` to your data or use `skip_trimming=true` where appropriate); bypassed when `skip_trimming=true` (marker `1`, upstream runs no trim-count drop filter there); also drives the MultiQC fail_trimmed table (`n <= threshold` listing quirk preserved) |
| `min_mapped_reads` | `--min_mapped_reads` | `5` | **percentage** mapped-read threshold (not a read count; upstream default 5%) applied once per sample after alignment into `logs/mapped_gate/{sample}.pass` (`1` when mapped percent `>= min_mapped_reads`, `0` drop; `conf/base.config` / `workflows/rnaseq/main.nf:414-471`, `nextflow_schema.json:511-516`). Excludes failing samples from alignment-derived quantification, markdup/UMI dedup, StringTie, featureCounts, BAM QC and bigWig plus tximport/DESeq2 matrices; pseudo-alignment is not filtered; failing markers are reported in the MultiQC fail_mapped table; an all-dropped cohort fails closed at tx2gene/tximport |
| `stranded_threshold` | `--stranded_threshold` | `0.8` | RSeQC strand classification fraction (0–1) |
| `unstranded_threshold` | `--unstranded_threshold` | `0.1` | RSeQC strand classification fraction (0–1) |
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
| `skip_quantification_merge` | `--skip_quantification_merge` | `false` | skips the cross-sample tximport merge + SummarizedExperiment rules; DESeq2 QC tables live in the MultiQC rule's `expand_inputs` (not hard inputs), so the MultiQC rule still runs and staging skips the missing tables as optional contributors (see "Outputs") |
| `skip_deseq2_qc` | `--skip_deseq2_qc` | `false` | same optional gather-channel handling as `skip_quantification_merge`: MultiQC is not pruned and staging skips the missing DESeq2 QC tables (see "Outputs") |
| `deseq2_vst` | `--deseq2_vst` | `true` | variance stabilizing transformation for DESeq2 QC |
| `gtf_group_features` | `--gtf_group_features` | `gene_id` | GTF attribute used as the primary gene identifier by `tx2gene`/`tx2gene_rsem`/`tx2gene_pseudo` (`--gene-id`) |
| `gtf_extra_attributes` | `--gtf_extra_attributes` | `gene_name` | comma-separated extra GTF attributes for `tx2gene*` (`--gene-name`) |
| `save_trimmed` / `save_align_intermeds` | `--save_trimmed` / `--save_align_intermeds` | `false` | accepted for parity; trimmed FASTQs and intermediate BAMs are kept at results/ paths regardless |
| `save_merged_fastq` | `--save_merged_fastq` | `false` | accepted for parity; merged FASTQs are always kept under `results/read_merging/` |

#### Gated branches: UMI, BBSplit and rRNA removal

All keys below default to the off/upstream-default value. Enable a branch with
its gate key (`with_umi`, `remove_ribo_rna`, or `skip_bbsplit=false`) and see
"Outputs" for where branch results land.

| config key | upstream | default | notes |
|---|---|---|---|
| `with_umi` | `--with_umi` | `false` | UMI extraction (UMI-tools) + UMI-tools/UMICollapse dedup branch |
| `skip_umi_extract` | `--skip_umi_extract` | `false` | skip UMI-tools extraction and use already-UMI-annotated reads |
| `umitools_extract_method` | `--umitools_extract_method` | `string` | passed to UMI-tools extract `--extract-method` (`string` or `regex`; upstream schema default `string`, `conf/modules/trimgalore.config:54-60`, `nextflow_schema.json:378-384`) |
| `umi_dedup_tool` | `--umi_dedup_tool` | `umitools` | `umitools` or `umicollapse` (UMICollapse requests 12 CPUs / 200 GB in the genome and transcriptome chains) |
| `umitools_grouping_method` | `--umitools_grouping_method` | `directional` | passed to UMI-tools `--method` and mapped to UMICollapse `--algo` (`directional→dir`, `adjacency→adj`, `cluster→cc`); UMICollapse accepts only those three (UMI-tools-only `unique`/`percentile` fail closed) and resolves its jar dynamically from the installed wrapper's share directory |
| `umitools_dedup_stats` | `--umitools_dedup_stats` | `false` | emit UMI-tools dedup stats |
| `umitools_dedup_primary_only` | `--umitools_dedup_primary_only` | `false` | restrict dedup output to primary alignments |
| `umitools_umi_separator` | `--umitools_umi_separator` | (empty) | when non-empty passed as `--umi-separator` to UMI-tools extract and UMI-tools dedup, and `--umi-sep` to UMICollapse (`conf/modules/trimgalore.config:54-60`; upstream extract and dedup must agree on the separator) |
| `umi_discard_read` | `--umi_discard_read` | `0` | only `0` is supported; `1`/`2` (upstream R1/R2 read-discard option after UMI extraction) fail closed instead of dropping a mate |
| `save_umi_intermeds` | `--save_umi_intermeds` | `false` | accepted for parity; UMI intermediates are kept at results/ paths regardless |
| `skip_bbsplit` | `--skip_bbsplit` | `true` | BBSplit genome-filtering branch is off by default; set `false` to enable (gate: `!skip_bbsplit` only; not gated by `skip_qc`) |
| `bbsplit_fasta_list` | `--bbsplit_fasta_list` | (empty) | 2-column CSV (`short_name,path_to_fasta`) plus the primary genome in `fasta` |
| `bbsplit_index` | `--bbsplit_index` | (empty) | empty = built; a user-supplied bundle is untarred (`.tar.gz`/`.tgz`/`.tar`) or symlinked into the canonical dir |
| `save_bbsplit_reads` | `--save_bbsplit_reads` | `false` | accepted for parity; BBSplit reads are kept at results/ paths regardless |
| `remove_ribo_rna` | `--remove_ribo_rna` | `false` | rRNA-removal branch (off by default) |
| `ribo_removal_tool` | `--ribo_removal_tool` | `sortmerna` | `sortmerna`, `bowtie2` or `ribodetector` (CPU binary; GPU path not ported) |
| `ribo_database_manifest` | `--ribo_database_manifest` | `assets/rrna-db-defaults.txt` | **local** manifest file consumed by `sortmerna`/`bowtie2`; each non-empty line must be a local rRNA FASTA path (plain or `.gz`; URLs are not fetched); the shipped default contains only an upstream SortMeRNA download URL, so replace it with a local manifest (see Requirements); not read by `ribodetector` |
| `save_non_ribo_reads` | `--save_non_ribo_reads` | `false` | accepted for parity; non-rRNA reads are kept at results/ paths regardless |
| `sortmerna_index` | `--sortmerna_index` | (empty) | empty = built; user-supplied bundle staged like `bbsplit_index` |

The BBSplit `summary.txt` timestamp update is fail-closed in the port: the
`jshell` timestamp probe must succeed and print a timestamp or the rule exits
nonzero (upstream's `sed` fallback could write an empty `last modified`
field). The index is staged into a writable copy (`index_writable`) like
upstream's `input_index` staging.

#### Gated branches: alternate aligners and pseudo-alignment

| config key | upstream | default | notes |
|---|---|---|---|
| `skip_alignment` | `--skip_alignment` | `false` | skip the alignment path (pseudo-alignment / quantification only) |
| `rsem_index` | `--rsem_index` | (empty) | empty = built when `aligner=star_rsem`; a user-supplied directory is staged |
| `hisat2_index` | `--hisat2_index` | (empty) | empty = built when `aligner=hisat2` (the builder requests 12 CPUs / 200 GB); a user-supplied directory is staged |
| `salmon_index` | `--salmon_index` | (empty) | empty = built when the Salmon pseudo branch is enabled; a user-supplied directory is staged |
| `skip_pseudo_alignment` | `--skip_pseudo_alignment` | `false` | skip pseudo-alignment rules |

#### Gated branches: contaminant screening

| config key | upstream | default | notes |
|---|---|---|---|
| `contaminant_screening` | `--contaminant_screening` | (empty) | off by default; `kraken2` / `kraken2_bracken` / `sylph` branch (gated by `!skip_qc`) |
| `contaminant_screening_input` | `--contaminant_screening_input` | `trimmed` | only `trimmed` is supported; any other value (including upstream `unmapped`) fails closed |
| `kraken_db` | `--kraken_db` | (empty) | Kraken2 database directory (user-provided; required for `kraken2` / `kraken2_bracken`) |
| `bracken_precision` | `--bracken_precision` | `S` | Bracken taxonomic level for `kraken2_bracken` (`D`, `P`, `C`, `O`, `F`, `G` or `S`; passed as `bracken -l`) |
| `save_kraken_assignments` | `--save_kraken_assignments` | `false` | save per-read Kraken2 assignments (`--output ...kraken2.classifiedreads.txt`; mapped by the upstream parameter schema description, whereas upstream 3.28.0 passes it positionally to the KRAKEN2 module's `save_output_fastqs` input) |
| `save_kraken_unassigned` | `--save_kraken_unassigned` | `false` | save unclassified reads as `.unclassified_1/2.fastq.gz` (Kraken2 2.1.6 writes plain `--unclassified-out ...unclassified#.fastq`; the rule compresses with upstream `pigz`, and `envs/kraken2.yaml` carries the upstream `coreutils=9.5` and `pigz=2.8` pins; upstream 3.28.0 positions this parameter at the module's `save_reads_assignment` input) |
| `sylph_db` | `--sylph_db` | (empty) | sylph database path (single path; comma-separated lists not supported) |
| `sylph_taxonomy` | `--sylph_taxonomy` | (empty) | sylph-tax taxonomy path |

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
  `dupradar/multiqc/`) — see `PORTING.md` for the publishing deltas vs
  upstream. No `pipeline_info/` is produced.

Additional branch outputs: UMI dedup intermediates/logs under
`results/<aligner>/umitools/` and (for `umicollapse`) `results/<aligner>/umicollapse/`,
with deduplicated BAMs at the canonical `results/<aligner>/<id>.markdup.sorted.bam`
paths (transcriptome intermediates under `results/<aligner>/<id>.umi_dedup*`);
BBSplit primary reads under `results/bbsplit/`; rRNA-filtered reads under
`results/sortmerna/` (SortMeRNA), `results/ribodetector/` (Ribodetector) or
`results/bowtie2_rrna/` (Bowtie2); contaminant-screening results under
`results/contaminant_screening/`; pseudo-alignment under
`results/{salmon,kallisto}/<id>/`; alternate aligners under
`results/<aligner>/`.

**QC checklist before interpreting results** (all summarized in the MultiQC
report):

- **Reads/trimming:** FastQC raw vs trimmed, `fq_lint`, TrimGalore reports;
  check no unexpected samples in `fail_trimmed_samples_mqc.tsv` (default
  `min_trimmed_reads = 10000`).
- **Alignment:** `results/<aligner>/log/<id>.Log.final.out` unique mapping
  rate, `samtools_stats`, and RSeQC `infer_experiment` against your declared
  `strandedness`; check `fail_mapped_samples_mqc.tsv` and
  `logs/mapped_gate/<id>.pass` (marker `0` means the sample was below
  `min_mapped_reads` percent and excluded downstream).
- **Duplicates/complexity:** Picard
  `results/<aligner>/picard_metrics/<id>.markdup.sorted.metrics.txt`, dupRadar
  plots, Qualimap `results/<aligner>/qualimap/<id>/`.
- **Counts/QC:** featureCounts adjustment summary and biotype tables, DESeq2
  PCA/sample distances/size factors; primary count deliverables are the
  `results/<aligner>/salmon.merged.*` (or `kallisto.merged.*` / RSEM)
  gene/transcript tables and `*.SummarizedExperiment.rds` objects.

With `aligner = "bowtie2_salmon"` the alignment outputs land under
`results/bowtie2_salmon/` (`<id>.bam`, `<id>.sorted.bam`+`.bai`,
`<id>/quant.sf` + `salmon.merged.*` tables, `log/<id>.bowtie2.log`), and the
Salmon quant dirs are `results/bowtie2_salmon/<id>/` with `logs/salmon_quant.log`
— exactly the upstream `params.aligner`-based layout. The shipped fixtures are
deliberately tiny and illustrative only: spliced fixture reads can map clipped
under a contiguous aligner such as Bowtie2, so do not interpret dupRadar/QC
plots from fixture runs as library quality. With
`pseudo_aligner = "salmon"` the quant dirs are `results/salmon/<id>/` and the
quant rules also publish `results/salmon/<id>_meta_info.json` and
`results/salmon/<id>_lib_format_counts.json` (same copies as alignment mode).
With
`pseudo_aligner = "kallisto"` the quant dirs are `results/kallisto/<id>/`
(`abundance.tsv`, `abundance.h5`, `run_info.json`, `kallisto_quant.log`) and
the merged tables/SE RDS are named `kallisto.merged.*` / `kallisto.*.rds`.

## Supported branches and known limitations

The default path follows upstream nf-core/rnaseq 3.28.0 (`star_salmon`,
TrimGalore, Salmon alignment-mode quantification, tximport/SummarizedExperiment,
StringTie, featureCounts, RSeQC/dupRadar/Qualimap, DESeq2 QC, bigWig, MultiQC).
Every tool version is pinned to its upstream conda version, and default-path
commands follow the upstream modules with the explicit deviations documented
in [`PORTING.md`](PORTING.md) — e.g. STAR adds `--limitBAMsortRAM`, Salmon adds
`--no-version-check`, and JVM heaps scale with each rule's memory rather than
being hardcoded.

| branch / key | status | notes |
|---|---|---|
| default `star_salmon` | supported | FastQC, fq lint, TrimGalore, STAR, Salmon alignment-mode, tximport + SummarizedExperiment, StringTie, featureCounts, RSeQC/dupRadar/Qualimap/DESeq2 QC, bigWig, MultiQC |
| `aligner = star_rsem` | supported | RSEM `--alignments` mode with upstream `--estimate-rspd --no-bam-output`; real `.stat/` directory (`<sample>.cnt`) MultiQC contributor; read-source twins (BBSplit/SortMeRNA/Bowtie2/Ribodetector), UMI prepare + `_umi` RSEM, and `deseq2_qc_rsem` are covered offline by executed stub shells (see Test; live profile currently stale/`not_verified`) |
| `aligner = hisat2` | supported | HISAT2 index builder requests 12 CPUs / 200 GB |
| `aligner = bowtie2_salmon` | supported | Bowtie2 to transcriptome + Salmon on orig_bam; fixture QC plots are illustrative only |
| `pseudo_aligner = salmon` / `kallisto` | supported | quant under `results/<pseudo_aligner>/<sample>/`; shared tx2gene/tximport/SE/DESeq2 |
| `with_umi = true` | supported | UMI-tools or UMICollapse dedup (genome + transcriptome chains); UMICollapse requests 12 CPUs / 200 GB |
| `remove_ribo_rna = true` | supported | `sortmerna`, `bowtie2` or `ribodetector` (CPU) rRNA removal; `sortmerna`/`bowtie2` need a local `ribo_database_manifest` (see Requirements) |
| `skip_bbsplit = false` | supported | BBSplit genome filtering |
| `contaminant_screening` | supported | `kraken2`, `kraken2_bracken` or `sylph` (needs user-provided DBs; `trimmed` input only) |
| `metadata_file` strandedness column | supported | per-sample `forward`/`reverse`/`unstranded`; `auto` falls back to `config.strandedness` (no `--libType A` inference) |

Known limitations and deviations:

- `strandedness` defaults to `unstranded` instead of upstream per-sample
  inference; set it explicitly for stranded libraries.
- `umi_discard_read` supports only `0`; values `1`/`2` fail closed.
- `contaminant_screening_input` supports only `trimmed`; upstream `unmapped`
  fails closed.
- `--use_gpu_ribodetector` is not ported (always `ribodetector_cpu`).
- `save_trimmed` / `save_align_intermeds` / `save_merged_fastq` are accepted
  for parity; intermediates are kept under `results/` regardless.
- `pipeline_info/` is not produced; MultiQC custom content is published under
  `results/multiqc/` instead.
- `rseqc_modules` subset selection is not ported: when `skip_qc=false` all
  seven RSeQC rules run. The upstream per-module `skip_rseqc` and the other
  BAM-QC toggles (`skip_preseq`, `skip_biotype_qc`, `skip_qualimap`,
  `skip_dupradar`) are also not exposed — `skip_qc` is the single BAM-QC
  switch (`subworkflows/local/utils_nfcore_rnaseq_pipeline/main.nf:756-782`
  lists upstream's selectable modules including `tin`/`preseq`, which are not
  ported).
- `multiqc_title`/`--title` is not exposed, and the MultiQC report is always
  published to `results/multiqc/<aligner>/`; upstream omits `/<aligner>` when
  `skip_alignment=true` (`conf/modules/multiqc.config:7-14`).
- `seq_platform` and `seq_center` are not exposed (STAR read groups carry
  `ID`/`SM` only; upstream schema `nextflow_schema.json:518-529`).
- Per-tool `extra_*_args` overrides (e.g. `extra_salmon_index_args`,
  `extra_kallisto_quant_args`) are not exposed.

See [`PORTING.md`](PORTING.md) for the detailed rule-by-rule porting notes and
per-rule deviations.

## Not ported (metadata `excluded`)

- `auto` strandedness inference without a `[workflow] metadata_file` column
  (`auto`/empty cells fall back to `config.strandedness`; no Salmon
  `--libType A` inference run).
- `umi_discard_read` values `1`/`2` (upstream R1/R2 read-discard option after
  UMI extraction); this paired-end port fails closed instead of dropping a mate.
- `--use_gpu_ribodetector` (the port always runs `ribodetector_cpu`).
- `contaminant_screening_input = unmapped` (upstream STAR `Unmapped.out` reads;
  the port supports `trimmed` and fails closed on other values).
- `rseqc_modules` subset selection and the `skip_rseqc` / `skip_dupradar` /
  `skip_qualimap` / `skip_biotype_qc` / `skip_preseq` toggles (`skip_qc` is the
  only switch; all seven RSeQC rules run when `skip_qc=false`).
- `tin` and `preseq` BAM-QC modules.
- `multiqc_title` / `--title`; `seq_platform` / `seq_center` read-group fields;
  per-tool `extra_*_args` overrides.
- The upstream `skip_alignment=true` MultiQC publish-path variant
  (`results/multiqc/` without `/<aligner>`); the port always publishes under
  `results/multiqc/<aligner>/`.

### Upstream alignment audit (2027-01-01)

An independent audit of this port against nf-core/rnaseq 3.28.0
(`f24c6c0e9469d04975d87c3a8bf9020800978782`) found and this branch fixes:

| finding | upstream anchor | fix |
|---|---|---|
| STAR index omitted `--genomeSAindexNbases` / `--limitGenomeGenerateRAM` and used 8 CPUs / 16 GB | `modules/nf-core/star/genomegenerate/main.nf:6,31,48,57-58`; `conf/base.config:43-47` | compute upstream `NUM_BASES` with `samtools faidx` + `gawk` and pass both flags; 12 CPUs / 72 GB; covered by `star_index_test.sh` argv/derivation/fail-closed tests |
| `min_mapped_reads` was only a MultiQC table threshold, not a sample filter | `workflows/rnaseq/main.nf:414-471`; `subworkflows/local/align_star/main.nf:11-24`; `subworkflows/local/align_bowtie2/main.nf:11-25`; `subworkflows/local/utils_nfcore_rnaseq_pipeline/main.nf:836-849`; `nextflow_schema.json:511-516` | added `mapped_read_gate_star/_hisat2/_bowtie2` + `scripts/mapped_gate.py`, gated 58 alignment-derived rules on `logs/mapped_gate/{sample}.pass`, filtered tx2gene/tximport/merge aggregation on both gates; pseudo-alignment stays unfiltered |
| `tx2gene*` assumed the first samples-list quant dir existed | `subworkflows/nf-core/quant_tximport_summarizedexperiment/main.nf:41-44,63-68`; `subworkflows/nf-core/fastq_fastqc_umitools_trimgalore/main.nf:87-103` | select first lexicographically sorted sample passing trim+mapped gates (trim only for pseudo) with non-empty quant; fail closed only when none; stale output cleared |
| MultiQC omitted HISAT2 summaries and contaminant-screening outputs | `workflows/rnaseq/main.nf:365,756,764,783-785` | added expand inputs/staging for `.hisat2.summary.log`, Kraken2 report, Bracken `.txt`, Sylph-tax `.sylphmpa` with conditional requiredness; `multiqc_custom_content` now declares the HISAT2 summary expand input (targeted `aligner=hisat2 skip_qc=true` closures include `hisat2_index`/`hisat2_align`) and fails closed on a missing/malformed summary unless `skip_alignment=true`; covered by `trim_gate_test.py hisat2-engine` (real target engine run + numeric HISAT2 fail_mapped row; `skip_alignment=true` dry-run/engine run proving no alignment rules, the rendered `--skip-alignment "true"` plumbing, and a header-only fail_mapped table), `branch_checks_test.sh` section 6, and mutation cases (input wiring, missing/malformed guards, and flag plumbing) |
| `salmon_index` ignored `pseudo_aligner_kmer_size` | `conf/modules/prepare_genome.config:101-118`; `modules/nf-core/salmon/index/main.nf:43-49` | guarded `-k {config.pseudo_aligner_kmer_size}` |
| non-primary UMI dedup variants lacked scratch/clear/validation; transcriptome UMI-tools wrote an undeclared index beside the input; dead template conditionals | `subworkflows/nf-core/bam_dedup_stats_samtools_umitools/main.nf:45-54`; `subworkflows/nf-core/bam_sort_stats_samtools/main.nf:18-26`; `conf/modules/quantify_bam_salmon.config:77-84,143-150` | hardened the four non-primary genome/transcriptome UMI-tools/UMICollapse shells (scratch symlink BAM+BAI, index in scratch, `samtools quickcheck`, stale clear before input validation, non-empty validation, dynamic jar), removed dead conditionals; `branch_checks_test.sh` section 2 now executes stale-output rerun + tool-failure stale-clear + input/output quickcheck failure injection (seeding stale declared outputs and asserting their removal) for all four shells, with mutation cases removing each shell's stale clear and quickcheck guards plus one moving stale clear after input quickcheck |
| `umitools_extract_umis` ignored `umitools_extract_method`/`umitools_umi_separator` and wrote without scratch/clear/validation | `conf/modules/trimgalore.config:54-60`; `nextflow_schema.json:378-384` | exposed `umitools_extract_method` (default `string`), passed `--extract-method`/`--umi-separator` to extract, hardened scratch/clear/gzip validation |
| `salmon_quant_libtype` was unvalidated | `conf/modules/quantify_pseudo_alignment.config:7-24` | validate all 16 upstream libtypes and fall back to `A` with the upstream warning |
| env pin/doc mismatches (`subread=2.0.6`, `bedgraphtobigwig=469`, sylph-tax `1.2.0` text) | `modules/nf-core/subread/featurecounts/environment.yml:7`; `modules/nf-core/ucsc/bedgraphtobigwig/environment.yml:7`; `modules/nf-core/sylphtax/taxprof/environment.yml:7` | updated pins to upstream 3.28.0 (`subread=2.1.1`, `ucsc-bedgraphtobigwig=482`, `sylph-tax=1.9.0`), added port-only samtools notes for UMI envs, corrected docs |
| `envs/umitools.yaml` unsolvable: port-only `samtools=1.25` conflicts with upstream `pysam=0.22.0` | host `env-prebuild` conda solve failure (`samtools-1.25 requires htslib >=1.25 -> libzlib >=1.3.2`; `pysam=0.22.0 requires libzlib >=1.2.13,<1.3.0a0`) | pinned port-only `samtools=1.21` (newest co-installable with `pysam=0.22.0`; rules only use `samtools index -@ 2 -o` and `samtools quickcheck`), guarded by `test/env_audit.py` pin-compatibility check with self-test; `conda env create --dry-run` resolves `umi_tools=1.1.6`, `pysam=0.22.0`, `samtools=1.21`, `htslib=1.21`, `libzlib=1.2.13` |
| minor parity/hardening gaps: transcriptome sort/dedup samtools references, unhardened prepare_genome pass-through and salmon quant final writes, misleading `rseqc_junction_saturation` comment | `workflows/rnaseq/main.nf:119`; `subworkflows/nf-core/bam_sort_stats_samtools/main.nf:18,26`; `subworkflows/nf-core/bam_dedup_stats_samtools_umitools/main.nf:54` | transcriptome coordinate sort passes `transcripts.fa`, dedup stats pass no reference (upstream empty tuple), hardened scratch/clear/publish shells, corrected comment |

Executed evidence on this branch (engine 0.38.1 local; CI pins 0.38.0):
`trim_gate_test.py` sections `mapped-static` / `mapped-unit` / `mapped-engine` /
`tx2gene` / `hisat2-engine` (58-rule exact gate set and ordering; STAR/Bowtie2/HISAT2 boundary
5.00/4.99, missing-rate defaults/warning, malformed log and negative threshold
fail-closed; target-scoped engine runs of the full fixture workflow with a 2%
S2 sample showing S2 marker 0, no S2 quant or matrix column, S1 count 1200;
`min_mapped_reads=0` retaining S2 count 5; `min_mapped_reads=101` failing
closed; a `mapped_gate.py` mutation leaking S2; tx2gene/tx2gene_rsem/
tx2gene_pseudo selection with stale first sample, mapped drop, missing/empty
quant, missing marker and all-dropped; the `hisat2-engine` section's targeted
`aligner=hisat2 skip_qc=true` closure/run proving `hisat2_align` precedes
`multiqc_custom_content` and numeric HISAT2 `fail_mapped` row, plus the
`skip_alignment=true` dry-run/engine run proving the closure excludes
alignment rules, renders `--skip-alignment "true"`, and emits a header-only
`fail_mapped` table),
`star_index_test.sh` (STAR argv
derivation/RAM cap/SAindex formula/fail-closed), `audit_fixes_test.sh`
sections 5 and 8 (salmon scratch/stale/failure and salmon index `-k` plus
valid/invalid/empty libtype across alignment and pseudo shells),
`multiqc_stage_test.sh` (new HISAT2/contaminant cases), `branch_checks_test.sh`
and `phase3_branches_test.sh` (UMI dedup/extract, transcriptome sort/dedup
reference parity, hardened prepare/salmon shells). Static-only evidence: env
pin YAML changes (no conda solve was run locally), the corrected RSeQC comment,
and documentation/deviation lists. Residual gaps: no live cluster/real-tool
run in this branch; env pins were not conda-solved; the port still documents
the unsupported upstream parameters listed above rather than implementing
them.

## Common errors

| symptom | likely cause | fix |
|---|---|---|
| `EnvironmentLocationNotFound` / conda error | conda/mamba not installed, env missing/not pre-staged, or env build interrupted | install conda or mamba; run `oxo-flow env check main.oxoflow` to check backend/specs (it does not verify built envs); re-run to let oxo-flow create the content-addressed env, or pre-stage it with the correct `<spec-name>-<hash8>` name (see Requirements) |
| no samples found / empty plan | sample names do not match `reads_dir/<sample>_R{1,2}.fastq.gz` or samplesheet | make FASTQ basenames match the `--samples` names; check sample names in `samples.tsv` |
| `resource budget too small` | `--max-threads` / `--max-memory` below the largest rule | raise caps (default branch: 12 threads / 73728 MB; UMI UMICollapse or HISAT2 index: 204800 MB) |
| all samples listed in `fail_trimmed_samples_mqc.tsv`, run fails before quantification | every sample has fewer trimmed reads than `min_trimmed_reads` (default 10000; shipped fixtures have 1200) | lower `min_trimmed_reads` for shallow libraries/fixtures, or fix input depth |
| strand-specific QC/bigWigs look wrong | `strandedness` left at default `unstranded` | set `strandedness=forward\|reverse` or add a per-sample `strandedness` column in `metadata_file` |
| `metadata_file` override ignored | key passed as CLI `KEY=VALUE` | put `metadata_file = "meta.tsv"` in `[workflow]` (not a CLI override) |
| GENCODE biotype counts wrong or missing gene type | `gencode` not enabled | set `gencode=true` for GENCODE/Ensembl annotations |
| MultiQC/MultiQC custom content missing a section | optional/conditional contributor skipped by design | check the staging warnings; for DESeq2 also check `deseq2.qc.status` (degenerate matrices are skipped) |

## Test

```bash
bash test/run.sh                 # full suite (default)
bash test/run.sh core            # or a named shard; see below
bash test/run.sh all
```

The suite runs `validate`, `lint`, `dry-run` and `debug` against the default
fixture config, then the offline executed tests: environment-spec integrity,
STAR index builder shells, `skip_trimming` / `skip_markduplicates` passthrough
and gate matrix, the chain-wide `min_trimmed_reads` drop gate (including an
executed target-scoped engine run with deterministic boundary stubs and
all-samples-dropped fail-closed checks), MultiQC staging across skip flags,
UMI/contaminant/paired-Kraken2/tx2gene_rsem/HISAT2/MultiQC branch checks,
DESeq2 degenerate-input and SummarizedExperiment assay-mapping tests (base R
with deterministic stub packages), STAR+RSEM branch coverage (the rendered
`star_align_rsem` and read-source twin shells, `rsem_index_path_guard` /
`rsem_index`, `rsem_calculateexpression` and `_umi`,
`umitools_prepareforrsem`, and `deseq2_qc_rsem`: plan/twin-exclusivity gates,
exact argv/flags (including upstream `--estimate-rspd --no-bam-output`),
deterministic numeric table assertions, stale-output rerun cleanup for real
`.stat/` directories plus legacy file/symlink shapes and an input-inside-output
guard, fail-closed missing/empty output injection including `.stat/<sample>.cnt`,
and scratch cleanup; `stage_multiqc.sh` tests cover real `.stat/` directory
staging, missing/empty `.cnt` failures, and legacy regular-file compatibility;
the `deseq2_qc_rsem` wrapper is also exercised against the stub R packages),
phase-2 optional/gated branch coverage (`test/optional_branches_test.sh`:
contaminant screening, stranded bigWig chain, and rRNA-removal/BBSplit shells,
described below), fail-closed helper-script tests, Markdown table integrity
checks, and failure-injection/regression checks; it exits non-zero on any
failure.

The phase-2 optional/gated-branch suite (`test/optional_branches_test.sh`,
run in the `branches` shard) executes the production rendered shells for
`contaminant::kraken2`, `bracken`, `sylph_profile`, `sylphtax_taxprof`; the
stranded bigWig chain (`genomecov` forward/reverse, `bedClip`,
`bedGraphToBigWig` forward/reverse/combined); and `rrna_fastas_prepare`,
`bbsplit`, `sortmerna` (+ BBSplit twin), `bowtie2_align_rrna` (+ BBSplit
twin), `samtools_view_rrna`, `samtools_fastq_rrna`, and `ribodetector`
(+ BBSplit twin). Each branch checks gate/twin exclusivity in dry-run plans,
exact upstream argv/flags, numeric/content assertions (including legitimate
empty gzipped FASTQ, empty bedGraph/clipped bedGraph and non-empty bigWig),
stale-output rerun replacement, scratch cleanup, input-inside-output guards,
and failure injection (nonzero tool exit, missing/empty/corrupt outputs,
format errors). The Kraken2 stub emulates real Kraken2 2.1.6 output (plain
`--unclassified-out` FASTQ, rejecting a `.fastq.gz` template), and a `pigz`
stub verifies the compression and `-t` integrity steps; the test helper's
`{effective_threads}` mirror follows `num_cpus`' cgroup v1/v2 quota parsing
(mountinfo resolution, own cgroup only, ceiling division) and self-tests
ceiling, fallback, and malformed-input cases. These are offline stub
executions, not live verification against the real tools or conda
environments.

The phase-3 rendered-shell branch suite (`test/phase3_branches_test.sh`,
run in the `branches` shard; Python 3.6-compatible, standard library only)
executes the production shells for a selected 65-rule slice of the 181-rule
port: `bam_qc` (11: biotype MultiQC, six RSeQC rules, dupRadar,
samtools-sort Qualimap and Qualimap RNA-seq), `alignment` (21: HISAT2/Bowtie2/
default sorts, index/stats/flagstat/idxstats, Picard MarkDuplicates, primary
view/index, and genome UMI dedup primary/stats/combined plus dedup
index/stats/flagstat/idxstats), `fastq_qc` (15: fq_lint raw/trimmed/BBSplit/
rRNA variants, FastQC raw and filtered variants, Trim Galore and UMI Trim
Galore, seqkit stats raw/BBSplit), `prepare_genome` (3: gffread GTF,
additional FASTA, GTF filter pass), `quantification` (14: transcriptome sorts,
primary view/index, transcriptome UMI dedup primary/stats/combined, dedup
stats/flagstat/idxstats, name sort, pseudo-alignment tx2gene,
SummarizedExperiment and DESeq2 QC), and `main::multiqc_custom_content`.
It checks 1,555 rendered rule/config shells statically, asserts the
run/skip gate matrix across 24 dry-run configs, and executes 618 shell runs
with deterministic tool stubs and minimal fixtures. Coverage includes success
paths, stale-output rerun cleanup and file-vs-directory shape changes,
missing/empty/corrupt inputs, nonzero tool failure injection, scratch
isolation/trap cleanup, ownership and input-inside-output guards,
absolute-path handling with spaces, numeric/format assertions on declared
outputs, and 29 targeted mutation self-tests that revert the phase-3 fixes
(plus earlier mutation cases; 133 total).

The STAR+RSEM checks execute the production shells with deterministic
`STAR`, `rsem-prepare-reference`, `rsem-calculate-expression`, `umi_tools`,
`Rscript`, and R-package stubs only; they are **offline branch coverage, not
live cluster verification** of the real aligner/quantifier binaries or conda
environments. Live evidence is tracked separately on the catalog status page;
the catalog's historical live-test profile predates the nf-core 3.28.0 re-port
and still lists several RSEM and gated branches (including `star_rsem`) as
`not_verified`, so this offline green must not be read as a live pass. The
offline matrix also does not attempt every one of the port's 181 rules or
every default-off branch: phase-2 covers the selected contaminant, bigWig and
rRNA/BBSplit shells above, and phase-3 adds the 65-rule slice described above;
remaining gaps include the reference index builders (`bbsplit_index`,
`sortmerna_index`, `bowtie2_rrna_index`), aligner and pseudo-aligner mapping
twins beyond existing audit coverage, and other default-path shells not
selected into phase 2 or phase 3. Static checks inspect rendered shells; only
the rules listed for executed suites are executed offline against stubs.

**Non-destructive:** before cleaning the tree, `test/run.sh` backs up any
existing `results/`, `.oxo-flow/` and `logs/` to a sibling backup directory and
restores them on exit (including on failure), so it is safe to run in a
checkout containing real outputs. Restoration is fail-closed: if any path
cannot be removed or restored (for example an unwritable parent or a read-only
output subtree), the suite exits non-zero and keeps the backup directory
intact instead of deleting it. `test/preserve_outputs_test.sh` verifies this
backup/restore behavior (including restore-failure injection through the
`run.sh` EXIT trap) and is run first by the suite.

CI pins oxo-flow v0.38.0 (`x86_64-unknown-linux-gnu` release asset, SHA-256
verified) and installs base R for the offline stub-package tests. The offline
suite needs `bash`, `python3` (>=3.11 for `tomllib`), `Rscript`/`R CMD INSTALL`,
and `perl`; it downloads no tool environments (the trim-gate test runs
target-scoped engine dry-runs plus one target-scoped `oxo-flow run` against
deterministic boundary stubs on PATH).

The full suite remains the default. For CI and local iteration, `test/run.sh`
accepts named shards (`core`, `branches`, `audit-fixes`, `audit-sweep`,
`mutation`, or `mutation-1` / `mutation-2`); `all` runs every shard in order.
CI runs those shards as parallel `ubuntu-latest` jobs with a 45-minute per-job
cap so the long staging and regression shards do not time out the whole suite.
`AUDIT_SWEEP_JOBS=N` sets the staging-sweep worker count, and `MUTATION_JOBS=N`
(with `MUTATION_SHARD=K/N` for repeated-case sharding) runs the 133 mutation
self-test cases concurrently; each case executes the targeted test section
that owns its assertion. The harness dispatches Python test scripts with
`python3`, pre-validates test-script syntax (`bash -n` / `ast.parse`), treats
rc != 1, missing failure output, or shell parse errors as harness errors
rather than caught mutations, and runs a guard/dispatch self-test before the
cases.

## Source

Upstream: [`nf-core/rnaseq`](https://github.com/nf-core/rnaseq) @ `3.28.0`
(commit `f24c6c0e9469d04975d87c3a8bf9020800978782`), licensed MIT. Created
2026-08-15; this workflow may lag behind upstream releases. See `NOTICE.md`
for upstream attribution and the licensing of copied files.

## License

The port itself is Apache-2.0 (see `LICENSE`). The upstream nf-core/rnaseq
pipeline is MIT (see `LICENSE.upstream`); module scripts and MultiQC assets
copied from upstream keep their MIT headers/attribution (see `NOTICE.md`).
