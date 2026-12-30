#!/usr/bin/env bash
# Executed branch/regression tests for scripts/deseq2_qc.r and
# scripts/summarizedexperiment.r using tiny deterministic stub R packages
# (base R + R CMD INSTALL only; no Bioconductor installs required).
#
# Covers:
# - one-sample and single-gene deseq2_qc runs: every declared output exists
#   and is parseable/valid, status marker says skipped, no fabricated PCs;
# - normal multi-sample run: numeric PC/distances/size-factor assertions;
# - stale rerun cleanup (stale size_factors removed, outputs overwritten);
# - rule shell wrapper (extracted from `oxo-flow debug`) creates the mqc
#   tables and moves the status marker;
# - summarizedexperiment numeric assay-name mapping (counts / length-scaled /
#   scaled / lengths / tpm) and tx2gene_augmented transcript rowData.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
OXO=${1:-${OXO:-oxo-flow}}
RSCRIPT=${RSCRIPT:-Rscript}
cd "$ROOT"
R_BIN=$("$RSCRIPT" -e 'cat(file.path(R.home("bin"), "R"))')
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
LIB="$TMP/rlib"
mkdir -p "$LIB"

fail() { echo "FAIL: $*" >&2; exit 1; }
assert_eq() { [ "$1" = "$2" ] || fail "$3 (got '$1', expected '$2')"; }

make_pkg() {
    local name="$1" ns="$2" code="$3"
    local pkg="$TMP/pkg-$name"
    mkdir -p "$pkg/R" "$pkg/inst"
    printf '%s\n' \
        "Package: $name" \
        "Version: 0.0.1" \
        "Title: Offline test stub" \
        "Description: Deterministic stub package for offline workflow tests." \
        "Author: oxo-flow-community tests" \
        "Maintainer: tests <tests@example.invalid>" \
        "License: MIT" > "$pkg/DESCRIPTION"
    printf '%s\n' "$ns" > "$pkg/NAMESPACE"
    printf '%s\n' "$code" > "$pkg/R/stub.R"
    printf '%s\n' 'bibentry(bibtype = "manual", title = "Offline test stub", author = "oxo-flow-community tests", year = "2026")' > "$pkg/inst/CITATION"
    "$R_BIN" CMD INSTALL --no-docs --no-help --no-byte-compile -l "$LIB" "$pkg" >/dev/null 2>&1 \
        || fail "stub package install failed: $name"
}

make_pkg optparse 'export(OptionParser)
export(make_option)
export(parse_args)' '
make_option <- function(option, type = "character", default = NULL, ...) {
    long <- option[nchar(option) > 2][1]
    list(long = sub("^--", "", long), type = type, default = default)
}
OptionParser <- function(option_list = list()) option_list
parse_args <- function(parser) {
    opts <- list()
    for (o in parser) opts[[o$long]] <- o$default
    args <- commandArgs(trailingOnly = TRUE)
    i <- 1
    while (i <= length(args)) {
        a <- args[[i]]
        if (startsWith(a, "--")) {
            key <- gsub("-", "_", sub("^--", "", a))
            if (grepl("=", key, fixed = TRUE)) {
                kv <- strsplit(key, "=", fixed = TRUE)[[1]]
                key <- kv[1]
                val <- paste(kv[-1], collapse = "=")
                i <- i + 1
            } else if (i < length(args) && !startsWith(args[[i + 1]], "--")) {
                val <- args[[i + 1]]
                i <- i + 2
            } else {
                val <- TRUE
                i <- i + 1
            }
            decl <- NULL
            for (o in parser) if (o$long == key) decl <- o
            if (!is.null(decl)) {
                if (identical(decl$type, "integer")) val <- as.integer(val)
                if (identical(decl$type, "logical")) val <- as.logical(val)
            }
            opts[[key]] <- val
        } else {
            i <- i + 1
        }
    }
    opts
}' ''

make_pkg RColorBrewer 'export(brewer.pal)' '
brewer.pal <- function(n, name) rep("#0000FF", max(3L, as.integer(n)))'

make_pkg pheatmap 'export(pheatmap)' '
pheatmap <- function(mat, ...) {
    plot.new()
    text(0.5, 0.5, sprintf("stub heatmap %dx%d", nrow(mat), ncol(mat)))
    invisible(NULL)
}'

make_pkg ggplot2 'export(ggplot)
export(aes)
export(geom_point)
export(geom_text)
export(geom_line)
export(xlab)
export(ylab)
export(labs)
export(theme)
export(element_blank)
export(element_rect)
export(stat_summary)
export(facet_grid)
export(scale_x_discrete)
export(guide_axis)
S3method("+", StubGG)
S3method(print, StubGG)' '
ggplot <- function(data, mapping = aes(), ...) structure(list(data = data), class = "StubGG")
aes <- function(...) list(...)
geom_point <- function(...) list(layer = "point")
geom_text <- function(...) list(layer = "text")
geom_line <- function(...) list(layer = "line")
xlab <- function(...) list()
ylab <- function(...) list()
labs <- function(...) list(...)
theme <- function(...) list()
element_blank <- function(...) list()
element_rect <- function(...) list()
stat_summary <- function(...) list()
facet_grid <- function(...) list()
scale_x_discrete <- function(...) list()
guide_axis <- function(...) list()
`+.StubGG` <- function(e1, e2) e1
print.StubGG <- function(x, ...) {
    plot.new()
    text(0.5, 0.5, "stub ggplot")
    invisible(x)
}'

make_pkg DESeq2 'export(DESeqDataSetFromMatrix)
export(estimateSizeFactors)
export(sizeFactors)
export(assay)
export("assay<-")
export(rlog)
export(varianceStabilizingTransformation)
export(rowVars)
export(colData)
export(assays)
S3method("[", StubDDS)
S3method(dim, StubDDS)' '
DESeqDataSetFromMatrix <- function(countData, colData, design) {
    if (!identical(colnames(countData), rownames(colData))) stop("colData rownames mismatch")
    structure(list(counts = as.matrix(countData), colData = colData,
                   design = design, size_factors = NULL, assays = list()),
              class = "StubDDS")
}
estimateSizeFactors <- function(object) {
    counts <- object$counts
    loggeomeans <- rowMeans(log(counts))
    sf <- apply(counts, 2, function(cnts) {
        ok <- is.finite(loggeomeans) & cnts > 0
        if (!any(ok)) return(1)
        exp(median(log(cnts[ok]) - loggeomeans[ok]))
    })
    object$size_factors <- sf
    object
}
sizeFactors <- function(object) object$size_factors
assay <- function(object, name, ...) {
    if (missing(name)) object$assays[[1]] else object$assays[[name]]
}
`assay<-` <- function(object, name, value) {
    if (missing(value)) {
        value <- name
        name <- length(object$assays) + 1L
    }
    object$assays[[as.character(name)]] <- value
    object
}
assays <- function(object) object$assays
colData <- function(object) object$colData
rowVars <- function(x) apply(x, 1, var)
transform_stub <- function(object) {
    norm <- sweep(object$counts, 2, object$size_factors, "/")
    object$assays[["stub"]] <- log2(norm + 1)
    object
}
rlog <- function(object, ...) transform_stub(object)
varianceStabilizingTransformation <- function(object, ...) transform_stub(object)
`[.StubDDS` <- function(x, i, j, ..., drop = FALSE) x
dim.StubDDS <- function(x) dim(x$counts)'

make_pkg SummarizedExperiment 'export(SummarizedExperiment)
export(DataFrame)
export(colData)
export("colData<-")
export(rowData)
export("rowData<-")' '
DataFrame <- function(x, ...) as.data.frame(x, ..., check.names = FALSE)
SummarizedExperiment <- function(assays = list(), colData = NULL, rowData = NULL, ...) {
    structure(list(assays = assays, colData = colData, rowData = rowData), class = "StubSE")
}
colData <- function(x) x$colData
`colData<-` <- function(x, value) { x$colData <- as.data.frame(value); x }
rowData <- function(x) x$rowData
`rowData<-` <- function(x, value) { x$rowData <- as.data.frame(value); x }'

export R_LIBS="$LIB"
export R_LIBS_USER="$LIB"

extract_rule_shell() {
    local rule="$1" out="$2" wfdir="${3:-$ROOT}"
    ( cd "$wfdir" && "$OXO" debug main.oxoflow > "$TMP/debug.txt" 2>&1 )
    awk -v rule="$rule" '
        $0 == "── Rule: " rule " ──" { in_rule = 1; next }
        in_rule && /^── Rule: / { exit }
        in_rule && /^  Shell \(expanded\): / {
            in_shell = 1
            line = $0
            sub(/^  Shell \(expanded\): /, "", line)
            print line
            next
        }
        in_shell && /^  Dependencies:/ { exit }
        in_shell { print }
    ' "$TMP/debug.txt" > "$out"
    test -s "$out" || fail "could not extract shell for rule $rule"
}

run_deseq_shell() {
    local work="$1" shell_file="$2"
    mkdir -p "$work"
    ln -sfn "$ROOT/scripts" "$work/scripts"
    ln -sfn "$ROOT/assets" "$work/assets"
    ( cd "$work" && bash "$shell_file" ) > "$work/run.log" 2>&1 \
        || { cat "$work/run.log" >&2; fail "deseq2_qc shell failed in $work"; }
}

# ---------------------------------------------------------------------------
# 1. deseq2_qc.r degenerate + normal branches and rule shell wrapper
# ---------------------------------------------------------------------------
extract_rule_shell "quantification::deseq2_qc" "$TMP/deseq2.shell"

# Normal 2-sample run: numeric PCA distances + size factors.
W="$TMP/normal"
mkdir -p "$W/results/star_salmon"
printf 'gene_id\tgene_name\tS1\tS2\nG1\tG1\t10\t20\nG2\tG2\t30\t60\nG3\tG3\t50\t100\nG4\tG4\t70\t140\n' \
    > "$W/results/star_salmon/salmon.merged.gene_counts_length_scaled.tsv"
run_deseq_shell "$W" "$TMP/deseq2.shell"
OUT="$W/results/star_salmon/deseq2_qc"
for f in deseq2.dds.RData deseq2.pca.vals.txt deseq2.plots.pdf deseq2.sample.dists.txt \
         size_factors/deseq2.size_factors.RData star_salmon.pca.vals_mqc.tsv \
         star_salmon.sample.dists_mqc.tsv R_sessionInfo.log deseq2.qc.status; do
    [ -s "$OUT/$f" ] || fail "normal deseq2_qc missing/empty output $f"
done
grep -q '^ok' "$OUT/deseq2.qc.status" || fail "normal run status is not ok"
grep -q '^#id: .star_salmon_deseq2_pca.' "$OUT/star_salmon.pca.vals_mqc.tsv" || fail "pca mqc header missing"
grep -q '^#id: .star_salmon_deseq2_clustering.' "$OUT/star_salmon.sample.dists_mqc.tsv" || fail "clustering mqc header missing"
"$RSCRIPT" - "$OUT" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
pca <- read.delim(file.path(out, "deseq2.pca.vals.txt"), check.names = FALSE)
stopifnot(nrow(pca) == 2, ncol(pca) == 3, is.numeric(pca[[2]]), is.numeric(pca[[3]]))
stopifnot(all(c("S1", "S2") %in% pca$sample))
dists <- read.delim(file.path(out, "deseq2.sample.dists.txt"), check.names = FALSE)
stopifnot(nrow(dists) == 2, all(c("S1", "S2") %in% colnames(dists)))
stopifnot(isTRUE(all.equal(dists$S1[dists$sample == "S2"], dists$S2[dists$sample == "S1"])))
stopifnot(dists$S1[dists$sample == "S1"] == 0, dists$S2[dists$sample == "S2"] == 0)
load(file.path(out, "size_factors", "deseq2.size_factors.RData"))
# Constant 1:2 library ratio across genes => median-of-ratios sf = 1/sqrt(2), sqrt(2).
stopifnot(isTRUE(all.equal(as.numeric(normFactors), c(1 / sqrt(2), sqrt(2)), tolerance = 1e-12)))
stopifnot(isTRUE(all.equal(as.numeric(readLines(file.path(out, "size_factors", "S1.txt"))), 1 / sqrt(2), tolerance = 1e-6)))
e <- new.env()
load(file.path(out, "deseq2.dds.RData"), envir = e)
stopifnot(inherits(e$dds, "StubDDS"), "vst" %in% names(e$dds$assays))
RS
head -c 5 "$OUT/deseq2.plots.pdf" | grep -q '%PDF' || fail "normal plots pdf is not a PDF"
# Rerun over stale outputs: stale size_factors/S9.txt must be removed.
printf 'stale\n' > "$OUT/size_factors/S9.txt"
sleep 0.05
run_deseq_shell "$W" "$TMP/deseq2.shell"
[ ! -e "$OUT/size_factors/S9.txt" ] || fail "stale size_factors file survived rerun"
echo "  normal deseq2_qc numeric + rerun assertions PASS"

# One-sample pilot: skips PCA, emits consistent parseable outputs.
W="$TMP/one_sample"
mkdir -p "$W/results/star_salmon"
printf 'gene_id\tgene_name\tS1\nG1\tG1\t10\nG2\tG2\t20\nG3\tG3\t30\n' \
    > "$W/results/star_salmon/salmon.merged.gene_counts_length_scaled.tsv"
run_deseq_shell "$W" "$TMP/deseq2.shell"
OUT="$W/results/star_salmon/deseq2_qc"
for f in deseq2.dds.RData deseq2.pca.vals.txt deseq2.plots.pdf deseq2.sample.dists.txt \
         size_factors/deseq2.size_factors.RData star_salmon.pca.vals_mqc.tsv \
         star_salmon.sample.dists_mqc.tsv R_sessionInfo.log deseq2.qc.status; do
    [ -s "$OUT/$f" ] || fail "one-sample deseq2_qc missing/empty output $f"
done
grep -q '^skipped' "$OUT/deseq2.qc.status" || fail "one-sample status is not skipped"
grep -q 'samples=1' "$OUT/deseq2.qc.status" || fail "one-sample status lacks sample count"
head -c 5 "$OUT/deseq2.plots.pdf" | grep -q '%PDF' || fail "one-sample plots pdf is not a PDF"
"$RSCRIPT" - "$OUT" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
pca <- read.delim(file.path(out, "deseq2.pca.vals.txt"))
stopifnot(nrow(pca) == 0, identical(colnames(pca), c("sample", "PC1", "PC2")))
dists <- read.delim(file.path(out, "deseq2.sample.dists.txt"))
stopifnot(nrow(dists) == 0, identical(colnames(dists), "sample"))
e <- new.env()
load(file.path(out, "deseq2.dds.RData"), envir = e)
stopifnot(inherits(e$dds, "StubDDS"), ncol(e$dds$counts) == 1)
load(file.path(out, "size_factors", "deseq2.size_factors.RData"))
stopifnot(is.numeric(normFactors), length(normFactors) == 1, is.finite(normFactors[[1]]))
RS
grep -q '^#id: .star_salmon_deseq2_pca.' "$OUT/star_salmon.pca.vals_mqc.tsv" || fail "one-sample mqc header missing"
echo "  one-sample deseq2_qc graceful-skip outputs PASS"

# Single-gene multi-sample: same skip contract, valid numeric size factors.
W="$TMP/one_gene"
mkdir -p "$W/results/star_salmon"
printf 'gene_id\tgene_name\tS1\tS2\nG1\tG1\t10\t20\n' \
    > "$W/results/star_salmon/salmon.merged.gene_counts_length_scaled.tsv"
run_deseq_shell "$W" "$TMP/deseq2.shell"
OUT="$W/results/star_salmon/deseq2_qc"
grep -q '^skipped' "$OUT/deseq2.qc.status" || fail "single-gene status is not skipped"
grep -q 'reason=not_enough_samples_or_genes' "$OUT/deseq2.qc.status" || fail "single-gene reason wrong"
"$RSCRIPT" - "$OUT" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
pca <- read.delim(file.path(out, "deseq2.pca.vals.txt"))
stopifnot(nrow(pca) == 0, ncol(pca) == 3)
load(file.path(out, "size_factors", "deseq2.size_factors.RData"))
stopifnot(isTRUE(all.equal(as.numeric(normFactors), c(1 / sqrt(2), sqrt(2)), tolerance = 1e-12)))
stopifnot(readLines(file.path(out, "size_factors", "S1.txt"))[1] != "")
RS
head -c 5 "$OUT/deseq2.plots.pdf" | grep -q '%PDF' || fail "single-gene plots pdf is not a PDF"
echo "  single-gene deseq2_qc graceful-skip outputs PASS"

# All-zero sample closure (no quantified samples): still emits all outputs.
W="$TMP/empty"
mkdir -p "$W/results/star_salmon"
printf 'gene_id\tgene_name\tS1\tS2\nG1\tG1\t0\t0\nG2\tG2\t0\t0\n' \
    > "$W/results/star_salmon/salmon.merged.gene_counts_length_scaled.tsv"
run_deseq_shell "$W" "$TMP/deseq2.shell"
OUT="$W/results/star_salmon/deseq2_qc"
grep -q '^skipped.*reason=no_quantified_samples' "$OUT/deseq2.qc.status" || fail "no-quantified-samples status wrong"
test -s "$OUT/deseq2.plots.pdf" && test -s "$OUT/deseq2.dds.RData" || fail "empty-sample outputs missing"
echo "  no-quantified-samples deseq2_qc graceful-skip outputs PASS"

# ---------------------------------------------------------------------------
# 1b. deseq2_qc_rsem: real R stub-package numeric run through the star_rsem
#     rule shell (count_col 3 / id_col 1, STAR_RSEM mqc headers, skipped branch)
# ---------------------------------------------------------------------------
RSEM_WF="$TMP/rsem_wf"
mkdir -p "$RSEM_WF/test"
cp -R "$ROOT/modules" "$ROOT/scripts" "$ROOT/envs" "$ROOT/assets" "$RSEM_WF/"
cp -R "$ROOT/test/fixtures" "$RSEM_WF/test/fixtures"
sed 's/^aligner = .*/aligner = "star_rsem"/' "$ROOT/main.oxoflow" > "$RSEM_WF/main.oxoflow"
extract_rule_shell "quantification::deseq2_qc_rsem" "$TMP/deseq2_rsem.shell" "$RSEM_WF"

W="$TMP/rsem_normal"
mkdir -p "$W/results/star_rsem"
printf 'gene_id\tgene_name\tS1\tS2\nG1\tGN1\t10\t20\nG2\tGN2\t30\t60\nG3\tGN3\t50\t100\nG4\tGN4\t70\t140\n' \
    > "$W/results/star_rsem/rsem.merged.gene_counts_length_scaled.tsv"
run_deseq_shell "$W" "$TMP/deseq2_rsem.shell"
OUT="$W/results/star_rsem/deseq2_qc"
for f in deseq2.dds.RData deseq2.pca.vals.txt deseq2.plots.pdf deseq2.sample.dists.txt \
         size_factors/deseq2.size_factors.RData star_rsem.pca.vals_mqc.tsv \
         star_rsem.sample.dists_mqc.tsv R_sessionInfo.log deseq2.qc.status; do
    [ -s "$OUT/$f" ] || fail "normal deseq2_qc_rsem missing/empty output $f"
done
grep -q '^ok' "$OUT/deseq2.qc.status" || fail "normal deseq2_qc_rsem status is not ok"
grep -Fq "#id: 'star_rsem_deseq2_pca'" "$OUT/star_rsem.pca.vals_mqc.tsv" || fail "rsem pca mqc id header missing"
grep -Fq "#section_name: 'STAR_RSEM DESeq2 PCA plot'" "$OUT/star_rsem.pca.vals_mqc.tsv" || fail "rsem pca mqc section header missing"
grep -Fq "#anchor: 'star_rsem_deseq2_pca'" "$OUT/star_rsem.pca.vals_mqc.tsv" || fail "rsem pca mqc anchor missing"
grep -Fq "#id: 'star_rsem_deseq2_clustering'" "$OUT/star_rsem.sample.dists_mqc.tsv" || fail "rsem clustering mqc id header missing"
grep -Fq "#section_name: 'STAR_RSEM DESeq2 sample similarity'" "$OUT/star_rsem.sample.dists_mqc.tsv" || fail "rsem clustering mqc section header missing"
"$RSCRIPT" - "$OUT" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
pca <- read.delim(file.path(out, "deseq2.pca.vals.txt"), check.names = FALSE)
stopifnot(nrow(pca) == 2, ncol(pca) == 3, is.numeric(pca[[2]]), is.numeric(pca[[3]]))
stopifnot(all(c("S1", "S2") %in% pca$sample))
pca_mqc <- read.delim(file.path(out, "star_rsem.pca.vals_mqc.tsv"), comment.char = "#", check.names = FALSE)
stopifnot(nrow(pca_mqc) == 2, all(c("S1", "S2") %in% pca_mqc$sample), is.numeric(pca_mqc[[2]]), is.numeric(pca_mqc[[3]]))
dists <- read.delim(file.path(out, "deseq2.sample.dists.txt"), check.names = FALSE)
stopifnot(nrow(dists) == 2, all(c("S1", "S2") %in% colnames(dists)))
stopifnot(isTRUE(all.equal(dists$S1[dists$sample == "S2"], dists$S2[dists$sample == "S1"])))
stopifnot(dists$S1[dists$sample == "S1"] == 0, dists$S2[dists$sample == "S2"] == 0)
dists_mqc <- read.delim(file.path(out, "star_rsem.sample.dists_mqc.tsv"), comment.char = "#", check.names = FALSE)
stopifnot(nrow(dists_mqc) == 2, all(c("S1", "S2") %in% colnames(dists_mqc)))
load(file.path(out, "size_factors", "deseq2.size_factors.RData"))
# gene_id/gene_name columns precede S1/S2; count_col 3 must select counts, not gene ids.
stopifnot(isTRUE(all.equal(as.numeric(normFactors), c(1 / sqrt(2), sqrt(2)), tolerance = 1e-12)))
stopifnot(isTRUE(all.equal(as.numeric(readLines(file.path(out, "size_factors", "S1.txt"))), 1 / sqrt(2), tolerance = 1e-6)))
stopifnot(isTRUE(all.equal(as.numeric(readLines(file.path(out, "size_factors", "S2.txt"))), sqrt(2), tolerance = 1e-6)))
e <- new.env()
load(file.path(out, "deseq2.dds.RData"), envir = e)
stopifnot(inherits(e$dds, "StubDDS"), "vst" %in% names(e$dds$assays))
RS
head -c 5 "$OUT/deseq2.plots.pdf" | grep -q '%PDF' || fail "normal deseq2_qc_rsem plots pdf is not a PDF"
# Rerun over stale outputs: stale size_factors/S9.txt must be removed.
printf 'stale\n' > "$OUT/size_factors/S9.txt"
sleep 0.05
run_deseq_shell "$W" "$TMP/deseq2_rsem.shell"
[ ! -e "$OUT/size_factors/S9.txt" ] || fail "rsem stale size_factors file survived rerun"
echo "  normal deseq2_qc_rsem numeric + header + rerun assertions PASS"

W="$TMP/rsem_one_sample"
mkdir -p "$W/results/star_rsem"
printf 'gene_id\tgene_name\tS1\nG1\tGN1\t10\nG2\tGN2\t20\nG3\tGN3\t30\n' \
    > "$W/results/star_rsem/rsem.merged.gene_counts_length_scaled.tsv"
run_deseq_shell "$W" "$TMP/deseq2_rsem.shell"
OUT="$W/results/star_rsem/deseq2_qc"
for f in deseq2.dds.RData deseq2.pca.vals.txt deseq2.plots.pdf deseq2.sample.dists.txt \
         size_factors/deseq2.size_factors.RData star_rsem.pca.vals_mqc.tsv \
         star_rsem.sample.dists_mqc.tsv R_sessionInfo.log deseq2.qc.status; do
    [ -s "$OUT/$f" ] || fail "one-sample deseq2_qc_rsem missing/empty output $f"
done
grep -q '^skipped' "$OUT/deseq2.qc.status" || fail "one-sample deseq2_qc_rsem status is not skipped"
grep -q 'samples=1' "$OUT/deseq2.qc.status" || fail "one-sample deseq2_qc_rsem lacks sample count"
grep -Fq "#id: 'star_rsem_deseq2_pca'" "$OUT/star_rsem.pca.vals_mqc.tsv" || fail "one-sample rsem mqc header missing"
"$RSCRIPT" - "$OUT" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
pca <- read.delim(file.path(out, "deseq2.pca.vals.txt"))
stopifnot(nrow(pca) == 0, identical(colnames(pca), c("sample", "PC1", "PC2")))
pca_mqc <- read.delim(file.path(out, "star_rsem.pca.vals_mqc.tsv"), comment.char = "#")
stopifnot(nrow(pca_mqc) == 0, identical(colnames(pca_mqc), c("sample", "PC1", "PC2")))
dists <- read.delim(file.path(out, "deseq2.sample.dists.txt"))
stopifnot(nrow(dists) == 0, identical(colnames(dists), "sample"))
load(file.path(out, "size_factors", "deseq2.size_factors.RData"))
stopifnot(is.numeric(normFactors), length(normFactors) == 1, is.finite(normFactors[[1]]))
RS
echo "  one-sample deseq2_qc_rsem graceful-skip outputs PASS"

# ---------------------------------------------------------------------------
# 2. summarizedexperiment.r: assay-name/file mapping + augmented transcript rowData
# ---------------------------------------------------------------------------
extract_rule_shell "quantification::summarizedexperiment" "$TMP/se.shell"
W="$TMP/se"
mkdir -p "$W/results/star_salmon"
D="$W/results/star_salmon"
printf 'transcript_id\tgene_id\tgene_name\nT1\tG1\tGN1\nT2\tG2\tGN2\n' > "$D/salmon.merged.tx2gene.tsv"
printf 'transcript_id\tgene_id\tgene_name\nT1\tG1\tGN1\nT2\tG2\tGN2\nT3\tG3\tGN3\n' > "$D/salmon.merged.tx2gene_augmented.tsv"
printf 'gene_id\tgene_name\tS1\tS2\nG1\tGN1\t10\t20\nG2\tGN2\t30\t40\n' > "$D/salmon.merged.gene_counts.tsv"
printf 'gene_id\tgene_name\tS1\tS2\nG1\tGN1\t11\t21\nG2\tGN2\t31\t41\n' > "$D/salmon.merged.gene_counts_length_scaled.tsv"
printf 'gene_id\tgene_name\tS1\tS2\nG1\tGN1\t12\t22\nG2\tGN2\t32\t42\n' > "$D/salmon.merged.gene_counts_scaled.tsv"
printf 'gene_id\tgene_name\tS1\tS2\nG1\tGN1\t13\t23\nG2\tGN2\t33\t43\n' > "$D/salmon.merged.gene_lengths.tsv"
printf 'gene_id\tgene_name\tS1\tS2\nG1\tGN1\t14\t24\nG2\tGN2\t34\t44\n' > "$D/salmon.merged.gene_tpm.tsv"
printf 'transcript_id\tgene_id\tgene_name\tS1\tS2\nT1\tG1\tGN1\t110\t210\nT2\tG2\tGN2\t120\t220\nT3\tG3\tGN3\t130\t230\n' > "$D/salmon.merged.transcript_counts.tsv"
printf 'transcript_id\tgene_id\tgene_name\tS1\tS2\nT1\tG1\tGN1\t111\t211\nT2\tG2\tGN2\t121\t221\nT3\tG3\tGN3\t131\t231\n' > "$D/salmon.merged.transcript_lengths.tsv"
printf 'transcript_id\tgene_id\tgene_name\tS1\tS2\nT1\tG1\tGN1\t112\t212\nT2\tG2\tGN2\t122\t222\nT3\tG3\tGN3\t132\t232\n' > "$D/salmon.merged.transcript_tpm.tsv"
mkdir -p "$W"
ln -sfn "$ROOT/scripts" "$W/scripts"
ln -sfn "$ROOT/assets" "$W/assets"
( cd "$W" && bash "$TMP/se.shell" ) > "$W/run.log" 2>&1 || { cat "$W/run.log" >&2; fail "summarizedexperiment shell failed"; }
"$RSCRIPT" - "$D" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
d <- args[1]
gse <- readRDS(file.path(d, "salmon.merged.gene.SummarizedExperiment.rds"))
stopifnot(inherits(gse, "StubSE"))
stopifnot(identical(names(gse$assays), c("counts", "counts_length_scaled", "counts_scaled", "lengths", "tpm")))
stopifnot(gse$assays$counts[1, 1] == 10, gse$assays$counts[2, 2] == 40)
stopifnot(gse$assays$counts_length_scaled[1, 1] == 11, gse$assays$counts_length_scaled[2, 2] == 41)
stopifnot(gse$assays$counts_scaled[1, 1] == 12, gse$assays$counts_scaled[2, 2] == 42)
stopifnot(gse$assays$lengths[1, 1] == 13, gse$assays$lengths[2, 2] == 43)
stopifnot(gse$assays$tpm[1, 1] == 14, gse$assays$tpm[2, 2] == 44)
stopifnot(identical(colnames(gse$assays$counts), c("S1", "S2")))
stopifnot(all(c("G1", "G2") %in% gse$rowData$gene_id))
stopifnot(!"G3" %in% gse$rowData$gene_id)
tse <- readRDS(file.path(d, "salmon.merged.transcript.SummarizedExperiment.rds"))
stopifnot(identical(names(tse$assays), c("counts", "lengths", "tpm")))
stopifnot(tse$assays$counts[1, 1] == 110, tse$assays$counts[3, 2] == 230)
stopifnot(tse$assays$lengths[1, 1] == 111, tse$assays$lengths[3, 2] == 231)
stopifnot(tse$assays$tpm[1, 1] == 112, tse$assays$tpm[3, 2] == 232)
stopifnot("G3" %in% tse$rowData$gene_id)  # tx2gene_augmented used for transcript SE
RS
test -s "$D/salmon.merged.gene.R_sessionInfo.log" || fail "gene SE R_sessionInfo.log missing"
test -s "$D/salmon.merged.transcript.R_sessionInfo.log" || fail "transcript SE R_sessionInfo.log missing"
echo "  summarizedexperiment numeric assay mapping + augmented rowData PASS"
echo "  r_scripts_test PASS"
