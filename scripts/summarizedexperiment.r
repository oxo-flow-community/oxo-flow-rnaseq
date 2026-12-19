#!/usr/bin/env Rscript

# Written by Lorena Pantano and revised for flexibility in handling assays.
# oxo-flow port of nf-core/rnaseq 3.28.0
# modules/nf-core/summarizedexperiment/summarizedexperiment/templates/summarizedexperiment.r
# (MIT). Nextflow placeholders are replaced with a CLI; the logic is otherwise
# the upstream script. Upstream runs this process twice with ext.args
# '--assay_names counts,counts_length_scaled,counts_scaled,lengths,tpm'
# (gene) and '--assay_names counts,lengths,tpm' (transcript); coldata is the
# samplesheet, rowdata the tx2gene mapping.

library(SummarizedExperiment)

#' Flexibly read CSV or TSV files
#'
#' @param file Input file
#' @param header Passed to read.delim()
#' @param row.names Passed to read.delim()
#'
#' @return output Data frame

read_delim_flexible <- function(file, header = TRUE, row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE){

    ext <- tolower(tail(strsplit(basename(file), split = "\\.")[[1]], 1))

    if (ext == "tsv" || ext == "txt") {
        separator <- "\t"
    } else if (ext == "csv") {
        separator <- ","
    } else {
        stop(paste("Unknown separator for", ext))
    }

    read.delim(
        file,
        sep = separator,
        header = header,
        row.names = row.names,
        check.names = check.names,
        stringsAsFactors = stringsAsFactors
    )
}

#' Find First Column Containing All Specified Entries
#'
#' This function searches through each column of a given data frame to find the
#' first column that contains all of the specified entries in a vector. If such
#' a column is found, the name of the column is returned. If no column matches,
#' the function throws an error.
#'
#' @param namesVector A character vector containing the names to be matched.
#' @param df A data frame within which to search for the column containing all
#'   names specified in `namesVector`.
#'
#' @return The name of the first column in `df` that contains all entries from
#'   `namesVector`. If no such column exists, the function will throw an error.

findColumnWithAllEntries <- function(namesVector, df) {
    for (colName in names(df)) {
        if (all(namesVector %in% df[[colName]])) {
            return(colName)
        }
    }
    cat(capture.output(print(df)), sep="\n", file=stderr())
    stop(paste("No column contains all vector entries ", paste(namesVector, collapse = ', ')))
}

#' Check Matrix Name Uniformity in List
#'
#' Verifies if all matrices in a list have identical row and column names.
#' It returns TRUE if uniformity is found, otherwise FALSE.
#'
#' @param matrices List of matrices.
#' @return Logical indicating uniformity of row and column names.
#' @keywords matrix

checkRowColNames <- function(matrices) {
    # Simplify the comparison process
    allEqual <- function(namesList) {
        all(sapply(namesList[-1], function(x) identical(x, namesList[[1]])))
    }

    rowNamesEqual <- allEqual(lapply(matrices, rownames))
    colNamesEqual <- allEqual(lapply(matrices, colnames))

    if ((! rowNamesEqual) || (! colNamesEqual)){
        stop("Rows or columns different among input matrices")
    }
}

#' Parse Metadata From File
#'
#' Reads metadata from a specified file and processes it to handle duplicate
#' rows by aggregating them into a single row based on a unique identifier.
#' The function dynamically identifies the appropriate ID column if not specified.
#' It is designed to be flexible for processing either column (sample) or row (feature) metadata.
#'
#' @param metadata_path Character string specifying the path to the metadata file.
#' @param ids Vector of identifiers (column names or row names) used to match against metadata columns.
#' @param metadata_id_col Optional; character string specifying the column name in the metadata
#'        to be used as the unique identifier. If NULL, the function attempts to
#'        automatically find a suitable column based on `ids`.
#'
#' @return A data frame of processed metadata with duplicate rows aggregated, and row names set to the unique identifier.

parse_metadata <- function(metadata_path, ids, metadata_id_col = NULL){

    metadata <- read_delim_flexible(metadata_path, stringsAsFactors = FALSE, header = TRUE)
    if (is.null(metadata_id_col)){
        metadata_id_col <- findColumnWithAllEntries(ids, metadata)
    }

    # Remove any all-NA columns (drop = FALSE so a single-column
    # samplesheet stays a data.frame — live: the bare subset dropped it
    # to a vector and ncol() came back NULL).
    metadata <-  metadata[, colSums(is.na(metadata)) != nrow(metadata), drop = FALSE]

    # Allow for duplicate rows by the id column. The formula is built
    # from the column NAME — a bare metadata[[col]] inside the formula
    # is evaluated inside model.frame's data scope and dies with
    # "'data' must be a data.frame" (live). Keep the id column itself:
    # upstream's `. ~ metadata[[id]]` formula also retained it as an
    # aggregated column, and the gene-level rowData needs gene_id for
    # row identifiers (dropping it made every lookup return NA rows).
    if (ncol(metadata) == 1) {
        # single-column samplesheet (a bare sample list): nothing to
        # aggregate over — the '.' LHS would expand to zero columns and
        # model.frame would reject the empty cbind() (live).
        metadata <- metadata[!duplicated(metadata[[metadata_id_col]]), , drop = FALSE]
    } else {
        other_cols <- setdiff(names(metadata), metadata_id_col)
        agg <- aggregate(
            metadata[, other_cols, drop = FALSE],
            by = setNames(list(metadata[[metadata_id_col]]), metadata_id_col),
            FUN = function(x) paste(unique(x), collapse = ",")
        )
        metadata <- agg[, names(metadata), drop = FALSE]
    }

    rownames(metadata) <- metadata[[metadata_id_col]]

    metadata[ids,, drop=FALSE]
}

################################################
################################################
## Main script starts here                    ##
################################################
################################################

# Parse command-line options
args <- commandArgs(trailingOnly = TRUE)
opt <- list(
    matrix_files = NULL,
    assay_names = NULL,
    coldata = NULL,
    rowdata = NULL,
    coldata_id_col = NULL,
    rowdata_id_col = NULL,
    prefix = NULL
)
arg_parse <- function(args) {
    out <- list()
    i <- 1
    while (i <= length(args)) {
        if (startsWith(args[i], "--")) {
            key <- gsub("-", "_", sub("^--", "", args[i]))
            if (i + 1 <= length(args) && !startsWith(args[i + 1], "--")) {
                out[[key]] <- args[i + 1]
                i <- i + 2
            } else {
                out[[key]] <- ""
                i <- i + 1
            }
        } else {
            i <- i + 1
        }
    }
    out
}
args_opt <- arg_parse(args)
for (ao in names(args_opt)) {
    if (ao %in% names(opt)) {
        opt[[ao]] <- args_opt[[ao]]
    }
}
if (is.null(opt$matrix_files)) {
    stop("--matrix-files is required")
}
if (is.null(opt$prefix)) {
    stop("--prefix is required")
}

# Matrices
matrix_files <- as.list(strsplit(opt$matrix_files, ' ')[[1]])

if (!is.null(opt$assay_names)){
    names(matrix_files) <- unlist(strsplit(opt$assay_names, ',')[[1]])
}else{
    names(matrix_files) <- unlist(lapply(matrix_files, tools::file_path_sans_ext))
}

# Build and verify the main assays list for the summarisedexperiment

matrices <- lapply(matrix_files, read_delim_flexible, row.names = 1, stringsAsFactors = FALSE)
# An all-NA column (e.g. a zero-read sample after length scaling) is read as
# logical. Keep it where another matrix has the same column as numeric, so the
# assays stay aligned.
numeric_cols <- unique(unlist(lapply(matrices, function(mat) names(Filter(is.numeric, mat)))))

assay_list <- Map(function(mat, matrix_file){
    is_num <- vapply(mat, is.numeric, logical(1))
    all_na <- vapply(mat, function(x) all(is.na(x)), logical(1)) & !is_num
    keep_na <- all_na & names(mat) %in% numeric_cols
    if (any(all_na & !keep_na)) {
        warning(
            "Dropping all-NA column(s) from ", matrix_file, " that are not numeric in any input matrix: ",
            paste(names(mat)[all_na & !keep_na], collapse = ', ')
        )
    }
    mat[keep_na] <- lapply(mat[keep_na], as.numeric)
    mat[, is_num | keep_na, drop = FALSE]
}, matrices, matrix_files)

checkRowColNames(assay_list)

# Construct SummarizedExperiment
se <- SummarizedExperiment(
    assays = assay_list
)

# Add column (sample) metadata if provided

if (!is.null(opt$coldata) && opt$coldata != ''){
    coldata <- parse_metadata(
        metadata_path = opt$coldata,
        ids = colnames(assay_list[[1]]),
        metadata_id_col = opt$coldata_id_col
    )

    colData(se) <- DataFrame(coldata)
}

# Add row (feature) metadata if provided

if (!is.null(opt$rowdata) && opt$rowdata != ''){
    rowdata <- parse_metadata(
        metadata_path = opt$rowdata,
        ids = rownames(assay_list[[1]]),
        metadata_id_col = opt$rowdata_id_col
    )

    rowData(se) <- DataFrame(rowdata)
}

# Write outputs as RDS files
prefix <- opt$prefix

# Save the SummarizedExperiment object
output_file <- paste0(prefix, ".SummarizedExperiment.rds")
saveRDS(se, file = output_file)

################################################
################################################
## R SESSION INFO                             ##
################################################
################################################

sink(paste(prefix, "R_sessionInfo.log", sep = '.'))
citation("SummarizedExperiment")
print(sessionInfo())
print(se)
sink()
