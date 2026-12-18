# R/import-table.R
# Import iSNV data from tabular files (iVar TSV, generic CSV)

#' @include methods.R
#' @importFrom utils read.csv read.delim
#' @importFrom GenomicRanges GRanges
#' @importFrom IRanges IRanges
#' @importFrom S4Vectors DataFrame
NULL

#' Import iSNV data from tabular files
#'
#' Reads pre-computed iSNV data from TSV or CSV files and constructs
#' a \code{\link{WithinHostExperiment}}.
#'
#' @param files Character vector. Paths to files (one per sample).
#' @param format Character. \code{"ivar"} for iVar TSV output (columns:
#'   REGION, POS, REF, ALT, REF_DP, ALT_DP, ALT_FREQ, TOTAL_DP, ...),
#'   or \code{"generic"} for CSV with columns: chrom, pos, ref, alt,
#'   aaf, depth.
#' @param colData \code{DataFrame} (optional). Sample metadata with
#'   \code{sample_id}. If \code{NULL}, sample IDs are derived from
#'   file basenames.
#' @param strandCounts Logical scalar (default \code{FALSE}). Whether to
#'   import the per-strand read counts of an iVar table, as four assays.
#'   With them the strand-bias step of \code{\link{flagISNV}} runs, so
#'   \code{TRUE} can change which calls pass; see Details.
#'
#' @return A \code{\link{WithinHostExperiment}}. From an iVar table that
#'   has a \code{PASS} column it also holds the logical assay
#'   \code{callerPass}, and with \code{strandCounts = TRUE} the assays
#'   \code{fwdAltCount}, \code{revAltCount}, \code{fwdTotalCount} and
#'   \code{revTotalCount} when a table has the strand columns. The column
#'   \code{variantType} of \code{rowRanges()} is always there.
#'
#' @details
#' Of an iVar table, the columns named under \code{format} are read, and
#' \code{PASS}, \code{REF_RV} and \code{ALT_RV} as described below; of a
#' generic table, the columns named under \code{format} only.
#'
#' iVar's \code{PASS} column, the outcome of its own test of each call,
#' is kept as the logical assay \code{callerPass}, \code{NA} where the
#' sample has no row or the column holds neither \code{TRUE} nor
#' \code{FALSE}. The two words are read in any letter case, so that
#' \code{true} is \code{TRUE}, and any other entry, \code{T} and
#' \code{F} included, gives \code{NA}. No assay is added when no table
#' has the column. The assay is a flag and changes no result: a row with
#' \code{PASS} \code{FALSE} is still imported as a call,
#' \code{\link{flagISNV}} judges it by its depth, frequency and
#' read-count thresholds alone, and every statistic counts it.
#' \code{\link{flagCallerRejected}} sets \code{qcPass} to \code{FALSE}
#' for those calls and records the step in \code{qcLog}. To drop such
#' rows instead, remove them from the file first, reading every column
#' as text so that the file is written back unchanged:
#' \preformatted{
#' calls <- read.delim(path, colClasses = "character")
#' passed <- tempfile(fileext = ".tsv")
#' write.table(calls[calls$PASS == "TRUE", ], passed, sep = "\\t",
#'     quote = FALSE, row.names = FALSE)
#' whe <- readWithinHostTable(passed, format = "ivar")
#' }
#'
#' iVar's per-strand counts are imported only with
#' \code{strandCounts = TRUE}. \code{ALT_RV} and \code{REF_RV} count the
#' reads on the reverse strand, and \code{ALT_DP} and \code{REF_DP} those
#' on both, so the assays are \code{revAltCount}, \code{ALT_RV};
#' \code{fwdAltCount}, \code{ALT_DP} less \code{ALT_RV}; and
#' \code{revTotalCount} and \code{fwdTotalCount}, the reads on each strand
#' with the reference allele or this alternative allele. Reads with any
#' other allele are not in these totals, so the two need not add up to
#' \code{TOTAL_DP}. A row whose reverse count exceeds its count on both
#' strands gets \code{NA}. A warning is given when no table has the
#' columns, as with \code{format = "generic"}, and no strand assay is
#' then added.
#'
#' The default is \code{FALSE} because the strand-bias step of
#' \code{flagISNV()} runs whenever the assays \code{fwdAltCount} and
#' \code{revAltCount} are present, and flags a call whose alternative
#' reads differ between the strands by more than \code{maxStrandBias}
#' fold, 10 by default. Without the assays the step is skipped and leaves
#' no \code{qcLog} row, although \code{qcFilters()} records the filter's
#' \code{maxStrandBias}, and \code{\link{flagStrandBiasSCI}} stops for
#' want of the four assays.
#'
#' The column \code{variantType} of \code{rowRanges()} names what each row
#' is, judged from its two alleles alone; its values are listed under
#' \code{\link{readWithinHost}}. iVar writes \code{+TTG} for an insertion
#' and \code{-T} for a deletion, which give \code{"insertion"} and
#' \code{"deletion"}. The column is a label and changes no result:
#' insertions and deletions are still imported as rows of width 1 at
#' their position, in the caller's notation, pass \code{flagISNV()} like
#' any other call and enter the diversity statistics. A VCF read by
#' \code{readWithinHost()} writes the same one-base deletion as, for
#' instance, \code{AT} to \code{A}, so the two routes give it the same
#' type but do not match it by allele. To keep substitutions of one base
#' only:
#' \preformatted{
#' rr <- SummarizedExperiment::rowRanges(whe)
#' whe <- whe[rr$variantType == "SNV", ]
#' }
#'
#' @export
#' @examples
#' tsv <- system.file("extdata", "test_donor_ivar.tsv",
#'     package = "WithinHostExperiment")
#' whe <- readWithinHostTable(tsv, format = "ivar")
#' whe
#'
#' ## Only the rows iVar passed
#' calls <- read.delim(tsv, colClasses = "character")
#' passed <- tempfile(fileext = ".tsv")
#' write.table(calls[calls$PASS == "TRUE", ], passed, sep = "\t",
#'     quote = FALSE, row.names = FALSE)
#' readWithinHostTable(passed, format = "ivar")
#'
#' ## What iVar's own test said of each call
#' table(SummarizedExperiment::assay(whe, "callerPass"), useNA = "ifany")
readWithinHostTable <- function(files, format = c("ivar", "generic"),
                                colData = NULL, strandCounts = FALSE) {
    format <- match.arg(format)
    .checkStrandCountsArg(strandCounts)
    if (!is.character(files) || length(files) < 1L)
        stop("'files' must be a non-empty character vector.")
    missing_f <- files[!file.exists(files)]
    if (length(missing_f) > 0L) {
        stop("File(s) not found: ", paste(missing_f, collapse = ", "))
    }

    ## Auto-generate colData if not provided
    if (is.null(colData)) {
        ids <- tools::file_path_sans_ext(basename(files))
        colData <- DataFrame(sample_id = ids)
    } else {
        if (is.data.frame(colData) && !is(colData, "DataFrame")) {
            colData <- DataFrame(colData)
        }
        if (!"sample_id" %in% colnames(colData)) {
            stop("'colData' must contain a 'sample_id' column. ",
                 "Found columns: ",
                 paste(colnames(colData), collapse = ", "))
        }
        if (nrow(colData) != length(files)) {
            stop("Length of 'files' (", length(files),
                 ") must match nrow(colData) (", nrow(colData), ")")
        }
    }

    ## Parse each file
    parsed <- lapply(files, function(f) {
        if (format == "ivar") {
            .parseIvarTsv(f, strand = strandCounts)
        } else {
            .parseGenericCsv(f)
        }
    })
    if (strandCounts)
        parsed <- .dropEmptyStrandCounts(parsed, paste(
            "columns REF_RV and ALT_RV, with REF_DP and ALT_DP, of an",
            "iVar table"))

    .mergeToWHE(parsed, colData, callerName = format, metadata = list())
}


#' @keywords internal
.parseIvarTsv <- function(file, strand = FALSE) {
    ## Expected columns: REGION, POS, REF, ALT, REF_DP, ALT_DP,
    ## ALT_FREQ, TOTAL_DP. The header is checked first, so that the text
    ## columns named below exist when the file is read.
    required <- c("REGION", "POS", "REF", "ALT")
    cols <- colnames(read.delim(file, nrows = 0L))
    missing_cols <- setdiff(required, cols)
    if (length(missing_cols) > 0L) {
        stop("iVar TSV missing columns: ",
             paste(missing_cols, collapse = ", "))
    }
    ## read.delim() would turn a column that holds only "T" into TRUE;
    ## PASS is read as text so that anything but TRUE and FALSE is NA
    as_text <- c(REGION = "character", REF = "character",
                 ALT = "character",
                 if ("PASS" %in% cols) c(PASS = "character"))
    df <- read.delim(file, stringsAsFactors = FALSE, colClasses = as_text)

    ## The caller's own verdict, where the table gives one
    caller_pass <- if ("PASS" %in% cols) {
        verdict <- toupper(trimws(df$PASS))
        list(callerPass = ifelse(verdict %in% c("TRUE", "FALSE"),
                                 verdict == "TRUE", NA))
    }
    strand_cols <- c("REF_DP", "ALT_DP", "REF_RV", "ALT_RV")
    strand_counts <- if (strand && all(strand_cols %in% cols))
        .strandFromReverse(as.integer(df$ALT_DP), as.integer(df$REF_DP),
                           as.integer(df$ALT_RV), as.integer(df$REF_RV))

    c(list(
        chrom      = df$REGION,
        pos        = as.integer(df$POS),
        ref        = df$REF,
        alt        = df$ALT,
        altFreq    = if ("ALT_FREQ" %in% colnames(df))
                         as.numeric(df$ALT_FREQ) else NA_real_,
        totalDepth = if ("TOTAL_DP" %in% colnames(df))
                         as.integer(df$TOTAL_DP) else NA_integer_,
        refCount   = if ("REF_DP" %in% colnames(df))
                         as.integer(df$REF_DP) else NA_integer_,
        altCount   = if ("ALT_DP" %in% colnames(df))
                         as.integer(df$ALT_DP) else NA_integer_
    ), caller_pass, strand_counts)
}


#' @keywords internal
.parseGenericCsv <- function(file) {
    ## The header is checked first, so that the text columns named below
    ## exist when the file is read
    required <- c("chrom", "pos", "ref", "alt", "aaf", "depth")
    missing_cols <- setdiff(required, colnames(read.csv(file, nrows = 0L)))
    if (length(missing_cols) > 0L) {
        stop("Generic CSV missing columns: ",
             paste(missing_cols, collapse = ", "))
    }
    ## read.csv() would turn a column that holds only "T" into TRUE
    df <- read.csv(file, stringsAsFactors = FALSE,
                   colClasses = c(chrom = "character", ref = "character",
                                  alt = "character"))

    alt_dp <- as.integer(round(df$depth * df$aaf))
    ref_dp <- as.integer(df$depth) - alt_dp

    list(
        chrom      = df$chrom,
        pos        = as.integer(df$pos),
        ref        = df$ref,
        alt        = df$alt,
        altFreq    = as.numeric(df$aaf),
        totalDepth = as.integer(df$depth),
        refCount   = ref_dp,
        altCount   = alt_dp
    )
}
