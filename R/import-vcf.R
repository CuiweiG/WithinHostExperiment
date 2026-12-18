# R/import-vcf.R
# Import iSNV data from VCF files and VCF objects

#' @include methods.R annotate-codon.R
#' @importFrom VariantAnnotation readVcf expand header info geno samples
#'   ref alt
#' @importClassesFrom VariantAnnotation VCF
#' @importFrom GenomicRanges GRanges
#' @importFrom GenomeInfoDb seqnames seqlengths seqlengths<- seqlevels
#'   seqlevelsInUse
#' @importFrom IRanges IRanges start end width
#' @importFrom S4Vectors DataFrame metadata metadata<-
#' @importFrom SummarizedExperiment rowRanges rowRanges<-
NULL

# ============================================================
# readWithinHost -- main entry point
# ============================================================

#' Import iSNV data from VCF files
#'
#' Reads one or more VCF files produced by variant callers (iVar
#' through a VCF converter, LoFreq, Freebayes, or others) with
#' \code{VariantAnnotation::readVcf()} and constructs a
#' \code{\link{WithinHostExperiment}}. A VCF already read into R is
#' converted with \code{as(vcf, "WithinHostExperiment")}, and a
#' \code{VRanges} with \code{as(vr, "WithinHostExperiment")}; see
#' \code{\link{coerce-WHE}}.
#'
#' Each VCF file corresponds to one sample. The \code{colData}
#' argument provides sample metadata and must contain a
#' \code{sample_id} column whose length matches the number of files. A
#' file holding more than one sample is an error; read it with
#' \code{readVcf()} and convert the object instead.
#'
#' \code{caller = "ivar"} refers to a VCF carrying iVar's per-sample
#' fields (\code{REF_DP}, \code{ALT_DP}, \code{ALT_FREQ},
#' \code{ALT_QUAL}). \code{ivar variants} itself writes a TSV, not a
#' VCF, so such files come from a converter, for instance
#' \code{ivar_variants_to_vcf.py} in the nf-core/viralrecon pipeline.
#' An iVar TSV is read directly by
#' \code{\link{readWithinHostTable}(format = "ivar")}.
#'
#' @param vcfFiles Character vector. Paths to VCF files (one per sample).
#' @param colData \code{DataFrame} or \code{data.frame}. Sample
#'   metadata. Must contain \code{sample_id}. May also contain
#'   \code{host_id}, \code{role}, \code{pair_id},
#'   \code{replicate_group}, \code{replicate_id}, etc.
#' @param caller Character scalar. Which field layout the VCF uses:
#'   \code{"ivar"}, \code{"lofreq"}, \code{"freebayes"}, \code{"auto"}
#'   (default) or \code{"generic"}. See Details.
#' @param genome Optional \code{DNAStringSet} holding the reference
#'   sequence, as returned by \code{Biostrings::readDNAStringSet()}. The
#'   length of each sequence is recorded in
#'   \code{seqlengths(rowRanges())}, whether or not a call lies on it. It
#'   must name the sequences the calls lie on and be long enough to hold
#'   them; see Details.
#' @param strandCounts Logical scalar (default \code{FALSE}). Whether to
#'   import the per-strand read counts the file carries, as four assays.
#'   With them the strand-bias step of \code{\link{flagISNV}} runs, so
#'   \code{TRUE} can change which calls pass; see Details.
#'
#' @return A \code{\link{WithinHostExperiment}}. Besides the frequency,
#'   depth and count assays it holds the logical assay \code{callerPass},
#'   the caller's own verdict from the \code{FILTER} column, and the
#'   column \code{variantType} of \code{rowRanges()}; with
#'   \code{strandCounts = TRUE} also the assays \code{fwdAltCount},
#'   \code{revAltCount}, \code{fwdTotalCount} and \code{revTotalCount}
#'   when a file carries strand counts.
#'
#' @details
#' \strong{Caller.} With \code{caller = "auto"} the layout is chosen
#' from the VCF header: a header naming iVar, LoFreq or Freebayes (as
#' the \code{##source} line of each does) selects that layout, and any
#' other gives \code{"generic"}. The layouts read: iVar, FORMAT
#' \code{ALT_FREQ}, \code{ALT_DP} and \code{REF_DP}, with depth their
#' sum (INFO \code{DP} where they are missing); LoFreq, INFO \code{AF}
#' and \code{DP}, with counts derived from them; Freebayes, FORMAT
#' \code{AO}, \code{RO} and \code{DP} (INFO \code{DP} where FORMAT has
#' none), with frequency \code{AO / DP}; generic, the first of those
#' field names that the file carries.
#'
#' \strong{Several alternative alleles.} A record with several
#' alternative alleles is split into one site per allele with
#' \code{VariantAnnotation::expand()}. A per-allele value is split
#' correctly only when the header declares it \code{Number=A}, as the
#' VCF specification requires; \code{readVcf()} keeps just the first
#' value of a field declared otherwise. When such a record carries one
#' of the per-allele fields read here (INFO \code{AF}; FORMAT
#' \code{AO}, \code{AF}, \code{ALT_DP}, \code{ALT_FREQ},
#' \code{ALT_QUAL}) under another \code{Number}, the function stops
#' rather than give the second allele the first allele's value. Correct
#' the header, or split the records first (for example with
#' \code{bcftools norm -m-}). On a biallelic record a field declared
#' \code{Number=1} or \code{Number=.} is read as it is. A field declared
#' \code{Number=R} stops the import whatever the records, since it gives
#' the reference allele's value first and that value would be read as the
#' alternative allele's; declare it \code{Number=A}, with one value per
#' alternative allele.
#'
#' \strong{Sequence lengths.} Lengths are recorded in
#' \code{seqlengths(rowRanges())} from the VCF header's \code{##contig}
#' lines and from \code{genome}; two sources that disagree are an
#' error. Every sequence a header line or \code{genome} names is
#' recorded, including those without a call, since the genome length
#' sums over all of them. Functions that need the genome length read it
#' from there, so
#' \code{genome} is checked before anything is recorded: it is an error
#' when it names none of the sequences the calls lie on, or when a call
#' lies past the end of its sequence, since either way it is not the
#' reference the calls were made against. A sequence the calls lie on
#' that \code{genome} does not name is left without a length, with a
#' warning.
#'
#' \strong{The caller's own filter.} The \code{FILTER} column is kept
#' as the logical assay \code{callerPass}: \code{TRUE} where it reads
#' \code{PASS}, \code{FALSE} where it names a filter the record failed
#' (LoFreq's \code{sb_fdr} or \code{min_snvqual}, for instance), and
#' \code{NA} where it reads \code{.}, which says that no filter was
#' applied, and where the sample has no record. \code{PASS} is matched
#' exactly, in capitals, as the VCF specification writes it: any other
#' text, \code{pass} included, is taken as the name of a failed filter.
#' The names of the failed filters are not kept. \code{FILTER} belongs
#' to the record, so the alleles of a record with several alternative
#' alleles get the same value, as do the samples of a multi-sample VCF
#' object. The assay is a flag and changes no result: a record the
#' caller rejected is still imported as a call, \code{\link{flagISNV}}
#' judges it by its depth, frequency and read-count thresholds alone,
#' and every statistic counts it. \code{\link{flagCallerRejected}} sets
#' \code{qcPass} to \code{FALSE} for the rejected calls and records the
#' step in \code{qcLog}. To drop such records instead, read the file
#' with \code{readVcf()}, keep those whose \code{FILTER} is \code{PASS}
#' or \code{.}, write them to a file and import that:
#' \preformatted{
#' vcf <- VariantAnnotation::readVcf(path)
#' keep <- VariantAnnotation::filt(vcf) \%in\% c("PASS", ".")
#' passed <- tempfile(fileext = ".vcf")
#' VariantAnnotation::writeVcf(vcf[keep, ], passed)
#' whe <- readWithinHost(passed, colData, caller = "lofreq")
#' }
#' This keeps every argument of \code{readWithinHost()}. Converting the
#' subset directly, with \code{as(vcf[keep, ], "WithinHostExperiment")},
#' also works, but the caller is then taken from the \code{##source}
#' header line (the generic layout when it names none), the sample names
#' from the VCF, and no \code{genome} can be given.
#'
#' \strong{Strand counts.} Per-strand counts are imported only with
#' \code{strandCounts = TRUE}. They are taken from the first of these
#' that the file carries: FORMAT \code{ALT_RV} and \code{REF_RV} with
#' \code{ALT_DP} and \code{REF_DP} (an iVar-style VCF; not read with
#' \code{caller = "lofreq"}, whose layout has no FORMAT fields); INFO
#' \code{DP4} (LoFreq); INFO \code{SAF}, \code{SAR}, \code{SRF} and
#' \code{SRR} (Freebayes). They fill the assays \code{fwdAltCount} and
#' \code{revAltCount}, the reads with the alternative allele on each
#' strand, and \code{fwdTotalCount} and \code{revTotalCount}, the reads
#' on each strand with the reference allele or this alternative allele;
#' reads with any other allele are not in these totals. \code{DP4} gives
#' one set of counts for the record, so the alleles of a record with
#' several alternative alleles get \code{NA}. A warning is given when
#' no file carries any of these fields, and no strand assay is then
#' added. \code{as(vcf, "WithinHostExperiment")} does not import strand
#' counts.
#'
#' The default is \code{FALSE} because the strand-bias step of
#' \code{flagISNV()} runs whenever the assays \code{fwdAltCount} and
#' \code{revAltCount} are present, and flags a call whose alternative
#' reads differ between the strands by more than \code{maxStrandBias}
#' fold, 10 by default. Without the assays the step is skipped and leaves
#' no \code{qcLog} row, although \code{qcFilters()} records the filter's
#' \code{maxStrandBias}, and \code{\link{flagStrandBiasSCI}} stops for
#' want of the four assays. Assays added by hand, with
#' \code{assay(x, "fwdAltCount") <-} and so on, are used in the same way.
#'
#' \strong{Variant type.} The column \code{variantType} of
#' \code{rowRanges()} names what each row is, judged from its two alleles
#' alone: \code{"SNV"}, one base for one base; \code{"MNV"}, several
#' bases for as many; \code{"insertion"} and \code{"deletion"}, where one
#' allele is the other with bases added after it; \code{"complex"}, any
#' other pair of base strings; and \code{"other"}, an allele that is not
#' a base string, such as \code{*} or \code{<DEL>}. The alleles are not
#' normalised or left-aligned first. The column is a label and changes no
#' result: insertions and deletions are still imported as rows of width 1
#' at their \code{POS}, with \code{ref} and \code{alt} as the VCF writes
#' them (\code{CTA} and \code{C} for a deletion of two bases), pass
#' \code{flagISNV()} like any other call and enter the diversity
#' statistics. An iVar TSV read by \code{readWithinHostTable()} writes
#' the same deletion in its own notation, so the two routes give it the
#' same type but do not match it by allele. To keep substitutions of one
#' base only:
#' \preformatted{
#' rr <- SummarizedExperiment::rowRanges(whe)
#' whe <- whe[rr$variantType == "SNV", ]
#' }
#'
#' When technical replicates are not available, Roder et al. (2023,
#' \emph{mBio} 14:e01046-23) recommend using a combination of
#' multiple variant callers with stringent cutoffs to reduce false
#' positives. For such a consensus, import the files of each caller
#' into an object of its own and pass the objects, in a named list, to
#' \code{\link{consensusISNV}}. It keeps, sample by sample, the sites
#' that enough callers report with the same alternative allele at
#' frequencies that agree, and returns their mean frequency. Every call
#' counts, whatever its \code{qcPass} or \code{callerPass}, and read
#' counts, depths, \code{callerPass} and the QC history are not carried
#' over.
#'
#' @export
#' @examples
#' vcf <- system.file("extdata", "test_donor.vcf",
#'     package = "WithinHostExperiment")
#' whe <- readWithinHost(vcf,
#'     colData = S4Vectors::DataFrame(sample_id = "donor"),
#'     caller = "ivar")
#' whe
#'
#' ## The same file read into R first, then converted
#' v <- VariantAnnotation::readVcf(vcf)
#' as(v, "WithinHostExperiment")
#'
#' ## Only the records the caller passed (FILTER is PASS or ".")
#' keep <- VariantAnnotation::filt(v) %in% c("PASS", ".")
#' as(v[keep, ], "WithinHostExperiment")
#'
#' ## What the import keeps of the caller's verdict and of the alleles
#' table(SummarizedExperiment::assay(whe, "callerPass"), useNA = "ifany")
#' table(SummarizedExperiment::rowRanges(whe)$variantType)
#'
#' ## A LoFreq file with its strand counts (INFO DP4)
#' lofreq <- system.file("extdata", "test_donor_lofreq.vcf",
#'     package = "WithinHostExperiment")
#' whe_s <- readWithinHost(lofreq,
#'     colData = S4Vectors::DataFrame(sample_id = "donor"),
#'     caller = "lofreq", strandCounts = TRUE)
#' SummarizedExperiment::assayNames(whe_s)
readWithinHost <- function(vcfFiles, colData, caller = "auto",
                           genome = NULL, strandCounts = FALSE) {
    ## ---- Validate inputs ----
    if (!is.character(vcfFiles) || length(vcfFiles) < 1L)
        stop("'vcfFiles' must be a non-empty character vector.")
    missing_f <- vcfFiles[!file.exists(vcfFiles)]
    if (length(missing_f) > 0L) {
        stop("VCF file(s) not found: ", paste(missing_f, collapse = ", "))
    }

    if (is.data.frame(colData) && !is(colData, "DataFrame")) {
        colData <- DataFrame(colData)
    }
    if (!is(colData, "DataFrame"))
        stop("'colData' must be a DataFrame (S4Vectors::DataFrame).")

    if (!"sample_id" %in% colnames(colData)) {
        stop("'colData' must contain a 'sample_id' column. ",
             "Found columns: ",
             paste(colnames(colData), collapse = ", "))
    }
    if (nrow(colData) != length(vcfFiles)) {
        stop("Length of 'vcfFiles' (", length(vcfFiles),
             ") must match nrow(colData) (", nrow(colData), ")")
    }
    if (is.character(genome))
        stop("'genome' must be a DNAStringSet, not a file path. Read the ",
             "FASTA file first, for example genome <- ",
             "Biostrings::readDNAStringSet(\"", genome[1L], "\").",
             call. = FALSE)
    if (!is.null(genome) && !is(genome, "DNAStringSet"))
        stop("'genome' must be a DNAStringSet or NULL.")
    .checkStrandCountsArg(strandCounts)

    valid_callers <- c("ivar", "lofreq", "freebayes", "auto", "generic")
    caller <- match.arg(caller, valid_callers)

    ## ---- Read each VCF ----
    vcfs <- lapply(vcfFiles, function(f) readVcf(f))
    n_samp <- vapply(vcfs, function(v) length(samples(header(v))),
                     integer(1))
    if (any(n_samp > 1L))
        stop("readWithinHost() reads one sample per file, but ",
             paste0(basename(vcfFiles[n_samp > 1L]), " holds ",
                    n_samp[n_samp > 1L], " samples", collapse = "; "),
             ". Read a multi-sample file with VariantAnnotation::readVcf() ",
             "and convert it with as(vcf, \"WithinHostExperiment\").",
             call. = FALSE)

    if (caller == "auto") {
        caller <- .detectCaller(header(vcfs[[1L]]))
        message("Auto-detected caller: ", caller)
    }

    parsed <- lapply(seq_along(vcfs), function(i) {
        .checkPerAlleleNumbers(vcfs[[i]], basename(vcfFiles[i]),
                               strand = strandCounts)
        .parseVcfObject(vcfs[[i]], caller, strand = strandCounts)[[1L]]
    })
    if (strandCounts)
        parsed <- .dropEmptyStrandCounts(parsed, paste(
            "FORMAT ALT_RV and REF_RV, INFO DP4, or INFO SAF, SAR, SRF",
            "and SRR"))
    lens <- .combineSeqlengths(lapply(vcfs, seqlengths))
    whe <- .mergeToWHE(parsed, colData, callerName = caller,
                       seqlengths = lens)
    if (!is.null(genome)) {
        genome <- .prepareReference(genome)
        .checkGenome(rowRanges(whe), genome)
        SummarizedExperiment::rowRanges(whe) <-
            .fillSeqlengths(rowRanges(whe), genome)
    }
    whe
}

## Stop when 'genome' names none of the sequences the calls lie on, or
## when a call lies past the end of its sequence: either way it is not
## the reference the calls were made against, and recording its lengths
## would give every per-site statistic a wrong denominator. A sequence
## it does not name is left without a length, with a warning.
.checkGenome <- function(rr, genome) {
    v <- seqlevelsInUse(rr)
    if (length(v) == 0L) return(invisible(TRUE))
    g <- names(genome)
    if (length(intersect(v, g)) == 0L)
        stop("'genome' names none of the sequences the calls lie on, so ",
             "no length could be recorded.\n",
             "  variant seqlevels: ", paste(v, collapse = ", "), "\n",
             "  'genome' sequences: ", paste(g, collapse = ", "), "\n",
             "Rename one of them to match, for example with ",
             "GenomeInfoDb::renameSeqlevels().", call. = FALSE)
    unnamed <- setdiff(v, g)
    if (length(unnamed))
        warning("'genome' has no sequence named ",
                paste(unnamed, collapse = ", "),
                "; no length is recorded for it.", call. = FALSE)
    chrom <- as.character(seqnames(rr))
    len <- width(genome)[match(chrom, g)]
    beyond <- !is.na(len) & end(rr) > len
    if (any(beyond)) {
        k <- which(beyond)[1L]
        stop(sum(beyond), " call(s) lie past the end of their 'genome' ",
             "sequence, the first at ", chrom[k], ":", start(rr)[k],
             " on a sequence of ", len[k], " bases, so 'genome' is not ",
             "the reference the calls were made against.", call. = FALSE)
    }
    invisible(TRUE)
}


# ============================================================
# Internal: caller detection
# ============================================================

## The header's metadata lines, names and values, as one string: the
## ##source line normally names the caller. Takes a VCFHeader or a path.
#' @keywords internal
.detectCaller <- function(hdr) {
    if (is.character(hdr)) hdr <- VariantAnnotation::scanVcfHeader(hdr)
    m <- VariantAnnotation::meta(hdr)
    fields <- unlist(lapply(m, function(d)
        c(rownames(d), unlist(lapply(as.list(d), as.character)))),
        use.names = FALSE)
    text <- paste(c(names(m), fields), collapse = "\n")
    if (grepl("iVar", text, ignore.case = TRUE)) return("ivar")
    if (grepl("lofreq", text, ignore.case = TRUE)) return("lofreq")
    if (grepl("freebayes", text, ignore.case = TRUE)) return("freebayes")
    "generic"
}


# ============================================================
# Internal: reading values from a VCF object
# ============================================================

.PER_ALLELE_INFO <- "AF"
.PER_ALLELE_FORMAT <- c("AO", "AF", "ALT_DP", "ALT_FREQ", "ALT_QUAL")
## read as well when strand counts are imported
.PER_ALLELE_STRAND_INFO <- c("SAF", "SAR")
.PER_ALLELE_STRAND_FORMAT <- "ALT_RV"
.STRAND_ASSAYS <- c("fwdAltCount", "revAltCount",
                    "fwdTotalCount", "revTotalCount")

## Only a per-allele field declared Number=A is read correctly. A
## Number=R field holds the reference allele's value first, and that is
## the value read, so it is refused on any record. readVcf() keeps only
## the first value of a field declared otherwise, which is harmless on a
## biallelic record but would give every allele of a multi-allelic record
## the first allele's value. Stop instead.
#' @keywords internal
.checkPerAlleleNumbers <- function(vcf, label = "the VCF",
                                   strand = FALSE) {
    hdr <- header(vcf)
    num <- function(d, ids) {
        ids <- intersect(ids, rownames(d))
        stats::setNames(as.character(d[ids, "Number"]), ids)
    }
    info_ids <- c(.PER_ALLELE_INFO, if (strand) .PER_ALLELE_STRAND_INFO)
    geno_ids <- c(.PER_ALLELE_FORMAT,
                  if (strand) .PER_ALLELE_STRAND_FORMAT)
    declared <- c(num(info(hdr), info_ids), num(geno(hdr), geno_ids))
    with_ref <- names(declared)[declared == "R"]
    if (length(with_ref))
        stop(label, " declares ", paste(with_ref, collapse = ", "),
             " as Number=R in its header, which gives the reference ",
             "allele's value before those of the alternative alleles, so ",
             "the reference value would be read as the alternative ",
             "allele's. Declare each such field Number=A, with one value ",
             "per alternative allele.", call. = FALSE)
    multi <- lengths(alt(vcf)) > 1L
    if (!any(multi)) return(invisible(TRUE))
    bad <- declared[declared != "A"]
    if (length(bad))
        stop(label, " has ", sum(multi), " record(s) with several ",
             "alternative alleles, but its header declares ",
             paste0(names(bad), " as Number=", bad, collapse = ", "),
             " rather than Number=A, so the value of each allele cannot ",
             "be read. Correct the header, or split the records first, ",
             "for example with 'bcftools norm -m-'.", call. = FALSE)
    invisible(TRUE)
}

## One value per site from an INFO column, or NA when absent.
#' @keywords internal
.infoValue <- function(e, tag, n) {
    d <- info(e)
    if (!tag %in% colnames(d)) return(rep(NA_real_, n))
    v <- d[[tag]]
    if (is(v, "List") || is.list(v))
        v <- vapply(as.list(v), function(z)
            if (length(z)) as.numeric(z[[1L]]) else NA_real_, numeric(1))
    as.numeric(v)
}

## One value per site for sample j from a FORMAT field, or NA when absent.
#' @keywords internal
.genoValue <- function(e, field, j, n) {
    g <- geno(e)
    if (!field %in% names(g)) return(rep(NA_real_, n))
    m <- g[[field]]
    v <- if (length(dim(m)) == 3L) m[, j, 1L] else m[, j]
    if (is.list(v))
        v <- vapply(v, function(z)
            if (length(z)) as.character(z[[1L]]) else NA_character_,
            character(1))
    if (is.numeric(v)) return(as.numeric(v))
    ## a missing value is "." in a VCF; anything else that is not a
    ## number is NA as well
    v <- as.character(v)
    number <- "^[-+]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?$"
    numeric_text <- grepl(number, v)
    out <- rep(NA_real_, length(v))
    out[numeric_text] <- as.numeric(v[numeric_text])
    out
}

## 'strandCounts' is TRUE or FALSE
.checkStrandCountsArg <- function(strandCounts) {
    if (!isTRUE(strandCounts) && !isFALSE(strandCounts))
        stop("'strandCounts' must be TRUE or FALSE.", call. = FALSE)
    invisible(TRUE)
}

## The caller's verdict from FILTER text: TRUE for PASS, NA where no
## filter was applied ("." or nothing), FALSE for a failed filter.
#' @keywords internal
.callerPassFromFilter <- function(txt) {
    txt <- as.character(txt)
    out <- txt == "PASS"
    out[is.na(txt) | txt %in% c(".", "")] <- NA
    out
}

## What a row is, from its two alleles alone. A VCF pads an insertion or
## deletion with the base before it; an iVar table writes +TTG and -T.
#' @keywords internal
.variantType <- function(ref, alt) {
    ref <- toupper(as.character(ref))
    alt <- toupper(as.character(alt))
    known <- !is.na(ref) & !is.na(alt)
    bases <- "^[ACGTUNRYSWKMBDHV]+$"
    plain <- known & grepl(bases, ref) & grepl(bases, alt)
    n_ref <- nchar(ref)
    n_alt <- nchar(alt)
    out <- rep(NA_character_, length(ref))
    out[known] <- "other"
    out[plain] <- "complex"
    out[plain & n_ref == 1L & n_alt == 1L] <- "SNV"
    out[plain & n_ref == n_alt & n_ref > 1L] <- "MNV"
    out[plain & n_ref < n_alt & startsWith(alt, ref)] <- "insertion"
    out[plain & n_ref > n_alt & startsWith(ref, alt)] <- "deletion"
    out[known & grepl("^[+][ACGTUNRYSWKMBDHV]+$", alt)] <- "insertion"
    out[known & grepl("^-[ACGTUNRYSWKMBDHV]+$", alt)] <- "deletion"
    out
}

## The four strand assays of a site from the reads on the reverse strand
## and the reads on both: forward is the difference. A site where the
## reverse count exceeds the count on both strands gets NA.
#' @keywords internal
.strandFromReverse <- function(alt_dp, ref_dp, alt_rv, ref_rv) {
    out <- list(fwdAltCount = alt_dp - alt_rv, revAltCount = alt_rv,
                fwdTotalCount = (alt_dp - alt_rv) + (ref_dp - ref_rv),
                revTotalCount = alt_rv + ref_rv)
    bad <- (!is.na(alt_dp - alt_rv) & alt_dp < alt_rv) |
        (!is.na(ref_dp - ref_rv) & ref_dp < ref_rv)
    lapply(out, function(v) {
        v[bad] <- NA
        as.integer(v)
    })
}

## The four strand assays from INFO: DP4 (reference forward and reverse,
## alternative forward and reverse; one set per record, so NA at
## 'multi', the rows of a record with several alternative alleles), or
## SAF, SAR, SRF and SRR. NULL when the VCF carries neither.
#' @keywords internal
.strandFromInfo <- function(e, n, multi) {
    d <- info(e)
    as_int <- function(v) as.integer(round(v))
    if ("DP4" %in% colnames(d)) {
        v <- as.list(d[["DP4"]])
        m <- matrix(NA_integer_, nrow = n, ncol = 4L)
        ok <- lengths(v) == 4L & !multi
        if (any(ok))
            m[ok, ] <- do.call(rbind, lapply(v[ok], as.integer))
        return(list(fwdAltCount = m[, 3L], revAltCount = m[, 4L],
                    fwdTotalCount = m[, 1L] + m[, 3L],
                    revTotalCount = m[, 2L] + m[, 4L]))
    }
    if (all(c("SAF", "SAR", "SRF", "SRR") %in% colnames(d))) {
        saf <- as_int(.infoValue(e, "SAF", n))
        sar <- as_int(.infoValue(e, "SAR", n))
        return(list(fwdAltCount = saf, revAltCount = sar,
                    fwdTotalCount = saf + as_int(.infoValue(e, "SRF", n)),
                    revTotalCount = sar + as_int(.infoValue(e, "SRR", n))))
    }
    NULL
}

## When strand counts were asked for and no file gave any, say so and
## add no strand assay.
#' @keywords internal
.dropEmptyStrandCounts <- function(parsed, fields) {
    has <- vapply(parsed, function(p) any(vapply(.STRAND_ASSAYS,
        function(a) any(!is.na(p[[a]])), logical(1))), logical(1))
    if (any(has)) return(parsed)
    warning("'strandCounts' is TRUE, but no file carries strand counts (",
            fields, "), so no strand assay was added.", call. = FALSE)
    lapply(parsed, function(p) p[setdiff(names(p), .STRAND_ASSAYS)])
}

## Per-sample site tables in the layout .mergeToWHE() takes: one element
## per sample, or one element for a VCF without FORMAT columns.
#' @keywords internal
.parseVcfObject <- function(vcf, caller, strand = FALSE) {
    e <- expand(vcf)
    n <- nrow(e)
    rr <- SummarizedExperiment::rowRanges(e)
    fixed <- S4Vectors::mcols(rr)
    filter_text <- if ("FILTER" %in% colnames(fixed))
        as.character(fixed$FILTER) else rep(NA_character_, n)
    sites <- list(
        chrom = as.character(seqnames(rr)),
        pos   = as.integer(start(rr)),
        ref   = as.character(ref(e)),
        alt   = as.character(alt(e)),
        callerPass = .callerPassFromFilter(filter_text))
    ## the rows that come from a record with several alternative alleles
    n_alt <- lengths(alt(vcf))
    multi <- if (sum(n_alt) == n) rep(n_alt > 1L, n_alt) else logical(n)
    info_strand <- if (strand) .strandFromInfo(e, n, multi)
    as_int <- function(v) as.integer(round(v))
    info_dp <- as_int(.infoValue(e, "DP", n))
    info_only <- function() {
        alt_freq <- .infoValue(e, "AF", n)
        total_dp <- info_dp
        alt_dp <- as_int(total_dp * alt_freq)
        list(altFreq = alt_freq, totalDepth = total_dp,
             refCount = total_dp - alt_dp, altCount = alt_dp)
    }
    n_samples <- length(samples(header(vcf)))
    if (caller == "lofreq" || n_samples == 0L)
        return(list(c(sites, info_only(), info_strand)))

    lapply(seq_len(n_samples), function(j) {
        fmt <- function(field) .genoValue(e, field, j, n)
        format_strand <- function() {
            if (!strand) return(NULL)
            if (!all(c("ALT_RV", "REF_RV") %in% names(geno(e))))
                return(info_strand)
            .strandFromReverse(as_int(first_of(c("ALT_DP", "AO"))),
                               as_int(first_of(c("REF_DP", "RO"))),
                               as_int(fmt("ALT_RV")), as_int(fmt("REF_RV")))
        }
        first_of <- function(fields) {
            for (f in fields) {
                v <- fmt(f)
                if (!all(is.na(v))) return(v)
            }
            rep(NA_real_, n)
        }
        vals <- if (caller == "ivar") {
            alt_dp <- as_int(fmt("ALT_DP"))
            ref_dp <- as_int(fmt("REF_DP"))
            total <- alt_dp + ref_dp
            list(altFreq = fmt("ALT_FREQ"),
                 totalDepth = ifelse(is.na(total), info_dp, total),
                 refCount = ref_dp, altCount = alt_dp)
        } else if (caller == "freebayes") {
            alt_dp <- as_int(fmt("AO"))
            ref_dp <- as_int(fmt("RO"))
            total <- as_int(fmt("DP"))
            if (all(is.na(total))) total <- info_dp
            list(altFreq = ifelse(!is.na(alt_dp) & !is.na(total) & total > 0L,
                                  alt_dp / total, NA_real_),
                 totalDepth = total, refCount = ref_dp, altCount = alt_dp)
        } else {
            alt_dp <- as_int(first_of(c("ALT_DP", "AO")))
            ref_dp <- as_int(first_of(c("REF_DP", "RO")))
            total <- as_int(fmt("DP"))
            if (all(is.na(total)))
                total <- ifelse(!is.na(alt_dp) & !is.na(ref_dp),
                                alt_dp + ref_dp, info_dp)
            list(altFreq = first_of(c("ALT_FREQ", "AF")),
                 totalDepth = total, refCount = ref_dp, altCount = alt_dp)
        }
        c(sites, vals, format_strand())
    })
}

## Merge named sequence lengths from several sources; NA means unknown,
## and two known lengths that differ are an error.
#' @keywords internal
.combineSeqlengths <- function(lens_list) {
    out <- integer()
    for (l in lens_list) {
        for (nm in names(l)) {
            v <- l[[nm]]
            if (is.na(v)) {
                if (!nm %in% names(out)) out[nm] <- NA_integer_
            } else if (!nm %in% names(out) || is.na(out[[nm]])) {
                out[nm] <- as.integer(v)
            } else if (out[[nm]] != v) {
                stop("The VCF headers give different lengths for ", nm,
                     ": ", out[[nm]], " and ", v, ".", call. = FALSE)
            }
        }
    }
    out
}


# ============================================================
# VCF object -> WithinHostExperiment coercion
# ============================================================

setAs("VCF", "WithinHostExperiment", function(from) {
    caller <- .detectCaller(header(from))
    .checkPerAlleleNumbers(from)
    parsed <- .parseVcfObject(from, caller)
    ids <- samples(header(from))
    if (!length(ids)) ids <- "sample1"
    .mergeToWHE(parsed, DataFrame(sample_id = ids), callerName = caller,
                seqlengths = .combineSeqlengths(list(seqlengths(from))))
})


# ============================================================
# Internal: merge multiple samples -> WithinHostExperiment
# ============================================================

#' @keywords internal
.mergeToWHE <- function(parsed_list, colData, callerName, metadata = list(),
                        seqlengths = NULL) {
    sample_ids <- as.character(colData$sample_id)
    n_samples  <- length(parsed_list)

    ## 1. Collect all unique positions across samples
    all_positions <- unique(do.call(rbind, lapply(parsed_list, function(p) {
        if (length(p$chrom) == 0L) {
            return(data.frame(chrom = character(), pos = integer(),
                              ref = character(), alt = character(),
                              stringsAsFactors = FALSE))
        }
        data.frame(chrom = p$chrom, pos = p$pos, ref = p$ref, alt = p$alt,
                   stringsAsFactors = FALSE)
    })))

    ## What some readers keep besides: the caller's own verdict, and the
    ## reads on each strand. An assay is added when a sample carries it,
    ## whether or not it has a record.
    blank <- .optionalAssays()
    carried <- vapply(names(blank), function(nm) any(vapply(parsed_list,
        function(p) !is.null(p[[nm]]), logical(1))), logical(1))

    if (nrow(all_positions) == 0L) {
        ## No variants found - return empty WHE, with the assays and the
        ## rowRanges columns that an import with records has, of the
        ## same types and in the same order
        gr <- GRanges()
        S4Vectors::mcols(gr)$ref <- character(0)
        S4Vectors::mcols(gr)$alt <- character(0)
        S4Vectors::mcols(gr)$variantType <- character(0)
        empty_num <- matrix(numeric(0), nrow = 0, ncol = n_samples,
                            dimnames = list(NULL, sample_ids))
        empty_int <- matrix(integer(0), nrow = 0, ncol = n_samples,
                            dimnames = list(NULL, sample_ids))
        empty_extra <- lapply(blank[carried], function(na) matrix(na,
            nrow = 0L, ncol = n_samples, dimnames = list(NULL, sample_ids)))
        return(.makeWHE(
            rowRanges = gr,
            assays = c(list(altFreq = empty_num, totalDepth = empty_int,
                            refCount = empty_int, altCount = empty_int),
                       empty_extra),
            colData = colData, callerName = callerName, metadata = metadata
        ))
    }

    ## Sort by chrom + pos
    all_positions <- all_positions[order(all_positions$chrom,
                                        all_positions$pos), ]
    ## Remove exact duplicates (same chrom+pos+ref+alt)
    dup_key <- paste(all_positions$chrom, all_positions$pos,
                     all_positions$ref, all_positions$alt, sep = ":")
    all_positions <- all_positions[!duplicated(dup_key), ]
    n_sites <- nrow(all_positions)

    ## 2. Build GRanges
    gr <- GRanges(
        seqnames = all_positions$chrom,
        ranges   = IRanges(all_positions$pos, width = 1L)
    )
    S4Vectors::mcols(gr)$ref <- all_positions$ref
    S4Vectors::mcols(gr)$alt <- all_positions$alt
    S4Vectors::mcols(gr)$variantType <- .variantType(all_positions$ref,
                                                     all_positions$alt)
    if (length(seqlengths)) {
        ## every sequence a header records, with a call or without one:
        ## the genome length that per-site statistics divide by sums over
        ## all of them
        GenomeInfoDb::seqlevels(gr) <- union(seqlevels(gr), names(seqlengths))
        known <- seqlengths[!is.na(seqlengths)]
        lens <- seqlengths(gr)
        lens[names(known)] <- known
        seqlengths(gr) <- lens
    }

    ## 3. Build assay matrices
    freq_mat  <- matrix(NA_real_, nrow = n_sites, ncol = n_samples,
                        dimnames = list(NULL, sample_ids))
    depth_mat <- matrix(NA_integer_, nrow = n_sites, ncol = n_samples,
                        dimnames = list(NULL, sample_ids))
    ref_mat   <- matrix(NA_integer_, nrow = n_sites, ncol = n_samples,
                        dimnames = list(NULL, sample_ids))
    alt_mat   <- matrix(NA_integer_, nrow = n_sites, ncol = n_samples,
                        dimnames = list(NULL, sample_ids))

    extra <- lapply(blank[carried], function(na) matrix(na,
        nrow = n_sites, ncol = n_samples,
        dimnames = list(NULL, sample_ids)))

    master_key <- paste(all_positions$chrom, all_positions$pos,
                        all_positions$ref, all_positions$alt, sep = ":")

    for (i in seq_len(n_samples)) {
        p <- parsed_list[[i]]
        if (length(p$chrom) == 0L) next
        sample_key <- paste(p$chrom, p$pos, p$ref, p$alt, sep = ":")
        idx   <- match(sample_key, master_key)
        valid <- !is.na(idx)
        freq_mat[idx[valid], i]  <- p$altFreq[valid]
        depth_mat[idx[valid], i] <- p$totalDepth[valid]
        ref_mat[idx[valid], i]   <- p$refCount[valid]
        alt_mat[idx[valid], i]   <- p$altCount[valid]
        for (nm in intersect(names(extra), names(p)))
            extra[[nm]][idx[valid], i] <- p[[nm]][valid]
    }

    ## 4. Construct WHE
    .makeWHE(
        rowRanges = gr,
        assays = c(list(altFreq    = freq_mat,
                        totalDepth = depth_mat,
                        refCount   = ref_mat,
                        altCount   = alt_mat), extra),
        colData    = colData,
        callerName = callerName,
        metadata   = metadata
    )
}
