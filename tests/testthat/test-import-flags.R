# tests/testthat/test-import-flags.R
# What the import functions keep of the caller's own quality information:
# its verdict (VCF FILTER, iVar PASS), the variant type, and the strand
# counts when asked. None of it drops a variant or changes a result
# unless the user asks.

library(S4Vectors)
library(SummarizedExperiment)

flag_file <- function(lines, ext = ".vcf") {
    f <- tempfile(fileext = ext)
    writeLines(lines, f)
    f
}

lofreq_lines <- c("##fileformat=VCFv4.2", "##source=lofreq call",
    "##contig=<ID=seg,length=1000>",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">",
    "##INFO=<ID=DP4,Number=4,Type=Integer,Description=\"DP4\">",
    "##FILTER=<ID=sb_fdr,Description=\"Strand bias\">",
    "##FILTER=<ID=min_dp,Description=\"Depth\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "seg\t45\t.\tC\tT\t255\tPASS\tDP=1500;AF=0.35;DP4=488,487,262,263",
    "seg\t198\t.\tA\tG\t255\tsb_fdr\tDP=2200;AF=0.22;DP4=858,858,484,0",
    "seg\t300\t.\tA\tAGT\t255\t.\tDP=1000;AF=0.1;DP4=450,450,50,50",
    "seg\t400\t.\tCTA\tC\t255\tmin_dp;sb_fdr\tDP=1000;AF=0.1;DP4=450,450,50,50")

read_lofreq <- function(lines = lofreq_lines, ...) {
    readWithinHost(flag_file(lines), colData = DataFrame(sample_id = "d"),
                   caller = "lofreq", ...)
}

ivar_header <- paste("REGION", "POS", "REF", "ALT", "REF_DP", "ALT_DP",
                     "ALT_FREQ", "TOTAL_DP", "PVAL", "PASS", "REF_RV",
                     "ALT_RV", sep = "\t")
ivar_lines <- c(ivar_header,
    paste("seg", 100, "A", "G", 900, 100, 0.1, 1000, 0.001, "TRUE",
          450, 40, sep = "\t"),
    paste("seg", 200, "C", "T", 960, 40, 0.04, 1000, 0.2, "FALSE",
          480, 0, sep = "\t"),
    paste("seg", 300, "A", "+TTG", 900, 100, 0.1, 1000, 0.001, "TRUE",
          450, 50, sep = "\t"),
    paste("seg", 400, "AT", "-T", 900, 100, 0.1, 1000, 0.001, "TRUE",
          450, 50, sep = "\t"))

# ---- the caller's verdict --------------------------------------------

test_that("FILTER is kept as callerPass and drops no record (was: not read)", {
    whe <- read_lofreq()
    expect_identical(nrow(whe), 4L)
    verdict <- assay(whe, "callerPass")
    expect_true(is.logical(verdict))
    expect_identical(colnames(verdict), "d")
    ## PASS, a failed filter, "." (no filter applied), two failed filters
    expect_identical(unname(verdict[, 1]), c(TRUE, FALSE, NA, FALSE))
})

test_that("the kept verdict and type change no assay and no QC result", {
    whe <- read_lofreq()
    expect_identical(assayNames(whe), c("altFreq", "totalDepth", "refCount",
                                        "altCount", "callerPass", "qcPass"))
    expect_equal(unname(assay(whe, "altFreq")[, 1]), c(0.35, 0.22, 0.1, 0.1))
    expect_identical(unname(assay(whe, "totalDepth")[, 1]),
                     c(1500L, 2200L, 1000L, 1000L))
    expect_identical(unname(assay(whe, "altCount")[, 1]),
                     c(525L, 484L, 100L, 100L))
    ## the rejected records still pass flagISNV(), and no strand step runs
    flagged <- flagISNV(whe)
    expect_true(all(assay(flagged, "qcPass")))
    expect_false("strand_bias_filter" %in% qcLog(flagged)$step)
    expect_false("caller_filter" %in% qcLog(flagged)$step)
    ## and the diversity of the sample is that of the same calls without
    ## the kept verdict
    bare <- whe
    assays(bare)$callerPass <- NULL
    rowRanges(bare)$variantType <- NULL
    expect_false("callerPass" %in% assayNames(bare))
    expect_identical(calcDiversity(flagged), calcDiversity(flagISNV(bare)))
})

test_that("as(vcf) keeps FILTER for every sample (was: not read)", {
    f <- flag_file(c("##fileformat=VCFv4.2", "##source=freeBayes v1.3.6",
        "##FILTER=<ID=q10,Description=\"Quality\">",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">",
        "##FORMAT=<ID=RO,Number=1,Type=Integer,Description=\"RO\">",
        "##FORMAT=<ID=AO,Number=A,Type=Integer,Description=\"AO\">",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb",
        "seg\t10\t.\tA\tG\t50\tPASS\t.\tDP:RO:AO\t100:90:10\t200:150:50",
        "seg\t20\t.\tC\tT\t5\tq10\t.\tDP:RO:AO\t100:80:20\t200:190:10"))
    whe <- as(VariantAnnotation::readVcf(f), "WithinHostExperiment")
    verdict <- assay(whe, "callerPass")
    expect_identical(colnames(verdict), c("a", "b"))
    expect_identical(unname(verdict[, "a"]), c(TRUE, FALSE))
    expect_identical(unname(verdict[, "b"]), c(TRUE, FALSE))
    expect_false("fwdAltCount" %in% assayNames(whe))
})

test_that("iVar's PASS is kept as callerPass (was: not read)", {
    whe <- readWithinHostTable(flag_file(ivar_lines, ".tsv"),
                               format = "ivar")
    expect_identical(nrow(whe), 4L)
    expect_identical(unname(assay(whe, "callerPass")[, 1]),
                     c(TRUE, FALSE, TRUE, TRUE))
    ## still calls that pass QC, with no strand step
    flagged <- flagISNV(whe)
    expect_true(all(assay(flagged, "qcPass")))
    expect_false("strand_bias_filter" %in% qcLog(flagged)$step)
    expect_false(any(c("fwdAltCount", "revAltCount") %in% assayNames(whe)))
})

test_that("a PASS value that is not TRUE or FALSE is NA; lower case is read", {
    lines <- ivar_lines
    lines[2] <- sub("\tTRUE\t", "\ttrue\t", lines[2], fixed = TRUE)
    lines[4] <- sub("\tTRUE\t", "\tNA\t", lines[4], fixed = TRUE)
    whe <- readWithinHostTable(flag_file(lines, ".tsv"), format = "ivar")
    expect_identical(unname(assay(whe, "callerPass")[, 1]),
                     c(TRUE, FALSE, NA, TRUE))
})

test_that("PASS is read in any letter case; T and F are no verdict", {
    lines <- ivar_lines
    lines[2] <- sub("\tTRUE\t", "\tTrue\t", lines[2], fixed = TRUE)
    lines[3] <- sub("\tFALSE\t", "\tfalse\t", lines[3], fixed = TRUE)
    lines[4] <- sub("\tTRUE\t", "\tT\t", lines[4], fixed = TRUE)
    lines[5] <- sub("\tTRUE\t", "\tF\t", lines[5], fixed = TRUE)
    whe <- readWithinHostTable(flag_file(lines, ".tsv"), format = "ivar")
    expect_identical(unname(assay(whe, "callerPass")[, 1]),
                     c(TRUE, FALSE, NA, NA))
    ## a column that holds T alone is text too, not TRUE
    only_t <- sub("\t(TRUE|FALSE)\t", "\tT\t", ivar_lines)
    whe <- readWithinHostTable(flag_file(only_t, ".tsv"), format = "ivar")
    expect_true(all(is.na(assay(whe, "callerPass"))))
})

test_that("no PASS column adds no callerPass assay; a mixed set fills NA", {
    no_pass <- c(paste("REGION", "POS", "REF", "ALT", "REF_DP", "ALT_DP",
                       "ALT_FREQ", "TOTAL_DP", sep = "\t"),
                 paste("seg", 100, "A", "G", 900, 100, 0.1, 1000, sep = "\t"))
    a <- flag_file(no_pass, ".tsv")
    whe <- readWithinHostTable(a, format = "ivar")
    expect_identical(assayNames(whe), c("altFreq", "totalDepth", "refCount",
                                        "altCount", "qcPass"))
    both <- readWithinHostTable(c(a, flag_file(ivar_lines, ".tsv")),
        format = "ivar", colData = DataFrame(sample_id = c("a", "b")))
    verdict <- assay(both, "callerPass")
    expect_true(all(is.na(verdict[, "a"])))
    expect_identical(unname(verdict[, "b"]), c(TRUE, FALSE, TRUE, TRUE))
    ## the generic layout has no verdict
    csv <- system.file("extdata", "test_generic.csv",
                       package = "WithinHostExperiment")
    expect_false("callerPass" %in% assayNames(
        readWithinHostTable(csv, format = "generic")))
})

# ---- flagCallerRejected() ---------------------------------------------

test_that("flagCallerRejected() flags rejected calls, logs it, drops no row", {
    whe <- read_lofreq()
    out <- flagCallerRejected(whe)
    expect_identical(dim(out), dim(whe))
    ## only a verdict of FALSE is flagged; NA (FILTER ".") is left alone
    expect_identical(unname(assay(out, "qcPass")[, 1]),
                     c(TRUE, FALSE, TRUE, FALSE))
    log <- qcLog(out)
    expect_identical(nrow(log), 1L)
    expect_identical(log$step, "caller_filter")
    expect_identical(log$parameter, "callerPass")
    expect_identical(log$value, "TRUE")
    expect_identical(log$n_flagged, 2L)
    expect_identical(log$n_passed, 2L)
    ## the same through the iVar table
    tab <- flagCallerRejected(readWithinHostTable(
        flag_file(ivar_lines, ".tsv"), format = "ivar"))
    expect_identical(unname(assay(tab, "qcPass")[, 1]),
                     c(TRUE, FALSE, TRUE, TRUE))
    expect_identical(qcLog(tab)$n_flagged, 1L)
})

test_that("flagCallerRejected() counts only the calls it is first to flag", {
    ## minDepth 1200 fails the rejected call at depth 1000 (row 4) first
    whe <- flagISNV(read_lofreq(), ISNVFilter(minDepth = 1200L))
    expect_identical(unname(assay(whe, "qcPass")[, 1]),
                     c(TRUE, TRUE, FALSE, FALSE))
    out <- flagCallerRejected(whe)
    expect_identical(unname(assay(out, "qcPass")[, 1]),
                     c(TRUE, FALSE, FALSE, FALSE))
    log <- qcLog(out)
    expect_identical(log$n_flagged[log$step == "caller_filter"], 1L)
    expect_identical(log$n_passed[log$step == "caller_filter"], 1L)
})

test_that("flagCallerRejected() with nothing rejected logs a step of 0", {
    lines <- sub("\tsb_fdr\t|\tmin_dp;sb_fdr\t", "\t.\t", lofreq_lines)
    out <- flagCallerRejected(read_lofreq(lines))
    expect_true(all(assay(out, "qcPass")))
    expect_identical(qcLog(out)$n_flagged, 0L)
})

test_that("flagCallerRejected() refuses an object without a verdict", {
    data(example_whe, package = "WithinHostExperiment")
    expect_error(flagCallerRejected(example_whe), "callerPass")
    expect_error(flagCallerRejected(data.frame()), "WithinHostExperiment")
    whe <- read_lofreq()
    assay(whe, "callerPass") <- matrix(1L, nrow = 4, ncol = 1,
                                       dimnames = list(NULL, "d"))
    expect_error(flagCallerRejected(whe), "logical")
})

test_that("a caller-rejected call is no contamination source once flagged", {
    src <- c(ivar_header, paste("seg", 100, "A", "G", 10, 990, 0.99, 1000,
                                0.001, "FALSE", 5, 495, sep = "\t"))
    snk <- c(ivar_header, paste("seg", 100, "A", "G", 980, 20, 0.02, 1000,
                                0.001, "TRUE", 490, 10, sep = "\t"))
    whe <- flagISNV(readWithinHostTable(
        c(flag_file(src, ".tsv"), flag_file(snk, ".tsv")), format = "ivar",
        colData = DataFrame(sample_id = c("A", "B"))))
    ## the source call failed QC for its high frequency alone, so it counts
    before <- detectCrossContamination(whe)
    expect_identical(nrow(before), 1L)
    expect_identical(before$source_sample, "A")
    ## after the caller's verdict is applied it failed for that as well
    after <- detectCrossContamination(flagCallerRejected(whe))
    expect_identical(nrow(after), 0L)
})

# ---- variant type -----------------------------------------------------

test_that("variantType labels each row from its alleles (was: no column)", {
    expect_identical(rowRanges(read_lofreq())$variantType,
                     c("SNV", "SNV", "insertion", "deletion"))
    tab <- readWithinHostTable(flag_file(ivar_lines, ".tsv"),
                               format = "ivar")
    expect_identical(rowRanges(tab)$variantType,
                     c("SNV", "SNV", "insertion", "deletion"))
    ## a label only: every row is still of width 1 and a call
    expect_identical(BiocGenerics::width(rowRanges(tab)), rep(1L, 4L))
    ## the documented subset keeps the substitutions
    snv <- tab[rowRanges(tab)$variantType == "SNV", ]
    expect_identical(BiocGenerics::start(rowRanges(snv)), c(100L, 200L))
})

test_that(".variantType() tells the allele notations apart", {
    type <- WithinHostExperiment:::.variantType
    expect_identical(
        type(c("A", "a", "AT", "A", "CTA", "AT", "A", "AT", "A", "A", NA,
               "A", "R"),
             c("G", "g", "GC", "AGT", "C", "GCC", "+TTG", "-T", "*",
               "<DEL>", "A", NA, "A")),
        c("SNV", "SNV", "MNV", "insertion", "deletion", "complex",
          "insertion", "deletion", "other", "other", NA, NA, "SNV"))
    expect_identical(type(character(), character()), character())
})

# ---- strand counts ----------------------------------------------------

test_that("strandCounts = TRUE imports LoFreq's DP4 (was: not possible)", {
    whe <- read_lofreq(strandCounts = TRUE)
    col <- function(a) unname(assay(whe, a)[, 1])
    expect_identical(col("fwdAltCount"), c(262L, 484L, 50L, 50L))
    expect_identical(col("revAltCount"), c(263L, 0L, 50L, 50L))
    expect_identical(col("fwdTotalCount"), c(750L, 1342L, 500L, 500L))
    expect_identical(col("revTotalCount"), c(750L, 858L, 500L, 500L))
    ## now the strand step of flagISNV() runs, and flags the one-strand call
    flagged <- flagISNV(whe)
    expect_true("strand_bias_filter" %in% qcLog(flagged)$step)
    expect_identical(unname(assay(flagged, "qcPass")[, 1]),
                     c(TRUE, FALSE, TRUE, TRUE))
    ## and flagStrandBiasSCI() has the four assays it needs
    expect_no_error(flagStrandBiasSCI(whe))
    ## the other assays are those of the default import
    plain <- read_lofreq()
    for (a in assayNames(plain))
        expect_identical(assay(whe, a), assay(plain, a), info = a)
})

test_that("DP4 of a record with several alternative alleles gives NA counts", {
    lines <- c(lofreq_lines,
        paste0("seg\t500\t.\tA\tG,T\t255\tsb_fdr\t",
               "DP=1000;AF=0.2,0.1;DP4=350,350,150,150"))
    whe <- read_lofreq(lines, strandCounts = TRUE)
    at_500 <- BiocGenerics::start(rowRanges(whe)) == 500L
    expect_identical(sum(at_500), 2L)
    for (a in c("fwdAltCount", "revAltCount", "fwdTotalCount",
                "revTotalCount")) {
        expect_true(all(is.na(assay(whe, a)[at_500, 1])), info = a)
        expect_false(anyNA(assay(whe, a)[!at_500, 1]), info = a)
    }
    ## FILTER belongs to the record, so both alleles carry it
    expect_identical(unname(assay(whe, "callerPass")[at_500, 1]),
                     c(FALSE, FALSE))
})

freebayes_lines <- function(saf_number = "A") c("##fileformat=VCFv4.2",
    "##source=freeBayes v1.3.6",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">",
    paste0("##INFO=<ID=SAF,Number=", saf_number,
           ",Type=Integer,Description=\"SAF\">"),
    "##INFO=<ID=SAR,Number=A,Type=Integer,Description=\"SAR\">",
    "##INFO=<ID=SRF,Number=1,Type=Integer,Description=\"SRF\">",
    "##INFO=<ID=SRR,Number=1,Type=Integer,Description=\"SRR\">",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">",
    "##FORMAT=<ID=RO,Number=1,Type=Integer,Description=\"RO\">",
    "##FORMAT=<ID=AO,Number=A,Type=Integer,Description=\"AO\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\td",
    paste0("seg\t100\t.\tA\tG,T\t100\t.\t",
           "DP=1000;SAF=30,5;SAR=28,0;SRF=400;SRR=390\t",
           "GT:DP:RO:AO\t0/1/2:1000:790:58,5"))

test_that("strandCounts = TRUE imports Freebayes's SAF, SAR, SRF and SRR", {
    whe <- readWithinHost(flag_file(freebayes_lines()),
        colData = DataFrame(sample_id = "d"), caller = "freebayes",
        strandCounts = TRUE)
    g <- rowRanges(whe)$alt == "G"
    col <- function(a) unname(assay(whe, a)[, 1])
    expect_identical(col("fwdAltCount")[g], 30L)
    expect_identical(col("revAltCount")[g], 28L)
    expect_identical(col("fwdTotalCount")[g], 430L)
    expect_identical(col("revTotalCount")[g], 418L)
    expect_identical(col("fwdAltCount")[!g], 5L)
    expect_identical(col("revAltCount")[!g], 0L)
    expect_identical(col("fwdTotalCount")[!g], 405L)
    expect_identical(col("revTotalCount")[!g], 390L)
    ## FILTER "." is no verdict
    expect_true(all(is.na(assay(whe, "callerPass"))))
})

test_that("a strand field not declared Number=A stops only a strand import", {
    f <- flag_file(freebayes_lines(saf_number = "1"))
    cd <- DataFrame(sample_id = "d")
    expect_error(readWithinHost(f, colData = cd, caller = "freebayes",
                                strandCounts = TRUE), "SAF")
    expect_no_error(readWithinHost(f, colData = cd, caller = "freebayes"))
})

test_that("strandCounts = TRUE reads ALT_RV and REF_RV of an iVar-style VCF", {
    f <- flag_file(c("##fileformat=VCFv4.2", "##source=iVar",
        "##FORMAT=<ID=REF_DP,Number=1,Type=Integer,Description=\"r\">",
        "##FORMAT=<ID=REF_RV,Number=1,Type=Integer,Description=\"r\">",
        "##FORMAT=<ID=ALT_DP,Number=A,Type=Integer,Description=\"a\">",
        "##FORMAT=<ID=ALT_RV,Number=A,Type=Integer,Description=\"a\">",
        "##FORMAT=<ID=ALT_FREQ,Number=A,Type=Float,Description=\"f\">",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\td",
        paste0("seg\t100\t.\tA\tG\t.\tPASS\t.\t",
               "REF_DP:REF_RV:ALT_DP:ALT_RV:ALT_FREQ\t900:450:100:40:0.1"),
        paste0("seg\t200\t.\tC\tT\t.\tft\t.\t",
               "REF_DP:REF_RV:ALT_DP:ALT_RV:ALT_FREQ\t960:480:40:50:0.04")))
    whe <- readWithinHost(f, colData = DataFrame(sample_id = "d"),
                          caller = "ivar", strandCounts = TRUE)
    col <- function(a) unname(assay(whe, a)[, 1])
    ## the second record has more reverse reads than reads: NA
    expect_identical(col("fwdAltCount"), c(60L, NA))
    expect_identical(col("revAltCount"), c(40L, NA))
    expect_identical(col("fwdTotalCount"), c(510L, NA))
    expect_identical(col("revTotalCount"), c(490L, NA))
    expect_identical(col("callerPass"), c(TRUE, FALSE))
})

test_that("strandCounts = TRUE imports the strand columns of an iVar table", {
    lines <- c(ivar_lines, paste("seg", 500, "G", "A", 900, 100, 0.1, 1000,
                                 0.001, "TRUE", 450, 120, sep = "\t"))
    f <- flag_file(lines, ".tsv")
    whe <- readWithinHostTable(f, format = "ivar", strandCounts = TRUE)
    col <- function(a) unname(assay(whe, a)[, 1])
    ## the last row has more reverse reads than reads: NA
    expect_identical(col("fwdAltCount"), c(60L, 40L, 50L, 50L, NA))
    expect_identical(col("revAltCount"), c(40L, 0L, 50L, 50L, NA))
    expect_identical(col("fwdTotalCount"), c(510L, 520L, 500L, 500L, NA))
    expect_identical(col("revTotalCount"), c(490L, 480L, 500L, 500L, NA))
    ## the strand step now runs and flags the call seen on one strand
    flagged <- flagISNV(whe)
    expect_true("strand_bias_filter" %in% qcLog(flagged)$step)
    expect_identical(unname(assay(flagged, "qcPass")[, 1]),
                     c(TRUE, FALSE, TRUE, TRUE, TRUE))
    ## the other assays are those of the default import
    plain <- readWithinHostTable(f, format = "ivar")
    for (a in assayNames(plain))
        expect_identical(assay(whe, a), assay(plain, a), info = a)
})

test_that("strandCounts = TRUE without strand fields warns and adds no assay", {
    vcf <- system.file("extdata", "test_donor.vcf",
                       package = "WithinHostExperiment")
    expect_warning(whe <- readWithinHost(vcf,
        colData = DataFrame(sample_id = "d"), caller = "ivar",
        strandCounts = TRUE), "no file carries strand counts")
    expect_false(any(c("fwdAltCount", "revAltCount", "fwdTotalCount",
                       "revTotalCount") %in% assayNames(whe)))
    csv <- system.file("extdata", "test_generic.csv",
                       package = "WithinHostExperiment")
    expect_warning(tab <- readWithinHostTable(csv, format = "generic",
        strandCounts = TRUE), "no file carries strand counts")
    expect_false("fwdAltCount" %in% assayNames(tab))
})

test_that("strandCounts must be TRUE or FALSE", {
    vcf <- system.file("extdata", "test_donor.vcf",
                       package = "WithinHostExperiment")
    cd <- DataFrame(sample_id = "d")
    expect_error(readWithinHost(vcf, colData = cd, strandCounts = NA),
                 "strandCounts")
    expect_error(readWithinHost(vcf, colData = cd, strandCounts = "yes"),
                 "strandCounts")
    tsv <- system.file("extdata", "test_donor_ivar.tsv",
                       package = "WithinHostExperiment")
    expect_error(readWithinHostTable(tsv, strandCounts = c(TRUE, FALSE)),
                 "strandCounts")
})

# ---- conversion -------------------------------------------------------

test_that("as(x, 'data.frame') keeps a logical assay logical (was: numbers)", {
    whe <- read_lofreq()
    expect_no_warning(df <- as(whe, "data.frame"))
    expect_identical(df$callerPass, c(TRUE, FALSE, NA, FALSE))
    expect_true(is.numeric(df$totalDepth))
    expect_true(is.logical(df$qcPass))
    expect_identical(nrow(df), 4L)
})

# ---- an import with no record -----------------------------------------

test_that("an import with no record has callerPass and variantType", {
    ## a VCF that holds its header only (was: no such assay or column)
    whe <- read_lofreq(lofreq_lines[!grepl("^seg", lofreq_lines)])
    expect_identical(dim(whe), c(0L, 1L))
    expect_identical(assayNames(whe), c("altFreq", "totalDepth", "refCount",
                                        "altCount", "callerPass", "qcPass"))
    verdict <- assay(whe, "callerPass")
    expect_true(is.logical(verdict))
    expect_identical(dim(verdict), c(0L, 1L))
    expect_identical(colnames(verdict), "d")
    expect_identical(rowRanges(whe)$variantType, character(0))
    ## so the step that acts on the verdict runs, and flags nothing
    out <- flagCallerRejected(whe)
    expect_identical(qcLog(out)$step, "caller_filter")
    expect_identical(qcLog(out)$n_flagged, 0L)
    ## an iVar table of its header only: a verdict where it has PASS
    tab <- readWithinHostTable(flag_file(ivar_header, ".tsv"),
                               format = "ivar")
    expect_identical(nrow(tab), 0L)
    expect_true(is.logical(assay(tab, "callerPass")))
    expect_identical(rowRanges(tab)$variantType, character(0))
    no_pass <- paste("REGION", "POS", "REF", "ALT", "REF_DP", "ALT_DP",
                     "ALT_FREQ", "TOTAL_DP", sep = "\t")
    bare <- readWithinHostTable(flag_file(no_pass, ".tsv"), format = "ivar")
    expect_false("callerPass" %in% assayNames(bare))
    expect_identical(rowRanges(bare)$variantType, character(0))
    ## one sample without a record beside one with records
    both <- readWithinHost(
        c(flag_file(lofreq_lines[!grepl("^seg", lofreq_lines)]),
          flag_file(lofreq_lines)),
        colData = DataFrame(sample_id = c("none", "d")), caller = "lofreq")
    expect_true(all(is.na(assay(both, "callerPass")[, "none"])))
    expect_identical(unname(assay(both, "callerPass")[, "d"]),
                     c(TRUE, FALSE, NA, FALSE))
})

test_that("an import with no record is laid out as one with records", {
    ## the type of each assay, and the class of each rowRanges column
    assay_types <- function(x) vapply(assayNames(x), function(nm)
        typeof(assay(x, nm)), character(1))
    column_classes <- function(x) vapply(as.list(mcols(rowRanges(x))),
        function(col) class(col)[1L], character(1))
    as_import <- c(ref = "character", alt = "character",
                   variantType = "character")
    none <- lofreq_lines[!grepl("^seg", lofreq_lines)]
    ## was: a logical altFreq matrix, and variantType as the only column
    empty <- read_lofreq(none)
    full <- read_lofreq()
    expect_identical(dim(empty), c(0L, 1L))
    expect_identical(assay_types(empty), assay_types(full))
    expect_identical(assay_types(empty)[["altFreq"]], "double")
    expect_identical(column_classes(full), as_import)
    expect_identical(column_classes(empty), as_import)
    expect_identical(colnames(assay(empty, "altFreq")), "d")
    expect_true(validObject(empty))
    ## a VCF object with no record
    converted <- as(VariantAnnotation::readVcf(flag_file(none)),
                    "WithinHostExperiment")
    expect_identical(nrow(converted), 0L)
    expect_identical(assay_types(converted), assay_types(full))
    expect_identical(column_classes(converted), as_import)
    ## an iVar table of its header only, with and without PASS
    tab <- readWithinHostTable(flag_file(ivar_header, ".tsv"),
                               format = "ivar")
    full_tab <- readWithinHostTable(flag_file(ivar_lines, ".tsv"),
                                    format = "ivar")
    expect_identical(assay_types(tab), assay_types(full_tab))
    expect_identical(column_classes(tab), as_import)
    no_pass <- paste("REGION", "POS", "REF", "ALT", "REF_DP", "ALT_DP",
                     "ALT_FREQ", "TOTAL_DP", sep = "\t")
    bare <- readWithinHostTable(flag_file(no_pass, ".tsv"), format = "ivar")
    expect_identical(assay_types(bare),
                     assay_types(full_tab)[names(assay_types(bare))])
    expect_identical(names(assay_types(bare)),
                     c("altFreq", "totalDepth", "refCount", "altCount",
                       "qcPass"))
    expect_identical(column_classes(bare), as_import)
    ## and a generic table of its header only
    csv <- system.file("extdata", "test_generic.csv",
                       package = "WithinHostExperiment")
    full_csv <- readWithinHostTable(csv, format = "generic")
    header <- flag_file("chrom,pos,ref,alt,aaf,depth", ".csv")
    empty_csv <- readWithinHostTable(header, format = "generic")
    expect_identical(nrow(empty_csv), 0L)
    expect_identical(assay_types(empty_csv), assay_types(full_csv))
    expect_identical(column_classes(empty_csv), as_import)
    ## the steps that read the assays run on such an object
    expect_identical(dim(flagISNV(empty)), c(0L, 1L))
})

test_that("PASS in FILTER is matched exactly; no filter applied is NA", {
    verdict <- WithinHostExperiment:::.callerPassFromFilter
    expect_identical(verdict(c("PASS", "pass", "Pass", ".", "", NA, "q10")),
                     c(TRUE, FALSE, FALSE, NA, NA, NA, FALSE))
    ## read from a file: "." is unknown, not a rejection
    lines <- sub("\tsb_fdr\t", "\tpass\t", lofreq_lines)
    expect_identical(unname(assay(read_lofreq(lines), "callerPass")[, 1]),
                     c(TRUE, FALSE, NA, FALSE))
    ## a VCF object without a FILTER column gives NA throughout
    vcf <- VariantAnnotation::readVcf(flag_file(lofreq_lines))
    VariantAnnotation::fixed(vcf)$FILTER <- NULL
    expect_true(all(is.na(assay(as(vcf, "WithinHostExperiment"),
                                "callerPass"))))
})
