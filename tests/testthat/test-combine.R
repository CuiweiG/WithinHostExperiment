# tests/testthat/test-combine.R

library(S4Vectors)
library(SummarizedExperiment)
library(GenomicRanges)

## The columns of an object's qcLog, as a plain list.
.log_cols <- function(x) as.list(as.data.frame(qcLog(x)))

# ---- combineRows ----

test_that("combineRows combines WHE objects by rows", {
    data(example_whe, package = "WithinHostExperiment")
    n <- nrow(example_whe)
    mid <- floor(n / 2)
    whe1 <- example_whe[seq_len(mid), ]
    whe2 <- example_whe[seq(mid + 1L, n), ]
    merged <- combineRows(whe1, whe2)
    expect_s4_class(merged, "WithinHostExperiment")
    expect_equal(nrow(merged), n)
    expect_equal(ncol(merged), ncol(example_whe))
})

test_that("combineRows merges qcLogs", {
    data(example_whe, package = "WithinHostExperiment")
    whe1 <- flagISNV(example_whe[1:5, ], ISNVFilter())
    whe2 <- flagISNV(example_whe[6:10, ], ISNVFilter(minDepth = 500L))
    merged <- combineRows(whe1, whe2)
    expect_equal(nrow(qcLog(merged)),
                 nrow(qcLog(whe1)) + nrow(qcLog(whe2)))
})

test_that("combineRows merges qcFilters", {
    data(example_whe, package = "WithinHostExperiment")
    whe1 <- flagISNV(example_whe[1:5, ], ISNVFilter())
    whe2 <- flagISNV(example_whe[6:10, ], ISNVFilter(minDepth = 500L))
    merged <- combineRows(whe1, whe2)
    expect_equal(length(qcFilters(merged)),
                 length(qcFilters(whe1)) + length(qcFilters(whe2)))
})

test_that("combineRows() matches samples by name (was: bound by position under the first object's names)", {
    data(example_whe, package = "WithinHostExperiment")
    a <- example_whe[1:5, c(1, 2)]
    b <- example_whe[6:10, c(2, 1)]
    merged <- combineRows(a, b)
    expect_identical(colnames(merged), colnames(a))
    expect_identical(unname(assay(merged, "altFreq")),
                     unname(assay(example_whe[1:10, 1:2], "altFreq")))
    expect_identical(unname(assay(merged, "qcPass")),
                     unname(assay(example_whe[1:10, 1:2], "qcPass")))
    ## other samples are an error that names them
    other <- example_whe[6:10, 1:2]
    colnames(other) <- c("X1", "X2")
    expect_error(combineRows(a, other), paste0(
        "argument 2 lacks 2 of the first object's samples \\(donor, ",
        "recipient\\) and has 2 samples the first object lacks \\(X1, X2\\)"))
    expect_error(combineRows(a, example_whe[6:10, 1]),
                 "argument 2 lacks 1 of the first object's samples \\(recipient\\)")
})

test_that("splitting by rows and combining gives the object back", {
    data(example_whe, package = "WithinHostExperiment")
    top  <- flagISNV(example_whe[1:7, ], ISNVFilter())
    rest <- flagISNV(example_whe[-(1:7), ], ISNVFilter(minDepth = 500L))
    merged <- combineRows(top, rest)
    expect_true(validObject(merged))
    expect_identical(dimnames(merged), dimnames(example_whe))
    for (nm in setdiff(assayNames(example_whe), "qcPass")) {
        expect_identical(assay(merged, nm), assay(example_whe, nm))
    }
    expect_identical(assay(merged, "qcPass"),
                     rbind(assay(top, "qcPass"), assay(rest, "qcPass")))
    expect_identical(as.data.frame(rowRanges(merged)),
                     as.data.frame(rowRanges(example_whe)))
    expect_identical(GenomeInfoDb::seqlengths(merged),
                     GenomeInfoDb::seqlengths(example_whe))
    expect_identical(as.data.frame(colData(merged)),
                     as.data.frame(colData(example_whe)))
    expect_identical(metadata(merged), metadata(example_whe))
    ## the logs and filters of both parts, in the order of the arguments
    expect_identical(.log_cols(merged),
                     Map(c, .log_cols(top), .log_cols(rest)))
    expect_identical(qcFilters(merged), c(qcFilters(top), qcFilters(rest)))
})

test_that("combineRows() with an object that holds no site adds none", {
    data(example_whe, package = "WithinHostExperiment")
    for (merged in list(combineRows(example_whe[0, ], example_whe),
                        combineRows(example_whe, example_whe[0, ]))) {
        expect_true(validObject(merged))
        expect_identical(as.data.frame(rowRanges(merged)),
                         as.data.frame(rowRanges(example_whe)))
        expect_identical(assay(merged, "altFreq"),
                         assay(example_whe, "altFreq"))
    }
})

# ---- combineCols ----

test_that("combineCols() matches sites by position and alleles (was: bound by position)", {
    data(example_whe, package = "WithinHostExperiment")
    n <- nrow(example_whe)
    d <- example_whe[, 1]
    r <- example_whe[rev(seq_len(n)), 2]
    merged <- combineCols(d, r)
    expect_identical(start(rowRanges(merged)), start(rowRanges(d)))
    expect_identical(unname(assay(merged, "altFreq")),
                     unname(assay(example_whe[, 1:2], "altFreq")))
    ## different sites of the same number are an error that counts them
    expect_error(combineCols(example_whe[1:10, 1], example_whe[11:20, 2]),
                 "argument 2 lacks 10 of the first object's sites.*readWithinHost")
    ## so are unequal numbers, which used to give only base R's error
    expect_error(combineCols(example_whe[1:10, 1], example_whe[1:12, 2]),
                 "argument 2 has 2 sites the first object lacks")
})

test_that("combineCols combines WHE objects by columns", {
    data(example_whe, package = "WithinHostExperiment")
    whe1 <- example_whe[, 1]
    whe2 <- example_whe[, 2]
    merged <- combineCols(whe1, whe2)
    expect_s4_class(merged, "WithinHostExperiment")
    expect_equal(ncol(merged), 2L)
    expect_equal(nrow(merged), nrow(example_whe))
})

test_that("combineCols merges qcLogs from both objects", {
    data(example_whe, package = "WithinHostExperiment")
    whe1 <- flagISNV(example_whe[, 1], ISNVFilter())
    whe2 <- flagISNV(example_whe[, 2], ISNVFilter(minDepth = 500L))
    merged <- combineCols(whe1, whe2)
    expect_true(nrow(qcLog(merged)) >= 2L)
})

test_that("splitting by columns and combining gives the object back", {
    data(example_whe, package = "WithinHostExperiment")
    merged <- combineCols(example_whe[, 1], example_whe[, 2],
                          example_whe[, 3])
    expect_true(validObject(merged))
    expect_identical(dimnames(merged), dimnames(example_whe))
    for (nm in assayNames(example_whe)) {
        expect_identical(assay(merged, nm), assay(example_whe, nm))
    }
    expect_identical(as.data.frame(colData(merged)),
                     as.data.frame(colData(example_whe)))
    expect_identical(as.data.frame(rowRanges(merged)),
                     as.data.frame(rowRanges(example_whe)))
    expect_identical(GenomeInfoDb::seqlengths(merged),
                     GenomeInfoDb::seqlengths(example_whe))
    expect_identical(metadata(merged), metadata(example_whe))
    expect_identical(as.data.frame(transmissionPairs(merged)),
                     as.data.frame(transmissionPairs(example_whe)))

    ## the logs and filters of every part, in the order of the arguments
    d <- flagISNV(example_whe[, 1], ISNVFilter())
    r <- flagISNV(example_whe[, 2], ISNVFilter(minDepth = 500L))
    flagged <- combineCols(d, r)
    expect_identical(assay(flagged, "qcPass"),
                     cbind(assay(d, "qcPass"), assay(r, "qcPass")))
    expect_identical(.log_cols(flagged), Map(c, .log_cols(d), .log_cols(r)))
    expect_identical(qcFilters(flagged), c(qcFilters(d), qcFilters(r)))
})

# ---- VRanges -> WHE ----

test_that("as(VRanges, 'WithinHostExperiment') works", {
    skip_if_not_installed("VariantAnnotation")
    vr <- VariantAnnotation::VRanges(
        seqnames = c("seg", "seg", "seg"),
        ranges = IRanges::IRanges(c(100, 200, 100), width = 1),
        ref = c("A", "T", "A"),
        alt = c("G", "C", "G"),
        totalDepth = c(1000L, 2000L, 1500L),
        altDepth = c(50L, 300L, 75L),
        refDepth = c(950L, 1700L, 1425L),
        sampleNames = c("S1", "S1", "S2"))
    whe <- as(vr, "WithinHostExperiment")
    expect_s4_class(whe, "WithinHostExperiment")
    expect_equal(nrow(whe), 2L)
    expect_equal(ncol(whe), 2L)
    expect_true("altFreq" %in% assayNames(whe))
    freq <- assay(whe, "altFreq")
    expect_equal(unname(freq[1, "S1"]), 50 / 1000, tolerance = 1e-6)
})

test_that("VRanges roundtrip preserves data", {
    skip_if_not_installed("VariantAnnotation")
    vcf <- system.file("extdata", "test_donor.vcf",
        package = "WithinHostExperiment")
    whe_orig <- readWithinHost(vcf,
        colData = DataFrame(sample_id = "d"),
        caller = "ivar")

    vr <- as(whe_orig, "VRanges")
    whe_back <- as(vr, "WithinHostExperiment")
    expect_equal(nrow(whe_back), nrow(whe_orig))
    expect_equal(ncol(whe_back), ncol(whe_orig))
})

test_that("VRanges -> WHE preserves depths", {
    skip_if_not_installed("VariantAnnotation")
    vr <- VariantAnnotation::VRanges(
        seqnames = "seg",
        ranges = IRanges::IRanges(100, width = 1),
        ref = "A", alt = "G",
        totalDepth = 5000L,
        altDepth = 250L,
        refDepth = 4750L,
        sampleNames = "S1")
    whe <- as(vr, "WithinHostExperiment")
    expect_equal(unname(assay(whe, "totalDepth")[1, 1]), 5000L)
    expect_equal(unname(assay(whe, "altCount")[1, 1]), 250L)
    expect_equal(unname(assay(whe, "refCount")[1, 1]), 4750L)
})

test_that("combine methods dispatch through the S4Vectors generics", {
    data(example_whe, package = "WithinHostExperiment")
    whe1 <- flagISNV(example_whe[1:5, ], ISNVFilter())
    whe2 <- flagISNV(example_whe[6:10, ], ISNVFilter(minDepth = 500L))
    merged <- S4Vectors::combineRows(whe1, whe2)
    expect_s4_class(merged, "WithinHostExperiment")
    expect_equal(nrow(qcLog(merged)),
                 nrow(qcLog(whe1)) + nrow(qcLog(whe2)))
    merged_cols <- S4Vectors::combineCols(example_whe[, 1],
                                          example_whe[, 2])
    expect_s4_class(merged_cols, "WithinHostExperiment")
    expect_equal(ncol(merged_cols), 2L)
})

# ---- objects that differ in their optional assays ----

.combine_file <- function(lines, ext) {
    f <- tempfile(fileext = ext)
    writeLines(lines, f)
    f
}

.combine_vcf_header <- c("##fileformat=VCFv4.2", "##source=lofreq call",
    "##contig=<ID=seg,length=1000>",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">",
    "##FILTER=<ID=sb_fdr,Description=\"Strand bias\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")

## a VCF import, which has callerPass: one call passed, one rejected
.combine_vcf <- function(id, records = TRUE) {
    lines <- c(.combine_vcf_header, if (records) c(
        "seg\t45\t.\tC\tT\t255\tPASS\tDP=1500;AF=0.35",
        "seg\t198\t.\tA\tG\t255\tsb_fdr\tDP=2200;AF=0.22"))
    readWithinHost(.combine_file(lines, ".vcf"),
                   colData = DataFrame(sample_id = id), caller = "lofreq")
}

## an iVar table without a PASS column, which has no callerPass
.combine_table <- function(id, pos, ref, alt) {
    lines <- c(paste("REGION", "POS", "REF", "ALT", "REF_DP", "ALT_DP",
                     "ALT_FREQ", "TOTAL_DP", sep = "\t"),
               paste("seg", pos, ref, alt, 900, 100, 0.1, 1000, sep = "\t"))
    readWithinHostTable(.combine_file(lines, ".tsv"), format = "ivar",
                        colData = DataFrame(sample_id = id))
}

.import_assays <- c("altFreq", "totalDepth", "refCount", "altCount",
                    "callerPass", "qcPass")

test_that("combineCols() keeps callerPass when one object lacks it", {
    v <- .combine_vcf("s1")
    tab <- .combine_table("s2", c(45, 198), c("C", "A"), c("T", "G"))
    expect_false("callerPass" %in% assayNames(tab))
    ## was: an error with the VCF import first, and the assay dropped
    ## without a word with the table first
    for (merged in list(combineCols(v, tab), combineCols(tab, v))) {
        expect_true(validObject(merged))
        expect_identical(assayNames(merged), .import_assays)
        verdict <- assay(merged, "callerPass")
        expect_true(is.logical(verdict))
        expect_identical(unname(verdict[, "s1"]), c(TRUE, FALSE))
        expect_identical(unname(verdict[, "s2"]), c(NA, NA))
        for (nm in setdiff(.import_assays, "callerPass")) {
            expect_identical(unname(assay(merged, nm)[, "s1"]),
                             unname(assay(v, nm)[, 1]))
            expect_identical(unname(assay(merged, nm)[, "s2"]),
                             unname(assay(tab, nm)[, 1]))
        }
        expect_identical(rowRanges(merged)$variantType, c("SNV", "SNV"))
    }
})

test_that("combineRows() keeps callerPass when one object lacks it", {
    v <- .combine_vcf("s1")
    tab <- .combine_table("s1", c(90, 300), c("G", "A"), c("A", "+TTG"))
    top <- combineRows(v, tab)
    bottom <- combineRows(tab, v)
    expect_true(validObject(top))
    expect_true(validObject(bottom))
    expect_identical(assayNames(top), .import_assays)
    expect_identical(assayNames(bottom), .import_assays)
    expect_true(is.logical(assay(top, "callerPass")))
    expect_identical(unname(assay(top, "callerPass")[, 1]),
                     c(TRUE, FALSE, NA, NA))
    expect_identical(unname(assay(bottom, "callerPass")[, 1]),
                     c(NA, NA, TRUE, FALSE))
    expect_identical(unname(assay(top, "altFreq")[, 1]),
                     c(0.35, 0.22, 0.1, 0.1))
    expect_identical(unname(assay(bottom, "totalDepth")[, 1]),
                     c(1000L, 1000L, 1500L, 2200L))
    expect_identical(rowRanges(top)$variantType,
                     c("SNV", "SNV", "SNV", "insertion"))
    ## the kept verdict can be acted on: one call was rejected
    flagged <- flagCallerRejected(top)
    expect_identical(unname(assay(flagged, "qcPass")[, 1]),
                     c(TRUE, FALSE, TRUE, TRUE))
})

test_that("combining a default with a strandCounts = TRUE import", {
    lofreq <- system.file("extdata", "test_donor_lofreq.vcf",
                          package = "WithinHostExperiment")
    read <- function(id, ...) readWithinHost(lofreq,
        colData = DataFrame(sample_id = id), caller = "lofreq", ...)
    strand <- c("fwdAltCount", "revAltCount", "fwdTotalCount",
                "revTotalCount")
    with_strand <- c(.import_assays[1:5], strand, "qcPass")
    plain <- read("a")
    counted <- read("b", strandCounts = TRUE)
    expect_identical(assayNames(counted), with_strand)
    ## was: an error with the strand import first, and the strand counts
    ## dropped with the default import first
    for (merged in list(combineCols(plain, counted),
                        combineCols(counted, plain))) {
        expect_true(validObject(merged))
        expect_identical(assayNames(merged), with_strand)
        for (nm in strand) {
            expect_true(is.integer(assay(merged, nm)))
            expect_true(all(is.na(assay(merged, nm)[, "a"])))
            expect_identical(unname(assay(merged, nm)[, "b"]),
                             unname(assay(counted, nm)[, 1]))
        }
        expect_identical(unname(assay(merged, "callerPass")[, "a"]),
                         unname(assay(plain, "callerPass")[, 1]))
    }
    n <- nrow(plain)
    same_id <- read("b")
    for (merged in list(combineRows(counted[1:3, ], same_id[4:n, ]),
                        combineRows(same_id[1:3, ], counted[4:n, ]))) {
        expect_true(validObject(merged))
        expect_identical(assayNames(merged), with_strand)
        expect_identical(assay(merged, "altFreq"),
                         assay(counted, "altFreq"))
    }
    merged <- combineRows(counted[1:3, ], same_id[4:n, ])
    expect_identical(assay(merged, "revAltCount")[1:3, 1],
                     assay(counted, "revAltCount")[1:3, 1])
    expect_true(all(is.na(assay(merged, "revAltCount")[4:n, 1])))
    expect_true(is.integer(assay(merged, "revAltCount")))
})

test_that("an object without the new assays combines with one that has them", {
    data(example_whe, package = "WithinHostExperiment")
    expect_false("callerPass" %in% assayNames(example_whe))
    expect_null(rowRanges(example_whe)$variantType)
    ## as an import leaves an object: a verdict, and the variant type
    imported <- example_whe
    verdict <- assay(example_whe, "altFreq") < 0.4
    assay(imported, "callerPass") <- verdict
    with_verdict <- c("altFreq", "totalDepth", "refCount", "altCount",
                      "callerPass", "qcPass")
    assays(imported) <- assays(imported)[with_verdict]
    types <- WithinHostExperiment:::.variantType(rowRanges(imported)$ref,
                                                 rowRanges(imported)$alt)
    rowRanges(imported)$variantType <- types
    n <- nrow(example_whe)

    top <- combineRows(imported[1:7, ], example_whe[8:n, ])
    bottom <- combineRows(example_whe[1:7, ], imported[8:n, ])
    for (merged in list(top, bottom)) {
        expect_true(validObject(merged))
        expect_identical(assayNames(merged), with_verdict)
        for (nm in assayNames(example_whe))
            expect_identical(assay(merged, nm), assay(example_whe, nm))
        ## the rows of the object without the column are typed from
        ## their alleles
        expect_identical(rowRanges(merged)$variantType, types)
    }
    expect_identical(assay(top, "callerPass")[1:7, ], verdict[1:7, ])
    expect_true(all(is.na(assay(top, "callerPass")[8:n, ])))
    expect_true(all(is.na(assay(bottom, "callerPass")[1:7, ])))
    expect_identical(assay(bottom, "callerPass")[8:n, ], verdict[8:n, ])

    for (merged in list(combineCols(imported[, 1], example_whe[, 2:3]),
                        combineCols(example_whe[, 1], imported[, 2:3]))) {
        expect_true(validObject(merged))
        expect_identical(assayNames(merged), with_verdict)
        for (nm in assayNames(example_whe))
            expect_identical(assay(merged, nm), assay(example_whe, nm))
        expect_identical(rowRanges(merged)$variantType, types)
    }
    left <- combineCols(imported[, 1], example_whe[, 2:3])
    expect_identical(assay(left, "callerPass")[, 1], verdict[, 1])
    expect_true(all(is.na(assay(left, "callerPass")[, 2:3])))

    ## an object whose rows have no alleles gets NA for the type
    bare <- example_whe[8:n, ]
    rowRanges(bare)$ref <- NULL
    rowRanges(bare)$alt <- NULL
    expect_identical(
        rowRanges(combineRows(imported[1:7, ], bare))$variantType,
        c(types[1:7], rep(NA_character_, n - 7L)))
})

test_that("an import with no record combines with any other import", {
    empty <- .combine_vcf("s1", records = FALSE)
    expect_identical(nrow(empty), 0L)
    tab <- .combine_table("s1", c(90, 300), c("G", "A"), c("A", "+TTG"))
    v <- .combine_vcf("s1")
    ## with a table import that has no verdict (was: an error with the
    ## table first once the empty import carries callerPass)
    for (merged in list(combineRows(empty, tab), combineRows(tab, empty))) {
        expect_true(validObject(merged))
        expect_identical(assayNames(merged), .import_assays)
        expect_identical(unname(assay(merged, "callerPass")[, 1]),
                         c(NA, NA))
        expect_identical(unname(assay(merged, "altFreq")[, 1]),
                         c(0.1, 0.1))
        expect_identical(rowRanges(merged)$variantType,
                         c("SNV", "insertion"))
    }
    ## and with a VCF import (was: an error with the VCF import first)
    for (merged in list(combineRows(empty, v), combineRows(v, empty))) {
        expect_true(validObject(merged))
        expect_identical(assayNames(merged), .import_assays)
        expect_identical(unname(assay(merged, "callerPass")[, 1]),
                         c(TRUE, FALSE))
        expect_identical(rowRanges(merged)$variantType, c("SNV", "SNV"))
    }
})

test_that("objects with the same assays combine as they did", {
    ## two imports that both carry callerPass and variantType
    v <- .combine_vcf("s1")
    back <- combineRows(v[1, ], v[2, ])
    expect_identical(assayNames(back), assayNames(v))
    for (nm in assayNames(v))
        expect_identical(assay(back, nm), assay(v, nm))
    expect_identical(as.data.frame(rowRanges(back)),
                     as.data.frame(rowRanges(v)))
    side <- combineCols(v, .combine_vcf("s2"))
    expect_identical(assayNames(side), assayNames(v))
    expect_identical(unname(assay(side, "callerPass")),
                     cbind(c(TRUE, FALSE), c(TRUE, FALSE)))
    ## an assay of another kind is not filled in: one that only a later
    ## object has is left out, as before
    data(example_whe, package = "WithinHostExperiment")
    extra <- example_whe[6:10, ]
    assay(extra, "score") <- assay(extra, "altFreq")
    expect_identical(assayNames(combineRows(example_whe[1:5, ], extra)),
                     assayNames(example_whe))
})

test_that("an import with no record first leaves the columns in order", {
    empty <- .combine_vcf("s1", records = FALSE)
    tab <- .combine_table("s1", c(90, 300), c("G", "A"), c("A", "+TTG"))
    ## was: variantType, ref, alt with the import without a record first
    for (merged in list(combineRows(empty, tab), combineRows(tab, empty))) {
        expect_identical(colnames(mcols(rowRanges(merged))),
                         c("ref", "alt", "variantType"))
        expect_identical(rowRanges(merged)$ref, c("G", "A"))
        expect_identical(rowRanges(merged)$alt, c("A", "+TTG"))
        expect_true(is.double(assay(merged, "altFreq")))
    }
})

test_that("the optional assays keep an import's order, whichever is first", {
    strand <- c("fwdAltCount", "revAltCount", "fwdTotalCount",
                "revTotalCount")
    in_order <- c(.import_assays[1:5], strand, "qcPass")
    ## an iVar table with strand columns and no PASS column: strand
    ## counts, and no callerPass
    counted <- function(id, pos, ref, alt) {
        lines <- c(paste("REGION", "POS", "REF", "ALT", "REF_DP", "ALT_DP",
                         "ALT_FREQ", "TOTAL_DP", "REF_RV", "ALT_RV",
                         sep = "\t"),
                   paste("seg", pos, ref, alt, 900, 100, 0.1, 1000, 450, 40,
                         sep = "\t"))
        readWithinHostTable(.combine_file(lines, ".tsv"), format = "ivar",
                            colData = DataFrame(sample_id = id),
                            strandCounts = TRUE)
    }
    below <- counted("s1", c(90, 300), c("G", "A"), c("A", "+TTG"))
    expect_identical(assayNames(below),
                     c(.import_assays[1:4], strand, "qcPass"))
    v <- .combine_vcf("s1")
    ## was: the strand counts before callerPass with the table first
    expect_identical(assayNames(combineRows(below, v)), in_order)
    expect_identical(assayNames(combineRows(v, below)), in_order)
    beside <- counted("s2", c(45, 198), c("C", "A"), c("T", "G"))
    expect_identical(assayNames(combineCols(beside, v)), in_order)
    expect_identical(assayNames(combineCols(v, beside)), in_order)
    merged <- combineRows(below, v)
    expect_identical(unname(assay(merged, "callerPass")[, 1]),
                     c(NA, NA, TRUE, FALSE))
    expect_identical(unname(assay(merged, "revAltCount")[, 1]),
                     c(40L, 40L, NA, NA))

    ## a verdict added by hand stands after qcPass; it moves only when
    ## another object adds an optional assay
    data(example_whe, package = "WithinHostExperiment")
    by_hand <- example_whe
    assay(by_hand, "callerPass") <- assay(example_whe, "altFreq") < 0.4
    expect_identical(assayNames(by_hand), c(.import_assays[1:4], "qcPass",
                                            "callerPass"))
    expect_identical(assayNames(combineRows(by_hand[1:5, ],
                                            by_hand[6:10, ])),
                     assayNames(by_hand))
    with_counts <- example_whe[6:10, ]
    for (nm in strand)
        assay(with_counts, nm) <- assay(with_counts, "altCount")
    expect_identical(assayNames(combineRows(by_hand[1:5, ], with_counts)),
                     in_order)
    ## without a qcPass assay the optional ones come last
    no_flag <- example_whe[1:5, ]
    assays(no_flag) <- assays(no_flag)[.import_assays[1:4]]
    expect_identical(assayNames(combineRows(no_flag, by_hand[6:10, ])),
                     .import_assays[1:5])
})

test_that("an assay the first object has and another lacks is named", {
    data(example_whe, package = "WithinHostExperiment")
    scored <- function(x) {
        assay(x, "score") <- assay(x, "altFreq")
        x
    }
    ## was: SummarizedExperiment's 'invalid subscript' error
    expect_error(
        combineRows(scored(example_whe[1:5, ]), example_whe[6:10, ]),
        paste0("combineRows\\(\\) needs the first object's assays in ",
               "every object, but argument 2 lacks 1 of them \\(score\\)"))
    expect_error(
        combineCols(scored(example_whe[, 1]), scored(example_whe[, 2]),
                    example_whe[, 3]),
        paste0("combineCols\\(\\) needs the first object's assays in ",
               "every object, but argument 3 lacks 1 of them \\(score\\)"))
    ## several missing assays are all named
    bare <- example_whe[6:10, ]
    assays(bare) <- assays(bare)[c("altFreq", "qcPass")]
    expect_error(combineRows(example_whe[1:5, ], bare),
                 "lacks 3 of them \\(totalDepth, refCount, altCount\\)")
    ## the optional assays are filled in instead, and an assay that only
    ## a later object has is still left out
    verdict <- example_whe[1:5, ]
    assay(verdict, "callerPass") <- assay(verdict, "altFreq") < 0.4
    merged <- combineRows(verdict, scored(example_whe[6:10, ]))
    expect_identical(assayNames(merged), assayNames(verdict))
    expect_true(all(is.na(assay(merged, "callerPass")[6:10, ])))
})

# ---- rbind() and cbind() ----

## The methods of SummarizedExperiment, which the class used to inherit
## and its own methods now call
.rbind_se <- methods::selectMethod(BiocGenerics::rbind,
                                   "SummarizedExperiment")
.cbind_se <- methods::selectMethod(BiocGenerics::cbind,
                                   "SummarizedExperiment")

test_that("rbind() binds objects of which one lacks callerPass", {
    v <- .combine_vcf("s1")
    tab <- .combine_table("s1", c(90, 300), c("G", "A"), c("A", "+TTG"))
    ## was: 'the objects to bind must have the same number of assays'
    top <- BiocGenerics::rbind(v, tab)
    bottom <- BiocGenerics::rbind(tab, v)
    for (bound in list(top, bottom)) {
        expect_s4_class(bound, "WithinHostExperiment")
        expect_true(validObject(bound))
        expect_identical(assayNames(bound), .import_assays)
        expect_true(is.logical(assay(bound, "callerPass")))
    }
    expect_identical(unname(assay(top, "callerPass")[, 1]),
                     c(TRUE, FALSE, NA, NA))
    expect_identical(unname(assay(bottom, "callerPass")[, 1]),
                     c(NA, NA, TRUE, FALSE))
    expect_identical(rowRanges(top)$variantType,
                     c("SNV", "SNV", "SNV", "insertion"))
    ## cell for cell what combineRows() gives
    for (nm in .import_assays) {
        expect_identical(assay(top, nm), assay(combineRows(v, tab), nm))
        expect_identical(assay(bottom, nm), assay(combineRows(tab, v), nm))
    }
    ## the kept verdict can be acted on
    expect_identical(unname(assay(flagCallerRejected(top), "qcPass")[, 1]),
                     c(TRUE, FALSE, TRUE, TRUE))
})

test_that("cbind() binds objects of which one lacks callerPass", {
    v <- .combine_vcf("s1")
    tab <- .combine_table("s2", c(45, 198), c("C", "A"), c("T", "G"))
    ## was: 'the objects to bind must have the same number of assays'
    for (bound in list(BiocGenerics::cbind(v, tab),
                       BiocGenerics::cbind(tab, v))) {
        expect_s4_class(bound, "WithinHostExperiment")
        expect_true(validObject(bound))
        expect_identical(assayNames(bound), .import_assays)
        verdict <- assay(bound, "callerPass")
        expect_true(is.logical(verdict))
        expect_identical(unname(verdict[, "s1"]), c(TRUE, FALSE))
        expect_identical(unname(verdict[, "s2"]), c(NA, NA))
        for (nm in setdiff(.import_assays, "callerPass")) {
            expect_identical(unname(assay(bound, nm)[, "s1"]),
                             unname(assay(v, nm)[, 1]))
            expect_identical(unname(assay(bound, nm)[, "s2"]),
                             unname(assay(tab, nm)[, 1]))
        }
        expect_identical(rowRanges(bound)$variantType, c("SNV", "SNV"))
    }
})

test_that("rbind() and cbind() bind a default with a strand import", {
    lofreq <- system.file("extdata", "test_donor_lofreq.vcf",
                          package = "WithinHostExperiment")
    read <- function(id, ...) readWithinHost(lofreq,
        colData = DataFrame(sample_id = id), caller = "lofreq", ...)
    strand <- c("fwdAltCount", "revAltCount", "fwdTotalCount",
                "revTotalCount")
    with_strand <- c(.import_assays[1:5], strand, "qcPass")
    plain <- read("a")
    counted <- read("b", strandCounts = TRUE)
    ## was: 'the objects to bind must have the same number of assays'
    for (bound in list(BiocGenerics::cbind(plain, counted),
                       BiocGenerics::cbind(counted, plain))) {
        expect_true(validObject(bound))
        expect_identical(assayNames(bound), with_strand)
        for (nm in strand) {
            expect_true(is.integer(assay(bound, nm)))
            expect_true(all(is.na(assay(bound, nm)[, "a"])))
            expect_identical(unname(assay(bound, nm)[, "b"]),
                             unname(assay(counted, nm)[, 1]))
        }
        expect_identical(unname(assay(bound, "callerPass")[, "a"]),
                         unname(assay(plain, "callerPass")[, 1]))
    }
    n <- nrow(plain)
    same_id <- read("b")
    top <- BiocGenerics::rbind(counted[1:3, ], same_id[4:n, ])
    bottom <- BiocGenerics::rbind(same_id[1:3, ], counted[4:n, ])
    for (bound in list(top, bottom)) {
        expect_true(validObject(bound))
        expect_identical(assayNames(bound), with_strand)
        expect_identical(assay(bound, "altFreq"), assay(counted, "altFreq"))
        expect_true(is.integer(assay(bound, "revAltCount")))
    }
    expect_identical(assay(top, "revAltCount")[1:3, 1],
                     assay(counted, "revAltCount")[1:3, 1])
    expect_true(all(is.na(assay(top, "revAltCount")[4:n, 1])))
    expect_true(all(is.na(assay(bottom, "revAltCount")[1:3, 1])))
    expect_identical(assay(bottom, "revAltCount")[4:n, 1],
                     assay(counted, "revAltCount")[4:n, 1])
})

test_that("rbind() and cbind() take an object without the new assays", {
    data(example_whe, package = "WithinHostExperiment")
    ## as an import leaves an object: a verdict, and the variant type
    imported <- example_whe
    verdict <- assay(example_whe, "altFreq") < 0.4
    assay(imported, "callerPass") <- verdict
    assays(imported) <- assays(imported)[.import_assays]
    types <- WithinHostExperiment:::.variantType(rowRanges(imported)$ref,
                                                 rowRanges(imported)$alt)
    rowRanges(imported)$variantType <- types
    n <- nrow(example_whe)

    ## was: 'the objects to bind must have the same number of assays'
    top <- BiocGenerics::rbind(imported[1:7, ], example_whe[8:n, ])
    bottom <- BiocGenerics::rbind(example_whe[1:7, ], imported[8:n, ])
    for (bound in list(top, bottom)) {
        expect_true(validObject(bound))
        expect_identical(assayNames(bound), .import_assays)
        for (nm in assayNames(example_whe))
            expect_identical(assay(bound, nm), assay(example_whe, nm))
        ## typed from the alleles, where the inherited method gives NA
        expect_identical(rowRanges(bound)$variantType, types)
    }
    expect_identical(assay(top, "callerPass")[1:7, ], verdict[1:7, ])
    expect_true(all(is.na(assay(top, "callerPass")[8:n, ])))
    expect_true(all(is.na(assay(bottom, "callerPass")[1:7, ])))

    for (bound in list(
        BiocGenerics::cbind(imported[, 1], example_whe[, 2:3]),
        BiocGenerics::cbind(example_whe[, 1], imported[, 2:3]),
        ## three objects, of which one lacks the column
        BiocGenerics::cbind(example_whe[, 1], imported[, 2],
                            imported[, 3]))) {
        expect_true(validObject(bound))
        expect_identical(assayNames(bound), .import_assays)
        for (nm in assayNames(example_whe))
            expect_identical(assay(bound, nm), assay(example_whe, nm))
        expect_identical(rowRanges(bound)$variantType, types)
    }
    left <- BiocGenerics::cbind(imported[, 1], example_whe[, 2:3])
    expect_identical(assay(left, "callerPass")[, 1], verdict[, 1])
    expect_true(all(is.na(assay(left, "callerPass")[, 2:3])))

    ## rows without alleles get NA below typed rows; beside typed
    ## columns such an object is left alone and takes their type
    bare <- example_whe
    mcols(rowRanges(bare)) <- NULL
    expect_identical(
        rowRanges(BiocGenerics::rbind(imported[1:7, ],
                                      bare[8:n, ]))$variantType,
        c(types[1:7], rep(NA_character_, n - 7L)))
    side <- BiocGenerics::cbind(bare[, 1], imported[, 2:3])
    expect_identical(assayNames(side), .import_assays)
    expect_identical(rowRanges(side)$variantType, types)
})

test_that("rbind() takes an import with no record in either place", {
    empty <- .combine_vcf("s1", records = FALSE)
    tab <- .combine_table("s1", c(90, 300), c("G", "A"), c("A", "+TTG"))
    ## was: 'the objects to bind must have the same number of assays'
    for (bound in list(BiocGenerics::rbind(empty, tab),
                       BiocGenerics::rbind(tab, empty))) {
        expect_true(validObject(bound))
        expect_identical(assayNames(bound), .import_assays)
        expect_identical(unname(assay(bound, "callerPass")[, 1]),
                         c(NA, NA))
        expect_identical(unname(assay(bound, "altFreq")[, 1]), c(0.1, 0.1))
        expect_identical(colnames(mcols(rowRanges(bound))),
                         c("ref", "alt", "variantType"))
        expect_identical(rowRanges(bound)$variantType,
                         c("SNV", "insertion"))
    }
})

test_that("rbind() and cbind() of like objects are the inherited methods", {
    data(example_whe, package = "WithinHostExperiment")
    top <- flagISNV(example_whe[1:7, ], ISNVFilter())
    rest <- flagISNV(example_whe[-(1:7), ], ISNVFilter(minDepth = 500L))
    bound <- BiocGenerics::rbind(top, rest)
    expect_identical(bound, .rbind_se(top, rest))
    expect_identical(dim(bound), dim(example_whe))
    ## the QC log and filters of the first object only, where
    ## combineRows() merges them
    expect_identical(.log_cols(bound), .log_cols(top))
    expect_identical(qcFilters(bound), qcFilters(top))
    d <- flagISNV(example_whe[, 1], ISNVFilter())
    r <- flagISNV(example_whe[, 2:3], ISNVFilter(minDepth = 500L))
    beside <- BiocGenerics::cbind(d, r)
    expect_identical(beside, .cbind_se(d, r))
    expect_identical(.log_cols(beside), .log_cols(d))
    expect_identical(qcFilters(beside), qcFilters(d))
    ## two imports that both carry callerPass and variantType
    v <- .combine_vcf("s1")
    expect_identical(BiocGenerics::rbind(v[1, ], v[2, ]),
                     .rbind_se(v[1, ], v[2, ]))
    v2 <- .combine_vcf("s2")
    expect_identical(BiocGenerics::cbind(v, v2), .cbind_se(v, v2))
    ## and one object alone
    expect_identical(BiocGenerics::rbind(v), .rbind_se(v))

    ## nothing is put in the first object's order: samples or sites held
    ## in another order stop the inherited methods, in their own words
    expect_error(BiocGenerics::rbind(example_whe[1:5, 1:2],
                                     example_whe[6:10, 2:1]))
    turned <- example_whe[rev(seq_len(nrow(example_whe))), 2]
    expect_error(BiocGenerics::cbind(example_whe[, 1], turned))
    ## and an assay of another kind is not filled in
    extra <- example_whe[6:10, ]
    assay(extra, "score") <- assay(extra, "altFreq")
    expect_error(BiocGenerics::rbind(example_whe[1:5, ], extra))
})

test_that("the generics of rbind() and cbind() come with the package", {
    ## was: not exported, so that with the package alone attached the
    ## base R functions were found
    for (nm in c("rbind", "cbind")) {
        expect_true(nm %in% getNamespaceExports("WithinHostExperiment"))
        expect_identical(getExportedValue("WithinHostExperiment", nm),
                         getExportedValue("BiocGenerics", nm))
    }
    data(example_whe, package = "WithinHostExperiment")
    expect_identical(
        WithinHostExperiment::rbind(example_whe[1:5, ], example_whe[6:10, ]),
        .rbind_se(example_whe[1:5, ], example_whe[6:10, ]))
    ## an object without a method of its own goes to base R
    first <- 1:2
    second <- 3:4
    expect_identical(WithinHostExperiment::rbind(first, second),
                     base::rbind(first, second))
    scores <- data.frame(x = 1:2, y = c("a", "b"))
    expect_identical(WithinHostExperiment::cbind(scores, z = 3),
                     base::cbind(scores, z = 3))
})
