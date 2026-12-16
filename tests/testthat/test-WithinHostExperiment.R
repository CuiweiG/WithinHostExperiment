# tests/testthat/test-WithinHostExperiment.R

library(GenomicRanges)
library(SummarizedExperiment)
library(S4Vectors)

## Helper: build a minimal WHE for testing
.make_test_whe <- function(n_sites = 5, n_samples = 2, with_pairs = FALSE) {
    gr <- GRanges("seg", IRanges::IRanges(seq_len(n_sites) * 100L, width = 1))
    freq_mat  <- matrix(runif(n_sites * n_samples, 0.03, 0.45),
                        nrow = n_sites, ncol = n_samples)
    depth_mat <- matrix(as.integer(runif(n_sites * n_samples, 500, 3000)),
                        nrow = n_sites, ncol = n_samples)
    cd <- if (with_pairs) {
        DataFrame(
            sample_id = c("donor", "recipient"),
            host_id   = c("P1", "P2"),
            role      = c("donor", "recipient"),
            pair_id   = c("pair_1", "pair_1")
        )
    } else {
        DataFrame(sample_id = paste0("S", seq_len(n_samples)))
    }
    WithinHostExperiment(
        assays    = list(altFreq = freq_mat, totalDepth = depth_mat),
        rowRanges = gr,
        colData   = cd
    )
}

# ---- Construction ----

test_that("WithinHostExperiment can be constructed from components", {
    whe <- .make_test_whe()
    expect_s4_class(whe, "WithinHostExperiment")
    expect_true(is(whe, "RangedSummarizedExperiment"))
    expect_equal(nrow(whe), 5L)
    expect_equal(ncol(whe), 2L)
})

test_that("qcPass assay is auto-created as all TRUE", {
    whe <- .make_test_whe()
    expect_true("qcPass" %in% assayNames(whe))
    expect_true(all(assay(whe, "qcPass")))
})

test_that("WithinHostExperiment rejects missing sample_id", {
    gr <- GRanges("seg", IRanges::IRanges(1, width = 1))
    expect_error(
        WithinHostExperiment(
            assays    = list(altFreq = matrix(0.1, ncol = 1)),
            rowRanges = gr,
            colData   = DataFrame(name = "X")
        ),
        "sample_id"
    )
})

test_that("colnames are set from sample_id", {
    whe <- .make_test_whe()
    expect_equal(colnames(assay(whe, "altFreq")), c("S1", "S2"))
})

# ---- Subsetting (inherited) ----

test_that("row subsetting preserves class", {
    whe <- .make_test_whe()
    sub <- whe[1:2, ]
    expect_s4_class(sub, "WithinHostExperiment")
    expect_equal(nrow(sub), 2L)
    expect_equal(ncol(sub), 2L)
})

test_that("column subsetting preserves class", {
    whe <- .make_test_whe()
    sub <- whe[, 1]
    expect_s4_class(sub, "WithinHostExperiment")
    expect_equal(ncol(sub), 1L)
})

# ---- Accessors ----

test_that("qcLog starts empty", {
    whe <- .make_test_whe()
    log <- qcLog(whe)
    expect_s4_class(log, "DataFrame")
    expect_equal(nrow(log), 0L)
})

test_that("qcFilters starts empty", {
    whe <- .make_test_whe()
    expect_equal(length(qcFilters(whe)), 0L)
})

test_that("passedISNV returns all rows when qcPass is all TRUE", {
    whe    <- .make_test_whe()
    passed <- passedISNV(whe)
    expect_equal(nrow(passed), nrow(whe))
})

test_that("passedISNV filters rows with all-FALSE qcPass", {
    whe    <- .make_test_whe(n_sites = 3, n_samples = 1)
    qc_mat <- assay(whe, "qcPass")
    qc_mat[2, ] <- FALSE
    assay(whe, "qcPass") <- qc_mat
    passed <- passedISNV(whe)
    expect_equal(nrow(passed), 2L)
})

# ---- transmissionPairs ----

test_that("transmissionPairs extracts donor-recipient pairs", {
    whe   <- .make_test_whe(n_sites = 3, n_samples = 2, with_pairs = TRUE)
    pairs <- transmissionPairs(whe)
    expect_s4_class(pairs, "DataFrame")
    expect_equal(nrow(pairs), 1L)
    expect_equal(as.character(pairs$donor),     "donor")
    expect_equal(as.character(pairs$recipient), "recipient")
    expect_equal(as.character(pairs$pair_id),   "pair_1")
})

test_that("transmissionPairs returns empty when no role column", {
    whe   <- .make_test_whe()
    pairs <- transmissionPairs(whe)
    expect_equal(nrow(pairs), 0L)
})

test_that("transmissionPairs handles missing pair_id gracefully", {
    gr  <- GRanges("seg", IRanges::IRanges(1:2, width = 1))
    whe <- WithinHostExperiment(
        assays    = list(altFreq = matrix(c(0.1, 0.2), ncol = 1)),
        rowRanges = gr,
        colData   = DataFrame(sample_id = "X", role = "donor",
                              pair_id = NA_character_)
    )
    pairs <- transmissionPairs(whe)
    expect_equal(nrow(pairs), 0L)
})

# ---- show ----

test_that("show method produces expected output", {
    whe <- .make_test_whe()
    expect_output(show(whe),
                  "WithinHostExperiment with 5 variant sites and 2 samples")
    expect_output(show(whe), "assays")
    expect_output(show(whe), "qcLog: 0")
    expect_output(show(whe), "transmission pairs: 0")
})

test_that("show reports transmission pairs when present", {
    whe <- .make_test_whe(n_sites = 3, n_samples = 2, with_pairs = TRUE)
    expect_output(show(whe), "transmission pairs: 1")
})

# ---- .addQcStep ----

test_that(".addQcStep appends to qcLog", {
    whe  <- .make_test_whe()
    whe2 <- WithinHostExperiment:::.addQcStep(
        whe, "depth_filter", "minDepth", "100", 2L, 3L)
    expect_equal(nrow(qcLog(whe2)), 1L)
    expect_equal(qcLog(whe2)$step,      "depth_filter")
    expect_equal(qcLog(whe2)$n_flagged, 2L)

    whe3 <- WithinHostExperiment:::.addQcStep(
        whe2, "freq_filter", "minFreq", "0.03", 1L, 2L)
    expect_equal(nrow(qcLog(whe3)), 2L)
})

# ---- Subsetting preserves custom slots ----

test_that("subsetting preserves qcLog and qcFilters", {
    whe <- .make_test_whe(n_sites = 5, n_samples = 2)
    whe <- flagISNV(whe, ISNVFilter())

    ## Row subset
    sub_r <- whe[1:3, ]
    expect_s4_class(sub_r, "WithinHostExperiment")
    expect_equal(nrow(qcLog(sub_r)), nrow(qcLog(whe)))
    expect_equal(length(qcFilters(sub_r)), length(qcFilters(whe)))
    expect_equal(nrow(sub_r), 3L)

    ## Column subset
    sub_c <- whe[, 1]
    expect_s4_class(sub_c, "WithinHostExperiment")
    expect_equal(nrow(qcLog(sub_c)), nrow(qcLog(whe)))
    expect_equal(ncol(sub_c), 1L)

    ## Combined
    sub_rc <- whe[1:2, 1]
    expect_s4_class(sub_rc, "WithinHostExperiment")
    expect_equal(nrow(sub_rc), 2L)
    expect_equal(ncol(sub_rc), 1L)
    expect_equal(nrow(qcLog(sub_rc)), nrow(qcLog(whe)))
    expect_equal(length(qcFilters(sub_rc)), length(qcFilters(whe)))
})

test_that("subsetting keeps assays, rowRanges and colData in step", {
    data(example_whe, package = "WithinHostExperiment")
    whe <- flagISNV(example_whe, ISNVFilter())
    i <- c(5L, 2L, 9L)
    j <- c("recipient", "donor")
    sub <- whe[i, j]
    expect_true(validObject(sub))
    for (nm in assayNames(whe)) {
        expect_identical(assay(sub, nm), assay(whe, nm)[i, j, drop = FALSE])
    }
    expect_identical(rowRanges(sub), rowRanges(whe)[i])
    expect_identical(colData(sub), colData(whe)[j, , drop = FALSE])
    expect_identical(colnames(sub), as.character(colData(sub)$sample_id))
    expect_identical(metadata(sub), metadata(whe))

    ## logical and negative subscripts select the same sites
    keep <- rep(c(TRUE, FALSE), length.out = nrow(whe))
    expect_identical(whe[keep, ], whe[which(keep), ])
    expect_identical(whe[-(1:3), ], whe[seq(4L, nrow(whe)), ])
})

# ---- Empty objects ----

test_that("an object without sites or without samples stays valid", {
    data(example_whe, package = "WithinHostExperiment")
    whe <- flagISNV(example_whe, ISNVFilter())
    no_sites   <- whe[0, ]
    no_samples <- whe[, 0]
    neither    <- whe[0, 0]
    expect_identical(dim(no_sites), c(0L, ncol(whe)))
    expect_identical(dim(no_samples), c(nrow(whe), 0L))
    expect_identical(dim(neither), c(0L, 0L))
    for (x in list(no_sites, no_samples, neither)) {
        expect_s4_class(x, "WithinHostExperiment")
        expect_true(validObject(x))
        expect_identical(assayNames(x), assayNames(whe))
        expect_identical(qcLog(x), qcLog(whe))
        expect_identical(qcFilters(x), qcFilters(whe))
    }
    expect_identical(colData(no_sites), colData(whe))
    expect_identical(rowRanges(no_samples), rowRanges(whe))
    expect_output(show(no_sites), sprintf(
        "with 0 variant sites and %d samples", ncol(whe)))
    expect_output(show(no_samples), sprintf(
        "with %d variant sites and 0 samples", nrow(whe)))
    expect_identical(dim(passedISNV(no_sites)), c(0L, ncol(whe)))
    expect_identical(nrow(transmissionPairs(no_samples)), 0L)
})

test_that("the constructor accepts zero sites", {
    whe <- WithinHostExperiment(
        assays    = list(altFreq = matrix(numeric(), nrow = 0, ncol = 1)),
        rowRanges = GRanges(),
        colData   = DataFrame(sample_id = "S1"))
    expect_true(validObject(whe))
    expect_identical(dim(whe), c(0L, 1L))
    expect_identical(dim(assay(whe, "qcPass")), c(0L, 1L))
    expect_identical(colnames(whe), "S1")
    flagged <- flagISNV(whe, ISNVFilter())
    expect_identical(dim(flagged), c(0L, 1L))
    expect_identical(qcLog(flagged)$step,
                     c("min_freq_filter", "max_freq_filter"))
    expect_true(all(qcLog(flagged)$n_flagged == 0L))
})

# ---- Dimnames ----

test_that("columns are named by sample_id and rows by a named rowRanges", {
    gr <- GRanges("seg", IRanges::IRanges(c(10, 20, 30), width = 1))
    freq <- cbind(c(0.1, 0.2, 0.3), c(0.15, NA, 0.25))
    whe <- WithinHostExperiment(
        assays    = list(altFreq = freq, totalDepth = matrix(1000L, 3, 2)),
        rowRanges = gr,
        colData   = DataFrame(sample_id = c("a", "b")))
    expect_identical(dimnames(whe), list(NULL, c("a", "b")))
    expect_identical(rownames(colData(whe)), c("a", "b"))
    for (nm in assayNames(whe)) {
        expect_identical(colnames(assay(whe, nm)), c("a", "b"))
    }

    names(gr) <- c("v1", "v2", "v3")
    named <- WithinHostExperiment(
        assays    = list(altFreq = freq),
        rowRanges = gr,
        colData   = DataFrame(sample_id = c("a", "b")))
    expect_identical(dimnames(named), list(c("v1", "v2", "v3"), c("a", "b")))
    sub <- named[c("v3", "v1"), "b"]
    expect_identical(dimnames(sub), list(c("v3", "v1"), "b"))
    expect_identical(unname(assay(sub, "altFreq")[, "b"]), c(0.25, 0.15))
    expect_identical(start(rowRanges(sub)), c(30L, 10L))
})

# ---- Validity ----

test_that("WithinHostExperiment validity rejects invalid qcPass type", {
    gr <- GRanges("seg", IRanges::IRanges(1:3, width = 1))
    whe <- WithinHostExperiment(
        assays    = list(altFreq = matrix(c(0.1, 0.2, 0.3), ncol = 1)),
        rowRanges = gr,
        colData   = DataFrame(sample_id = "S1"))
    ## Corrupt qcPass to numeric (preserve dimnames)
    bad_mat <- matrix(1.0, nrow = 3, ncol = 1,
                      dimnames = list(NULL, "S1"))
    assay(whe, "qcPass", withDimnames = FALSE) <- bad_mat
    expect_error(validObject(whe), "qcPass")
})

test_that("WithinHostExperiment validity rejects non-ISNVFilter in qcFilters", {
    gr <- GRanges("seg", IRanges::IRanges(1:3, width = 1))
    whe <- WithinHostExperiment(
        assays    = list(altFreq = matrix(c(0.1, 0.2, 0.3), ncol = 1)),
        rowRanges = gr,
        colData   = DataFrame(sample_id = "S1"))
    whe@qcFilters <- list("not_a_filter")
    expect_error(validObject(whe), "ISNVFilter")
})

# ---- Replacement methods ----

test_that("qcLog<- and qcFilters<- replacement methods work", {
    whe <- .make_test_whe(n_sites = 3, n_samples = 1)

    new_log <- DataFrame(
        step = "test", parameter = "x", value = "1",
        n_flagged = 0L, n_passed = 3L, timestamp = "now")
    qcLog(whe) <- new_log
    expect_equal(nrow(qcLog(whe)), 1L)
    expect_equal(qcLog(whe)$step, "test")

    qcFilters(whe) <- list(ISNVFilter())
    expect_equal(length(qcFilters(whe)), 1L)
    expect_s4_class(qcFilters(whe)[[1]], "ISNVFilter")
})

# ---- Serialisation ----

test_that("an object is unchanged by saveRDS() and readRDS()", {
    gr <- GRanges("seg", IRanges::IRanges(c(10, 20, 30), width = 1))
    GenomeInfoDb::seqlengths(gr) <- c(seg = 1000L)
    mcols(gr)$ref <- c("A", "C", "G")
    mcols(gr)$alt <- c("G", "T", "A")
    freq  <- cbind(r1 = c(0.10, 0.20, 0.30), r2 = c(0.11, 0.40, NA))
    depth <- matrix(1000L, 3, 2, dimnames = dimnames(freq))
    alt   <- matrix(as.integer(round(freq * depth)), 3, 2,
                    dimnames = dimnames(freq))
    whe <- WithinHostExperiment(
        assays    = list(altFreq = freq, totalDepth = depth, altCount = alt),
        rowRanges = gr,
        colData   = DataFrame(sample_id = c("r1", "r2"),
                              replicate_group = c("g", "g")),
        metadata  = list(run = "x"))
    ## two stored filters, one with a rule of each class
    whe <- flagISNV(whe, ISNVFilter(replicateConc = ConcordanceRule(0.05)))
    whe <- flagISNV(whe, ISNVFilter(replicateConc = ConcordanceRule(
        method = "betabinom", overdispersion = 0.002)))

    path <- tempfile(fileext = ".rds")
    saveRDS(whe, path)
    back <- readRDS(path)
    unlink(path)
    expect_true(validObject(back))
    expect_identical(back, whe)
    expect_identical(qcLog(back), qcLog(whe))
    expect_identical(qcFilters(back), qcFilters(whe))

    ## the restored object can be filtered and subset again
    again <- flagISNV(back, ISNVFilter())
    expect_gt(nrow(qcLog(again)), nrow(qcLog(back)))
    expect_identical(dim(back[1:2, "r2"]), c(2L, 1L))
})

test_that("the shipped example_whe is a valid object", {
    data(example_whe, package = "WithinHostExperiment")
    expect_s4_class(example_whe, "WithinHostExperiment")
    expect_true(validObject(example_whe))
})

# ---- updateObject ----

test_that("updateObject() keeps the class and the QC slots", {
    data(example_whe, package = "WithinHostExperiment")
    whe <- flagISNV(example_whe, ISNVFilter())
    up <- BiocGenerics::updateObject(whe)
    expect_s4_class(up, "WithinHostExperiment")
    expect_true(validObject(up))
    expect_identical(qcLog(up), qcLog(whe))
    expect_identical(qcFilters(up), qcFilters(whe))
    for (nm in assayNames(whe)) {
        expect_identical(assay(up, nm), assay(whe, nm))
    }
    expect_identical(rowRanges(up), rowRanges(whe))
    expect_identical(colData(up), colData(whe))
})
