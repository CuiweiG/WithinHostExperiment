# tests/testthat/test-deprecated.R
# Deprecated names keep working, with a warning that names the new one

test_that("asViralBottleneckInput() is deprecated for the new name", {
    vcf1 <- system.file("extdata", "test_donor.vcf",
                        package = "WithinHostExperiment")
    vcf2 <- system.file("extdata", "test_recipient.vcf",
                        package = "WithinHostExperiment")
    whe <- readWithinHost(c(vcf1, vcf2),
        colData = S4Vectors::DataFrame(
            sample_id = c("donor", "recipient"),
            role      = c("donor", "recipient"),
            pair_id   = c("p1", "p1")),
        caller = "ivar")
    new <- donorVariantFrequencies(whe, pairId = "p1")
    expect_s3_class(new, "data.frame")
    expect_identical(colnames(new), c("pos", "donor_freq", "recipient_freq"))
    expect_true(nrow(new) > 0L)
    expect_no_warning(donorVariantFrequencies(whe, pairId = "p1"))
    ## the old name warns, names the new one, and returns the same table
    expect_warning(old <- asViralBottleneckInput(whe, pairId = "p1"),
                   "donorVariantFrequencies", class = "deprecatedWarning")
    expect_identical(old, new)
    ## every argument is passed on
    expect_identical(
        suppressWarnings(asViralBottleneckInput(whe, pairId = "p1",
            threshold = 0.2, usePassedOnly = FALSE)),
        donorVariantFrequencies(whe, pairId = "p1", threshold = 0.2,
                                usePassedOnly = FALSE))
    expect_true(nrow(donorVariantFrequencies(whe, pairId = "p1",
                                             threshold = 0.2)) < nrow(new))
})
