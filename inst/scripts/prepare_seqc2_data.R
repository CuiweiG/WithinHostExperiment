#!/usr/bin/env Rscript
## prepare_seqc2_data.R
##
## Fetches the inputs of the SEQC2 part of the replicate concordance
## benchmark from figshare and checks every file against the checksum
## recorded in inst/scripts/real_data/seqc2_inputs_md5.csv. They go to
## inst/scripts/real_data/seqc2/, which git ignores: the three files are
## compressed, 11 MB together, and kept by figshare at fixed addresses
## with published checksums, so they are fetched rather than committed.
##
## 1. ROC2.tar.gz: the calls of the Roche AVENIO ctDNA Expanded Kit (ROC2)
##    in the liquid-biopsy study of the SEQC2 Oncopanel Sequencing Working
##    Group (Deveson et al. 2021), 72 VCFs, four libraries for each of 18
##    conditions, with the assay's target regions (ROC2.bed).
##    Source: https://doi.org/10.6084/m9.figshare.13412303.v1 (CC BY 4.0)
##
## 2. KnownPositives_hg19ToHg38.vcf.gz and KnownNegatives_hg38.bed.gz: the
##    variants of the study's reference sample (Sample A), each with its
##    frequency, and the regions in which it has none (Jones et al. 2021),
##    both on hg38.
##    Source: https://doi.org/10.6084/m9.figshare.13511829.v4 (CC BY 4.0)
##
## The recorded checksums are the ones figshare publishes, taken on the
## raw bytes. The files are binary and never pass through git, so the
## carriage returns that validation_inputs_md5.csv leaves out of its
## checksums cannot arise here. A file already present with its recorded
## checksum is not fetched again, and a download is checked before it
## replaces anything.
##
## Run from the package root of a clone. Needs network access. The files it
## writes are kept out of the built package by .Rbuildignore.

if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] !=
        "WithinHostExperiment")
    stop("Run this script from the WithinHostExperiment package root.")

DATA <- file.path("inst", "scripts", "real_data")
SEQC2 <- file.path(DATA, "seqc2")
md5_file <- file.path(DATA, "seqc2_inputs_md5.csv")
dir.create(SEQC2, showWarnings = FALSE, recursive = TRUE)

inputs <- utils::read.csv(md5_file, stringsAsFactors = FALSE)
stopifnot(identical(names(inputs), c("file", "url", "md5")),
          all(dirname(inputs$file) == gsub("\\\\", "/", SEQC2)))

## The largest file is 7.7 MB; R's default of 60 seconds is too short on
## a slow line
options(timeout = max(600, getOption("timeout")))
md5_raw <- function(files) unname(tools::md5sum(files))

for (i in seq_len(nrow(inputs))) {
    f <- inputs$file[i]
    if (file.exists(f) && md5_raw(f) == inputs$md5[i]) {
        message("Already present: ", f)
        next
    }
    tmp <- tempfile()
    utils::download.file(inputs$url[i], tmp, mode = "wb", quiet = TRUE)
    got <- md5_raw(tmp)
    if (got != inputs$md5[i]) {
        unlink(tmp)
        stop("The download of ", f, " has checksum ", got,
             ", not the recorded ", inputs$md5[i], ".")
    }
    if (!file.copy(tmp, f, overwrite = TRUE))
        stop("Could not write ", f, ".")
    unlink(tmp)
    message("Fetched: ", f)
}
message("All ", nrow(inputs), " files match ", md5_file, ".")
