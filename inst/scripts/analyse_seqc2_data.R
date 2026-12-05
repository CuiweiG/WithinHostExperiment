#!/usr/bin/env Rscript
## analyse_seqc2_data.R
##
## The replicate concordance test on libraries whose content is known: the
## liquid-biopsy reference samples of the SEQC2 Oncopanel Sequencing
## Working Group (Deveson et al. 2021; the data are described by Gong et
## al. 2022), as three of the study's laboratories sequenced them with the
## Roche AVENIO ctDNA Expanded Kit, the assay that the deposit names ROC2.
##
## Sample A, DNA pooled from ten cancer cell lines, was mixed into Sample
## B, DNA of a cell line from a normal individual, at 20% (Df) and at 4%
## (Ef), and the mixtures were fragmented. Each laboratory made four
## libraries of each of six combinations of sample and input: Sample B
## itself (Bf), Df and Ef from 25 ng of DNA, Ef also from 10 ng, Ef with
## a synthetic spike-in control from 50 ng (EfIS), and Ef suspended in
## synthetic plasma and extracted from it (Ep, 25 ng).
##
## Sample A's variants, listed with their frequencies by Jones et al.
## (2021), are the truth: one inside the panel that no Sample B library
## calls is a minor variant of every diluted library, at one frequency in
## the four libraries of a condition, so the share of such pairs that a
## criterion flags is its error rate on genuine variants. Sample B's own
## variants, which every one of its libraries calls, are held at one
## frequency by the libraries of a condition as well, near one half or
## near fixation. A site outside the list that lies where Sample A has no
## variant is not Sample A's; the calls across libraries show some of
## these to be Sample B's own or the spike-in, and leave the others
## undecided between a variant of Sample B at a low frequency and an
## error.
##
## The four libraries of a condition are tested as two pairs, LIB1 with
## LIB2 and LIB3 with LIB4, and once as a group of four, which also gives
## the test of each of its six pairs. A pair is tested with the
## overdispersion that the genuine minor variants gave at the same sample
## and input in the other two laboratories, or with the robust estimate,
## as a user without the truth would have it. Sample B's own variants are
## tested once more with the value that their own kind gave there.
##
## The same variants give pairs that do differ: a library of the 20%
## dilution with the library of the same number of the 4% dilution, both
## from 25 ng at one laboratory. The share of those pairs that a criterion
## flags is its sensitivity to a difference of about five-fold.
##
## Run from the package root of a clone, after prepare_seqc2_data.R:
##   Rscript inst/scripts/analyse_seqc2_data.R
##   Rscript inst/scripts/analyse_seqc2_data.R --workers=8
##
## Outputs, in inst/scripts/concordance_benchmark and not in the built
## package:
##   benchmark_values/seqc2_values.csv   every number that
##                                       benchmark_results.md quotes
##                                       from these data and no table holds
##   benchmark_values/seqc2_*.csv        the tables behind them
##   benchmark_values/seqc2_session.txt  inputs' checksums, hardware,
##                                       sessionInfo()
## The figure of these data, figures/seqc2.png, is drawn from the tables by
## plot_concordance_benchmark.R.

suppressPackageStartupMessages({
    library(parallel)
    library(S4Vectors)
    library(SummarizedExperiment)
    library(GenomicRanges)
})
if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] !=
        "WithinHostExperiment")
    stop("Run this script from the WithinHostExperiment package root.")
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))
## Names are sorted as in the C locale, here and on the workers. The order
## of the libraries and sites decides the order of the jobs and rows, and
## with it the seed of each resampling, so the locale of the machine must
## not enter.
invisible(Sys.setlocale("LC_COLLATE", "C"))

args <- commandArgs(trailingOnly = TRUE)
hit <- grep("^--workers=", args, value = TRUE)
workers <- if (length(hit))
    suppressWarnings(as.integer(sub("^--workers=", "", hit[1L]))) else
    max(1L, min(detectCores(logical = FALSE) - 2L, 32L), na.rm = TRUE)
unknown <- grep("^--workers=", args, invert = TRUE, value = TRUE)
if (length(unknown))
    stop("Unknown argument(s): ", paste(unknown, collapse = " "))
if (is.na(workers) || workers < 1L)
    stop("--workers takes a whole number of at least 1.")

ROOT <- normalizePath(".")
DATA <- file.path("inst", "scripts", "real_data")
SEQC2 <- file.path(DATA, "seqc2")
VALUES <- file.path("inst", "scripts", "concordance_benchmark",
                    "benchmark_values")
dir.create(VALUES, showWarnings = FALSE, recursive = TRUE)
SEED <- 20261128L
## The assay has no fixed floor. In the settings with one, calls below
## 0.5% are dropped and the floor is given as the detection limit.
FLOOR <- 0.005
ALPHA <- 0.05
## Resamples behind the intervals of the overdispersion that the notes
## quote, and behind those of a share flagged
N_BOOT <- 1000L
N_RESAMPLE <- 2000L
## The fixed tolerances the test is set against, in frequency; the second
## is the package's default
TOLERANCES <- c(0.02, 0.05)
started <- Sys.time()

## ---- Inputs and their checksums ---------------------------------------------

recorded <- utils::read.csv(file.path(DATA, "seqc2_inputs_md5.csv"),
                            stringsAsFactors = FALSE)
inputs <- recorded$file
if (!all(file.exists(inputs)))
    stop("Missing input data: ",
         paste(inputs[!file.exists(inputs)], collapse = ", "),
         ". Run inst/scripts/prepare_seqc2_data.R first.")
md5 <- unname(tools::md5sum(inputs))
if (any(md5 != recorded$md5))
    stop("An input differs from its recorded checksum: ",
         paste(inputs[md5 != recorded$md5], collapse = ", "))

values <- data.frame(part = character(), quantity = character(),
                     value = character(), stringsAsFactors = FALSE)
record <- function(part, quantity, value) {
    values[nrow(values) + 1L, ] <<- list(part, quantity,
                                         format(value, digits = 12))
    invisible(value)
}
save_csv <- function(x, name)
    utils::write.csv(x, file.path(VALUES, paste0("seqc2_", name, ".csv")),
                     row.names = FALSE)
wilson <- function(x, n, conf = 0.95) {
    z <- stats::qnorm(1 - (1 - conf) / 2)
    phat <- x / n
    denom <- 1 + z^2 / n
    centre <- (phat + z^2 / (2 * n)) / denom
    half <- z * sqrt(phat * (1 - phat) / n + z^2 / (4 * n^2)) / denom
    ## the limits are 0 and 1 at the ends, where rounding leaves a hair
    data.frame(estimate = phat,
               lower = ifelse(x == 0, 0, pmax(0, centre - half)),
               upper = ifelse(x == n, 1, pmin(1, centre + half)))
}
## Overlaps between ranges whose chromosome lists differ; the warning that
## one list lacks a chromosome of the other says nothing here
hits <- function(x, y) suppressWarnings(overlapsAny(x, y))
positions <- function(chrom, pos) GRanges(chrom, IRanges(pos, width = 1L))

## ---- The calls --------------------------------------------------------------

ex <- file.path(tempdir(), "seqc2")
dir.create(ex, showWarnings = FALSE)
## R's own reader of the archive, so that every system unpacks it alike;
## it warns of the extended headers that it then reads
withCallingHandlers(
    utils::untar(file.path(SEQC2, "ROC2.tar.gz"), exdir = ex,
                 tar = "internal"),
    warning = function(w)
        if (grepl("pax extended headers", conditionMessage(w)))
            invokeRestart("muffleWarning"))

## An INFO field of each record, NA where the record lacks it
info_chr <- function(info, key) {
    hit <- grepl(paste0("(^|;)", key, "="), info)
    out <- rep(NA_character_, length(info))
    out[hit] <- sub(paste0("^.*?(^|;)", key, "=([^;]+).*$"), "\\2",
                    info[hit], perl = TRUE)
    out
}
info_num <- function(info, key) as.numeric(info_chr(info, key))
## The files are block-gzipped; gzfile() reads every block
read_vcf_lines <- function(path) {
    con <- gzfile(path, "rt")
    on.exit(close(con))
    x <- readLines(con)
    x[!startsWith(x, "#") & nzchar(x)]
}
read_calls <- function(path) {
    f <- strsplit(read_vcf_lines(path), "\t", fixed = TRUE)
    g <- function(i) vapply(f, function(r) r[[i]], character(1))
    info <- g(8L)
    data.frame(file = sub("\\.vcf\\.gz$", "", basename(path)),
               chrom = g(1L), pos = as.integer(g(2L)), ref = g(4L),
               alt = g(5L), filter = g(7L), dp = info_num(info, "DP"),
               altdp = info_num(info, "ALTDP"), af = info_num(info, "AF"),
               dp2 = info_num(info, "DP2"), stringsAsFactors = FALSE)
}
vcfs <- sort(list.files(file.path(ex, "ROC2"), pattern = "\\.vcf\\.gz$",
                        full.names = TRUE))
calls <- do.call(rbind, lapply(vcfs, read_calls))
## What follows rests on these: every call is a substitution that passed
## the assay's filters, once per library, and AF is ALTDP over DP
stopifnot(length(vcfs) == 72L,
          !anyNA(calls[, c("dp", "altdp", "af")]),
          all(calls$filter == "PASS"),
          all(nchar(calls$ref) == 1L), all(nchar(calls$alt) == 1L),
          !anyDuplicated(calls[, c("file", "chrom", "pos", "alt")]),
          all(abs(calls$af - calls$altdp / calls$dp) < 1e-5))
record("data", "VCF files", length(vcfs))
record("data", "calls", nrow(calls))
record("data", "lowest frequency called", min(calls$altdp / calls$dp))

libs <- data.frame(file = sub("\\.vcf\\.gz$", "", basename(vcfs)),
                   stringsAsFactors = FALSE)
libs$cond <- sub("_LIB[0-9]+$", "", libs$file)
libs$lib <- sub("^.*_(LIB[0-9]+)$", "\\1", libs$file)
libs$sample <- sub("^Sample([A-Za-z]+)_ROC2_.*$", "\\1", libs$file)
libs$lab <- sub("^.*_(ST[0-9]+)_.*$", "\\1", libs$file)
libs$input <- as.integer(sub("^.*_([0-9]+)ng_.*$", "\\1", libs$file))
libs$level <- paste(libs$sample, libs$input)
libs$pair <- paste(libs$cond,
                   ifelse(libs$lib %in% c("LIB1", "LIB2"), "a", "b"))
stopifnot(all(table(libs$cond) == 4L), all(table(libs$pair) == 2L),
          setequal(libs$lib, paste0("LIB", 1:4)),
          length(unique(libs$lab)) == 3L,
          length(unique(libs$level)) == 6L)
record("data", "conditions", length(unique(libs$cond)))
CONDS <- unique(libs$cond)
LEVELS <- unique(libs$level)
PAIRS <- unique(libs$pair)
cond_of <- unique(libs[, c("cond", "sample", "lab", "input", "level")])
rownames(cond_of) <- cond_of$cond
pair_of <- unique(libs[, c("pair", "cond", "sample", "lab", "input",
                           "level")])
rownames(pair_of) <- pair_of$pair
## The pairs that differ: at each laboratory, library i of the 20%
## dilution with library i of the 4% dilution, both from 25 ng
UNLIKE_LEVELS <- c("Df 25", "Ef 25")
libs$unlike <- ifelse(libs$level %in% UNLIKE_LEVELS,
                      paste(libs$lab, libs$lib, "Df with Ef"), NA_character_)
unlike_of <- do.call(rbind, lapply(
    split(libs[!is.na(libs$unlike), ], libs$unlike[!is.na(libs$unlike)]),
    function(d) data.frame(
        pair = d$unlike[1L], cond = d$unlike[1L], sample = "Df, Ef",
        lab = d$lab[1L], level = paste(UNLIKE_LEVELS, collapse = ", "),
        cond_df = d$cond[d$sample == "Df"], cond_ef = d$cond[d$sample == "Ef"],
        stringsAsFactors = FALSE)))
rownames(unlike_of) <- unlike_of$pair
UNLIKE <- unlike_of$pair
stopifnot(all(table(libs$unlike) == 2L), length(UNLIKE) == 12L)

key <- function(d) paste(d$chrom, d$pos, d$ref, d$alt, sep = ":")
m <- match(calls$file, libs$file)
calls$key <- key(calls)
calls$sample <- libs$sample[m]
calls$level <- libs$level[m]

## ---- The truth --------------------------------------------------------------

bed <- utils::read.delim(file.path(ex, "ROC2", "ROC2.bed"), header = FALSE,
                         stringsAsFactors = FALSE)
panel <- reduce(GRanges(bed[[1L]], IRanges(bed[[2L]] + 1L, bed[[3L]])))
record("data", "panel bases", sum(as.numeric(width(panel))))

kf <- strsplit(read_vcf_lines(file.path(
    SEQC2, "KnownPositives_hg19ToHg38.vcf.gz")), "\t", fixed = TRUE)
kinfo <- vapply(kf, `[`, "", 8L)
## CAT is the list's own class of a variant, Class-1 or Class-2, and TYPE
## its kind: SNV, MNV, INDEL or TBD
kp <- data.frame(chrom = vapply(kf, `[`, "", 1L),
                 pos = as.integer(vapply(kf, `[`, "", 2L)),
                 ref = vapply(kf, `[`, "", 4L),
                 alt = vapply(kf, `[`, "", 5L),
                 vaf = info_num(kinfo, "VAF"),
                 cat = info_chr(kinfo, "CAT"),
                 type = info_chr(kinfo, "TYPE"),
                 stringsAsFactors = FALSE)
rm(kf, kinfo)
stopifnot(nrow(kp) == 42317L, !anyNA(kp$vaf), !anyNA(kp$cat),
          !anyNA(kp$type))
kp <- kp[hits(positions(kp$chrom, kp$pos), panel), ]
record("data", "known positives inside the panel", nrow(kp))
kp <- kp[nchar(kp$ref) == 1L & nchar(kp$alt) == 1L, ]
record("data", "substitutions among them", nrow(kp))
kp$key <- key(kp)

## A known positive called in every Sample B library is present in both
## samples; one called in none is Sample A's alone, a minor variant of the
## diluted samples
bf <- libs$file[libs$sample == "Bf"]
n_bf <- table(factor(calls$key[calls$file %in% bf], levels = kp$key))
stopifnot(all(n_bf %in% c(0L, length(bf))))
kp$class <- ifelse(kp$key %in% names(n_bf)[n_bf == length(bf)], "shared",
                   "A only")
record("data", "known positives called in every Sample B library",
       sum(kp$class == "shared"))
record("data", "known positives called in no Sample B library",
       sum(kp$class == "A only"))
## How the list itself describes Sample A's own variants, and how many of
## them lie next to another, where two entries may be one event
ao <- kp[kp$class == "A only", ]
for (k in sort(unique(ao$cat)))
    record("data", paste("Sample A's own variants,", k), sum(ao$cat == k))
for (k in sort(unique(ao$type)))
    record("data", paste("Sample A's own variants, type", k),
           sum(ao$type == k))
ao <- ao[order(ao$chrom, ao$pos), ]
record("data", "Sample A's own variants next to another",
       sum(vapply(seq_len(nrow(ao)), function(i)
           any(ao$chrom == ao$chrom[i] & abs(ao$pos - ao$pos[i]) == 1L),
           logical(1))))
CLASS_1 <- kp$key[kp$cat == "Class-1"]
a_calls <- calls[calls$key %in% kp$key[kp$class == "A only"], ]
ratio <- tapply(a_calls$af / kp$vaf[match(a_calls$key, kp$key)],
                a_calls$sample, stats::median)
ratio <- stats::setNames(as.vector(ratio), names(ratio))
for (s in names(ratio))
    record("data", paste("median frequency over Sample A's,", s),
           ratio[[s]])
## The frequency a variant of Sample A is expected to have in a diluted
## sample, from its frequency in Sample A and the median ratio above, in
## bands. The pairs of one condition are placed by the frequency expected
## in their own sample, the pairs of two dilutions by the one expected in
## the 20% dilution.
BAND_LIMITS <- c(0, 0.005, 0.01, 0.02, 0.05, 1)
BANDS <- c("up to 0.5%", "0.5% to 1%", "1% to 2%", "2% to 5%", "above 5%")
band_of <- function(vaf_a)
    as.character(cut(vaf_a * ratio[["Df"]], BAND_LIMITS, labels = BANDS))
band_stratum <- function(b) paste("expected in the 20% dilution,", b)
OWN_LIMITS <- c(0, 0.002, 0.005, 0.01, 0.02, 0.05, 1)
OWN_BANDS <- c("up to 0.2%", "0.2% to 0.5%", "0.5% to 1%", "1% to 2%",
               "2% to 5%", "above 5%")
expected_own <- function(vaf_a, sample) vaf_a * unname(ratio[sample])
own_band_of <- function(expected)
    as.character(cut(expected, OWN_LIMITS, labels = OWN_BANDS))
own_stratum <- function(b) paste("expected in its own sample,", b)

## The calls outside the known positives. A site called in every Sample B
## library is Sample B's own variant ("B only"); one called in at least
## SPIKE_MIN of the twelve libraries at 50 ng and in at most SPIKE_ELSE
## of the 48 other diluted libraries is the spike-in of those libraries.
## One inside the known negatives of Sample A and neither of these is
## "negative": Sample A has no variant there, so a call is an error or
## a variant of Sample B that not all of its libraries called. The rest
## are of unknown status.
SPIKE_MIN <- 10L
SPIKE_ELSE <- 2L
kn <- utils::read.delim(gzfile(file.path(SEQC2,
                                         "KnownNegatives_hg38.bed.gz")),
                        header = FALSE, stringsAsFactors = FALSE)
known_neg <- reduce(GRanges(kn[[1L]], IRanges(kn[[2L]] + 1L, kn[[3L]])))
rm(kn)
record("data", "panel bases inside the known negatives",
       sum(as.numeric(width(suppressWarnings(intersect(panel, known_neg))))))
out <- calls[!calls$key %in% kp$key, ]
out_keys <- unique(out$key)
n_libs <- function(samples) {
    x <- out[out$sample %in% samples, ]
    n <- tapply(x$file, x$key, function(z) length(unique(z)))[out_keys]
    n[is.na(n)] <- 0
    as.vector(n)
}
n_b <- n_libs("Bf")
n_is <- n_libs("EfIS")
n_rest <- n_libs(c("Df", "Ef", "Ep"))
stopifnot(sum(libs$sample %in% c("Df", "Ef", "Ep")) == 48L)
B_ONLY <- out_keys[n_b == length(bf)]
SPIKE <- setdiff(out_keys[n_is >= SPIKE_MIN & n_rest <= SPIKE_ELSE], B_ONLY)
first <- out[match(out_keys, out$key), ]
in_neg <- out_keys[hits(positions(first$chrom, first$pos), known_neg)]
NEGATIVE <- setdiff(in_neg, c(B_ONLY, SPIKE))
class_of <- function(k)
    ifelse(k %in% kp$key, kp$class[match(k, kp$key)],
    ifelse(k %in% B_ONLY, "B only",
    ifelse(k %in% SPIKE, "spike-in",
    ifelse(k %in% NEGATIVE, "negative", "unknown"))))
calls$class <- class_of(calls$key)
record("data", "sites outside the known positives", length(out_keys))
for (cl_ in c("B only", "spike-in", "negative", "unknown")) {
    record("data", paste("sites outside the known positives:", cl_),
           sum(class_of(out_keys) == cl_))
    record("data", paste("median frequency of the calls:", cl_),
           stats::median(calls$af[calls$class == cl_]))
}
record("data", "spike-in: least libraries at 50 ng calling a site",
       SPIKE_MIN)
record("data", "spike-in: most other diluted libraries calling a site",
       SPIKE_ELSE)
## How far that set rests on the two numbers of the rule: its sites that
## any library not at 50 ng called, and its size had another number of
## the twelve libraries been asked for
record("data", "spike-in sites called in a library not at 50 ng",
       sum((n_rest + n_b)[match(SPIKE, out_keys)] > 0))
for (k in 8:12)
    record("data", sprintf(
        "spike-in sites if called in at least %d libraries at 50 ng", k),
        length(setdiff(out_keys[n_is >= k & n_rest <= SPIKE_ELSE],
                       B_ONLY)))
## The called sites that lie outside the target regions of the deposit
site1 <- calls[!duplicated(calls$key), ]
off_target <- site1$key[!hits(positions(site1$chrom, site1$pos), panel)]
record("data", "called sites", nrow(site1))
record("data", "called sites outside the target regions",
       length(off_target))
record("data", "calls at sites outside the target regions",
       sum(calls$key %in% off_target))
for (cl_ in c("A only", "shared", "B only", "spike-in", "negative",
              "unknown"))
    record("data", paste("called sites outside the target regions:", cl_),
           sum(class_of(off_target) == cl_))
## The negative sites by the libraries that called them: how many Sample B
## libraries, how many libraries in all, and the sites that recur
neg <- data.frame(id = NEGATIVE, stringsAsFactors = FALSE)
neg$libraries <- as.vector(table(factor(
    calls$key[calls$key %in% NEGATIVE], levels = NEGATIVE)))
neg$sample_b_libraries <- n_b[match(NEGATIVE, out_keys)]
neg$laboratories <- vapply(NEGATIVE, function(k)
    length(unique(libs$lab[match(calls$file[calls$key == k], libs$file)])),
    integer(1))
neg$lowest_frequency <- vapply(NEGATIVE, function(k)
    min(calls$af[calls$key == k]), numeric(1))
neg$highest_frequency <- vapply(NEGATIVE, function(k)
    max(calls$af[calls$key == k]), numeric(1))
neg <- neg[order(-neg$libraries, neg$id), ]
record("negative", "sites called by one library alone",
       sum(neg$libraries == 1L))
record("negative", "sites called by some but not all Sample B libraries",
       sum(neg$sample_b_libraries > 0L))
record("negative", "sites called by ten libraries or more",
       sum(neg$libraries >= 10L))
## A site of the spike-in that fell short of the rule would be called in
## the libraries at 50 ng and in no other
only_is <- out_keys[n_is > 0 & n_b + n_rest == 0]
record("negative", "sites called in libraries at 50 ng alone",
       sum(NEGATIVE %in% only_is))
record("data", "unknown sites called in libraries at 50 ng alone",
       sum(class_of(only_is) == "unknown"))
save_csv(neg, "negative_sites")
per_lib <- table(factor(out$file, levels = libs$file))
is_efis <- libs$sample == "EfIS"
record("data", "calls outside the known positives, EfIS library, fewest",
       min(per_lib[is_efis]))
record("data", "calls outside the known positives, EfIS library, most",
       max(per_lib[is_efis]))
record("data", "calls outside the known positives, other library, fewest",
       min(per_lib[!is_efis]))
record("data", "calls outside the known positives, other library, most",
       max(per_lib[!is_efis]))
for (L in LEVELS)
    record("depth", paste("median depth of the calls,", L),
           stats::median(calls$dp[calls$level == L]))
## Each call carries a second pair of depths as well, which the files'
## header describes as of high-confidence reads and nothing here uses
record("depth", "calls with a second depth", sum(!is.na(calls$dp2)))
for (L in LEVELS)
    record("depth", paste("median second depth of the calls,", L),
           stats::median(calls$dp2[calls$level == L], na.rm = TRUE))

## ---- Objects ----------------------------------------------------------------

## The libraries of a grouping in one object: every substitution among the
## known positives or called in them, with a library's reads where it
## called the site and nothing where it did not. With a floor, a call is
## kept when its count reaches the floor as the package counts it. The
## libraries without a group are left out.
build <- function(floor = NA_real_, group = libs$pair) {
    lb <- libs[!is.na(group), ]
    cl <- calls[calls$file %in% lb$file, ]
    if (!is.na(floor))
        cl <- cl[cl$altdp >= ceiling(cl$dp * floor - 1e-9), ]
    sites <- unique(rbind(kp[, c("chrom", "pos", "ref", "alt")],
                          cl[, c("chrom", "pos", "ref", "alt")]))
    sites <- sites[order(sites$chrom, sites$pos, sites$alt), ]
    sites$key <- key(sites)
    dims <- list(sites$key, lb$file)
    dep <- matrix(NA_real_, nrow(sites), nrow(lb), dimnames = dims)
    alt <- matrix(NA_integer_, nrow(sites), nrow(lb), dimnames = dims)
    ij <- cbind(match(cl$key, sites$key), match(cl$file, lb$file))
    dep[ij] <- cl$dp
    alt[ij] <- as.integer(cl$altdp)
    WithinHostExperiment(
        assays = list(altFreq = alt / dep, totalDepth = dep,
                      altCount = alt),
        rowRanges = GRanges(sites$chrom, IRanges(sites$pos, width = 1L),
                            ref = sites$ref, alt = sites$alt,
                            id = sites$key, class = class_of(sites$key),
                            vaf_a = kp$vaf[match(sites$key, kp$key)]),
        colData = DataFrame(sample_id = lb$file,
                            replicate_group = group[!is.na(group)],
                            cond = lb$cond, sample = lb$sample,
                            lab = lb$lab, level = lb$level,
                            row.names = lb$file))
}
objects <- list("no floor" = build(), "floor 0.5%" = build(FLOOR),
                "no floor, four" = build(group = libs$cond),
                "floor 0.5%, four" = build(FLOOR, libs$cond),
                "no floor, unlike" = build(group = libs$unlike),
                "floor 0.5%, unlike" = build(FLOOR, libs$unlike))
settings <- data.frame(
    setting = c("no floor", "floor 0.5%", "floor 0.5%, one call enough"),
    object = c("no floor", "floor 0.5%", "floor 0.5%"),
    limit = c(NA, FLOOR, FLOOR), both = c(TRUE, TRUE, FALSE),
    stringsAsFactors = FALSE)
setting_of <- function(s) settings[settings$setting == s, ]
called_rows <- function(w) w[rowSums(!is.na(assay(w, "altFreq"))) > 0L, ]
## The genuine sites of some libraries: Sample A's own variants in the
## diluted samples, and in Sample B the known positives it shares
genuine <- function(w, keep) {
    rc <- rowRanges(w)$class
    a <- w[rc == "A only", w$sample != "Bf" & keep]
    b <- w[rc == "shared", w$sample == "Bf" & keep]
    if (ncol(a) && ncol(b)) stop("genuine(): mixed samples")
    called_rows(if (ncol(a)) a else b)
}
## Sample B's own variants in some libraries, whether Sample A carries
## them too or not: every library holds them near one half or near
## fixation
B_CLASSES <- c("shared", "B only")
sample_b <- function(w, keep)
    called_rows(w[rowRanges(w)$class %in% B_CLASSES, keep])
## The site-pairs an estimate could use
offered <- function(w, both) {
    f <- !is.na(assay(w, "altFreq"))
    sum(vapply(unique(w$replicate_group), function(g) {
        k <- rowSums(f[, w$replicate_group == g, drop = FALSE])
        sum(if (both) k >= 2L else k >= 1L)
    }, numeric(1)))
}
## The mean frequency of a site over the libraries that called it, which
## places the variants that Sample B carries near one half or near
## fixation
w0 <- objects[["no floor"]]
mean_freq <- stats::setNames(rowMeans(assay(w0, "altFreq"), na.rm = TRUE),
                             rowRanges(w0)$id)

## ---- A cluster --------------------------------------------------------------

message(sprintf("%d workers", workers))
cl <- makeCluster(workers)
on.exit(stopCluster(cl), add = TRUE)
clusterExport(cl, "ROOT")
invisible(clusterEvalQ(cl, {
    suppressPackageStartupMessages(pkgload::load_all(ROOT, quiet = TRUE))
    invisible(Sys.setlocale("LC_COLLATE", "C"))
    NULL
}))
## One estimate or test on a worker; warnings are kept, not shown
run_job <- function(job) {
    set.seed(job$seed)
    warned <- character()
    out <- withCallingHandlers({
        if (job$task == "test") {
            res <- as.data.frame(calcReplicateConcordance(
                job$whe, overdispersion = job$rho,
                detectionLimit = job$limit, requireBothDetected = job$both))
            rr <- SummarizedExperiment::rowRanges(job$whe)
            res$id <- rr$id[res$site]
            res$class <- rr$class[res$site]
            res$vaf_a <- rr$vaf_a[res$site]
            res$site <- NULL
            res
        } else {
            as.data.frame(estimateOverdispersion(
                job$whe, method = job$method, detectionLimit = job$limit,
                requireBothDetected = job$both, nBoot = job$n_boot))
        }
    }, warning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
    list(out = out, warnings = warned)
}
## The jobs on the workers, largest first, each with its own seed
run_jobs <- function(jobs, offset) {
    for (i in seq_along(jobs)) jobs[[i]]$seed <- offset + i
    size <- vapply(jobs, function(j) sum(!is.na(assay(j$whe, "altFreq"))),
                   numeric(1))
    ord <- order(size, decreasing = TRUE)
    res <- parLapplyLB(cl, jobs[ord], run_job, chunk.size = 1L)
    res[order(ord)]
}

## ---- The overdispersion -----------------------------------------------------
##
## other laboratories  the genuine sites of a condition's sample and input
##                     at the other two laboratories, to test it with
## Sample B's variants, other laboratories
##                     Sample B's own variants at the same sample and
##                     input at the other two laboratories, to test those
##                     variants with
## level               the genuine sites of a sample and input at all three
##                     laboratories, with a percentile interval from
##                     resampling pairs
## robust, level       the robust estimate from every call of a sample and
##                     input
## robust, all calls   the robust estimate from every call
## diluted samples     the genuine sites of the five diluted samples
## spike-in            the spike-in sites of the 50 ng libraries, a second
##                     set of genuine minor variants
## negative, B only, shared near one half, shared near fixation
##                     the sites of these classes in every library, without
##                     a floor

B_RULE <- "Sample B's variants, other laboratories"
jobs <- list()
add_job <- function(setting, kind, unit, method, n_boot, whe) {
    st <- setting_of(setting)
    if (offered(whe, st$both) < 20L) {
        message("Too few pairs for ", kind, ", ", unit, " (", setting, ")")
        return(invisible(NULL))
    }
    jobs[[length(jobs) + 1L]] <<- list(
        task = "estimate", setting = setting, kind = kind, unit = unit,
        method = method, n_boot = n_boot, limit = st$limit,
        both = st$both, whe = whe)
}
for (s in settings$setting) {
    w <- objects[[setting_of(s)$object]]
    for (C in CONDS)
        add_job(s, "other laboratories", C, "likelihood", 0L,
                genuine(w, w$level == cond_of[C, "level"] & w$cond != C))
    if (!setting_of(s)$both) next
    for (C in CONDS)
        add_job(s, B_RULE, C, "likelihood", 0L,
                sample_b(w, w$level == cond_of[C, "level"] & w$cond != C))
    for (L in LEVELS) {
        add_job(s, "level", L, "likelihood", N_BOOT,
                genuine(w, w$level == L))
        add_job(s, "robust, level", L, "robust", 0L,
                called_rows(w[, w$level == L]))
    }
    add_job(s, "robust, all calls", "all", "robust", 0L,
            called_rows(w))
    add_job(s, "diluted samples", "all", "likelihood", 0L,
            genuine(w, w$sample != "Bf"))
    add_job(s, "spike-in", "EfIS 50", "likelihood", N_BOOT,
            called_rows(w[rowRanges(w)$class == "spike-in",
                          w$level == "EfIS 50"]))
}
rc0 <- rowRanges(w0)$class
for (k in c("negative", "B only"))
    add_job("no floor", k, "all", "likelihood", 0L,
            called_rows(w0[rc0 == k, ]))
add_job("no floor", "shared near one half", "all", "likelihood", 0L,
        called_rows(w0[rc0 == "shared" & mean_freq < 0.8, ]))
add_job("no floor", "shared near fixation", "all", "likelihood", 0L,
        called_rows(w0[rc0 == "shared" & mean_freq >= 0.8, ]))

message("Estimating the overdispersion: ", length(jobs), " estimates")
est <- run_jobs(jobs, SEED)
rho <- do.call(rbind, lapply(seq_along(jobs), function(i)
    cbind(data.frame(setting = jobs[[i]]$setting, kind = jobs[[i]]$kind,
                     unit = jobs[[i]]$unit, stringsAsFactors = FALSE),
          est[[i]]$out)))
record("overdispersion", "estimates", nrow(rho))
## The variance of a level's genuine counts over the binomial one,
## 1 + (n - 1) * overdispersion, at the median depth of their calls
rho$median_depth <- NA_real_
for (i in which(rho$kind == "level")) {
    w <- objects[[setting_of(rho$setting[i])$object]]
    g <- genuine(w, w$level == rho$unit[i])
    rho$median_depth[i] <- stats::median(assay(g, "totalDepth"),
                                         na.rm = TRUE)
}
rho$variance_multiple <- 1 + (rho$median_depth - 1) * rho$overdispersion
save_csv(rho, "overdispersion")
warned <- unlist(lapply(est, `[[`, "warnings"))

## ---- The tests --------------------------------------------------------------

## The overdispersion of every replicate group under a rule
rho_for <- function(setting, rule, groups, by) {
    if (rule == "binomial") return(0)
    r <- rho[rho$setting == setting & rho$kind == rule, ]
    if (rule == "robust, all calls") return(r$overdispersion)
    unit <- if (rule %in% c("other laboratories", B_RULE)) by$cond else
        by$level
    out <- stats::setNames(r$overdispersion[match(unit, r$unit)], groups)
    if (anyNA(out))
        stop("No overdispersion '", rule, "' for ",
             paste(groups[is.na(out)], collapse = ", "))
    out
}
## A pair of unlike libraries is given the larger of its two conditions'
## values, the one less ready to flag it
rho_unlike <- function(setting, rule) {
    if (rule == "binomial") return(0)
    r <- rho[rho$setting == setting & rho$kind == rule, ]
    value <- function(cond) r$overdispersion[match(cond, r$unit)]
    out <- stats::setNames(pmax(value(unlike_of$cond_df),
                                value(unlike_of$cond_ef)), UNLIKE)
    if (anyNA(out))
        stop("No overdispersion '", rule, "' for ",
             paste(UNLIKE[is.na(out)], collapse = ", "))
    out
}
tjobs <- list()
add_test <- function(setting, rule, unit = c("pair", "four", "unlike")) {
    unit <- match.arg(unit)
    st <- setting_of(setting)
    obj <- if (unit == "pair") st$object else paste0(st$object, ", ", unit)
    tjobs[[length(tjobs) + 1L]] <<- list(
        task = "test", setting = setting, rule = rule, unit = unit,
        rho = switch(unit,
                     pair = rho_for(setting, rule, PAIRS, pair_of[PAIRS, ]),
                     four = rho_for(setting, rule, CONDS, cond_of[CONDS, ]),
                     unlike = rho_unlike(setting, rule)),
        limit = st$limit, both = st$both,
        whe = called_rows(objects[[obj]]))
}
RULES <- c("binomial", "other laboratories", "robust, level",
           "robust, all calls")
for (s in c("no floor", "floor 0.5%")) {
    for (rule in c(RULES, B_RULE)) add_test(s, rule)
    for (rule in RULES[1:2]) {
        add_test(s, rule, "four")
        add_test(s, rule, "unlike")
    }
}
for (rule in RULES[1:2]) add_test("floor 0.5%, one call enough", rule)

message("Testing: ", length(tjobs), " runs")
tres <- run_jobs(tjobs, SEED + 1000L)
warned <- c(warned, unlist(lapply(tres, `[[`, "warnings")))
stopCluster(cl)
on.exit()

## A site-pair's category is its site's class, with two exceptions: a
## variant of Sample A is genuine in the diluted samples only, and the
## spike-in is itself only in the libraries at 50 ng. Elsewhere either is
## out of place.
category <- function(class, sample)
    ifelse(class == "A only", ifelse(sample == "Bf", "out of place",
                                     "genuine"),
    ifelse(class == "spike-in", ifelse(sample == "EfIS", "spike-in",
                                       "out of place"),
           class))
tests <- do.call(rbind, lapply(seq_along(tjobs), function(i) {
    j <- tjobs[[i]]
    t <- tres[[i]]$out
    by <- switch(j$unit, pair = pair_of, four = cond_of,
                 unlike = unlike_of)[t$replicate_group, ]
    cbind(data.frame(setting = j$setting, rule = j$rule, unit = j$unit,
                     stringsAsFactors = FALSE),
          t, by[, c("cond", "sample", "lab", "level")])
}))
rownames(tests) <- NULL
tests$category <- category(tests$class, tests$sample)
tests$freq1 <- tests$alt1 / tests$depth1
tests$freq2 <- tests$alt2 / tests$depth2
tests$mean_freq <- unname(mean_freq[tests$id])
tests$band <- band_of(tests$vaf_a)
tests$expected <- ifelse(tests$unit == "unlike",
                         tests$vaf_a * ratio[["Df"]],
                         expected_own(tests$vaf_a, tests$sample))
tests$own_band <- own_band_of(tests$expected)
tests$class_1 <- tests$id %in% CLASS_1
## The tests of an object are one family to the adjustment across sites:
## every site-pair tested, of every class
FAMILY <- vapply(c("pair", "four", "unlike"), function(u) {
    x <- tests[tests$setting == "no floor" & tests$unit == u &
                   tests$rule == "binomial", ]
    sum(!is.na(x$p_value))
}, numeric(1))
for (u in names(FAMILY))
    record("family", paste("tests adjusted together, no floor,", u),
           FAMILY[[u]])
## The level at which one test among those of the pairs of one condition
## would be found at 5%, were it the only one that differed
STRICT <- ALPHA / FAMILY[["pair"]]
record("family", "level of one test among those of the pairs", STRICT)

## ---- Shares flagged ---------------------------------------------------------

CATEGORIES <- c("genuine", "shared", "B only", "spike-in", "negative",
                "out of place", "unknown")
## Sample B's own variants are also counted together, whether Sample A
## shares them or not
B_OWN <- "Sample B's own"
in_category <- function(d, ct)
    if (ct == B_OWN) d$category %in% B_CLASSES else d$category == ct
rate_rows <- function(d, stratum) {
    out <- list()
    for (ct in c(CATEGORIES, B_OWN)) for (rep in c("both", "one")) {
        x <- d[in_category(d, ct) & (d$reported == "both") == (rep == "both") &
                   !is.na(d$p_value), ]
        if (!nrow(x)) next
        p05 <- sum(x$p_value <= 0.05)
        out[[length(out) + 1L]] <- cbind(
            data.frame(stratum = stratum, category = ct, reported = rep,
                       tested = nrow(x), p_01 = sum(x$p_value <= 0.01),
                       p_05 = p05, p_10 = sum(x$p_value <= 0.10),
                       p_strict = sum(x$p_value <= STRICT),
                       fdr_05 = sum(x$fdr <= ALPHA),
                       stringsAsFactors = FALSE),
            wilson(p05, nrow(x)))
    }
    do.call(rbind, out)
}
## With four libraries the decision is the site's: its smallest pairwise
## p-value times the pairs tested, one row per site and condition. A pair
## that was not tested carries no site p-value, so such rows go before
## the duplicates do, or a site whose first pair was untested is lost.
as_sites <- function(t) {
    t <- t[!is.na(t$site_p), ]
    k <- paste(t$replicate_group, t$id)
    stopifnot(all(tapply(t$site_p, k, function(z) length(unique(z))) == 1L))
    t <- t[!duplicated(k), ]
    t$p_value <- t$site_p
    t$reported <- "both"
    t
}
rate_table <- function(t) {
    if (t$unit[1L] == "four")
        t <- rbind(cbind(t, decided = "pair"), cbind(as_sites(t),
                                                    decided = "site"))
    else t$decided <- "pair"
    do.call(rbind, lapply(split(t, t$decided), function(d) {
        dil <- d$sample != "Bf"
        parts <- c(list(rate_rows(d, "all")),
                   lapply(LEVELS, function(L)
                       rate_rows(d[d$level == L, ], paste("level", L))),
                   lapply(sort(unique(d$lab)), function(S)
                       rate_rows(d[d$lab == S, ], paste("laboratory", S))),
                   list(rate_rows(d[dil, ], "diluted samples"),
                        rate_rows(d[dil & d$mean_freq < 0.8, ],
                                  "diluted samples, site below 80%"),
                        rate_rows(d[dil & d$mean_freq >= 0.8, ],
                                  "diluted samples, site at 80% or above")))
        ## the pairs of two dilutions, by the frequency expected in the
        ## 20% one; the others by the one expected in their own sample,
        ## in bands, on either side of 0.5% at each level, and with the
        ## variants of the list's first class alone
        if (d$unit[1L] == "unlike")
            parts <- c(parts, lapply(BANDS, function(b)
                rate_rows(d[!is.na(d$band) & d$band == b, ],
                          band_stratum(b))))
        else {
            has <- !is.na(d$expected) & d$category == "genuine"
            low <- has & d$expected <= OWN_LIMITS[3L]
            parts <- c(parts, lapply(OWN_BANDS, function(b)
                rate_rows(d[has & d$own_band == b, ], own_stratum(b))),
                list(rate_rows(d[low, ], own_stratum("up to 0.5%")),
                     rate_rows(d[has & !low, ], own_stratum("above 0.5%"))),
                lapply(LEVELS, function(L)
                    rate_rows(d[has & !low & d$level == L, ],
                              paste0("level ", L, ", ",
                                     own_stratum("above 0.5%")))),
                list(rate_rows(d[d$class_1 & d$category == "genuine", ],
                               "first class of the list")))
        }
        cbind(data.frame(setting = d$setting[1L], rule = d$rule[1L],
                         unit = d$unit[1L], decided = d$decided[1L],
                         stringsAsFactors = FALSE),
              do.call(rbind, parts))
    }))
}
rates <- do.call(rbind, lapply(split(tests, list(tests$setting, tests$rule,
                                                 tests$unit), drop = TRUE),
                               rate_table))
rownames(rates) <- NULL
save_csv(rates, "rates")

## The genuine pairs that both libraries called, with the p-values of the
## binomial test and of the beta-binomial test with the overdispersion of
## the other laboratories
pick <- function(rule, unit = "pair", categories = "genuine",
                 setting = "no floor") {
    x <- tests[tests$setting == setting & tests$unit == unit &
                   tests$rule == rule & tests$category %in% categories &
                   tests$reported == "both", ]
    x[order(x$replicate_group, x$id), ]
}
same_rows <- function(a, b)
    stopifnot(identical(a$id, b$id),
              identical(a$replicate_group, b$replicate_group))
pair_table <- function(b, o) {
    same_rows(b, o)
    data.frame(group = b$replicate_group, cond = b$cond, level = b$level,
               lab = b$lab, id = b$id, sample_a_frequency = b$vaf_a,
               expected_frequency = b$expected,
               alt1 = b$alt1, depth1 = b$depth1, alt2 = b$alt2,
               depth2 = b$depth2, p_binomial = b$p_value,
               p_other_laboratories = o$p_value, stringsAsFactors = FALSE)
}
gb <- pick("binomial")
go <- pick("other laboratories")
save_csv(pair_table(gb, go), "genuine_pairs")
## The adjustment within the genuine pairs alone, and within those of each
## pair of libraries, beside the package's, which runs across every test
## of the object
within <- function(p, g = NULL) {
    if (is.null(g)) return(sum(stats::p.adjust(p, "BH") <= ALPHA))
    sum(unlist(lapply(split(p, g), function(z)
        stats::p.adjust(z, "BH") <= ALPHA)))
}
for (nm in c("binomial", "other laboratories")) {
    x <- if (nm == "binomial") gb else go
    record("family", paste0("genuine pairs flagged at FDR 5% among ",
                            "themselves, ", nm), within(x$p_value))
    record("family", paste0("genuine pairs flagged at FDR 5% within a ",
                            "pair of libraries, ", nm),
           within(x$p_value, x$replicate_group))
    record("family", paste0("smallest adjusted p-value of a genuine ",
                            "pair, ", nm), min(x$fdr))
}
## Sample B's own variants in the pairs of one condition, Sample B's
## libraries among them: the p-values of the binomial test, of the test
## with the overdispersion of the first rule (that of Sample A's variants
## at the other laboratories in the diluted samples, that of the shared
## variants there in Sample B's own libraries), and of the test with the
## overdispersion of all of Sample B's variants there
bb <- pick("binomial", categories = B_CLASSES)
bo <- pick("other laboratories", categories = B_CLASSES)
bm <- pick(B_RULE, categories = B_CLASSES)
same_rows(bb, bo)
same_rows(bb, bm)
save_csv(data.frame(
    group = bb$replicate_group, cond = bb$cond, level = bb$level,
    lab = bb$lab, id = bb$id, class = bb$category, alt1 = bb$alt1,
    depth1 = bb$depth1, alt2 = bb$alt2, depth2 = bb$depth2,
    p_binomial = bb$p_value, p_other_laboratories = bo$p_value,
    p_sample_b_variants = bm$p_value, stringsAsFactors = FALSE),
    "sample_b_pairs")
record("family", "Sample B's variants flagged at FDR 5% among themselves",
       within(bm$p_value))
## The same for the pairs of two dilutions; the first library is the one
## of the 20% dilution
ub <- pick("binomial", "unlike")
uo <- pick("other laboratories", "unlike")
stopifnot(all(grepl("^SampleDf_", libs$file[match(
    ub$replicate_group, libs$unlike)])))
save_csv(pair_table(ub, uo), "unlike_pairs")
for (s in c("no floor", "floor 0.5%")) {
    x <- tests[tests$setting == s & tests$unit == "pair" &
                   tests$rule == "binomial" & tests$category == "genuine", ]
    for (L in c("all", LEVELS[LEVELS != "Bf 25"])) {
        y <- if (L == "all") x else x[x$level == L, ]
        record("pairs", paste0("genuine pairs called by both, ", s, ", ",
                               L), sum(y$reported == "both"))
        ## the package marks a pair one library called "first" or "second"
        record("pairs", paste0("genuine pairs called by one, ", s, ", ", L),
               sum(y$reported != "both"))
    }
}

## ---- Pairs that differ ------------------------------------------------------

xu <- tests[tests$setting == "no floor" & tests$unit == "unlike" &
                tests$rule == "binomial" & tests$category == "genuine", ]
record("unlike", "pairs of libraries", length(UNLIKE))
record("unlike", "genuine site-pairs called by either library", nrow(xu))
record("unlike", "genuine site-pairs called by both",
       sum(xu$reported == "both"))
record("unlike", "genuine site-pairs called by the 20% dilution alone",
       sum(xu$reported == "first"))
record("unlike", "genuine site-pairs called by the 4% dilution alone",
       sum(xu$reported == "second"))
fold <- ub$freq1 / ub$freq2
stopifnot(stats::median(fold) > 1)
record("unlike", "median ratio of the two frequencies, called by both",
       stats::median(fold))
record("unlike", "smallest ratio of the two frequencies, called by both",
       min(fold))
for (s in c("no floor", "floor 0.5%"))
    record("unlike", paste0("largest overdispersion given to a pair, ", s),
           max(rho_unlike(s, "other laboratories")))

## ---- The fixed tolerances ---------------------------------------------------

## The genuine pairs that both libraries called whose frequencies differ
## by more than a tolerance: among the pairs of one condition every such
## flag is false, among the pairs of two dilutions every one is right
beyond <- function(d, unit, stratum)
    do.call(rbind, lapply(TOLERANCES, function(tol) {
        n <- sum(abs(d$freq1 - d$freq2) > tol + 1e-9)
        cbind(data.frame(unit = unit, stratum = stratum, tolerance = tol,
                         tested = nrow(d), flagged = n,
                         stringsAsFactors = FALSE), wilson(n, nrow(d)))
    }))
tolerance <- rbind(
    beyond(gb, "pair", "all"),
    do.call(rbind, lapply(LEVELS[LEVELS != "Bf 25"], function(L)
        beyond(gb[gb$level == L, ], "pair", paste("level", L)))),
    beyond(ub, "unlike", "all"),
    do.call(rbind, lapply(BANDS[BANDS %in% ub$band], function(b)
        beyond(ub[ub$band == b, ], "unlike", band_stratum(b)))))
save_csv(tolerance, "tolerance")
## A tolerance cannot flag a pair whose two frequencies both lie below it
for (tol in TOLERANCES) {
    record("tolerance", sprintf(
        "genuine pairs of one condition with both frequencies below %g%%",
        100 * tol), sum(pmax(gb$freq1, gb$freq2) < tol))
    record("tolerance", sprintf(
        "genuine pairs of two dilutions with both frequencies below %g%%",
        100 * tol), sum(pmax(ub$freq1, ub$freq2) < tol))
}

## ---- Do the flags gather in sites or in pairs of libraries? -----------------

## The pairs of one site are not independent, nor are those of one pair of
## libraries. The share flagged is recomputed over resampled sites, over
## resampled pairs of libraries, and over both at once, a site-pair then
## counting as often as its site times as often as its pair of libraries.
## Flags that gathered would make these intervals wider than Wilson's.
set.seed(SEED + 2000L)
flagged_o <- go$p_value <= ALPHA
times_drawn <- function(key) {
    u <- unique(key)
    tabulate(sample.int(length(u), replace = TRUE), length(u))[match(key, u)]
}
resampled <- function(d, sites, groups) {
    flagged <- d$p_value <= ALPHA
    stats::quantile(replicate(N_RESAMPLE, {
        w <- (if (sites) times_drawn(d$id) else 1) *
            (if (groups) times_drawn(d$replicate_group) else 1)
        if (sum(w) > 0) sum(w * flagged) / sum(w) else NA_real_
    }), c(0.025, 0.975), names = FALSE, na.rm = TRUE)
}
ways <- list("sites" = c(TRUE, FALSE),
             "pairs of libraries" = c(FALSE, TRUE),
             "sites and pairs of libraries" = c(TRUE, TRUE))
## the pairs of one condition, all and on either side of 0.5% expected,
## without a floor and with it; the pairs of two dilutions; then the
## binomial test on the pairs of one condition, and Sample B's variants
## in the diluted samples, where the first rule gives them the
## overdispersion of the minor variants and the other that of their own
## class
gf <- pick("other laboratories", setting = "floor 0.5%")
resample_sets <- list(
    "pairs of one condition" = go,
    "pairs of one condition expected up to 0.5%" =
        go[go$expected <= OWN_LIMITS[3L], ],
    "pairs of one condition expected above 0.5%" =
        go[go$expected > OWN_LIMITS[3L], ],
    "pairs of one condition, floor 0.5%" = gf,
    "pairs of two dilutions" = uo,
    "pairs of one condition, binomial test" = gb,
    "Sample B's variants, overdispersion of the minor variants" =
        bo[bo$sample != "Bf", ],
    "Sample B's variants, overdispersion of their own class" =
        bm[bm$sample != "Bf", ])
for (st in names(resample_sets)) for (nm in names(ways)) {
    ci <- resampled(resample_sets[[st]], ways[[nm]][1L], ways[[nm]][2L])
    record("resampling", paste0("share flagged, ", st, ", lower, ",
                                "resampling ", nm), ci[1L])
    record("resampling", paste0("share flagged, ", st, ", upper, ",
                                "resampling ", nm), ci[2L])
}
record("resampling", "resamples behind an interval of a share flagged",
       N_RESAMPLE)
record("resampling", "resamples behind an interval of the overdispersion",
       N_BOOT)
per_site <- table(go$id[flagged_o])
record("resampling", "genuine sites tested", length(unique(go$id)))
record("resampling", "genuine sites with a flag", length(per_site))
record("resampling", "most flags at one site", max(per_site))
per_group <- tapply(flagged_o, go$replicate_group, mean)
record("resampling", "share flagged, lowest pair of libraries",
       min(per_group))
record("resampling", "share flagged, highest pair of libraries",
       max(per_group))

## ---- What each criterion keeps ----------------------------------------------

base <- tests[tests$setting == "no floor" & tests$unit == "pair" &
                  tests$rule == "binomial", ]
both <- base$reported == "both"
lo <- pmin(base$freq1, base$freq2)
gap <- abs(base$freq1 - base$freq2)
keep <- list(
    "no replicate rule (union)" = rep(TRUE, nrow(base)),
    "intersection" = both,
    "intersection, both at least 0.5%" = both & lo >= 0.005 - 1e-9,
    "intersection, both at least 1%" = both & lo >= 0.01 - 1e-9,
    "intersection, within 1 point" = both & gap <= 0.01 + 1e-9,
    "intersection, within 2 points" = both & gap <= 0.02 + 1e-9,
    "intersection, within 5 points" = both & gap <= 0.05 + 1e-9)
for (rule in RULES) {
    x <- tests[tests$setting == "no floor" & tests$unit == "pair" &
                   tests$rule == rule, ]
    m <- match(paste(base$replicate_group, base$id),
               paste(x$replicate_group, x$id))
    flagged <- !is.na(x$fdr[m]) & x$fdr[m] <= ALPHA
    keep[[paste0("intersection, then the test at FDR 5%, ", rule)]] <-
        both & !flagged
}
criteria <- do.call(rbind, lapply(names(keep), function(nm) {
    k <- keep[[nm]]
    cbind(data.frame(criterion = nm, stringsAsFactors = FALSE),
          stats::setNames(as.data.frame(as.list(c(
              vapply(CATEGORIES, function(ct)
                  sum(k & base$category == ct), numeric(1)),
              vapply(CATEGORIES, function(ct)
                  sum(base$category == ct), numeric(1))))),
              c(paste0("kept_", make.names(CATEGORIES)),
                paste0("of_", make.names(CATEGORIES)))))
}))
save_csv(criteria, "criteria")
## the pairs at negative sites that both libraries called, and the sites
## they lie at
fb <- base[base$category == "negative" & both, ]
record("negative", "pairs called by both, highest frequency",
       max(c(fb$freq1, fb$freq2)))
record("negative", "pairs called by both, median frequency",
       stats::median(c(fb$freq1, fb$freq2)))
record("negative", "pairs called by both, sites", length(unique(fb$id)))
record("negative", "pairs called by both, at sites of ten libraries or more",
       sum(fb$id %in% neg$id[neg$libraries >= 10L]))

## ---- Does a library differ from its partner as a whole? ---------------------

## Over the genuine sites of a pair that both libraries called: the ratio
## of the two libraries' pooled frequencies, second over first, and how
## far the second library's share of the alternative reads lies from the
## share its depth gives it, in standard errors of binomial sampling. A
## library whose frequencies are shifted as a whole moves both, where a
## test of one site sees such a shift only when it is large.
shifts <- do.call(rbind, lapply(split(go, go$replicate_group), function(d) {
    total <- d$alt1 + d$alt2
    share <- d$depth2 / (d$depth1 + d$depth2)
    data.frame(group = d$replicate_group[1L], level = d$level[1L],
               lab = d$lab[1L], sites = nrow(d),
               pooled_ratio = (sum(d$alt2) / sum(d$depth2)) /
                   (sum(d$alt1) / sum(d$depth1)),
               z = sum(d$alt2 - total * share) /
                   sqrt(sum(total * share * (1 - share))),
               flagged = sum(d$p_value <= ALPHA),
               stringsAsFactors = FALSE)
}))
save_csv(shifts, "shifts")
record("shifts", "pooled ratio of frequencies, lowest",
       min(shifts$pooled_ratio))
record("shifts", "pooled ratio of frequencies, highest",
       max(shifts$pooled_ratio))
record("shifts", "pairs of libraries", nrow(shifts))
for (k in 2:3)
    record("shifts", sprintf("pairs beyond %d standard errors", k),
           sum(abs(shifts$z) > k))
record("shifts", "mean square of the standard errors",
       mean(shifts$z^2))
far <- abs(shifts$z) > 2
record("shifts", "share flagged, pairs beyond 2 standard errors",
       sum(shifts$flagged[far]) / sum(shifts$sites[far]))
record("shifts", "share flagged, other pairs",
       sum(shifts$flagged[!far]) / sum(shifts$sites[!far]))

## ---- Session ----------------------------------------------------------------

save_csv(values, "values")
mem <- tryCatch(sprintf("%.0f GB", ps::ps_system_memory()[["total"]] / 2^30),
                error = function(e) "not recorded")
warned <- unique(warned)
writeLines(c(
    "script: inst/scripts/analyse_seqc2_data.R",
    paste("started:", format(started, "%Y-%m-%d %H:%M:%S")),
    paste("total minutes:", sprintf("%.1f",
        as.numeric(Sys.time() - started, units = "mins"))),
    paste("workers:", workers),
    paste("processor:", Sys.getenv("PROCESSOR_IDENTIFIER", "not recorded")),
    paste("cores (physical/logical):", detectCores(logical = FALSE), "/",
          detectCores()),
    paste("memory:", mem),
    paste("seed:", SEED),
    paste("warnings:", if (length(warned)) length(warned) else "none"),
    if (length(warned)) paste(" ", warned),
    "", "inputs (md5 of the raw bytes):", paste(inputs, md5),
    "", capture.output(sessionInfo())),
    file.path(VALUES, "seqc2_session.txt"))
message("Values written to ", VALUES)
