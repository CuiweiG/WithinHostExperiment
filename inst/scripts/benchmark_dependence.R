#!/usr/bin/env Rscript
## benchmark_dependence.R
##
## Three questions of dependence that benchmark_concordance.R leaves out.
##
##   1  Three replicates. The package tests every pair of replicates at a
##      site and gives the site its smallest pairwise p-value times the
##      number of pairs. The three tests share replicates and are not
##      independent. By Bonferroni's inequality the site is rejected no
##      more often than the level, provided each pairwise test holds the
##      level divided by the number of pairs; this part measures how much
##      less often it is, beside the test of two replicates.
##   2  Sites that share a library. Each library's frequency at a site is
##      drawn from the beta distribution of the model, but the draws of one
##      library are correlated across its sites through a Gaussian copula,
##      as a library-wide bias would make them. Every site keeps the
##      beta-binomial law of the model; only the dependence between sites
##      changes. With a share of the sites discordant, the false discovery
##      proportion of the Benjamini-Hochberg decision at 5% is measured.
##   3  The interval of the estimated overdispersion. The package takes
##      percentiles of the robust estimate over 200 resamples of the
##      replicate groups. Two alternatives are computed from the same
##      tabulated likelihoods: the same resamples with bias-corrected
##      percentiles, and the profile likelihood of the overdispersion,
##      which takes the pairs as independent and is maximised over the
##      share of unrelated pairs. They are compared on the data sets of
##      part B of benchmark_concordance.R and on new data sets whose sites
##      share a library as in part 2. Those of part B are drawn again from
##      the same seeds and resampled from the same random stream, so that
##      the package's interval is the one part B recorded; the script stops
##      unless the estimates and these intervals are the recorded ones.
##
## Parts 1 and 2 give the test the overdispersion the pairs were drawn
## with, so that only the dependence is at issue.
##
## Run from the package root of a clone, after benchmark_concordance.R:
##   Rscript inst/scripts/benchmark_dependence.R
##   Rscript inst/scripts/benchmark_dependence.R --workers=32
##
## Outputs, in inst/scripts/concordance_benchmark/benchmark_values and not
## in the built package:
##   dep_three_replicates.csv   rejection rates by cell, three replicates
##   dep_shared_library.csv     false discovery proportions by correlation
##   dep_interval_part_b.csv    interval coverage on the data sets of part B
##   dep_interval_shared.csv    interval coverage when sites share a library
##   dep_session.txt            hardware, settings, run time, sessionInfo()
##
## Every task draws from a seed of its own, so the results do not depend on
## the number of workers. The data sets of part B are drawn again from
## their own seeds on purpose; the seeds of parts 1, 2 and the second half
## of part 3 lie outside every range that benchmark_concordance.R uses, so
## their results are independent of its results.

suppressPackageStartupMessages(library(parallel))
if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] !=
        "WithinHostExperiment")
    stop("Run this script from the WithinHostExperiment package root.")
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))

args <- commandArgs(trailingOnly = TRUE)
hit <- grep("^--workers=", args, value = TRUE)
workers <- if (length(hit)) as.integer(sub("^--workers=", "", hit[1L])) else
    max(1L, min(detectCores(logical = FALSE) - 2L, 40L))
unknown <- grep("^--workers=", args, invert = TRUE, value = TRUE)
if (length(unknown))
    stop("Unknown argument(s): ", paste(unknown, collapse = " "))

ROOT <- normalizePath(".")
VALUES <- file.path("inst", "scripts", "concordance_benchmark",
                    "benchmark_values")
dir.create(VALUES, showWarnings = FALSE, recursive = TRUE)
started <- Sys.time()

## The simulation code and constants of benchmark_concordance.R, taken from
## that script so that part 3 draws exactly the data sets of its part B
bench <- new.env()
for (e in parse(file.path("inst", "scripts", "benchmark_concordance.R"))) {
    if (!is.call(e) || !identical(e[[1L]], as.name("<-"))) next
    lhs <- e[[2L]]
    if ((is.name(lhs) &&
         as.character(lhs) %in% c("SEED", "LIMIT", "ALPHA", "sim")) ||
        (is.call(lhs) && identical(lhs[[1L]], as.name("$")) &&
         identical(lhs[[2L]], as.name("sim"))))
        eval(e, bench)
}
sim <- bench$sim
SEED <- bench$SEED
ALPHA <- bench$ALPHA
stopifnot(is.function(sim$dataset), is.function(sim$make_whe),
          is.integer(SEED), is.numeric(ALPHA))

## Everything a worker needs besides 'sim' is defined in this environment
dep <- new.env()

## An object whose libraries are the columns of the count and depth
## matrices, one row per site; 'group' names the replicate group of each
## column, and without it all columns are replicates of one sample
dep$make_whe <- function(x, n, group = NULL) {
    k <- ncol(x)
    if (is.null(group)) group <- rep("s1", k)
    ids <- paste0("lib", seq_len(k))
    colnames(x) <- colnames(n) <- ids
    WithinHostExperiment(
        assays = list(altFreq = x / n, altCount = x, totalDepth = n),
        rowRanges = GenomicRanges::GRanges(
            "sim", IRanges::IRanges(seq_len(nrow(x)), width = 1)),
        colData = S4Vectors::DataFrame(sample_id = ids,
            replicate_group = group, row.names = ids))
}

## A count at depth n and frequency p with overdispersion rho; 'u' are the
## uniforms that place each library's frequency in its beta distribution
dep$r_count <- function(n, p, rho, u = stats::runif(length(p))) {
    if (rho > 0) {
        k <- (1 - rho) / rho
        p <- stats::qbeta(u, p * k, (1 - p) * k)
    }
    stats::rbinom(length(p), n, p)
}

## Part 1: one chunk of sites with three replicates at one frequency and
## depth. Returns the sites tested and, at each level, the sites rejected
## by the package's rule and by the test of the first two replicates.
dep$task_three <- function(task) {
    set.seed(task$seed)
    x <- matrix(0, 0, 3)
    while (nrow(x) < task$size) {
        m <- 2L * task$size
        draw <- vapply(1:3, function(r)
            dep$r_count(task$n, rep(task$p, m), task$rho), numeric(m))
        ## a site where no replicate has an alternative read is not a call
        x <- rbind(x, draw[rowSums(draw) > 0, , drop = FALSE])
    }
    x <- x[seq_len(task$size), , drop = FALSE]
    n <- matrix(task$n, nrow(x), 3)
    tab <- as.data.frame(calcReplicateConcordance(
        dep$make_whe(x, n), overdispersion = task$rho))
    site_p <- tapply(tab$site_p, tab$site, `[`, 1L)
    first <- tab$p_value[tab$sample1 == "lib1" & tab$sample2 == "lib2"]
    count <- function(p) vapply(task$alpha, function(a)
        sum(p <= a, na.rm = TRUE), numeric(1))
    list(cell = task$cell, tested = sum(!is.na(site_p)),
         three = count(site_p), two = count(first))
}

## Part 2 and the second half of part 3: a data set of 'n_samples' samples
## with 'n_sites' sites each, two libraries per sample, depths and
## frequencies drawn as in part B of benchmark_concordance.R, a share
## 'contam' of the sites discordant (the second library at an unrelated
## frequency). Within a library the uniforms of its sites share a normal
## component with correlation 'corr'.
dep$shared_data <- function(task) {
    s <- task$n_samples * task$n_sites
    sample_of <- rep(seq_len(task$n_samples), each = task$n_sites)
    p1 <- exp(stats::runif(s, log(0.01), log(0.5)))
    bad <- stats::runif(s) < task$contam
    p2 <- p1
    p2[bad] <- exp(stats::runif(sum(bad), log(0.01), log(0.5)))
    depth <- function() pmin(10000, pmax(200, round(exp(stats::rnorm(s,
        log(1500), 0.6)))))
    n1 <- depth()
    n2 <- depth()
    copula <- function() {
        z <- stats::rnorm(task$n_samples)[sample_of]
        stats::pnorm(sqrt(task$corr) * z + sqrt(1 - task$corr) *
                         stats::rnorm(s))
    }
    x1 <- dep$r_count(n1, p1, task$rho, copula())
    x2 <- dep$r_count(n2, p2, task$rho, copula())
    keep <- (x1 + x2) > 0
    ## one row per site; each sample's two libraries in columns of its own
    x <- n <- matrix(NA_real_, s, 2L * task$n_samples)
    col1 <- 2L * sample_of - 1L
    x[cbind(seq_len(s), col1)] <- x1
    x[cbind(seq_len(s), col1 + 1L)] <- x2
    n[cbind(seq_len(s), col1)] <- n1
    n[cbind(seq_len(s), col1 + 1L)] <- n2
    group <- paste0("s", rep(seq_len(task$n_samples), each = 2L))
    list(whe = dep$make_whe(x[keep, , drop = FALSE], n[keep, , drop = FALSE],
                            group), bad = bad[keep])
}

## Part 2: one data set, tested with the overdispersion it was drawn with
dep$task_shared <- function(task) {
    set.seed(task$seed)
    d <- dep$shared_data(task)
    tab <- as.data.frame(calcReplicateConcordance(
        d$whe, overdispersion = task$rho))
    flag <- p <- rep(NA, nrow(d$whe))
    flag[tab$site] <- tab$fdr <= 0.05
    p[tab$site] <- tab$p_value
    flag[is.na(flag)] <- FALSE
    list(setting = task$setting, sites = nrow(d$whe), bad = sum(d$bad),
         flags = sum(flag), false_flags = sum(flag & !d$bad),
         true_flags = sum(flag & d$bad),
         null_tested = sum(!is.na(p) & !d$bad),
         null_reject_05 = sum(p[!d$bad] <= 0.05, na.rm = TRUE))
}

## Part 3: the robust estimate and three intervals at 95% from one
## tabulation of the pairs' likelihoods. 'pct' is the package's interval,
## the percentiles of the estimate over resamples of the replicate groups;
## 'bc' the same resamples with bias-corrected percentiles; 'prof' the
## profile likelihood of the overdispersion, maximised over the share of
## unrelated pairs and cut at qchisq(0.95, 1) / 2 below its maximum. The
## grid of overdispersions is coarse (each point about 1.45 times the
## last), so the profile is interpolated by a cubic spline on the log
## scale, with 0 placed at 1e-7, and its maximum and crossings are found
## on the spline. The resamples continue the random stream of the data
## set, as estimateOverdispersion() does when it is called straight after
## the data are drawn, so that 'pct' is the interval the package itself
## gives.
dep$intervals <- function(whe, limit, both, n_boot = 200L) {
    pairs <- .replicatePairs(whe, limit, both)
    gl <- .groupLogLik(.overdispersionProfile(pairs, both), robust = TRUE)
    k <- length(gl$groups)
    est <- .fitOverdispersion(gl$loglik, rep(1, k))[["overdispersion"]]
    boot <- vapply(seq_len(n_boot), function(b) {
        w <- tabulate(sample.int(k, replace = TRUE), nbins = k)
        .fitOverdispersion(gl$loglik, w)[["overdispersion"]]
    }, numeric(1))
    pct <- stats::quantile(boot, c(0.025, 0.975), names = FALSE)
    z0 <- stats::qnorm(min(max(mean(boot < est) + 0.5 * mean(boot == est),
                               0.5 / n_boot), 1 - 0.5 / n_boot))
    bc <- stats::quantile(boot, stats::pnorm(2 * z0 +
        stats::qnorm(c(0.025, 0.975))), names = FALSE)
    prof <- apply(apply(gl$loglik, c(2L, 3L), sum), 1L, max)
    rho <- .rhoGrid()
    x <- log(c(1e-7, rho[-1L]))
    f <- stats::splinefun(x, prof, method = "fmm")
    top <- which.max(prof)
    near <- x[c(max(1L, top - 1L), min(length(x), top + 1L))]
    peak <- stats::optimize(f, near, maximum = TRUE)
    x_top <- if (peak$objective > prof[top]) peak$maximum else x[top]
    cut <- max(peak$objective, prof[top]) - stats::qchisq(0.95, 1) / 2
    crossing <- function(a, b)
        exp(stats::uniroot(function(z) f(z) - cut, c(a, b))$root)
    below <- which(prof < cut & x < x_top)
    above <- which(prof < cut & x > x_top)
    lo <- if (length(below)) crossing(x[max(below)], x_top) else 0
    hi <- if (length(above)) crossing(x_top, x[min(above)]) else max(rho)
    if (lo < 1e-6) lo <- 0
    c(estimate = est, pct_lo = pct[1L], pct_hi = pct[2L], bc_lo = bc[1L],
      bc_hi = bc[2L], prof_lo = lo, prof_hi = hi)
}

## Part 3, first half: one data set of part B, drawn as task_B draws it
dep$task_interval_b <- function(task) {
    set.seed(task$seed)
    lim <- if (task$design == "none") 0 else task$limit
    d <- sim$dataset(task$rho, task$design, task$contam, task$kind,
                     task$limit, task$rho_spread)
    whe <- sim$make_whe(d$x1, d$n1, d$x2, d$n2, d$group)
    c(scenario = task$scenario,
      dep$intervals(whe, lim, task$design != "either"))
}

## Part 3, second half: one data set whose sites share a library
dep$task_interval_shared <- function(task) {
    set.seed(task$seed)
    d <- dep$shared_data(task)
    c(setting = task$setting, dep$intervals(d$whe, 0, TRUE))
}

## Coverage of each interval of a set of data sets, the median ratio of the
## estimate to the truth, and the median width on the log scale
dep$coverage <- function(r, truth) {
    cover <- function(lo, hi) mean(lo <= truth & truth <= hi)
    width <- function(lo, hi) stats::median(log(hi / pmax(lo, 1e-7)))
    data.frame(datasets = nrow(r),
               median_ratio = if (truth > 0) stats::median(r$estimate / truth)
                              else NA_real_,
               cover_pct = cover(r$pct_lo, r$pct_hi),
               cover_bc = cover(r$bc_lo, r$bc_hi),
               cover_prof = cover(r$prof_lo, r$prof_hi),
               width_pct = width(r$pct_lo, r$pct_hi),
               width_prof = width(r$prof_lo, r$prof_hi))
}

## ---- The cluster ---------------------------------------------------------------

message("Starting ", workers, " workers")
cl <- makeCluster(workers)
on.exit(stopCluster(cl), add = TRUE)
clusterExport(cl, c("dep", "sim", "ROOT"))
invisible(clusterEvalQ(cl, {
    suppressPackageStartupMessages(pkgload::load_all(ROOT, quiet = TRUE))
    NULL
}))
run <- function(tasks, fun) {
    t0 <- Sys.time()
    res <- parLapplyLB(cl, tasks, function(task, part) dep[[part]](task),
                       part = fun, chunk.size = 1L)
    message(sprintf("  %s: %d tasks in %.1f min", fun, length(tasks),
                    as.numeric(Sys.time() - t0, units = "mins")))
    res
}
timing <- list()

## ---- Part 1: three replicates ---------------------------------------------------

message("Part 1: three replicates")
cells <- expand.grid(n = c(300, 1000, 3000), p = c(0.02, 0.05, 0.2, 0.5),
                     rho = c(0, 0.003))
cells$cell <- seq_len(nrow(cells))
PER_CELL <- 20000L
CHUNK <- 500L
tasks <- unlist(lapply(seq_len(nrow(cells)), function(i)
    lapply(seq_len(PER_CELL %/% CHUNK), function(j) c(
        as.list(cells[i, ]),
        list(size = CHUNK, alpha = ALPHA,
             seed = SEED + 31000000L + 10000L * i + j)))), recursive = FALSE)
t0 <- Sys.time()
res <- run(tasks, "task_three")
timing[["1"]] <- as.numeric(Sys.time() - t0, units = "mins")
by_cell <- split(res, vapply(res, `[[`, numeric(1), "cell"))
by_cell <- by_cell[as.character(cells$cell)]
sum_of <- function(field) t(vapply(by_cell, function(ch)
    Reduce(`+`, lapply(ch, `[[`, field)), numeric(length(ALPHA))))
three <- sum_of("three")
two <- sum_of("two")
cells$tested <- vapply(by_cell, function(ch)
    sum(vapply(ch, `[[`, numeric(1), "tested")), numeric(1))
for (i in seq_along(ALPHA)) {
    nm <- sub("0\\.", "", sprintf("%.2f", ALPHA[i]))
    cells[[paste0("three_", nm)]] <- three[, i] / cells$tested
    cells[[paste0("two_", nm)]] <- two[, i] / cells$tested
}
utils::write.csv(cells, file.path(VALUES, "dep_three_replicates.csv"),
                 row.names = FALSE)

## ---- Part 2: sites that share a library ---------------------------------------------

message("Part 2: sites that share a library")
settings <- data.frame(corr = c(0, 0.25, 0.5, 0.75), rho = 0.003,
                       contam = 0.15, n_samples = 30L, n_sites = 20L)
settings$setting <- seq_len(nrow(settings))
N_DATASETS <- 200L
tasks <- unlist(lapply(seq_len(nrow(settings)), function(i)
    lapply(seq_len(N_DATASETS), function(j) c(
        as.list(settings[i, ]),
        list(seed = SEED + 33000000L + 10000L * i + j)))), recursive = FALSE)
t0 <- Sys.time()
res <- run(tasks, "task_shared")
timing[["2"]] <- as.numeric(Sys.time() - t0, units = "mins")
ds <- do.call(rbind, lapply(res, as.data.frame))
shared <- do.call(rbind, lapply(split(ds, ds$setting), function(r) {
    fdp <- r$false_flags / pmax(1, r$flags)
    data.frame(setting = r$setting[1L], datasets = nrow(r),
               sites = round(mean(r$sites)), fdr = mean(fdp),
               fdp_above_10 = mean(fdp > 0.10),
               power = sum(r$true_flags) / sum(r$bad),
               null_rate_05 = sum(r$null_reject_05) / sum(r$null_tested))
}))
shared <- merge(settings, shared, by = "setting")
utils::write.csv(shared, file.path(VALUES, "dep_shared_library.csv"),
                 row.names = FALSE)

## ---- Part 3: the interval of the estimate --------------------------------------------

message("Part 3: the interval of the estimated overdispersion")
## the scenarios and data sets of part B, as it recorded them
scen <- utils::read.csv(file.path(VALUES, "sim_estimate_summary.csv"),
                        stringsAsFactors = FALSE)[, c("scenario", "rho",
    "design", "contam", "kind", "rho_spread", "datasets")]
recorded <- utils::read.csv(file.path(VALUES, "sim_estimate_datasets.csv"),
                            stringsAsFactors = FALSE)
tasks <- unlist(lapply(seq_len(nrow(scen)), function(i)
    lapply(seq_len(scen$datasets[i]), function(j) c(
        as.list(scen[i, c("scenario", "rho", "design", "contam", "kind",
                          "rho_spread")]),
        list(limit = bench$LIMIT,
             seed = SEED + 5000000L + 10000L * scen$scenario[i] + j)))),
    recursive = FALSE)
t0 <- Sys.time()
res <- run(tasks, "task_interval_b")
timing[["3a"]] <- as.numeric(Sys.time() - t0, units = "mins")
ib <- as.data.frame(do.call(rbind, res))
## the robust estimates and the package's intervals must be those part B
## recorded for its data sets, in the order it drew them
for (s in scen$scenario) {
    got <- ib[ib$scenario == s, ]
    want <- recorded[recorded$scenario == s, ]
    if (!isTRUE(all.equal(got$estimate, want$robust, tolerance = 1e-8)) ||
        !isTRUE(all.equal(got$pct_lo, want$robust_lower, tolerance = 1e-8)) ||
        !isTRUE(all.equal(got$pct_hi, want$robust_upper, tolerance = 1e-8)))
        stop("The data sets of part B are not reproduced in scenario ", s)
}
part_b <- do.call(rbind, lapply(scen$scenario, function(s)
    cbind(scen[scen$scenario == s, c("scenario", "rho", "design", "contam",
                                     "kind", "rho_spread")],
          dep$coverage(ib[ib$scenario == s, ], scen$rho[scen$scenario == s]))))
utils::write.csv(part_b, file.path(VALUES, "dep_interval_part_b.csv"),
                 row.names = FALSE)

isettings <- data.frame(corr = c(0, 0.25, 0.5), rho = 0.003, contam = 0,
                        n_samples = 30L, n_sites = 20L)
isettings$setting <- seq_len(nrow(isettings))
tasks <- unlist(lapply(seq_len(nrow(isettings)), function(i)
    lapply(seq_len(N_DATASETS), function(j) c(
        as.list(isettings[i, ]),
        list(seed = SEED + 35000000L + 10000L * i + j)))), recursive = FALSE)
t0 <- Sys.time()
res <- run(tasks, "task_interval_shared")
timing[["3b"]] <- as.numeric(Sys.time() - t0, units = "mins")
is <- as.data.frame(do.call(rbind, res))
interval_shared <- do.call(rbind, lapply(isettings$setting, function(s)
    cbind(isettings[isettings$setting == s, ],
          dep$coverage(is[is$setting == s, ], isettings$rho[s]))))
utils::write.csv(interval_shared, file.path(VALUES,
                                            "dep_interval_shared.csv"),
                 row.names = FALSE)

## ---- Session ---------------------------------------------------------------------

mem <- tryCatch(sprintf("%.0f GB", ps::ps_system_memory()[["total"]] / 2^30),
                error = function(e) "not recorded")
writeLines(c(
    "script: inst/scripts/benchmark_dependence.R",
    paste("started:", format(started, "%Y-%m-%d %H:%M:%S")),
    paste("minutes by part:", paste(names(timing),
        sprintf("%.1f", unlist(timing)), collapse = ", ")),
    paste("total minutes:", sprintf("%.1f",
        as.numeric(Sys.time() - started, units = "mins"))),
    paste("workers:", workers),
    paste("processor:", Sys.getenv("PROCESSOR_IDENTIFIER", "not recorded")),
    paste("cores (physical/logical):", detectCores(logical = FALSE), "/",
          detectCores()),
    paste("memory:", mem),
    paste("seed:", SEED),
    "", capture.output(sessionInfo())),
    file.path(VALUES, "dep_session.txt"))
print(cells, row.names = FALSE, digits = 3)
print(shared, row.names = FALSE, digits = 3)
print(part_b, row.names = FALSE, digits = 3)
print(interval_shared, row.names = FALSE, digits = 3)
message("Values written to ", VALUES)
