.make_pair_whe <- function() {
    vcf1 <- system.file("extdata", "test_donor.vcf",
                        package = "WithinHostExperiment")
    vcf2 <- system.file("extdata", "test_recipient.vcf",
                        package = "WithinHostExperiment")
    readWithinHost(c(vcf1, vcf2),
        colData = S4Vectors::DataFrame(
            sample_id = c("donor", "recipient"),
            role      = c("donor", "recipient"),
            pair_id   = c("p1", "p1")),
        caller = "ivar")
}

test_that("quickBottleneck returns valid result", {
    whe <- .make_pair_whe()
    nb  <- quickBottleneck(whe, pairId = "p1", maxNb = 50L)
    expect_true(is.list(nb))
    expect_true(is.finite(nb$Nb))
    expect_true(nb$Nb >= 1)
    expect_equal(length(nb$ci), 2L)
    expect_true(nb$ci[1] <= nb$Nb)
    expect_true(nb$ci[2] >= nb$Nb)
    expect_true(nb$n_variants > 0L)
})

test_that(".bbSiteLogLik returns finite value", {
    ll <- WithinHostExperiment:::.bbSiteLogLik(0.3, 0.25, 5L, 0.03)
    expect_true(is.finite(ll))
    # Log-density can be positive for beta distribution
    expect_true(is.numeric(ll))
})

test_that(".logSumExp is numerically stable", {
    x      <- c(-1000, -1001, -999)
    result <- WithinHostExperiment:::.logSumExp(x)
    expect_true(is.finite(result))
    expect_true(result > -1000)
})

test_that("quickBottleneck() and exactBottleneck() check threshold (was: base-R errors, or no window at all)", {
    whe <- .make_pair_whe()
    for (bad in list(0, -0.1, 0.5, 0.7, NA, c(0.03, 0.05), "0.03")) {
        expect_error(quickBottleneck(whe, pairId = "p1", threshold = bad),
                     "'threshold' must be a single number above 0 and below 0.5")
        expect_error(exactBottleneck(whe, pairId = "p1", threshold = bad,
                                     method = "presence_absence"),
                     "'threshold' must be a single number above 0 and below 0.5")
    }
})

test_that("quickBottleneck() refuses a maxNb below 1 or outside the integer range (was: Nb of length 0, truncation, text and logical accepted)", {
    whe <- .make_pair_whe()
    for (bad in list(0L, -3, 2.5, NA, c(10L, 20L), "50", TRUE, 3e9, Inf)) {
        expect_error(quickBottleneck(whe, pairId = "p1", maxNb = bad),
                     "'maxNb' must be a positive integer")
        expect_error(exactBottleneck(whe, pairId = "p1", maxNb = bad,
                                     method = "presence_absence"),
                     "'maxNb' must be a positive integer")
    }
    ## a whole number given as a double is accepted by both
    expect_identical(quickBottleneck(whe, pairId = "p1", maxNb = 50)$Nb,
                     quickBottleneck(whe, pairId = "p1", maxNb = 50L)$Nb)
})

test_that("quickBottleneck handles no shared variants gracefully", {
    vcf  <- system.file("extdata", "test_donor.vcf",
                        package = "WithinHostExperiment")
    vcf2 <- system.file("extdata", "test_independent.vcf",
                        package = "WithinHostExperiment")
    whe <- readWithinHost(c(vcf, vcf2),
        colData = S4Vectors::DataFrame(
            sample_id = c("d", "ind"),
            role      = c("donor", "recipient"),
            pair_id   = c("p2", "p2")),
        caller = "ivar")
    nb <- quickBottleneck(whe, pairId = "p2", maxNb = 20L)
    expect_true(is.list(nb))
})

# ------------------------------------------------------------------
# The approximate beta-binomial likelihood of quickBottleneck()
# ------------------------------------------------------------------

## The likelihood of one donor variant as Sobel Leonard et al. (2017)
## give it for the approximate method: over k = 0..Nb founders carrying
## the variant, the Beta(k, Nb - k) density at a called recipient
## frequency, or its probability below the calling threshold, weighted
## by Binomial(Nb, nu_d). dbeta() and pbeta() take Beta(0, b) as a point
## mass at 0 and Beta(a, 0) as a point mass at 1.
.published_bb <- function(nu_d, nu_r, Nb, threshold) {
    k <- 0:Nb
    p_k <- stats::dbinom(k, Nb, nu_d)
    if (nu_r >= threshold) {
        log(sum(stats::dbeta(nu_r, k, Nb - k) * p_k))
    } else {
        log(sum(stats::pbeta(threshold, k, Nb - k) * p_k))
    }
}

## A pair from donor and recipient frequencies; NA is a site without a
## recipient call
.pair_from_freqs <- function(donor, recipient) {
    n <- length(donor)
    gr <- GenomicRanges::GRanges("seg",
                                 IRanges::IRanges(seq_len(n) * 10L, width = 1))
    S4Vectors::mcols(gr)$ref <- "A"
    S4Vectors::mcols(gr)$alt <- "G"
    WithinHostExperiment(
        assays = list(altFreq = cbind(d = donor, r = recipient)),
        rowRanges = gr,
        colData = S4Vectors::DataFrame(sample_id = c("d", "r"),
            role = c("donor", "recipient"), pair_id = c("p", "p"),
            row.names = c("d", "r")))
}

## Frequencies drawn from the model: of Nb founders, k ~ Binomial(Nb,
## donor frequency) carry the variant, the recipient frequency is
## Beta(k, Nb - k), and one below threshold is not called
.sim_freqs <- function(n, Nb, threshold = 0.03) {
    donor <- stats::runif(n, threshold, 0.5)
    k <- stats::rbinom(n, Nb, donor)
    recipient <- ifelse(k == Nb, 1, 0)
    mid <- k > 0L & k < Nb
    recipient[mid] <- stats::rbeta(sum(mid), k[mid], Nb - k[mid])
    recipient[recipient < threshold] <- NA
    list(donor = donor, recipient = recipient)
}

test_that(".bbSiteLogLik() is the published likelihood up to 1 - threshold (was: the mass of k = Nb added to the densities, and shapes moved by 0.001)", {
    bb <- WithinHostExperiment:::.bbSiteLogLik
    grid <- expand.grid(nu_d = c(0.03, 0.1, 0.3, 0.5, 0.8, 0.97),
                        nu_r = c(0, 0.01, 0.029, 0.03, 0.1, 0.3, 0.5, 0.7,
                                 0.9, 0.97),
                        Nb = c(1L, 2L, 3L, 5L, 10L, 20L, 50L, 100L, 200L),
                        threshold = c(0.01, 0.03, 0.1))
    grid <- grid[grid$nu_r <= 1 - grid$threshold, ]
    pkg <- mapply(bb, grid$nu_d, grid$nu_r, grid$Nb, grid$threshold)
    ref <- mapply(.published_bb, grid$nu_d, grid$nu_r, grid$Nb,
                  grid$threshold)
    ## one founder cannot give a recipient both alleles
    none <- grid$Nb == 1L & grid$nu_r >= grid$threshold
    expect_identical(pkg == -Inf, none)
    expect_identical(ref == -Inf, none)
    expect_true(all(is.finite(ref[!none])))
    expect_lt(max(abs(pkg - ref)[!none]), 1e-10)
    ## both ends of the window are scored by the density
    for (th in c(0.01, 0.03, 0.1)) {
        for (nb in c(2L, 7L, 60L)) {
            expect_equal(bb(0.3, th, nb, th), .published_bb(0.3, th, nb, th),
                         tolerance = 1e-12)
            expect_equal(bb(0.3, 1 - th, nb, th),
                         .published_bb(0.3, 1 - th, nb, th),
                         tolerance = 1e-12)
        }
    }
})

test_that(".bbSiteLogLik() gives the closed forms for one, two and three founders", {
    bb <- function(...) exp(WithinHostExperiment:::.bbSiteLogLik(...))
    d <- 0.4
    x <- 0.3
    th <- 0.03
    ## one founder: the recipient lacks the variant or is fixed for it
    expect_equal(bb(d, 0, 1L, th), 1 - d)
    expect_identical(bb(d, x, 1L, th), 0)
    expect_equal(bb(d, 1, 1L, th), d)
    ## two founders: with one of each kind the frequency is uniform
    expect_equal(bb(d, 0, 2L, th), (1 - d)^2 + 2 * d * (1 - d) * th)
    expect_equal(bb(d, x, 2L, th), 2 * d * (1 - d))
    expect_equal(bb(d, 1, 2L, th), d^2 + 2 * d * (1 - d) * th)
    ## three founders: densities 2 * (1 - x) for one carrier and 2 * x
    ## for two, with probabilities 1 - (1 - th)^2 and th^2 below th
    expect_equal(bb(d, 0, 3L, th),
                 (1 - d)^3 + 3 * d * (1 - d)^2 * (1 - (1 - th)^2) +
                     3 * d^2 * (1 - d) * th^2)
    expect_equal(bb(d, x, 3L, th),
                 6 * d * (1 - d) * ((1 - d) * (1 - x) + d * x))
    expect_equal(bb(d, 1, 3L, th),
                 d^3 + 3 * d^2 * (1 - d) * (1 - (1 - th)^2) +
                     3 * d * (1 - d)^2 * th^2)
})

test_that("the three cases of .bbSiteLogLik() are one distribution of the recipient frequency (was: total above 1)", {
    bb <- function(...) exp(WithinHostExperiment:::.bbSiteLogLik(...))
    th <- 0.03
    for (nb in c(1L, 2L, 3L, 8L, 40L)) {
        for (d in c(0.05, 0.4, 0.9)) {
            called <- stats::integrate(function(x) {
                vapply(x, function(v) bb(d, v, nb, th), numeric(1))
            }, th, 1 - th, rel.tol = 1e-10)$value
            expect_equal(bb(d, 0, nb, th) + called + bb(d, 1, nb, th), 1,
                         tolerance = 1e-8)
        }
    }
})

test_that("a recipient frequency above 1 - threshold is scored as the other allele below threshold (was: a density plus the mass of k = Nb)", {
    bb <- WithinHostExperiment:::.bbSiteLogLik
    grid <- expand.grid(nu_d = c(0.03, 0.1, 0.3, 0.5, 0.8, 0.97),
                        nu_r = c(0.95, 0.98, 0.999, 1),
                        Nb = c(1L, 2L, 3L, 5L, 10L, 20L, 50L, 100L, 200L),
                        threshold = c(0.01, 0.03, 0.1))
    grid <- grid[grid$nu_r > 1 - grid$threshold, ]
    expect_gt(nrow(grid), 400L)
    pkg <- mapply(bb, grid$nu_d, grid$nu_r, grid$Nb, grid$threshold)
    ## the published term for a variant below threshold, for the allele
    ## whose frequencies are 1 - nu_d and 1 - nu_r
    other <- mapply(.published_bb, 1 - grid$nu_d, 1 - grid$nu_r, grid$Nb,
                    grid$threshold)
    expect_true(all(is.finite(other)))
    expect_lt(max(abs(pkg - other)), 1e-10)
    ## the probability of a frequency above 1 - threshold, written out
    ## where 1 - pbeta() keeps its precision
    upper <- function(nu_d, Nb, threshold) {
        k <- 0:Nb
        log(sum((1 - stats::pbeta(1 - threshold, k, Nb - k)) *
                    stats::dbinom(k, Nb, nu_d)))
    }
    for (nb in 1:5) {
        for (d in c(0.1, 0.5, 0.9)) {
            expect_equal(bb(d, 0.99, nb, 0.03), upper(d, nb, 0.03),
                         tolerance = 1e-9)
        }
    }
    ## the score is the same wherever above 1 - threshold the frequency is
    expect_identical(bb(0.3, 0.98, 7L, 0.03), bb(0.3, 1, 7L, 0.03))
    expect_true(is.finite(bb(0.3, 1, 7L, 0.03)))
    ## and the same whichever allele of the site is taken as the variant
    sym <- expand.grid(nu_d = c(0.0625, 0.25, 0.5, 0.75),
                       nu_r = c(0, 0.015625, 0.03125, 0.25, 0.5, 0.75),
                       Nb = c(1L, 2L, 6L, 30L, 150L))
    a <- mapply(bb, sym$nu_d, sym$nu_r, sym$Nb, 0.03125)
    b <- mapply(bb, 1 - sym$nu_d, 1 - sym$nu_r, sym$Nb, 0.03125)
    expect_identical(a == -Inf, b == -Inf)
    expect_lt(max(abs(a - b)[is.finite(a)]), 1e-10)
})

test_that("quickBottleneck() maximises the published likelihood on the example pair (was: Nb 3 with an interval from 1)", {
    whe <- .make_pair_whe()
    vb <- donorVariantFrequencies(whe, pairId = "p1")
    ll <- vapply(1:50, function(nb) {
        sum(mapply(.published_bb, vb$donor_freq, vb$recipient_freq, nb, 0.03))
    }, numeric(1))
    q <- quickBottleneck(whe, pairId = "p1", maxNb = 50L)
    expect_identical(q$Nb, as.numeric(which.max(ll)))
    expect_identical(q$ci, as.numeric(range(which(ll >= max(ll) - 1.92))))
    expect_equal(q$loglik, max(ll), tolerance = 1e-12)
    expect_identical(q$Nb, 4)
    expect_identical(q$ci, c(2, 8))
    ## the recipient carries five of the donor variants at intermediate
    ## frequencies, which one founder cannot give
    expect_identical(sum(vb$recipient_freq >= 0.03 &
                             vb$recipient_freq <= 0.97), 5L)
    expect_identical(ll[1], -Inf)
    expect_error(quickBottleneck(whe, pairId = "p1", maxNb = 1L),
                 "not finite at any Nb from 1 to 1")
    ## a donor variant at 95% that the recipient carries at 16% (was: Nb
    ## 22, as the mass of k = Nb outweighed the densities at large Nb)
    donor <- c(0.95, 0.59, 0.12, 0.49)
    recipient <- c(0.16, 0.44, 0.09, 0.49)
    ll <- vapply(1:100, function(nb) {
        sum(mapply(.published_bb, donor, recipient, nb, 0.03))
    }, numeric(1))
    q <- quickBottleneck(.pair_from_freqs(donor, recipient), pairId = "p",
                         maxNb = 100L)
    expect_identical(q$Nb, as.numeric(which.max(ll)))
    expect_identical(q$ci, as.numeric(range(which(ll >= max(ll) - 1.92))))
    expect_identical(q$Nb, 4)
    expect_identical(q$ci, c(2, 7))
})

test_that("quickBottleneck() gives the same estimate whichever allele of each site is the variant (was: not the same)", {
    ## shared, lost, shared, fixed in the recipient, above 1 - threshold
    ## in the recipient, and lost; every complement is exact
    donor <- c(0.25, 0.125, 0.5, 0.375, 0.75, 0.0625)
    recipient <- c(0.5, 0, 0.25, 1, 0.984375, 0)
    th <- 0.03125
    a <- quickBottleneck(.pair_from_freqs(donor, recipient), pairId = "p",
                         maxNb = 40L, threshold = th)
    b <- quickBottleneck(.pair_from_freqs(1 - donor, 1 - recipient),
                         pairId = "p", maxNb = 40L, threshold = th)
    expect_identical(a$n_variants, 6L)
    expect_true(is.finite(a$loglik))
    expect_equal(a[c("Nb", "ci", "loglik", "n_variants")],
                 b[c("Nb", "ci", "loglik", "n_variants")])
    ## a recipient frequency of 1 and one just above 1 - threshold are
    ## the same observation
    near <- quickBottleneck(.pair_from_freqs(donor,
                                             c(0.5, 0, 0.25, 0.97, 1, 0)),
                            pairId = "p", maxNb = 40L, threshold = th)
    expect_equal(near[c("Nb", "ci", "loglik")], a[c("Nb", "ci", "loglik")])
})

## Evaluate code after set.seed(seed), then put the generator back where
## it was, so that the draws of later tests do not depend on this file
.with_seed <- function(seed, code) {
    old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(if (is.null(old)) {
        rm(".Random.seed", envir = globalenv())
    } else {
        assign(".Random.seed", old, envir = globalenv())
    })
    set.seed(seed)
    code
}

test_that("quickBottleneck() recovers the bottleneck size of pairs drawn from its model (was: 1 where the true size is 2)", {
    run <- function(n, Nb, maxNb = 40L) {
        f <- .sim_freqs(n, Nb)
        quickBottleneck(.pair_from_freqs(f$donor, f$recipient), pairId = "p",
                        maxNb = maxNb)
    }
    stats::runif(1)
    before <- get(".Random.seed", envir = globalenv())
    ## sixty donor variants with one, two and ten founders, then twelve
    ## smaller pairs with two founders, drawn in this order
    sims <- .with_seed(20261216, list(
        one = run(60L, 1L),
        two = run(60L, 2L),
        ten = run(60L, 10L),
        small = vapply(seq_len(12L), function(i) {
            q <- run(30L, 2L, maxNb = 20L)
            c(q$Nb, q$ci)
        }, numeric(3))))
    ## the generator is left as it was found
    expect_identical(get(".Random.seed", envir = globalenv()), before)
    ## one founder: every donor variant is lost or fixed in the recipient
    one <- sims$one
    expect_identical(one$Nb, 1)
    expect_true(is.finite(one$loglik))
    ## the properties, not the exact draws: the estimate is near the true
    ## size and the interval holds it
    two <- sims$two
    expect_true(two$Nb %in% c(2, 3))
    expect_true(two$ci[1] <= 2 && two$ci[2] >= 2)
    ten <- sims$ten
    expect_lte(abs(ten$Nb - 10), 3)
    expect_true(ten$ci[1] <= 10 && ten$ci[2] >= 10)
    expect_lt(ten$ci[2], 40)
    small <- sims$small
    expect_identical(stats::median(small[1, ]), 2)
    expect_gte(sum(small[2, ] <= 2 & small[3, ] >= 2), 11L)
})

test_that("quickBottleneck() keeps its documented errors and messages", {
    expect_error(quickBottleneck("not_whe", pairId = "p"),
                 "'whe' must be a WithinHostExperiment object")
    whe <- .pair_from_freqs(c(0.3, 0.2, 1), c(0.4, NA, NA))
    expect_error(quickBottleneck(whe, pairId = "absent"),
                 "Pair 'absent' not found")
    expect_error(quickBottleneck(whe, pairId = "p", threshold = 0.5),
                 "'threshold' must be a single number above 0 and below 0.5")
    expect_error(quickBottleneck(whe, pairId = "p", maxNb = 0L),
                 "'maxNb' must be a positive integer")
    ## a donor variant above 1 - threshold is left out and counted
    expect_message(q <- quickBottleneck(whe, pairId = "p", maxNb = 30L),
                   "1 donor variant site\\(s\\) above 1 - threshold")
    expect_identical(q$n_variants, 2L)
    expect_identical(q$n_excluded,
                     c(recipient_failed_qc = 0L, unknown_depth = 0L,
                       donor_near_fixation = 1L))
    expect_named(q, c("Nb", "ci", "loglik", "n_variants", "n_excluded",
                      "pair_id"))
    ## the grid stops at a size that the shared variant rules out
    expect_error(suppressMessages(quickBottleneck(whe, pairId = "p",
                                                  maxNb = 1L)),
                 "not finite at any Nb from 1 to 1 for pair 'p'")
    ## nothing left to estimate from
    expect_message(none <- quickBottleneck(.pair_from_freqs(c(0.01, 0.02),
                                                            c(0.3, NA)),
                                           pairId = "p"),
                   "No donor variants above threshold for pair 'p'")
    expect_true(is.na(none$Nb))
    expect_identical(none$n_variants, 0L)
    ## the message about the two donor variants left out is let through
    ## to suppressMessages()
    suppressMessages(expect_message(
        gone <- quickBottleneck(.pair_from_freqs(c(1, 0.99), c(NA, 0.5)),
                                pairId = "p"),
        "No donor variant above threshold is left for pair 'p'"))
    expect_true(is.na(gone$Nb))
    expect_identical(gone$n_excluded[["donor_near_fixation"]], 2L)
})

test_that("quickBottleneck() warns when the estimate equals maxNb", {
    ## twenty variants that the recipient carries at the donor's frequency
    whe <- .pair_from_freqs(rep(0.3, 20L), rep(0.3, 20L))
    expect_warning(q <- quickBottleneck(whe, pairId = "p", maxNb = 50L),
                   "reached maxNb \\(50\\); the bottleneck size is censored")
    expect_identical(q$Nb, 50)
    expect_identical(q$ci[2], 50)
    ## the same warning as exactBottleneck() gives
    msg <- function(expr) {
        tryCatch(expr, warning = function(w) conditionMessage(w))
    }
    lost <- .pair_from_freqs(c(0.3, 0.2, 0.4), c(0.3, 0.2, 0.4))
    expect_identical(
        msg(quickBottleneck(lost, pairId = "p", maxNb = 5L)),
        msg(exactBottleneck(lost, pairId = "p", maxNb = 5L,
                            method = "presence_absence")))
    ## a grid of one size is censored as well
    one <- .pair_from_freqs(c(0.3, 0.2), c(NA, NA))
    expect_warning(q1 <- quickBottleneck(one, pairId = "p", maxNb = 1L),
                   "reached maxNb \\(1\\)")
    expect_identical(q1$Nb, 1)
    ## no warning for an estimate inside the grid, even where the
    ## interval reaches its end
    expect_no_warning(inside <- quickBottleneck(.make_pair_whe(),
                                                pairId = "p1", maxNb = 50L))
    expect_lt(inside$Nb, 50)
    expect_no_warning(wide <- quickBottleneck(.make_pair_whe(),
                                              pairId = "p1", maxNb = 5L))
    expect_identical(wide$Nb, 4)
    expect_identical(wide$ci[2], 5)
})

test_that(".logSumExp() passes on NaN, NA and Inf (was: dropped)", {
    lse <- WithinHostExperiment:::.logSumExp
    expect_identical(lse(c(-1, NaN, -2)), NaN)
    expect_identical(lse(c(-1, NA, -2)), NaN)
    expect_identical(lse(c(-Inf, NaN)), NaN)
    expect_identical(lse(c(-1, Inf)), Inf)
    expect_identical(lse(c(Inf, NaN)), NaN)
    ## terms of -Inf still add nothing
    expect_identical(lse(c(-Inf, -Inf)), -Inf)
    expect_identical(lse(numeric(0)), -Inf)
    expect_equal(lse(c(-Inf, log(2), log(3), -Inf)), log(5),
                 tolerance = 1e-14)
    expect_equal(lse(c(-1000, -1001, -999)),
                 -999 + log(1 + exp(-1) + exp(-2)), tolerance = 1e-14)
})

test_that("a log-likelihood that is not a number stops the estimate", {
    chk <- WithinHostExperiment:::.checkFiniteLogLik
    expect_error(chk(c(-3, NaN, -2, NA), 4L, "p9"),
                 "not a number at 2 of the bottleneck sizes from 1 to 4")
    expect_true(chk(c(-Inf, -3, -2), 3L, "p9"))
    expect_error(chk(c(-Inf, -Inf), 2L, "p9"),
                 "not finite at any Nb from 1 to 2 for pair 'p9'")
})
