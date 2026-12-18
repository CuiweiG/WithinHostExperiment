# R/bottleneck-quick.R
# Lightweight beta-binomial bottleneck MLE

#' @include bridge.R
#' @importFrom stats dbinom pbeta dbeta optimize
NULL

#' Quick bottleneck size estimation (beta-binomial approximate MLE)
#'
#' Estimates transmission bottleneck size using the approximate
#' beta-binomial method of Sobel Leonard et al. (2017), which
#' does not model sequencing depth explicitly. One term of the
#' likelihood deliberately departs from the published method; it is
#' given under Details. For the exact
#' beta-binomial method (which accounts for finite read depth)
#' or other approaches (presence-absence, KL divergence,
#' Wright-Fisher), use the \pkg{ViralBottleneck} package
#' (Zheng et al. 2025, \emph{Virus Evolution} 11:veaf071).
#' \code{\link{donorVariantFrequencies}} returns the table of
#' frequencies this function estimates from; it is not that package's
#' input.
#'
#' @param whe A \code{\link{WithinHostExperiment}} with transmission
#'   pairs defined in \code{colData}.
#' @param pairId Character. Which pair to estimate.
#' @param maxNb Integer. Maximum bottleneck size to evaluate
#'   (default: 200); a single whole number of at least 1. An estimate
#'   equal to \code{maxNb} comes with a warning, as from
#'   \code{\link{exactBottleneck}}: the grid, not the data, then sets
#'   it.
#' @param threshold Numeric. Variant calling threshold (default: 0.03), a
#'   single number above 0 and below 0.5.
#'
#' @details
#' Of the \code{Nb} genomes that found the recipient's infection, the
#' number \eqn{k} that carry a donor variant of frequency
#' \eqn{\nu_d}{nu_d} is binomial with size \code{Nb} and probability
#' \eqn{\nu_d}{nu_d}. Given \eqn{k}, the recipient frequency of the
#' variant is \eqn{\mathrm{Beta}(k, Nb - k)}{Beta(k, Nb - k)}, which is a
#' point mass at 0 for \eqn{k = 0} and a point mass at 1 for
#' \eqn{k = Nb}. What a donor variant adds to the likelihood depends on
#' the recipient frequency \eqn{\nu_r}{nu_r} recorded for it:
#' \describe{
#'   \item{below \code{threshold}}{The variant was not called in the
#'     recipient. The term is the sum, over \eqn{k} from 0 to
#'     \code{Nb}, of the probability of \eqn{k} times the probability,
#'     given \eqn{k}, of a recipient frequency below \code{threshold}.}
#'   \item{from \code{threshold} to \code{1 - threshold}}{The term is
#'     the sum, over \eqn{k} from 1 to \code{Nb - 1}, of the probability
#'     of \eqn{k} times the density, given \eqn{k}, of the recipient
#'     frequency at \eqn{\nu_r}{nu_r}. The point masses of \eqn{k = 0}
#'     and \eqn{k = Nb} have no density there.}
#'   \item{above \code{1 - threshold}}{The other allele of the site was
#'     not called in the recipient. The term is the sum, over \eqn{k}
#'     from 0 to \code{Nb}, of the probability of \eqn{k} times the
#'     probability, given \eqn{k}, of a recipient frequency above
#'     \code{1 - threshold}.}
#' }
#' The first two terms are those of Sobel Leonard et al. (2017), with the
#' shapes \eqn{k} and \eqn{Nb - k} as published. Under this model a
#' recipient that carries both alleles of a site was founded by at least
#' one genome of each kind, so a donor variant found in the recipient at
#' a frequency from \code{threshold} to \code{1 - threshold} has
#' likelihood 0 at \code{Nb = 1}: for a pair with such a variant the
#' estimate and both ends of its interval are at least 2. The method
#' scores the recorded recipient frequency as it stands, with no term
#' for sequencing error, so one recipient call at a frequency from
#' \code{threshold} to \code{1 - threshold} rules out \code{Nb = 1}
#' whether or not the call is genuine. Where a single founder is
#' plausible and such a call may be an error, the interval can leave out
#' the true size; \code{\link{exactBottleneck}} with
#' \code{method = "exact_bb"} works from read counts, and its terms for
#' \eqn{k = 0} and \eqn{k = Nb} allow for misread bases.
#'
#' The third term goes beyond the published method, which uses the beta
#' density at every called frequency; the point mass of \eqn{k = Nb}
#' has no density at a recipient frequency of 1, whatever \code{Nb}.
#' The term used here is the published one for a variant below
#' \code{threshold}, applied to the other allele of the site, whose
#' recipient frequency \eqn{1 - \nu_r}{1 - nu_r} is below
#' \code{threshold}. A recipient
#' frequency above \code{1 - threshold} is thus read as one that the
#' caller cannot tell from fixation, as one below \code{threshold} is
#' read as one it cannot tell from absence, and the likelihood of a site
#' is the same whichever of its two alleles is taken as the variant.
#'
#' As in the published method, the donor variants used have frequencies
#' from \code{threshold} to \code{1 - threshold}; those above are left
#' out, with a message, since a donor variant at frequency 1 that the
#' recipient lacks has probability 0 under every \code{Nb}. The function
#' stops with an error when the log-likelihood is not finite at any
#' \code{Nb} of the grid, where it would otherwise return \code{Nb = 1}.
#' With \code{maxNb = 1} it stops in this way for a pair in which the
#' recipient carries a donor variant at a frequency from
#' \code{threshold} to \code{1 - threshold}.
#'
#' @return A named list: Nb (MLE), ci (95\% CI), loglik,
#'   n_variants, n_excluded, pair_id. \code{n_excluded} is a named
#'   integer, as from \code{\link{exactBottleneck}}, of the donor
#'   variants at or above \code{threshold} left out:
#'   \code{recipient_failed_qc}, sites where QC removed a recipient call
#'   at or above \code{threshold}, which is not an absence (see
#'   \code{\link{donorVariantFrequencies}}); \code{unknown_depth}, always 0
#'   here, since this method does not use depths; and
#'   \code{donor_near_fixation}, donor variants above
#'   \code{1 - threshold}.
#'
#' @references
#' Sobel Leonard A et al. (2017). Transmission Bottleneck Size
#' Estimation from Pathogen Deep-Sequencing Data, with an Application to
#' Human Influenza A Virus. \emph{J Virol} 91:e00171-17.
#' \doi{10.1128/JVI.00171-17}
#'
#' @export
#' @examples
#' vcf1 <- system.file("extdata", "test_donor.vcf",
#'     package = "WithinHostExperiment")
#' vcf2 <- system.file("extdata", "test_recipient.vcf",
#'     package = "WithinHostExperiment")
#' whe <- readWithinHost(c(vcf1, vcf2),
#'     colData = S4Vectors::DataFrame(
#'         sample_id = c("donor", "recipient"),
#'         role = c("donor", "recipient"),
#'         pair_id = c("p1", "p1")),
#'     caller = "ivar")
#' quickBottleneck(whe, pairId = "p1", maxNb = 50L)
quickBottleneck <- function(whe, pairId, maxNb = 200L, threshold = 0.03) {
    if (!is(whe, "WithinHostExperiment"))
        stop("'whe' must be a WithinHostExperiment object.")
    maxNb <- .checkMaxNb(maxNb)
    threshold <- .checkThreshold(threshold)

    ## Get donor-recipient frequencies
    input <- .bottleneckInput(whe, pairId = pairId, threshold = threshold)
    kept <- .dropNearFixed(input$table, threshold, "quickBottleneck()")
    vb_input <- kept$table
    n_excluded <- .nExcluded(recipient_failed_qc = input$n_failed_qc,
                             donor_near_fixation = kept$n_near)
    if (nrow(vb_input) == 0L) {
        .emptyMessage(pairId, n_excluded)
        return(list(Nb = NA_real_, ci = c(NA_real_, NA_real_),
                    loglik = NA_real_, n_variants = 0L,
                    n_excluded = n_excluded, pair_id = pairId))
    }

    d_freqs <- vb_input$donor_freq
    r_freqs <- vb_input$recipient_freq

    ## Scan log-likelihood over Nb = 1 to maxNb
    ## Vectorized over variant sites for each Nb
    ll_vals <- vapply(seq_len(maxNb), function(nb) {
        site_lls <- vapply(seq_along(d_freqs), function(i) {
            .bbSiteLogLik(d_freqs[i], r_freqs[i], nb, threshold)
        }, numeric(1))
        sum(site_lls)
    }, numeric(1))
    .checkFiniteLogLik(ll_vals, maxNb, pairId)

    mle_idx <- which.max(ll_vals)
    nb_mle  <- mle_idx
    max_ll  <- ll_vals[mle_idx]
    .warnAtMaxNb(nb_mle, maxNb)

    ## 95% CI via likelihood ratio (chi-sq df=1, cutoff = 1.92)
    ci_cutoff <- max_ll - 1.92
    in_ci     <- which(ll_vals >= ci_cutoff)
    ci_lo     <- min(in_ci)
    ci_hi     <- max(in_ci)

    list(
        Nb         = as.numeric(nb_mle),
        ci         = c(as.numeric(ci_lo), as.numeric(ci_hi)),
        loglik     = max_ll,
        n_variants = nrow(vb_input),
        n_excluded = n_excluded,
        pair_id    = pairId
    )
}

## As in the published estimators that work from frequencies, use the
## donor variants from threshold to 1 - threshold: one at frequency 1 that
## the recipient lacks has probability 0 under every Nb
.dropNearFixed <- function(vb_input, threshold, what) {
    near_fixed <- vb_input$donor_freq > 1 - threshold
    n_near <- sum(near_fixed)
    if (n_near > 0L)
        message(what, " uses donor variants from threshold to ",
                "1 - threshold: ", n_near, " donor variant site(s) above ",
                "1 - threshold (", 1 - threshold, ") were left out.")
    list(table = vb_input[!near_fixed, , drop = FALSE], n_near = n_near)
}

## Warn when the estimate is the last size of the grid: a larger size
## that was not tried may have a higher likelihood
.warnAtMaxNb <- function(nb_mle, maxNb) {
    if (nb_mle == maxNb)
        warning("The maximum likelihood estimate reached maxNb (", maxNb,
                "); the bottleneck size is censored by the grid. ",
                "Increase maxNb.", call. = FALSE)
    invisible(nb_mle)
}

## Stop when no Nb of the grid has a finite log-likelihood, where
## which.max() would return Nb = 1, or when the log-likelihood is not a
## number at some Nb, which which.max() would pass over
.checkFiniteLogLik <- function(ll_vals, maxNb, pairId) {
    if (!any(is.finite(ll_vals)))
        stop("The log-likelihood is not finite at any Nb from 1 to ", maxNb,
             " for pair '", pairId, "', so there is no estimate: some ",
             "donor variant has probability 0 at each of these bottleneck ",
             "sizes, as one at frequency 1 that the recipient lacks has at ",
             "every size, and one that the recipient carries beside the ",
             "other allele can have at Nb = 1.",
             call. = FALSE)
    if (anyNA(ll_vals))
        stop("The log-likelihood is not a number at ", sum(is.na(ll_vals)),
             " of the bottleneck sizes from 1 to ", maxNb, " for pair '",
             pairId, "', so there is no estimate.", call. = FALSE)
    invisible(TRUE)
}

## Say that a pair has no donor variant to estimate from
.emptyMessage <- function(pairId, n_excluded) {
    if (sum(n_excluded) > 0L) {
        message("No donor variant above threshold is left for pair '",
                pairId, "' once those left out are set aside.")
    } else {
        message("No donor variants above threshold for pair '",
                pairId, "'.")
    }
}

## Log-likelihood of one donor variant at bottleneck size Nb. Of the Nb
## founders, k ~ Binomial(Nb, nu_d) carry the variant, and the recipient
## frequency given k is Beta(k, Nb - k): a point mass at 0 for k = 0 and
## at 1 for k = Nb, a density with whole-number shapes in between.
##   nu_r below threshold: the probability of a frequency below threshold,
##     which is 1 for k = 0 and 0 for k = Nb;
##   nu_r from threshold to 1 - threshold: the density at nu_r, which is 0
##     for k = 0 and for k = Nb, so the sum is empty at Nb = 1;
##   nu_r above 1 - threshold: the probability of a frequency above
##     1 - threshold, which is 0 for k = 0 and 1 for k = Nb. This is the
##     first case for the other allele of the site.
## The first two cases are the published likelihood; the third is not.
#' @keywords internal
.bbSiteLogLik <- function(nu_d, nu_r, Nb, threshold) {
    k <- 0:Nb
    log_p_k <- dbinom(k, Nb, nu_d, log = TRUE)
    log_p_obs <- rep(-Inf, Nb + 1L)
    inner <- k > 0L & k < Nb
    alpha  <- k[inner]
    beta_p <- Nb - alpha

    if (nu_r < threshold) {
        log_p_obs[inner] <- pbeta(threshold, alpha, beta_p, log.p = TRUE)
        log_p_obs[1L] <- 0
    } else if (nu_r > 1 - threshold) {
        log_p_obs[inner] <- pbeta(1 - threshold, alpha, beta_p,
                                  lower.tail = FALSE, log.p = TRUE)
        log_p_obs[Nb + 1L] <- 0
    } else {
        log_p_obs[inner] <- dbeta(nu_r, alpha, beta_p, log = TRUE)
    }
    .logSumExp(log_p_k + log_p_obs)
}

## threshold as a single number above 0 and below 0.5, or an error: at 0
## every recipient frequency counts as present, and from 0.5 the window
## from threshold to 1 - threshold holds no donor variant
.checkThreshold <- function(threshold) {
    ok <- is.numeric(threshold) && length(threshold) == 1L &&
        is.finite(threshold) && threshold > 0 && threshold < 0.5
    if (!ok)
        stop("'threshold' must be a single number above 0 and below 0.5, ",
             "got ", paste(format(threshold), collapse = ", "), ".",
             call. = FALSE)
    threshold
}

## maxNb as a single whole number of at least 1, or an error
.checkMaxNb <- function(maxNb) {
    ok <- is.numeric(maxNb) && length(maxNb) == 1L && is.finite(maxNb) &&
        maxNb >= 1 && maxNb == round(maxNb) &&
        maxNb <= .Machine$integer.max
    if (!ok)
        stop("'maxNb' must be a positive integer, got ",
             paste(format(maxNb), collapse = ", "), ".")
    as.integer(maxNb)
}

## log(sum(exp(x))). A term of -Inf adds nothing. A term that is NaN or
## NA makes the result NaN, and otherwise a term of Inf makes it Inf
#' @keywords internal
.logSumExp <- function(x) {
    if (anyNA(x)) return(NaN)
    x <- x[x > -Inf]
    if (length(x) == 0L) return(-Inf)
    mx <- max(x)
    if (mx == Inf) return(Inf)
    mx + log(sum(exp(x - mx)))
}
