# Quick bottleneck size estimation (beta-binomial approximate MLE)

Estimates transmission bottleneck size using the approximate
beta-binomial method of Sobel Leonard et al. (2017), which does not
model sequencing depth explicitly. One term of the likelihood
deliberately departs from the published method; it is given under
Details. For the exact beta-binomial method (which accounts for finite
read depth) or other approaches (presence-absence, KL divergence,
Wright-Fisher), use the ViralBottleneck package (Zheng et al. 2025,
*Virus Evolution* 11:veaf071).
[`donorVariantFrequencies`](donorVariantFrequencies.md) returns the
table of frequencies this function estimates from; it is not that
package's input.

## Usage

``` r
quickBottleneck(whe, pairId, maxNb = 200L, threshold = 0.03)
```

## Arguments

- whe:

  A [`WithinHostExperiment`](WithinHostExperiment.md) with transmission
  pairs defined in `colData`.

- pairId:

  Character. Which pair to estimate.

- maxNb:

  Integer. Maximum bottleneck size to evaluate (default: 200); a single
  whole number of at least 1. An estimate equal to `maxNb` comes with a
  warning, as from [`exactBottleneck`](exactBottleneck.md): the grid,
  not the data, then sets it.

- threshold:

  Numeric. Variant calling threshold (default: 0.03), a single number
  above 0 and below 0.5.

## Value

A named list: Nb (MLE), ci (95% CI), loglik, n_variants, n_excluded,
pair_id. `n_excluded` is a named integer, as from
[`exactBottleneck`](exactBottleneck.md), of the donor variants at or
above `threshold` left out: `recipient_failed_qc`, sites where QC
removed a recipient call at or above `threshold`, which is not an
absence (see [`donorVariantFrequencies`](donorVariantFrequencies.md));
`unknown_depth`, always 0 here, since this method does not use depths;
and `donor_near_fixation`, donor variants above `1 - threshold`.

## Details

Of the `Nb` genomes that found the recipient's infection, the number
\\k\\ that carry a donor variant of frequency \\\nu_d\\ is binomial with
size `Nb` and probability \\\nu_d\\. Given \\k\\, the recipient
frequency of the variant is \\\mathrm{Beta}(k, Nb - k)\\, which is a
point mass at 0 for \\k = 0\\ and a point mass at 1 for \\k = Nb\\. What
a donor variant adds to the likelihood depends on the recipient
frequency \\\nu_r\\ recorded for it:

- below `threshold`:

  The variant was not called in the recipient. The term is the sum, over
  \\k\\ from 0 to `Nb`, of the probability of \\k\\ times the
  probability, given \\k\\, of a recipient frequency below `threshold`.

- from `threshold` to `1 - threshold`:

  The term is the sum, over \\k\\ from 1 to `Nb - 1`, of the probability
  of \\k\\ times the density, given \\k\\, of the recipient frequency at
  \\\nu_r\\. The point masses of \\k = 0\\ and \\k = Nb\\ have no
  density there.

- above `1 - threshold`:

  The other allele of the site was not called in the recipient. The term
  is the sum, over \\k\\ from 0 to `Nb`, of the probability of \\k\\
  times the probability, given \\k\\, of a recipient frequency above
  `1 - threshold`.

The first two terms are those of Sobel Leonard et al. (2017), with the
shapes \\k\\ and \\Nb - k\\ as published. Under this model a recipient
that carries both alleles of a site was founded by at least one genome
of each kind, so a donor variant found in the recipient at a frequency
from `threshold` to `1 - threshold` has likelihood 0 at `Nb = 1`: for a
pair with such a variant the estimate and both ends of its interval are
at least 2. The method scores the recorded recipient frequency as it
stands, with no term for sequencing error, so one recipient call at a
frequency from `threshold` to `1 - threshold` rules out `Nb = 1` whether
or not the call is genuine. Where a single founder is plausible and such
a call may be an error, the interval can leave out the true size;
[`exactBottleneck`](exactBottleneck.md) with `method = "exact_bb"` works
from read counts, and its terms for \\k = 0\\ and \\k = Nb\\ allow for
misread bases.

The third term goes beyond the published method, which uses the beta
density at every called frequency; the point mass of \\k = Nb\\ has no
density at a recipient frequency of 1, whatever `Nb`. The term used here
is the published one for a variant below `threshold`, applied to the
other allele of the site, whose recipient frequency \\1 - \nu_r\\ is
below `threshold`. A recipient frequency above `1 - threshold` is thus
read as one that the caller cannot tell from fixation, as one below
`threshold` is read as one it cannot tell from absence, and the
likelihood of a site is the same whichever of its two alleles is taken
as the variant.

As in the published method, the donor variants used have frequencies
from `threshold` to `1 - threshold`; those above are left out, with a
message, since a donor variant at frequency 1 that the recipient lacks
has probability 0 under every `Nb`. The function stops with an error
when the log-likelihood is not finite at any `Nb` of the grid, where it
would otherwise return `Nb = 1`. With `maxNb = 1` it stops in this way
for a pair in which the recipient carries a donor variant at a frequency
from `threshold` to `1 - threshold`.

## References

Sobel Leonard A et al. (2017). Transmission Bottleneck Size Estimation
from Pathogen Deep-Sequencing Data, with an Application to Human
Influenza A Virus. *J Virol* 91:e00171-17.
[doi:10.1128/JVI.00171-17](https://doi.org/10.1128/JVI.00171-17)

## Examples

``` r
vcf1 <- system.file("extdata", "test_donor.vcf",
    package = "WithinHostExperiment")
vcf2 <- system.file("extdata", "test_recipient.vcf",
    package = "WithinHostExperiment")
whe <- readWithinHost(c(vcf1, vcf2),
    colData = S4Vectors::DataFrame(
        sample_id = c("donor", "recipient"),
        role = c("donor", "recipient"),
        pair_id = c("p1", "p1")),
    caller = "ivar")
quickBottleneck(whe, pairId = "p1", maxNb = 50L)
#> $Nb
#> [1] 4
#> 
#> $ci
#> [1] 2 8
#> 
#> $loglik
#> [1] -5.466815
#> 
#> $n_variants
#> [1] 15
#> 
#> $n_excluded
#> recipient_failed_qc       unknown_depth donor_near_fixation 
#>                   0                   0                   0 
#> 
#> $pair_id
#> [1] "p1"
#> 
```
