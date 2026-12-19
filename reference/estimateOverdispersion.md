# Estimate the overdispersion of technical replicates

Estimates the overdispersion of the beta-binomial model that
[`calcReplicateConcordance`](calcReplicateConcordance.md) tests
replicates against, from the replicate pairs of the object, with an
interval from resampling replicate groups.

## Usage

``` r
estimateOverdispersion(
  whe,
  method = c("robust", "likelihood"),
  detectionLimit = NA_real_,
  requireBothDetected = TRUE,
  nBoot = 200L,
  level = 0.95
)
```

## Arguments

- whe:

  A [`WithinHostExperiment`](WithinHostExperiment-class.md) as for
  [`calcReplicateConcordance`](calcReplicateConcordance.md).

- method:

  Character. `"robust"` (default) allows a share of the pairs to be
  unrelated, so that discordant calls are not counted as dispersion;
  `"likelihood"` takes every pair as two samples of one frequency, and
  suits replicates of variants known to be genuine, such as a spike-in.

- detectionLimit, requireBothDetected:

  As for [`calcReplicateConcordance`](calcReplicateConcordance.md): the
  caller's reporting limit, and whether only the sites called by both
  replicates are used.

- nBoot:

  Integer scalar. Number of resamples of the replicate groups for the
  interval (default: 200); 0 for none.

- level:

  Numeric scalar. Coverage of the interval (default: 0.95).

## Value

A `DataFrame` with one row and the columns `overdispersion`, the
estimate; `lower` and `upper`, the percentile interval, `NA` without
resampling or with a single replicate group; `unrelated_share`, the
share of pairs the robust estimate set aside as unrelated, `NA` for
`"likelihood"`; `n_pairs` and `n_groups`, the pairs and replicate groups
used; and `method`.

## Details

Two replicates of one site cannot say how dispersed replicates are, so
the estimate is one value shared by all pairs. For each pair the
frequency of the site is unknown. It is not estimated, since one
frequency estimated from every two counts would bias the overdispersion
towards half its value; it is integrated out of the pair's likelihood
against the distribution of the frequencies that the object's replicates
report, smoothed on the logit scale. The likelihood is that of the pair
as the object holds it: given that it was kept, and with a replicate
that made no call entered as a count below the detection limit (see
[`calcReplicateConcordance`](calcReplicateConcordance.md)). The estimate
maximises the product over pairs. The likelihood is computed on a grid
of overdispersions from 0 to 1/3. Unless the best point is the top of
the grid, the maximum is then placed between grid points by a parabola:
on the log scale through the best point and its two neighbours, or, when
the best point is 0 or the first positive point, on the linear scale
through the first three points, with 0 as the estimate if that parabola
peaks below 0.

With `"robust"` each pair is, with some probability, a pair of unrelated
frequencies instead, two draws from that same distribution, and the
probability is estimated along with the overdispersion. Without it, a
few calls whose replicates disagree outright would be explained as
dispersion, and the test would then find nothing discordant; with it,
what is left to the overdispersion is the spread of the pairs that do
agree.

Sites of one sample share its library, so the interval resamples
replicate groups, not sites. It is a percentile interval and needs
several groups to mean anything; with one group none is given. In
simulation it was too narrow: the nominal 95% interval held the true
value in about nine data sets in ten, and in fewer where the estimate
was biased, so it is best read as a lower bound on the uncertainty.
Bias-corrected percentiles of the same resamples did no better overall.
A profile likelihood, which treats the pairs as independent, did a
little better on average while the samples shared one overdispersion and
their sites were independent, but much worse when the samples'
overdispersions differed, and worse the more the sites of a library were
correlated. The resampling uses R's random number generator, so set a
seed for a reproducible interval.

The estimate is much the slowest step of the replicate check, because
the likelihood of every pair is integrated over its unknown frequency at
each overdispersion tried: of the order of a minute for a thousand pairs
on one core, where testing them takes seconds (simulated call sets at
depths near 3,000, timed by `inst/scripts/measure_scaling.R` in the
package's repository, which also records the machine it ran on).
Resampling adds little, the likelihoods being computed once. For a study
with many thousands of pairs, estimate the overdispersion from the pairs
of some of its replicate groups and give that value to the rule; a rule
left to estimate from 2,000 pairs or more prints a message.

One value for all samples is a simplification: in the dilution series of
Farjo *et al.* (2024) the overdispersion of spiked-in variants rose with
the cycle threshold of the sample, that is, as its input fell. Input is
not the only cause of such differences: samples held in another medium,
or prepared by another protocol, can differ in overdispersion at the
same input. One value for samples that differ several-fold is too small
for the most dispersed, whose genuine variants the test then flags, and
too large for the least, whose discordant ones it passes. Where samples
fall into groups of similar input and preparation, estimate the
overdispersion within each group, on the columns of the object that hold
its samples, and pass the values to
[`calcReplicateConcordance`](calcReplicateConcordance.md) and
[`ConcordanceRule`](ConcordanceRule.md) as a vector named by replicate
group; each estimate needs twenty pairs or more. One value need not hold
at every frequency either: a bias towards one allele multiplies the odds
of that allele, and one that differed between libraries would add spread
that, relative to the model's own, is largest near 50% and smallest
towards 0 and 100%, so that where the frequencies of the pairs span a
wide range the test may flag those nearest 50% more often than its
level.

Two kinds of pair mislead the robust estimate, and its output does not
identify them. First, artefacts that arise at a fixed rate per read, in
both libraries, agree about as closely as binomial sampling allows;
where a caller reports many of them, they enter as agreeing pairs and
pull the estimate below the overdispersion of genuine variants. Where
they lie at low frequencies, as those of callers without a frequency
limit often do, they can be kept out by setting the calls below a floor
such as 1% to `NA`, in a copy of the object, and giving the floor as
`detectionLimit`. Second, where samples differ in overdispersion, some
pairs of the more dispersed samples look unrelated and are set aside,
which pulls the estimate below what all the pairs would give, towards
the value of the less dispersed. The interval widens and
`unrelated_share` rises, as they do with discordant pairs. An estimate
from variants known to be genuine, with `"likelihood"`, is free of the
first, and estimates within groups of similar samples avoid the second.

## References

Farjo M *et al.* (2024). Within-host evolutionary dynamics and tissue
compartmentalization during acute SARS-CoV-2 infection. *J Virol*
98:e01618-23.
[doi:10.1128/jvi.01618-23](https://doi.org/10.1128/jvi.01618-23)

## See also

[`calcReplicateConcordance`](calcReplicateConcordance.md),
[`ConcordanceRule`](ConcordanceRule.md).

## Examples

``` r
## Forty sites in two replicates of one sample, simulated with an
## overdispersion of 0.004
set.seed(1)
n_sites <- 40
p <- runif(n_sites, 0.05, 0.4)
depth <- matrix(2000L, n_sites, 2)
lib <- matrix(rbeta(2 * n_sites, p * 249, (1 - p) * 249), n_sites, 2)
alt <- matrix(rbinom(2 * n_sites, 2000L, lib), n_sites, 2)
whe <- WithinHostExperiment(
    assays = list(altFreq = alt / depth, altCount = alt,
                  totalDepth = depth),
    rowRanges = GenomicRanges::GRanges("seg",
        IRanges::IRanges(seq_len(n_sites), width = 1)),
    colData = S4Vectors::DataFrame(
        sample_id = c("rep1", "rep2"),
        replicate_group = c("s1", "s1")))
estimateOverdispersion(whe, method = "likelihood", nBoot = 0)
#> DataFrame with 1 row and 7 columns
#>   overdispersion     lower     upper unrelated_share   n_pairs  n_groups
#>        <numeric> <numeric> <numeric>       <numeric> <integer> <integer>
#> 1      0.0034383        NA        NA              NA        40         1
#>        method
#>   <character>
#> 1  likelihood
```
