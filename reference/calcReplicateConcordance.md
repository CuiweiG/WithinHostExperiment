# Test the agreement of technical replicates against a sampling model

For every site that a pair of technical replicates called, computes the
probability of a difference in frequency at least as large as the one
observed if both replicates sampled a single frequency, given their read
depths. The result is a table for inspection;
[`flagReplicateDiscordance`](flagReplicateDiscordance.md) and
[`flagISNV`](flagISNV.md) use the same test to flag sites.

## Usage

``` r
calcReplicateConcordance(
  whe,
  method = c("betabinom", "binomial"),
  overdispersion = NA_real_,
  detectionLimit = NA_real_,
  requireBothDetected = TRUE
)
```

## Arguments

- whe:

  A [`WithinHostExperiment`](WithinHostExperiment-class.md) with a
  `replicate_group` column in `colData` and a `totalDepth` assay. An
  `altCount` assay is used where it holds a count; elsewhere the count
  is `altFreq` times `totalDepth`, rounded.

- method:

  Character. `"betabinom"` (default) allows the replicates more spread
  than their read depths explain; `"binomial"` does not, and is the same
  test with `overdispersion = 0`.

- overdispersion:

  Numeric. The overdispersion of the beta-binomial model, between 0 and
  1/3: a single value, a vector named by replicate group, or `NA`
  (default) to estimate one value from the object's own pairs as
  [`estimateOverdispersion`](estimateOverdispersion.md) does.

- detectionLimit:

  Numeric scalar. The lowest frequency the variant caller reports, or
  `NA` (default) when there is none or it is unknown. See Details.

- requireBothDetected:

  Logical scalar. `TRUE` (default) tests the sites that both replicates
  called, given that both called them. `FALSE` also tests a site that
  only one replicate called, which needs a `detectionLimit`.

## Value

A `DataFrame` with one row per site and pair of replicates at which at
least one of the two made a call:

- site:

  Row of the site in `whe`.

- seqnames, pos:

  Sequence name and position of the site.

- replicate_group:

  The replicate group of the pair.

- sample1, sample2:

  Column names of the two replicates.

- alt1, depth1, alt2, depth2:

  Alternative allele counts and read depths. A count is `NA` for a
  replicate that did not call the site.

- reported:

  `"both"`, `"first"` or `"second"`: which replicates called the site.

- depth_imputed:

  `TRUE` when the depth of the replicate that did not call the site was
  not recorded and the median depth of that sample's calls stands in for
  it, or, for a sample with no call at all or none with a recorded
  depth, the depth of the other replicate at the site.

- freq_diff:

  The statistic: the difference in frequency, or, for a site one
  replicate did not call, the reported frequency less `detectionLimit`.

- overdispersion:

  The overdispersion used for the pair.

- p_value:

  The p-value of the pair; `NA` when it was not tested. It is held to an
  absolute accuracy of about 1e-15, so a value below about 1e-12, 0
  included, says only that the p-value is below 1e-12.

- site_p:

  The p-value of the site in its replicate group. With two replicates it
  is `p_value`; with more it is the smallest pairwise p-value times the
  number of pairs tested, at most 1.

- fdr:

  `site_p` adjusted by the method of Benjamini and Hochberg across all
  sites and replicate groups tested.

The overdispersion and how it was obtained are in
[`metadata()`](https://rdrr.io/pkg/S4Vectors/man/Annotated-class.html)
of the result.

## Details

**The model.** A replicate that reads \\x\\ alternative alleles in \\n\\
reads at a site of frequency \\p\\ is binomial when `overdispersion` is
0. With overdispersion \\\rho \> 0\\ each library carries a frequency of
its own, drawn from a beta distribution with mean \\p\\ and variance
\\\rho p (1 - p)\\, so that the count is beta-binomial with variance \\n
p (1 - p) (1 + (n - 1) \rho)\\. However deep the sequencing, a frequency
is then no better determined than \\1 / \rho\\ independent reads would
determine it, which is what a limited number of template molecules in a
library does to it. Comparing two libraries under a beta-binomial model
is the approach of deepSNV (Gerstung *et al.* 2012), which tests a
sample against its control; it is applied here to two replicates of a
call that a variant caller has already made. deepSNV holds the first
shape parameter of its beta distribution at one value for all sites, so
that \\\rho\\ rises with the frequency; here \\\rho\\ is the same at
every frequency.

**The test.** The statistic is the absolute difference of the two
frequencies, the quantity a fixed tolerance thresholds. Its p-value is
the probability, under the model, of a difference at least as large,
computed by summing the two count distributions exactly, with the common
frequency set to its maximum-likelihood estimate from the pair. The two
count distributions are taken at each replicate's depth and at the
estimated frequency, so the same difference is less surprising between
shallow replicates than between deep ones, and less surprising at 30%
than at 3%, where sampling spreads a frequency less.

**Calls below the detection limit.** A caller that reports frequencies
of at least `detectionLimit` affects the pairs in two ways, and both are
modelled. First, the pairs in the object are a selection: with
`requireBothDetected = TRUE` every probability is taken given that both
replicates reached the limit, and with `FALSE` given that at least one
did. Second, a replicate that did not call a site its partner called is
not a frequency of 0: its count is known only to lie below the limit.
Such a pair is tested, with `requireBothDetected = FALSE`, on the
smallest difference the observation allows, the reported frequency less
the limit, and the probability that a replicate stays below the limit
enters the likelihood from which the frequency is estimated. A frequency
below `detectionLimit`, taken as count over depth, shows that the table
was not cut there, and the limit is not applied to that pair. The limit
is the caller's lower limit on the alternative allele; an upper limit
that removed calls near fixation is not modelled.

Give the limit whenever the caller has one, even with
`requireBothDetected = TRUE`: the pairs in which both replicates called
the site were selected for clearing the limit, so that near it they look
more alike than they are, and a test given no limit does not allow for
that. A limit on frequency leaves no call below it at any depth but
keeps calls of a few reads where the depth is low; a limit on the number
of reads leaves no call of fewer reads at any depth, so that the lowest
frequency called falls as the depth rises. `detectionLimit` describes
only a limit on frequency. A caller with both limits is described by it
only at depths where its limit on frequency is at least as strict. The
depth of a replicate that did not call a site is the one `totalDepth`
records there. Where none is recorded, the median depth of the sample's
calls stands in, or, if the sample has no call with a recorded depth,
the other replicate's depth at the site; either is too high at a site
the library did not cover. Before calls made by one replicate are
tested, it is therefore best to put each library's depth at the sites it
did not call, from a coverage table, into the `totalDepth` of a copy of
the object kept for the test. This matters most at low input, where a
library can lose stretches of its coverage. The table should list every
position, covered or not, and count reads as the caller does; a depth of
0 leaves the call untested.

**What the test does not say.** A small p-value says that the two
replicates differ by more than the model's sampling explains. It does
not say which replicate is right, and a large p-value is not evidence
that a call is genuine: an error made alike in both replicates agrees
with itself, and at low depth few differences are large enough to stand
out. Under `"binomial"` the model has no room for the spread that
library preparation adds. In the dilution series of Farjo *et al.*
(2024), against which this package was checked, that spread was many
times the binomial one for variants known to be genuine, and
`"binomial"` flagged most of them; it is provided for comparison.

**Flags that gather.** The test takes each site on its own, but the
sites of a library are not independent. Variants carried by the same
genomes, such as the markers of a mixture of two strains, are read from
the same templates in an amplicon and move together, so that they tend
to be flagged together, though no more often than other sites. A fault
in the preparation of one library shifts all of its sites at once, and a
shift beyond the model's spread is flagged at many of them. One value
for samples that differ several-fold can be several times too small for
the most dispersed of them (see
[`estimateOverdispersion`](estimateOverdispersion.md)), and a sample
tested with such a value is likewise flagged at many of its sites,
though neither library need be at fault. Flags that gather in one pair
of replicates, or in one amplicon of a pair, point to the pair or to
that amplicon rather than to the sites. Such a pair is better examined
as a whole than filtered site by site, and then sequenced again if one
of its libraries is at fault or, if the value it was given was too
small, tested again with an overdispersion estimated within a group of
similar samples.

## References

Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a
practical and powerful approach to multiple testing. *J R Stat Soc B*
57:289–300.
[doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

Farjo M *et al.* (2024). Within-host evolutionary dynamics and tissue
compartmentalization during acute SARS-CoV-2 infection. *J Virol*
98:e01618-23.
[doi:10.1128/jvi.01618-23](https://doi.org/10.1128/jvi.01618-23)

Gerstung M *et al.* (2012). Reliable detection of subclonal
single-nucleotide variants in tumour cell populations. *Nat Commun*
3:811. [doi:10.1038/ncomms1814](https://doi.org/10.1038/ncomms1814)

## See also

[`estimateOverdispersion`](estimateOverdispersion.md),
[`flagReplicateDiscordance`](flagReplicateDiscordance.md),
[`ConcordanceRule`](ConcordanceRule.md).

## Examples

``` r
rep1 <- system.file("extdata", "test_donor_rep1.vcf",
    package = "WithinHostExperiment")
rep2 <- system.file("extdata", "test_donor_rep2.vcf",
    package = "WithinHostExperiment")
whe <- readWithinHost(c(rep1, rep2),
    colData = S4Vectors::DataFrame(
        sample_id = c("rep1", "rep2"),
        replicate_group = c("donor_reps", "donor_reps"),
        replicate_id = c("1", "2")),
    caller = "ivar")
## sixteen sites are too few to estimate the overdispersion from
calcReplicateConcordance(whe, overdispersion = 0.002)
#> DataFrame with 16 rows and 17 columns
#>          site     seqnames       pos replicate_group     sample1     sample2
#>     <integer>  <character> <integer>     <character> <character> <character>
#> 1           1 test_segment        45      donor_reps        rep1        rep2
#> 2           2 test_segment       112      donor_reps        rep1        rep2
#> 3           3 test_segment       198      donor_reps        rep1        rep2
#> 4           4 test_segment       267      donor_reps        rep1        rep2
#> 5           5 test_segment       334      donor_reps        rep1        rep2
#> ...       ...          ...       ...             ...         ...         ...
#> 12         12 test_segment       701      donor_reps        rep1        rep2
#> 13         13 test_segment       768      donor_reps        rep1        rep2
#> 14         14 test_segment       812      donor_reps        rep1        rep2
#> 15         15 test_segment       889      donor_reps        rep1        rep2
#> 16         16 test_segment       945      donor_reps        rep1        rep2
#>          alt1    depth1      alt2    depth2    reported depth_imputed
#>     <numeric> <numeric> <numeric> <numeric> <character>     <logical>
#> 1         525      1500       519      1505        both         FALSE
#> 2          64       800        60       706        both         FALSE
#> 3         814      2200       494      2158        both         FALSE
#> 4        1395      3100      1317      3008        both         FALSE
#> 5         144      1200       158      1279        both         FALSE
#> ...       ...       ...       ...       ...         ...           ...
#> 12        240      1600       208      1549        both         FALSE
#> 13        756      2800       771      2779        both         FALSE
#> 14          6       150         5       174        both         FALSE
#> 15       1330      3500      1380      3512        both         FALSE
#> 16        121      1100       117      1009        both         FALSE
#>      freq_diff overdispersion     p_value      site_p         fdr
#>      <numeric>      <numeric>   <numeric>   <numeric>   <numeric>
#> 1   0.00514950          0.002 8.82131e-01 8.82131e-01 8.85510e-01
#> 2   0.00498584          0.002 8.24683e-01 8.24683e-01 8.85510e-01
#> 3   0.14108434          0.002 1.02458e-05 1.02458e-05 7.68438e-05
#> 4   0.01216755          0.002 7.19799e-01 7.19799e-01 8.85510e-01
#> 5   0.00353401          0.002 8.85510e-01 8.85510e-01 8.85510e-01
#> ...        ...            ...         ...         ...         ...
#> 12  0.01571982          0.002    0.535036    0.535036     0.88551
#> 13  0.00743793          0.002    0.808135    0.808135     0.88551
#> 14  0.01126437          0.002    0.632501    0.632501     0.88551
#> 15  0.01293850          0.002    0.694932    0.694932     0.88551
#> 16  0.00595639          0.002    0.806137    0.806137     0.88551
```
