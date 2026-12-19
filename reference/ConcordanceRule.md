# Create a ConcordanceRule object

Says how the technical replicates of a sample must agree, for use as the
`replicateConc` of an [`ISNVFilter`](ISNVFilter.md).

## Usage

``` r
ConcordanceRule(
  freqTolerance = 0.05,
  requireBothDetected = TRUE,
  method = c("fixed", "binomial", "betabinom"),
  alpha = 0.05,
  overdispersion = NA_real_,
  detectionLimit = NA_real_
)
```

## Arguments

- freqTolerance:

  Numeric. For `method = "fixed"`, the largest difference in allele
  frequency allowed between two replicates that both made the call
  (default: 0.05); `Inf` compares no frequencies.

- requireBothDetected:

  Logical. Whether a site called in one replicate of a pair but not in
  the other fails (default: `TRUE`).

- method:

  Character. `"fixed"` (default) allows a difference of `freqTolerance`,
  whatever the read depth and the frequency. `"binomial"` and
  `"betabinom"` instead test whether the difference exceeds what
  sampling at the two read depths explains, without and with
  overdispersion; see
  [`calcReplicateConcordance`](calcReplicateConcordance.md).

- alpha:

  Numeric scalar. For the two sampling methods, the false discovery
  rate: a site fails when its p-value, adjusted by the method of
  Benjamini and Hochberg across all sites and replicate groups tested,
  is at or below `alpha` (default: 0.05).

- overdispersion:

  Numeric. For `method = "betabinom"`, the overdispersion of the model,
  between 0 and 1/3: one value, a vector named by replicate group, or
  `NA` (default) to estimate one value from the pairs of the object the
  rule is applied to, as
  [`estimateOverdispersion`](estimateOverdispersion.md) does with its
  robust method.

- detectionLimit:

  Numeric scalar. For the two sampling methods, the lowest frequency the
  variant caller reports, or `NA` (default) for none.

## Value

A [`ConcordanceRule`](ConcordanceRule-class.md) object for
`method = "fixed"`, and a
[`SamplingConcordanceRule`](SamplingConcordanceRule-class.md) for the
two sampling methods. Either goes in the `replicateConc` of an
[`ISNVFilter`](ISNVFilter.md).

## Details

Neither of the first two arguments is converted from another type: a
factor, a string or a logical `freqTolerance` is an error, and so is a
`requireBothDetected` that is not `TRUE` or `FALSE`, as in
[`flagReplicateDiscordance`](flagReplicateDiscordance.md). An integer
tolerance is stored as a double.

The default method is `"fixed"`. An argument that the chosen method does
not use is an error: `alpha`, `overdispersion` and `detectionLimit` with
`"fixed"`, `freqTolerance` with a sampling method, and an
`overdispersion` other than 0 with `"binomial"`.

With a sampling method, `requireBothDetected = TRUE` fails every site
that one replicate of a pair did not call, and tests the sites that both
called. `requireBothDetected = FALSE` with a `detectionLimit` tests
those sites as well, the silent replicate entering as a count below the
limit. None of them can be tested without a `detectionLimit`, nor with
one if the call lies below the limit or the silent replicate has a depth
of 0. Sites that cannot be tested are left unflagged, with a warning.

## See also

[`flagISNV`](flagISNV.md), which applies the rule,
[`flagReplicateDiscordance`](flagReplicateDiscordance.md), and
[`calcReplicateConcordance`](calcReplicateConcordance.md) for the
sampling methods.

## Examples

``` r
rule <- ConcordanceRule(freqTolerance = 0.05)
rule
#> ConcordanceRule object
#>   freqTolerance:       0.05 
#>   requireBothDetected: TRUE 
ISNVFilter(replicateConc = rule)
#> ISNVFilter object
#>   minDepth:      100 
#>   freq range:   [0.03, 0.5]
#>   minAltReads:   10 
#>   maxStrandBias: 10 
#>   replicateConc: freqTolerance 0.05, requireBothDetected TRUE

## A beta-binomial rule with a given overdispersion
ConcordanceRule(method = "betabinom", overdispersion = 0.003)
#> SamplingConcordanceRule object
#>   method:              betabinom 
#>   alpha:               0.05 
#>   overdispersion:      0.003 
#>   detectionLimit:      none 
#>   requireBothDetected: TRUE 
```
