# SamplingConcordanceRule: replicate agreement judged against a sampling model

An S4 class for a replicate rule that asks whether two technical
replicates differ by more than sampling at their read depths explains.
[`ConcordanceRule`](ConcordanceRule.md) returns one when its `method` is
`"binomial"` or `"betabinom"`; the test is the one
[`calcReplicateConcordance`](calcReplicateConcordance.md) describes.

## Usage

``` r
# S4 method for class 'SamplingConcordanceRule'
show(object)
```

## Arguments

- object:

  A `SamplingConcordanceRule` object.

## Value

An object of class `SamplingConcordanceRule`. Objects are created with
the constructor [`ConcordanceRule`](ConcordanceRule.md); the `show`
method prints the settings and returns `NULL` invisibly.

## Details

The rule can be used wherever a
[`ConcordanceRule`](ConcordanceRule-class.md) can: in the
`replicateConc` slot of an [`ISNVFilter`](ISNVFilter-class.md), applied
by [`flagISNV`](flagISNV.md) and stored in `qcFilters`. It is a separate
class with no tolerance slot, so a `ConcordanceRule` saved by an earlier
version of the package remains valid.

## Slots

- `method`:

  Character scalar. `"binomial"` or `"betabinom"`.

- `alpha`:

  Numeric scalar. A site fails when its p-value, adjusted by the method
  of Benjamini and Hochberg across all sites and replicate groups
  tested, is at or below `alpha` (default: 0.05).

- `overdispersion`:

  Numeric. The overdispersion of the beta-binomial model, between 0 and
  1/3: one value, a vector named by replicate group, or `NA` (default)
  to estimate one value from the pairs of the object the rule is applied
  to. It is 0 for `"binomial"`.

- `detectionLimit`:

  Numeric scalar. The lowest frequency the variant caller reports, or
  `NA` (default) for none.

- `requireBothDetected`:

  Logical scalar. With `TRUE` (default) a site called in one replicate
  of a pair but not in the other fails, and the sites called in both are
  tested. With `FALSE` a site called in one replicate only is tested as
  a count below `detectionLimit` in the other. No such site can be
  tested without a limit, nor with one if the call lies below it or the
  other replicate has a depth of 0.

## See also

[`ConcordanceRule`](ConcordanceRule.md) for the constructor,
[`calcReplicateConcordance`](calcReplicateConcordance.md) for the test
and what it assumes,
[`estimateOverdispersion`](estimateOverdispersion.md) for the
overdispersion.

## Examples

``` r
## Beta-binomial test at a false discovery rate of 5%, with the
## overdispersion estimated from the object it is applied to
ConcordanceRule(method = "betabinom")
#> SamplingConcordanceRule object
#>   method:              betabinom 
#>   alpha:               0.05 
#>   overdispersion:      estimated from the data 
#>   detectionLimit:      none 
#>   requireBothDetected: TRUE 

## A given overdispersion and the caller's reporting limit
ConcordanceRule(method = "betabinom", overdispersion = 0.003,
    detectionLimit = 0.03, requireBothDetected = FALSE)
#> SamplingConcordanceRule object
#>   method:              betabinom 
#>   alpha:               0.05 
#>   overdispersion:      0.003 
#>   detectionLimit:      0.03 
#>   requireBothDetected: FALSE 
```
