# Deprecated functions of WithinHostExperiment

`asViralBottleneckInput()` is deprecated and will be removed in a later
release. Use [`donorVariantFrequencies`](donorVariantFrequencies.md),
which takes the same arguments and returns the same table. The old name
promised the input of the ViralBottleneck package, which the table of
frequencies is not.

## Usage

``` r
asViralBottleneckInput(
  whe,
  pairId = NULL,
  threshold = 0.03,
  usePassedOnly = TRUE
)
```

## Arguments

- whe, pairId, threshold, usePassedOnly:

  As for [`donorVariantFrequencies`](donorVariantFrequencies.md).

## Value

What [`donorVariantFrequencies`](donorVariantFrequencies.md) returns for
the same arguments, with a deprecation warning.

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
old <- suppressWarnings(asViralBottleneckInput(whe, pairId = "p1"))
identical(old, donorVariantFrequencies(whe, pairId = "p1"))
#> [1] TRUE
```
