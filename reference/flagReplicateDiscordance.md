# Flag iSNVs with replicate discordance

Identifies variant sites where technical replicates disagree and flags
them in the `qcPass` assay.

## Usage

``` r
flagReplicateDiscordance(
  whe,
  freqTolerance = 0.05,
  requireBothDetected = TRUE,
  method = c("fixed", "binomial", "betabinom"),
  alpha = 0.05,
  overdispersion = NA_real_,
  detectionLimit = NA_real_
)
```

## Arguments

- whe:

  A [`WithinHostExperiment`](WithinHostExperiment-class.md) with
  `replicate_group` and `replicate_id` columns in `colData`.

- freqTolerance:

  Numeric scalar. Maximum allowable difference in `altFreq` between
  replicates (default: 0.05).

- requireBothDetected:

  Logical scalar. If `TRUE` (default), sites detected in only one
  replicate are also flagged. A `freqTolerance` of 1 or more with
  `requireBothDetected = FALSE` would flag nothing, since frequencies
  lie in \[0, 1\], and is an error, as it is for a
  [`ConcordanceRule`](ConcordanceRule-class.md).

- method:

  Character. `"fixed"` (default) flags a difference above
  `freqTolerance`. `"binomial"` and `"betabinom"` flag a difference
  larger than sampling at the two read depths explains, without and with
  overdispersion.

- alpha, overdispersion, detectionLimit:

  For the two sampling methods: the false discovery rate at which sites
  are flagged (default: 0.05), the overdispersion of the beta-binomial
  model (default: `NA`, estimated from the object's pairs) and the
  lowest frequency the caller reports (default: `NA`, none). See
  [`ConcordanceRule`](ConcordanceRule.md) and
  [`calcReplicateConcordance`](calcReplicateConcordance.md).

## Value

A [`WithinHostExperiment`](WithinHostExperiment-class.md) with updated
`qcPass` and `qcLog`.

## Details

For each replicate group, the function compares `altFreq` between
replicates and flags sites where the difference exceeds `freqTolerance`;
a difference equal to it, to within rounding error, passes. Sites are
flagged in ALL samples of the replicate group.

Roder et al. (2023) reported that the choice of variant caller and the
use of replicate sequencing had the largest effects on single-nucleotide
variant discovery. An alternative approach is replicate intersection
(requiring detection in both replicates); use
`requireBothDetected = TRUE` with `freqTolerance = Inf` to achieve this.

The fixed tolerance is an empirical rule: the sampling spread of a
difference in frequency depends on the two read depths and on the
frequency, and no single tolerance fits all of them. With
`method = "binomial"` or `"betabinom"` the function computes, for every
site and pair of replicates, the p-value that
[`calcReplicateConcordance`](calcReplicateConcordance.md) describes,
adjusts the p-values across all sites and replicate groups by the method
of Benjamini and Hochberg, and flags the sites at or below `alpha`, in
all samples of the group. It needs a `totalDepth` assay. `qcLog` then
holds five rows: the count against `method`, and `alpha`, the
overdispersion used, estimated or given, `detectionLimit` and
`requireBothDetected` as settings. The p-values themselves are returned
by [`calcReplicateConcordance`](calcReplicateConcordance.md), not
stored.

## References

Roder AE et al. (2023). Optimized quantification of intra-host viral
diversity in SARS-CoV-2 and influenza virus sequence data. *mBio*
14:e01046-23.
[doi:10.1128/mbio.01046-23](https://doi.org/10.1128/mbio.01046-23)

## See also

[`flagISNV`](flagISNV.md) for standard QC filtering,
[`calcReplicateConcordance`](calcReplicateConcordance.md) for the test
behind the two sampling methods.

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
fixed <- flagReplicateDiscordance(whe, freqTolerance = 0.05)
qcLog(fixed)
#> DataFrame with 2 rows and 6 columns
#>                    step           parameter       value n_flagged  n_passed
#>             <character>         <character> <character> <integer> <integer>
#> 1 replicate_discordance       freqTolerance        0.05         6        26
#> 2 replicate_discordance requireBothDetected        TRUE         0        26
#>             timestamp
#>           <character>
#> 1 2026-12-05T13:10:30
#> 2 2026-12-05T13:10:30

## The same replicates against a beta-binomial sampling model
model <- flagReplicateDiscordance(whe, method = "betabinom",
    overdispersion = 0.002)
qcLog(model)
#> DataFrame with 5 rows and 6 columns
#>                    step           parameter       value n_flagged  n_passed
#>             <character>         <character> <character> <integer> <integer>
#> 1 replicate_discordance              method   betabinom         6        26
#> 2 replicate_discordance               alpha        0.05         0        26
#> 3 replicate_discordance      overdispersion       0.002         0        26
#> 4 replicate_discordance      detectionLimit        none         0        26
#> 5 replicate_discordance requireBothDetected        TRUE         0        26
#>             timestamp
#>           <character>
#> 1 2026-12-05T13:10:30
#> 2 2026-12-05T13:10:30
#> 3 2026-12-05T13:10:30
#> 4 2026-12-05T13:10:30
#> 5 2026-12-05T13:10:30
```
