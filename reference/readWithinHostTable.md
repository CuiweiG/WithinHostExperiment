# Import iSNV data from tabular files

Reads pre-computed iSNV data from TSV or CSV files and constructs a
[`WithinHostExperiment`](WithinHostExperiment.md).

## Usage

``` r
readWithinHostTable(
  files,
  format = c("ivar", "generic"),
  colData = NULL,
  strandCounts = FALSE
)
```

## Arguments

- files:

  Character vector. Paths to files (one per sample).

- format:

  Character. `"ivar"` for iVar TSV output (columns: REGION, POS, REF,
  ALT, REF_DP, ALT_DP, ALT_FREQ, TOTAL_DP, ...), or `"generic"` for CSV
  with columns: chrom, pos, ref, alt, aaf, depth.

- colData:

  `DataFrame` (optional). Sample metadata with `sample_id`. If `NULL`,
  sample IDs are derived from file basenames.

- strandCounts:

  Logical scalar (default `FALSE`). Whether to import the per-strand
  read counts of an iVar table, as four assays. With them the
  strand-bias step of [`flagISNV`](flagISNV.md) runs, so `TRUE` can
  change which calls pass; see Details.

## Value

A [`WithinHostExperiment`](WithinHostExperiment.md). From an iVar table
that has a `PASS` column it also holds the logical assay `callerPass`,
and with `strandCounts = TRUE` the assays `fwdAltCount`, `revAltCount`,
`fwdTotalCount` and `revTotalCount` when a table has the strand columns.
The column `variantType` of `rowRanges()` is always there.

## Details

Of an iVar table, the columns named under `format` are read, and `PASS`,
`REF_RV` and `ALT_RV` as described below; of a generic table, the
columns named under `format` only.

iVar's `PASS` column, the outcome of its own test of each call, is kept
as the logical assay `callerPass`, `NA` where the sample has no row or
the column holds neither `TRUE` nor `FALSE`. The two words are read in
any letter case, so that `true` is `TRUE`, and any other entry, `T` and
`F` included, gives `NA`. No assay is added when no table has the
column. The assay is a flag and changes no result: a row with `PASS`
`FALSE` is still imported as a call, [`flagISNV`](flagISNV.md) judges it
by its depth, frequency and read-count thresholds alone, and every
statistic counts it. [`flagCallerRejected`](flagCallerRejected.md) sets
`qcPass` to `FALSE` for those calls and records the step in `qcLog`. To
drop such rows instead, remove them from the file first, reading every
column as text so that the file is written back unchanged:


    calls <- read.delim(path, colClasses = "character")
    passed <- tempfile(fileext = ".tsv")
    write.table(calls[calls$PASS == "TRUE", ], passed, sep = "\t",
        quote = FALSE, row.names = FALSE)
    whe <- readWithinHostTable(passed, format = "ivar")

iVar's per-strand counts are imported only with `strandCounts = TRUE`.
`ALT_RV` and `REF_RV` count the reads on the reverse strand, and
`ALT_DP` and `REF_DP` those on both, so the assays are `revAltCount`,
`ALT_RV`; `fwdAltCount`, `ALT_DP` less `ALT_RV`; and `revTotalCount` and
`fwdTotalCount`, the reads on each strand with the reference allele or
this alternative allele. Reads with any other allele are not in these
totals, so the two need not add up to `TOTAL_DP`. A row whose reverse
count exceeds its count on both strands gets `NA`. A warning is given
when no table has the columns, as with `format = "generic"`, and no
strand assay is then added.

The default is `FALSE` because the strand-bias step of
[`flagISNV()`](flagISNV.md) runs whenever the assays `fwdAltCount` and
`revAltCount` are present, and flags a call whose alternative reads
differ between the strands by more than `maxStrandBias` fold, 10 by
default. Without the assays the step is skipped and leaves no `qcLog`
row, although [`qcFilters()`](WHE-accessors.md) records the filter's
`maxStrandBias`, and [`flagStrandBiasSCI`](flagStrandBiasSCI.md) stops
for want of the four assays.

The column `variantType` of `rowRanges()` names what each row is, judged
from its two alleles alone; its values are listed under
[`readWithinHost`](readWithinHost.md). iVar writes `+TTG` for an
insertion and `-T` for a deletion, which give `"insertion"` and
`"deletion"`. The column is a label and changes no result: insertions
and deletions are still imported as rows of width 1 at their position,
in the caller's notation, pass [`flagISNV()`](flagISNV.md) like any
other call and enter the diversity statistics. A VCF read by
[`readWithinHost()`](readWithinHost.md) writes the same one-base
deletion as, for instance, `AT` to `A`, so the two routes give it the
same type but do not match it by allele. To keep substitutions of one
base only:


    rr <- SummarizedExperiment::rowRanges(whe)
    whe <- whe[rr$variantType == "SNV", ]

## Examples

``` r
tsv <- system.file("extdata", "test_donor_ivar.tsv",
    package = "WithinHostExperiment")
whe <- readWithinHostTable(tsv, format = "ivar")
whe
#> WithinHostExperiment with 15 variant sites and 1 samples
#>   assays(6): altFreq, totalDepth, refCount, altCount, callerPass, qcPass
#>   qcLog: 0 filtering step(s)
#>   transmission pairs: 0 

## Only the rows iVar passed
calls <- read.delim(tsv, colClasses = "character")
passed <- tempfile(fileext = ".tsv")
write.table(calls[calls$PASS == "TRUE", ], passed, sep = "\t",
    quote = FALSE, row.names = FALSE)
readWithinHostTable(passed, format = "ivar")
#> WithinHostExperiment with 15 variant sites and 1 samples
#>   assays(6): altFreq, totalDepth, refCount, altCount, callerPass, qcPass
#>   qcLog: 0 filtering step(s)
#>   transmission pairs: 0 

## What iVar's own test said of each call
table(SummarizedExperiment::assay(whe, "callerPass"), useNA = "ifany")
#> 
#> TRUE 
#>   15 
```
