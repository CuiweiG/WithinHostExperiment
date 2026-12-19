# Flag the calls that the variant caller itself rejected

Sets `qcPass` to `FALSE` for every call whose `callerPass` is `FALSE`
and records the step in `qcLog`. No row is removed.

## Usage

``` r
flagCallerRejected(whe)
```

## Arguments

- whe:

  A [`WithinHostExperiment`](WithinHostExperiment.md) with a
  `callerPass` assay, as [`readWithinHost`](readWithinHost.md) creates
  from the `FILTER` column of a VCF and
  [`readWithinHostTable`](readWithinHostTable.md) from the `PASS` column
  of an iVar table.

## Value

The object with an updated `qcPass` assay and one more row in `qcLog`:
step `caller_filter`, parameter `callerPass`, value `TRUE`, and in
`n_flagged` the number of calls this step was the first to flag.

## Details

The import functions keep the caller's verdict and do not act on it;
this function is the step that does, for those who want it. It can run
before or after [`flagISNV`](flagISNV.md).

Only a verdict of `FALSE` is flagged. `NA` is left alone: it stands for
a VCF record whose `FILTER` is `.`, which says that no filter was
applied, for an iVar row whose `PASS` is neither `TRUE` nor `FALSE`, and
for a site where the sample has no call. A file that was never filtered
therefore has nothing to flag, and the step is logged with `n_flagged`
0.

The verdict is taken as the caller gave it and is not checked again.
What it rests on depends on the caller and its settings: for iVar it is
the outcome of its own test of each call, for a LoFreq VCF the filters
that were run on the file. An object without a `callerPass` assay is an
error rather than a step that checks nothing.

## See also

[`flagISNV`](flagISNV.md) for the depth, frequency and read-count
thresholds, [`qcLog`](WHE-accessors.md) for the record of steps.

## Examples

``` r
## A two-record LoFreq-style file; the second record failed a filter
vcf <- tempfile(fileext = ".vcf")
writeLines(c("##fileformat=VCFv4.2", "##source=lofreq call",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
    "##INFO=<ID=AF,Number=1,Type=Float,Description=\"Frequency\">",
    "##FILTER=<ID=sb_fdr,Description=\"Strand bias\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "seg\t45\t.\tC\tT\t255\tPASS\tDP=1500;AF=0.35",
    "seg\t198\t.\tA\tG\t255\tsb_fdr\tDP=2200;AF=0.22"), vcf)
whe <- readWithinHost(vcf,
    colData = S4Vectors::DataFrame(sample_id = "donor"),
    caller = "lofreq")
SummarizedExperiment::assay(whe, "callerPass")
#>      donor
#> [1,]  TRUE
#> [2,] FALSE
whe <- flagCallerRejected(whe)
SummarizedExperiment::assay(whe, "qcPass")
#>      donor
#> [1,]  TRUE
#> [2,] FALSE
qcLog(whe)
#> DataFrame with 1 row and 6 columns
#>            step   parameter       value n_flagged  n_passed           timestamp
#>     <character> <character> <character> <integer> <integer>         <character>
#> 1 caller_filter  callerPass        TRUE         1         1 2026-12-19T06:14:46
```
