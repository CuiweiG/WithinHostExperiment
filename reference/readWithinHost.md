# Import iSNV data from VCF files

Reads one or more VCF files produced by variant callers (iVar through a
VCF converter, LoFreq, Freebayes, or others) with
[`VariantAnnotation::readVcf()`](https://rdrr.io/pkg/VariantAnnotation/man/readVcf-methods.html)
and constructs a [`WithinHostExperiment`](WithinHostExperiment.md). A
VCF already read into R is converted with
`as(vcf, "WithinHostExperiment")`, and a `VRanges` with
`as(vr, "WithinHostExperiment")`; see [`coerce-WHE`](coerce-WHE.md).

## Usage

``` r
readWithinHost(
  vcfFiles,
  colData,
  caller = "auto",
  genome = NULL,
  strandCounts = FALSE
)
```

## Arguments

- vcfFiles:

  Character vector. Paths to VCF files (one per sample).

- colData:

  `DataFrame` or `data.frame`. Sample metadata. Must contain
  `sample_id`. May also contain `host_id`, `role`, `pair_id`,
  `replicate_group`, `replicate_id`, etc.

- caller:

  Character scalar. Which field layout the VCF uses: `"ivar"`,
  `"lofreq"`, `"freebayes"`, `"auto"` (default) or `"generic"`. See
  Details.

- genome:

  Optional `DNAStringSet` holding the reference sequence, as returned by
  [`Biostrings::readDNAStringSet()`](https://rdrr.io/pkg/Biostrings/man/XStringSet-io.html).
  The length of each sequence is recorded in `seqlengths(rowRanges())`,
  whether or not a call lies on it. It must name the sequences the calls
  lie on and be long enough to hold them; see Details.

- strandCounts:

  Logical scalar (default `FALSE`). Whether to import the per-strand
  read counts the file carries, as four assays. With them the
  strand-bias step of [`flagISNV`](flagISNV.md) runs, so `TRUE` can
  change which calls pass; see Details.

## Value

A [`WithinHostExperiment`](WithinHostExperiment.md). Besides the
frequency, depth and count assays it holds the logical assay
`callerPass`, the caller's own verdict from the `FILTER` column, and the
column `variantType` of `rowRanges()`; with `strandCounts = TRUE` also
the assays `fwdAltCount`, `revAltCount`, `fwdTotalCount` and
`revTotalCount` when a file carries strand counts.

## Details

Each VCF file corresponds to one sample. The `colData` argument provides
sample metadata and must contain a `sample_id` column whose length
matches the number of files. A file holding more than one sample is an
error; read it with `readVcf()` and convert the object instead.

`caller = "ivar"` refers to a VCF carrying iVar's per-sample fields
(`REF_DP`, `ALT_DP`, `ALT_FREQ`, `ALT_QUAL`). `ivar variants` itself
writes a TSV, not a VCF, so such files come from a converter, for
instance `ivar_variants_to_vcf.py` in the nf-core/viralrecon pipeline.
An iVar TSV is read directly by
[`readWithinHostTable`](readWithinHostTable.md)`(format = "ivar")`.

**Caller.** With `caller = "auto"` the layout is chosen from the VCF
header: a header naming iVar, LoFreq or Freebayes (as the `##source`
line of each does) selects that layout, and any other gives `"generic"`.
The layouts read: iVar, FORMAT `ALT_FREQ`, `ALT_DP` and `REF_DP`, with
depth their sum (INFO `DP` where they are missing); LoFreq, INFO `AF`
and `DP`, with counts derived from them; Freebayes, FORMAT `AO`, `RO`
and `DP` (INFO `DP` where FORMAT has none), with frequency `AO / DP`;
generic, the first of those field names that the file carries.

**Several alternative alleles.** A record with several alternative
alleles is split into one site per allele with
`VariantAnnotation::expand()`. A per-allele value is split correctly
only when the header declares it `Number=A`, as the VCF specification
requires; `readVcf()` keeps just the first value of a field declared
otherwise. When such a record carries one of the per-allele fields read
here (INFO `AF`; FORMAT `AO`, `AF`, `ALT_DP`, `ALT_FREQ`, `ALT_QUAL`)
under another `Number`, the function stops rather than give the second
allele the first allele's value. Correct the header, or split the
records first (for example with `bcftools norm -m-`). On a biallelic
record a field declared `Number=1` or `Number=.` is read as it is. A
field declared `Number=R` stops the import whatever the records, since
it gives the reference allele's value first and that value would be read
as the alternative allele's; declare it `Number=A`, with one value per
alternative allele.

**Sequence lengths.** Lengths are recorded in `seqlengths(rowRanges())`
from the VCF header's `##contig` lines and from `genome`; two sources
that disagree are an error. Every sequence a header line or `genome`
names is recorded, including those without a call, since the genome
length sums over all of them. Functions that need the genome length read
it from there, so `genome` is checked before anything is recorded: it is
an error when it names none of the sequences the calls lie on, or when a
call lies past the end of its sequence, since either way it is not the
reference the calls were made against. A sequence the calls lie on that
`genome` does not name is left without a length, with a warning.

**The caller's own filter.** The `FILTER` column is kept as the logical
assay `callerPass`: `TRUE` where it reads `PASS`, `FALSE` where it names
a filter the record failed (LoFreq's `sb_fdr` or `min_snvqual`, for
instance), and `NA` where it reads `.`, which says that no filter was
applied, and where the sample has no record. `PASS` is matched exactly,
in capitals, as the VCF specification writes it: any other text, `pass`
included, is taken as the name of a failed filter. The names of the
failed filters are not kept. `FILTER` belongs to the record, so the
alleles of a record with several alternative alleles get the same value,
as do the samples of a multi-sample VCF object. The assay is a flag and
changes no result: a record the caller rejected is still imported as a
call, [`flagISNV`](flagISNV.md) judges it by its depth, frequency and
read-count thresholds alone, and every statistic counts it.
[`flagCallerRejected`](flagCallerRejected.md) sets `qcPass` to `FALSE`
for the rejected calls and records the step in `qcLog`. To drop such
records instead, read the file with `readVcf()`, keep those whose
`FILTER` is `PASS` or `.`, write them to a file and import that:


    vcf <- VariantAnnotation::readVcf(path)
    keep <- VariantAnnotation::filt(vcf) %in% c("PASS", ".")
    passed <- tempfile(fileext = ".vcf")
    VariantAnnotation::writeVcf(vcf[keep, ], passed)
    whe <- readWithinHost(passed, colData, caller = "lofreq")

This keeps every argument of `readWithinHost()`. Converting the subset
directly, with `as(vcf[keep, ], "WithinHostExperiment")`, also works,
but the caller is then taken from the `##source` header line (the
generic layout when it names none), the sample names from the VCF, and
no `genome` can be given.

**Strand counts.** Per-strand counts are imported only with
`strandCounts = TRUE`. They are taken from the first of these that the
file carries: FORMAT `ALT_RV` and `REF_RV` with `ALT_DP` and `REF_DP`
(an iVar-style VCF; not read with `caller = "lofreq"`, whose layout has
no FORMAT fields); INFO `DP4` (LoFreq); INFO `SAF`, `SAR`, `SRF` and
`SRR` (Freebayes). They fill the assays `fwdAltCount` and `revAltCount`,
the reads with the alternative allele on each strand, and
`fwdTotalCount` and `revTotalCount`, the reads on each strand with the
reference allele or this alternative allele; reads with any other allele
are not in these totals. `DP4` gives one set of counts for the record,
so the alleles of a record with several alternative alleles get `NA`. A
warning is given when no file carries any of these fields, and no strand
assay is then added. `as(vcf, "WithinHostExperiment")` does not import
strand counts.

The default is `FALSE` because the strand-bias step of
[`flagISNV()`](flagISNV.md) runs whenever the assays `fwdAltCount` and
`revAltCount` are present, and flags a call whose alternative reads
differ between the strands by more than `maxStrandBias` fold, 10 by
default. Without the assays the step is skipped and leaves no `qcLog`
row, although [`qcFilters()`](WHE-accessors.md) records the filter's
`maxStrandBias`, and [`flagStrandBiasSCI`](flagStrandBiasSCI.md) stops
for want of the four assays. Assays added by hand, with
`assay(x, "fwdAltCount") <-` and so on, are used in the same way.

**Variant type.** The column `variantType` of `rowRanges()` names what
each row is, judged from its two alleles alone: `"SNV"`, one base for
one base; `"MNV"`, several bases for as many; `"insertion"` and
`"deletion"`, where one allele is the other with bases added after it;
`"complex"`, any other pair of base strings; and `"other"`, an allele
that is not a base string, such as `*` or `<DEL>`. The alleles are not
normalised or left-aligned first. The column is a label and changes no
result: insertions and deletions are still imported as rows of width 1
at their `POS`, with `ref` and `alt` as the VCF writes them (`CTA` and
`C` for a deletion of two bases), pass [`flagISNV()`](flagISNV.md) like
any other call and enter the diversity statistics. An iVar TSV read by
[`readWithinHostTable()`](readWithinHostTable.md) writes the same
deletion in its own notation, so the two routes give it the same type
but do not match it by allele. To keep substitutions of one base only:


    rr <- SummarizedExperiment::rowRanges(whe)
    whe <- whe[rr$variantType == "SNV", ]

When technical replicates are not available, Roder et al. (2023, *mBio*
14:e01046-23) recommend using a combination of multiple variant callers
with stringent cutoffs to reduce false positives. For such a consensus,
import the files of each caller into an object of its own and pass the
objects, in a named list, to [`consensusISNV`](consensusISNV.md). It
keeps, sample by sample, the sites that enough callers report with the
same alternative allele at frequencies that agree, and returns their
mean frequency. Every call counts, whatever its `qcPass` or
`callerPass`, and read counts, depths, `callerPass` and the QC history
are not carried over.

## Examples

``` r
vcf <- system.file("extdata", "test_donor.vcf",
    package = "WithinHostExperiment")
whe <- readWithinHost(vcf,
    colData = S4Vectors::DataFrame(sample_id = "donor"),
    caller = "ivar")
whe
#> WithinHostExperiment with 15 variant sites and 1 samples
#>   assays(6): altFreq, totalDepth, refCount, altCount, callerPass, qcPass
#>   qcLog: 0 filtering step(s)
#>   transmission pairs: 0 

## The same file read into R first, then converted
v <- VariantAnnotation::readVcf(vcf)
as(v, "WithinHostExperiment")
#> WithinHostExperiment with 15 variant sites and 1 samples
#>   assays(6): altFreq, totalDepth, refCount, altCount, callerPass, qcPass
#>   qcLog: 0 filtering step(s)
#>   transmission pairs: 0 

## Only the records the caller passed (FILTER is PASS or ".")
keep <- VariantAnnotation::filt(v) %in% c("PASS", ".")
as(v[keep, ], "WithinHostExperiment")
#> WithinHostExperiment with 15 variant sites and 1 samples
#>   assays(6): altFreq, totalDepth, refCount, altCount, callerPass, qcPass
#>   qcLog: 0 filtering step(s)
#>   transmission pairs: 0 

## What the import keeps of the caller's verdict and of the alleles
table(SummarizedExperiment::assay(whe, "callerPass"), useNA = "ifany")
#> 
#> TRUE 
#>   15 
table(SummarizedExperiment::rowRanges(whe)$variantType)
#> 
#> SNV 
#>  15 

## A LoFreq file with its strand counts (INFO DP4)
lofreq <- system.file("extdata", "test_donor_lofreq.vcf",
    package = "WithinHostExperiment")
whe_s <- readWithinHost(lofreq,
    colData = S4Vectors::DataFrame(sample_id = "donor"),
    caller = "lofreq", strandCounts = TRUE)
SummarizedExperiment::assayNames(whe_s)
#>  [1] "altFreq"       "totalDepth"    "refCount"      "altCount"     
#>  [5] "callerPass"    "fwdAltCount"   "revAltCount"   "fwdTotalCount"
#>  [9] "revTotalCount" "qcPass"       
```
