# Changelog

## WithinHostExperiment 1.1.4

### Corrections

- [`quickBottleneck()`](../reference/quickBottleneck.md) scores a donor
  variant that the recipient carries at a frequency from `threshold` to
  `1 - threshold` by the likelihood of Sobel Leonard et al. (2017) as
  published. To the beta densities, summed over the number `k` of
  founding genomes that carry the variant, it added the whole binomial
  probability of `k = Nb`, a probability among densities, where the
  published term is 0: a recipient founded only by genomes that carry
  the variant is fixed for it. Estimates change for pairs in which the
  recipient carries a donor variant at such a frequency. `Nb = 1` now
  has likelihood 0 for such a pair, so an estimate of 1 becomes 2 or
  more and no interval starts at
  1.  This has a cost: the method scores the recorded recipient
      frequency with no term for sequencing error, so one false
      recipient call at such a frequency rules out `Nb = 1` as surely as
      a genuine one. In 200 pairs simulated with a single founder and 40
      donor variants, the estimate was 1 with an interval of 1 to 1 in
      all; with one lost variant recorded at 0.05, or one fixed variant
      recorded at 0.94, it was 2 with an interval of 2 to 2 in all,
      where it used to stay at 1. The help page says so and points to
      `exactBottleneck(method = "exact_bb")`, whose terms for `k = 0`
      and `k = Nb` allow for misread bases. Small estimates rise, the
      more so the higher the donor frequencies. In 80 pairs simulated
      from the model with a true `Nb` of 2, the estimate was 1 in 69 and
      its interval held 2 in 35; it is now 2 in 71 and 3 or 4 in the
      others, and the interval holds 2 in 78. For a true `Nb` of 10 and
      40 donor variants, no estimate in 20 pairs moved with donor
      frequencies from 0.03 to 0.5, and 18 of 20 rose by 1 with donor
      frequencies up to 0.97; in 200 simulated pairs this change lowered
      none. An estimate can fall, though, where a donor variant of high
      frequency is found in the recipient at a much lower one: the added
      probability, the donor frequency to the power `Nb`, then
      outweighed the densities at large `Nb`. Four shared variants with
      donor frequencies 0.95, 0.59, 0.12 and 0.49 and recipient
      frequencies 0.16, 0.44, 0.09 and 0.49 gave 22 with an interval
      from 5 to 71, and now give 4 with an interval from 2 to 7. The
      pair in the package’s example files gives 4 with an interval from
      2 to 8, where it gave 3 with an interval from 1 to 7. With
      `maxNb = 1`, a pair with such a variant stops with the error for a
      log-likelihood that is finite at no `Nb` of the grid, where it
      returned 1, and the error message names this case.
      [`exactBottleneck()`](../reference/exactBottleneck.md) raises the
      same error, for each of its methods, and so its text changes too;
      the case it now names can arise there only with
      `method = "wright_fisher"`.
- [`quickBottleneck()`](../reference/quickBottleneck.md) scores a donor
  variant whose recipient frequency is above `1 - threshold` by the
  probability of a recipient frequency above `1 - threshold`. This is
  the published term for a variant below `threshold`, applied to the
  other allele of the site, which the recipient’s caller would not have
  called. Such a variant was scored by the beta densities at its
  recorded frequency plus the probability of `k = Nb`, so that recipient
  frequencies of 0.99 and of 1 were scored differently, and the
  likelihood of a site depended on which of its alleles was taken as the
  variant. The published method has no such term: it uses the beta
  density at every called frequency, and the point mass of `k = Nb` has
  no density at a recipient frequency of 1. The help page says that this
  case goes beyond it. A recipient call above `maxFreq` is removed by
  [`flagISNV()`](../reference/flagISNV.md) and its site is left out, so
  such a frequency reaches the function only from an object without that
  filter or with `maxFreq` above `1 - threshold`. Estimates then change
  for the larger bottlenecks, in either direction. By this change alone,
  in simulated pairs with 40 donor variants at frequencies up to 0.97,
  none of 20 moved for a true `Nb` of 5 or less, 7 of 20 moved by 1 for
  a true `Nb` of 10, and 17 of 20 moved by between -3 and +10 for a true
  `Nb` of 30.
- [`quickBottleneck()`](../reference/quickBottleneck.md) and
  `exactBottleneck(method = "exact_bb")` use the shapes `k` and `Nb - k`
  of the published beta and beta-binomial distributions. Both added
  0.001 to each shape, to no numerical purpose, since the shapes are at
  least 1 in the terms it was added to. This moved the log-likelihood of
  one donor variant by up to 0.0023 in
  [`quickBottleneck()`](../reference/quickBottleneck.md) at the default
  `threshold` of 0.03, and by more at a lower one (up to 0.0056 at a
  `threshold` of 0.001); at a recipient depth of 20,000, it moved it by
  up to 0.0085 in `exact_bb`. The likelihood of `exact_bb` is otherwise
  unchanged: in 600 simulated pairs its estimate moved in one, by 1, and
  an end of its interval in two, by 1.
- [`quickBottleneck()`](../reference/quickBottleneck.md) warns when its
  estimate equals `maxNb`, as
  [`exactBottleneck()`](../reference/exactBottleneck.md) does: the grid
  then censors the estimate, and a larger `maxNb` is needed. It used to
  return such an estimate without comment. There is still no warning
  when only the upper end of the interval reaches `maxNb`.
- The sum of likelihood terms on the log scale, used by
  [`quickBottleneck()`](../reference/quickBottleneck.md),
  [`exactBottleneck()`](../reference/exactBottleneck.md) and the
  sampling model of replicate concordance, no longer drops a term that
  is not a number, and both bottleneck functions stop with an error if
  the log-likelihood is not a number at some `Nb`, where the largest of
  the others was taken. No input is known to reach this; it guards
  against a silent wrong answer.
- An import that finds no record returns the assays and `rowRanges()`
  columns of an import with records, with no row: `altFreq` is a numeric
  matrix, where it was a logical one, and the columns `ref` and `alt`
  are there, where there were none. It still records no sequence length
  from the `##contig` lines of a VCF.

### New features

- The import keeps the caller’s own verdict on each call, and drops
  nothing on it. [`readWithinHost()`](../reference/readWithinHost.md)
  and the coercion of a VCF object read the `FILTER` column of a VCF,
  and `readWithinHostTable(format = "ivar")` the `PASS` column of an
  iVar table, into a logical assay `callerPass`: `TRUE` for a call the
  caller passed, `FALSE` for one it rejected, and `NA` where a VCF gives
  `.` (no filter applied) or the sample has no call. `PASS` in a VCF is
  matched exactly, in capitals, as the VCF specification writes it. The
  names of the failed filters are not kept. The assay is a flag: a
  rejected call is still imported, passes
  [`flagISNV()`](../reference/flagISNV.md) on the same thresholds as
  before and enters every statistic as before. The assay takes 4 bytes
  for a site in a sample, and an iVar table without a `PASS` column adds
  none. An import that finds no record has the assay too, with no row,
  when its files carry a verdict: a VCF does, and an iVar table that has
  the `PASS` column. Such an import always has the `variantType` column
  below.
- New [`flagCallerRejected()`](../reference/flagCallerRejected.md) is
  the step that acts on the verdict, for those who want it: it sets
  `qcPass` to `FALSE` where `callerPass` is `FALSE`, removes no row, and
  records the step in `qcLog`.
  [`detectCrossContamination()`](../reference/detectCrossContamination.md)
  then no longer takes a rejected call above `maxFreq` for a source.
- `rowRanges()` of an imported object has a column `variantType`:
  `"SNV"`, `"MNV"`, `"insertion"`, `"deletion"`, `"complex"` or
  `"other"`, judged from the two alleles as the file writes them,
  without normalising them. It reads both the VCF notation and iVar’s
  `+TTG` and `-T`. It is a label: insertions and deletions are still
  rows of width 1 that enter the diversity statistics, and keeping
  substitutions only is still a subset the user makes, now
  `whe[rowRanges(whe)$variantType == "SNV", ]`.
- [`readWithinHost()`](../reference/readWithinHost.md) and
  [`readWithinHostTable()`](../reference/readWithinHostTable.md) have a
  new argument `strandCounts`. With `TRUE` they import per-strand read
  counts into the assays `fwdAltCount`, `revAltCount`, `fwdTotalCount`
  and `revTotalCount`: from `DP4` of a LoFreq VCF, from `SAF`, `SAR`,
  `SRF` and `SRR` of a Freebayes VCF, and from `ALT_RV` and `REF_RV` of
  an iVar table or iVar-style VCF. The totals count the reads with the
  reference allele or that alternative allele. `DP4` of a record with
  several alternative alleles gives `NA`. A warning is given when no
  file carries strand counts. The default is `FALSE`, which imports
  none, as before: with these assays present the strand-bias step of
  [`flagISNV()`](../reference/flagISNV.md) runs, so importing them can
  change which calls pass.
- `as(x, "data.frame")` keeps a logical assay logical; it used to turn
  every assay but `qcPass` into numbers.
- [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  and
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  combine objects of which only some have `callerPass` or the strand
  counts: the assay is kept, with `NA` in the cells of an object without
  it. A VCF import thus combines with a table import that has no `PASS`
  column, and a default import with a `strandCounts = TRUE` one, in
  either order. Where only some objects have the `variantType` column,
  the rows of the others get their type from `ref` and `alt`. Any other
  assay is still kept only when the first object has it. An object that
  lacks such an assay of the first object stops both functions with an
  error naming the assay and the object, where `SummarizedExperiment`
  reported an invalid subscript.
- [`rbind()`](https://rdrr.io/pkg/BiocGenerics/man/cbind.html) and
  [`cbind()`](https://rdrr.io/pkg/BiocGenerics/man/cbind.html) have
  methods for the class. Those inherited from `SummarizedExperiment`
  need the same assays in every object, and would stop for a VCF import
  with a table import that has no `PASS` column. The new methods first
  give each object the `callerPass` and strand count assays that any of
  them has, as `NA`, and the `variantType` column from its `ref` and
  `alt` where another object has it, and then call the inherited ones.
  As before, these reorder nothing and keep the QC log and filters of
  the first object only, where
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  and
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  match the samples or sites and merge the QC history. With the methods
  the package exports the
  [`rbind()`](https://rdrr.io/pkg/BiocGenerics/man/cbind.html) and
  [`cbind()`](https://rdrr.io/pkg/BiocGenerics/man/cbind.html) generics
  of `BiocGenerics`, so that attaching it alone is enough to call them;
  the base R functions, which were found before, stop on these objects.
  The generics pass an object without a method of its own to the base R
  functions.

### Deprecated

- [`asViralBottleneckInput()`](../reference/WithinHostExperiment-deprecated.md)
  is renamed
  [`donorVariantFrequencies()`](../reference/donorVariantFrequencies.md),
  which says what it returns: the frequencies of a donor’s variants in
  the donor and the recipient, the table the bottleneck functions
  estimate from. It is not the input of the ViralBottleneck package, and
  the help page now says so. The old name still works, with a
  deprecation warning, and returns the same table.

### Documentation

- The vignette says so when MSA2dist is not installed. The chunk that
  passes consensus sequences to it used to print nothing in that case,
  while the text after it quotes the `Ka/Ks` table.
- The help page of [`readWithinHost()`](../reference/readWithinHost.md)
  points to [`consensusISNV()`](../reference/consensusISNV.md) for a
  consensus of several callers; it advised intersecting the objects by
  hand. The help page of
  [`detectCrossContamination()`](../reference/detectCrossContamination.md)
  says that a call
  [`flagCallerRejected()`](../reference/flagCallerRejected.md) has
  flagged is not used as a source, and the package help page lists that
  function. The help page of the coercions says that a `VRanges` carries
  neither `callerPass` nor the strand counts.
- The help page of
  [`quickBottleneck()`](../reference/quickBottleneck.md) gives the three
  terms of its likelihood, by the recipient frequency of the donor
  variant, and says which of them are those of the published method.

### Tests

- Subsetting is checked to keep the assays, `rowRanges` and `colData` in
  step, including for objects left with no site or no sample. Splitting
  an object by rows or by columns and combining the parts with
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  or
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  gives the object back, and an object is unchanged by
  [`saveRDS()`](https://rdrr.io/pkg/BiocGenerics/man/saveRDS.html) and
  [`readRDS()`](https://rdrr.io/r/base/readRDS.html).
- The likelihood of
  [`quickBottleneck()`](../reference/quickBottleneck.md) is compared
  with the published one written out separately, over a grid of donor
  and recipient frequencies, bottleneck sizes and thresholds, and with
  the closed forms for one, two and three founders. Its three terms are
  checked to add up to 1 over the recipient frequency, and the function
  to recover the bottleneck size of pairs simulated from its model. The
  beta-binomial terms of `exact_bb` are compared with a separate
  calculation in the same way. The simulation test puts the random
  number generator back as it found it after its seeded draws, and
  checks that the interval holds the true size, not its exact ends.
- The kept verdict, variant type and strand counts are checked on small
  LoFreq, Freebayes and iVar files written by the tests, together with
  the default import giving the assays, the
  [`flagISNV()`](../reference/flagISNV.md) result and the diversity it
  gave before. Imports with and without a verdict or strand counts and
  an object without the new assays are combined in both orders by
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html),
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html),
  [`rbind()`](https://rdrr.io/pkg/BiocGenerics/man/cbind.html) and
  [`cbind()`](https://rdrr.io/pkg/BiocGenerics/man/cbind.html), and an
  import with no record by
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  and [`rbind()`](https://rdrr.io/pkg/BiocGenerics/man/cbind.html).

## WithinHostExperiment 1.1.3

### Corrections

- With `requireBothDetected = FALSE`, the warning of a sampling rule
  says why calls made by one replicate were left untested: no
  `detectionLimit`; a call below the limit, which is then not applied to
  it; or no usable count or depth, as where the other replicate recorded
  a depth of 0. It used to suggest a limit for all of them, even when
  one had been given. The help pages of
  [`ConcordanceRule()`](../reference/ConcordanceRule.md) and of the
  `SamplingConcordanceRule` class now say that such a call cannot be
  tested without a limit, nor with one if it lies below the limit or the
  other replicate has a depth of 0.
- [`estimateOverdispersion()`](../reference/estimateOverdispersion.md)
  evaluates the likelihood on a grid of overdispersions and places the
  maximum between grid points with a parabola, on the log scale, through
  the best point and its two neighbours. When the best point was 0 or
  `1e-5`, the first two points, it returned that point as it was, so an
  estimate of `1e-5` meant only that the maximum lay somewhere between 0
  and `1.45e-5`. The maximum is now placed there too, by a parabola
  through the first three points on the linear scale, both for the
  estimate and for the resamples behind its interval. That estimate is 0
  if the parabola peaks at 0 or below, and at most `1.204e-5`, the
  geometric mean of `1e-5` and `1.45e-5`, where the log-scale parabola
  takes over, so it never drops as the maximum moves past that point.
  Other estimates are unchanged, though an interval can shift where some
  of its resamples fell on 0 or `1e-5`. The simulation benchmark
  (`inst/scripts/concordance_benchmark/benchmark_results.md`) was run
  again with the change: no estimate or interval limit moved by as much
  as `5e-6`, and no conclusion changed.

### Documentation

- The help page of
  [`estimateOverdispersion()`](../reference/estimateOverdispersion.md)
  says how its interval compared in simulation with two others.
  Bias-corrected percentiles of the same resamples did no better
  overall. A profile likelihood, which treats the pairs as independent,
  did a little better on average while the samples shared one
  overdispersion and their sites were independent, but much worse when
  the samples’ overdispersions differed, and worse the more the sites of
  a library were correlated. The package therefore keeps its percentile
  interval.
- `inst/scripts/benchmark_dependence.R` in the repository simulates two
  kinds of dependence that the main benchmark leaves out: between the
  pairwise tests of three replicates, and between the sites of a
  library. It also compares the interval of
  [`estimateOverdispersion()`](../reference/estimateOverdispersion.md)
  with bias-corrected percentiles and a profile likelihood. Given the
  overdispersion the data were drawn with, the test of three replicates
  rejected at most 4.3% of concordant sites at a nominal 5%, and with
  the sites of a library correlated, the Benjamini-Hochberg adjustment
  at 5% kept its false discovery rate between 3.2% and 3.8%. The results
  are in section 10 of
  `inst/scripts/concordance_benchmark/benchmark_results.md`.
- `inst/scripts/analyse_seqc2_data.R` in the repository runs the
  replicate test on measured data whose truth is known and whose licence
  permits reuse: one assay of a study in which three laboratories each
  made four libraries of every dilution of a reference sample of human
  DNA with known variants. `inst/scripts/prepare_seqc2_data.R` fetches
  the inputs. Two libraries that one laboratory made of one dilution at
  one input hold a genuine variant at one frequency, so every flag on
  them is a false one. With the overdispersion estimated from the other
  laboratories’ libraries of the same sample and input, the test flagged
  5.1% of 3,103 such variant pairs at a nominal 5% and the binomial test
  8.1%. The 5.1% is 2.0% where the variant is expected at 0.5% or below,
  near the lowest frequency the assay calls, and 6.4% above; with a
  floor of 0.5% given as the detection limit it is 4.7%. Of 1,266
  variant pairs from libraries of two dilutions, in which the same
  variants differ about five-fold, the test flagged 97.9%, a tolerance
  of two points 44.8% and the default of five points 14.5%. The variants
  of the diluting sample itself, near one half or near fixation, were
  flagged more often in the same libraries, 7.8%, and 6.3% with an
  overdispersion estimated from variants of their own kind. The vignette
  sums these results up; they are given in full in section 7 of
  `inst/scripts/concordance_benchmark/benchmark_results.md`, and
  `inst/scripts/README.md` gives the sources and licence of the data.
- The help page of
  [`estimateOverdispersion()`](../reference/estimateOverdispersion.md)
  and the vignette say that samples of different input or preparation
  can differ in overdispersion, and that the value is then better
  estimated within groups of similar samples and given by replicate
  group. They also name two things that mislead the robust estimate. One
  is artefacts that arise at a fixed rate per read in both libraries.
  Such artefacts agree about as closely as binomial sampling allows, and
  where a caller reports many of them they pull the estimate down; where
  they lie at low frequencies, setting the calls below a floor to `NA`
  and giving the floor as `detectionLimit` keeps them out. The other is
  samples that differ in overdispersion, some of whose pairs the
  estimate sets aside as unrelated. The help page adds that one value
  need not hold at every frequency.
- The help page of
  [`calcReplicateConcordance()`](../reference/calcReplicateConcordance.md)
  and the vignette say why flags can gather in one pair of replicates,
  or in one amplicon of a pair: variants carried by the same genomes are
  read from the same templates in an amplicon and move together, a fault
  in the preparation of one library shifts all of its sites, and a
  sample tested with an overdispersion several times too small for it is
  flagged at many of its sites. Such flags point to the pair or to that
  amplicon rather than to the sites.
- The same help page and the vignette advise giving a caller’s frequency
  limit as `detectionLimit` even when only the calls both replicates
  made are tested, and say how a limit on frequency, the only kind
  `detectionLimit` describes, can be told from one on the number of
  reads. They also advise putting each library’s depth at the sites it
  did not call, from a coverage table, into the `totalDepth` of a copy
  of the object before calls made by one replicate are tested, since the
  depth that otherwise stands in is too high where a library lost
  coverage.

## WithinHostExperiment 1.1.2

### Documentation

- The vignette, the README and the help page of
  [`calcReplicateConcordance()`](../reference/calcReplicateConcordance.md)
  now say how the replicate test differs from the two-sample test of
  deepSNV. deepSNV fixes one shape parameter of its beta distribution,
  so that its overdispersion rises with the frequency; here the
  overdispersion is the same at every frequency. Given the same
  overdispersion and no detection limit, the two tests reached the same
  decision on all but one of 330 measured replicate pairs.
- `inst/scripts/check_against_deepsnv.R` in the repository runs that
  comparison on the dilution markers, on the calls of Bendall et al.
  2023. and on the simulated pairs of the benchmark. Its results are in
        section 9 of
        `inst/scripts/concordance_benchmark/benchmark_results.md`.

## WithinHostExperiment 1.1.1

The agreement of technical replicates can be judged against a sampling
model. The default rule, a fixed tolerance, is unchanged, and so is
every result computed with 1.0.0.

### New features

- [`ConcordanceRule()`](../reference/ConcordanceRule.md) gains `method`.
  `"fixed"`, the default, is the rule of 1.0.0: two replicates agree
  when their frequencies differ by no more than `freqTolerance`,
  whatever the read depth and the frequency. `"binomial"` and
  `"betabinom"` instead test, for every site and pair of replicates,
  whether the difference exceeds what sampling at the two read depths
  explains; the p-values are adjusted across all sites and replicate
  groups by the method of Benjamini and Hochberg, and a site fails at or
  below `alpha` (default 0.05). `"betabinom"` allows the replicates more
  spread than their depths explain, through `overdispersion`: one value,
  a value for each replicate group, or `NA` to estimate it from the
  object the rule is applied to. `"binomial"` is the same test with no
  overdispersion, kept for comparison: in duplicate sequencing it
  rejects genuine variants far more often than its level.
- A sampling method returns a `SamplingConcordanceRule`, a new class
  alongside `ConcordanceRule`. It can be used wherever a
  `ConcordanceRule` can: in the `replicateConc` of an `ISNVFilter`,
  applied by [`flagISNV()`](../reference/flagISNV.md) and stored in
  `qcFilters`.
- [`flagReplicateDiscordance()`](../reference/flagReplicateDiscordance.md)
  takes the same `method`, `alpha`, `overdispersion` and
  `detectionLimit`, and flags what
  [`flagISNV()`](../reference/flagISNV.md) flags with a rule of those
  settings. `qcLog` then holds five rows: the count against `method`,
  and `alpha`, the overdispersion used, estimated or given,
  `detectionLimit` and `requireBothDetected` as settings.
- [`calcReplicateConcordance()`](../reference/calcReplicateConcordance.md)
  returns the test as a table, one row per site and pair of replicates:
  counts, depths, the statistic, the p-value, and the p-value adjusted
  across sites.
- [`estimateOverdispersion()`](../reference/estimateOverdispersion.md)
  estimates the overdispersion from the replicate pairs of an object,
  with a percentile interval from resampling replicate groups. Its
  `"robust"` method lets a share of the pairs be unrelated, so that
  discordant calls are not counted as dispersion; `"likelihood"` suits
  replicates of variants known to be genuine. The estimate is the slow
  step of the replicate check: a rule left to make it from 2,000 pairs
  or more prints a message, and a value estimated once can be given to
  the rule instead.
- `detectionLimit` is the lowest frequency the variant caller reports.
  With it, the pairs in the object are taken as the selection they are,
  and, with `requireBothDetected = FALSE`, a site that one replicate did
  not report is tested as a count below the limit in that replicate, not
  as a frequency of 0. `requireBothDetected = TRUE`, the default, fails
  such a site as before.

### Compatibility

- [`ConcordanceRule()`](../reference/ConcordanceRule.md),
  [`ISNVFilter()`](../reference/ISNVFilter.md),
  [`flagISNV()`](../reference/flagISNV.md) and
  [`flagReplicateDiscordance()`](../reference/flagReplicateDiscordance.md)
  called as in 1.0.0 return what they returned. The `ConcordanceRule`
  class is unchanged, so an object saved with 1.0.0 remains valid.
- An argument that the chosen method does not use is an error: `alpha`,
  `overdispersion` and `detectionLimit` with `"fixed"`, `freqTolerance`
  with a sampling method.
- The sampling methods need a `totalDepth` assay. A count the object
  lacks is `altFreq` times `totalDepth`, rounded.

### Documentation

- The vignette has a section on judging replicates against a sampling
  model and a table comparing the package with the tools nearest to it.
  New sections cover a quick start, large call sets, the messages met
  between import and quality control, and handing results to other
  packages.
- `inst/scripts/concordance_benchmark` in the repository, which is not
  part of the built package, holds the benchmark of the replicate test:
  the simulation and the measured data, with the cases in which the
  model does no better than a tolerance.
- The descriptions in DESCRIPTION and on the package help page are
  rewritten: the quality control flags calls and logs each step, and
  replicate agreement can be judged against a sampling model.

## WithinHostExperiment 0.99.3

### Corrections

- [`annotateCodonChange()`](../reference/annotateCodonChange.md) and
  [`pNpSWithinHost()`](../reference/pNpSWithinHost.md) given CDS ranges
  no longer pass on txdbmaker’s warning that the TxDb they build has no
  genome assembly. txdbmaker 1.9.2 reworded that warning, which the
  package matched by its exact text, so two tests failed on the
  Bioconductor build machine. Both that warning and GenomicRanges’
  out-of-bound warning are now recognised at any console width.

## WithinHostExperiment 0.99.2

Corrections to functions that the earlier reviews had not examined. Each
has a test that fails on 0.99.1. Several change results; each entry says
what the function did and what it does now.

### Interface changes

- [`detectEmergingVariants()`](../reference/detectEmergingVariants.md)
  returns one more column, `qc_from`: whether a call at the earlier
  timepoint of the interval passed QC.
- [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  and
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  are an error when the objects do not hold the same samples, or the
  same sites (see Corrections).
- [`trackFrequency()`](../reference/trackFrequency.md),
  [`detectEmergingVariants()`](../reference/detectEmergingVariants.md)
  and
  [`plotFrequencyTrajectory()`](../reference/plotFrequencyTrajectory.md)
  stop on a timepoint column of text that has no time order, such as
  `"day10"`, as
  [`flagTemporalInconsistency()`](../reference/flagTemporalInconsistency.md)
  already did, and leave out samples without a timepoint, with a
  warning.
- DESCRIPTION and `_pkgdown.yml` no longer give
  <https://cuiweig.github.io/WithinHostExperiment/>, which does not
  resolve; the repository address remains.

### Corrections

- A `qcPass` of `NA` counts as not passed wherever an analysis uses only
  passing calls. Ten masks wrote `freq[!qc] <- NA`, which R skips at an
  `NA` index, so such a call was used as passing by
  [`calcDiversity()`](../reference/calcDiversity.md),
  [`compareDiversity()`](../reference/compareDiversity.md),
  [`buildSFS()`](../reference/buildSFS.md),
  [`calcNeutralityTests()`](../reference/calcNeutralityTests.md),
  [`pNpSWithinHost()`](../reference/pNpSWithinHost.md),
  [`exportPairFrequencies()`](../reference/exportPairFrequencies.md),
  [`calcSharedVariants()`](../reference/calcSharedVariants.md), the
  bottleneck inputs,
  [`detectCrossContamination()`](../reference/detectCrossContamination.md),
  [`trackFrequency()`](../reference/trackFrequency.md),
  [`detectEmergingVariants()`](../reference/detectEmergingVariants.md),
  [`plotFrequencyTrajectory()`](../reference/plotFrequencyTrajectory.md)
  and
  [`plotFrequencySpectrum()`](../reference/plotFrequencySpectrum.md). No
  package function writes `NA` into `qcPass`; one set by hand now counts
  as failed, as it already did in
  [`flagTemporalInconsistency()`](../reference/flagTemporalInconsistency.md)
  and the consensus.
- A recorded frequency of 0, which a generic table holds for a site
  assessed without the allele, is no longer counted as a call.
  [`benchmarkCallers()`](../reference/benchmarkCallers.md) and
  [`calcCallerConcordance()`](../reference/calcCallerConcordance.md)
  counted it as a called site, so a caller with two such rows scored
  precision 0.6 instead of 1. [`qcSummary()`](../reference/qcSummary.md)
  counted it in `total_sites`, as flagged once
  [`flagISNV()`](../reference/flagISNV.md) had run, and in
  `median_freq`: four calls among ten assessed sites gave a pass rate of
  0.4 and a median frequency of 0. Every column of
  [`qcSummary()`](../reference/qcSummary.md) now describes the calls,
  `median_depth` included, and the help page defines each one.
  [`plotFrequencySpectrum()`](../reference/plotFrequencySpectrum.md) and
  panels a and d of
  [`plotQCDashboard()`](../reference/plotQCDashboard.md) drew and
  counted it as an iSNV; panel a now leaves out a sample with no call,
  so a sample of recorded zeros does not stop the plot.
- The percentage tick labels of
  [`plotFrequencySpectrum()`](../reference/plotFrequencySpectrum.md),
  [`plotQCDashboard()`](../reference/plotQCDashboard.md) and
  [`plotPairScatter()`](../reference/plotPairScatter.md) are rounded,
  where `as.integer(x * 100)` truncated them: a break at 4% could read
  3, and one at 2.5% read 2.
- [`trackFrequency()`](../reference/trackFrequency.md),
  [`detectEmergingVariants()`](../reference/detectEmergingVariants.md)
  and
  [`plotFrequencyTrajectory()`](../reference/plotFrequencyTrajectory.md)
  read the timepoint column in time order, as
  [`flagTemporalInconsistency()`](../reference/flagTemporalInconsistency.md)
  does. Numbers given as text were sorted as text, so “1”, “2”, “10”
  gave an interval from 10 to 2, and an `NA` timepoint was sorted last
  and formed an interval ending in `NA`, with no warning.
- [`trackFrequency()`](../reference/trackFrequency.md) reports each
  call’s QC state in `qc_passed`. It read `qcPass` only with
  `usePassedOnly = TRUE`, which then removed the failing calls, so the
  column was `TRUE` on every row.
- [`detectEmergingVariants()`](../reference/detectEmergingVariants.md)
  combines replicate samples taken at one timepoint by the mean of their
  calls before it forms intervals. Two replicates formed an interval
  from a timepoint to itself, a gap between them was reported as
  emergence, and the answer depended on the order of the columns.
- [`detectEmergingVariants()`](../reference/detectEmergingVariants.md)
  forms intervals on every call and applies QC to their end points. It
  removed the calls that failed QC first, so after the default
  [`flagISNV()`](../reference/flagISNV.md) a start below `minFreq`
  (0.03), a recorded 0 included, could never be reported, and a
  timepoint that failed QC was skipped, joining the timepoints either
  side of it. The later point must now have a call that passed QC; the
  earlier point uses its passing calls, or all its calls when none
  passed, since a frequency below `minFreq` is the low start that
  emergence is measured from, and `qc_from` says which.
- [`detectCrossContamination()`](../reference/detectCrossContamination.md)
  keeps a source call that QC failed for its frequency alone. After the
  default [`flagISNV()`](../reference/flagISNV.md), whose `maxFreq` is
  0.5, every source above 50% was removed, the 80% source of the help
  page’s own example included. A failed source call above the strictest
  `maxFreq` of the filters applied is now used when it has the depth,
  alternative reads and strand balance that each of them asks for.
- [`correctSFSBias()`](../reference/correctSFSBias.md) rounds the
  corrected spectrum as a total and shares its sites out among the bins
  by largest remainder. Rounding each bin left every bin of 7 or fewer
  iSNVs unchanged in a folded spectrum at threshold 0.03, and every bin
  of 16 or fewer in an unfolded one, so the truncation correction of the
  help page’s example spectrum kept its 15 sites while `corrected`
  became `TRUE`; it now gives 16, and `nSites` is the corrected total.
  The binomial method, which the example runs, still gives 15: at its
  median depth of 1,600 reads every bin is detectable.
- [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  matches samples by column name, and
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  matches sites by sequence name, position, `ref` and `alt`. Both bound
  by position, so an object holding the same samples or sites in another
  order had its values written to the wrong ones without a message, and
  one holding others was relabelled. The same samples or sites in
  another order are now put in the first object’s order; others are an
  error that names the argument and what differs.
- `exactBottleneck(method = "exact_bb")` derives a missing recipient
  alternative count at a known depth as `round(altFreq * totalDepth)`,
  as `readWithinHostTable(format = "generic")` does. It took the count
  as 0, so an iVar table without its `ALT_DP` column made every
  recipient call an absence: on the shipped pair without the recipient’s
  counts it gave `Nb` 5 \[3, 7\] where the counts give 95 \[21, 272\]. A
  recipient with no frequency there still counts as 0 reads.

### Documentation

- The vignette describes the new behaviour of
  [`qcSummary()`](../reference/qcSummary.md),
  [`correctSFSBias()`](../reference/correctSFSBias.md),
  [`trackFrequency()`](../reference/trackFrequency.md) and
  [`detectEmergingVariants()`](../reference/detectEmergingVariants.md);
  the truncation correction of its donor spectrum gives 15 variants
  rather than 14.

## WithinHostExperiment 0.99.1

Changes made in response to the Bioconductor review. The package has not
been released, so functions are removed and renamed without a
deprecation cycle, and objects saved with 0.99.0 must be rebuilt: an
`ISNVFilter` saved then has a logical `replicateConc`, and a
`WithinHostSFS` lacks the `polarization` and `maxFreq` slots. The
`WithinHostExperiment` validity checks every filter in `qcFilters`, so
[`validObject()`](https://rdrr.io/r/methods/validObject.html),
subsetting and combining report a filter saved with 0.99.0, with a
message to rebuild it with [`ISNVFilter()`](../reference/ISNVFilter.md),
and [`flagISNV()`](../reference/flagISNV.md) given one names its
`replicateConc` slot.

### Interface changes

- `annotateFromGFF()` is removed, together with the package’s own GFF3
  and FASTA readers. `annotateGenes(x, genes)` labels each site with the
  gene it falls in, adding a `GENE` column to `mcols(rowRanges(x))`.
  `genes` is a `GRanges`, such as a GFF3 or GTF file read with
  `rtracklayer::import()`, or a `TxDb`, from which
  [`GenomicFeatures::genes()`](https://rdrr.io/pkg/GenomicFeatures/man/transcripts.html)
  takes the ranges; the overlap is
  [`GenomicRanges::findOverlaps()`](https://rdrr.io/pkg/IRanges/man/findOverlaps-methods.html).
  `nameCol` selects the label column, and an unknown one is an error
  that lists those available; `collapse` keeps the longest overlapping
  gene or all of them. When the sites and the genes share no sequence
  name the function stops and prints both sets, so a RefSeq/GenBank
  naming mismatch can no longer return a column of `NA`.
- [`annotateCodonChange()`](../reference/annotateCodonChange.md) is an
  S4 generic, `annotateCodonChange(x, cds, ref)`, taking the coding
  sequences as a `GRanges` of CDS records, a `GRangesList` or a `TxDb`,
  and the reference as a `DNAStringSet`; a file path for either is
  refused with a message naming the Bioconductor reader to use. The
  consequence is computed by
  [`VariantAnnotation::predictCoding()`](https://rdrr.io/pkg/VariantAnnotation/man/predictCoding-methods.html),
  and the output columns take its names: `TXNAME`, `GENEID`,
  `CONSEQUENCE`, `CDSLOC`, `PROTEINLOC`, `REFCODON`, `VARCODON`, `REFAA`
  and `VARAA` replace `GFF_FEATURE`, `REF_CODON`, `ALT_CODON`, `REF_AA`,
  `ALT_AA` and `AA_CLASS`. A site in several overlapping coding
  sequences is resolved by `collapse`, the longest transcript by
  default; a nucleotide that one transcript reads twice, at a -1
  ribosomal frameshift, keeps its first reading, and a message says so.
  Three classifications change with the delegation: losing a stop codon
  is nonsynonymous rather than nonsense, an alternative start codon
  (`CTG` or `TTG`) at the first base of a coding sequence reads as `M`,
  and a site whose reference codon holds an ambiguous base is left
  unannotated, with a warning. The reference length is recorded in
  `seqlengths(rowRanges(x))`. The `GRanges` and `GRangesList` routes
  build the `TxDb` with txdbmaker; a `TxDb` built with
  [`txdbmaker::makeTxDbFromGFF()`](https://rdrr.io/pkg/txdbmaker/man/makeTxDbFromGFF.html)
  can lack transcripts the GFF3 holds (for NC_045512.2 it drops the
  ORF1ab gene, so sites in ORF1a and ORF1ab are left unannotated), so
  the man page advises passing the CDS records instead.
- `dndsWithinHost()` is replaced by `pNpSWithinHost(x, cds, ref)`, which
  takes the same inputs as
  [`annotateCodonChange()`](../reference/annotateCodonChange.md) and
  calls it for the reference and variant codon of each iSNV. The
  quantity is a ratio of nonsynonymous to synonymous polymorphism within
  a host, not of substitutions between sequences, so the Jukes-Cantor
  correction is no longer applied. Nei-Gojobori sites are counted over
  the distinct codons of the genome, so codons shared by same-frame
  overlapping coding sequences, such as ORF1a and ORF1ab, are counted
  once, and a warning names the overlapping transcripts. Per gene, a
  shared codon counts in each gene that reads it, and so does an iSNV in
  it, each by that gene’s own transcript. On the README’s SARS-CoV-2
  call set the pooled ratio moves from 0.2857 to 0.2867 with the
  correction removed. The man page says why the sites are counted here
  rather than by MSA2dist:
  [`MSA2dist::codonmat2pnps()`](https://rdrr.io/pkg/MSA2dist/man/codonmat2pnps.html)
  and `dnastring2kaks()` compare aligned sequence pairs and cannot take
  per-site calls; for each of the 61 sense codons the sites equal those
  of `codonmat2pnps()`, which a test checks.
- `consensusSequences(x, ref, minFreq = 0.5)` is new. It writes each
  sample’s substitutions at or above `minFreq` into the reference and
  returns one sequence per sample as a `DNAStringSet`; insertions and
  deletions are not applied, so the sequences stay aligned to the
  reference and to one another. `region` returns one coding sequence,
  joined across its parts and read in its own direction. dN/dS between
  hosts can then be estimated with
  [`MSA2dist::dnastring2kaks()`](https://rdrr.io/pkg/MSA2dist/man/dnastring2kaks.html),
  which is suggested, rather than with a model of this package’s own.
  When `ref` and the sites share no sequence name it stops and names
  both sets, and a `region` on a sequence missing from `ref` is reported
  as such.
- [`readWithinHost()`](../reference/readWithinHost.md) keeps its
  arguments but reads files with
  [`VariantAnnotation::readVcf()`](https://rdrr.io/pkg/VariantAnnotation/man/readVcf-methods.html)
  instead of parsing VCF text, and splits records with several
  alternative alleles with
  [`expand()`](https://rdrr.io/pkg/S4Vectors/man/expand-methods.html). A
  per-allele field that the header does not declare `Number=A` on such a
  record stops the import, since `readVcf()` would give every allele the
  first allele’s value; a field declared `Number=R`, whose first value
  is the reference allele’s, stops it on any file, where that value was
  read as the alternative allele’s count or frequency. `genome` takes a
  `DNAStringSet`, not a file path; its lengths, or those of `##contig`
  header lines, are recorded in
  [`seqlengths()`](https://rdrr.io/pkg/Seqinfo/man/seqinfo.html) for
  every sequence named, with a call or without. A `genome` that names
  none of the sequences the calls lie on, or is shorter than a called
  position, is an error, since every per-site statistic would divide by
  its length. A file holding more than one sample is refused;
  `as(vcf, "WithinHostExperiment")` converts a `VCF` object with all of
  its samples. Coercion to and from `VRanges` keeps every recorded
  sequence and its length, so the genome length survives a round trip,
  and a sequence name may contain ‘:’, which it used to be split on.
- [`calcDiversity()`](../reference/calcDiversity.md) and
  [`compareDiversity()`](../reference/compareDiversity.md) lose the
  `genomeLength` argument. The length that `pi` and `watterson` divide
  by is read from `seqlengths(rowRanges(x))`, summed over every sequence
  recorded for the reference, so that a segment of a segmented genome
  without calls still counts, and a length that is not recorded is an
  error saying how to record it.
  [`calcDiversity()`](../reference/calcDiversity.md) gains
  `n_sites_assessed`, the sites at which a sample has any call before
  QC, and `detection_limit`, the strictest `minFreq` of the filters
  applied, so that a diversity of zero after QC can be told apart from a
  sample with no calls. `example_whe` records its 1000-base segment
  length; its values are unchanged.
- [`calcNeutralityTests()`](../reference/calcNeutralityTests.md) loses
  the `genomeLength` argument it required. Tajima’s D and Fu’s Fs use
  the nucleotide diversity summed over the genome, which the frequencies
  give directly, so the length was divided in and multiplied back out
  and changed no output beyond rounding error; passing it is now an
  error.
- `validateDiversity()` is renamed
  [`checkDiversityPlausibility()`](../reference/checkDiversityPlausibility.md).
  Its ranges are the package’s own heuristics, not literature values,
  and the man page lists every one. Every sample of a
  [`calcDiversity()`](../reference/calcDiversity.md) table is checked,
  where only the first row was checked before, and the result names the
  sample; a missing value is reported as not in range.
- [`ISNVFilter()`](../reference/ISNVFilter.md) loses the `minBaseQual`
  and `minMapQual` slots and arguments: the object holds no per-site
  quality, so they could be recorded but never applied, and quality
  filtering belongs in the variant caller.
- `replicateConc` holds a `ConcordanceRule`, or `NULL` for none, where
  it held a logical that was recorded but never applied.
  `ConcordanceRule(freqTolerance, requireBothDetected)` takes the two
  settings of
  [`flagReplicateDiscordance()`](../reference/flagReplicateDiscordance.md),
  and [`flagISNV()`](../reference/flagISNV.md) applies it after the
  per-sample thresholds, flagging what that function flags and recording
  the same two `qcLog` rows, so the rule is stored with the other
  thresholds in `qcFilters`. A rule with no `replicate_group` of two or
  more samples to compare is an error; samples without a replicate are
  named in a warning. A logical `replicateConc` is refused, and so is a
  rule that would flag nothing: a `freqTolerance` of 1 or more with
  `requireBothDetected = FALSE`, since frequencies lie in \[0, 1\].
  [`ConcordanceRule()`](../reference/ConcordanceRule.md) refuses a
  factor, string or logical tolerance and a `requireBothDetected` that
  is not `TRUE` or `FALSE`, rather than convert them, and
  [`flagReplicateDiscordance()`](../reference/flagReplicateDiscordance.md)
  now checks its arguments in the same way.
  [`flagISNV()`](../reference/flagISNV.md) checks its filter with
  [`validObject()`](https://rdrr.io/r/methods/validObject.html) first,
  so a threshold or rule changed with `@<-` into a value its class
  refuses is an error rather than a step applied.
- [`consensusISNV()`](../reference/consensusISNV.md) keeps the
  [`seqinfo()`](https://rdrr.io/pkg/Seqinfo/man/seqinfo.html) of its
  inputs, merged, and stops when a sequence’s length, circularity or
  genome differs between them. It takes each sample’s `colData` row from
  the first input that holds the sample, and keeps a column for every
  input sample, `NA` where no site passed, with a warning naming any
  sample that fewer than `min_callers` inputs hold, since such a sample
  cannot reach consensus. Sequence lengths, host, role and pair columns
  used to be dropped, so
  [`calcDiversity()`](../reference/calcDiversity.md) stopped for want of
  a genome length and the transmission functions found no pairs.
- The results of [`quickBottleneck()`](../reference/quickBottleneck.md)
  and [`exactBottleneck()`](../reference/exactBottleneck.md) gain
  `n_excluded`, the donor variants at or above `threshold` left out of
  the estimate, by reason (see below).

### Statistical safeguards

- `WithinHostSFS` gains a `polarization` slot: `"none"` for a folded
  spectrum, `"reference"` for an unfolded spectrum of alternative-allele
  frequencies, which treats the reference allele as ancestral, or
  `"outgroup"`. Validity ties it to `folded`, and
  [`show()`](https://rdrr.io/r/methods/show.html) prints it and labels
  the stored depth a median, which it is.
- [`neutralityFromSFS()`](../reference/neutralityFromSFS.md) stops on a
  folded spectrum, where it printed a note and returned a value, because
  Fay and Wu’s H needs derived-allele frequencies; its result records
  the polarisation it used. It also stops on a spectrum without a genome
  length, where it returned values summed over the genome under the
  label “per site”. [`buildSFS()`](../reference/buildSFS.md) now takes
  that length from `seqlengths(rowRanges(whe))` when it is not given, as
  [`calcDiversity()`](../reference/calcDiversity.md) does.
- `WithinHostSFS` gains a `maxFreq` slot, the highest frequency a call
  could keep through QC. [`buildSFS()`](../reference/buildSFS.md) sets
  it to the smallest `maxFreq` among the filters applied with
  [`flagISNV()`](../reference/flagISNV.md) when it uses QC-passed calls,
  and to 1 otherwise.
  [`neutralityFromSFS()`](../reference/neutralityFromSFS.md) stops on an
  unfolded spectrum whose cap is below 1: the default
  [`ISNVFilter()`](../reference/ISNVFilter.md) removes every call above
  0.5, which empties the classes Fay and Wu’s H weights most, so H could
  not reveal an excess of high-frequency variants whatever the data. The
  spectrum must be built from the unfiltered object flagged with
  `maxFreq = 1`. [`show()`](https://rdrr.io/r/methods/show.html) prints
  the cap when it is below 1.
- [`neutralityFromSFS()`](../reference/neutralityFromSFS.md) computes pi
  and theta_H on the same derived-allele classes, `round(mid * n)` held
  within 1 to n - 1, with Fay and Wu’s normalisation. Before, pi came
  from unrounded midpoints without the n/(n-1) factor, which biased H by
  about -theta/n under neutrality even on a complete spectrum. H is now
  centred on 0 only when every class from 1 to n - 1 is observed and
  each bin holds one class; the detection threshold and wide bins still
  shift it, to about -0.03 theta on the expected neutral spectrum under
  the defaults (20 bins, threshold 0.03, n = 100), much as before. pi,
  Tajima’s D, Fu’s Fs and H from this function change.
- [`compareSFS()`](../reference/compareSFS.md) stops unless both spectra
  share their bin breaks, their folding, their polarisation and their QC
  frequency cap, and neither is bias-corrected; it used to compare any
  two spectra with the same number of bins. A spectrum from before QC
  can therefore be compared with one from after it only when the filters
  kept `maxFreq = 1`. When either spectrum is empty it runs no test and
  returns `NA` diagnostics, where it returned `NaN` on a positive df.
- A site counts as segregating only when its frequency after QC lies
  strictly between 0 and 1. This applies to `n_sites`, S and theta_pi in
  [`calcNeutralityTests()`](../reference/calcNeutralityTests.md), to
  `richness`, `watterson` and `chao1` in
  [`calcDiversity()`](../reference/calcDiversity.md), and to the sites
  [`buildSFS()`](../reference/buildSFS.md) bins. A frequency of 0, or of
  1, a fixed difference that iVar reports, used to be counted without
  adding to pi, which pulled Tajima’s D down.
- [`tajimaD()`](../reference/tajimaD.md) returns `NA`, with a warning,
  below three segregating sites, where it returned 0 at none and a
  number at one or two, and when the sample size rounds below four,
  where the variance of D is zero and it returned `Inf` or `NaN`.
  [`fusFs()`](../reference/fusFs.md) returns `NA`, with a warning, when
  there is no segregating site or theta_pi is 0, where it returned 0, a
  number where none is defined; above n = 500 it computes the Ewens tail
  exactly, where a normal approximation made the value jump at the
  switch. [`calcNeutralityTests()`](../reference/calcNeutralityTests.md)
  reports `n_sites`, the number of sites each statistic rests on,
  documents every rule under which D or Fs is `NA` and warns once per
  cause. A sample with no calls gives zero diversity and zero
  segregating sites rather than an uninformative error, in
  [`calcNeutralityTests()`](../reference/calcNeutralityTests.md) and in
  [`calcDiversity()`](../reference/calcDiversity.md).
- The help pages of [`fusFs()`](../reference/fusFs.md),
  [`calcNeutralityTests()`](../reference/calcNeutralityTests.md) and
  [`neutralityFromSFS()`](../reference/neutralityFromSFS.md) say that
  the haplotype count is set to S + 1, the infinite-sites maximum. The
  value therefore carries no haplotype information and is pushed below 0
  under neutrality, increasingly so as theta grows (-7.00 at theta = 5
  with n = 100, -0.37 at theta = 1), so a negative Fs is not evidence of
  expansion.
- [`pNpSWithinHost()`](../reference/pNpSWithinHost.md) counts an iSNV
  only through a reading whose codon carries sites. A reading in a stop
  codon, including the loss of a stop codon, is not counted, since a
  stop codon carries no sites; where coding sequences overlap, such an
  iSNV is counted through a transcript that reads it in a sense codon,
  and one that every transcript reads in a stop codon enters neither n_S
  nor n_N. Each call is classified by translating its reference and
  variant codons with the standard genetic code and no initiator rule,
  so `ATG` to `CTG` or `TTG` at the first base of a coding sequence is
  nonsynonymous here, as `ATG` carries no synonymous site, although
  [`annotateCodonChange()`](../reference/annotateCodonChange.md) reports
  it as synonymous. The rule applies to the totals and to each gene’s
  counts. The vignette donor’s ratio moves from 1.11 (3 synonymous, 11
  nonsynonymous) to 1.36 (2 and 9); the README figure values do not
  change.
- [`calcSharedVariants()`](../reference/calcSharedVariants.md) gains
  `minDepth`, by default the strictest `minDepth` applied with
  [`flagISNV()`](../reference/flagISNV.md) (100 when none was), and
  splits the donor-only count into `n_donor_only_adequate_depth`,
  `n_donor_only_low_depth` and `n_donor_only_unknown_depth`, with
  `n_donor_only_recipient_failed_qc` for the sites where the recipient
  made a call that QC removed, which are not absences; only the first is
  evidence that a variant was lost in transmission. `n_donor_only` is
  still their sum.
- [`exportPairFrequencies()`](../reference/exportPairFrequencies.md) and
  [`calcSharedVariants()`](../reference/calcSharedVariants.md) take a
  host to carry an allele only where its frequency is known and above 0.
  A site that a table read with
  `readWithinHostTable(format = "generic")` lists with `aaf = 0` counted
  as shared when no QC had been applied; it is now an absence, split by
  the recipient’s depth. `recipient_freq` keeps the recorded 0, and
  sites that neither host carries are no longer listed; a pair with no
  such site gives an empty table.
- [`asViralBottleneckInput()`](../reference/WithinHostExperiment-deprecated.md),
  [`quickBottleneck()`](../reference/quickBottleneck.md) and every
  method of [`exactBottleneck()`](../reference/exactBottleneck.md) leave
  out, with a message, a donor variant at a site where QC removed a
  recipient call at or above `threshold`. Such a call, for example one
  above `maxFreq` where the variant rose towards fixation, was written
  as a frequency of 0 and scored as a variant lost in transmission,
  while `exact_bb` used its raw read counts. A removed call below
  `threshold` is an absence by the estimators’ own definition and is
  still written as 0, and a recorded 0 is never taken for a call.
- `exactBottleneck(method = "exact_bb")` leaves out, with a message,
  donor variants whose recipient depth is unknown, which includes every
  site the recipient’s VCF file does not list. They added the same
  constant to the log-likelihood at every Nb, so the estimate and the
  likelihood-ratio interval do not change, but `n_variants` counted them
  as used and a bootstrap interval resampled them; they are now counted
  in `n_excluded`, and the manual page says that `exact_bb` then sees no
  loss in transmission.
- The estimators that work from frequencies,
  [`quickBottleneck()`](../reference/quickBottleneck.md) and the
  `presence_absence` and `wright_fisher` methods of
  [`exactBottleneck()`](../reference/exactBottleneck.md), use donor
  variants from `threshold` to `1 - threshold`, as the published methods
  do. A donor variant at frequency 1 that the recipient lacked gave a
  log-likelihood of `-Inf` at every Nb and an estimate of 1 without a
  warning. Both functions now stop when the log-likelihood is not finite
  at any Nb of the grid.
- [`quickBottleneck()`](../reference/quickBottleneck.md) checks `maxNb`,
  where `maxNb = 0` returned an estimate of length 0 with two base-R
  warnings. It and
  [`exactBottleneck()`](../reference/exactBottleneck.md) refuse a
  `maxNb` that is not a single whole number from 1 to the integer limit;
  [`exactBottleneck()`](../reference/exactBottleneck.md) truncated 2.5
  to 2 and accepted text and logical values. Both refuse a `threshold`
  that is not a single number above 0 and below 0.5: at 0 every
  recipient frequency counts as present, and from 0.5 no donor variant
  lies between `threshold` and `1 - threshold`.
  [`quickBottleneck()`](../reference/quickBottleneck.md) did not check
  it, and [`exactBottleneck()`](../reference/exactBottleneck.md)
  accepted any value from 0 to 1.
- [`flagReplicateDiscordance()`](../reference/flagReplicateDiscordance.md),
  and the replicate step of [`flagISNV()`](../reference/flagISNV.md),
  let a frequency difference equal to `freqTolerance` pass, as
  documented. A decimal subtraction such as 0.20 - 0.15 rounds to just
  above 0.05, so 39 of the 96 two-decimal pairs 0.05 apart were flagged;
  the comparison now allows for rounding error, and so does the
  frequency spread of
  [`consensusISNV()`](../reference/consensusISNV.md). The vignette’s
  counts are unchanged. The replicate step also counts the cells it
  flags when `qcPass` holds `NA`, where the `qcLog` recorded `n_flagged`
  as `NA`.
- [`flagTemporalInconsistency()`](../reference/flagTemporalInconsistency.md)
  counts the distinct timepoints at which a site is detected within a
  host, not the samples, so technical replicates taken at one timepoint
  no longer make a variant persistent; `minConsecutive` runs over those
  timepoints, and a host sampled at a single timepoint is not
  classified. Timepoints may be numbers, dates, date-times, time
  differences, a factor in time order, or text that reads as numbers;
  other text is an error, and a blank is a missing timepoint. A `qcPass`
  cell that is `NA` counts as not passed, where an `NA` cell with a
  frequency stopped the function with an uninformative error, and is
  left `NA` when the site is flagged. Samples with no timepoint are not
  counted, with a warning.
- [`flagStrandBiasSCI()`](../reference/flagStrandBiasSCI.md) computes
  each sample’s global strand ratio over the sites that sample called.
  The ratio was summed without removing missing values, so in a
  multi-sample object any sample with an absent call scored `NA`
  throughout and nothing in it was flagged.
  [`sciStrandBias()`](../reference/sciStrandBias.md) scores `NA` at a
  site with a missing count and leaves it out of the sums, and it
  refuses negative, infinite and non-numeric counts, where a negative
  count returned `-Inf`.
- [`buildSFS()`](../reference/buildSFS.md) checks `sampleIdx`, `nBins`,
  `threshold` and `fold` and names the one at fault; two samples are no
  longer pooled, and a filter with a `maxFreq` of 0, which leaves no
  call to count, is an error giving that value. It folds a sample with
  no passing call to an empty spectrum, where it failed and took
  [`buildSFSList()`](../reference/buildSFSList.md) down with it.
  [`piISNV()`](../reference/piISNV.md),
  [`shannonISNV()`](../reference/shannonISNV.md) and
  [`simpsonISNV()`](../reference/simpsonISNV.md) stop on text and on
  frequencies outside \[0, 1\], where
  [`piISNV()`](../reference/piISNV.md) returned a negative diversity.
- [`flagPrimerSites()`](../reference/flagPrimerSites.md) stops, naming
  both sets, when the primers and the sites share no sequence name,
  where it reported that no site overlapped a primer and flagged
  nothing.
- `exactBottleneck(method = "wright_fisher")` says in a message that its
  result is a heuristic score, not a likelihood; `exact_bb` and
  `presence_absence` are the estimators.

### Corrections

- [`readWithinHostTable()`](../reference/readWithinHostTable.md) reads
  the sequence and allele columns as text.
  [`read.delim()`](https://rdrr.io/r/utils/read.table.html) and
  [`read.csv()`](https://rdrr.io/r/utils/read.table.html) turned a
  column that held only “T” into the logical `TRUE`, so an iVar table
  whose calls were all C\>T was imported with the allele `TRUE`.
- [`consensusISNV()`](../reference/consensusISNV.md) counts each caller
  once per site and sample: a caller that listed the same site and
  allele twice supplied two of the `min_callers` votes and was named
  twice in `caller_names`. It no longer splits a sequence name at its
  colons, which put every site on a contig such as `HLA-A*01:01` at one
  wrong position.
- [`detectCrossContamination()`](../reference/detectCrossContamination.md)
  stops, listing the available columns, when `runCol` is not a single
  column of `colData`; a misspelt name used to compare every sample with
  every other without a word. Samples whose run is `NA` are left out
  with a warning giving their number.
- [`plotPairScatter()`](../reference/plotPairScatter.md) draws a donor
  variant whose recipient frequency is a recorded 0 as donor-only, where
  it drew it as shared, and says there is nothing to plot for a pair in
  which neither host carries an allele.

### Performance

- [`consensusISNV()`](../reference/consensusISNV.md) builds one table of
  calls instead of looping over every cell: 3,000 sites in 20 samples
  from two callers took about four and a half minutes and take half a
  second, with the same result.
- [`detectEmergingVariants()`](../reference/detectEmergingVariants.md)
  orders the trajectories once and compares each timepoint with the next
  in one step, giving the same rows in the same order: 3,000 sites in 20
  samples took about a minute and take a fraction of a second. Samples
  with no host are left out with a warning, where they stopped the
  function.

### Dependencies

- Biostrings and GenomicFeatures are imported; BiocStyle, rtracklayer,
  txdbmaker and MSA2dist are suggested. rtracklayer is not imported.
- graphics and tools, which the package already used, are declared in
  Imports; covr, which nothing used, is no longer suggested.
- `LongRead` is removed from biocViews.

### Documentation

- The vignette is rewritten as teaching material with BiocStyle: each
  code chunk is introduced by what it does and followed by how to read
  its output, terms are defined where they are introduced and collected
  in a glossary, the `qcLog` and `qcFilters` slots that
  `WithinHostExperiment` adds to `RangedSummarizedExperiment` are
  described one by one, and installation is from Bioconductor only.
- The man pages of [`readWithinHost()`](../reference/readWithinHost.md)
  and [`readWithinHostTable()`](../reference/readWithinHostTable.md)
  list what the import does not read. The `FILTER` column of a VCF and
  iVar’s `PASS` column are not read, so records the caller rejected are
  imported as calls; per-strand counts are not read, so the strand-bias
  step of [`flagISNV()`](../reference/flagISNV.md) does not run on an
  imported object; and insertions and deletions are imported as width-1
  rows in the caller’s notation, without being told apart from
  substitutions. Each page shows how to drop rejected records, or keep
  substitutions only, before QC.
- The `WithinHostExperiment` class page states that assays must be
  ordinary R matrices, and a `qcPass` assay held as a `DelayedArray` or
  another backend is refused with a message saying so.
- The README marks installation from GitHub as not recommended and
  states the source and terms of use of the four Bendall et al. (2023)
  excerpts that ship in `inst/extdata`.
- The pkgdown reference index gives every topic a section with a
  one-line description, in place of a catch-all.
- `inst/scripts/make_extdata.R`, which ships, records how each file in
  `inst/extdata` was made and with which seed.
- `readme_figure_output/` is removed from the repository root. The
  values and checksums the README is checked against are kept in
  `inst/scripts/readme_values/`, and `inst/scripts/reproduce_all.R`
  rebuilds every derived file from the raw data and checks it against
  the committed copy.

### Tests

- `tests/testthat/test-corrections.R` holds a regression test for each
  item of ‘Corrections made before submission’ under 0.99.0 that still
  applies, named after the bug it guards against, and the README’s
  statement that QC cannot raise pi as a test. The removed codon
  annotator is kept in `tests/testthat/helper-reference-codon.R` as a
  reference implementation, and
  [`annotateCodonChange()`](../reference/annotateCodonChange.md) is
  tested against it.
- Each behavioural change listed above has a regression test, and most
  test names say what the behaviour used to be. The replicate rule of
  [`flagISNV()`](../reference/flagISNV.md) is tested at a tolerance
  other than the default, with `requireBothDetected = FALSE`, on calls
  that fail a threshold, at the tolerance boundary from both sides and
  on a group of three replicates, with hard-coded expected flags.

## WithinHostExperiment 0.99.0

### Corrections made before submission

Before submission every exported function was read against its
documentation and run on fixtures built to break it, and each
discrepancy found was fixed, documented as implemented, or both. The
items below record what changed. In 0.99.1 each item that still applies
was pinned by a regression test in `tests/testthat/test-corrections.R`,
named after the bug it guards against (for example
`exact_bb matches sites by chrom, pos and allele (was: pos only)`), so
that none can return unnoticed.

- [`compareSFS()`](../reference/compareSFS.md) suppressed every warning
  from [`chisq.test()`](https://rdrr.io/r/stats/chisq.test.html), so a
  p-value resting on expected counts below 5 looked as trustworthy as
  any other. It now returns the smallest expected count and
  `chisq_approx_ok`, which is `FALSE` in that case, and silences only
  that one warning; the statistic and p-value are unchanged.
- [`flagTemporalInconsistency()`](../reference/flagTemporalInconsistency.md)
  classified each site with the last host processed and flagged
  transient sites in every sample. Sites are now classified within each
  host and flagged only in the samples of hosts where they are
  transient.
- `exactBottleneck(method = "exact_bb")` matched donor variants to rows
  by position alone, which is wrong for segmented genomes, and paired
  donor frequencies with recipient read counts by index when some sites
  did not match. Sites are now matched by chromosome, position and
  allele. An estimate that reaches `maxNb` triggers a warning.
- The documentation of
  [`exactBottleneck()`](../reference/exactBottleneck.md) states how
  `exact_bb` departs from Sobel Leonard et al. (2017) and that
  `wright_fisher` is a heuristic score.
- [`flagISNV()`](../reference/flagISNV.md),
  [`calcDiversity()`](../reference/calcDiversity.md) and
  [`calcNeutralityTests()`](../reference/calcNeutralityTests.md) stop on
  arguments they do not use.
- `adaptiveFilter("ont")` uses `minDepth = 60`, the depth above which
  Bull et al. (2020) found over 99% sensitivity and precision for
  single-nucleotide variants; it was 30.
- [`correctSFSBias()`](../reference/correctSFSBias.md),
  [`compareSFS()`](../reference/compareSFS.md), the `WithinHostSFS` bins
  and depth slot, [`consensusISNV()`](../reference/consensusISNV.md),
  [`flagReplicateDiscordance()`](../reference/flagReplicateDiscordance.md)
  and `validateDiversity()` are documented as implemented: truncation
  rescales the whole spectrum, bins are right-closed, the stored depth
  is a median, the consensus object holds only allele frequencies, and
  the diversity ranges are heuristic plausibility bounds rather than
  literature values.
- [`ISNVFilter()`](../reference/ISNVFilter.md) documents `minBaseQual`,
  `minMapQual` and `replicateConc` as recorded but not applied, and
  [`flagISNV()`](../reference/flagISNV.md) warns when they are set,
  instead of ignoring them silently.
  [`WithinHostExperiment()`](../reference/WithinHostExperiment.md)
  requires an `altFreq` assay, as documented.
- [`trackFrequency()`](../reference/trackFrequency.md) builds its table
  in one vectorised step, which is much faster on genome-wide data and
  gives the same rows.
- [`plotFrequencySpectrum()`](../reference/plotFrequencySpectrum.md),
  [`plotPairScatter()`](../reference/plotPairScatter.md) and
  [`plotQCDashboard()`](../reference/plotQCDashboard.md) clip the view
  with coordinate limits instead of removing data outside the axis
  range, which dropped jittered points with a warning;
  [`plotFrequencyTrajectory()`](../reference/plotFrequencyTrajectory.md)
  uses the Okabe-Ito palette, as described, and
  [`plotSFS()`](../reference/plotSFS.md) recycles it for more than eight
  samples.

### New features

- `WithinHostExperiment` S4 class extending `RangedSummarizedExperiment`
  for within-host pathogen iSNV data, with `setValidity` enforcing
  structural invariants.
- Multi-caller import:
  [`readWithinHost()`](../reference/readWithinHost.md) reads VCFs in the
  LoFreq, Freebayes, generic and iVar-style field layouts with
  auto-detection (`ivar variants` writes a TSV, so an iVar-style VCF
  comes from a converter).
  [`readWithinHostTable()`](../reference/readWithinHostTable.md) handles
  the iVar TSV directly, and generic CSV.
- Replicate-aware QC: [`flagISNV()`](../reference/flagISNV.md) applies
  configurable quality filters without removing data.
  [`flagReplicateDiscordance()`](../reference/flagReplicateDiscordance.md)
  identifies discordant technical replicates with full provenance
  logging. [`flagPrimerSites()`](../reference/flagPrimerSites.md) masks
  amplicon primer regions.
- Diversity indices: [`shannonISNV()`](../reference/shannonISNV.md),
  [`piISNV()`](../reference/piISNV.md) (with optional finite-sample
  correction per Nei 1987),
  [`wattersonISNV()`](../reference/wattersonISNV.md),
  [`simpsonISNV()`](../reference/simpsonISNV.md),
  [`chao1ISNV()`](../reference/chao1ISNV.md), and
  [`calcDiversity()`](../reference/calcDiversity.md) for per-sample
  within-host diversity.
- Neutrality tests: [`tajimaD()`](../reference/tajimaD.md),
  [`fusFs()`](../reference/fusFs.md), and
  [`calcNeutralityTests()`](../reference/calcNeutralityTests.md) for
  site-frequency-spectrum-based neutrality testing with
  deep-sequencing-aware sample size capping.
- **Site frequency spectrum as a first-class object**: `WithinHostSFS`
  S4 class stores the within-host SFS with metadata (sample, genome
  length, depth, detection threshold).
  [`buildSFS()`](../reference/buildSFS.md) /
  [`buildSFSList()`](../reference/buildSFSList.md) construct from a WHE;
  [`correctSFSBias()`](../reference/correctSFSBias.md) applies
  ascertainment bias correction for the detection threshold (truncation
  or binomial method);
  [`neutralityFromSFS()`](../reference/neutralityFromSFS.md) computes
  Tajima’s D, Fu’s Fs, and **Fay and Wu’s H** (new) from a single SFS
  object; [`compareSFS()`](../reference/compareSFS.md) tests SFS
  homogeneity between samples; [`plotSFS()`](../reference/plotSFS.md)
  provides publication-quality SFS visualisation.
- **Temporal QC for longitudinal data**:
  [`flagTemporalInconsistency()`](../reference/flagTemporalInconsistency.md)
  identifies transient iSNVs that appear at only one timepoint (likely
  artefacts) versus persistent ones detected across multiple consecutive
  timepoints. Supports configurable `minTimepoints` and `minConsecutive`
  thresholds.
- **Cross-contamination detection**:
  [`detectCrossContamination()`](../reference/detectCrossContamination.md)
  identifies index-hopping signatures where a high-frequency variant in
  one sample appears at suspiciously low frequency in a co-sequenced
  sample, consistent with adapter exchange during pooled sequencing.
  Returns a structured DataFrame of suspect events with source/sink
  frequencies and run metadata.
- GFF3 annotation: `annotateFromGFF()` overlaps variant sites with gene
  models from a GFF3 file, adding `GFF_FEATURE` to `mcols(rowRanges)`
  for use with `dndsWithinHost()`.
  [`annotateCodonChange()`](../reference/annotateCodonChange.md) extends
  this with CDS-aware codon translation: given a GFF3 and reference
  FASTA, it determines the affected codon, translates both reference and
  alternative alleles using the standard genetic code, and classifies
  each SNV as Synonymous, Nonsynonymous, or Nonsense. (0.99.1 replaces
  both with functions that take Bioconductor objects and delegates the
  consequence call to
  [`VariantAnnotation::predictCoding()`](https://rdrr.io/pkg/VariantAnnotation/man/predictCoding-methods.html).)
- Selection analysis: `dndsWithinHost()` estimates within-host dN/dS
  with the Nei-Gojobori counting method, normalising by the synonymous
  and nonsynonymous sites of the CDS features in a GFF3 and reference
  FASTA, with Jukes-Cantor correction;
  [`estimateSelectionCoefficient()`](../reference/estimateSelectionCoefficient.md)
  for time-series selection coefficient inference.
- Multi-caller consensus:
  [`consensusISNV()`](../reference/consensusISNV.md) for deriving
  consensus variant calls across callers,
  [`calcCallerConcordance()`](../reference/calcCallerConcordance.md) for
  inter-caller agreement metrics,
  [`benchmarkCallers()`](../reference/benchmarkCallers.md) for caller
  performance comparison.
- Longitudinal analysis:
  [`trackFrequency()`](../reference/trackFrequency.md) for tracking
  variant allele frequencies over time,
  [`detectEmergingVariants()`](../reference/detectEmergingVariants.md)
  for identifying newly arising variants,
  [`plotFrequencyTrajectory()`](../reference/plotFrequencyTrajectory.md)
  for publication-quality trajectory plots.
- Transmission analysis:
  [`transmissionPairs()`](../reference/WHE-accessors.md),
  [`exportPairFrequencies()`](../reference/exportPairFrequencies.md),
  [`calcSharedVariants()`](../reference/calcSharedVariants.md), and
  [`quickBottleneck()`](../reference/quickBottleneck.md) (approximate
  beta-binomial MLE, Sobel Leonard et al. 2017) for bottleneck
  estimation.
- Exact bottleneck estimation:
  [`exactBottleneck()`](../reference/exactBottleneck.md) offers a
  beta-binomial likelihood over the transmitted virions that models
  finite recipient depth, in the spirit of Sobel Leonard et al. (2017)
  with two stated departures, a presence-absence likelihood, and a
  Wright-Fisher score, which is a heuristic rather than a likelihood.
- Strand bias detection:
  [`sciStrandBias()`](../reference/sciStrandBias.md) and
  [`flagStrandBiasSCI()`](../reference/flagStrandBiasSCI.md) for strand
  bias filtering that accounts for unequal strand coverage.
- Adaptive filtering:
  [`adaptiveFilter()`](../reference/adaptiveFilter.md) for
  technology-specific QC presets (Illumina, ONT, PacBio HiFi).
- Diversity modelling:
  [`fitDiversityModel()`](../reference/fitDiversityModel.md) for
  regression modelling of diversity measures,
  [`multitestCorrection()`](../reference/multitestCorrection.md) for
  multiple testing correction,
  [`permutationTest()`](../reference/permutationTest.md) for
  non-parametric hypothesis testing.
- Validation: `validateDiversity()` compares diversity estimates with
  wide heuristic plausibility ranges per pathogen, not with literature
  values.
- ViralBottleneck bridge:
  [`asViralBottleneckInput()`](../reference/WithinHostExperiment-deprecated.md)
  exports standardised data for the ViralBottleneck package (Zheng et
  al. 2025).
- Interoperability: `as(whe, "VRanges")`,
  `as(vr, "WithinHostExperiment")`, and `as(whe, "data.frame")` for
  seamless integration.
- Batch operations: methods for the S4Vectors
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  and
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  generics merge experiments together with their QC logs and filters.
- Publication-quality visualisation:
  [`plotFrequencySpectrum()`](../reference/plotFrequencySpectrum.md),
  [`plotPairScatter()`](../reference/plotPairScatter.md),
  [`plotQCDashboard()`](../reference/plotQCDashboard.md), and
  [`plotFrequencyTrajectory()`](../reference/plotFrequencyTrajectory.md)
  with a colour-blind-safe palette (Wong 2011).
- SARS-CoV-2 case study in the vignette, with the same workflow run on
  synthetic examples for influenza A, HIV-1 and M. tuberculosis.
