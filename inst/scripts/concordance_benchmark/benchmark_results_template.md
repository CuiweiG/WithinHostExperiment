# Replicate concordance against a sampling model: benchmark results

`inst/scripts/write_benchmark_notes.R` writes this file from the tables
in `benchmark_values/` beside it, which seven scripts record:
`benchmark_concordance.R` and `benchmark_dependence.R` (simulation),
`analyse_replicate_data.R` and `analyse_seqc2_data.R` (measured data),
`measure_scaling.R` (cost), and `check_against_rmutil.R` and
`check_against_deepsnv.R` (reference implementations). Section 12 says
how to repeat the runs.

Three criteria are compared throughout. All three judge one statistic,
the absolute difference between the frequencies of a call in two
technical replicates:

- a **fixed tolerance** of two or of five percentage points, which is an
  empirical rule (five points is the package's default, two points the
  threshold of README Figure 1);
- a **binomial test** at the two read depths, the simplest sampling
  model;
- a **beta-binomial test**, the next simplest: each library carries a
  frequency of its own, with variance ρ p (1 − p) around the sample's
  frequency p, and ρ is the **overdispersion**.

The two tests are `calcReplicateConcordance()` as a user calls it, and
`estimateOverdispersion()` supplies ρ wherever it is estimated. A test
that prints p-values is judged first on whether they mean what they say,
so calibration comes before any comparison of power.

## Summary

What the results support:

1. **The beta-binomial test holds its level.** Given the overdispersion
   the replicates were drawn with, it rejected at most {{a.bb05.max}} of
   concordant pairs at a nominal 5% in any cell of a grid of depth and
   frequency (section 1); with the overdispersion estimated from each
   data set it rejected {{b.clean.null05}}, and {{b.dirty.null05}} when
   15% of the pairs in the data were discordant (section 2). It is
   conservative at a depth of 100 and near the detection limit. On the
   genuine minor variants of the SEQC2 libraries, with the
   overdispersion of other laboratories, it flagged {{sq.oth.pct}}:
   {{sq.low.pct}} where the variant is expected at 0.5% or below, near
   the lowest frequency the assay calls, and {{sq.high.pct}} above. With
   a floor of 0.5% given as the detection limit it flagged
   {{sq.floor.oth.pct}} (section 7).
2. **The binomial test does not hold its level once libraries add spread
   of their own.** At an overdispersion of 0.003 it rejected
   {{a.bin05.depth100}} of concordant pairs at depth 100 and
   {{a.bin05.depth10000}} at depth 10,000. Of the dilution markers,
   which are genuine, it flagged {{r.bin.pct}}; of the genuine minor
   variants of the SEQC2 libraries, whose overdispersion is small, it
   flagged {{sq.bin.pct}} at p ≤ 0.05 where the beta-binomial test
   flagged {{sq.oth.pct}} (section 7).
3. **A fixed tolerance has no level to hold.** Two points flagged
   {{a.fixed2.range}} of concordant simulated pairs, depending on depth
   and frequency, and five points {{a.fixed5.range}}. Of the genuine
   dilution markers two points flagged {{r.fixed2.pct}}, five points
   {{r.fixed5.pct}}, and the beta-binomial test {{r.bb.pct1}} at
   p ≤ 0.05 and none after adjustment across sites. On the SEQC2
   libraries, where most frequencies lie below 2%, two points flagged
   {{sq.tol2.n}} of the genuine site-pairs of one condition and five
   points {{sq.tol5.n}}; of the site-pairs of two dilutions, which
   differ about five-fold, they flagged {{sq.un.tol2.pct}} and
   {{sq.un.tol5.pct}}, where the beta-binomial test flagged
   {{sq.un.oth.pct}} (section 7).
4. **The overdispersion can be estimated from replicate pairs, provided
   discordant pairs are set aside.** With 15% of pairs discordant the
   robust estimate was {{b.dirty.ratio}} times the truth; the plain
   likelihood estimate was {{b.dirty.lik}} times too large. The SEQC2
   libraries do not try this: the robust estimate set no pair aside
   there, and from all calls of a level, which mix classes of variant
   that differ in overdispersion, it was {{sq.robust.level.ratio}} times
   the estimate from the level's genuine minor variants (section 7).
5. **Given the same overdispersion, the two-sample test of deepSNV
   reaches nearly the same decisions.** Without the detection limit, at
   0.05 the two decided alike on
   {{d.markers.same}} of {{d.markers.n}} dilution markers and
   {{d.calls.same}} of {{d.calls.n}} calls of Bendall *et al.* deepSNV's
   own model, in which the overdispersion rises with the frequency, fits
   the markers less well, and with it deepSNV flagged
   {{d.loo.theirs}} of those genuine markers where this test flagged
   {{d.loo.ours}} (section 9).
6. **With three replicates, or with the sites of a library correlated,
   the test still holds its level.** With three replicates it rejected
   {{dep.three.05}} of concordant sites at a nominal 5%. With sites that
   share a library, at correlations of {{dep.shared.corr}}, it rejected
   {{dep.shared.null}}, and the false discovery rate of the adjustment at
   5% ranged from {{dep.shared.fdr}}, though the false discovery
   proportion varied more from one data set to the next as the
   correlation rose. Both simulations gave the test the overdispersion
   the data were drawn with (section 10).

What they do not support, and the limits found:

7. **The interval of the estimate is too narrow.** The nominal 95%
   interval covered the truth in {{b.all.cover}} of data sets
   (section 3). A profile likelihood did worse once the samples differed
   in overdispersion or the sites of a library were correlated, and
   bias-corrected percentiles did no better overall (section 10).
8. **One overdispersion for all samples is a poor model where template
   number varies.** In the SARS-CoV-2 dilution series the overdispersion
   of the markers rose {{r.rho.fold}}-fold between Ct 23.6 and Ct 28. In
   simulation, with the samples' own overdispersions spread a
   hundredfold, the test with one estimated value rejected
   {{b.vary.high}} of the concordant pairs of the most dispersed third
   of samples and {{b.vary.low}} of the least (section 4).
9. **Within a narrow band of frequency the test ranks calls no better
   than the raw difference does**, and between 5% and 10% slightly
   worse. Its gain in discrimination comes from setting calls of
   different frequency and depth on one scale (section 5).
10. **The test cannot tell a genuine call that one replicate missed
    from an artefact.** Read as a count below the detection limit, a
    silent replicate rarely contradicts its partner, so nearly all such
    calls pass; in the SARS-CoV-2 dilution series {{r.sup.one.pct}} of
    them were reproducible. The intersection rule therefore stays the
    default (sections 6 and 7).
11. **How many of the {{n.out2}} calls of Bendall *et al.* that differ
    by more than two points are sampling noise cannot be read from the
    {{n.calls}} calls alone.** The answer runs from
    {{n.pass53.binomial}} to {{n.pass53.likelihood}} of {{n.out2}} with
    the overdispersion assumed (section 8).
12. **The check planned on transmission pairs is uninformative.** Too
    few variants are shared for any replicate rule to be told from
    another (section 8).

## 1. Calibration with the overdispersion known

Do concordant replicates get flagged at the stated rate? In each cell of
a grid of read depth (100 to 10,000) and frequency (1% to 50%),
{{a.per_cell}} pairs of replicates that share one frequency were drawn,
with and without overdispersion, under three ways in which a call set
comes about: no detection limit; a limit of {{run.sim.limit}} that both
replicates must reach; and the same limit when one replicate reaching it
is enough, the other then being known only to lie below it. The test was
given the overdispersion the pairs were drawn with. A rate of 5%
estimated from {{a.per_cell}} pairs has a standard error of {{a.se05}}
points.

**Beta-binomial test on replicates with an overdispersion of 0.003.**
Each cell gives the percentage of concordant pairs rejected at nominal
levels of 1%, 5% and 10%, in that order.

No detection limit:

{{table:a.bb.none}}

Limit of {{run.sim.limit}}, both replicates report:

{{table:a.bb.both}}

Limit of {{run.sim.limit}}, at least one replicate reports:

{{table:a.bb.either}}

Over the three designs the largest rejection rate at a nominal 5% was
{{a.bb05.max}} ({{a.bb05.max_se}} standard errors above 5%, the largest
of {{a.bb.cells}} cells), at 1% {{a.bb01.max}} and at 10%
{{a.bb10.max}}. At frequencies of 5% or more and depths of 300 or more
the rate at 5% was {{a.bb05.none.core}} without a limit,
{{a.bb05.both.core}} when both replicates must report and
{{a.bb05.either.core}} when one is enough. Elsewhere the test is
conservative: at a depth of 100 few outcomes are possible, and at
frequencies at or below the limit the pairs that are kept were selected
for being alike, which the conditioning allows for at the cost of
power. In the tail, on which a false discovery rate depends, the share
of p-values at or below 0.001 was {{a.tail.001}} over the three designs,
and at or below 0.0001 it was {{a.tail.0001}}.

**Binomial replicates.** With no overdispersion the two tests are one
test, and it rejected {{a.bin0.01}} at 1%, {{a.bin0.05}} at 5% and
{{a.bin0.10}} at 10% over the same grid and designs.

**Unequal depths.** With depths of {{a.unequal.depths}} the
beta-binomial test rejected {{a.unequal.bb05}} of overdispersed pairs at
5%, and the binomial test {{a.unequal.bin0}} of binomial ones.

**The binomial test on the overdispersed replicates**, percentage
rejected at a nominal 5%, no detection limit:

{{table:a.bin.none}}

It rejects {{a.bin05.depth100}} of concordant pairs at depth 100,
{{a.bin05.depth1000}} at 1,000 and {{a.bin05.depth10000}} at 10,000. The
deeper the sequencing, the more of the spread between libraries the
binomial model takes for disagreement.

**The fixed tolerances on the same replicates**, percentage of
concordant pairs flagged, no detection limit. Two points:

{{table:a.fixed2.none}}

Five points:

{{table:a.fixed5.none}}

A tolerance of two points flags {{a.fixed2.p50}} of concordant pairs at
a frequency of 50% and {{a.fixed2.p01}} at 1%; five points flags
{{a.fixed5.p50}} at 50%. The tolerance is strictest exactly where a
frequency is least well determined. Two points is too strict even for
binomial replicates at low depth ({{a.fixed2.binomial}} flagged over the
grid), and becomes harmless for them only at depths of 3,000 or more
({{a.fixed2.binomial.deep}}).

{{a.unfilled}} of the {{a.cells}} cells of the whole grid could not be
filled, because almost no pair there reaches the limit:
{{a.unfilled.what}}. They are left out of the ranges above, and none of
them is among the cells tabulated.

![Calibration over depth and frequency](figures/sim_calibration.png)

*Figure 1. Concordant pairs flagged by each criterion, by read depth and
frequency. Replicates drawn with an overdispersion of 0.003. **a**, no
detection limit; **b**, a limit of 2% that both replicates must reach.
{{a.per_cell}} pairs per cell.*

![Distribution of p-values](figures/sim_pvalues.png)

*Figure 2. Share of concordant pairs with a p-value at or below each
nominal level, pooled over the grid, on logarithmic axes. A calibrated
test lies on the dashed diagonal, a conservative one below it.*

## 2. Calibration with the overdispersion estimated

The default rule estimates the overdispersion from the object it is
applied to, so the test was also run that way. For each scenario
{{b.datasets}} data sets were drawn, each of about {{b.pairs}} pairs in
60 samples, with depths spread log-normally around 1,500 (200 to
10,000) and frequencies log-uniformly from 1% to 50%. The robust
estimate was computed from each data set and the test run with it, as
`ConcordanceRule(method = "betabinom")` does.

Without discordant pairs:

{{table:b.clean}}

The test with the estimated overdispersion rejected {{b.clean.null05}}
of concordant pairs at 5%, {{b.clean.null01}} at 1% and
{{b.clean.null10}} at 10%. Over every scenario with one overdispersion
for all samples, with and without discordant pairs, the rate at 5% was
{{b.all.null05}}; the largest came where the estimate was lowest
({{b.all.null05.max_at}}; median estimate {{b.all.null05.max_ratio}}
times the truth).

**By depth and frequency.** The percentage of concordant pairs rejected
at a nominal 5%, overdispersion 0.003 estimated from each data set, in
bands of the pair's depth (harmonic mean of the two replicates) and
frequency. A cell with fewer than {{b.grid.min}} pairs is shown as
"--"; the others hold {{b.grid.tested}} pairs, so a rate of 5% has a
standard error of up to {{b.grid.se}} points.

No detection limit:

{{table:b.grid.none}}

Limit of {{run.sim.limit}}, both replicates report:

{{table:b.grid.both}}

Limit of {{run.sim.limit}}, at least one replicate reports:

{{table:b.grid.either}}

Over the {{b.grid.cells}} cells shown the rate was {{b.grid.range}}. The
data sets were not built to span depth, and most of their pairs lie
between 1,000 and 2,200 reads; the grid of section 1 is the one that
varies depth.

![Calibration with the overdispersion estimated](figures/sim_calibration_estimated.png)

*Figure 3. Concordant pairs rejected at a nominal 5% when the
overdispersion (0.003) is estimated from the data set itself, by depth
and frequency of the pair. Top, no discordant pairs; bottom, 15% of the
pairs unrelated. Cells with fewer than 200 pairs are left grey.*

**The three criteria on the same concordant pairs.** What each flags of
the concordant pairs of these data sets, whose depths and frequencies
are mixed as a study's would be:

{{table:b.null}}

With no overdispersion at all a two-point tolerance already flags
{{b.fixed2.null.0}} of concordant pairs. At an overdispersion of 0.003
it flags {{b.fixed2.null.003}}, a five-point tolerance
{{b.fixed5.null.003}} and the binomial test {{b.bin.null.003}}.

## 3. The estimate of the overdispersion

**Bias.** Without discordant pairs the median of the robust estimate was
{{b.clean.ratio.none}} times the truth with no detection limit,
{{b.clean.ratio.both}} when both replicates must report and
{{b.clean.ratio.either}} when one is enough (table above). The estimate
is somewhat low without a limit, most at the largest overdispersion.
For binomial replicates, whose overdispersion is 0, nine estimates in
ten were at most {{b.zero.q90}}.

**Discordant pairs.** In further scenarios {{b.dirty.share}} of the
pairs were discordant: either two unrelated frequencies, or one
replicate at 2.5 times the frequency of the other. The plain likelihood
estimate reads such pairs as dispersion; the robust estimate sets a
share of pairs aside.

{{table:b.dirty}}

The robust estimate was {{b.dirty.ratio}} times the truth and set aside
{{b.dirty.setaside}} of the pairs, where {{b.dirty.share}} were
discordant. The likelihood estimate was {{b.dirty.lik}} times too
large, and its interval covered the truth in {{b.dirty.lik.cover}} of
data sets. A test given the inflated value finds nothing discordant,
which is why the robust estimate is the default. The robust estimate was
furthest off in two scenarios: {{b.dirty.low}} and {{b.dirty.high}}.

**Coverage.** The interval is a percentile interval from resampling
samples (200 resamples here). Its nominal 95% covered the truth in
{{b.clean.cover}} of data sets without discordant pairs
({{b.clean.cover.none}} with no limit, {{b.clean.cover.limit}} with one)
and in {{b.dirty.cover}} with them. It is too narrow, most where the
estimate is biased, and should be read as a lower bound on the
uncertainty. Section 10 compares it with two other intervals: a profile
likelihood did worse once the samples differed in overdispersion or the
sites of a library were correlated, and bias-corrected percentiles did
no better overall.

**Time.** Estimating by both methods with 200 resamples took a median of
{{b.seconds.none}} seconds per data set of about {{b.pairs}} pairs
without a detection limit and {{b.seconds.limit}} seconds with one, on
one core.

![The overdispersion estimated from the data](figures/sim_estimate.png)

*Figure 4. **a**, the estimate over the truth: median, with the range
from the 10th to the 90th percentile of data sets; filled, robust; open,
likelihood. **b**, share of data sets whose 95% interval (robust) holds
the truth, with 95% Wilson intervals. **c**, concordant pairs rejected at
a nominal 5% by the test given the robust estimate, with 95% Wilson
intervals.*

**Decisions.** With discordant pairs in the data a rule can be scored on
its flags. Each cell gives the share of a rule's flags that fell on
concordant pairs, then the share of the discordant pairs it flagged; the
two tests decide at a false discovery rate of 5%.

{{table:b.decide}}

Of the beta-binomial test's flags {{b.dirty.fdp.bb}} fell on concordant
pairs, of the binomial test's {{b.dirty.fdp.bin}}, of the two-point
tolerance's {{b.dirty.fdp.fixed2}} and of the five-point tolerance's
{{b.dirty.fdp.fixed5}}. The price is in the second number: the
beta-binomial test flagged {{b.dirty.power.bb}} of the discordant pairs,
the binomial test {{b.dirty.power.bin}} and the two tolerances
{{b.dirty.power.fixed2}} and {{b.dirty.power.fixed5}}. The simpler
criteria catch more discordant pairs because they flag more of
everything.

## 4. The overdispersion misjudged, or different between samples

**Misjudged.** Concordant pairs, and pairs whose second replicate has
1.6 times the frequency of the first, were tested with an overdispersion
that was a multiple of the true 0.003 ({{e.per_cell}} pairs per cell).
Percentage of concordant pairs rejected at a nominal 5%:

{{table:e.null}}

Percentage of the pairs 1.6-fold apart rejected:

{{table:e.shifted}}

An overdispersion half the true one rejects {{e.null.f05}} of concordant
pairs and a quarter {{e.null.f025}}; twice the true one rejects
{{e.null.f2}} and gives up power ({{e.shift.f2}} of the shifted pairs
against {{e.shift.f1}}). The error is not symmetric in its cost: too
small a value flags genuine calls, too large a value misses discordant
ones.

![Sensitivity to the overdispersion](figures/sim_sensitivity.png)

*Figure 5. **a**, concordant pairs and **b**, pairs 1.6-fold apart
rejected at a nominal 5%, against the overdispersion the test was given
as a multiple of the true one.*

**Different between samples.** Two scenarios gave every sample an
overdispersion of its own, log-uniform over a {{b.vary.spread}}-fold
range centred on 0.003, as differences in template number would. The
one estimated value then stood at a median of {{b.vary.ratio.none}}
times the centre without a limit and {{b.vary.ratio.both}} with one, and
the test rejected {{b.vary.null05.none}} and {{b.vary.null05.both}} of
concordant pairs at 5%. The excess sits where the model is most wrong:
by thirds of the samples' own overdispersion, the rate was
{{b.vary.low}} in the lowest third, {{b.vary.middle}} in the middle and
{{b.vary.high}} in the highest. A common value over-flags the samples
with fewest templates and under-flags the rest. A value for each
replicate group, which the functions accept, is the remedy where a
covariate such as viral load is at hand; none is estimated per sample
here, because a sample rarely has enough pairs of its own.

## 5. Discrimination between genuine variants and artefacts

{{c.pairs}} pairs were simulated at depths from 100 to 10,000, with an
overdispersion of 0.003 and a detection limit of {{run.sim.limit}}:
genuine variants at one frequency in both libraries
({{c.genuine}} kept), artefacts present in one library and at the
sequencing error rate in the other, and artefacts at unrelated
frequencies in the two libraries ({{c.artefacts}} artefacts kept). A
pair was kept when at least one replicate reached the limit, so
{{c.one.genuine}} of the genuine variants, {{c.one.one_library}} of the
one-library artefacts and {{c.one.unrelated}} of the unrelated ones were
reported by one replicate only. Each criterion ranks the pairs, and the
ranking is scored by the artefacts flagged when a given share of genuine
variants is.

{{table:c.overall}}

Ranked by the beta-binomial p-value, {{c.at05.betabinom}} of artefacts
are flagged when 5% of genuine variants are, against
{{c.at05.fixed_zero}} for the raw difference with a silent replicate
read as 0, {{c.at05.binomial}} for the binomial p-value and
{{c.at05.fixed_fail}} when a silent replicate fails outright. Failing
every call that one replicate did not report flags
{{c.one.genuine}} of genuine variants before any difference is looked
at, which is why the two rankings that do so start low and catch up
only beyond that point; not comparing such calls at all is worst
(area {{c.auc.fixed_skip}}).

The picture changes within a band of frequency, where depth is the only
thing left for a model to add. Artefacts flagged when 5% of genuine
variants are, by the higher of the pair's two frequencies:

{{table:c.freq}}

Between 2% and 5% the beta-binomial ranking ({{c.band2.betabinom}}) is
level with the raw difference ({{c.band2.fixed_zero}}); between 5% and
10% it is behind it ({{c.band5.betabinom}} against
{{c.band5.fixed_zero}}); above 10% it is a little ahead
({{c.band10.betabinom}} against {{c.band10.fixed_zero}}, and
{{c.band25.betabinom}} against {{c.band25.fixed_zero}} above 25%). The
overall gain is the gain of putting calls of different frequency on one
scale, which a single tolerance cannot do. By depth the beta-binomial
ranking leads throughout:

{{table:c.depth}}

By kind of artefact, and by the error rate of the clean library:

{{table:c.kind}}

{{table:c.error}}

An artefact confined to one library is nearly always reported by one
replicate only, so the intersection catches it and a difference does
not need to: rankings in which a silent replicate fails reach
{{c.kind.one.betabinom_fail}} and {{c.kind.one.fixed_fail}} there only
because failing {{c.one.genuine}} of the genuine variants costs more
than the 5% allowed. The error rate of the clean library hardly
matters (area of the beta-binomial ranking {{c.error.auc}}).

**The rules as they would be set.** What each rule flags at its usual
setting:

{{table:c.op}}

The package's default with the model, the beta-binomial test at a false
discovery rate of 5% with the intersection kept, flags
{{c.op.bbfail.genuine}} of genuine variants, {{c.op.bbfail.one}} of
one-library artefacts and {{c.op.bbfail.unrel}} of unrelated ones. The
five-point tolerance with the intersection flags
{{c.op.fixed5.genuine}}, {{c.op.fixed5.one}} and
{{c.op.fixed5.unrel}}: more genuine variants lost, the same one-library
artefacts caught, and more of the unrelated ones caught. The two-point
tolerance flags {{c.op.fixed2.genuine}} of genuine variants. Without the
intersection the test flags {{c.op.bb.genuine}} of genuine variants and
{{c.op.bb.one}} of one-library artefacts, which is the trade the next
section is about.

![Discrimination](figures/sim_roc.png)

*Figure 6. **a**, artefacts flagged against genuine variants flagged as
each ranking's threshold moves. **b**, **c**, artefacts flagged when 5%
of genuine variants are, by frequency and by depth.*

## 6. Calls reported by one replicate

A caller with a reporting limit leaves a call it made in one replicate
and not in the other. The second replicate was not measured at 0; it was
measured below the limit. Genuine variants were simulated at one
frequency in both libraries with a limit of {{run.sim.limit}} and an
overdispersion of 0.003 ({{d.per_cell}} kept pairs per cell).

{{table:d.flags}}

At a true frequency equal to the limit {{d.share.p2}} of genuine
variants are reported by one replicate only, and {{d.share.p3}} at one
and a half times the limit. What a rule does with them:

- the intersection rule fails all of them;
- read as a count of 0, the silent replicate fails {{d.zero2.low}} at a
  two-point tolerance and {{d.zeromodel.low}} under the model, since a
  count of 0 in thousands of reads contradicts any reported frequency;
- read as a count below the limit, it fails {{d.cens.low}} at
  frequencies up to the limit, whether the silent replicate's depth is
  on record or has to be taken from the sample's other calls.

The same reading matters for the estimate of the overdispersion.
{{d.est.datasets}} data sets per overdispersion, in which
{{d.est.one_only}} of pairs had a silent replicate; median estimate
over the truth:

{{table:d.est}}

Reading the silent replicate as a count below the limit, or dropping
such pairs and modelling the selection that this implies, leaves the
estimate unbiased ({{d.est.censored}} and {{d.est.dropped_modelled}}
times the truth). Dropping them and ignoring the selection biases it
down ({{d.est.dropped_ignored}}), because the pairs kept were selected
for being alike. Reading them as 0 inflates it
{{d.est.as_zero}} times.

So the censored reading is the statistically correct one, and it is
what the functions do when `requireBothDetected = FALSE` and a
`detectionLimit` is given. Whether it is the right rule is a different
question, which simulation of genuine variants cannot answer and the
next section does.

![Calls reported by one replicate](figures/sim_silent.png)

*Figure 7. **a**, share of genuine variants reported by one replicate
only, against their frequency; the dashed line is the detection limit.
**b**, share of those flagged under each reading of the silent
replicate; solid, depth about 1,000; dashed, about 3,000. **c**, the
overdispersion estimated under each reading, over the truth.*

## 7. Measured data with known truth: dilution series

Two dilution series carry variants whose truth is known: mixtures of
SARS-CoV-2 sequenced as amplicons of RNA, and human DNA captured by a
cancer panel.

### SARS-CoV-2 dilution controls

Farjo *et al.* (2024) spiked one SARS-CoV-2 sample, of the Alpha
lineage, into another at nominal proportions of 50%, 10%, 5%, 2% and 1%
and at three template levels (Ct 23.6, 26 and 28), and sequenced each of
the fifteen mixtures twice. Sixteen substitutions mark the spiked-in
sample. They are genuine, and in a mixture they share one frequency in
both replicates, so every flag on them is a false one. The iVar tables
hold every call at or above {{r.limit}} in each replicate separately
({{r.rows}} rows, {{r.sites}} substitution sites, median depth
{{r.depth}}), and so include calls that one replicate made alone. Of
{{r.comparisons}} marker comparisons, both replicates reported
{{r.both}} and one replicate {{r.one}}.

**Markers reported by both replicates.**

{{table:r.markers}}

The beta-binomial test of a mixture used an overdispersion estimated
from the markers of the *other* mixtures of its template level, so that
no marker was judged by a value fitted to it; fitting to the same
markers changes little ({{r.bbin.n}} flagged instead of {{r.bb.n}}).
At p ≤ 0.05 it flagged {{r.bb.pct1}} ({{r.bb.ci}}), which is what a
level of 5% asks for, and none at a false discovery rate of 5%. The
binomial test flagged {{r.bin.pct}}: the markers' median squared
standardised difference under binomial sampling was {{r.z2}}, where 1
is expected. The two-point tolerance flagged {{r.fixed2.pct}} and rose
with the cycle threshold ({{r.fixed2.byct}} at Ct 23.6, 26 and 28); the
five-point tolerance flagged {{r.fixed5.pct}} ({{r.fixed5.byct}}).

**The overdispersion and template number.**

{{table:r.rho}}

The overdispersion of the markers rose {{r.rho.fold}}-fold from Ct 23.6
to Ct 28, about {{n.ct.fold}}-fold for each cycle, as fewer template
molecules would have it. The last column is the robust estimate from
all the calls of a template level below 90%, markers and others alike,
which is what a user without known markers would obtain: it was
{{r.self.ratio}} times the markers' value, of the right size and
somewhat low.

**Markers reported by one replicate.** The intersection rule fails all
{{r.one.rule}}, although every one is genuine. Tested against the
limit, the binomial test flags {{r.one.bin}} of them and the
beta-binomial test {{r.one.bb}}.

**Calls that are not markers.** Their truth is not known. As evidence
that no test of the mixture used, a call is taken as supported when at
least two of the eight libraries of the other four mixtures of its
template level report the same variant. Of {{r.other}} such calls below
90%, both replicates reported {{r.other.both}} and one replicate
{{r.other.one}}. The tests were run with the detection limit, a silent
replicate read as a count below it, the overdispersion of the template
level's markers, and decisions at a false discovery rate of 5%.

{{table:r.support}}

Of the calls both replicates reported, {{r.sup.both.pct}} were
supported; of those one replicate reported, {{r.sup.one.pct}}
(difference {{r.sup.diff}}, the interval from resampling sites). That is
the case for the intersection rule, and no p-value replaces it: the
beta-binomial test passed {{r.sup.onepass.n}} of the {{r.other.one}}
one-replicate calls, of which {{r.sup.onepass.yes}} were supported.
Among the calls of both replicates, a tolerance does not separate
supported from unsupported calls: those beyond five points were
supported as often as those within (difference {{r.sup.diff5}}). The
beta-binomial test flagged {{r.sup.bbflag.n}} of them, too few to say
anything, and the binomial test flagged {{r.sup.binflag.n}}, of which
{{r.sup.binflag.yes}} were supported.

**Agreement is not accuracy.** Within a mixture all markers have one
true frequency, yet they differed more from one another within a
library (median coefficient of variation {{r.cv.markers}}) than each
did between the two replicates ({{r.cv.replicates}}), and a marker's
deviation from its mixture's median was correlated between the
replicates ({{r.cor}}). Part of the error of a frequency is specific to
the site and shared by both libraries, and no comparison of replicates
can see it.

![Dilution controls](figures/real_dilution.png)

*Figure 8. **a**, frequencies of the markers in the two replicates;
dashed, two points either side of equality. **b**, markers flagged by
each criterion, with 95% Wilson intervals; dashed, 5%. **c**,
overdispersion of the markers by template level, with 95% intervals
from resampling mixtures.*

These are one dilution series from one laboratory, with three template
levels and {{r.both}} comparisons. They show the size of the effect for
one protocol; they do not make the overdispersion of another.

### Human DNA: the SEQC2 liquid-biopsy study

The SEQC2 Oncopanel Sequencing Working Group (Deveson *et al.* 2021)
mixed a reference sample of DNA pooled from ten cancer cell lines
(Sample A) into DNA of a cell line from a normal individual (Sample B)
at 20% and at 4%, fragmented the mixtures, and had twelve laboratories
sequence them with five assays; Gong *et al.* (2022) describe the
deposited data. One assay is analysed here: the Roche AVENIO ctDNA
Expanded Kit, a capture panel with molecular identifiers, which three
of the laboratories ran and which the deposit names ROC2. Each made four
libraries of each of six combinations of sample and input, called levels
below: Sample B alone (Bf 25), the 20% dilution (Df 25) and the 4%
dilution (Ef 25) from 25 ng of DNA; the 4% dilution from 10 ng (Ef 10);
the 4% dilution with a synthetic spike-in control from 50 ng (EfIS 50);
and the 4% dilution suspended in synthetic plasma and extracted from it,
from 25 ng (Ep 25). A level at one laboratory is called a condition, so
there are {{sq.vcfs}} libraries of {{sq.conditions}} conditions. Every
one of the {{sq.calls}} calls passed the assay's filters and carries its
alternative and total depth; the calls reach down to {{sq.lowest}}, and
the files give no limit below which the assay does not call. The median
total depth of the calls is {{sq.depth}} by level and {{sq.depth.25}}
at 25 ng, near the depth in unique fragments that Deveson *et al.* give
for this assay at that input, about 4,700, so the counts are taken to
be of molecules, duplicates removed. Each call carries a second,
smaller pair of depths as well, of high-confidence reads by the files'
own description, with medians of {{sq.depth2}} by level; it is not used
here. {{sq.off.sites}} of the {{sq.sites}} sites called lie outside the
target regions that the deposit gives ({{sq.off.calls}} calls) and are
kept: {{sq.off.b}} is among the sites that every Sample B library
calls, and the others are of unknown status.

The truth comes from a second deposit: the variants of Sample A with
their frequencies, and the regions in which it has none (Jones *et al.*
2021). Of the {{sq.kp.snv}} substitutions among the {{sq.kp}} known
positives inside the assay's target regions, {{sq.kp.shared}} are
called in every Sample B library and so lie in both samples; none of
the other {{sq.kp.aonly}} is called in any. Those {{sq.kp.aonly}} are
minor variants of every library of the diluted samples, whether it
calls them or not. Over a sample's calls of them, the median of the
frequency called over the frequency in Sample A is {{sq.ratio.df}} in
the 20% dilution and {{sq.ratio.e}} in the 4% dilutions, one median for
each sample whatever its input; a variant's frequency in Sample A times
the median of its sample is called its expected frequency below. The list
places {{sq.kp.class2}} of them in the second of its two classes, and
{{sq.kp.adjacent}} lie next to another of them and may be one event
with it.

These variants serve twice. Two libraries of one condition hold a
genuine variant at one frequency, so every flag on such a pair is a
false one; a library of the 20% dilution and one of the 4% dilution hold
it at frequencies that differ about five-fold, so every flag on such a
pair is right. Sample B's own variants are a third set: the
{{sq.kp.shared}} it shares with Sample A and {{sq.out.bonly}} further
sites that every Sample B library calls are held at one frequency by
the libraries of a condition too, near one half or near fixation. One
site in one pair of libraries is called a site-pair, and the counts
below are of site-pairs unless they are said to be of sites or of pairs
of libraries.

**Pairs of one condition.** The four libraries of a condition are
tested as two disjoint pairs, as replicates are elsewhere in this
benchmark, and as one group of four. Of the genuine site-pairs, both
libraries called {{sq.pairs.both}}, at {{sq.sites.tested}} sites in
{{sq.groups}} pairs of libraries, and one library {{sq.pairs.one}}.
The overdispersion for the pairs of a condition is estimated from the
genuine variants of the *other* two laboratories at the same level, so
that no library is judged by a value fitted to it. Of the site-pairs
that both libraries called, each criterion flagged:

{{table:sq.rates}}

With the overdispersion of the other laboratories the test flagged
{{sq.oth.pct}} of the genuine site-pairs at p ≤ 0.05, and
{{sq.oth.p01}} and {{sq.oth.p10}} at p ≤ 0.01 and 0.10. The binomial
test flagged {{sq.bin.pct}} ({{sq.bin.p01}} and {{sq.bin.p10}}). The
share of the beta-binomial test lies near the nominal one, but not
evenly. By the expected frequency of the variant, the tests flagged:

{{table:sq.bands}}

Rates are given where at least 50 site-pairs bear them. Where the
variant is expected at 0.5% or below, the beta-binomial test flagged
{{sq.low.pct}} of {{sq.low.n}} site-pairs ({{sq.low.ci}}) and above
0.5% {{sq.high.pct}} of {{sq.high.n}} ({{sq.high.ci}}); the intervals
are from {{sq.resamples}} resamples of the sites and of the pairs of
libraries at once. Near the lowest frequency the assay calls, the
site-pairs that both libraries called are those in which both read
high, and such pairs agree more closely than two samples of one
frequency do, so the test is conservative there. The same selection
lowers the overdispersion estimated from them, as the table of the
overdispersion below shows, and that may be why the test flagged more
than 5% further up, though the interval reaches the nominal level:
above 0.5% it flagged {{sq.high.df}} of the site-pairs of the 20%
dilution, few of whose variants lie near that limit, and
{{sq.high.e}} of those of the 4% dilutions by level. With every call
below 0.5% dropped and 0.5% given to the estimate and to the test as
the detection limit, so that both allow for the selection, the test
flagged {{sq.floor.oth.pct}} of the {{sq.floor.pairs}} site-pairs left
({{sq.floor.ci}}), {{sq.floor.band.range}} by expected frequency and
{{sq.floor.level.range}} by level, and the binomial test
{{sq.floor.bin.pct}}.

Neither test flagged a genuine site-pair at a false discovery rate of
5%. The adjustment is the package's, across every site-pair tested in
the object: {{sq.family}} here, of every class of site and of all
{{sq.family.groups}} pairs of libraries, Sample B's among them. Adjusted
within the {{sq.pairs.both}} genuine site-pairs alone, the binomial
test flagged {{sq.within.bin}} and the beta-binomial test
{{sq.within.oth}}; adjusted within each pair of libraries,
{{sq.within.group.bin}} and {{sq.within.group.oth}}. These libraries
add too little to binomial sampling for the excess of the binomial
test to outlast an adjustment over thousands of tests.

The site-pairs are not independent, since {{sq.sites.tested}} sites and
{{sq.groups}} pairs of libraries give all of them, but the flags
gathered little. They fell on {{sq.flag.sites}} of the sites, at most
{{sq.flag.max}} on one, and on {{sq.group.range}} of the site-pairs of
a pair of libraries. Over {{sq.resamples}} resamples of the sites the
95% interval of the share flagged was {{sq.ci.sites}}, of the pairs of
libraries {{sq.ci.groups}}, and of both at once {{sq.ci.both}}, against
{{sq.oth.ci}} for the Wilson interval, which takes the site-pairs as
independent; the binomial test's share stays above the nominal level
under the same resampling of both, at {{sq.bin.ci.both}}. Nor does the
share rest on which libraries were paired:
over all six pairs of the four libraries of a condition the test
flagged {{sq.six.oth.pct}} of {{sq.six.pairs}} site-pairs, the binomial
test {{sq.six.bin.pct}}; and with the variants of the list's second
class left out it flagged {{sq.class1.pct}} of the {{sq.class1.n}}
site-pairs of the two disjoint pairs. With the four libraries of a
condition as one group, a site's p-value is its smallest pairwise
p-value times the number of pairs tested. Of the {{sq.four.sites}}
cases of a genuine site in a condition that at least two of its
libraries called, the test flagged {{sq.four.oth.pct}} and the binomial
test {{sq.four.bin.pct}}; at a false discovery rate of 5% the test
flagged {{sq.four.oth.fdr}} of them and the binomial test
{{sq.four.bin.fdr}}.

The fixed tolerances flagged {{sq.tol2.n}} and {{sq.tol5.n}} of the
genuine site-pairs, which says nothing for them: in {{sq.below2.pct}}
of the site-pairs both frequencies lie below 2%, and in
{{sq.below5.pct}} below 5%, where a tolerance of that size flags
nothing whatever the libraries hold.

**Sample B's own variants.** The {{sq.b.sites}} sites that every Sample
B library calls are held at one frequency by the two libraries of every
pair, and in the {{sq.groups}} pairs of libraries of the diluted samples
both libraries called {{sq.b.pairs}} such site-pairs. With the
overdispersion of the minor variants at the other laboratories, as
above, the test flagged {{sq.b.oth.pct}} of them ({{sq.b.oth.ci}} over
resamples of the sites and of the pairs of libraries at once) and the
binomial test {{sq.b.bin.pct}}. The excess lies mostly at the sites
whose mean frequency over their libraries is below 80%, which are near
one half: the test flagged {{sq.b.half.oth.pct}} of their
{{sq.b.half.pairs}} site-pairs and {{sq.b.fix.oth.pct}} of the
{{sq.b.fix.pairs}} at the sites near fixation. The overdispersion
estimated from these variants themselves is larger than that of the
minor variants. Over all libraries it was, × 10^-4, {{sq.rho.bhalf}}
for the shared variants near one half, {{sq.rho.bfix}} for those near
fixation and {{sq.rho.bonly}} for the variants of Sample B alone,
against {{sq.rho.diluted}} for the minor variants of the diluted
samples; these four values carry no interval. With the overdispersion
estimated from Sample B's variants at the other two laboratories at the
same level, the test flagged {{sq.b.own.pct}} ({{sq.b.own.ci}}),
{{sq.b.half.own.pct}} near one half and {{sq.b.fix.own.pct}} near
fixation. A value estimated from minor variants is too small for
variants near one half; with a value estimated from their own class the
share came nearer the nominal level, which its interval reaches. The
{{sq.b.bf.groups}} pairs of Sample B's own libraries hold none of those
minor variants, and the overdispersion given to them above is that of
the variants Sample B shares with Sample A, at the other laboratories:
the test flagged {{sq.b.bf.oth.pct}} of their {{sq.b.bf.pairs}}
site-pairs, and {{sq.b.bf.own.pct}} with the value of all of Sample B's
variants there. The tolerance of two points, which flagged {{sq.tol2.n}}
of the genuine minor site-pairs, flagged {{sq.b.tol2.pct}} of Sample B's
{{sq.b.all.pairs}} site-pairs in all {{sq.family.groups}} pairs of
libraries, since the sampling spread of a frequency is widest near one
half, and five points {{sq.b.tol5.pct}}.

**Pairs of two dilutions.** A library of the 20% dilution taken with
the library of the same number of the 4% dilution, both from 25 ng at
one laboratory, gives {{sq.un.pairs}} pairs of libraries whose genuine
variants differ about five-fold. Each pair was tested with the larger
of its two conditions' overdispersions, the value less ready to flag
it. Of {{sq.un.either}} genuine site-pairs, both libraries called
{{sq.un.both}}, at {{sq.un.sites}} sites, with a median ratio of the
two frequencies of {{sq.un.fold}}; the library of the 20% dilution alone
called {{sq.un.first}} and that of the 4% dilution alone
{{sq.un.second}}, and the intersection rule fails those. Of the
site-pairs both called, by the frequency the variant is expected to
have in the 20% dilution, each criterion flagged:

{{table:sq.unlike}}

The test flagged {{sq.un.oth.pct}} of these site-pairs (Wilson interval
{{sq.un.oth.ci}}; {{sq.un.ci.both}} over resamples of the sites and of
the twelve pairs of libraries at once), and the binomial test
{{sq.un.bin.pct}}. The {{sq.un.passed}} that the test passed lie almost
all where the variant is expected below 1% in the 20% dilution, and so
near 0.2% or below in the 4% dilution, where a library calls it only
when it reads high: the test flagged {{sq.un.low.range}} of those
site-pairs and at least 99% of those expected above 1%. At a false
discovery rate of 5% it flagged {{sq.un.oth.fdr.pct}}, but the
adjustment asks little of a family in which most tests are of true
differences, as most of the {{sq.un.family}} tests of these twelve pairs
of libraries are. A difference that stood alone among concordant pairs
would have to pass a far stricter level. At p ≤ {{sq.strict}} × 10^-6,
which is 0.05 over the {{sq.family}} tests of the pairs of one
condition, the test still flagged {{sq.un.strict.pct}} of the
site-pairs: {{sq.un.strict.low}} of those expected at 1% or below in the
20% dilution and {{sq.un.strict.high}} of those expected above.

The tolerance of two points flagged {{sq.un.tol2.pct}} of the
site-pairs of two dilutions and the default of five points
{{sq.un.tol5.pct}}. Two points flagged none expected below 1% and
{{sq.un.tol2.mid}} of those expected between 2% and 5%; five points
flagged none expected below 2% and {{sq.un.tol5.top}} of those expected
above 5%. In {{sq.un.below2.pct}} of the site-pairs both frequencies
lie below 2% and in {{sq.un.below5.pct}} below 5%, and there a
five-fold difference passes a tolerance as surely as no difference
does. With the floor of 0.5% as the limit the test flagged
{{sq.un.floor.oth.pct}} of the {{sq.un.floor.pairs}} site-pairs left.

**The overdispersion and the input.** Overdispersion of the genuine
variants, × 10^-4. The intervals are from {{sq.boot}} resamples of the
six pairs of libraries of a level; the ranges are those of the three
values that the other two laboratories gave for the conditions of a
level, with which the tests above were made:

{{table:sq.rho}}

These libraries add little spread to binomial sampling. With the floor
given as the limit, the estimates imply a variance of a genuine count
of {{sq.varmult}} times the binomial one at each level's median depth,
which also leaves little room for duplicates among the molecules
counted. The 4% dilution had more overdispersion from 10 ng than from
25 ng; the libraries from 50 ng, which carry the spike-in control, gave
an interval that overlaps that of 25 ng. Without the floor the
estimates of the 4% dilutions are lower, for the reason given above.

A user has no list of genuine variants. The robust estimate, which is
meant to set discordant pairs aside, set none aside in any of its fits
here, so it is the likelihood estimate from every call that both
libraries made. From all calls of all libraries it was
{{sq.rho.robust}} × 10^-4, {{sq.robust.ratio}} times the estimate from
the genuine variants of the diluted samples, a ratio that pools levels
and classes of site whose values differ several-fold; from the calls of
each level it was {{sq.robust.level.ratio}} times the level's own. With
the single value the test flagged {{sq.rob.all.pct}} of the genuine
site-pairs, {{sq.rob.all.range}} by level, and with the values by level
{{sq.rob.level.pct}}, {{sq.rob.level.range}} by level.

**Other calls.** The libraries from 50 ng carry a synthetic spike-in
control (Gong *et al.* 2022). The deposit does not list its sites, and
they are taken here to be the {{sq.out.spike}} sites called in at least
{{sq.spike.min}} of those twelve libraries and in at most
{{sq.spike.else}} of the 48 other diluted ones. None of them is called
in any library from another input, and the count would be
{{sq.spike.if}} had any number of the twelve from eight up been asked
for. They are a second set of genuine minor variants there. Their
overdispersion, × 10^-4, was {{sq.spike.rho}} against
{{sq.rho.efis.nofloor}} for Sample A's variants at that input; with the
value of Sample A's variants in the other laboratories, the test flagged
{{sq.spike.pct}} of their {{sq.spike.pairs}} site-pairs.

Of the other sites called outside the known positives,
{{sq.out.neg}} lie inside Sample A's known negatives. Sample A has no
variant there, but Sample B may have one that its libraries do not all
call, so a call at such a site is an error, a variant of Sample B at a
low frequency or, in the libraries from 50 ng, a site of the spike-in
that fell short of the rule above. {{sq.neg.one}} of the sites were
called by one library alone, {{sq.neg.b}} by some of the Sample B
libraries and {{sq.neg.onlyis}} in libraries from 50 ng alone. Those
called by ten libraries or more are:

{{table:sq.negative}}

Two of these sites are adjacent bases and may be one event. Both
libraries called {{sq.neg.both}} of the {{sq.neg.pairs}} site-pairs at
the sites inside the known negatives, {{sq.neg.both.recurrent}} of them
at the sites of the table and all below {{sq.neg.max}}, and neither test
flagged one of them, whichever overdispersion the beta-binomial test was
given. Whatever recurs at one low frequency in library after library, a
variant or an error of the assay, is concordant, and no test of
agreement removes it. The known negatives cover {{sq.neg.share}} of the
target regions, so {{sq.out.unknown}} sites remain of unknown status.
What each criterion keeps, of the site-pairs of one condition that at
least one library called:

{{table:sq.criteria}}

**Libraries as wholes.** Pooled over the genuine sites that both
libraries of a pair called, the ratio of the two libraries' frequencies
ran from {{sq.shift.low}} to {{sq.shift.high}}. Whether one library read
higher than the other at site after site was judged by a sum over those
sites. At each, binomial sampling of one frequency would share the
alternative reads of the two libraries between them in proportion to
their depths; the second library's excess over that share was summed
over the sites and divided by its standard error. The sum lay more than
two standard errors from zero in {{sq.shift.n2}} of the {{sq.groups}}
pairs and more than three in {{sq.shift.n3}} of those, and the mean
square of the {{sq.groups}} sums in standard errors was
{{sq.shift.ms}}, where
binomial sampling gives 1 and the overdispersion estimated for single
sites {{sq.varmult.nofloor}}. If one library of a pair is shifted as a
whole, it is by less than a tenth of a frequency, too little for a test
of one site to see: in the pairs beyond two standard errors the test
flagged {{sq.shift.far}} of the genuine site-pairs, in the others
{{sq.shift.near}}.

![SEQC2](figures/seqc2.png)

*Figure 9. The genuine minor variants of the SEQC2 libraries.
**a**, frequencies in the two libraries of a pair, on logarithmic
axes, for the site-pairs that both libraries called: pairs of one
condition, by level, and pairs of the 20% with the 4% dilution
(crosses), whose first library is that of the 20% dilution. **b**,
site-pairs of one condition flagged at p ≤ 0.05, every one of them
falsely, by the frequency expected in their sample (dashed, 5%); the
beta-binomial test has the overdispersion of the other laboratories,
and the open symbols are the runs with a floor of 0.5% given as the
detection limit, shown where at least 50 site-pairs were left.
**c**, site-pairs of two dilutions flagged, every one of them rightly,
by the fixed tolerances and by the two tests at p ≤ 0.05. **d**,
overdispersion by level, × 10^-4, without a floor and with the floor
given as the limit. The intervals of **b** and **c** are 95% Wilson
intervals, which take the site-pairs as independent; those of **d**
are from resampling the pairs of libraries.*

**What these data do not show.** The calls carry the caller's scores and
strand support, so a library that made no call need not hold a count
below any limit, and the test of calls that one library made alone
cannot be checked here. Every pair is of two libraries that one
laboratory made, and nothing here says how replicates of different
laboratories, days or hands would agree. The pairs of
two dilutions differ five-fold and say nothing of smaller differences,
on which only the simulations bear. The overdispersion given to the
test came from variants known to be genuine, a set that a user lacks,
and the share flagged moved with the set it was estimated from. The
truth is partial: the known positives are the substitutions of one
list, and the known negatives are Sample A's alone. And this is one
assay of human DNA at three laboratories: it shows the test on
libraries with little overdispersion, not the overdispersion of
another protocol. The deposits, their licence and the references are
listed in `inst/scripts/README.md`.

## 8. Measured data without known truth: Bendall *et al.* (2023)

The filtered call table of Bendall *et al.* holds {{n.calls}} calls in
{{n.samples}} samples sequenced in duplicate. It is a selection twice
over: a call is in it only if both replicates reported it between 2%
and 98%. {{n.folded}} calls above 50% were counted by their minority
allele, so that the lower limit applies to every call. {{n.out2}} calls
differ by more than two points between the replicates and {{n.out5}} by
more than five.

**The overdispersion cannot be fixed from these calls.** The robust
estimate is {{n.rho.robust}} ({{n.rho.robust.ci}}, a
{{n.rho.robust.fold}}-fold interval), setting aside {{n.share}} of the
calls as unrelated; the likelihood estimate, which sets none aside, is
{{n.rho.lik}} ({{n.rho.lik.ci}}), {{n.rho.lik.fold}} times larger. The
two differ because {{n.top12}} of the summed squared differences sit in
twelve calls from {{n.top12.samples}} samples: whether those calls are
discordant or the libraries are dispersed is the question, and the
data do not decide it. The median call is unremarkable even under
binomial sampling (median squared standardised difference {{n.z2}}).

**So the count of flags is reported as a function of the
overdispersion**, with values measured elsewhere marked on it.

{{table:n.sources}}

Under the binomial test {{n.pass53.binomial}} of the {{n.out2}} calls
beyond two points are compatible with sampling; with the robust
estimate {{n.pass53.robust}}; across its interval
{{n.pass53.robustlower}} to {{n.pass53.robustupper}}; with the
overdispersions measured in the SARS-CoV-2 dilution series
{{n.pass53.dilutionCt236}} to {{n.pass53.dilutionCt28}}. No value flags a
call within two points.
Of the {{n.out5}} calls beyond five points the robust estimate still
flags {{n.keep21.robust}}. What can be said is that a two-point
tolerance removes calls that sampling explains: at least
{{n.pass53.binomial}} of the {{n.out2}}, and {{n.pass53.robust}} at the
robust estimate. A single number would claim more than the data hold.

**Cycle threshold, which no quality-control step used.** If spread
between replicates is a matter of template number, it should rise with
the cycle threshold. Of the samples with calls {{n.ct.samples}} have a
numeric N gene Ct ({{n.ct.calls}} calls; Ct {{n.ct.range}}). The
Spearman correlation between a sample's Ct and the mean squared
standardised difference of its calls is {{n.ct.rho}}
({{n.ct.rho.ci}}, from resampling samples; permutation p
{{n.ct.p}}, the samples' Ct values being exchangeable under no
association). By third of Ct, {{n.ct.low}}, {{n.ct.middle}} and
{{n.ct.high}} calls lie beyond two points. This agrees in direction
with the SARS-CoV-2 dilution series and is independent of any rule
compared here.
It does not license carrying the dilution values across: they are
another laboratory's protocol, and only {{n.ct.inside}} of these
samples lie inside its range of Ct. As an illustration only, giving
each sample the overdispersion that the dilution line assigns to its Ct
(held at the ends of the measured range) flags {{n.ct.flagged}} of
{{n.ct.tested}} calls and passes {{n.ct.out2.pass}} of the
{{n.ct.out2}} beyond two points among them.

**Transmission pairs, which no quality-control step used.** If a rule
removes noise and keeps signal, variants shared within household
transmission pairs should stand out more clearly after it than before.
The metadata list {{n.pairs.listed}} pairs, which are
{{n.pairs.unique}} pairs of two people once direction is set aside
({{n.pairs.people}} individuals in {{n.pairs.clades}} clades,
{{n.pairs.with_calls}} of them with at least one call;
{{n.pairs.same_clade}} pairs have both members in one clade). The
statistic is the number of variants shared within pairs among the
calls a rule lets pass. Its null distribution comes from 10,000
relabellings in which each individual takes the place of another of the
same clade: under the hypothesis that sharing does not depend on who
infected whom, individuals of one clade are exchangeable, and
shuffling across clades would count lineage-defining differences as
signal.

{{table:n.pairs}}

With no replicate rule {{n.pairs.shared.none}} variants are shared in
true pairs against {{n.pairs.null.none}} in shuffled ones
(p = {{n.pairs.p.none}}); after every rule
{{n.pairs.shared.rules}} are (p = {{n.pairs.p.rules}}). The test has no
power here. Tight bottlenecks leave few shared variants, which is the
finding of the original study, and no replicate rule can be
distinguished from another on two to four of them. The result neither
supports nor contradicts the model.

![Bendall et al.](figures/real_bendall.png)

*Figure 10. **a**, calls flagged at a false discovery rate of 5%, and
calls beyond two points not flagged, against the overdispersion used;
the line and band are the robust estimate and its interval. **b**, mean
squared standardised replicate difference of each sample against its
cycle threshold. **c**, variants shared within transmission pairs and
within pairs shuffled inside clades (mean and 97.5th percentile).*

## 9. Agreement with reference implementations

**The binomial test against Fisher's exact test.** With no
overdispersion and no detection limit the test is a test of two
proportions, for which `stats::fisher.test()` is a reference. The two
are not the same test, Fisher's conditioning on the margin, so their
p-values are compared and not expected to be equal. On the
{{f.markers.n}} dilution marker pairs the Spearman correlation of the
p-values was {{f.markers.rho}}, the decision at 0.05 was the same in
{{f.markers.same}} of {{f.markers.n}}, and the two p-values differed by
at most a factor of {{f.markers.ratio}} where both exceeded 1e-10. On
the {{f.calls.n}} calls of Bendall *et al.*: {{f.calls.rho}},
{{f.calls.same}} of {{f.calls.n}}, and a factor of {{f.calls.ratio}}.

**The beta-binomial probabilities against rmutil.** The probability of a
count, the probability that a replicate stays below its detection count
and the p-value of a pair were recomputed with `dbetabinom()` and
`pbetabinom()` of the CRAN package rmutil {{ref.rmutil}}, which was
written independently of this package (`check_against_rmutil.R`, run
under {{ref.r}}). Over
{{ref.pmf.n}} count probabilities the largest relative difference was
{{ref.pmf.diff}}. Over {{ref.tail.n}} detection probabilities it was
{{ref.tail.silent}} for staying silent and {{ref.tail.report}} for
reporting; the larger figure arises where rmutil returns a probability
near 0 as a difference from 1. Over {{ref.p.n}} pairs, with and without
a detection limit and with a silent replicate, the p-value obtained by
summing rmutil's probabilities over every pair of counts differed from
the package's by at most {{ref.p.abs}}.

**How small a p-value is resolved.** The package takes some
probabilities as differences from 1, which holds a p-value to an
absolute accuracy and not a relative one. For {{ref.far.n}} pairs whose
replicates lie far apart, the sum over every pair of counts, which
keeps its relative accuracy however small it is, gave {{ref.far.big}}
p-values of at least 1e-12 and {{ref.far.tiny}} below it, down to
{{ref.far.min}}. Among the first the package's value differed by a
relative {{ref.far.rel}} at most; among the second by an absolute
{{ref.far.abs}} at most, the package returning values of up to
{{ref.far.max}} for them. A p-value below about 1e-12, 0 included,
therefore says only that it is below 1e-12. No decision at a level
anyone would use depends on the difference, and the help page says so.

**The p-value against its definition.** The unit tests make the same
sum over every pair of counts with the package's own probabilities and
require agreement with its faster sum to a tolerance of 1e-10
(`tests/testthat/test-concordance.R`).

**The two-sample test of deepSNV.** `deepSNV()` of the Bioconductor
package deepSNV {{d.version}} (Gerstung *et al.* 2012,
doi:10.1038/ncomms1814) compares a test library with a control, site by
site, by a beta-binomial likelihood ratio referred to a chi-squared
distribution. Of published tests it is the nearest relative of this
one, and the two differ in three respects. The statistic is a
likelihood ratio there and the difference of the two frequencies here.
deepSNV takes the frequency under the null from the pooled counts, with
a pseudo-count of 1 for each base, where this test fits it by maximum
likelihood under the model. And deepSNV holds the first shape parameter
of the beta distribution, its `over.dispersion`, at one value for every
site, so that ρ in the sense used here is f / (f + `over.dispersion`)
at a frequency f and rises with it; here ρ is one value at every
frequency. `check_against_deepsnv.R` first reproduced the p-values of
this test that `analyse_replicate_data.R` recorded, then gave deepSNV
each pair as each replicate's alternative reads beside the rest of its
depth and asked it for a two-sided test.

*Given the same overdispersion.* With `over.dispersion` set pair by
pair so that deepSNV's null model has the ρ of this test at the pooled
frequency, the two tests have the same null model, and what differs is
the statistic and the frequency each takes under the null. On the
{{d.markers.n}} dilution markers that both replicates
reported, at the overdispersion of their template level, the decision
at 0.05 was the same in {{d.markers.same}} of {{d.markers.n}} pairs and
{{d.markers.flags}}. The Spearman correlation of the p-values was
{{d.markers.rho}} and their median ratio {{d.markers.median}}, and they
differed {{d.markers.ratios}}. On the {{d.calls.n}} calls of Bendall
*et al.*, at the robust estimate of {{n.rho.robust}}, the decision was
the same in {{d.calls.same}} of {{d.calls.n}} and {{d.calls.flags}};
the correlation was {{d.calls.rho}} and the median ratio
{{d.calls.median}}, and the p-values differed {{d.calls.ratios}}. These
p-values of this test leave the detection limit out. With the limit
applied as `analyse_replicate_data.R` applies it, the decision was the
same for {{d.markers.lim.same}} of the markers and
{{d.calls.lim.same}} of the calls.

The simulated pairs separate the two more. In the {{d.cal.cells}} cells
of section 1 that have no detection limit, with the same
{{d.cal.per_cell}} pairs per cell drawn again from the same seeds, this
test rejected {{d.cal.ours}} of the pairs at a nominal 5% with an
overdispersion of 0.003, and deepSNV {{d.cal.theirs}}. deepSNV's rate
was above 6% in {{d.cal.over6}} cells, and its highest rates came at a
frequency of {{d.cal.low.p}} with depths of 1,000 or more
({{d.cal.low.theirs}}; this test {{d.cal.low.ours}}) and where the
replicates were read at depths of {{d.cal.uneq.depths}}
({{d.cal.uneq.theirs}}; this test {{d.cal.uneq.ours}}). On binomial
replicates the two rejected
{{d.cal.bin.ours}} and {{d.cal.bin.theirs}}. The decision at 0.05 was
the same for {{d.cal.agree}} of the overdispersed pairs and
{{d.cal.agree.bin}} of the binomial ones. Each cell below gives the
percentage of concordant pairs rejected at 5% by this test and by
deepSNV, at an overdispersion of 0.003 and equal depths:

{{table:d.cal}}

*Each with its own overdispersion.* deepSNV's `estimateDispersion()`
fits `over.dispersion` to a set of pairs. Fitted for each mixture to
the other mixtures of its template level, as this test's overdispersion
was fitted in section 7 (deepSNV to the markers both replicates
reported, this test also to those one replicate missed, as counts below
the limit), it gave values from {{d.loo.alpha}}. With them deepSNV flagged {{d.loo.theirs}} of the
{{d.markers.n}} genuine markers at p ≤ 0.05 and {{d.loo.theirs.fdr}}
after adjustment across them, where this test flagged {{d.loo.ours}}
and {{d.loo.ours.fdr}}. Fitted to the markers of each template level
itself, it gave {{d.own.alpha}} at Ct 23.6, 26 and 28, which put ρ
between {{d.own.rho.lo}} and {{d.own.rho.hi}} at the markers'
frequencies, and deepSNV flagged {{d.own.theirs}} and
{{d.own.theirs.fdr}}, this test {{d.own.ours}} and {{d.own.ours.fdr}}.
With the values from the other mixtures, the share of markers deepSNV
flagged fell as more of the spiked-in sample was present, to none at
50%:

{{table:d.spike}}

The markers favour this package's model. With each pair counted by its
minority allele and set at its pooled frequency, the beta-binomial
likelihood of both replicates was maximised over one parameter per
template level, ρ in one model and deepSNV's parameter in the other, on
the {{d.lik.pairs}} pairs of the mixtures spiked at 5% or more (minority
frequencies {{d.lik.f}}). The mixtures spiked at 1% and 2% are left
out, since the 1% limit selected their pairs. With ρ the same at every
frequency the log-likelihood was higher at each level, by
{{d.lik.levels}} at Ct 23.6, 26 and 28, {{d.lik.total}} in all, with as
many parameters in either model.

On the {{d.calls.n}} calls of Bendall *et al.*, where no truth is known,
deepSNV's estimate was {{d.calls.alpha}}, which puts ρ between
{{d.calls.rho.lo}} and {{d.calls.rho.hi}} at the calls' frequencies.
deepSNV flagged {{d.calls.own.theirs}} calls at p ≤ 0.05 and
{{d.calls.own.theirs.fdr}} after adjustment; this test, with its robust
estimate, {{d.calls.own.ours}} and {{d.calls.own.ours.fdr}}.

*A replicate without a call.* Given the silent replicate as no
alternative reads, as a frequency of 0 in a table of calls would have
it, deepSNV flagged {{d.silent.loo.matched}} of the {{d.silent.n}}
markers that one
replicate did not report at p ≤ 0.05 with the overdispersion of
section 7 matched, and {{d.silent.loo.own}} with its own estimate. This
test, which reads the silent replicate as a count below the 1% limit,
flagged {{d.silent.loo.ours}}. With the overdispersion fitted to each
template level the three counts were {{d.silent.lvl.matched}},
{{d.silent.lvl.own}} and {{d.silent.lvl.ours}}.

deepSNV's Shearwater test, `betabinLRT()`, writes the overdispersion as
ρ, as this package does, but it tests one sample against the pooled
others, one-sided, and by default leaves out sites whose frequency
exceeds its `maxvaf` of 0.3. It was not compared.

## 10. Dependence

The simulations of sections 1 to 6 draw every pair on its own. In
measured data the pairs of a sample share its libraries, and
`benchmark_dependence.R` takes up three consequences of that.

**Three replicates.** With more than two replicates the package tests
every pair at a site and gives the site its smallest pairwise p-value
times the number of pairs. The three tests of three replicates share
libraries and are not independent, but by Bonferroni's inequality the
site is rejected no more often than the level, provided each pairwise
test holds that level divided by the number of pairs. In each cell of
a grid of depth ({{dep.three.depths}}), frequency
({{dep.three.freqs}}) and overdispersion ({{dep.three.rhos}}),
{{dep.three.per_cell}} sites with three replicates were drawn and
tested with the cell's overdispersion.
At a nominal 5% the rule rejected {{dep.three.05}} of the sites of a
cell, and the test of the first two replicates alone {{dep.two.05}};
at 1%, {{dep.three.01}} against {{dep.two.01}}, where the rate of a cell
has a standard error of {{dep.three.se01}} of a point. The rule is
conservative at 5%, and its rate was a median of {{dep.three.gap}}
points below that of the test of two replicates in the same cell.

**Sites that share a library.** The rule adjusts its p-values across
sites by the method of Benjamini and Hochberg, which assumes them
independent or positively dependent. Sites of one sample share its two
libraries, and a bias of a library moves all its sites together. Data
sets of {{dep.shared.samples}} samples with {{dep.shared.sites}} sites
each, {{dep.shared.contam}} of the sites discordant, were drawn at an
overdispersion of {{dep.shared.rho}} and tested with that
overdispersion; the beta frequencies of a library were tied across its
sites by a Gaussian copula of correlation {{dep.shared.corr}} on the
normal scale. A site's own distribution is the model's at every
correlation, and at 5% the test rejected {{dep.shared.null}} of the
concordant sites. At a false discovery rate of 5% the share of flags
that fell on concordant sites averaged {{dep.shared.fdr}} at the
correlations tried, and {{dep.shared.power}} of the discordant sites
were flagged. What the correlation changed was the spread from one data
set to the next: the false discovery proportion exceeded 10% in
{{dep.shared.above.lo}} of the data sets without correlation and in
{{dep.shared.above.hi}} at the strongest.

**The interval of the estimate.** `estimateOverdispersion()` gives the
percentiles of the robust estimate over resamples of the replicate
groups, and section 3 found this interval too narrow. Two other
intervals were computed from the same tabulated likelihoods:
bias-corrected percentiles of the same resamples, and an interval from
the profile likelihood of the overdispersion, maximised over the share
of unrelated pairs. The profile treats every pair as independent and
every sample as having the same overdispersion. On the data sets of
sections 2 to 4 whose overdispersion was above 0, drawn and resampled
again from their seeds so that the package's interval is the one
computed there, the nominal 95% of each covered the truth as follows:

{{table:dep.int.b}}

On data sets whose samples have {{dep.int.shared.sites}} sites each,
none of them discordant, with a library's frequencies tied across its
sites as above and an overdispersion of {{dep.int.shared.rho}} for all:

{{table:dep.int.shared}}

In any one scenario the coverage of bias-corrected percentiles was
within {{dep.int.bc.gap}} points of that of plain ones, above or below,
and over all the scenarios of the two tables it was no higher. The
profile likelihood did a little better on average where all samples
had the same overdispersion and their sites were independent,
{{dep.int.hom.prof}} against {{dep.int.hom.pct}}, but much worse where
the samples differed: with their overdispersions spread over a
{{dep.int.spread.fold}}-fold range it covered their centre,
{{dep.int.spread.centre}}, in {{dep.int.spread.prof.none}} of data sets
without a detection limit and {{dep.int.spread.prof.limit}} with one,
where the percentile interval covered it in {{dep.int.spread.pct.none}}
and {{dep.int.spread.pct.limit}}. When the sites of a sample shared a
library, the profile likelihood kept its width, and its coverage fell
from {{dep.int.shared.prof.lo}} without correlation to
{{dep.int.shared.prof.hi}} at {{dep.int.shared.corr.max}}, while the
percentile interval widened with the correlation and covered
{{dep.int.shared.pct}}. Measured samples can differ in overdispersion
(section 7), and their sites share libraries, so the package keeps the
percentile interval. Over all the scenarios of the first table it
covered {{dep.int.pct.all}}, the profile likelihood {{dep.int.prof.all}}.

## 11. Cost

Simulated iVar tables of 60 variant sites per sample, two replicates
each, were read and analysed in one R process on one core
(`measure_scaling.R`). Every time is a single run.

{{table:s.steps}}

The object is dense: every assay is a matrix of sites by samples, the
sites being the union over all samples, at {{s.bytes}} bytes for a
site in a sample over the five assays. Sites grow with samples, so
memory grows faster than the number of samples: {{s.big.files}} files
gave {{s.big.sites}} sites and an object of {{s.big.mb}} MB. Reading
them took {{s.big.read}} seconds, so reading is not where the time
goes. The steps that follow need room to work in: over flagging and
testing that object, R's memory peaked at about {{s.big.peak}} GB,
{{s.big.peak.ratio}} times the object's size.

The beta-binomial test took {{s.test.per1000}} seconds per 1,000 pairs
at these depths (about 3,000), and its time grows with depth, since a
p-value sums the two count distributions ({{s.depth.pairs}} pairs at
each depth):

{{table:s.depth}}

The estimate of the overdispersion is the slow step:
{{s.est.per1000}} seconds per 1,000 pairs, with resampling adding
little (times {{s.est.boot.extra}}), because the likelihood of every
pair is tabulated once. At that rate the {{s.big.pairs}} pairs of the
largest object would take about {{s.big.est.hours}} hours, which was
not run. The rule prints a message before estimating from 2,000 pairs
or more, and the overdispersion is better estimated once, on a few
hundred pairs of a subset of samples, and passed to the rule.

## 12. Repeating the runs

| Script | What it writes | Run here |
|---|---|---|
| `inst/scripts/prepare_validation_data.R` | Downloads the dilution tables and the Ct and clade tables at pinned commits and checks their checksums | once; needs the network |
| `inst/scripts/prepare_seqc2_data.R` | Downloads the SEQC2 calls and truth sets from figshare and checks their checksums | once; needs the network |
| `inst/scripts/benchmark_concordance.R` | `sim_*.csv`, `sim_session.txt`, the figures | {{run.sim.minutes}} minutes on {{run.sim.workers}} workers ({{run.sim.parts}}) |
| `inst/scripts/benchmark_dependence.R` | `dep_*.csv`, `dep_session.txt` | {{run.dep.minutes}} minutes on {{run.dep.workers}} workers |
| `inst/scripts/analyse_replicate_data.R` | `real_*.csv`, `real_session.txt` | {{run.real.minutes}} minutes on {{run.real.workers}} workers |
| `inst/scripts/analyse_seqc2_data.R` | `seqc2_*.csv`, `seqc2_session.txt` | {{run.seqc2.minutes}} minutes on {{run.seqc2.workers}} workers |
| `inst/scripts/measure_scaling.R` | `scaling*.csv`, `scaling_session.txt` | {{run.scaling.minutes}} minutes on one core |
| `inst/scripts/check_against_rmutil.R` | `reference_values.csv`, `reference_session.txt` | seconds, under {{ref.r}} |
| `inst/scripts/check_against_deepsnv.R` | `deepsnv_*.csv`, `deepsnv_session.txt` | {{run.deepsnv.minutes}} minutes on {{run.deepsnv.workers}} workers, with deepSNV {{d.version}} installed |
| `inst/scripts/plot_concordance_benchmark.R` | `figures/*.png` from the tables | seconds |
| `inst/scripts/write_benchmark_notes.R` | this file from the tables | seconds |

All were run on one machine ({{run.cpu}}; {{run.cores}} physical cores;
{{run.memory}}; {{run.os}}), with {{run.r}} except where the table says
otherwise. The machine was running other jobs at the time, so the times
are an upper guide and not a measurement of the hardware. The seed is
{{run.seed}}. Each simulation task sets a seed computed from it and from
the task's place in the run, so the tables do not depend on the number
of workers. `check_against_deepsnv.R` draws pairs of section 1, and
`benchmark_dependence.R` the data sets of sections 2 to 4, again from
their seeds. `analyse_seqc2_data.R` seeds each resampling by its place
in the run and sorts names as in the C locale, so its tables depend
neither on the number of workers nor on the locale of the machine.
`write_benchmark_notes.R` stops unless every session file names the
same machine; a reader who repeats one script elsewhere compares its
tables with those in `benchmark_values/` instead.
Each session file records the hardware, the settings and
`sessionInfo()`, and `real_session.txt` and `seqc2_session.txt` the
checksum of every input file. The inputs are described in
`inst/scripts/README.md`.

The simulations draw replicates from the model that the test assumes.
They show that the test does what it says when the model holds, and how
it fails when the overdispersion is wrong or uneven; whether the model
holds for a given protocol is a question for measured replicates, of
which section 7 has two sets with known truth and section 8 one
without.
