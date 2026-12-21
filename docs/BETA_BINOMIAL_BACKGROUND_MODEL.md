# The beta-binomial background error model

How `src/cluster_betabinom.py` decides whether the alt molecules at a position are more than
error would produce. Companion to [CLUSTER_GUIDED_DESIGN.md](CLUSTER_GUIDED_DESIGN.md), which
covers where this test sits in the workflow; this file is only about the test itself.

## The one fact the model exists for

Sequencing error is not one rate. It is a different rate at every position, and almost all of the
trouble comes from the small minority of positions that are far worse than average.

## Why the obvious test fails

The obvious question is: "I see 3 alt molecules out of 500. The error rate is about 1 in 17,000.
How surprising is that?" Treat error as a coin with a fixed bias and the answer is p = 3.8e-06 --
overwhelming evidence of a real variant.

That answer is wrong. The 1-in-17,000 figure is an average over positions, and the position in
front of you may be a homopolymer edge, a low-complexity tract, or somewhere reads systematically
misalign. At such a position 3 alt molecules out of 500 is unremarkable. Nothing in the count
itself says which kind of position you are looking at, so a test assuming the average rate flags
every error-prone locus in the genome as somatic.

## The model

Rather than one error rate, assume a *distribution* of error rates across positions, then ask how
many alt molecules you would see after drawing a position from it. Two stacked steps: draw this
position's error rate, then draw the count given that rate. The first is a Beta distribution, the
second a binomial, and composing them gives the beta-binomial.

A jar of differently biased coins is the right picture, rather than one coin. You grab one blind
and flip it 500 times. Even when the jar's average bias is tiny you will sometimes grab a bad coin
and get several heads, and that possibility is exactly what a single-coin calculation ignores.

Where the picture stops mapping: a position's error rate is not actually random. It is a fixed
physical property of that locus and its context. The draw models our *ignorance* of it, not any
real randomness. That distinction drives the main limitation, below.

## What the fit returns on real data

This is the **legacy single fit**: one rate for all twelve substitution classes, kept here because
it is the simplest thing that shows the shape. The shipped panel-of-normals fits twelve means with
one shared concentration and so has different numbers -- see "One rate for all twelve substitutions
is wrong in both directions at once" below. The two are different fits of different models, not a
discrepancy.

Fitted on the PB_PBMC_5p slice (chr20 + chr22 + three control loci), pooled across 14 clusters,
130,410 background positions:

    alpha = 0.0247991
    beta  = 432.842
    mean  = 5.73e-05      (empirical 5.51e-05)
    alpha + beta = 433

The mean is right. The spread is the point:

| | implied per-position error rate |
|---|---|
| 90% of positions below | 1.9e-05 |
| 99% below | 1.6e-03 |
| 99.9% below | 5.0e-03 |

Nearly two orders of magnitude between a typical position and the worst 0.1%. A binomial cannot
represent that spread at all, having only one number to do it with.

## What that changes

P(>= k alt molecules | depth 500), at the fitted parameters, against a binomial with the same mean:

| k | beta-binomial | binomial | ratio |
|---|---|---|---|
| 2 | 0.0058 | 4.0e-04 | 14x |
| 3 | 0.0022 | 3.8e-06 | 586x |
| 5 | 4.2e-04 | 1.5e-10 | 2.7e+06x |
| 10 | 9.7e-06 | 9.1e-23 | 1e+17x |

At the `--alpha_level 0.001` cutoff this changes the decision, not merely the number. At depth 500
the binomial passes everything from 2 alt molecules upward; the beta-binomial requires 4. The 586x
gap at k = 3 is the false-positive flood the model prevents.

### How many rows it actually decides differently

The table above is a ratio of p-values, and a ratio of p-values is not a difference in calls -- at
depth 100 the two models differ 131-fold at 3 alt cells and yet both call, because both are far
under 0.001. So the table has to be scored again on verdicts.

Taking every row in the per-cluster tables that has a resolved class, coverage, and at least one
alt cell -- 45,213 rows -- and asking whether `p < 0.001` comes out differently under the fitted
beta-binomial and under a binomial with the same per-class mean:

| class | rows | verdict differs | share |
|---|---|---|---|
| C>T | 6,679 | 55 | 0.823% |
| G>A | 6,710 | 31 | 0.462% |
| A>G | 14,266 | 26 | 0.182% |
| T>C | 6,609 | 18 | 0.272% |
| T>G | 1,262 | 1 | 0.079% |
| G>T | 1,555 | 1 | 0.064% |
| the other six classes | 8,132 | 0 | 0.000% |
| **total** | **45,213** | **132** | **0.292%** |

**132 rows, and every one of them is deep.** None is below 50 cells; the distribution is 23 rows in
100-149, 36 in 150-199, 32 in 200-249, 22 in 250-299, and 18 above 300. That follows from where the
two models can disagree at all. For 2 alt cells the beta-binomial stops calling above 133 cells for
A>G while a binomial keeps calling to 373, so the disagreement band is cells 133-373; below it
neither calls and above it both do. Per class, those bands are C>T 117-301, G>A 120-315, A>G
133-373, T>C 143-424, out to A>C 658-4,976.

Median cluster depth is 5 cells. The entire disagreement band therefore sits one to two orders of
magnitude above where almost all of the data is, which is why the share is 0.292% and not 30%.

This is not an argument that the beta-binomial is unnecessary, and it should not be read as one.
The 132 rows are precisely the ones a binomial would call with apparent confidence -- 2 alt cells
at depth 200 is p = 2.9e-04 under a binomial, a call, against 2.1e-03 under the beta-binomial,
which is not -- so they
are the high-confidence-looking false positives, the most expensive kind. The honest summary is
that the model's benefit is concentrated in the deep tail of the depth distribution, that this
slice has very little depth there, and that the benefit will grow with coverage rather than stay
at 0.3%.

## The counting unit is cells, and that change is not the improvement it looks like

### What the unit is

A position's evidence can be counted three ways: reads, molecules (cell barcode plus UMI), or
cells (distinct barcodes carrying the alt). Reads are indefensible -- one
reverse-transcription or early-PCR error amplifies into many of them, and the test would read that
as many independent confirmations. Molecules fix that one error event into one count.

Each molecule is its own reverse-transcription event, so molecules do not share an RT or PCR
history; that is what the UMI collapse already removes. But molecules from one cell are still not
independent observations of a mutation. A mutation is carried by a cell's genome, so a strongly
expressing mutant cell yields many alt molecules from a single genotype. Cell-level effects --
allele-specific expression, a cell with high RNA editing, a doublet or a contaminated barcode -- also
put the same alt on many molecules of one cell. A UMI sequencing error can also split one molecule
into two, carrying the same RT or PCR error into both (plausible, not measured here). Counting
molecules as independent trials therefore overstates the evidence, and overstated evidence makes tail
probabilities too small in the direction that manufactures calls. Counting cells asks what the test
is meant to ask: how many cells carry the allele.

Measured on this sample, that is not hypothetical: background positions average 1.00 alt molecules
per alt-carrying cell, while tested candidates average 3.58. The molecule unit is therefore
applied to a cell structure the model never saw in training.

So `UNITS` / `DEFAULT_UNIT` in `cluster_betabinom.py` select the unit, `cmd_fit` records it in
every params entry, and `cmd_test` reads it back from the file rather than from a flag -- a
cell-fitted alpha applied to molecule counts yields plausible-looking p-values that are wrong, so
it is not left to a caller to keep the two in step. A params file with no `unit` key is read as
`molecules`, which is correct for anything the old code wrote. The default is now `cells`.

### The harness reproduces the workflow exactly

Everything below is a rerun of the completed workflow's own fit/test/build on its own scan and
recount files, varying one thing at a time. With `--unit molecules` and the workflow's real
`max_alt_fraction` of 0.15, the new code reproduces run `20261212_073059` to the digit: 128,904
background positions, alpha 0.0248039, beta 430.626, and every class count identical
(GERMLINE 1,782 / INDETERMINATE 12,164 / NO_EVIDENCE 202 / RNA_EDITING_LIKE 380 /
SHARED_LOW_VAF 25 / SOMATIC_SUBCLONAL 203 / SOMATIC_TRUNCAL 96). So the unit switch is the only
difference in the comparison, and a molecule-unit run under the new code is a faithful baseline.

### How much work the p-value actually does

Presence requires three things: `alt_mol >= min_alt_mol` (2), `alt_cells >= min_alt_cells` (2),
and the beta-binomial p-value under `alpha_level` (0.001). The direct way to ask what the third
one contributes is to switch it off -- rebuild with `--alpha_level 1.0`, so the floors alone
decide -- and see what changes.

| | GERMLINE | RNA_EDIT | NO_EVIDENCE | SOM_SUB | SOM_TRUNC | somatic total |
|---|---|---|---|---|---|---|
| floors only (`alpha_level 1.0`) | 1,782 | 388 | 6 | 353 | 111 | **464** |
| molecules, `alpha_level 0.001` | 1,782 | 380 | 202 | 203 | 96 | **299** |
| cells, `alpha_level 0.001` | 1,782 | 383 | 170 | 219 | 98 | **317** |

**The model suppresses 165 somatic calls under molecules and 147 under cells** -- 36% and 32% of
what the floors alone would emit. On a normal donor those are false positives, so the test is
carrying real weight, not decorating a decision already made. `GERMLINE` is untouched at 1,782 in
every row, so it costs nothing measurable at the sites we can independently confirm -- though
those are the easy, high-VAF cases, and an unchanged germline count does not establish that it
costs nothing at low VAF, where no truth set exists here. For comparison, raising `min_alt_cells`
from 2 to 3 cuts somatic calls further still (76%), so this is not the largest single lever
available, only the one that leaves confirmable calls alone.

Note that the floors-only row is identical for both units, as it must be -- the floors do not
depend on the counting unit. So the whole difference between the two units is a difference in how
hard the p-value vetoes: molecules holds back 165, cells 147.

#### The row-level veto rate is a misleading way to measure this

Counted over site-by-cluster rows, the p-value looks almost inert. Of the 20,864 rows that clear
both count floors, it overturns 234 under molecules and 192 under cells -- about 1%. **That
statistic is true and nearly meaningless**, and it was briefly recorded here as the headline
finding, which was a mistake.

Two reasons it misleads. The 20,864 rows are dominated by germline heterozygous sites, which clear
any threshold and would pass whatever the model said, so they inflate the denominator with cases
the test was never going to decide. And a site's class depends on the *pattern* of presence across
clusters, so removing one cluster from "present" can move a site from CLUSTER_SPECIFIC to ABSENT
and so from SOMATIC to NO_EVIDENCE. A 1% row-level veto rate therefore reallocates a third of the
somatic calls. Both numbers describe the same 234 vetoes; only the second is the one anyone cares
about.

The lesson generalises: measure a filter's effect on the decisions it was built to influence, not
on every row it touches.

#### Depth is why the test can only act in a narrow band

Measured over the rows that pass the floors:

| percentile | 5 | 25 | 50 | 75 | 95 | 99 |
|---|---|---|---|---|---|---|
| depth_mol | 2 | 3 | 5 | 11 | 63 | 191 |
| depth_cells | 2 | 3 | 5 | 10 | 51 | 121 |

The depth at which the significance bar first rises above 2 -- so the depth at which the test can
reject something the floors accept -- is 149 molecules and 127 cells for these two fits. Against
the 99th percentiles of 191 and 121, that threshold sits right at the top of the distribution, not
beyond it. The test acts on the thin high-depth tail, and that tail is where low-VAF candidates
live, which is why a narrow band of influence still moves a third of the somatic calls.

### Measured: cells versus molecules on identical inputs

Same 12 clusters, same scans at denominator 200, same recount tables, same build parameters, only
the unit differs. This is a normal PBMC donor, so to a first approximation every `SOMATIC_*` call
is a false positive, and database-backed `GERMLINE` stands in for sensitivity.

| | alpha | conc | GERMLINE | RNA_EDIT | SOM_SUB | SOM_TRUNC | somatic total |
|---|---|---|---|---|---|---|---|
| molecules | 0.0248 | 431 | 1,782 | 380 | 203 | 96 | 299 |
| cells | 0.0252 | 372 | 1,782 | 383 | 219 | 98 | **317** |

Only **45 of 14,852 sites (0.3%)** change class at all. `GERMLINE` is identical. The cells unit
produced 18 more somatic calls, not fewer -- the opposite of the reason it was adopted, though the
effect is small enough that the honest summary is that the unit barely matters at these depths.

### What the flipped sites show

The dominant flip is NO_EVIDENCE to SOMATIC_SUBCLONAL, 21 sites. Every one of them carries
**exactly 1.00 alt molecules per alt-carrying cell**, so these are not the many-molecules-from-few-cells
pathology that motivated the switch. They are marginal p-values straddling 0.001, moved across it
by the change of denominator: at `chr20:36890418` the same 2 alt observations give p = 1.6e-3 against
199 molecules and p = 2.8e-4 against 61 cells. Fewer trials makes 2 hits less likely under
background, so the cells unit is *less* stringent here, not more.

Twelve of the 21 are consecutive positions inside a 170 bp window in a single cluster
(`chr20:36890418` through `chr20:36890590`, all in DC, all at exactly 2 alt cells). Twelve
independent somatic mutations do not arrive in one 170 bp stretch of one cell type. That is the
signature of a mismapped paralogue, and it is what the cells unit newly promotes to SOMATIC.

So the earlier reading was right about the conclusion and wrong about the mechanism: this is not a
per-cell calibration failure at high expression. The p-value is doing real work overall -- it
suppresses about a third of the somatic calls -- but it cannot act at the depths most of these
flipped sites sit at, so the floors decide them and the unit swap just moves a handful of artefact
sites across a threshold.

### The floor is the real parameter, and it costs sensitivity

If the floors are doing the calling, the floor is where the operating point is set. Sweeping
`min_alt_cells` under the cells unit, everything else fixed:

| min_alt_cells | GERMLINE | RNA_EDIT | somatic total | INDETERMINATE |
|---|---|---|---|---|
| 2 | 1,782 | 383 | 317 | 12,174 |
| 3 | 1,021 | 110 | 76 | 13,115 |
| 4 | 773 | 59 | 27 | 13,416 |

Raising it to 3 cuts the somatic count by 76% and also drops 43% of the database-confirmed
germline calls. Germline hets are the *easy* case -- high VAF, present in every cell that
transcribes the locus -- so a 43% loss there implies a considerably worse loss for the low-VAF
somatic variants this workflow exists to find. The ratio of somatic to germline improves, but
that comparison cannot be read as a free specificity gain.

**No default was changed on this evidence.** Picking a point on that curve is a calibration
decision and there is no truth set here: a normal donor bounds the false-positive rate and says
nothing about the true-positive rate on a tumour. What this section establishes is narrower -- the
unit is now `cells` and recorded in the params file; the p-value suppresses roughly a third of
the somatic calls but is silent below about 130 depth; and `min_alt_cells` is the parameter that
sets the operating point for everything the p-value cannot reach, which is most candidates by
count.

## Where the training data comes from

Not from a panel of normals. From the sample itself, during the per-cluster scan. (This section
describes that per-sample fit. `cluster_pon.py` builds the same background tallies into per-class
tables that can be pooled across samples; see "One rate for all twelve substitutions is wrong in
both directions at once" below.)

- roughly 1 position in 200 is tallied as a background position
  (`cluster_allele_counts.py --background_rate_denominator`, default 200), chosen by locus and not
  by whether anything interesting is there;
- the counter keeps a background position only at READ depth >= `--min_background_depth`
  (default 5), and the fit then requires MOLECULE depth >= `--min_depth` (also default 5). Two
  flags on two different units; the second is the binding one after UMI collapse;
- the fit drops positions whose alt fraction, by molecules or by cells, exceeds
  `--max_alt_fraction` (default 0.15), so real heterozygous and homozygous variants are not
  fitted as error.

Identical `(k, n)` pairs are aggregated and weighted, so the likelihood costs a weighted sum over
distinct depth/count combinations rather than over positions.

The fit maximises the likelihood over `log alpha` and `log beta` with Nelder-Mead, which keeps both
positive without a constrained solver, from five starting concentrations -- the likelihood surface
is flat in places and a single start settles on a shoulder.

### "Error" means whatever survives that filter

The model does not distinguish error sources, and it does not only capture sequencing and
alignment error. Anything noisy that survives the filters is absorbed: RNA editing sites, reads
mismapped from paralogs or pseudogenes, systematic artefacts at low-complexity loci. That is
partly desirable, since those are things you want priced in rather than called somatic.

It is also a trap. Real low-VAF somatic variation in the sample lands in the background sample
too and nudges the model toward treating it as normal. On a tumour with high subclonal burden the
bias worsens. UNMEASURED: the size of this effect. It cannot be measured on a normal sample,
which is the only kind tested so far.

## The degeneracy diagnostic

`alpha + beta`, the concentration, is the tell.

- **Small** means highly overdispersed, which is what real sequencing error looks like, and is the
  entire reason for using a beta-binomial.
- **Large** means the fit found no overdispersion and has collapsed back toward a binomial, with
  thin tails and an anti-conservative test.

An earlier fit on only 4,964 positions returned `alpha = 11843`, `beta = 5.13e+08`, concentration
5e+08. It converged, reported no error, and was useless. Note that 4,964 is well above
`--min_positions` (default 1000), so the position-count guard did not catch it and could not have:
sufficiency depends on the depth distribution, not on the count alone. That is why the diagnostic
is on the fitted concentration rather than on the input size. `NEAR_BINOMIAL_CONCENTRATION = 1e4` now
flags that case and the fit emits a warning naming the position count and what to do about it
(pool across clusters, or lower `--background_rate_denominator` to sample more positions). The
good fit's concentration is 433.

`load_params()` validates a params file on the way in -- JSON object shape, per-entry dict,
numeric finite positive alpha and beta -- with explicit messages, because a silently wrong
parameter file produces plausible p-values.

## The test

Stated plainly: a cluster covers a position in **n cells** and **v** of them carry the alt allele.
The test asks how often at least v of n would come up alt if this were an ordinary background
position of that substitution class. One-sided, upper tail, no alternative hypothesis fitted.

    p = betabinom.sf(alt - 1, depth, alpha, beta)      # P(>= alt)
    significant if p < alpha_level                     # default 0.001

Why `alt - 1` and not `alt`: scipy's survival function is strictly greater-than,
`sf(x) = P(X > x)`. The p-value has to include the observed count itself, `P(X >= alt)`, and for
whole-number counts that is `P(X > alt - 1)`. Passing `alt` would drop the `P(X = alt)` term, which
at small counts is most of the tail, so p-values would come out too small and the test would
over-call. At the legacy fit (alpha 0.0248, beta 433), 3 alt molecules at depth 500 give
`sf(2) = 0.0022`, not significant at 0.001, whereas `sf(3) = 0.00094` would wrongly be called.

**The unit is a property of the fitted model, not a choice made at test time.** `--unit` is a flag
on `cluster_betabinom.py fit` and `cluster_pon.py build` (default `cells`); it is stored in the
artifact, and `test` has no `--unit` flag -- it reads the unit back out and logs it
(`testing in unit=cells`). A params file mixing fitted units is refused outright rather than
silently resolved. This matters because applying a cell-fitted alpha/beta to molecule counts
inflates n against a background the model never saw, and the error runs in the direction that
manufactures calls.

The unit governs **this test only**. It is not the unit of everything downstream -- see the table
in "Which unit each decision uses" below.

Rows with no alt observed, or no coverage, are reported as `p = 1.0` rather than left blank, so a
reader never has to guess whether the test ran. A cluster with too few background positions of its
own falls back to the pooled fit; `fit_per_cluster` is false by default.

### Which unit each decision uses

The pipeline is not "in cells". Only the background test is; the rules around it deliberately use
both units, and one uses molecules alone.

| decision | code | unit |
|---|---|---|
| beta-binomial background test | `cluster_betabinom.py:503` | **cells** (from the model) |
| candidate scan threshold | `scan_sites`, `cluster_joint_vcf.py:143` | **both** -- `alt_mol >= 2` AND `alt_cells >= 2` |
| per-cluster presence | `classify`, `cluster_joint_vcf.py:343` | **both**, plus `p < alpha_level` |
| reported VAF | `vafs[cl] = alt_mol / depth_mol` | **molecules** |
| detection power / "was this cluster tested" | `detection_power` | **both** -- the min of the two |
| germline filter during training | `collect_background` | **both** fractions, whichever unit is fitted |

The presence rule is the conjunction on purpose. Two molecules in two cells is the weakest
observation the pipeline will treat as real, and requiring it in both units stops one strong cell
(many molecules, one cell) and one thin spread (two cells, two molecules total) from being told
apart only by the p-value. The VAF is in molecules because that is the quantity being estimated --
an allele fraction in the transcript pool -- not a quantity being tested for independence.

The Beta is not a prior being updated by the data. It describes how much the error rate varies
from position to position, and composing it with the binomial integrates that rate away. So the
null is "an ordinary position of this class at this depth", not "a position with rate mu" -- which
is why the test can say nothing whatever about *this* locus's own history. See "What the p-value
does and does not say".

## What the p-value does and does not say

It answers: **how often would a position drawn at random, at this depth, yield at least this many
alt observations (cells by default) under the fitted error distribution.**

It does not answer: how often would *this* position. The model has no per-locus knowledge. A real
homopolymer edge and a clean exonic base get identical treatment at identical depth. The fat tail
therefore does double duty -- wide enough to cover the worst positions, which makes it
unnecessarily conservative at the good ones. Sensitivity at clean positions is traded away to
control false positives at dirty ones, and the model cannot tell them apart to split the
difference.

This is the structural gap, and it is the reason a per-locus panel is on the roadmap. A panel
built across unrelated samples supports "position chr7:1234 is bad" as a per-locus fact. One
pooled distribution per sample can only support "bad positions exist, and here is how bad they
get."

## What actually controls the false-positive rate

Not the p-value, and it cannot be. The scan tests roughly 27 million rows; at alpha = 0.001 that
is about 23,000 hits by chance alone. A few hundred are emitted. The filtering is done by the
presence rule in `src/cluster_joint_vcf.py` -- at least `--min_alt_mol` molecules (default 2) in
at least `--min_alt_cells` cells (default 2).

The beta-binomial changes *which* positions survive, by pricing error-prone ones correctly. It does
not bound *how many*. Reading the significance count as a false-discovery estimate would be wrong.

## Measured calibration

Background positions reaching p < 0.001, excluding known-polymorphic loci:

    115 / 135,990 = 0.0846%   against a nominal 0.1%   (0.85x, slightly conservative)

That says the model describes its own training distribution honestly. It says nothing about the
somatic calls. The 303 somatic candidates in a normal PBMC over ~3.7% of the genome remain a
candidate list, not a call set -- see CLUSTER_GUIDED_DESIGN.md.

## How many background positions are enough

`cluster_allele_counts.py --background_rate_denominator` sets how thinly ordinary positions are
sampled as controls: 200 means one position in 200.

**Read the table below with two caveats, both found after it was written.** It was computed on 14
clusters of staged input, so it is not a baseline for the 12-cluster live run. And its threshold
column is quoted at a cell depth of 300, which the cell counts in this data never reach -- see
"The depth the threshold is quoted at decides the answer" below, which substantially qualifies
what the table appears to show.

Measured on the PBMC slice, with 40 bootstrap replicates resampling positions with replacement:

| unit | denominator | positions | alt observations | fit | bootstrap threshold |
|---|---|---|---|---|---|
| cells | 200 | 127,726 | 190 | a=0.0253 conc=373 | k>=2 once, 3 x15, **4 x22**, 5 x2 |
| cells | 50 | 513,386 | 708 | a=0.0521 conc=840 | **k>=3 in 40 of 40** |
| molecules | 200 | 130,410 | 192 | a=0.0248 conc=433 | 3 x7, 4 x15, 5 x13, 6 x4, 7 x1 |
| molecules | 50 | 524,547 | 713 | a=0.0459 conc=876 | 3 x16, 4 x24 |

Two things follow, and the second is the more important.

**At 200 the threshold was being set by sampling noise.** In the cells unit it landed on four
different values across replicates; in molecules, five. Whether a 3-cell variant got called was
partly an accident of which control positions happened to be sampled.

**At 50 the cells unit is unanimous** -- all 40 replicates agree on k>=3 -- while molecules still
splits 16/24 between 3 and 4.

That unanimity was read at the time as evidence that 50 was enough. It is not: "Denominator 50 was
How unstable a 1/200 draw actually is" below measures the estimator directly, across
20 disjoint samples, and finds the fitted alpha spanning a factor of 35 at this denominator and
3x at 50. The replicates agreed with each other because they were all resampling one draw, which
is the one thing a bootstrap cannot look past. Read this table as a record of what was measured,
not as support for 50.

### The point estimate moved, which bootstrap stability does not excuse

Going from 200 to 50 did not merely tighten the interval. It moved the answer: alpha 0.0253 to
0.0521, concentration 373 to 840, and the cells threshold from k>=4 to k>=3 *at the depth it was
quoted at*. That last qualifier is doing a lot of work and the next subsection withdraws the
conclusion I first drew from it -- that 200 was over-conservative and costing real variants. At
the depths this sample actually produces, both fits give the same threshold, so nothing was being
cost. What is left is the bare fact that the point estimate of alpha moves by about a factor of
two, which is a statement about the fit and not yet about any call.

A bootstrap measures variance, not bias. Unanimity at 50 says the threshold is stable *given 708
observations*; it does not say 708 observations give the right answer. Since the estimate shifted
substantially between 200 and 50, convergence is not established.

### The depth the threshold is quoted at decides the answer

The "k>=4 to k>=3" improvement above is quoted at a cell depth of 300. Measured over the rows that
actually pass the floors, median `depth_cells` is 5 and the 99th percentile is 121, so a depth of
300 is off the end of the distribution. Evaluating the same two fits across depth:

| depth | 20 | 30 | 50 | 80 | 100 | 150 | 200 | 300 |
|---|---|---|---|---|---|---|---|---|
| cells/200 | 2 | 2 | 2 | 2 | 2 | 3 | 3 | **4** |
| cells/50 | 2 | 2 | 2 | 2 | 2 | 2 | 3 | **3** |

Over the depths where most candidates sit, both fits give k>=2, so for the typical candidate the
denominator changes nothing. But that is not the same as changing nothing overall, and an earlier
version of this section wrongly said so. The 99th percentile of candidate `depth_cells` is 185,
and the crossover depths of these fits are 127 and 189 -- so the band in which the denominator
alters the threshold sits *inside* the data, in its upper tail, which is where low-VAF candidates
concentrate. Measured on calls rather than on thresholds, denominators 200 / 50 / 10 give 317 /
366 / 335 somatic calls in cells and 299 / 336 / 303 in molecules. The denominator matters; what
does not survive is the specific claim that 200 was over-conservative and "costing real
variants".

This agrees with the unit section from the other direction. At the depths this data produces the
significance bar sits at 2, which is exactly `min_alt_cells`, so for the typical candidate it is
the floor and not the model that decides. The model still matters in aggregate, because the
high-depth tail it does act on is where the somatic calls concentrate.

### Neither 200 nor 50 settles the fit

Scanning once at denominator 10 and recovering the 50 and 200 samples from it by re-applying the
hash gives all three fits over the same reads. The D=200 subsets reproduce the standalone fits to
the digit (cells 126,520 positions / alpha 0.025192; molecules 128,904 / alpha 0.024804), which
validates the nesting on real data rather than on the synthetic check.

| unit | denom | positions | alt obs | alpha | conc | crossover depth | somatic calls |
|---|---|---|---|---|---|---|---|
| cells | 200 | 126,520 | 189 | 0.0252 | 372 | 127 | 317 |
| cells | 50 | 508,680 | 701 | **0.0545** | **885** | **189** | **366** |
| cells | 10 | 2,543,145 | 3,507 | 0.0266 | 433 | 143 | 335 |
| molecules | 200 | 128,904 | 191 | 0.0248 | 431 | 149 | 299 |
| molecules | 50 | 518,369 | 706 | **0.0456** | **869** | **207** | 336 |
| molecules | 10 | 2,591,932 | 3,586 | 0.0224 | 423 | 155 | 303 |

"Crossover depth" is the depth at which the significance bar first rises above the `min_alt` floor
of 2 -- the depth below which the model cannot reject anything the floors accept, and therefore
the one summary of the fit that maps onto behaviour.

**The fit does not converge monotonically.** Going 200 to 50 roughly doubles alpha and pushes the
crossover from 127 to 189. Going on to 10 -- five times more data again, 3,507 alt observations
against 701 -- brings it back to 0.0266 and a crossover of 143, close to where 200 was. The
disjoint-draw measurement two sections below explains why: at these sample sizes the draw-to-draw
spread dwarfs the trend, and both the 200 and the 50 sample used here happen to sit at opposite
ends of their respective ranges. The same pattern appears in both units -- though that is weak corroboration,
not independent confirmation: the two fits draw 189 and 191 alt observations from the same reads,
so they are one dataset counted two ways.

What matters for use is the call count, which is a direct measurement rather than an estimator
comparison. In the molecule unit it barely moves between the sparsest and densest samples:
**299 at denominator 200 and 303 at denominator 10, a difference of 1.3%, against 336 at
denominator 50.** Two samples differing twentyfold in size agree to within four calls, and the one
in between disagrees with both. This is agreement in outcome, not in the fitted
parameter: D=200's crossover estimate still sits just outside D=10's interval, as the next table
shows. So the earlier reading -- that 200 was too sparse and 50 was the correction -- does not
survive. 200 and 10 land within four calls of each other while 50 sits 11% away from both, which
makes 50 the odd one out; it does not make 200 correct.

### How unstable a 1/200 draw actually is: 20 disjoint samples

The bootstrap was a stand-in for a measurement that can be made directly. Because the sample sets
nest, the denominator-10 scan contains **20 disjoint 1/200 samples** (hash residue 0, 10, ... 190)
and **5 disjoint 1/50 samples**. Fitting each gives the sampling distribution of the estimator
itself, with no resampling assumption at all.

| draw size | n samples | positions each | alt obs each | alpha range | ratio | crossover range | median |
|---|---|---|---|---|---|---|---|
| 1/200 | 20 | ~127,000 | 149-222 | 0.0111 - 0.3895 | **35x** | **90 - 405** | 161 |
| 1/50 | 5 | ~508,000 | 647-760 | 0.0179 - 0.0545 | 3.05x | 114 - 189 | 155 |

**A 1/200 sample does not estimate this model.** Twenty equally valid draws from the same reads
give fitted alphas spanning a factor of 35, and crossover depths from 90 to 405 -- the depth above
which the test can act varies more than fourfold depending on which arbitrary 0.5% of positions
were tallied. Two of the 20 draws return concentrations above 2,000 (6,330 at residue 150), which
is the degenerate near-binomial regime this document's own diagnostic section warns about.

The default of 200 is therefore not defensible, and my earlier conclusion that it was -- on the
grounds that its point estimate sat near the D=10 answer -- was luck being mistaken for accuracy.
The run's actual sample is residue 0, and at 1/200 it drew alpha 0.0252 and crossover 127, near the
bottom of a range reaching 405.

**It also explains the denominator-50 result exactly.** At 1/50 the run's sample is again residue
0, and of the five disjoint 1/50 draws it is the most extreme one: alpha 0.0545 against a range of
0.0179-0.0545, crossover 189 against 114-189. So "50 looked like a large correction" was a single
unlucky draw, now measured rather than inferred. The medians tell the real story and they agree:
161 at 1/200, 155 at 1/50, against 143 from the full denominator-10 sample.

Sampling density does help, and substantially -- 1/50 cuts the alpha spread from 35x to 3x -- but
the useful conclusion is that **neither 200 nor 50 is enough**, and the scan is too cheap for
sampling to be worth doing at all. 19 to 53 seconds per cluster at denominator 10, against ~58
minutes for the DeepVariant arm beside it.

### Why the bootstrap understated it

For the record, the bootstrap intervals on the activation depth, 40 multinomial replicates over
the collapsed (k, n) table, in both units:

| denom | cells: point | cells: 95% | molecules: point | molecules: 95% |
|---|---|---|---|---|
| 200 | 127 | [86, 262] | 149 | [106, 269] |
| 50 | 189 | [161, 247] | 207 | [166, 264] |
| 10 | 143 | [134, 161] | 155 | [140, 166] |

They agree on the one thing that matters: denominator 50's estimate falls outside denominator 10's
interval in both units, so 50 is the odd draw either way. They differ on 200 -- in molecules its
149 sits inside D=10's [140, 166], in cells its 127 sits just outside [134, 161] -- which tracks
the call counts, where molecules at 200 and 10 agree to within four calls and cells differ by 18.

For denominator 200 in cells the bootstrap gave [86, 262] while the true spread across disjoint
draws is [90, 405]. It got the lower edge about right and missed the upper tail badly.

The obvious suspect is that resampling rows treats them as independent when every cluster scans
the same control loci, so one error-prone locus could seed alt counts in several rows. Measured,
that is not the explanation: of 3,013 alt-carrying loci only 176 (5.8%) carry alt in two or more
clusters. The rows are very nearly independent.

The real reason is simpler and worth remembering. **Resampling a draw can only describe that
draw.** When an estimator is this unstable, most of the variance lives between draws, and no
amount of resampling within one of them can see it. A bootstrap measures variance conditional on
the sample you happen to hold; it cannot tell you the sample was unrepresentative. Where disjoint
subsamples are available -- and the nesting property makes them free here -- they answer the
question the bootstrap only appears to answer.

### What this costs in practice

Somatic calls run 317 / 366 / 335 in cells and 299 / 336 / 303 in molecules across denominators
200 / 50 / 10, with `GERMLINE` pinned at 1,782 in all six. So sampling density moves the somatic
count by up to 15% and never touches the calls we can independently confirm. More control loci
does not mean fewer false positives: in cells, denominator 10 calls 18 more than 200.

That 15% understates the exposure, though, because it compares three particular draws. The
crossover range of 90 to 405 across 1/200 draws is the honest measure of how much the default
leaves to chance.

**No default was changed** -- that is a calibration decision and it is yours -- but the evidence
now points one way: lower `background_rate_denominator` substantially, to 10 or to 1, because the
cost is seconds per cluster and the current default makes the fitted error model close to
arbitrary. `NOT YET RUN: denominator 1`, which would tally every covered position for roughly
35,000 alt observations. Also not run: the same disjoint-draw analysis in the molecule unit, which
is the same reads counted differently and would be expected to behave the same way.

### Sampling one scan to get every denominator

The locus sampler is a deterministic hash -- position times a mixing constant, XOR a
per-chromosome salt, modulo the denominator -- so the sampled sets **nest** whenever one
denominator divides another: the positions kept at 200 are a subset of those kept at 50, which are
a subset of those kept at 10. Verified directly over 3M positions on chr20 and chr22.

That means a single scan at denominator 10 contains the 50 and 200 samples exactly, recoverable by
recomputing the hash. Three scan passes collapse into one, and only denominator 1 needs its own
pass. Runtime is dominated by the pileup, which walks every position regardless of what gets
emitted: a denominator-10 scan takes 28 to 55 seconds per cluster, against ~58 minutes for the
DeepVariant arm beside it. Sampling was never saving time worth saving.

## One rate for all twelve substitutions is wrong in both directions at once

The model described above learns a single error rate and applies it to every substitution. That
single rate is about 2.6x too low for C>T and about 4x too high for C>G. Both errors do damage,
and they do opposite kinds: the rate is too lax exactly where artefacts are common, and too
strict exactly where a real somatic change is most likely to be sitting.

The reason is that the twelve possible substitutions are not one population. Two processes
dominate low-level non-reference signal in RNA, and both produce transitions:

- **RNA editing.** ADAR converts adenosine to inosine in double-stranded RNA, and inosine
  sequences as G. In the transcript this is A>G.
- **Deamination and reverse-transcription error.** Cytosine deaminates to uracil, read as T.

Transversions have no comparable mechanism, so they sit an order of magnitude lower. Pooling puts
them all in one bucket and charges every class the average.

### Measured spread

All twelve clusters of the PBMC slice, cells unit, known editing sites masked, 26,175,698 training
rows:

| class | background rate | alt observations | versus the pooled rate |
|---|---|---|---|
| C>T | 1.506e-04 | 7,484 | 2.71x higher |
| G>A | 1.444e-04 | 7,337 | 2.60x |
| A>G | 1.238e-04 | 5,660 | 2.29x |
| T>C | 1.051e-04 | 4,626 | 1.90x |
| C>A | 2.570e-05 | 1,278 | 0.46x |
| G>T | 2.229e-05 | 1,133 | 0.40x |
| A>T | 1.976e-05 | 904 | 0.36x |
| T>G | 1.870e-05 | 824 | 0.34x |
| T>A | 1.487e-05 | 655 | 0.27x |
| G>C | 1.334e-05 | 678 | 0.24x |
| C>G | 1.247e-05 | 620 | 0.22x |
| A>C | 9.246e-06 | 423 | 0.17x |

Pooled: 5.538e-05. Highest over lowest is **16.3x**. The four transitions are the top four and the
eight transversions the bottom eight, with no overlap -- this is not noise ordering itself. A
single pooled rate charges C>T about 2.7 times too little and A>C about 6 times too much.

### The classes are recorded in transcript orientation, not genome coordinates

ADAR editing is A>G **in the direction the gene is transcribed**. In genome coordinates it shows
up as A>G in plus-strand genes and T>C in minus-strand genes, so half of it lands in each class
and the contrast is halved. Reading the substitution in transcript orientation puts all of it in
one class.

The strand comes from the reads, not from an annotation. That costs nothing, works where nothing
is annotated, and resolves overlapping genes by what is actually being transcribed. On the PBMC
slice, 98.1% of 38,837 reads lying over single-strand genes agree with that gene's strand, so
read direction does carry transcription here.

**The sign of that convention is a property of the library, not a fact about biology.** dUTP
protocols and some 5' chemistries read antisense. Applying a PoN with the sign reversed would
silently swap A>G with T>C -- the one class the whole exercise is trying to isolate. So the sign
is recorded in the artifact and checked against data, by a test that needs no annotation: at
known RNA-editing positions the oriented reference base should be overwhelmingly A.

| | reference base is A | reference base is T |
|---|---|---|
| genome coordinates | 57.5% | 42.5% |
| transcript orientation | **93.8%** | 6.2% |

17,495 known editing positions with a resolvable strand, six clusters, five chromosomes, one vote
each. Two things to read off it:

- Orientation moves A from 57.5% to 93.8%, which settles the sign beyond argument. Reversed, the
  table would read 6.2%; uninformative, it would stay near 57%.
- The genome-coordinate figure being close to 50/50 is the direct confirmation of why this
  matters. In genome coordinates editing really does split almost evenly between A>G and T>C, so
  a genome-coordinate class scheme puts half of it in each and halves the contrast.

The residual 6.2% is not noise in the strand call. On a chr20 subset, requiring 80%, 90% or 95%
strand purity left the figure flat at 88-89% rather than improving it, and restricting to
positions with at least ten reads gave 85%. These are editing sites where the strand actually
being expressed disagrees with the annotation the database was built against -- antisense
transcription, overlapping genes, or an entry that does not apply to this cell type. Since
stricter purity buys nothing, the threshold is deliberately lax at 0.6.

`cluster_pon.py check-strand` runs this test and reports PASS, REVERSED or INCONCLUSIVE; an
inconclusive library should be built `--unstranded`, which falls back to six strand-collapsed
classes rather than guessing.

### Masking known editing sites: what it does and does not fix

Masking REDIportal out of training drops the A>G rate by 38.6% and leaves every other class
within 2.7%. That targeting is the point: the mask removes an editing-specific process from an
editing-specific class and does not disturb the rest. Measured on the full slice, all twelve
clusters, `cells` unit, by building the same PoN twice:

| class | unmasked | masked | change | rows dropped |
|---|---|---|---|---|
| A>G | 2.0172e-04 | 1.2379e-04 | **-38.6%** | 26,488 (1.23%) |
| C>T | 1.5061e-04 | 1.5061e-04 | +0.0% | 0 |
| G>A | 1.4441e-04 | 1.4441e-04 | +0.0% | 1 |
| T>C | 1.0701e-04 | 1.0507e-04 | -1.8% | 2,295 (0.11%) |
| C>A | 2.5703e-05 | 2.5703e-05 | +0.0% | 0 |
| G>T | 2.2290e-05 | 2.2290e-05 | +0.0% | 1 |
| A>T | 1.9955e-05 | 1.9758e-05 | -1.0% | 29,465 (1.37%) |
| T>G | 1.8691e-05 | 1.8705e-05 | +0.1% | 2,471 (0.12%) |
| T>A | 1.4902e-05 | 1.4868e-05 | -0.2% | 2,473 (0.12%) |
| G>C | 1.3340e-05 | 1.3340e-05 | +0.0% | 1 |
| C>G | 1.2470e-05 | 1.2470e-05 | +0.0% | 0 |
| A>C | 9.5014e-06 | 9.2461e-06 | -2.7% | 29,469 (1.37%) |
| **pooled** | 6.1831e-05 | 5.5384e-05 | -10.4% | 92,664 (0.35%) |

The row-drop column is the consistency check. Masking is positional, so a masked position leaves
every class its reference base can produce: the A-reference classes each lose about 29,000 rows
and the T-reference classes about 2,400, while the C- and G-reference classes lose nothing at all.
That is what a REDIportal position list should do in transcript orientation, and it is not what a
mis-oriented one would do.

A>G loses slightly fewer rows than A>T and A>C, 26,488 against about 29,467, and the shortfall can
be read straight off the class counts. Unmasked, A>T has 5,417 more rows than A>G; masked, it has
2,440 more. The 2,977 difference is A>G rows at masked positions that were not in training to be
masked. `max_alt_fraction = 0.15` and `min_depth = 1` are the only filters applied, so the
alt-fraction filter had already excluded them -- editing sites edited hard enough to look like
variants. The mask removes what that filter left behind, and the 2,440 residual says the
alt-fraction filter also removes A>G rows at positions REDIportal does not list.

Masking also halves the overdispersion: the shared concentration goes from 459.0 unmasked to 994.7
masked. Editing sites were supplying a large share of the position-to-position rate variation, so
removing them makes the remaining background look closer to binomial -- a reminder that
concentration is reporting contamination of the training set as much as any intrinsic property.

But it is a smaller effect than the per-class split. After masking, A>G and T>C are still around
1.1e-04, and C>T and G>A -- which the mask does not touch at all -- remain the highest classes.
**Most of the transition excess is not known editing.** Per-class rates are doing the heavy
lifting; the mask is a refinement on top. Masking does not rescue a pooled model either: it moves
the pooled rate by 10.4% while the per-class spread is still 16.3x after masking (21.2x before).

**Whatever is masked in training must be masked in calling.** Training without editing sites
produces a lower A>G background; testing an unmasked editing site against that lower background
makes it look significant. The error runs in the direction that manufactures calls, so this is
not a matter of discipline: `cluster_pon.py` records the masks it used and
`cluster_betabinom.py test --pon` refuses to run unless the same masks are supplied by name.

On the calling side the mask takes positions out of play rather than changing their background.
A masked row is emitted with `bb_masked` naming the mask, no `bb_class`, and p = 1.0: uncallable,
because the only honest alternative -- testing it against a background that deliberately excluded
its own error process -- runs in the direction that manufactures calls.

The share this removes is substantial. Counting only rows that have coverage and at least one alt observation -- the rows that would otherwise have
been tested -- the mask takes out 3,004 of 14,782 in the POOLED all-cells table (20.3%), 2,259 of
8,731 in CD14_Mono (25.9%), 796 of 3,997 in CD16_Mono (19.9%), and 12-14% in the thinly covered
clusters. That denominator matters: covered rows alone would be 14,802 for POOLED, most of them
carrying no alt at all and so never callable regardless, and "masked share of rows that were
tested" is zero by construction, since a masked row is never tested. Either would make the mask
look inert.

Through to the end classification, nothing masked is called: across both ablation arms, **0 of the
3,004 masked positions carry a `SOMATIC_*` class**. That is worth stating as a measurement rather
than a design claim, because the joint classifier has a `--rescue_min_alt 3` path that does not
consult the p-value, and it would be the place where "masked means uncallable" could quietly stop
being true.

> **Superseded on branch `cluster-guided-variant-calling`, 2026-12-13.** The two paragraphs above
> describe behaviour this branch has changed, and both of their measurements have been re-taken.
> Masked positions are now **tested**, not forced to `p = 1.0`: masking is a training-side device,
> and refusing to test the sites most likely to carry editing sent them to `INDETERMINATE` or
> `NO_EVIDENCE` while `RNA_EDITING_LIKE` went only to positions the catalogue had never heard of.
> Measured after the change: `RNA_EDITING_LIKE` 9 -> 382, `NO_EVIDENCE` 594 -> 145.
>
> "0 of 3,004" no longer holds either. **1 of the 3,004 reaches `SOMATIC_TRUNCAL`**
> (`chr22:22712954 A>C`). The cause is that `load_mask_positions` keys on position while the
> `RNAEDIT` annotation keys on position and allele, so 11 masked positions carry no editing
> annotation and bypass the classifier's editing branch; REDIportal lists the A>G at that site and
> the observed variant is A>C, which is not editing. The same positional keying also discards
> ~64,000 training rows that are not A>G or T>C at all. Both are fixed by making the mask
> allele-specific, which is proposed and not yet implemented.
>
> What has **not** changed: `cluster_betabinom.py test --pon` still requires the training masks by
> name. `bb_masked` and the mask/annotation consistency check both need the mask supplied, so it
> stays required rather than becoming provenance-only.

Germline masking turned out not to be needed. dbSNP-common and gnomAD together move every
well-populated class by under 5%, because the alt-fraction filter was already excluding real
variation. This mattered to check: at `background_rate_denominator 1` every locus is sampled, so
germline sites are no longer kept out of training by simply not being drawn, and the alt-fraction
filter is doing that job alone.

### What the per-class split changes in the calls

A spread of 16.3x between classes is a property of the fit, not of the output. The question that
decides whether the split is worth its twelve parameters is how many end classifications move, so
the whole pipeline was run twice over the same 13 recounted cluster tables, with the same PoN, the
same REDIportal mask and the same thresholds. The only difference is `--pon_use_pooled`, which
replaces the twelve rates with the single pooled one at test time.

| CLUSTER_CLASS | per-class | one pooled rate |
|---|---|---|
| INDETERMINATE | 12,104 | 12,108 |
| GERMLINE | 1,780 | 1,780 |
| NO_EVIDENCE | 594 | 543 |
| SOMATIC_SUBCLONAL | 240 | 284 |
| SOMATIC_TRUNCAL | 99 | 102 |
| SHARED_LOW_VAF | 26 | 26 |
| RNA_EDITING_LIKE | 9 | 9 |

78 of 14,852 variants change class, 0.53%, and they move almost all one way: 58 go
`NO_EVIDENCE -> SOMATIC_SUBCLONAL` when the model is collapsed to one rate, against 11 in the
other direction, 4 `SOMATIC_SUBCLONAL -> SOMATIC_TRUNCAL`, 4 `NO_EVIDENCE -> INDETERMINATE` and 1
`SOMATIC_TRUNCAL -> SOMATIC_SUBCLONAL`.

Somatic calls total 339 per-class against 386 pooled, and the ti/tv split of the difference is
clean to the variant. Of the 58 somatic calls present only in the pooled arm, **all 58 are
transitions**. Of the 11 present only in the per-class arm, **all 11 are transversions**. Nothing
mixes. The transversion share of somatic calls accordingly rises from 23.1% (89/386) to 29.5%
(100/339).

That is the section title measured on output rather than on parameters: a single rate is set by the
transition-dominated bulk, so it is too lenient for transitions -- it invents 58 transition calls --
and too strict for transversions -- it suppresses 11 real-looking transversion calls. Wrong in both
directions at once, and the two directions do not overlap at all.

GERMLINE, SHARED_LOW_VAF and RNA_EDITING_LIKE are identical in both arms, which is the control:
those classifications are decided by allele fraction, cross-cluster sharing and the editing
annotation, not by the background p-value, so the background model should not be able to touch
them, and it does not.

**Why only 0.53% moves.** `min_alt_cells = 2` is a hard floor, so neither model can act until it
demands three or more alt cells. The depth at which each class first demands that, at
`alpha_level 0.001`:

| class | crossing depth | class | crossing depth |
|---|---|---|---|
| C>T | 117 | A>T | 392 |
| G>A | 120 | T>G | 409 |
| A>G | 133 | T>A | 476 |
| T>C | 143 | G>C | 513 |
| C>A | 335 | C>G | 545 |
| G>T | 367 | A>C | 658 |

Below depth 117 nothing the model says can matter, in any class. The single pooled rate crosses at
208, which is the per-class finding in one number: pooling puts every class at one crossing depth,
between the transitions' 117-143 and the transversions' 335-658, so it is simultaneously too
lenient for the four transitions and too strict for the eight transversions, over a stretch of
depth several hundred wide.

The ceiling on the ablation is not that table, though -- it is the set of variants where the two
models actually demand different evidence. Taking each classified row's depth and comparing
`max(2, k)` under its own class against `max(2, k)` under the pooled rate: 980 of 48,947 classified
rows differ (2.00%), and because a variant is tested in several clusters those rows concentrate
into **724 of 14,852 variants, 4.87%**. All 78 variants that changed class are inside that set --
zero outside -- so there is no second mechanism moving calls. Within the set where the choice can
matter, it changes the classification of 78 of 724, 10.8%.

The reach is set by depth, and median depth is 5. (An earlier note put this at 419 of 20,882 rows;
that was computed on the malformed recount tables described in the counter's `format_row` comment,
whose short rows made the row set smaller and the column reads unreliable. The figures here
supersede it.)

### The mean is estimable, the dispersion is not

A beta-binomial class has two parameters, and they are not equally knowable from the same rows.

- The **mean** is essentially total alt over total depth. Fitted means agree with the empirical
  rates to three digits.
- The **concentration** describes how much the per-position rate varies, which needs many
  positions that actually carry an alt.

Measured directly, by splitting the 26 million training positions into ten independent
subsamples and refitting each. A bootstrap would not answer this: it resamples the draw you
happen to hold and so reports variance conditional on it. Disjoint subsamples are genuinely
independent samples of the same process, so their spread is the estimator's own sampling
distribution. That distinction has already mattered here once, where a bootstrap hid a 35-fold
spread.

| class | alt obs per draw | mean, fold spread | concentration, fold spread |
|---|---|---|---|
| C>T | 749 | 1.2x | 2.7x |
| G>A | 733 | 1.1x | 2.5x |
| A>G | 565 | 1.1x | 2.2x |
| T>C | 457 | 1.1x | **1,542x** |
| C>A | 129 | 1.8x | **2.6e14x** |
| G>T | 107 | 1.5x | **4.2e15x** |
| A>T | 94 | 1.8x | **2.2e15x** |
| T>G | 81 | 1.5x | 2.8e6x |
| T>A | 64 | 1.3x | **8.0e14x** |
| G>C | 73 | 2.0x | **3.5e15x** |
| C>G | 62 | 1.8x | **1.7e13x** |
| A>C | 41 | 1.6x | **2.4e11x** |

Median across classes: **mean 1.48x, concentration 8.7e12x.**

The means are stable everywhere, including the thinnest class at 41 alt observations per draw. The
concentrations of the transversion classes are not merely imprecise -- they are unidentified, and
the fit escapes to the near-binomial limit (A>C has a median fitted concentration of 33.9 million
across draws). That failure is directional and dangerous: a binomial has thinner tails than the
beta-binomial it replaces, so the p-values come out too small and the test calls too much. It is
the same degeneracy already documented above for a single-cluster fit, reappearing per class.

Note what this means for reading a single fit. On the full data these same classes fitted
concentrations of 533 to 2922 -- entirely plausible numbers, with nothing on their face to suggest
a problem. Only resampling exposes that they will not reproduce.

So the shipped model gives each class **its own mean and one concentration shared by all**.
Per-class means are worth a great deal and the per-class dispersion is worth almost nothing: on
the full slice the shared-concentration model gains 14,221 log-likelihood units over pooling for
eleven extra parameters, while freeing the dispersions as well adds only 132 more for twelve
parameters -- 0.9% of the gain, bought with parameters that a tenfold split shows to be noise.

Three models are fitted and all are stored so the choice stays visible rather than asserted:
pooled, shared-concentration (`classes`, the recommended one), and free-where-possible
(`classes_hybrid_not_recommended`). All are scored on every class, because a model that declines
to fit the thin classes would otherwise appear to win by being scored on less data. A free fit
that lands above the near-binomial threshold is reported as unfitted with its reason, rather than
passed off as a fit.

This is deliberately **not** shrinkage of the rate toward a pooled mean. The pooled mean is
dominated by transitions, so pulling transversions toward it would restore the very over-taxing
the per-class model exists to remove. Shrink the dispersion, not the rate.

### What the shipped per-class Beta looks like

Taking A>G from the masked panel-of-normals as the worked example:

    alpha = 0.121051
    beta  = 994.596
    alpha + beta = 994.72       (the shared concentration, same for all twelve classes)
    mean  = 1.217e-04

Because alpha is far below 1, the Beta is J-shaped rather than bell-shaped, and the per-position
error rates it implies are spread across orders of magnitude:

| | implied per-position error rate |
|---|---|
| median position | 2.03e-06 |
| 75th percentile | 6.08e-05 |
| 90th percentile | 3.46e-04 |
| 95th percentile | 6.94e-04 |
| 99th percentile | 1.75e-03 |
| 99.9th percentile | 3.57e-03 |
| **mean** | **1.22e-04** |

The fitted Beta puts 45.9% of positions below 1e-6 and 3.0% above 1e-3.

**The mean is 60x the median and sits above the 75th percentile.** So "the A>G background rate is
1.2e-04" is a true statement about an average that describes almost no actual position: the rate
is carried by a minority of bad positions, and a model with one number cannot express that. This
is the same point as the jar of coins at the top of this document, now with the shipped parameters
attached to it.

These percentiles are *implied by the fitted Beta*, not observed. At a median depth of 5 cells no
individual position's rate is measurable at all, let alone to 2e-06; what the data constrains is
the aggregate count distribution, and the percentiles are that fit read back out.

### How much the concentration's own uncertainty costs

The shared concentration is a single fitted number and it is not pinned down. It moved from 459.02
to 994.72 on masking known editing sites alone, and the subsample work above shows that plausible
sub-threshold concentrations need not reproduce. The right claim is that the fit has **not
collapsed** to the binomial limit -- 994.72 is well inside the 1e4 diagnostic bound -- not that
the dispersion is precisely identified.

What that uncertainty costs, in the only currency that matters, is the depth at which the test
changes its mind. Holding each class's mean fixed and swapping only the concentration:

| class | crossing depth at 994.72 | at 459.02 | ratio |
|---|---|---|---|
| C>T | 117 | 86 | 1.36x |
| A>G | 133 | 97 | 1.37x |
| T>C | 143 | 105 | 1.36x |
| A>C | 658 | 542 | 1.21x |

(Crossing depth: the largest cell depth at which 2 alt cells still clears `alpha_level 0.001`.)

A factor of two in the concentration moves the crossing depth by about a third. That is a real
sensitivity and it should be quoted alongside the crossing depths rather than hidden, but it is
not the difference between a working model and a broken one -- and at median depth 5 it changes
nothing at all, because the floor decides those rows regardless.

### What is stored, and why that makes it extensible

The artifact holds **sufficient statistics**, not only fitted parameters: per class, the collapsed
table of (alt count, depth) to how many positions showed that pair. Those tables are everything
the beta-binomial likelihood ever sees, so a second sample is folded in by adding counts and
refitting -- no re-scanning of the first.

Verified rather than assumed, three ways:

- **Additive.** Merging two PoNs gives, element by element, the sum of their sufficient
  statistics for all twelve classes; total alt 2,058 + 9,065 = 11,123 and total depth
  33,932,243 + 141,570,654 = 175,502,897, both matching the merged artifact exactly.
- **Equivalent to a single build.** `merge(build A, build B)` and `build(A, B)` agree on the
  sufficient statistics for all twelve classes and on the fitted rates to five or more
  significant figures, the residual being optimizer noise in the thinnest class
  (1.170758e-05 against 1.170724e-05 for A>C).
- **Guarded.** `merge` refuses to pool PoNs differing in counting unit, filters or masks, each
  with a message naming the mismatch, rather than silently averaging incompatible models.

The concentration search holds each class's mean at its empirical rate and refines the means once
afterwards, which turned a nested optimization into a single one-dimensional search. Checked
against the nested version on the same data: fitted rates move by at most 0.02% and the
likelihood by 0.0007 out of 14,354.

### This is a per-class background model, and only becomes a panel of normals later

Trained on the sample it is applied to, this is a per-sample fit with per-class stratification
stored in a poolable format. It is not yet a panel of normals in the usual sense -- a background
built from many unrelated non-neoplastic samples -- and the calibration control is circular when the PoN has
already seen the positions being tested. `test --pon` detects that case by comparing the clusters
recorded in the PoN against the clusters being tested, and warns that the reported false-positive
rate is optimistic.

The second half of a real PoN, a list of recurrently artefactual sites, needs more donors than
one sample can provide. The format has a place for it and it is left empty rather than faked from
cross-cluster recurrence, which the classifier already uses and which would double-count.

### Per-cell capping, and why it belongs to calling rather than training

Molecules from one cell are not independent evidence: they share a reverse-transcription event,
an amplification history, and that cell's allele-specific expression. Counting them as separate
confirmations lets one cell assert a variant fifty times. Capping counts at most N molecules per
cell, in the numerator and the denominator together, so the fraction stays interpretable; cap 1
is exactly cell counting and an infinite cap is molecule counting.

On the training data the cap cannot act on the numerator at all. Of 1,067,780 training rows, **9**
have two or more alt molecules, and the cap reduces none of them -- the alt-fraction filter
structurally excludes any row where one cell could be holding three alt molecules. What the cap
changes in training is the denominator: 19.3% of rows at cap 2, 9.1% at cap 3.

So capping is a calling-side device. It appears in the training columns only so that both sides
are measured on the same scale, because fitting on uncapped depths and testing on capped ones
compares incompatible quantities.

Building the PoN four times, once per unit, shows the cap barely moves the bar either. The fitted
rates drop by about 10% from `cells` to `cap2` and by another 2% to `cap3`, but mean depth per row
rises in step, 21.81 to 24.63 to 25.28, and the two cancel. Comparing the smallest alt count that
reaches p < 0.001 over 12 classes at depths 10, 30, 100 and 300 -- 48 comparisons -- `cells` and
`cap2` differ in exactly one (T>C at depth 10, 2 versus 1), and `cap2` and `cap3` in none at all.
`molecules` differs in 9 of 48, and in both directions: it demands more at depth 300 for every
transition and less at depth 100 for C>G.

Two things follow. A cap between 2 and 3 is not a tuning knob for this data, so the choice can be
made on the independence argument rather than by scanning values. And the molecule unit's
difference is not evidence that molecules are better calibrated -- it is the fitted rate and the
observation count moving in opposite directions, as set out under open questions below. The counter emits `depth_cap2/alt_cap2` and
`depth_cap3/alt_cap3` alongside the cell and molecule columns; cap-1 identity with the cell
columns is asserted by unit test over 2,000 random tallies, along with monotonicity in the cap and
cap-infinity equalling the molecule count.

## Open questions

- `alpha = 0.0248` is very small, placing most of the Beta's mass near zero with a long tail. The
  shape says "most positions essentially never err, a few err a lot" rather than a smooth
  unimodal rate. It fits and it calibrates well; it has not been compared against a context-aware
  alternative (trinucleotide context, strand, position in read), which is the obvious next model.
- One pooled distribution per sample is the weakest form of this test. Per-locus background from a
  panel of normals is the upgrade, and is what the published method uses.
- Every threshold here (`alpha_level`, `max_alt_fraction`, `min_background_depth`) is an
  unvalidated default. Calibrating them needs a sample with matched WGS truth.
  `background_rate_denominator` is the one with a measurement attached: at 200 the fit is poorly
  determined, with a bootstrap 95% interval on alpha of [0.0115, 0.105] -- a factor of nine -- and
  on the depth where the test starts acting of [86, 262]. That band straddles exactly where
  low-VAF calls are decided, so the sampling density does matter, though not via the fixed
  threshold shift first claimed here. See the denominator section below.
- The model earns its place: switching the legacy single fit off raises somatic calls from 299 to
  464 while leaving the 1,782 database-backed germline calls untouched, and that fit could not act
  below about 130-150 depth. The per-class PoN that replaced it has a per-class limit instead, 117
  for C>T up to 658 for A>C, measured above; below those depths the significance bar is at or under
  the `min_alt_cells` floor of 2 and the floors decide alone. The two sets of numbers come from
  different models and are not comparable term by term. Since median depth is 5, most candidates are decided without the model
  contributing anything. The upgrades that would extend its reach downward are per-locus
  background from a panel of normals and trinucleotide context -- both sharpen the null where
  depth is thin, which is where it is currently silent.
- Going back to molecules is **not** the answer to the cells unit being slightly less stringent.
  Molecules overstate evidence per observation, because non-independent draws counted as
  independent give tail probabilities that are too small; molecules also supply many more
  observations, so the fitted per-molecule error rate is tiny and the bar in absolute counts lands
  higher. The molecule unit's apparent stringency is the second effect outweighing the first -- an
  accident of the arithmetic that would not survive a change in sequencing depth or UMI
  duplication rate, since both effects scale with those in opposite directions.

## Provenance

The beta-binomial background model is the method described for SComatic by Muyas et al., "De novo
detection of somatic mutations in high-throughput single-cell profiling data sets", Nat Biotechnol
2024, doi 10.1038/s41587-023-01863-z. The code here is our own implementation of that method.

## Code

| what | where |
|---|---|
| background collection, fit, test | `src/cluster_betabinom.py` |
| per-cluster molecule and cell tallies | `src/cluster_allele_counts.py` |
| presence rule (`--min_alt_mol`, `--min_alt_cells`) | `src/cluster_joint_vcf.py` |
| `FitBackgroundModel`, `TestAgainstBackground` tasks | `WDL/ctat-mutations-DV-cluster-guided.wdl` |
| `CalibrationCheck` -- a second `call TestAgainstBackground`, run on the scan tables so it sees background rows | `WDL/ctat-mutations-DV-cluster-guided.wdl:375` |
