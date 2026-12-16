# Cluster-guided variant detection and annotation

Status: implemented; scope narrowed 2026-12-15 (see Scope).

## Goal
One run produces a joint VCF over a sample's cell clusters in which every variant carries
WHERE it was seen and with what evidence: per cluster, the molecule depth, alt molecules, allele
fraction, covering and alt-carrying cells, the background-test p-value and that cluster's own
DeepVariant FILTER; per site, which arm found it, whether the full-sample run called it PASS,
and the database and region annotations.

## Scope
This workflow does variant DETECTION and ANNOTATION only. Classifying variants as germline,
somatic, truncal or subclonal is a separate downstream analysis that reads the joint VCF, and
can also take a matched WGS germline VCF and an optional somatic VCF.

The workflow first shipped with a classifier built in (`CLUSTER_CLASS`, `CLUSTER_PATTERN`,
`RESCUE`). It was removed because its rules decide questions the downstream analysis is better
placed to answer, with truth data in hand. The sections below on classification heuristics, the
rescue flag and the power rule describe that removed classifier. They are kept as the starting
point for the downstream tool, and the code is in git history (commit `37173fa`,
`classify()` in `src/cluster_joint_vcf.py`).

What remains in this workflow is a detection rule per cluster: a cluster is marked as carrying a
variant (GT 0/1) when its alt molecule count is significant against the fitted background error
(`alpha_level`) and reaches `min_alt_mol` alt molecules in `min_alt_cells` cells.

COSMIC annotation has since been removed from the whole pipeline, because COSMIC's license does not
allow us to redistribute its data. Where later sections mention COSMIC identifiers or the
`annotate_cosmic_variants` step, they describe runs made before that removal.

## Why per-cluster calling at all
A variant confined to one cluster is diluted in the full-sample pileup and falls below the
caller's threshold. In internal benchmarks against matched WGS, DeepVariant's PASS rate at clear
somatic sites fell steeply as the target population's share of reads at the site dropped, while
germline sites were unaffected. Per-cluster calling recovers most of that loss.

## Shape

    full input BAM
      |
      +-- FULL ARM: existing ctat_mutations_DV workflow, unchanged
      |     -> pooled VCF (the germline backbone) + annotations + existing reports
      |
      +-- partition_bam_by_cell_cluster (borrowed from LRAA, BSD-3, Broad)
            -> one BAM + one cell list per cluster, index-aligned arrays
              |
              SCATTER 1, per cluster -- discovery (DV and the scan run alongside each other):
                call ctat_mutations_DV with annotate_variants=false, filter_cancer_variants=false
                  -> cluster DV VCF, and variant_calling_bam (the BAM DeepVariant actually saw)
                ClusterCandidateScan (new), on that same variant_calling_bam
                  -> candidate sites with any alt support, + a fixed background subsample
              |
              GATHER 1 -- the catalogue:
                union of (pooled DV sites U every cluster DV site U every scan site),
                left-normalized and split to biallelic  -> ONE sites-only VCF
              |
              SCATTER 2, per cluster AND the pooled BAM -- re-measurement:
                ClusterRecount (new): count EVERY union site in this BAM
                  -> one single-sample evidence VCF per cluster
              |
              GATHER 2:
                FitBetaBinomial (new)         -> alpha/beta from the BACKGROUND subsample
                annotate_variants_wf          -> annotate the SITES-ONLY vcf once
                TestAgainstBackground (new)   -> per-cluster significance
                BuildJointClusterVCF (new)    -> merge evidence, DeepVariant FILTERs and
                                                 annotations; clusters as samples

SCATTER 2 is not optional. If each cluster emitted only its own candidates, a site discovered in
cluster A would have no record in cluster B, and "40 reference reads" would be indistinguishable
from "no coverage" -- so n_tested, and therefore every sharing-based class, would be undefined.
This is LRAA's quant_only step: discover per cluster, merge the catalogue, then re-measure every
cluster against the merged catalogue.

Partition the RAW input BAM, not the variant-ready BAM: feeding a cluster BAM to the normal
preprocessing path is what internal benchmarking validated, and it gives each cluster its own
normalization rather than a cap computed on pooled coverage.

The per-cluster path is the EXISTING workflow called as a subworkflow, with annotate_variants and
filter_cancer_variants switched off -- not a hand-assembled copy of its preprocessing. That keeps
one definition of "how a BAM becomes variant-ready" and is the route internal benchmarking validated. Its
variant_calling_bam output is the BAM DeepVariant actually saw, and that is what SCATTER 2 recounts,
so the evidence and the calls refer to the same reads.

## Why a per-cluster pileup is affordable
These are RNA reads. A pysam pileup yields only COVERED columns, and scRNA coverage is confined
to expressed regions, so a "genome-wide" scan visits a few percent of the genome, not all of it.
That is what makes independent discovery (rather than only scoring DV's sites) practical here.

## The two tests, and where each runs
 - PER-CLUSTER (in the scatter): is this cluster's non-reference signal above the background
   error floor? Beta-binomial tail probability. This is the discovery step and what catches
   low-VAF variants DeepVariant misses.
 - CROSS-CLUSTER (in the gather): in how many clusters is it present, and in how many was it
   testable? This drives classification. It cannot run per cluster by construction.

## Calibration
Background error rate is fitted per run, from the sample's own data: BACKGROUND windows only
(candidate sites bias the rate upward), sites whose alt fraction is below a cutoff in both reads
and cells (drops germline). Fit pooled across clusters by default, with a per-cluster option;
clusters too small to fit fall back to the pooled fit. No external panel of normals is required,
so nothing patient-derived has to ship with the pipeline.

## Classification heuristics (label-free)
Per variant, from the joint evidence:
  n_tested   = clusters with enough depth to have SEEN the variant at the VAF observed elsewhere
               (not merely "has some coverage" -- see below)
  n_present  = clusters where the beta-binomial test is significant
  share      = n_present / n_tested

"Tested" must be power-aware, and powered for the RIGHT EVENT. If it only means "has coverage",
an under-covered germline variant that happens to show no alt reads in the thin clusters lands in
SOMATIC_TRUNCAL. So a cluster counts as tested at a site only if it had a reasonable probability of
meeting the whole presence rule -- at least `min_alt_mol` molecules in at least `min_alt_cells`
cells -- at the allele fraction seen where the variant IS present, capped at `max_assumed_vaf`.
Powering for "at least one alt read" instead is not a small difference: it misclassified over a
thousand known polymorphisms in this sample. See the measured section.

Sharing ALONE is not sufficient, in either direction:
  - Recurrent artefacts and paralog mismaps are significant in EVERY cluster and would be called
    GERMLINE. A real example from this sample's own data: chr3:141922051 G>A, VAF 0.21 in 13 of
    14 clusters -- shared, but a VAF nowhere near het and almost certainly a mismap or artefact.
    With no cohort panel of normals available we cannot filter these, so they get their OWN class.
  - Hence GERMLINE additionally requires an allele fraction consistent with carrying one or two
    copies: het (~0.5) or hom (~1.0). Being PASS in the full-sample run does NOT count as that
    corroboration, and is recorded without affecting the class. DeepVariant is a genotyper with no
    notion of somatic or artefactual; its list is overwhelmingly germline but it also calls
    recurrent artefacts, which is the premise this workflow rests on. chr3:141922051 above is PASS
    in the full-sample run, so any rule that accepted that as evidence would misclassify it.

Classes:
  GERMLINE             present wherever testable AND het/hom-consistent allele fraction, or a
                       known common polymorphism (see the database-origin section below)
  SHARED_LOW_VAF       present in most/all tested clusters but at a VAF inconsistent with het or
                       hom -> recurrent artefact, paralog mismap, or shared editing. NOT somatic.
  SOMATIC_TRUNCAL      present in several clusters but a clear minority of those tested, and not a
                       known polymorphism -> consistent with a clone spanning clusters
  SOMATIC_SUBCLONAL    present in one (or very few) cluster(s), not a known polymorphism
  RNA_EDITING_LIKE     A>G / T>C on the transcribed strand, shared across many clusters, or on the
                       editing list
  INDETERMINATE        too few clusters testable to decide

Three fields are written SEPARATELY, so a downstream user can disagree with our thresholds
without rerunning anything:
  CLUSTER_PATTERN  the raw sharing pattern (n_present / n_tested and which clusters)
  CLUSTER_CLASS    the final class above
  per-cluster counts in FORMAT (depth, alt, cells, molecules, VAF, p-value)

Coverage-independent evidence is applied FIRST. Database identity classifies regardless of depth,
which is why those filters retain nearly all true somatic sites while removing most germline ones;
cluster sharing is only consulted where depth supports a conclusion. This is why INDETERMINATE must
exist: at expressed somatic sites in internal benchmarks, typically only about one NON-target cell
type covered the site, with a handful of reads, which cannot establish absence.

## Rescue flag
The one label with measured precision in internal benchmarks is the "rescue" rule: cluster-PASS,
not pooled-PASS, past the germline-resource filters, >= 3 variant reads and QUAL >= 20 (most
such calls were WGS-confirmed). The fields it needs (pooled PASS, cluster PASS, QUAL,
alt reads) are emitted and a RESCUE flag is set, with the caveat that the cohort panel-of-normals
term of the original rule is not available for a single sample.

## Count unit
Counts are reported as reads, MOLECULES (distinct cell barcode + UMI) and CELLS (distinct cell
barcode). The beta-binomial is fitted and tested on MOLECULES, because PCR duplicates inflate read
counts and would make the error model look tighter than it is. The scan is SNV-only; indels carry
DeepVariant evidence only.

Coverage-independent evidence is applied FIRST. Database identity classifies regardless of
depth, which is why those filters retain nearly all true somatic sites while removing most
germline ones; cluster sharing is only consulted where depth supports a conclusion. This is why
INDETERMINATE must exist: at expressed somatic sites in internal benchmarks, typically only about
one NON-target cell type covered the site, with a handful of reads, which cannot establish absence.

## Deliberate non-goals
 - No mappability mask that deletes repeats: a substantial fraction of expressed somatic sites
   in internal benchmarks lie in RepeatMasker elements. Repeats are FLAGGED, not removed.
 - RNA editing is CLASSIFIED, not subtracted. Known editing sites are an output we want, not
   noise to be removed, so they stay in and are labelled.
 - No irreversible pruning. Everything reaches the joint VCF with annotations, so downstream
   analysis can interpret it without rerunning the callers.

## Provenance
 - Partitioning: LRAA (MethodsDev/LongReadAlignmentAssembler), BSD-3-Clause, Broad Institute.
   Script and WDL task borrowed with attribution.
 - Beta-binomial background model: the method is from SComatic (Muyas et al., "De novo
   detection of somatic mutations in high-throughput single-cell profiling data sets",
   Nat Biotechnol 2024, doi 10.1038/s41587-023-01863-z, Methods "Detecting potential somatic
   SNVs"). The code here is our own implementation of that method.
 - Evidence thresholds and the dilution result: internal benchmarks.

## Implementation

| piece | file |
|---|---|
| orchestration | `WDL/ctat-mutations-DV-cluster-guided.wdl` |
| partitioning | `src/partition_bam_by_cell_cluster.py` (from LRAA, BSD-3, Broad) |
| per-cluster counting, both passes | `src/cluster_allele_counts.py` |
| error model: fit and test | `src/cluster_betabinom.py`, explained in [BETA_BINOMIAL_BACKGROUND_MODEL.md](BETA_BINOMIAL_BACKGROUND_MODEL.md) |
| union catalogue, joint VCF | `src/cluster_joint_vcf.py` |

The counter runs in two tiers because a Python loop over every aligned base does not scale: the
first version took over nine minutes for ONE cluster on five contigs. Tier 1 selects positions
with htslib's own base counting plus numpy and touches no Python per read; tier 2 does the exact
molecule and cell tally only at selected positions. Same work, 72 seconds.

## Measured on the PB_PBMC_5p sample, 2026-12-11

Test slice: chr20 + chr22 whole plus three control loci, 1.5M reads, 14 clusters.
Reference GRCh38_no_alt; contig names and lengths checked against the BAM.

- **Partitioning:** 14 clusters in 5 s. 1,321,772 of 1,500,870 reads assigned (88.1%), matching
  the 87.8% barcode overlap measured independently from the existing single-cell report.
- **Coverage:** 8.0M covered bases out of ~115 Mb scanned, i.e. **7%**. This is what makes a
  genome-wide per-cluster scan affordable: RNA coverage is confined to expressed regions, so the
  scan visits a few percent of the genome rather than all of it.
- **Discovery:** the scan nominated 4,807 sites the full-sample caller never called, and
  independently corroborated 5,395 that it did, against 5,983 the caller found alone -- a
  catalogue of 16,185 where the full-sample run alone gives 11,378, a 42% increase. The
  `FOUND_IN` field in the catalogue records which arm nominated each site.
- **Error model, pooled over 14 clusters:** alpha 0.0248, beta 432.8 from 130,410 background
  positions; model error rate 5.73e-05 against an empirical 5.51e-05.
- **Calibration:** 115 of 135,990 background rows across all 14 clusters reach p < 0.001, a rate
  of **0.0846% against a nominal 0.1%**, so the test is very slightly conservative (0.85x). Rows
  the full-sample caller already called are excluded first, because hash-selected background
  positions include real variants at the population rate -- the top "background" hits in this
  sample were heterozygous and homozygous germline sites, which makes a correctly calibrated model
  look broken. The tool measures and reports this per run (`--qc_json`), on the scan tables, which
  are the only tables carrying background positions.

  An earlier figure of 0.129% here came from fitting one cluster on one chromosome. That fit was
  degenerate (see below); it was the fit that was wrong, not the calibration.

  This number says the test's p-values mean what they claim. It does NOT bound the false-positive
  count, because the scan tests tens of millions of positions: see the negative-control section.

### The power rule has to match the presence rule
A cluster counts as *tested* for a variant only if it had a real chance of showing it. Getting that
probability wrong is the difference between a sharing pattern that reflects biology and one that
reflects read depth, and three separate mistakes all pushed inherited variants into the somatic
classes:

1. **Power measured the wrong event.** It used P(at least one alt read), while being called
   *present* requires at least 2 alt molecules in at least 2 cells. At 3 molecules a true
   heterozygous site yields one alt read 88% of the time but two alt reads only 50% of the time.
   Power is now the probability of clearing both thresholds, a binomial tail at each, with the
   limiting one deciding.
2. **The assumed allele fraction was inflated.** It was the median fraction over clusters selected
   for carrying the variant, so at a homozygous site it was 1.0 -- and at 1.0 a cluster with two
   molecules looks perfectly powered. It is now capped at `max_assumed_vaf`, default 0.5, the
   fraction a single inherited copy gives.
3. **The thresholds contradicted each other.** "Tested" allowed each cluster a 1 - 0.8 chance of
   missing the variant, while SHARED_ALL demanded it be present in 90% of them. With three tested
   clusters each allowed to miss a fifth of the time, the chance at least one does is 51%, yet 2 of
   3 is 67% and fails the 90% bar. The absences are now judged together: if every tested cluster
   that came up empty could plausibly have missed it at once (joint probability at least
   `shared_miss_prob`, default 0.05), the variant counts as shared by all.

Measured against the sites dbSNP or gnomAD already knows are polymorphic -- which are inherited
whatever else is true of them, and so should come out SHARED_ALL:

| | first version | + presence-matched power | + all three fixes |
|---|---|---|---|
| known-polymorphic called CLUSTER_SPECIFIC | 1,112 | 122 | **8** |
| known-polymorphic called SHARED_SUBSET | 1,925 | 472 | 41 |
| known-polymorphic SHARED_ALL, of those testable | 4.4% | 70% | **97.1%** |
| SOMATIC_SUBCLONAL total | 2,215 | 403 | 207 |
| SOMATIC_TRUNCAL total | 705 | 377 | 96 |

Most sites remain untestable: on a slice of a 5' single-cell library most positions lack the depth
in three clusters to support any statement, and the workflow says so rather than guessing.

This mattered because annotation hid it. Known sites get rescued to GERMLINE by their database
entry whatever their pattern, so the three depth-insensitive controls below could not see any of
it. The variants this workflow exists to find are the ones no database lists, and they get no such
rescue -- so with the wrong power rule, truncal versus subclonal would have tracked sequencing
depth.

### Controls (all pass)
Taken from an independent cluster x variant matrix built earlier from the existing single-cell
report, so the expected answers were fixed before this code existed.

| locus | per-cluster evidence | expected | got |
|---|---|---|---|
| chr9:114592585 A>C | present 13/13, median VAF 0.516 | GERMLINE | GERMLINE |
| chr5:69578794 C>T | present 11/12, median VAF 1.000 | GERMLINE | GERMLINE |
| chr3:141922051 G>A | present 10/10, median VAF 0.222 | NOT germline | SHARED_LOW_VAF |

The third is the one that matters. It is PASS in the full-sample DeepVariant run and significant
in every tested cluster, so any rule that treats "shared everywhere" or "the full-sample caller
agreed" as germline evidence puts it in GERMLINE. An allele fraction of a fifth in every cell type
is not a genotype. An earlier version of the classifier failed this control for exactly that
reason, which is why POOLED_PASS is recorded but never promotes a variant to GERMLINE.

### Full chain, with the union annotated for real
`annotate_variants_wf` was run under miniwdl on the actual 16,185-site catalogue -- the first time
a hand-made sites-only VCF has been put through a subworkflow written for DeepVariant output.
16,185 records in, 16,185 out; 10,228 picked up an rs number, 10,520 a gnomAD frequency, 2,980 an
RNA-editing record, 1,124 a COSMIC identifier. Rebuilding the joint VCF on that:

| class | count |
|---|---|
| GERMLINE | 1,784 |
| INDETERMINATE | 12,133 |
| RNA_EDITING_LIKE | 381 |
| SOMATIC_SUBCLONAL | 207 |
| SOMATIC_TRUNCAL | 96 |
| SHARED_LOW_VAF | 25 |
| NO_EVIDENCE | 200 |

### Read the 303 somatic calls as a negative control, and they fail it
This is a normal blood sample. It should yield almost no somatic variants, and 303 over roughly
3.7% of the genome extrapolates to something like eight thousand genome-wide. Most are therefore
false positives, and saying so is more useful than the headline that the count fell from 4,863.

The calibration figure does not bound this and should not be read as if it did. 135,990 background
rows sampled at one position in 200 implies about 27 million rows scanned, so roughly 23,000 would
clear p < 0.001 by chance alone. What keeps the output to hundreds rather than tens of thousands is
the requirement of at least 2 alt molecules in at least 2 distinct cells, not the p-value.

Support behind the 303, counting alt molecules in the carrying cluster:

| alt molecules | calls | |
|---|---|---|
| 2 | 66 | 22% |
| 3 | 55 | 18% |
| 4 | 29 | 10% |
| 5 | 29 | 10% |
| 6 or more | 124 | 41% |

Raising `min_alt_mol` leaves 237 at 3, 182 at 4, 153 at 5. So the thinly-supported tail is real but
is not the whole story: 41% of these calls rest on six or more molecules, which no simple count
threshold will remove. Those will be some mixture of inherited variants absent from the databases,
editing sites absent from the editing catalogue, mismapping at paralogues, and -- since clonal
haematopoiesis in normal blood is real -- possibly a few true positives. Separating them needs
orthogonal evidence. Until that is done, the somatic classes should be read as a candidate list,
not a call set.

### Annotations are load-bearing
Classifying the same evidence with and without the site annotations:

| class | no annotations | with annotations |
|---|---|---|
| GERMLINE | 452 | 3,484 |
| SOMATIC_TRUNCAL | 2,648 | 705 |
| SOMATIC_SUBCLONAL | 2,215 | 1,090 |

Both columns predate the power fixes and the full annotation of the catalogue, so neither is the
current output; what they show is the size of the effect of annotating at all. The current numbers
are in the full-chain table above.

Annotation moved about 3,000 variants out of the somatic classes. This is the "coverage-independent
evidence first" rule paying off, and it is why the workflow annotates the UNION catalogue rather
than only the full-sample calls: of the somatic-classified variants left in the test above, 96.5%
sit at scan-discovered positions that the pre-existing full-sample annotation never covered. In the
workflow those positions are annotated too. The residual at annotated positions was 62.

### Known-degenerate fit
With too few background positions the maximum-likelihood fit loses its overdispersion and collapses
towards a binomial, whose thinner tails make the test call too much. One cluster on one chromosome
(4,964 positions) fitted alpha 1.2e4 / beta 5.1e8 -- concentration 5e8, no overdispersion -- where
the same data pooled over 14 clusters fitted alpha 0.025 / beta 433. The fit now reports its
concentration and warns when this happens, and the workflow pools the fit across clusters by
default (`fit_per_cluster = false`).

## Portability fixes made along the way
Two tasks wrote into their own input directory, which works only under a runner that localizes
inputs as writable copies. Both blocked local miniwdl/apptainer runs with
"Device or resource busy" and were worked around there with `--copy-input-files-for`.
- `CreateBamIndex` ran `samtools index <input_bam>`, writing the index beside the read-only input,
  then moved it. Now `samtools index -o`.
- `rename_vcf` moved its input VCF, and addressed the index as `<input_vcf>.tbi` although
  `input_vcf_index` is declared for that purpose. Now copies, and uses the declared input.

## Database membership is not a statement about origin
dbSNP catalogues observed variation of any origin, and recurrent cancer hotspots are observed
often enough to carry rs numbers: BRAF V600E, and the IDH1 and KRAS hotspots, all have them. A
rule that promotes any rs-numbered site to GERMLINE would therefore discard subclonal drivers from
the top of the list they belong on. So the databases are read for what they say about origin:

- **gnomAD allele frequency** is a statement about inheritance. At or above `common_af` it decides
  the call, whatever else is annotated -- a variant carried by 1% of the population is not a
  tumour's doing.
- **dbSNP `SAO`** states origin directly: 1 germline, 2 somatic, 3 both.
- **COSMIC membership** is a statement about somatic observation in tumours.

A site flagged somatic by `SAO` or COSMIC, unknown to gnomAD, and confined to part of the sample
is not promoted on its rs number; it keeps the somatic class its pattern implies.

| site | pattern | class |
|---|---|---|
| COSMIC hotspot, rs number, absent from gnomAD | CLUSTER_SPECIFIC | SOMATIC_SUBCLONAL |
| the same site at gnomAD AF 0.12 | CLUSTER_SPECIFIC | GERMLINE |
| plain dbSNP SNP, `SAO=1`, no somatic flag | CLUSTER_SPECIFIC | GERMLINE |

## What has been executed
Every new task has been run under miniwdl against the dev image, which is where command blocks are
actually tested -- `miniwdl check` validates none of their contents.

| task | result |
|---|---|
| `PartitionBamByCellCluster` | header row detected and stripped; Platelet (23 cells) and T_cm_Act_VDJp_1 (12) dropped by `min_cells_per_cluster`; BAMs indexed; name, BAM and index arrays all aligned |

| `ClusterAlleleScan` | ok |
| `BuildUnionSites` | ok |
| `FitBackgroundModel` | ok |
| `ClusterAlleleRecount` | ok |
| `TestAgainstBackground` | ok, and its calibration output is non-empty when given a scan table |
| `BuildJointClusterVCF` | ok |
| `annotate_variants_wf` on the union catalogue | ok, 16,185 in and out, every annotation step included |

The two dropped clusters are the smallest, and also the two that yielded fewest scan candidates
when they were included -- 114 for Platelet and 80 for T_cm_Act_VDJp_1, against 395 for the next
smallest and several thousand for the large ones. That is consistent with 25 cells being around
the point where a cluster stops contributing, but it does not establish 25 as the right cut: the
default remains a guess.

The counter is fed `variant_calling_bam`, not the raw partition output, so the cell and molecule
tags have to survive preprocessing. Checked on the existing Terra run's `variant-ready.bam`: CB and
UB present on 2,000 of 2,000 reads, and no XM at all -- which is why `umi_bam_tag` defaults to UB
here rather than to the workflow-wide XM.

## The sites-only VCF has to be a valid VCF
Writing the catalogue with `.` in the INFO column looked harmless and was not. The annotation
chain APPENDS to whatever INFO it finds, so `.` became `.;Entropy=1.449` one step later, and the
next tool to parse that read `.` as a tag name and stopped:

    [W::vcf_parse_info] INFO '.' is not defined in the header, assuming Type=String
    [W::bcf_hrec_check] Invalid tag name: "."
    Encountered an error, cannot proceed.

That aborted `annotate_cosmic_variants` on 2,309 of 16,170 records. The first diagnosis written
here blamed the genome library's COSMIC file, whose header does declare INFO fields without the
required `Number` key -- true, but not the cause, and htslib tolerates it. Writing a declared
`FOUND_IN` field instead of `.` fixed it: the chain now completes with COSMIC on, annotating 1,124
sites with a COSMIC identifier and 1,066 with FATHMM.

Fixing the writer was only half of it. The appending is itself the defect, and it is in the
annotators, not in their input -- the same failure came back from stock DeepVariant output in the
first full run. See "An annotator appended to a \".\" INFO column" below.

`FOUND_IN` also records which arm nominated each site, which is worth having:

| FOUND_IN | sites |
|---|---|
| pooled only | 5,983 |
| pooled and scan | 5,395 |
| scan only | 4,807 |

The same class of defect was then found in the joint VCF by reading it with `bcftools` rather than
with awk and tabix. It declared no `##contig` lines and none of the annotation fields it carries
over, so every record drew a warning and `gnomad_AF` and the rest were read as untyped strings --
a numeric filter would have compared strings. `build` now copies the contig and INFO declarations
from the annotated catalogue, and `bcftools view` reports no warnings.

The lesson for both: validate a generated VCF with a tool that enforces the spec. awk and tabix
read these files without complaint.

## A known asymmetry
`NormalizeBam` caps coverage at `normalize_max_cov_level` (1000x by default), and each arm is capped
independently: the full-sample arm caps the whole sample, while each cluster arm caps only its own
cluster. At a position deep enough to be capped in the pooled arm, the summed cluster depths can
therefore exceed the pooled depth. This does not affect the cluster-to-cluster sharing pattern,
which is what classification reads, and pooled depth is reported but never used to promote a
variant -- but pooled and per-cluster allele fractions are not strictly comparable at very deep
positions, and anything added later that compares them will need to account for it.

## Indels enter the catalogue but are not classified
The counter is SNV-only: it tallies A, C, G and T at a position. Indels called by either
DeepVariant arm still reach the catalogue and still get annotated -- 1,359 of the 16,185 sites --
but they carry no per-cluster counts, so they do not appear in the joint VCF, which holds 14,826
records, all SNVs. They are dropped silently today. Either classify them from the callers'
genotypes alone or exclude them from the catalogue explicitly; leaving them to vanish between the
two is the one thing not to keep.

## An annotator appended to a "." INFO column and killed the first full run

The first attempt at the assembled graph (2026-12-11 16:52, 12 clusters) ran for ten hours and
died in `annotate_cosmic_variants` inside the **full-sample** arm, which is stock
`ctat_mutations_DV` and contains none of the new code:

    [W::vcf_parse_info] INFO '.' is not defined in the header, assuming Type=String
    [W::bcf_hrec_check] Invalid tag name: "."
    Encountered an error, cannot proceed.

DeepVariant writes no INFO fields, so every one of the 11,311 PASS records carried INFO = `.`,
the missing-value token. That is legal on its own. dbSNP and gnomAD are applied with
`bcftools annotate`, which replaces the `.` when it adds a key, but three python annotators
appended to the column as a string:

    src/annotate_repeats.py:77                  vals[7] += ";RPT={}"
    src/annotate_entropy_n_homopolymers.py:195  vals[7] += ";Homopolymer=1"
    src/annotate_entropy_n_homopolymers.py:198  vals[7] += ";Entropy={}"
    src/annotate_exon_splice_proximity.py:124   vals[7] += ";SPLICEADJ={}"

A record still at `.` became `.;Entropy=1.449`. htslib then reads the leading `.` as an INFO
key, registers a header record with ID=`.`, and `bcf_hrec_check` rejects the name, which is
fatal to the next `bcftools annotate`. 626 of 11,373 records were affected, and they are exactly
those absent from both dbSNP and gnomAD, i.e. the novel variants this workflow exists to find.

This is the same defect met earlier from the `sites` writer and fixed there with `FOUND_IN`.
The conclusion drawn at the time, that the stock chain was clean, was wrong: same defect,
different producer.

### Why it had never fired

`snpEff` runs at line 124 of `annotate_variants.wdl`, ahead of every appending annotator, and
puts `ANN=` on every record, replacing the `.`. With the production default `incl_snpEff=true`
the column is never still `.` when `annotate_repeats` runs, so the bug stays latent. The test
inputs here set `incl_snpEff=false` to save runtime, which removed the thing that had been
accidentally protecting the chain. The released pipeline is not broken; this configuration
exposed a real fragility in it, since valid output should not depend on snpEff being enabled.

### Fix

`add_info_entry(info, entry)` in `ctat_util`, which treats `None`, `""` and `"."` as empty, used
at all four sites. The guard cannot change behaviour for a record whose INFO is already
non-empty, so the snpEff-enabled path is unaffected by construction.

`ctat_util` exists **twice**, as `src/ctat_util.py` and `PyLib/ctat_util.py`, and the two copies
already differed in whitespace before this change. `annotate_entropy_n_homopolymers.py` inserts
`../PyLib` at `sys.path[0]` and gets that copy; `annotate_repeats.py`,
`annotate_exon_splice_proximity.py` and `groom_vcf.py` have no path manipulation and get the one
beside the script. Patching only `src/` produced

    AttributeError: module 'ctat_util' has no attribute 'add_info_entry'

from the entropy step. The helper is now in both copies, with a comment in each saying to keep
them in sync.

### Verified on the input that triggered it

The annotation chain was run alone on the 11,311-record DeepVariant PASS VCF from the failed
run -- every record INFO = `.`, the worst case -- in the same `incl_snpEff=false`,
`incl_cosmic=true` configuration. It completes, and at no step does any record carry `.` as one
element among several:

    norm.groom.sorted       illegal 0   dot-alone 11373
    dbsnp                   illegal 0   dot-alone  1404
    gnomad                  illegal 0   dot-alone   809
    rna_editing             illegal 0   dot-alone   626
    annot_repeats           illegal 0   dot-alone   254
    homopolymer             illegal 0   dot-alone     0
    annot_cosmic            illegal 0   dot-alone     0
    annotated (final)       illegal 0   dot-alone     0

11,373 records out, COSMIC applied to 1,020, and `bcftools view` reads the result with no
warnings. Counting `.` alone separately matters: that form is valid, and an audit that conflates
the two reports a failure where there is none.

## The waiter that watched itself, three times

`pgrep -f "miniwdl run.*cluster-guided.wdl"` matches any process whose command line contains that
text, including the waiting shell itself. A background waiter built on it blocked forever on a
run that had already failed, and reported no error for four hours. Adding the usual
`[m]iniwdl` bracket stops `pgrep` matching its own pattern but not the surrounding shell, so the
second attempt failed the same way. The same mistake killed this session's shell earlier with
`pkill -f`.

Wait on the process id instead, which does no pattern matching at all:

    PID=$(cat mwdl_full2.pid)
    while kill -0 "$PID" 2>/dev/null; do sleep 60; done

## The dev image is not rebuilt by editing the tree

Tasks run `/usr/local/src/ctat-mutations/src/...` inside the container, so an edit under `src/`
changes nothing until the image is rebuilt. Checked by md5 against the repo rather than assumed,
which caught `cluster_joint_vcf.py` in the image predating the `vcf_contig_lines` and
`vcf_header_lines` additions -- the very functions that make the joint VCF declare its contigs
and INFO keys. Had the ten-hour run reached the end it would have produced the uncorrected joint
VCF. The dev Dockerfile now copies both `ctat_util` copies and the three patched annotators, and
the image is verified file-by-file against the repo after every build.

## The per-cluster arms were serialised by a CPU reservation that ignored the shard count

The first full run completed its nine DeepVariant arms strictly one at a time, at almost exactly
one per hour:

    17:52  19:53  20:50  21:48  22:46  23:44  00:45  01:41  02:39

`DeepVariant_cpu` declared `Int cpu = 18` and `Float memory = 36` as fixed constants, independent
of `num_shards`. With `deepvariant_shards = 4` each task therefore reserved 18 cores -- clamped by
miniwdl to the host's 16, logged as

    WARNING runtime.cpu adjusted to host limit :: original: 18, adjusted: 16

so one task occupied the whole machine while using four cores, and 36 GB of a 62 GB host made the
memory reservation serialising on its own. 13 DeepVariant runs at ~58 minutes each is about 12.5
hours of wall clock for work that fits in roughly a quarter of that.

Both reservations now scale with the shards requested:

    Int cpu = num_shards
    Float memory = 2.0 * num_shards

chosen so that the default `num_shards = 18` still yields exactly 18 cores and 36 GB. The
production request is unchanged; a caller asking for fewer shards now frees the rest of the host
instead of reserving it idle. On Terra each arm gets its own VM, so this showed up only locally,
but the same mismatch means a 4-shard arm there pays for an 18-core machine. Measured effect: four
concurrent DeepVariant containers instead of one, and no host-limit warnings.

`DeepVariant_gpu` has the same two constants and is left alone, being untestable here.

Caveat on the memory formula: 2 GB per shard reproduces the one datapoint the repository
provides, the existing 18/36 pair. DeepVariant's footprint depends on model and region as well as
shard count, so a caller asking for very few shards on a large sample may want to set `memory`
explicitly rather than trust the proportion.

### The allele scan is cheap, as claimed

The same timings settle a question the design left open. Every completed `ClusterAlleleScan` ran
in under a minute (20:50 to 20:51, 21:48 to 21:49), against ~58 minutes for the DeepVariant arm
beside it. The per-cluster pileup is not a meaningful part of the cost; the arms are.

## The power rule and the significance bar agree, but only because of the VAF floor

`detection_power()` promises "the probability of clearing the same bars that decide present", and
it computes the probability of clearing two of them: `min_alt_mol` and `min_alt_cells`, both 2.
Presence has a third bar it does not model -- the beta-binomial p-value under `alpha_level`. That
bar is not fixed at 2; it rises with depth, because deeper coverage makes a given alt count less
surprising. Under this run's fit the molecule bar is k>=2 up to about 100 molecules, k>=3 by 200,
k>=4 by 500 and k>=7 by 1000.

If power were computed against a bar of 2 while presence demanded 7, clusters would be scored
tested-and-absent at positions where they could not have reached significance even carrying the
variant. Absences are what drive the sharing pattern, so that would push shared sites toward
CLUSTER_SPECIFIC and SHARED_SUBSET, which is to say toward SOMATIC. It is the same failure the
docstring was written about, one bar further along.

Measured, it does not fire. Across 60 depth-by-VAF combinations spanning 20 to 1500 molecules and
VAF 0.1 to 0.5, there is no case where the chance of reaching 2 alt reaches the 0.8 power
threshold while the chance of reaching the significance bar does not. Repeated for two cell-unit
fits over cell depths 5 to 100: 0 of 50 each. It fires even less often than that suggests, because
the depths where the significance bar rises above 2 are rare in this data at all: median depth over
rows that pass the floors is 5 molecules and 5 cells, with 99th percentiles of 191 and 121.

What saves it is `min_assumed_vaf`, floored at 0.1. The significance bar only climbs at depths
where a variant present at a tenth of the molecules produces an expected alt count far above it:
at 1000 molecules and VAF 0.1 the bar is 7 and the expectation is 100. The two bars can only
disagree in a band of high depth and very low assumed VAF, and the floor keeps the calculation
out of it.

So this is a dependency rather than a bug: **lowering `min_assumed_vaf` below about 0.1 would
make `detection_power` wrong, not merely less sensitive**, and the fix at that point is to pass
the fitted alpha and beta into the build step, which does not currently receive them, and to
power against `max(min_alt_cells, k_sig(depth))`.

How much the p-value matters at all is worth stating next to this, because the row-level number is
misleading. It overturns only ~1% of site-by-cluster rows that clear both floors -- but rebuilding
with `--alpha_level 1.0` raises somatic calls from 299 to 464, so it is suppressing 36% of them.
The rows are dominated by germline hets that pass any test, and a single vetoed cluster can change
a site's whole sharing pattern. See "How much work the p-value actually does" in
`BETA_BINOMIAL_BACKGROUND_MODEL.md`.

## Planned: per-cell genotyping for clonal structure

Agreed as a committed next phase after the PoN work, because studying clonal structure is a goal
for this pipeline.

**Discovery and genotyping are different questions and want opposite settings.** Discovery asks
"is there anything at this position" across ~26M covered positions and must survive that
multiple-testing load. Genotyping asks "what is the state at this position I already believe in"
across a few hundred, and pays no such bill. The two therefore want different thresholds:
discovery needs the floors and the beta-binomial at 0.001 to survive 26M tests, while genotyping at
a position already believed in can accept a single supporting read and needs no background test.

The same reasoning drives partitioning. A mutation present in only a subset of cells does not clear
a discovery threshold computed over the whole sample, so discovery must run per partition and
genotyping must then run at the union of everything any partition found. That is the dilution
argument behind the per-cluster arms, and discover-per-partition then recount-at-the-union is the same
design.

What is missing here is resolution. `ClusterAlleleRecount` aggregates to the cluster and discards
per-cell detail, and a cell-by-variant matrix is the prerequisite for clone reconstruction (they
clustered theirs hierarchically and the clones matched Numbat's copy-number clones). The data is
already in hand: `mols[base]` holds `(cell, umi)` pairs, so this is the same scan with an
additional writer.

To build, after the PoN:
- an **external site list input**, so genotyping is a mode rather than a fork: hotspot panel,
  matched bulk VCF, or a prior sample's calls
- a **sparse cell-by-variant matrix** out of the recount step
- **per-cell coverage alongside per-cell alt counts**, so "not mutated" is distinguishable from
  "not observed". A coverage-fraction filter plus a mutant-cell floor only approximates this;
  with the counts in hand it can be reported directly
- genotyping-mode settings: floors dropped, beta-binomial not used as a gate, allele fraction with
  an interval, and `detection_power` promoted from an internal gate to an emitted field

**The error model does not help here.** Everything in the PoN work controls false positives.
Genotyping's dominant error is the opposite -- allelic dropout, where a het site in a cell shows
only the reference allele through monoallelic expression or stochastic capture. The beta-binomial
is silent on it. For cell-level assignment, dropout is likely the limiting factor, and it needs
its own treatment rather than more false-positive control.

## Not yet done
- The assembled graph now completes as one workflow, but with the superseded background model.
  Run `20261212_073059`, 7h19m wall, finished every node: 12 of 12 cluster arms, 12 of 12 allele
  scans, 13 evidence tables (12 clusters plus POOLED), both gathers, and a valid joint VCF of
  14,852 records that `bcftools view` reads without complaint. `annotate_cosmic_variants`, the
  step the `.`-INFO bug killed ten hours into the first attempt, passed. The three control loci
  reproduce the verdicts they were chosen for, reached this time from a live run rather than
  staged inputs: `chr9:114592585` GERMLINE at median VAF 0.5, `chr5:69578794` GERMLINE at 1.0,
  `chr3:141922051` SHARED_LOW_VAF at 0.222.

  The caveat is the model inside it. The dev image was built before the cells/molecules switch,
  so the fit it used is molecules at `background_rate_denominator` 200 -- alpha 0.0248,
  concentration 431, over 128,904 positions and 191 alt observations -- and its params file
  carries no `unit` key at all. Those numbers are close to but NOT the same as the molecules/200
  row of the bootstrap table in `BETA_BINOMIAL_BACKGROUND_MODEL.md` (130,410 positions, 192 alt,
  concentration 433), because that table was computed over 14 clusters of staged input and this
  run partitions into 12. Nothing measured on the 14-cluster staging is a baseline for this run;
  comparisons have to be against a refit on the same 12.

  Refitting this run's own scans under the new code with `--unit cells` changes little: somatic
  calls move from 299 to 317 and only 45 of 14,852 sites change class at all. The counts below are
  therefore not superseded in any important way -- but they are uncalibrated, and are recorded as
  the shape of the output rather than as results: GERMLINE 1,782, INDETERMINATE 12,164, RNA_EDITING_LIKE 380,
  SOMATIC_SUBCLONAL 203, NO_EVIDENCE 202, SOMATIC_TRUNCAL 96, SHARED_LOW_VAF 25. On a normal
  donor the 299 `SOMATIC_*` calls are to first approximation the false-positive count.
- The cells-unit configuration is now also verified end to end, from a live workflow rather than a
  harness. Run `20261212_151636` relaunched the same graph against the populated call cache: the
  DeepVariant arms, scans and recounts all hit (350 cache hits), `FitBackgroundModel` correctly
  missed -- its command text changed when `--unit` was added -- and fit, test and build
  re-executed. **37 seconds wall** (15:16:35 to 15:17:12), zero errors, against 7h19m cold. Its params file carries
  `"unit": "cells"`, alpha 0.025192 over 126,520 positions, matching the standalone harness to the
  digit; the joint VCF is valid at the same 14,852 records; and all three control loci keep their
  verdicts. Cache hits by task, at the granularity miniwdl evaluated them: 13 `ctat_mutations_DV`
  subworkflow calls (the 12 cluster arms plus the full-sample arm, so every DeepVariant invocation
  came from cache without being individually re-keyed), 13 `ClusterAlleleRecount`, 12
  `ClusterAlleleScan`, and one each of `PartitionBamByCellCluster`, `BuildUnionSites` and
  `annotate_variants_wf`. Class counts: GERMLINE 1,782, INDETERMINATE 12,174, NO_EVIDENCE 170,
  RNA_EDITING_LIKE 383, SOMATIC_SUBCLONAL 219, SOMATIC_TRUNCAL 98, SHARED_LOW_VAF 26.

  Worth noting for future reruns: the call cache keys on the task's command text and inputs, so a
  change that only alters script *contents* inside an unchanged image tag will silently serve a
  stale cached result. Adding `--unit` to the command line is what forced the miss here. Verify
  in the log that the task you meant to change actually executed.
- 82% of union sites come out INDETERMINATE, and that is the design working rather than failing.
  A site is INDETERMINATE when fewer than `min_tested_clusters` (3) clusters had an 80% chance of
  detecting the variant, so the label means "this sample cannot answer", not "no variant". The
  N_TESTED histogram decays monotonically from 4,601 sites at zero tested clusters and 6,009 at
  one, down to 50 sites tested in all twelve -- the shape cell-type-specific expression produces,
  since a position is only testable in clusters that transcribe it. Confirmed that POOLED is not
  inflating this: `classify()` filters its evidence to `cl in set(clusters)` and routes POOLED
  separately, and the histogram tops out at 12, not 13.
- The new scripts reach the image only through a commit. `Docker/Dockerfile` clones
  `MethodsDev/ctat-mutations-DV` at a pinned `CTAT_MUTATIONS_COMMIT` rather than copying the
  working tree, so building the official image requires this branch pushed and that pin bumped.
  The dev image used for testing here is `FROM trinityctat/ctat_mutations_dv:5.0.6` with the four
  scripts copied in.
- `background_rate_denominator` has a measurement now and the default of 200 does not survive it.
  Because the hash sample sets nest, one scan at denominator 10 contains 20 **disjoint** 1/200
  samples; fitting all 20 gives the estimator's own sampling distribution without any resampling
  assumption. The fitted alpha spans a factor of 35 across them, and the depth above which the
  test can act ranges from 90 to 405. At 1/50 the spread falls to 3x. So the error model fitted at
  the default is close to arbitrary, and the scan costs 19-53 s per cluster against ~58 min for
  the DeepVariant arm beside it -- there is no runtime case for sampling this thinly. Changing the
  default is a calibration decision and has not been made; the evidence points at 10 or 1. Full
  working in `BETA_BINOMIAL_BACKGROUND_MODEL.md`.
- Every threshold here is an unvalidated default. The controls show the machinery behaves as
  designed on a normal PBMC sample; they say nothing about accuracy on a tumour. Calibrating
  these numbers needs a sample with matched WGS truth.
- `min_cells_per_cluster` defaults to 25 and is a guess. This sample's smallest clusters are 12
  and 23 cells.
