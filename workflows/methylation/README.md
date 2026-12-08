# Methylation workflow modules

These internal WDLs implement the public
[`AggregateMethylationCohort.wdl`](AggregateMethylationCohort.wdl) entry
point. They are grouped by pipeline stage so the public workflow contains only
cross-stage orchestration.

## Existing merged BED entry point

Use [`prepare_mQTL.wdl`](prepare_mQTL.wdl) when a cohort-wide methylation BED already exists. The first four input columns contain chromosome, start, end, and feature ID data. The remaining columns contain numeric methylation values, with one column per sample.

The sample list can be a headerless one-column file or use `sample_id`, `SampleID`, or `ID` as its header. Every requested sample must exist in the BED. The workflow keeps features with missingness strictly below `MissingnessThreshold` (5% by default), excludes random and non-autosomal contigs, and imputes retained missing values with each feature mean. At least two samples and two retained features are required for phenotype PC calculation. It writes raw, inverse-normalized, and scaled BED files. The raw BED keeps all selected samples. The INT and scaled BED files each use independent WGCNA connectivity filtering and have separate outlier reports. The workflow calculates PCs for both normalized files and can merge them with `AdditionalCovariates`.

| Module | Responsibility |
| --- | --- |
| `cohort_aggregation.wdl` | Expand the compact cohort manifest, validate cohort samples, merge each autosome, assemble cohort-wide pre-connectivity files and QC, and call the annotation workflow. |
| `connectivity.wdl` | Calculate preliminary phenotype PCs, build correlation covariates, analyze CpG correlation by chromosome, and remove connectivity outliers. |
| `annotation.wdl` | Own the cohort-filtered CpG annotation task and subworkflow called by `cohort_aggregation.wdl`. |
| `qtl_covariates.wdl` | Calculate final phenotype PCs and optionally merge additional covariates for TensorQTL. |

The root workflow owns the stable user-facing inputs and outputs. Add a task to
the module that owns its data, and expose only the files needed by another
stage.

## MethBat chr21 pilot

Use [MethBat_jointseg_chromosome_subsets.wdl](MethBat_jointseg_chromosome_subsets.wdl)
with the existing legacy pb-CpG-tools manifest and indexes. The default settings
use chr21 and two disjoint donor groups, with nested subsets of 25, 50, and 100
donors per group. The default image uses a published digest from the
**MethBat Image** Actions run. It contains the PacBio v1.2.0 binary and the pilot
scripts. Use `methbat_docker` to override the default digest.

For each subset, the workflow converts the staged tracks to one unified 5mC
pileup per donor. The direct run uses the donor pileups. The upstream run uses
one cohort pileup and the same MethBat segmentation options.

- Keep a CpG if at least 90% of all selected donors have a combined call.
- Keep its haplotype signal if at least 60% of all selected donors have both
  haplotype calls. Order the two fractions from low to high within each donor
  before averaging the low and high values separately.
- Give each eligible donor equal weight at a site. Use the modified and
  unmodified counts from the input files. For a model-mode file, these are
  estimated counts. The upstream pileup stores averages on the 1/10,000
  fraction scale used by the v1.2.0 loader. This extra rounding can affect
  segmentation or output scores.

The workflow returns both region BEDs and both sets of score tracks, the cohort
pileup, CpG filter counts, and a paired method comparison for each run. The
comparison ignores file headers. It counts exact row matches, reports which
rows differ, and measures the maximum score difference on shared bedGraph
coordinates in percentage points. The existing boundary summaries still compare
the two disjoint groups at each size with the direct MethBat method.

## CpG calling at different depths

Use [PbCpgDownsample.wdl](PbCpgDownsample.wdl) with one coordinate-sorted HiFi
BAM that has `C+m` in `MM` and has `ML` tags. Supply its matching BAI. The task
uses the index to extract the selected contig with its alignment tags. It runs
Himito Filter v1.1.3 once on that slice. The task then makes one eligible pool
for the full-depth run and all downsampling draws. On Terra, the BAM has
optional localization. The task uses its service account for indexed GCS
reads, and Cromwell localizes the BAI. Keep the original whole-genome sequence
dictionary and `SA` tags. The header check requires the selected contig and at
least one other reference. Himito uses the reference names in the `SA` tags.

Provide trusted provenance for the BAM and BAI. For a GCS BAM, set
`bam_identity` to `generation:<digits>` for the object generation used by the
indexed range read. A generation identity requires Terra to keep the GCS BAM
remote. For a local BAM, set it to `sha256:<64 lowercase hex>` for
the BAM bytes. `bai_sha256` is the 64-hex SHA-256 of the supplied BAI bytes.
Set `alignment_scope` to `whole-genome` and `sa_tags_preserved` to `true`.
`sa_tags_preserved` attests that the source BAM retains its original `SA` tags,
including when it has no nuclear `SA` entries. These values describe the source
files; the workflow does not infer them from the paths.

| Input | Value |
| --- | --- |
| `bam`, `bai` | Source BAM and matching BAI, as GCS locations or local files |
| `docker_image` | Defaults to a published image pinned by digest that supports the merged table. Supply a different image digest to override the default. |
| `bam_identity`, `bai_sha256` | Trusted source identity and BAI SHA-256 as described above |
| `alignment_scope`, `sa_tags_preserved` | Must be `whole-genome` and `true` |
| `sample_id` | Sample label in the merged table. Default `sample` for the single-sample workflow. |
| `numt_mask` | Optional NUMT BED in BAM reference coordinates for the merged table. |
| `contig` | Exact contig name in the BAM header. Default `chrM`. |
| `fraction_max_methylation` | Maximum methylated fraction for Himito Filter, from 0 to 1. Default `1.0`. |
| `target_depths` | Approximate target median CpG coverage values. The workflow sets the read fraction to target divided by the median `cov` in the full eligible BED. Default `[4, 6, 8, 10, 12, 15, 20, 30]`. |
| `seeds` | One or more distinct seeds for each depth. Default `[1]`. |
| `min_mapq` | Minimum mapping quality. Default `1`. |
| `threads` | Threads for CpG calling. Default `2`. |
| `memory_gib`, `disk_gib` | Task memory and local disk in GiB. Defaults `8` and `20`. |
| `billing_project` | Google Cloud project for Requester Pays buckets, if required |

Himito Filter treats a read as a possible NUMT if an `SA` tag gives a
supplementary alignment to a different contig. At `1.0`, the methylation rule
removes no reads. Set the fraction to `0.2` to use Himito's upstream default
for this input. All other Himito settings use upstream defaults. These include
the methylation-probability threshold of `0.5` and a cap of 50,000 retained read
names with seed `42`. The full-depth run uses the output after this cap.
[Himito Filter source](https://github.com/broadinstitute/Himito/blob/fe0fc72c90f242964117205cdc2b13bd8b0985cf/src/filter.rs)

Himito Filter runs first. The workflow then makes one pool of reads that pass the
mapping-quality filter and are primary, nonduplicate, and not failed-QC. The
full run and all draws use this pool. The workflow does not use
`samtools coverage`. It runs pb-CpG-tools on the full pool, then uses the median `cov` in
that full BED to set each sampling fraction: target divided by the full BED
median. This makes `target_depths` approximate target median CpG coverage; the
achieved median can differ from the target. It skips targets at or above the
full BED median. Each draw keeps or drops whole reads. Runs with the same seed
use nested read sets. The full BED's median is calculated before the downstream
NUMT mask. The downstream analysis still applies its fixed full-depth panel and
uses the observed `cov` at each CpG.

The task runs pb-CpG-tools 3.0.0 in model and de novo modes with a minimum CpG
coverage of four reads. It returns one combined BED and its Tabix index for the
full retained read set and each completed target and seed.
`cpg_calls.tsv.gz` gives one row per observed call on the sample's full-depth
CpG panel. Each row has the sample ID in `donor_id`, the run, target depth,
seed, original BED coordinates, observed coverage, and methylation score.
Set `sample_id` for a single-sample run. The default is `sample`. Supply
`numt_mask` as a BED in the BAM reference coordinates to exclude a CpG if either
base overlaps the mask. Without this optional mask, the table uses the
Himito-filtered calls and the resulting full-depth panel. The mask changes the
table panel. The original BEDs and median coverage calculations use the same
calls as before.
`filter_summary.tsv` gives the BAM identity, BAI SHA-256, alignment scope,
SA-tag status, fraction limit, and the number of mapped, nonsecondary alignment
records in the extracted, retained, and possible-NUMT BAMs. The two output
counts can sum to less than the input count when Himito applies its read cap.
`run_manifest.tsv` gives the target, seed, sampling fraction,
`median_cpg_coverage`, status, output basenames, and the Himito methylation
limit for each run. The median is calculated across the CpGs emitted in that
run's BED, including the full run. It is blank when the BED has no rows, or
when the run is skipped. The workflow fails before publishing outputs if the
full BED has no called sites. Use the basenames to pair each BED with its
index. A completed downsample can have no CpG rows that meet the caller's
coverage rule.
Use the BEDs and the run manifest in the [separate coverage analysis](../../docs/mitochondrial-cpg-coverage.md).

### CpG calling for a cohort

Use [PbCpgDownsampleCohort.wdl](PbCpgDownsampleCohort.wdl) to run the same
workflow for each BAM/BAI pair in one manifest. It uses the same default
`docker_image` as the single-sample workflow. The manifest must be a tab
separated file with this exact header and column order:

```text
sample_id	bam	bai	bam_identity	bai_sha256	alignment_scope	sa_tags_preserved
```

Each row must identify one GCS BAM and its matching BAI. `bam_identity` must
be the GCS object generation (`generation:<digits>`). `bai_sha256` must match
the BAI bytes. Set `alignment_scope` to `whole-genome` and
`sa_tags_preserved` to `true`. The workflow validates the manifest before it
starts the scatter. The file paths alone do not establish provenance; provide
identity values from a trusted source record. The BAM header must retain its
full original sequence dictionary, including non-mitochondrial contigs.

For example, one row has this shape (replace the example paths and identities
with values from the same source record):

```text
sampleA	gs://bucket/path/sampleA.bam	gs://bucket/path/sampleA.bam.bai	generation:1712345678901234	0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef	whole-genome	true
```

The validator writes a task-local normalized manifest. WDL then converts each
row's BAM and BAI values to typed `File` inputs. Cromwell can use the GCS BAM
generation for range reads and localize the BAI for indexed access. The
workflow returns `sample_ids`, one run manifest and filter summary per sample,
and nested arrays of combined BEDs and indexes in manifest row order. It also
returns one `cpg_calls.tsv.gz` with the rows from all samples in that order.
