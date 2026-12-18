# Torino RNA-seq coverage

1. Prepare one gene table for the cohort.
2. Count 5′ read ends or per-base depth for each sample. Each BAM produces
   one pooled bigWig or two transcript-strand bigWigs, a summary and one ZIP
   of gene rows per chromosome in the table.
   In parallel, prepare **one filter plan for the full cohort** from the
   original gene table, the full GTF and RNA-SeQC 2 gene TPMs.
3. Export the selected samples from Terra as a TSV manifest. Merge the rows
   by chromosome and sample batch. Each batch applies the Step 2b masks.
   The final chromosome merge checks how many samples have enough remaining
   counts to keep each gene. It writes the retained genes in batches.
4. Set `factorization_k` and `factorization_image` in Step 3 to fit one batch
   per job. You can also run Step 4 separately on a saved batch. Each fit
   uses all eligible samples for that gene. The task logs the solver time
   and the total R processing time for each gene.

Keep the bigWigs, summaries and ZIPs. To change the counting mode, strand
assignment or alignment filters, rerun Step 2 from the BAMs. To change
only the cohort count thresholds, rerun Step 3 with the saved rows.

## Step 1. Prepare one gene table for the cohort

Run [TorinoPrepareGenes](prepare_genes.wdl) once with the Dockstore entry
`torino_prepare_genes`. Run this workflow separately. Steps 2, 2b and 3
require its `gene_table` output.

| Input | WDL type | Value |
| --- | --- | --- |
| `gtf` | File | GTF or GTF.gz for the same assembly as the BAMs |
| `chromosomes` | Array[String]+ | One or more reference names, such as `["chr1", "chr2"]` |
| `gene_biotypes` | Array[String]+ | Defaults to `["protein_coding", "lncRNA"]` for total RNA-seq. |

Use the resulting `gene_table` File (`genes.tsv`) for every sample and the
cohort run. It contains gene spans without flanks. Pass this small table to
each sample task. Keep the full GTF for the filter plan.

The table has six tab-separated fields without a header. In order, they
are `chromosome`, `start0`, `end0`, `gene_id`, `gene_name` and `strand`.
If the GTF has no gene name, the task uses the gene ID.

### Select gene biotypes

Use the exact labels in the GTF. The task checks `gene_type` first and uses
`gene_biotype` if `gene_type` is absent or empty. The log shows the number
of genes for each requested label. Check for zero counts if your GTF uses
different labels. Each requested chromosome must have at least one selected gene.

| Selection | `gene_biotypes` |
| --- | --- |
| Protein-coding genes and long noncoding RNAs | `["protein_coding", "lncRNA"]` |
| Protein-coding genes only | `["protein_coding"]` |
| Long noncoding RNAs only | `["lncRNA"]` |
| Every gene, including genes without a biotype | `["*"]` |

For existing Terra configurations, replace `protein_coding_only = true`
with `gene_biotypes = ["protein_coding"]` or replace `false` with `["*"]`.
Use a nonempty list of unique labels. Use `"*"` only by itself.

## Step 2. Choose the coverage for each sample

Run [TorinoBamToBigWig](bam_to_bigwig.wdl) once per RNA-seq sample in Terra.
Each coordinate-sorted BAM must contain one sample. The task assigns all
alignments to the supplied sample ID. It does not check read-group sample names.
Use a unique sample ID if a participant has more than one RNA-seq sample.

### Select the measurement

The default follows the authors’ [standard GTEx rule](https://github.com/cfbuenabadn/torino_paper/blob/main/code/rules/GTExBAM.smk#L15-L31)
and [Torino methods, page 9](https://cfbuenabadn.github.io/pdfs/torino-preprint.pdf#page=9).

```bash
set -euo pipefail
samtools view -u -F 4 "$bam" | bedtools genomecov -5 -bga -ibam stdin
```

Samtools sends the alignments directly to BEDTools. A BAM decoding error
stops the task before it writes the bigWig or gene rows.

With `coverage_mode = "five_prime"`, BEDTools counts one 5′ position per mapped alignment. For a forward alignment,
this is the leftmost reference base. For a reverse alignment, it is the rightmost
reference base. A pair of mapped mates contributes two counts. The command
retains zero-count intervals.

With `coverage_mode = "depth"`, BEDTools uses `genomecov -split -bga`.
Each mapped alignment contributes one count at each covered reference base.
Skipped introns and deletions contribute zero. Overlapping mates each contribute
to depth. An unmasked 146M alignment inside the window adds 146 to the depth
sum and 1 to the 5′ sum. **Choose `min_counts` for the selected unit.**
The workflow does not normalize depth or adjust the threshold automatically.

Both modes exclude unmapped reads. Enable `remove_secondary` to exclude
alignments marked with SAM flag 0x100. Enable `remove_supplementary` for
0x800. Use both for primary alignments only. Duplicate flags and mapping
quality do not affect these filters.

### Choose the transcript strand

| Step 2 `strandedness` | Read 1 relative to RNA | Read 2 relative to RNA | Step 2b `stranded` |
| --- | --- | --- | --- |
| `"unstranded"` | Pool both strands | Pool both strands | `false` |
| `"rf"` | Antisense | Sense | `true` |
| `"fr"` | Sense | Antisense | `true` |

For paired libraries with low RNA-SeQC End 1 Sense Rate and high End 2
Sense Rate, use `"rf"`. For a plus-strand gene this selects reverse read 1
and forward read 2. The 5′ coordinate stays on the original alignment.
The task requires a paired flag and exactly one read number for each
retained alignment in either stranded mode. A mapped read with an unmapped
mate still contributes. Use `"unstranded"` for single-end data.

The stranded task checks mate flags and streams the BAM once per strand.
It reuses the temporary bedGraph space. Each gene row uses the track for
the gene's strand and keeps increasing genomic coordinates.

The task gets reference lengths from the BAM header. It needs neither a BAM
index nor a splice junction file. It orders the bedGraph blocks by reference
name (`chr1`, `chr10`, `chr2`) before it runs `bedGraphToBigWig`. This lets
the reader find each chromosome in a large index. A file can pass the
chromosome length checks even if the reader cannot find a gene window.

The temporary files stay on the worker. During reordering, allow disk space
for the full bedGraph plus its largest chromosome block.

### Terra inputs

Use the Dockstore entry `torino_bam_to_bigwig`. Select a sample table and
map the inputs to your columns. The table expressions below are examples.

| Input | Type | Example or default |
| --- | --- | --- |
| `sample_id` | String | `this.v9_samples_id` for the `v9_samples` table |
| `bam` | File | `this.rna_bam` with a BAM header that includes `SO:coordinate` |
| `gene_table` | File | Required. Supply the same `genes.tsv` for every sample. |
| `coverage_mode` | String | `"five_prime"` (default) or `"depth"` |
| `strandedness` | String | `"unstranded"` (default), `"rf"` or `"fr"` |
| `remove_secondary` | Boolean | `false` by default |
| `remove_supplementary` | Boolean | `false` by default |
| `flank_bp` | Int | `50` bases on each side of the gene |
| `memory_gb` | Int | `8` |
| `extra_disk_gb` | Int | `30` for temporary files and outputs in addition to the input size |
| `preemptible_attempts` | Int | `1` |

Remove `chromosomes` from existing `TorinoBamToBigWig` configurations.
Select chromosomes when you prepare the gene table. Every chromosome in
`genes.tsv` must match a reference name in the BAM header. The bigWig
covers all BAM references, including those with no genes in the table.

Start sample IDs and chromosome names with a letter, digit or underscore.
The remaining characters can also include periods and hyphens. Increase the
disk allowance for large bedGraph files. The task uses one CPU and a pinned
BioContainers image.

### Sample outputs

Save the applicable tracks, summary and gene rows to the Terra sample table. The example uses sample
`S1` and a gene table with genes on `chr1` and `chr2`.

| Output | WDL type | Terra mapping | Example |
| --- | --- | --- | --- |
| `bigwig` | File? | `this.bigwig` | `S1.bw` for pooled counts. Empty for stranded counts. |
| `strand_bigwigs` | Array[File] | `this.strand_bigwigs` | `S1.plus.bw` and `S1.minus.bw` for strand-separated counts. Empty for pooled counts. |
| `summary` | File | `this.summary` | `S1.coverage.tsv` |
| `gene_rows` | Array[File] | `this.gene_rows` | `S1.chr1.rows.zip`, `S1.chr2.rows.zip` |

Keep separate Terra columns for separate experiments. The default settings
preserve the original coverage summary and v1 gene rows. Other settings
produce a summary with one row per track. It lists the sample, chromosome
(`*` for genome-wide), filename, number of bases, total counts, all four
counting settings and transcript strand (`+`, `-` or `.` for pooled counts).
Each chromosome ZIP contains a headerless
`<gene_id>.csv` for each gene on that chromosome.
The first field is the sample ID. The other fields are counts in increasing
genomic order on both strands. The `metadata.tsv` file records the format
version, sample ID, chromosome, chromosome length, flank size and SHA-256
digest of the gene table rows for that chromosome. Version 2 also records
the counting mode, strand convention and both alignment filters.

## Step 2b. Prepare the filter plan once per cohort

Run [TorinoPrepareFilters](prepare_filters.wdl) with the Dockstore entry
`torino_prepare_filters`. The Step 1 gene table supplies the target coordinates.
The RNA-SeQC 2 gene TPM matrix identifies expressed neighbors. You can run
this step before the BAM processing finishes.

| Input | WDL type | Value |
| --- | --- | --- |
| `gene_table` | File | Original `genes.tsv` from `TorinoPrepareGenes.gene_table`, including all genes used to make the sample ZIPs |
| `gene_tpm` | File | Required. Use `rnaseqc2_aggregate_batched_workflow.tpm_gct` from [RNA-SeQC 2 aggregation](../expression/rnaseqc2_aggregate_batched.wdl), the cohort matrix `<prefix>.gene_tpm.gct.gz`. |
| `gtf` | File | Full GTF or GTF.gz from step 1 with gene records, exon records and APPRIS tags. Include genes outside the target set. |
| `min_tpm` | Float | Required. Positive minimum gene TPM in a sample. |
| `min_tpm_samples_pct` | Float | Required. Minimum percentage of selected TPM samples at or above `min_tpm`. |
| `sample_ids` | Array[String]? | Optional. Omit to use all TPM columns. Supply a nonempty list to select the expression cohort. |
| `stranded` | Boolean | Set `true` for `rf` or `fr`. The default `false` is for pooled counts. |
| `flank_bp` | Int | Same flank as in step 2, default `50` |

The workflow gets the chromosome names from `gene_table`. Gene IDs in this
table must match the GTF, including any version suffixes. Keep the lncRNA
rows in the original table. The plan selects protein-coding targets.

Supply `gene_tpm` as a plain text or gzip-compressed GCT 1.2 file.
The GCT 1.2 header must start with `Name` and `Description`. Each remaining
column must have a unique sample ID. If you omit `sample_ids`, the workflow
uses all sample columns. If you supply IDs, only those samples contribute
to the expression threshold. Each ID must occur in the header. Column order
can differ. You need no exon expression file.

When matching gene IDs from the TPM matrix to the GTF, the workflow ignores
the numeric version of a human Ensembl gene ID and preserves the `_PAR_Y`
suffix. Each selected gene ID must match a unique gene in the GTF.

### Set the two sample percentages

Enter a value greater than 0 and at most 100. Use `3` for 3%. Each step
calculates `percentage × sample count / 100` and rounds up to a whole sample.

| Input | Which samples count | Effect of lowering the percentage |
| --- | --- | --- |
| Step 2b `min_tpm_samples_pct` | All TPM sample columns, or only the IDs you select | More neighboring genes can qualify as expressed and mask more positions. |
| Step 3 `min_samples_pct` | All samples in this run’s manifest, across all batches | More target genes can pass the count filter. The masks stay the same. |

In existing Terra configurations, replace `min_tpm_samples` with
`min_tpm_samples_pct` and `min_samples` with `min_samples_pct`. Convert
each old count using the sample count for that step. For example, a minimum
of 30 out of 1,000 samples becomes `3`. Entering `30` would require 300 samples.

### How the plan selects genes and positions

Expression determines **which neighboring genes can mask positions**.
The workflow considers expressed neighbors of any biotype, even if they
have no matrix of their own. A target can be a candidate without meeting
the TPM thresholds. Its final eligibility depends on its counts after
masking in step 3.

1. Select only protein-coding targets with [APPRIS principal exons](https://github.com/cfbuenabadn/torino_paper/blob/940f3289e6a150dcf19bec826e1d21c1c5f2f974/code/rules/Annotations.smk#L87-L104).
2. Find exons of other expressed genes that intersect the original gene
   window. Include both strands for pooled counts. With `stranded = true`,
   include only neighbors on the target strand. Identify genes by ID because different genes can
   share a symbol. Extend each intersecting exon by 25 bases on both sides.
   Merge overlapping intervals within the window to form the mask.
3. Exclude a target if the mask covers **at least 33%** of its APPRIS
   principal exon bases. Count each base once. This follows the
   [human overlap rule](https://github.com/cfbuenabadn/torino_paper/blob/940f3289e6a150dcf19bec826e1d21c1c5f2f974/code/scripts/filter_counts.py#L57-L98).

### Plan outputs

| Output | File | Use |
| --- | --- | --- |
| `filter_plan` | `torino.filters.zip` | Pass this file to `TorinoGeneMatrices.filter_plan` in step 3. It includes gene decisions and the positions to remove. |
| `expressed_gene_ids` | `expressed_genes.txt` | Check the sorted stable IDs of the expressed genes used to define neighbors. |
| `candidate_genes` | `candidate_genes.txt` | Review the original target IDs in gene table order before the count thresholds apply. |

Each text file contains one gene ID per line.
Keep the original `gene_table` as the step 3 reference. Each sample ZIP
contains a checksum of that table for its chromosome. Replacing the table
with the candidate list would break this check. Prepare a new plan if you
change the expression cohort, annotation, gene table, flank, strand separation
or expression criteria. Stranded plans use version 2. Step 3 checks that
the plan matches the strand separation of the counts.

### Test a subset with the full cohort masks

In this example, Step 2b uses 20% to select expressed neighbors. Step 3
independently uses 3% to decide which target genes to keep.

1. Run Step 2b with all 2,000 TPM samples. Leave `sample_ids` unset and
   set `min_tpm_samples_pct = 20`. A neighbor must reach your `min_tpm`
   in at least 400 samples to contribute to the mask.
2. In Step 3, supply the `filter_plan` and a manifest of 50 pilot samples.
   Set `min_counts = 100` and `min_samples_pct = 3`. A gene needs at least
   100 remaining 5′ counts in each of at least 2 samples.
3. Run Step 3 again with all 2,000 samples. Reuse the same plan, gene table,
   flank and count settings. The same 3% now requires 60 eligible samples.
   Each retained matrix contains all 2,000 rows in manifest order.

A gene expressed only outside the pilot can still mask positions in pilot
matrices. Only pilot samples contribute to the pilot count filter.

## Step 3. Build gene matrices across the cohort

Run [TorinoGeneMatrices](gene_matrices.wdl) once for the sample set.
Use the Dockstore entry `torino_gene_matrices`. The workflow creates the
sample and gene batches automatically.

### Required inputs

| Input | WDL type | Value |
| --- | --- | --- |
| `manifest` | File | Required. Terra sample table export in TSV or TSV.gz format. |
| `gene_table` | File | Required. Use `genes.tsv` from Step 1. |
| `filter_plan` | File | Required. Use `torino.filters.zip` from Step 2b to select candidate genes and remove masked positions. |
| `min_counts` | Int | Required. Positive minimum sum of 5′ ends or per-base depths per gene in one sample after masking. |
| `min_samples_pct` | Float | Required. Minimum percentage of manifest samples that must reach `min_counts` for the gene. Enter a value greater than 0 and at most 100. |

In existing Step 3 configurations, replace `sample_ids`, `gene_rows`,
`bigwigs` and `coverage_summaries` with `manifest`. Move `gtf` and
`gene_biotypes` to Step 1. Pass the resulting `gene_table` to Step 3.

Use the same gene table and flank as in Step 2b.
The manifest can contain all samples in the plan or a subset in any order.
Step 3 rejects samples outside the plan. If an older plan has no recorded
cohort, run Step 2b again with the cohort TPM matrix.

### Select chromosomes

Omit `chromosomes` in Step 3 to process each chromosome in `genes.tsv` once,
in order of first occurrence. To select chromosomes or change the output
order, supply a nonempty list of unique names from the table. For example,
`["chr2", "chr1"]` produces results for chr2 first and chr1 second.

### Prepare the manifest

Export one row per selected sample after Step 2 finishes for those samples.
Use a tab-separated header and full `gs://` paths. Upload the TSV or
gzip-compressed TSV and supply its path as `manifest`. Other columns can
remain in the export.

Use `entity:v9_samples_id`, `v9_samples_id`, `sample_id` or
`entity:<table>_id` as the ID column. Keep IDs unique and preserve their
exact text, including leading zeros and suffixes. The matrix rows follow
the manifest order. A missing required file stops the run. The workflow
does not skip incomplete samples.

**Saved rows.** If the header includes `gene_rows`, Step 3 uses the ZIPs
even when `bigwig` and `summary` are present. Each `gene_rows` cell holds a
JSON array of paths or a single path. Supply one ZIP per selected chromosome.
If you omit `chromosomes`, include ZIPs for all chromosomes in `genes.tsv`.

```tsv
entity:v9_samples_id	gene_rows
S2	["gs://example/rows/S2.chr1.rows.zip","gs://example/rows/S2.chr2.rows.zip"]
S1	["gs://example/rows/S1.chr1.rows.zip","gs://example/rows/S1.chr2.rows.zip"]
```

Use the original `gene_table` and `flank_bp` from Step 2. Each worker
copies only the ZIPs for its chromosome and batch. It checks the sample ID,
chromosome, reference length, flank and gene table checksum. Use the same
Step 2 settings for all samples and chromosomes. Each chromosome merge
rejects different settings within or across its sample batches.

**BigWigs.** To use tracks, omit the entire `gene_rows` column. Include
`bigwig` or `strand_bigwigs` and the matching `summary` from the same
Step 2 run. Only one track column can have values for a sample. An empty
`gene_rows` cell does not switch the workflow to bigWigs.

```tsv
entity:v9_samples_id	bigwig	summary
S2	gs://example/tracks/S2.bw	gs://example/tracks/S2.coverage.tsv
S1	gs://example/tracks/S1.bw	gs://example/tracks/S1.coverage.tsv
```

For strand-separated counts, supply both tracks in either order. Step 3
uses the summary and filenames to identify each transcript strand.

```tsv
sample_id	strand_bigwigs	summary
S1	["gs://example/S1.plus.bw","gs://example/S1.minus.bw"]	gs://example/S1.coverage.tsv
```

For earlier chromosome tracks, use a JSON array in the `bigwig` cell,
such as `["gs://example/S1.chr1.bw","gs://example/S1.chr2.bw"]`.
For genome-wide bigWigs, each chromosome worker copies the entire track
for each sample in its batch. If you change the gene windows, reuse the
bigWigs and prepare a new filter plan for those windows.

### Sample batches

Set `samples_per_batch` to a positive integer. The default is 100. For
250 samples, the workflow runs three `BuildGeneMatrices` tasks per chromosome.
They process samples 1–100, 101–200 and 201–250 in manifest order.
The tasks can run in parallel. Each task receives only the coverage files
for its samples on that chromosome. It processes groups of `genes_per_batch`
genes within the same Terra job.

Each `BuildGeneMatrices` task skips excluded genes and removes the same
masked positions from every row for a given gene. It sums
the remaining counts per sample and records how many samples meet
`min_counts` for each gene. Only the first block writes the coordinate header.

One `MergeGeneMatrices` task per chromosome checks sample order, block
numbers, chromosome lengths, flanks and gene index checksums. For each
gene it adds the eligible sample counts from **all batches**. With 250
samples, setting `min_samples_pct = 3` requires 8 eligible samples. If the
three batches have 1, 1 and 6 eligible samples, the merge keeps the gene
and all 250 rows.
Changing the batch size does not change this threshold.

The [GTEx analysis](https://cfbuenabadn.github.io/pdfs/torino-preprint.pdf#page=4)
required at least 100 reads in at least 30 of 1,000 samples. To apply this
proportion to a 5′ run, enter `min_counts = 100` and `min_samples_pct = 3`.

The merge joins the compressed rows in batch order. The final merge
checks gene eligibility even for a single batch.

Smaller batches reduce the input size of each worker and the work to repeat
if a worker fails. They increase the number of tasks and create intermediate
ZIP files in the workflow bucket. The final task still needs all the blocks
for its chromosome. No additional BAM processing is necessary.

### Gene batches for factorization

Set `genes_per_archive` to the maximum number of retained genes per TAR.
The default is 50. The chromosome merge writes each matrix directly into
one TAR after the cohort filter. Each matrix keeps all sample rows.
The merge also writes an index and a table of filter statistics for that TAR.

Leave `factorization_k` blank to save the batches only. To fit the genes,
set `factorization_k` to the number of factors per gene. Set
`factorization_image` to the full image reference, including `@sha256:`
and the digest. Copy the reference from the **publish** job summary in the
[image build](https://github.com/AoU-Multiomics-Analysis/prepare_QTL/actions/workflows/torino-factorization-image.yml)
on `main`. Use the same reference for `docker_image` in Step 4.
The planner checks the digest format. Select a release with adaptive binning.

The workflow starts one [FactorizeGenes task](factorization.wdl) per batch.
Each task receives one TAR, its two tables, the shared sample order and the
original `min_counts`. Jobs can run in parallel. Each job uses seed 1, fits
one gene at a time and logs the time for each gene.

For example, set the image, select `chromosomes = ["chr21"]` and set `factorization_k = 2`.
If 117 genes pass the filter and `genes_per_archive = 50`, the merge writes
three archives. The fit jobs process 50, 50 and 17 genes. The gene count
limits the number of fits per job. Long genes can still use more memory.

### Gene windows and counts

The [Torino human analysis](https://cfbuenabadn.github.io/pdfs/torino-preprint.pdf#page=9)
used protein-coding genes. The filter plan restricts the target genes
to this biotype.
Step 1 converts GTF gene positions to zero-based, half-open intervals in
`genes.tsv`. For a gene at GTF positions 101 through 200,
the default window includes positions 50 through 249 in the bigWig.
The window stops at the chromosome boundaries.

The authors’ [matrix script](https://github.com/cfbuenabadn/torino_paper/blob/main/code/scripts/prepare_count_tables.py)
uses a separate human BED file. Its exact boundaries were unavailable for
comparison. The gene index records the coordinates used here.

The workflow keeps introns and zero counts at retained positions. It
rejects gaps in coverage, negative or fractional counts, and inconsistent
chromosome lengths. It applies no normalization or binning. No splice
junctions or genotypes are required.

### Optional inputs

| Input | Default | Purpose |
| --- | --- | --- |
| `chromosomes` | All chromosomes in `genes.tsv` | Optional `Array[String]?`. Select a subset or set the output order. |
| `flank_bp` | `50` | Bases added to each end of the gene. |
| `samples_per_batch` | `100` | Maximum samples per block on each chromosome. |
| `genes_per_batch` | `64` | Maximum genes to stage together inside a build or merge task. This controls temporary disk use and open files. |
| `genes_per_archive` | `50` | Maximum retained genes per matrix archive and optional fit job. |
| `factorization_k` | Omitted | Set to a positive number of factors per gene to run Step 4 in this workflow. |
| `factorization_image` | Omitted | Required with `factorization_k`. Supply the full image reference with its SHA-256 digest. |
| `factorization_memory_gb` | `16` | Memory in GB per fit job. |
| `factorization_extra_disk_gb` | `20` | Additional disk space in GB per fit job for extraction and results. |
| `memory_gb` | `8` | Memory per build or merge task. |
| `extra_disk_gb` | `50` | Additional working space per task. |
| `preemptible_attempts` | `1` | Preemptible attempts per build or merge task. |

The build task reserves space for its inputs plus `extra_disk_gb`. The
final merge reserves twice the size of its blocks for the inputs and output,
plus the index, sample list and `extra_disk_gb`. Allow space for the current
group of genes in the extra disk allowance.

The build task reopens each local sample file once per group of genes.
For chromosomes with thousands of genes, try `genes_per_batch = 256` if
the worker can open that many files.
This reduces the number of times the task reads each ZIP directory. It also
increases memory use and temporary disk space.

### Outputs

The `sample_order` file is `samples.txt` from `PlanMatrices`. It lists one
sample ID per line in matrix row order. All batches use the same file.

#### Batch outputs

The following arrays use chromosome order, then batch order.
Match files by their common prefix. If only one batch remains on a chromosome,
the prefix is the chromosome name alone. A chromosome with no retained genes
produces reports only and starts no fit jobs.

| Output | Example file | Contents |
| --- | --- | --- |
| `matrix_archives` | `chr21.batch-000001.filtered_matrices.tar` | One gzip-compressed `<gene_id>.csv.gz` per retained gene |
| `gene_indexes` | `chr21.batch-000001.filtered.genes.tsv` | Gene IDs, symbols, strands, coordinates, dimensions and filenames for the batch |
| `batch_filter_stats` | `chr21.batch-000001.batch_stats.tsv` | Filter statistics for the genes in this archive |
| `fit_archives` | `chr21.batch-000001.fits.tar` | One RDS and usage TSV per gene. The array is empty when `factorization_k` is omitted. |

#### Chromosome reports

These arrays still have one file per selected chromosome.
Check that the settings match across chromosomes before combining results.

| Output | Example file | Contents |
| --- | --- | --- |
| `filter_stats` | `chr1.filter_stats.tsv` | Overlap, counts before and after masking and eligible sample count per gene |
| `coverage_settings` | `chr1.coverage_settings.tsv` | Counting mode, strand convention, alignment filters and count threshold |
| `excluded_genes` | `chr1.excluded_genes.tsv` | Excluded genes and reasons |
| `masked_regions` | `chr1.masked_regions.bed.gz` | Chromosome, start, end and target gene ID for each masked interval |

Coordinates are zero-based with exclusive ends. The exclusion reasons
distinguish biotype, missing principal exons, excessive overlap and too
few eligible samples. The report uses `NA` for statistics that the workflow
did not calculate.

#### Matrix contents

For multiple sample batches, each `.csv.gz` contains one gzip member per block.
Read all members to get every sample. Python's `gzip.open` and `gzip -dc`
read the complete CSV. If a reader stops at the first member, set
`samples_per_batch` to the cohort size or larger for a single gzip member.

Each matrix uses increasing genomic positions on both strands. The first
column contains the original sample IDs. For reference `1`, the gene index
keeps `1` and the CSV uses `chr1` in its position labels.

```csv
Sample_ID,chr1:50,chr1:51,chr1:52
S2,0,1,0
S1,2,0,0
```

### Adaptive position binning

The factorization task uses [Torino's automatic bin widths](https://github.com/cfbuenabadn/torino/blob/b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2/R/run_torino_gene.R#L10-L20)
in both workflows. The Step 3 archives retain all positions left after masking.
You can reuse them with a factorization image that includes adaptive binning.

| Retained positions per gene | Columns per bin |
| --- | ---: |
| 1 to 15,000 | 1 |
| 15,001 to 60,000 | 3 |
| 60,001 to 1,000,000 | 9 |
| More than 1,000,000 | 30 |

The [study script](https://github.com/cfbuenabadn/torino_paper/blob/940f3289e6a150dcf19bec826e1d21c1c5f2f974/code/scripts/run_torino_factorization.R#L22-L36)
skips binning at exactly 60,000 and 1,000,000. We include both upper limits
as shown in the table.

Each sample must meet `min_counts` after masking and before binning.
The reader sums consecutive retained columns, even across gaps in the genomic
coordinates. It drops an incomplete final bin as Torino does. It keeps
the sample eligible if the remaining count falls below the threshold.

Each gene log reports the original `n_positions`, `bin_width`, `n_bins`,
`dropped_positions` and total `dropped_counts` across eligible samples.
The RDS stores the [position map and per-sample counts](../../tools/torino/README.md#outputs).
The two artificial boundary columns are separate from these bins.

## Step 4. Fit Torino factors for one saved archive

Use [TorinoFactorization](factorization.wdl) to fit or repeat one batch.
If Step 3 already produced the fits you need, skip this step.
The Dockstore entry is `torino_factorization`. The workflow uses one task.
Cromwell localizes the four input files once. The task reads the archive
once and fits each selected gene in a separate R process, one at a time.

| Required input | Value |
| --- | --- |
| `matrix_archive` | One File from Step 3 `matrix_archives`, for example `chr21.batch-000001.filtered_matrices.tar` |
| `gene_index` | The corresponding File from `gene_indexes` |
| `filter_stats` | Use the matching file from `batch_filter_stats`. For older whole-chromosome TARs, use the original chromosome `filter_stats` file. |
| `sample_order` | The shared sample order File from the same run |
| `min_counts` | The same positive integer as in Step 3 |
| `k` | Number of factors to fit for each gene |
| `docker_image` | Full image reference with the tested SHA-256 digest from the factorization image build |

**Omit `gene_ids` to fit all retained genes.** To time a subset, supply an
array of exact IDs from the index, including version suffixes.
An empty list, duplicate IDs and unknown IDs stop the job. The other
optional inputs are `seed` (1), `memory_gb` (16) and `extra_disk_gb` (20).
Allow disk space for the largest extracted matrix, the fitted results and
a second copy of the results in the output TAR. A long gene can exceed the default
memory even after binning.

Check the task log for `stage=FactorizeGenes gene_id=` in stderr.
Each completed gene reports `solver_seconds` for the Torino solver and
`gene_seconds` for the R process through output writing. The second time
includes count loading, preparation, fitting and output checks. Both use
elapsed time. The completion line in stdout reports `elapsed_seconds`
for the task command, including archive processing. These values exclude
VM startup and Cromwell file transfers.

The only workflow output, `fits`, is a TAR with an RDS model and a
`.usage.tsv` file for each gene. Excluded samples keep their row with
missing usage values. Check warnings and `iteration_limit` before
interpreting a fit. A failed fit stops the task. See the
[model and local test guide](../../tools/torino/README.md).

To reuse the task in another WDL 1.0 workflow in this directory, add
`import "factorization.wdl" as Factor` before the workflow. Call
`Factor.FactorizeGenes` with the same inputs. Pass the matching batch archive,
index and filter statistics directly as Files. Share the sample order across calls.

## Verification

The [coverage checks](../../.github/workflows/torino-coverage.yml) test the
matrix tasks and the WDL inputs. The [factorization build](../../.github/workflows/torino-factorization-image.yml)
fits a batch from synthetic Step 3 outputs and checks adaptive binning.
The combined workflow has not run on Terra.
