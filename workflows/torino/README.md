# Torino RNA-seq coverage

1. Prepare one gene table for the cohort.
2. Count 5′ read ends for each sample. Each BAM produces a genome-wide
   bigWig, a summary and one ZIP of gene rows per chromosome in the table.
   In parallel, prepare **one filter plan for the full cohort** from the
   original gene table, the full GTF and gene expression.
3. Merge the rows by chromosome and sample batch. Each batch removes the
   masked positions. The final chromosome merge checks how many samples
   have enough remaining counts to keep each gene.

Keep the bigWigs, summaries and ZIPs. If you already have these files,
you can prepare the plan and run step 3 without reading the BAMs again.
Omit the plan in step 3 if you need raw matrices.

## Step 1. Prepare one gene table for the cohort

Run [TorinoPrepareGenes](prepare_genes.wdl) once with the Dockstore entry
`torino_prepare_genes`. The sample workflow requires its `gene_table` output.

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

## Step 2. Count 5′ read ends per sample

Run [TorinoBamToBigWig](bam_to_bigwig.wdl) once per RNA-seq sample in Terra.
Each coordinate-sorted BAM must contain one sample. The task assigns all
alignments to the supplied sample ID. It does not check read-group sample names.
Use a unique sample ID if a participant has more than one RNA-seq sample.

### Read counts

The workflow uses the counting options from the authors’ [standard GTEx rule](https://github.com/cfbuenabadn/torino_paper/blob/main/code/rules/GTExBAM.smk#L15-L31)
and [Torino methods, page 9](https://cfbuenabadn.github.io/pdfs/torino-preprint.pdf#page=9).

```bash
set -euo pipefail
samtools view -u "$bam" | bedtools genomecov -5 -bga -ibam stdin
```

Samtools sends the alignments directly to BEDTools. A BAM decoding error
stops the task before it writes the bigWig or gene rows.

BEDTools counts one 5′ position per mapped alignment. For a forward alignment,
this is the leftmost reference base. For a reverse alignment, it is the rightmost
reference base. A pair of mapped mates contributes two counts. The command
retains zero-count intervals. It applies no normalization, duplicate removal,
mapping-quality threshold or additional filter for secondary alignments.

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
| `sample_id` | String | `this.sample_id` |
| `bam` | File | `this.rna_bam` with a BAM header that includes `SO:coordinate` |
| `gene_table` | File | Required. Supply the same `genes.tsv` for every sample. |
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

Save all three outputs to the Terra sample table. The example uses sample
`S1` and a gene table with genes on `chr1` and `chr2`.

| Output | WDL type | Example |
| --- | --- | --- |
| `bigwig` | File | `S1.bw` |
| `summary` | File | `S1.coverage.tsv` |
| `gene_rows` | Array[File] | `S1.chr1.rows.zip`, `S1.chr2.rows.zip` |

In existing Terra configurations, remove the sample output mapping for
`bigwigs`. Map `bigwig` to a column that holds one File per sample, such as
`this.torino_bigwig`. Keep the old array column for earlier runs.

The summary lists the sample ID, chromosome (`*` for genome-wide), filename,
number of bases and total 5′ count. Each chromosome ZIP contains a headerless
`<gene_id>.csv` for each gene on that chromosome.
The first field is the sample ID. The other fields are counts in increasing
genomic order on both strands. The `metadata.tsv` file records the format
version, sample ID, chromosome, chromosome length, flank size and SHA-256
digest of the gene table rows for that chromosome.

## Step 2b. Prepare the filter plan once per cohort

Run [TorinoPrepareFilters](prepare_filters.wdl) with the Dockstore entry
`torino_prepare_filters`. You can start as soon as the gene table and the
cohort expression data are available. This workflow needs no BAMs,
bigWigs or matrices from step 3.

| Input | WDL type | Value |
| --- | --- | --- |
| `gene_table` | File | Original `genes.tsv` from step 1, including all genes used to make the sample ZIPs |
| `gtf` | File | Full GTF or GTF.gz from step 1 with gene records, exon records and APPRIS tags. Include genes outside the target set. |
| `sample_ids` | Array[String]? | Optional. Omit to use all TPM columns. Supply a nonempty list to select the expression cohort. |
| `flank_bp` | Int | Same flank as in step 2, default `50` |

The workflow gets the chromosome names from `gene_table`. Gene IDs in this
table must match the GTF, including any version suffixes. Keep the lncRNA
rows in the original table. The plan selects protein-coding targets.

### Choose one expression input

**RNA-SeQC 2 gene TPMs.** For `gene_tpm` (File), use the
`rnaseqc2_aggregate_batched_workflow.tpm_gct` output from
[RNA-SeQC 2 aggregation](../expression/rnaseqc2_aggregate_batched.wdl).
This is the cohort file `<prefix>.gene_tpm.gct.gz`.
The GCT 1.2 header must start with `Name` and `Description`. Each remaining
column must have a unique sample ID. If you omit `sample_ids`, the workflow
uses all sample columns. If you supply IDs, only those samples contribute
to the expression threshold. Each ID must occur in the header. Column order
can differ. You need no exon expression file.

Set both thresholds for this option. Neither has a default.

| Input | WDL type | Meaning |
| --- | --- | --- |
| `min_tpm` | Float? | Positive minimum gene TPM in a sample |
| `min_tpm_samples_pct` | Float? | Minimum percentage of the selected TPM samples at or above `min_tpm` |

**Expressed-gene list.** For `expressed_genes` (File), supply one gene ID
per line with no header. Omit `gene_tpm`, `min_tpm` and `min_tpm_samples_pct`.
Omit `sample_ids` to use the list with any sample set. If you supply IDs,
they limit which samples Step 3 can process. They do not change the gene list.
The [authors’ human filter](https://github.com/cfbuenabadn/torino_paper/blob/940f3289e6a150dcf19bec826e1d21c1c5f2f974/code/scripts/filter_counts.py#L47-L65)
reads an expressed-gene list. We could not verify the TPM cutoff for that list.

Both formats can be plain text or gzip compressed. When matching expression
IDs to the GTF, the workflow ignores the numeric version of an Ensembl human
gene ID and preserves the `_PAR_Y` suffix. Each selected ID must match a
unique gene in the GTF.

### Set the two sample percentages

Enter a value greater than 0 and at most 100. Use `3` for 3%. Each step
calculates `percentage × sample count / 100` and rounds up to a whole sample.

| Input | Which samples count | Effect of lowering the percentage |
| --- | --- | --- |
| Step 2b `min_tpm_samples_pct` | All TPM sample columns, or only the IDs you select | More neighboring genes can qualify as expressed and mask more positions. |
| Step 3 `min_samples_pct` | All `sample_ids` in this matrix run, across all batches | More target genes can pass the count filter. The masks stay the same. |

In existing Terra configurations, replace `min_tpm_samples` with
`min_tpm_samples_pct` and `min_samples` with `min_samples_pct`. Convert
each old count using the sample count for that step. For example, a minimum
of 30 out of 1,000 samples becomes `3`. Entering `30` would require 300 samples.

### How the plan selects genes and positions

Expression determines **which neighboring genes can mask positions**.
Include expressed neighbors of any biotype, even if they have no matrix of
their own. A target can be a candidate without appearing in the expressed
list. Its final eligibility depends on its 5′ counts after masking in step 3.

1. Select only protein-coding targets with [APPRIS principal exons](https://github.com/cfbuenabadn/torino_paper/blob/940f3289e6a150dcf19bec826e1d21c1c5f2f974/code/rules/Annotations.smk#L87-L104).
2. Find exons of other expressed genes on either strand that intersect the
   original gene window. Identify genes by ID because different genes can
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
change the expression cohort, annotation, gene table, flank or expression criteria.

### Test a subset with the full cohort masks

1. Run Step 2b with the full TPM matrix. Leave `sample_ids` unset. For
   example, with 1,000 samples and `min_tpm_samples_pct = 1`, a neighbor
   must reach `min_tpm` in at least 10 samples.
2. In Step 3, supply the pilot IDs in the desired row order and their
   coverage files. With 50 pilot samples, the default `min_samples_pct = 3`
   requires 2 samples to reach `min_counts` after masking.
3. Run Step 3 again with all 1,000 samples and their coverage files. Reuse
   the same `filter_plan`, `gene_table` and `flank_bp`. The same 3% now
   requires 30 samples.

A gene expressed only outside the pilot can still mask positions in pilot
matrices. Only pilot samples contribute to the pilot count filter.

## Step 3. Build gene matrices across the cohort

Run [TorinoGeneMatrices](gene_matrices.wdl) once for the sample set.
Use the Dockstore entry `torino_gene_matrices`. Supply the sample list for this run
and all requested chromosomes. The workflow creates the batches automatically.
For filtered matrices, pass `filter_plan` from step 2b alongside the original
`gene_table`. Step 3 performs all count filtering during aggregation.

### Sample batches

Set `samples_per_batch` to a positive integer. The default is 100. For
250 samples, the workflow runs three `BuildGeneMatrices` tasks per chromosome.
They process samples 1–100, 101–200 and 201–250 in `sample_ids` order.
The tasks can run in parallel. Each task receives only the coverage files
for its samples on that chromosome. It processes groups of `genes_per_batch`
genes within the same Terra job.

With a filter plan, each `BuildGeneMatrices` task skips excluded genes and
removes the same masked positions from every row for a given gene. It sums
the remaining 5′ counts per sample and records how many samples meet
`min_counts` for each gene. Only the first block writes the coordinate header.

One `MergeGeneMatrices` task per chromosome checks sample order, block
numbers, chromosome lengths, flanks and gene index checksums. For each
gene it adds the eligible sample counts from **all batches**. With 250
samples, the default 3% requires 8 eligible samples. If the three batches
have 1, 1 and 6 eligible samples, the merge keeps the gene and all 250 rows.
Changing the batch size does not change this threshold.

The [GTEx analysis](https://cfbuenabadn.github.io/pdfs/torino-preprint.pdf#page=4)
required at least 100 reads in at least 30 of 1,000 samples. The Step 3
default scales that gene eligibility threshold to 3% of the samples in
the current run. Step 2b has no default expression percentage.

The merge joins the compressed rows in batch order. A filtered run uses
the final merge even for one batch. A raw run with only one batch writes
the final TAR directly.

Smaller batches reduce the input size of each worker and the work to repeat
if a worker fails. They increase the number of tasks and create intermediate
ZIP files in the workflow bucket. The final task still needs all the blocks
for its chromosome. No additional BAM processing is necessary.

### Select inputs

| Input | WDL type | Example |
| --- | --- | --- |
| `sample_ids` | Array[String]+ | `["S2", "S1"]` sets the order of the rows |
| `chromosomes` | Array[String]+ | `["chr1", "chr2"]` sets the order of the outputs |
| `filter_plan` | File? | Supply `torino.filters.zip` for filtering. Omit this input for raw matrices. |

Supply exactly one coverage input (`bigwigs` or `gene_rows`) and one reference
input (`gtf` or `gene_table`). For saved rows, use the same `gene_table` and
`flank_bp` as in step 2. For bigWigs, you can use a new gene table or supply a
GTF or GTF.gz directly. The workflow reads the GTF once for the cohort.

Use the same gene table and flank as in the filter plan. Step 3 accepts
all samples in the plan or a subset in any order. It rejects samples outside
the plan unless you used a gene list without a sample restriction.
To add lncRNAs to **raw** matrices from coding-only ZIPs, use the existing
bigWigs and their coverage summaries with a new gene table or the GTF.
This avoids another BAM run. The raw 5′ counting rule stays the same.

Pass the coverage files as a flat `Array[File]`. For two samples and two
chromosomes, use one of the following layouts. Supply the full cloud paths in Terra.

| Input | Layout | Example basenames |
| --- | --- | --- |
| `gene_rows` | Row archives | `S1.chr1.rows.zip`, `S1.chr2.rows.zip`, `S2.chr1.rows.zip`, `S2.chr2.rows.zip` |
| `bigwigs` | Chromosome tracks from earlier runs | `S1.chr1.bw`, `S1.chr2.bw`, `S2.chr1.bw`, `S2.chr2.bw` |
| `bigwigs` | Genome-wide tracks | `S1.bw`, `S2.bw` |

Each sample must have exactly one matching file per requested chromosome.
For bigWigs, set `coverage_summaries` (Array[File]) to one `summary` output
per sample. The planner checks the sample ID, chromosome and filename in each
TSV before it selects a track. For example, `A.chr1.bw` can be the chr1 track
for sample `A` or the genome-wide track for sample `A.chr1`. Use each summary
with the files from the same run. The cohort workflow accepts earlier
chromosome tracks and new genome-wide bigWigs together.

For saved rows, omit `coverage_summaries`. The task checks the sample ID, chromosome, reference length,
flank size and a checksum of the gene table records for that chromosome.
The merge writes each coordinate header once and appends rows in `sample_ids` order.
It stops if a row is missing, has the wrong width or contains an invalid count.

Use unique sample IDs, chromosome names and file basenames. In a parent WDL,
scatter the sample workflow over the samples. Pass the collected `bigwig`
outputs directly to the cohort input `bigwigs` and the collected `summary`
outputs to `coverage_summaries`. Both collections are already `Array[File]`.
Apply `flatten` only to collections of arrays, such as `gene_rows` or the
per-sample `bigwigs` arrays from earlier runs. Keep each item typed as a File.
Terra cannot localize files from the summary TSV.

Use `gene_rows` when the gene windows have not changed. A task copies only
the ZIPs for its chromosome and batch. With genome-wide bigWigs, each
chromosome needs a new copy of every bigWig in the batch.
For very large input lists, submit separate chromosome groups with their
corresponding tracks and the same sample list.

### Gene windows and counts

The [Torino human analysis](https://cfbuenabadn.github.io/pdfs/torino-preprint.pdf#page=9)
used protein-coding genes. Raw matrices can also include lncRNAs. The
filter plan restricts the target genes to protein-coding genes.
Use GTF `gene` records with a unique `gene_id`. The workflow converts GTF positions to
zero-based, half-open intervals. For a gene at GTF positions 101 through 200,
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
| `gene_biotypes` | `["protein_coding", "lncRNA"]` | Applies only when converting a GTF. A gene table already contains the selected genes. |
| `flank_bp` | `50` | Bases added to each end of the gene. |
| `min_counts` | `100` | Positive minimum 5′ count per sample for a gene after masking. Applies only with a plan. |
| `min_samples_pct` | `3.0` | Minimum percentage of Step 3 samples that reach `min_counts` after masking. Use a Float greater than 0 and at most 100. Applies only with a plan. |
| `samples_per_batch` | `100` | Maximum samples per block on each chromosome. |
| `genes_per_batch` | `64` | Genes processed together within each task. This controls open files and temporary disk use. |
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

The `sample_order` File lists one sample ID per line in matrix row order.
Each output below is an `Array[File]` in chromosome order for filtered runs.

| Output | Example file | Contents |
| --- | --- | --- |
| `matrix_archives` | `chr1.filtered_matrices.tar` | One gzip-compressed `<gene_id>.csv.gz` per retained gene |
| `gene_indexes` | `chr1.filtered.genes.tsv` | Gene IDs, symbols, strands, gene and window coordinates, retained dimensions and filenames |
| `filter_stats` | `chr1.filter_stats.tsv` | Overlap, counts before and after masking and eligible sample count per gene |
| `excluded_genes` | `chr1.excluded_genes.tsv` | Excluded genes and reasons |
| `masked_regions` | `chr1.masked_regions.bed.gz` | Chromosome, start, end and target gene ID for each masked interval |

Coordinates are zero-based with exclusive ends. The exclusion reasons
distinguish biotype, missing principal exons, excessive overlap and too
few eligible samples. The report uses `NA` for statistics that the workflow
did not calculate.

Without a plan, `matrix_archives` and `gene_indexes` contain the raw
`<chromosome>.matrices.tar` and `<chromosome>.genes.tsv` files.
`filter_stats`, `excluded_genes` and `masked_regions` are empty arrays.

For multiple batches, each `.csv.gz` contains one gzip member per block.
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

### Before factorization

Each retained matrix contains **every sample row** in the original order.
Before binning, exclude rows below the same `min_counts` threshold for
that gene. Use the position labels in the CSV header because masks can
leave gaps. See the [factorization review](factorization-review.md).

## Verification

The [GitHub Actions check](../../.github/workflows/torino-coverage.yml) is
configured to test the tasks in the pinned image. No complete workflow has
run on Terra.
