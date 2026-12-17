# Torino RNA-seq coverage

1. Prepare a shared gene table once for the cohort.
2. For each sample, supply the BAM and the gene table. The task writes
   one genome-wide bigWig, a coverage summary and one row of counts per gene.
   It groups the rows into one ZIP file per chromosome in the gene table.
3. Merge the ZIP files across samples. Each chromosome task writes one
   compressed CSV per gene. This is the input to Torino factorization.

The merge needs only the ZIP files for its chromosome, the gene table and
the sample list. Keep the bigWigs and their summaries. If you change the
gene windows, you can make new matrices without reading the BAMs again.

## Prepare one gene table for the cohort

Run [TorinoPrepareGenes](prepare_genes.wdl) once with the Dockstore entry
`torino_prepare_genes`. The sample workflow requires its `gene_table` output.

| Input | WDL type | Value |
| --- | --- | --- |
| `gtf` | File | GTF or GTF.gz for the same assembly as the BAMs |
| `chromosomes` | Array[String]+ | One or more reference names, such as `["chr1", "chr2"]` |
| `gene_biotypes` | Array[String]+ | Defaults to `["protein_coding", "lncRNA"]` for total RNA-seq. |

Use the resulting `gene_table` File (`genes.tsv`) for every sample and the
cohort run. It contains gene spans without flanks. This lets you read the
GTF once and pass the smaller table to each sample task.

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

## Step 1. Count 5′ read ends per sample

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

## Step 2. Build gene matrices across the cohort

Run [TorinoGeneMatrices](gene_matrices.wdl) once for the sample set.
Use the Dockstore entry `torino_gene_matrices`. The workflow runs one matrix task
per chromosome. Every task includes all requested samples in the same order.

### Select inputs

| Input | WDL type | Example |
| --- | --- | --- |
| `sample_ids` | Array[String]+ | `["S2", "S1"]` sets the order of the rows |
| `chromosomes` | Array[String]+ | `["chr1", "chr2"]` sets the order of the outputs |

Supply exactly one coverage input (`bigwigs` or `gene_rows`) and one reference
input (`gtf` or `gene_table`). For saved rows, use the same `gene_table` and
`flank_bp` as in step 1. For bigWigs, you can use a new gene table or supply a
GTF or GTF.gz directly. The workflow reads the GTF once for the cohort.

If existing ZIPs contain only coding genes, use the original table to merge
them. To add lncRNAs, use the existing bigWigs and their coverage summaries
with a new gene table or the GTF. This avoids another BAM run. The biotype
selection changes which gene windows the task extracts. It leaves the raw
5′ counting rule unchanged.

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

With chromosome tracks, each task copies only the tracks for its chromosome.
With genome-wide tracks, every chromosome task copies the same set of files.
For very large input lists, submit separate chromosome groups with their
corresponding tracks and the same sample list.

### Gene windows and counts

The [Torino human analysis](https://cfbuenabadn.github.io/pdfs/torino-preprint.pdf#page=9)
used protein-coding genes. This workflow also selects lncRNAs by default.
Use GTF `gene` records with a unique `gene_id`. The workflow converts GTF positions to
zero-based, half-open intervals. For a gene at GTF positions 101 through 200,
the default window includes positions 50 through 249 in the bigWig.
The window stops at the chromosome boundaries.

The authors’ [matrix script](https://github.com/cfbuenabadn/torino_paper/blob/main/code/scripts/prepare_count_tables.py)
uses a separate human BED file. Its exact boundaries were unavailable for
comparison. The gene index records the coordinates used here.

The workflow keeps introns, zero counts and samples with no reads in a gene.
It rejects gaps in coverage, negative or fractional counts, and inconsistent
chromosome lengths. It applies no normalization, binning or read-count filter.
No splice junctions or genotypes are required.

### Optional inputs

| Input | Default | Purpose |
| --- | --- | --- |
| `gene_biotypes` | `["protein_coding", "lncRNA"]` | Applies only when converting a GTF. A gene table already contains the selected genes. |
| `flank_bp` | `50` | Bases added to each end of the gene. |
| `genes_per_batch` | `64` | Number of matrix writers open at once. Each batch reads one sample at a time. |
| `memory_gb` | `8` | Memory per chromosome task. |
| `extra_disk_gb` | `50` | Space for the archive and current batch in addition to the localized inputs. |
| `preemptible_attempts` | `1` | Preemptible attempts per chromosome task. |

Each batch reopens each local sample file once. For chromosomes with thousands
of genes, try `genes_per_batch = 256` if the worker can open that many files.
This reduces the number of times the task reads each ZIP directory. It also
increases memory use and temporary disk space.

### Outputs

| Output | Contents |
| --- | --- |
| `matrix_archives` | One TAR file per chromosome, such as `chr1.matrices.tar`. Each member is a gzip-compressed `<gene_id>.csv.gz`. |
| `gene_indexes` | One `<chromosome>.genes.tsv` per archive with gene IDs, symbols, strands, gene and window coordinates, dimensions and filenames. All end coordinates are exclusive. |
| `sample_order` | A text file with one sample ID per line in matrix row order. |

Each matrix uses increasing genomic positions on both strands. The first
column contains the original sample IDs. For reference `1`, the gene index
keeps `1` and the CSV uses `chr1` in its position labels.

```csv
Sample_ID,chr1:50,chr1:51,chr1:52
S2,0,1,0
S1,2,0,0
```

The workflow retains overlapping positions and low counts in the raw matrices.
Before factorization, mask overlaps with other expressed genes and then
apply the expression threshold to the remaining positions. See the
[factorization review](factorization-review.md) for the proposed filters.

## Verification

MiniWDL and Womtool 87 accepted all three WDLs. The local task tests checked
5′ counts, damaged BAMs, repeated chromosome blocks, required gene tables,
track ownership, matrix coordinates, sample order, archive validation and
simulated cloud file localization. Local Cromwell 90 ran both routes with two chromosomes
and two synthetic samples. The matrix archives and gene indexes matched byte for
byte. This test used local tools with the Docker runtime lines removed.

The [GitHub Actions check](../../.github/workflows/torino-coverage.yml) is
configured to test the tasks in the pinned image. No complete workflow has
run on Terra.
