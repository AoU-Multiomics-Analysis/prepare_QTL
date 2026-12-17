# Torino sample coverage

Use [TorinoBamToBigWig](bam_to_bigwig.wdl) to count 5′ read ends from a
single RNA-seq BAM. Choose one genome-wide bigWig or separate chromosome
tracks. The same task can also write per-base counts for each gene while
the bigWig is on the worker. This lets later tasks read the gene rows
without copying the bigWig.

## Prepare one gene table for the cohort (optional)

Run [TorinoPrepareGenes](prepare_genes.wdl) once with the Dockstore entry
`torino_prepare_genes`. This step is required to save rows during sample processing.

| Input | WDL type | Value |
| --- | --- | --- |
| `gtf` | File | GTF or GTF.gz for the same assembly as the BAMs |
| `chromosomes` | Array[String]+ | One or more reference names, such as `["chr1", "chr2"]` |
| `protein_coding_only` | Boolean | Defaults to `true`. Set to `false` to include all gene records. |

Use the resulting `gene_table` File (`genes.tsv`) for every sample. It contains gene spans without flanks. This lets you read the
GTF once and pass the smaller table to each sample task.

## Count 5′ read ends per sample

Run [TorinoBamToBigWig](bam_to_bigwig.wdl) once per RNA-seq sample in Terra.
Each task reads a coordinate-sorted BAM and writes raw counts of 5′ read ends.
Use a unique sample ID if a participant has more than one RNA-seq sample.

### Read counts

The workflow uses the command from the authors’ [standard GTEx rule](https://github.com/cfbuenabadn/torino_paper/blob/main/code/rules/GTExBAM.smk#L15-L31)
and [Torino methods, page 9](https://cfbuenabadn.github.io/pdfs/torino-preprint.pdf#page=9).

```bash
bedtools genomecov -5 -bga -ibam "$bam"
```

BEDTools counts one 5′ position per mapped alignment. For a forward alignment,
this is the leftmost reference base. For a reverse alignment, it is the rightmost
reference base. A pair of mapped mates contributes two counts. The command
retains zero-count intervals. It applies no normalization, duplicate removal,
mapping-quality threshold or additional filter for secondary alignments.

The authors save compressed bedGraph files with a Tabix index. This workflow
converts the same bedGraph values to indexed bigWig with `bedGraphToBigWig`.
It gets reference lengths from the BAM header. Creating bigWigs requires
no BAM index, splice junctions or gene annotations.

### Terra inputs

Use the Dockstore entry `torino_bam_to_bigwig`. Select a sample table and
map the inputs to your columns. The table expressions below are examples.

| Input | Type | Example or default |
| --- | --- | --- |
| `sample_id` | String | `this.sample_id` |
| `bam` | File | `this.rna_bam` with a BAM header that includes `SO:coordinate` |
| `chromosomes` | Array[String] | `[]` includes all references in one file |
| `gene_table` | File? | Supply `genes.tsv` to save gene rows. Omit it for tracks only. |
| `flank_bp` | Int | `50` bases on each side of the gene when saving rows |
| `memory_gb` | Int | `8` |
| `extra_disk_gb` | Int | `30` for temporary files and outputs in addition to the input size |
| `preemptible_attempts` | Int | `1` |

Start sample IDs and requested chromosome names with a letter, digit or underscore.
The remaining characters can also include periods and hyphens. Use the exact
reference names in the BAM header. Increase the disk allowance for large
bedGraph files. The task uses one CPU and a pinned BioContainers image.

### Select the output layout

| `chromosomes` | `bigwigs` for sample `S1` |
| --- | --- |
| `[]` | `S1.bw` covering all BAM references |
| `["chr1", "chr2"]` | `S1.chr1.bw` and `S1.chr2.bw` only |

Both modes run BEDTools once per sample. Use the second mode if downstream
tasks need bigWigs for individual chromosomes. It limits the amount of data each
chromosome task must copy. A requested chromosome with no reads gets an all-zero track.
A missing or repeated chromosome name stops the task.

Save `bigwigs` (Array[File]) and `summary` (File) to the sample table.
The summary (`S1.coverage.tsv`) lists the sample ID, chromosome (`*` for genome-wide), filename,
number of bases and total 5′ count. Match files by name. The output array can
have a different order from the chromosome list.

If you supply `gene_table`, also save `gene_rows` (Array[File]) to the sample
table. Each `SAMPLE.CHROM.rows.zip` contains metadata and one compressed CSV
row per gene on that chromosome. Without a gene table, `gene_rows` is empty.

- For `chromosomes = []`, the bigWig covers all BAM references. The task saves
  rows only for chromosomes in the gene table.
- For a chromosome list, the task saves rows for the listed chromosomes.
  The gene table must include every listed chromosome.

## Gene positions and saved rows

The default selection follows the [Torino human methods](https://cfbuenabadn.github.io/pdfs/torino-preprint.pdf#page=9).
The gene table contains six tab-separated fields without a header.

```text
chromosome  start0  end0  gene_id  gene_name  strand
```

The workflow converts GTF gene records to zero-based coordinates with an
exclusive end. It uses the gene ID as the gene name if the name is missing.
By default, it keeps genes with a `gene_type` or `gene_biotype` of
`protein_coding`. The authors used a separate BED file. Its exact boundaries
were unavailable for comparison.

Use the same gene table and flank size for all samples. The sample task
adds the flanks and clips each window at the chromosome boundaries.
For a gene at GTF positions 101 through 200, the default window covers
zero-based positions 50 through 249. It includes introns and zero counts.

Each ZIP contains a `<gene_id>.csv` file for each selected gene. The single
row has no header. The first field is the sample ID. The remaining fields
are counts in increasing genomic order on both strands. The `metadata.tsv`
record contains the format version, sample ID, chromosome, chromosome length,
flank size and SHA-256 digest of that chromosome's gene table rows.

The ZIP files require additional storage. Keep the bigWigs if you may need
different gene windows later.

## Verification

MiniWDL and Womtool 87 accepted both WDLs. Local task tests checked gene
selection, raw counts, saved rows and simulated cloud file localization.
Local Cromwell 90 ran both workflows with synthetic data and local tools
with the Docker runtime lines removed. The [GitHub Actions check](../../.github/workflows/torino-coverage.yml)
tests the tasks in the pinned image. Neither workflow has run on Terra.
