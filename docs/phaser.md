# phASER for TOPMed/GTEx RNA sequencing in Terra

[phaser.wdl](../workflows/expression/phaser.wdl) runs [phASER 1.2.0](https://github.com/secastel/phaser/tree/aa1f8ec5fe1cc676e37cfa6f6a0bce6b09070301/phaser) with WDL 1.0 and Cromwell.
Use one indexed whole-genome cohort VCF and one indexed genome BAM per participant.
The workflow accepts phased and unphased genotypes in the same VCF.

**Test status** — A local Cromwell 90 run used synthetic data and host tools.
The complete workflow has not run on Terra. See the [phASER image checks](https://github.com/AoU-Multiomics-Analysis/prepare_QTL/actions/workflows/phaser-image.yml) for container test results.

## Prepare the inputs

Keep participant files, identifiers, logs and results in the approved All of Us environment.
The [example input file](../examples/phaser/inputs.example.json) contains fictitious values.
Use the [All of Us Cromwell instructions](https://support.researchallofus.org/hc/en-us/articles/4811899197076-Workflows-in-the-All-of-Us-Researcher-Workbench-Nextflow-and-Cromwell) for the workspace.

1. Use the STAR genome BAM after Picard MarkDuplicates. The [TOPMed/GTEx specification](https://github.com/broadinstitute/gtex-pipeline/blob/master/TOPMed_RNAseq_pipeline.md) calls it `*.Aligned.sortedByCoord.out.md.bam`.
2. Check that the BAM header specifies coordinate order. Exclude the transcriptome BAM that RSEM uses.
3. Check that the VCF and BAM use the same genome build and chromosome names.
4. Use the sample records to match each RNA library to its DNA sample.
5. Make a copy of the example in the workspace. Replace the example values with the actual inputs.
6. Set `Phaser.docker_image` to a tested image that the Terra worker can pull.
7. Start with one or two verified participants. Check the QC tables before you increase the batch size.

| Workflow input | Required value |
| --- | --- |
| `Phaser.cohort_vcf` | A sorted, BGZF-compressed VCF with a `GT` field |
| `Phaser.cohort_index` | The matching TBI or CSI file |
| `Phaser.samples` | A nonempty array with one entry per participant |
| `Phaser.docker_image` | An image URI with a tested commit tag or digest |

Each sample entry contains `vcf_sample`, `bam` and `bai`. The optional `bam_sample` field specifies the expected BAM read group `SM` value.
Use the exact VCF column name for `vcf_sample`. The workflow checks for missing and duplicate sample IDs.
VCF IDs can contain letters, digits, dots, underscores and internal dashes.

**Check the BAM sample label.** The [GTEx STAR wrapper](https://github.com/broadinstitute/gtex-pipeline/blob/master/rnaseq/src/run_STAR.py) can assign `SM:sm1` to every BAM.
A shared label cannot identify a participant.
Use `"bam_sample": "sm1"` only when the BAM header contains that value.
If the BAM label matches the VCF ID, omit `bam_sample`.
If the BAM has no `SM` tag, the task warns unless you specified an expected BAM label. In that case, it stops.
The header check cannot establish genetic identity.

## Analysis plan

The objective is to measure allelic expression and estimate local haplotypes within each participant.
The workflow makes no comparisons between participants.

1. `SelectGenotypes` reads the cohort once per batch. It uses bcftools to select the requested samples and split their genotypes.
   It keeps biallelic heterozygous SNPs and preserves `GT` and any `PS` values.
   The output excludes cohort INFO annotations, other genotype fields, indels and multiallelic records.
2. Cromwell starts one `RunPhaser` task per sample. Each task gets the BAM, the selected VCF and their indexes.
   It checks the sample labels, chromosome names and available contig lengths.
   Missing primary chromosomes with selected variants stop the task.
   The task skips non-primary VCF contigs absent from the RNA reference and reports their number.
3. phASER uses RNA reads to phase connected variants. It counts reads per variant and per haplotype block.
   The task keeps the input `GT` values. It records the local phase in `PG` and the block identifier in `PI`.

### Filters

| Input after `Phaser.` | Default | Effect |
| --- | --- | --- |
| `paired_end` | `true` | Require proper read pairs |
| `min_mapq` | `255` | Use the [STAR default for unique alignments](https://github.com/alexdobin/STAR/blob/master/extras/doc-latex/STARmanual.tex) |
| `min_baseq` | `10` | Set the minimum base quality at a SNP |
| `pass_only` | `true` | Require `FILTER=PASS`. A dot does not qualify. Setting this to false also admits failed filters. |
| `exclude_bed` | Omitted | Exclude intervals from phasing and read counts |
| `count_exclude_bed` | Omitted | Exclude intervals from haplotype counts only |

Check the actual STAR settings and VCF filter values before the first run.
phASER excludes marked duplicates. It uses its default alignment score filter.
Use BED files with the correct build and chromosome names. Review HLA regions and allele mapping bias before interpreting imbalance.
This workflow does not realign reads or apply WASP correction.

### Outputs and interpretation

All output arrays follow the order of `Phaser.samples`. Use `Phaser.vcf_samples` to identify each result.
The output filenames repeat across task directories. Keep each file with its participant mapping.

| Output after `Phaser.` | Contents |
| --- | --- |
| `qc` | One TSV per participant with phase, coverage and block counts |
| `allelic_counts` | Reference and alternate read counts for covered SNPs |
| `haplotypic_counts` | Unique read counts for the two haplotypes and singletons |
| `haplotypes`, `variant_connections`, `allele_config` | Block membership, read support and cis or trans configuration |
| `annotated_vcfs`, `annotated_indexes` | Individual VCFs for selected sites and their TBI files |
| `logs` | The phASER log for each participant |

In `rna.qc.tsv`, `selected_hets` counts selected sites on shared contigs before BED exclusions.
`input_phased` and `input_unphased` count the two input genotype formats.
`covered_hets` counts sites with allele counts.
`local_phased_hets` counts sites in blocks with at least two variants.
`local_blocks` counts those blocks. Check low coverage and zero blocks before interpreting results.

For mixed statistical phase, interpret A and B within each local block.
Do not assume that A has the same orientation across blocks.
The workflow does not run [phASER Gene AE](https://github.com/secastel/phaser/tree/aa1f8ec5fe1cc676e37cfa6f6a0bce6b09070301/phaser_gene_ae), which needs phased input.
The counts alone do not establish significant allelic imbalance.

## Resources and testing

The split task requests 2 CPUs and 8 GB of memory.
Its SSD request includes the full cohort VCF, its index, 1 GB per sample and 20 GB of extra space.
Each phASER task requests 4 CPUs, 32 GB of memory and 50 GB of extra SSD space above the input size.
Adjust `split_memory_gb`, `split_scratch_gb`, `phaser_threads`, `phaser_memory_gb` and `phaser_scratch_gb` as needed.
The split task must fit the entire VCF on one worker. The split plugin opens one output per participant.
A new batch reads the full cohort again.

[The image workflow](../.github/workflows/phaser-image.yml) builds the pinned micromamba image only when a Python script in `tools/phaser/` changes.
It runs both WDL tasks with Cromwell and synthetic data on GitHub Actions.
After a successful default branch push, it publishes `ghcr.io/aou-multiomics-analysis/prepare_qtl:phaser-<commit>`.
Copy the image digest from the job summary into `Phaser.docker_image`.
Check the image access settings before a Terra run.
[The validation workflow](../.github/workflows/validate-workflows.yml) checks WDL changes without rebuilding the image.

With miniwdl 1.15.0 installed, run the following checks from the repository root.

```bash
miniwdl check --strict workflows/expression/phaser.wdl
python scripts/check_wdl_file_scope.py workflows
python scripts/check_wdl_logging.py workflows/expression/phaser.wdl
python -m unittest discover -s tests/phaser -v
```

The tests reject workflow-level file creation and simulate cloud file localization for each task.
The smoke test checks mixed phase, sample order, spliced reads, duplicate removal, reference differences and known allele counts.
