# Workflow catalog

Workflows are grouped by data modality. Shared molecular-QTL helpers live in
`common/`; each other directory owns its public entry points and private
implementation modules.

## Directory layout

| Directory | Contents |
| --- | --- |
| `common/` | Phenotype-PC calculation, covariate merging, and phenotype residualization shared across modalities. |
| `cell_type_specific_expression/` | Whole-blood hspe and TCA deconvolution and cell-type-specific expression-QTL preparation. |
| `expression/` | RNA-SeQC aggregation and expression-QTL preparation. |
| `proteomics/` | Olink normalization and protein-QTL preparation. |
| `splicing/` | Splicing-QTL preparation. |
| `torino/` | Gene selection, 5′ read counts or depth, strand-aware cohort filter plans, batched matrices and Torino factorization. |
| `methylation/` | Per-sample processing, cohort aggregation, connectivity analysis, annotation, and methylation-QTL outputs. |
| `phenotype_pc_qtl/` | Genetic association scan of existing phenotype PCs using an external tensorQTL image. |
| `genotype/` | VCF preparation, PLINK conversion, genotype PCs, allele frequencies, and dosage extraction. |

## Public entry points

The QTL preparation entry points also emit [REGENIE exports](../docs/regenie-exports.md).
The independent `common/ExportRegenie.wdl` helper can export an existing BED.

| Area | WDL | Use |
| --- | --- | --- |
| Expression | `expression/rnaseqc2_aggregate_batched.wdl` | Aggregate RNA-SeQC outputs from one sample manifest in batches, then stream the cohort merge. |
| Cell-type expression | `cell_type_specific_expression/deconvolution.wdl` | Estimate proportions in log2 space and create cell-type-specific linear-CPM BED files with TCA. |
| Cell-type expression | `cell_type_specific_expression/cibersortx_fractions.wdl` | Estimate relative fractions with optional S-mode correction and export compatible HiRes inputs. |
| Cell-type expression | `cell_type_specific_expression/cibersortx_hires.wdl` | Split target genes into lists of at most `genes_per_chunk` genes, run HiRes with the full cohort, and merge one expression matrix per cell type. |
| Cell-type expression | `cell_type_specific_expression/cibersortx_markers.wdl` | Derive a marker signature and reference profiles from a labeled single-cell matrix. |
| Cell-type expression | `cell_type_specific_expression/prepare_cell_type_eQTL.wdl` | Deconvolve whole blood and prepare INT and scaled QTL inputs for each retained cell type. |
| Expression | [`expression/phaser.wdl`](expression/phaser.wdl) | Estimate local phase and allele counts from RNA alignments and a cohort VCF. See the [phASER guide](../docs/phaser.md). |
| Expression | `expression/prepare_eQTL.wdl` | Prepare expression QTL phenotypes. |
| Proteomics | `proteomics/normalize_pQTL.wdl`, `proteomics/prepare_pQTL.wdl` | Normalize Olink data and prepare protein QTL phenotypes. |
| Splicing | `splicing/prepare_sQTL.wdl` | Prepare splice QTL phenotypes. |
| Torino | [`torino/prepare_genes.wdl`](torino/prepare_genes.wdl) | Select gene spans from a GTF once for the cohort. See the [Terra guide](torino/README.md). |
| Torino | [`torino/bam_to_bigwig.wdl`](torino/bam_to_bigwig.wdl) | Use one sample BAM and the shared gene table to write a pooled bigWig or two transcript-strand bigWigs and a gene-row ZIP for each chromosome in the table. |
| Torino | [`torino/prepare_filters.wdl`](torino/prepare_filters.wdl) | Prepare candidate genes and position masks once per cohort. Use the Step 1 gene table, the full GTF and the RNA-SeQC 2 gene TPM matrix. |
| Torino | [`torino/gene_matrices.wdl`](torino/gene_matrices.wdl) | Supply the Terra manifest, Step 1 gene table, Step 2b `filter_plan`, `min_counts` and `min_samples_pct`. Write up to `genes_per_archive` retained genes per TAR. Set `factorization_k` and `factorization_image` to fit one batch per job. |
| Torino | [`torino/factorization.wdl`](torino/factorization.wdl) | Fit each retained gene in one Step 3 batch archive. Select genes with `gene_ids` or omit it to fit all genes. See the task logs for time per gene. |
| Methylation | `methylation/prepare_mQTL.wdl` | Prepare QTL phenotypes from an existing merged methylation BED. |
| Methylation | `methylation/ProcessMethylationSample.wdl` | Per-sample Terra-table processing. |
| Methylation | `methylation/AggregateMethylationCohort.wdl` | Cohort aggregation from one compact `CohortManifest`. |
| Methylation | `methylation/merge_methylation.wdl` | Legacy source-BED manifest/shard entry point. |
| Phenotype PC scan | `phenotype_pc_qtl/phenotype_pc_qtl.wdl` | Test phenotype PCs against genotypes while adjusting for remaining covariates. |
| Trans-QTL regions | `genotype/trans_ld_regions.wdl` | Define ancestry-specific LD regions, combine boundaries, and enforce a minimum width of 2 Mb. |
| [Phased VCF to PLINK 2](../docs/PhasedVcfToPlink.md) | `genotype/phased_vcf_to_plink.wdl` | Select samples from phased VCFs. Keep sites that are biallelic in the cohort and report QC across chromosomes. |
| [BEAGLE 5.5](../docs/Beagle55Plink.md) | `genotype/beagle55_plink.wdl` | Phase PLINK genotypes with a chromosome manifest and the GRCh38 map ZIP. Optionally merge PLINK files or return indexed VCFs. |
| Genotypes | `genotype/prepare_VCF.wdl`, `genotype/convertVCF2Plink.wdl`, `genotype/calculateGenotypePCs.wdl`, `genotype/calculateAF.wdl`, `genotype/calculateGenotypeDosage.wdl` | Genotype preparation and derived outputs. |

Every public entry point and the independently callable common helpers are
registered in [`.dockstore.yml`](../.dockstore.yml) and checked in CI.
See the [RNA-SeQC aggregation guide](../docs/rnaseqc2-aggregation.md) for the combined manifest, resource settings, and output files.
See the [cell-type-specific expression guide](../docs/cell-type-specific-expression.md)
for inputs, proportion modes, output arrays, and the manifest schema.
See the [CIBERSORTx HiRes guide](../docs/cibersortx-hires.md) for Terra inputs, CPU settings, logs, and validation limits.
See the [CIBERSORTx marker guide](../docs/cibersortx-markers.md) for single-cell reference inputs, marker settings, and validation limits.

## Internal methylation stages

- `methylation/AggregateMethylationCohortArrays.wdl`: array-based cohort implementation used only inside `methylation/merge_methylation.wdl`.
- `methylation/cohort_aggregation.wdl`: cohort-manifest expansion, sample validation, per-chromosome merging, cohort-wide aggregation, and annotation orchestration.
- `methylation/connectivity.wdl`: preliminary phenotype PCs, covariate-adjusted CpG correlation, and sample-connectivity filtering.
- `methylation/annotation.wdl`: annotation of passing methylation sites, called by the aggregation workflow.
- `methylation/qtl_covariates.wdl`: final phenotype PCs and optional TensorQTL covariate assembly.

`methylation/AggregateMethylationCohort.wdl` is intentionally a thin public
orchestrator over the methylation stage workflows. Keep its workflow-level
inputs and outputs stable for existing configurations; place new implementation
tasks in the stage module that owns their data.

## Maintenance rule

When adding, renaming, or removing a public workflow, update `.dockstore.yml`,
this catalog, and the corresponding user-facing documentation in the same
change. The workflow-validation action checks descriptor existence, uniqueness,
and WDL parsing on every pull request and push to `main`.

See the [trans-QTL LD region guide](../docs/trans-ld-regions.md) for inputs, region rules, image builds and validation status.

See the [CIBERSORTx Fractions guide](../docs/cibersortx-fractions.md) for mixture and reference inputs, S-mode correction, and HiRes output mapping.
