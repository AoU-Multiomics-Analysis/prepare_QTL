# prepare_QTL

Pipeline for preparing molecular phenotype and genotype data for QTL (Quantitative Trait Loci) analysis. Supports expression (eQTL), splicing (sQTL), and proteomics (pQTL) data types.

## Repository Structure

```
prepare_QTL/
├── scripts/
│   ├── common/     # Shared phenotype-PC, covariate, and residualization utilities
│   ├── cell_type_specific_expression/ # Whole-blood deconvolution and TCA utilities
│   ├── expression/ # eQTL phenotype preparation
│   ├── methylation/ # PacBio 5mC filtering, aggregation, annotation, and correlation QC
│   ├── proteomics/ # Olink normalization and pQTL preparation
│   └── splicing/   # sQTL phenotype preparation
├── workflows/      # WDL workflows for running analyses on a cloud platform
├── envs/           # Docker environments
└── docs/           # Detailed documentation
```

## Documentation

- [REGENIE exports](docs/regenie-exports.md): Phenotype batches, covariates, sample IDs, and trait maps for each QTL type.

- **[Start here: cell-type pipeline files and expression scales](docs/cell-type-specific-expression.md#start-here-required-files):** Required files, example formats, CPM versus log2 CPM, HSPE and TCA handling, Terra inputs, and which outputs to use.
- [RNA-SeQC aggregation](docs/rnaseqc2-aggregation.md): One sample manifest, collision-free file staging, batch aggregation, and a row-streaming cohort merge.
- [R scripts](docs/scripts.md): Command-line script inputs, outputs, and processing behavior.
- [Phenotype normalization and filtering](docs/phenotype-normalization-filtering.md): Modality-specific filtering, normalization, transformations, and WGCNA outlier removal.
- [Molecular QTL workflows](docs/molecular-qtl-workflows.md): eQTL, sQTL, pQTL, methylation, proteomics normalization, phenotype PC, and covariate merge WDLs.
- [Cell-type-specific expression](docs/cell-type-specific-expression.md): Whole-blood hspe and TCA deconvolution, cell-type eQTL preparation, and output contracts.
- [Single-cell reference filtering](docs/single-cell-reference-qc.md): The local Tabula Sapiens scDblFinder, SingleR review, and matrix-selection code, with source checksums and tests.
- [PacBio 5mC QTL workflow](docs/methylation-qtl.md): pb-CpG-tools inputs, QC, sharding, site metadata, and TensorQTL phenotype output.
- [Genotype workflows](docs/genotype-workflows.md): VCF, PLINK, genotype PC, allele frequency, and dosage WDLs.
- [Docker environment](docs/docker.md): Docker image location and included R package dependencies.
- [Stage image releases](docs/image-release.md): Keep WDLs on `main` while testing and updating only the affected image digests; includes administrator setup and rollout limits.

- [Trans-QTL LD regions](docs/trans-ld-regions.md): Ancestry-specific LD regions with a minimum width of 2 Mb.

## Main Workflows

- [`workflows/expression/phaser.wdl`](workflows/expression/phaser.wdl) uses indexed RNA-seq BAMs and a cohort VCF to estimate local phase and allele counts. See the [phASER guide](docs/phaser.md).

- [`workflows/cell_type_specific_expression/cibersortx_fractions.wdl`](workflows/cell_type_specific_expression/cibersortx_fractions.wdl): Estimates relative fractions with optional S-mode correction and exports compatible HiRes inputs. See the [Fractions guide](docs/cibersortx-fractions.md) for Terra inputs and test limits.
- [`workflows/cell_type_specific_expression/cibersortx_markers.wdl`](workflows/cell_type_specific_expression/cibersortx_markers.wdl): Derives a CIBERSORTx marker signature from a labeled single-cell reference. See the [marker guide](docs/cibersortx-markers.md) for Terra inputs and test limits.
- [`workflows/cell_type_specific_expression/cibersortx_hires.wdl`](workflows/cell_type_specific_expression/cibersortx_hires.wdl): Runs sample-level CIBERSORTx HiRes with existing cell fractions. See the [HiRes guide](docs/cibersortx-hires.md) for Terra inputs and test status.
- [`workflows/expression/rnaseqc2_aggregate_batched.wdl`](workflows/expression/rnaseqc2_aggregate_batched.wdl): Aggregates individual RNA-SeQC GCT, metrics, and optional insert-size files in batches before a final cohort merge.
- [`workflows/cell_type_specific_expression/deconvolution.wdl`](workflows/cell_type_specific_expression/deconvolution.wdl): Estimates or accepts LM22 proportions and uses TCA on linear CPM to create one BED for each retained major cell type.
- [`workflows/cell_type_specific_expression/prepare_cell_type_eQTL.wdl`](workflows/cell_type_specific_expression/prepare_cell_type_eQTL.wdl): Runs deconvolution and prepares an independent set of INT and scaled QTL inputs for each retained cell type.
- [`workflows/expression/prepare_eQTL.wdl`](workflows/expression/prepare_eQTL.wdl): Prepares INT, scaled, raw, and unscaled log2-CPM expression BED files from raw counts or a pre-normalized CPM or log2-CPM BED, plus phenotype PCs, optional QTL covariates, and optional residualized BEDs for INT and scaled outputs. Use `Log2CpmBedFile` with `ScaledPhenotypePCsAllOut` for expression outlier and haplo analysis. See the [outlier input mapping](docs/molecular-qtl-workflows.md#inputs-to-the-multi-omics-outlier-workflow).
- [`workflows/splicing/prepare_sQTL.wdl`](workflows/splicing/prepare_sQTL.wdl): Prepares INT, scaled, and raw splice BED files, plus phenotype PCs, optional QTL covariates, and optional residualized BEDs for INT and scaled outputs.
- [Torino RNA-seq coverage](workflows/torino/README.md) saves 5′ counts or per-base depth per sample. Use pooled or strand-separated tracks. Prepare a matching filter plan from the GTF and gene expression. Apply its masks in each sample batch and check the count threshold across all batches in the final chromosome merge.
- [`workflows/methylation/prepare_mQTL.wdl`](workflows/methylation/prepare_mQTL.wdl): Prepares an existing merged methylation BED as raw, INT, and scaled BED files. It filters and imputes features, removes connectivity outliers from the INT and scaled files, calculates phenotype PCs, and optionally merges additional covariates.
- [`workflows/proteomics/prepare_pQTL.wdl`](workflows/proteomics/prepare_pQTL.wdl): Prepares INT, scaled, and raw proteomics BED files, plus phenotype PCs, optional QTL covariates, and optional residualized BEDs for INT and scaled outputs.
- [`workflows/proteomics/normalize_pQTL.wdl`](workflows/proteomics/normalize_pQTL.wdl): Median-normalizes Olink NPX parquet files before pQTL preparation.
- [`workflows/methylation/ProcessMethylationSample.wdl`](workflows/methylation/ProcessMethylationSample.wdl) and [`workflows/methylation/AggregateMethylationCohort.wdl`](workflows/methylation/AggregateMethylationCohort.wdl): Terra-table sample and cohort entry points for pb-CpG-tools 5mC QTL preparation. Cohort aggregation accepts one compact output manifest rather than 22 Terra file arrays. [`workflows/methylation/merge_methylation.wdl`](workflows/methylation/merge_methylation.wdl) remains the source-BED manifest/shard wrapper.
- [Phased VCF to PLINK 2](docs/PhasedVcfToPlink.md) selects a cohort from phased VCFs and returns one PLINK 2 file set per chromosome and a combined QC report.
- [BEAGLE 5.5 for PLINK](docs/Beagle55Plink.md) requires a chromosome manifest and the GRCh38 map ZIP. It returns phased PLINK files with optional merging and indexed VCFs.
- [`workflows/genotype/prepare_VCF.wdl`](workflows/genotype/prepare_VCF.wdl): Prepares genotype data from an All of Us Hail MatrixTable.

See the [workflow catalog](workflows/README.md) for public entry points, internal building blocks, and maintenance conventions.

- [`workflows/genotype/trans_ld_regions.wdl`](workflows/genotype/trans_ld_regions.wdl): Defines conservative regions from trans associations and ancestry-specific PLINK LD.

## Common Options

The prepare scripts and workflows for eQTL, pQTL, and sQTL share this output pattern:

- `.INT`: Rank-based inverse normal transformed molecular phenotypes.
- `.scaled`: Centered and scaled molecular phenotypes. Raw-count and linear-CPM BED expression modes transform CPMs with `log2(CPM + 1)` before centering and scaling. Pre-normalized log2-CPM expression, proteomics, and splicing values are centered and scaled directly.
- `.raw`: Untransformed phenotype values after sample/feature filtering and BED formatting. Raw BEDs are emitted as workflow outputs but are not used for phenotype PCs or covariate merging.
- Connectivity outliers: `.INT` and `.scaled` BEDs have WGCNA sample connectivity outliers removed before downstream PC, covariate, or residualization steps. Removed samples are written to `*.connectivity_outliers.tsv`; raw BEDs keep all samples after the initial sample-list filter.
- `AdditionalCovariates`: Optional WDL input for eQTL, pQTL, and sQTL prepare workflows. When provided, the workflow runs [`workflows/common/MergeCovariates.wdl`](workflows/common/MergeCovariates.wdl) for both `.INT` and `.scaled` phenotype PCs.
- `ResidualizeNormalizedInputs`: Optional WDL toggle for eQTL, pQTL, and sQTL prepare workflows. When `true`, the workflow writes residualized BEDs for `.INT` and `.scaled` inputs; raw BEDs are not residualized.

See the linked docs above for full input and output details.

## Phenotype PC association scan

[`phenotype_pc_qtl`](workflows/phenotype_pc_qtl/phenotype_pc_qtl.wdl) is a standalone two-step stage that automatically converts covariate rows named `PC` followed by digits to PC phenotypes and runs tensorQTL trans with the remaining covariates. See [inputs, coordinate policy, and validation](docs/phenotype-pc-qtl.md).
