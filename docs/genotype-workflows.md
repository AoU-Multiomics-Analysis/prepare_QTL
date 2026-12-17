# Genotype Workflows

[Back to main README](../README.md)

These WDL workflows prepare or summarize genotype data for downstream QTL analysis.

## Beagle 5.5

[`Beagle55`](../workflows/genotype/beagle55.wdl) phases the cohort together and fills
missing diploid genotypes at existing sites. It uses [Beagle 5.5, build 27Feb25.75f](https://faculty.washington.edu/browning/beagle/beagle.html)
with seed 41722. It uses no external reference panel. The
[`impute=false` option](https://faculty.washington.edu/browning/beagle/beagle_5.5_17Dec24.pdf)
disables imputation of reference-only markers. Beagle still fills missing GTs
during phasing. The workflow adds no MAF or MAC filters.

### Terra inputs

Use one row per autosome in a Terra data table. Start with the
[example inputs](../examples/genotype/beagle55.inputs.json) and replace the example paths.

| Input | Requirement |
|---|---|
| `vcf` | One sorted autosome in a plain VCF, gzip VCF or BGZF VCF. Use `.vcf`, `.vcf.gz` or `.vcf.bgz`. Put GT first. Use diploid calls and represent missing genotypes as `./.`. |
| `genetic_map` | A plain four-column PLINK map for the same chromosome and genome build. Columns are chromosome, marker, cM and base position. Omit the header. |
| `chromosome` | Integer from 1 to 22. The contig names in the map and VCF must match exactly, including any `chr` prefix. |

For GRCh38, extract the matching text file from the [Beagle genetic map archive](https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh38.map.zip).
Use the version with `chr` for a VCF with `chr22` and the version without it for `22`.
Upload the selected map to accessible storage. No VCF index or JAR input is required.

The default phase task requests 8 CPUs, 64 GiB RAM and 200 GB SSD. The Java
heap uses 75% of the requested memory. The audit task requests 2 CPUs, 8 GiB
RAM and the same disk size. These are starting values. Size the disk for both
VCFs and check memory use on a representative chromosome before scaling up.

### Outputs and interpretation

| Output | Contents |
|---|---|
| `phased_vcf` | BGZF VCF with phased GT hard calls. Use the original VCF for input annotations and the original missingness pattern. |
| `phased_index` | Tabix index. Localize this file beside the VCF for indexed queries. |
| `beagle_log` | Beagle version, settings, sample and marker counts, iteration times and completion status. |
| `qc` | One TSV row with sample and variant counts, observed heterozygotes, filled genotypes, newly assigned ALT carriers and flagged carriers. |
| `overlaps` | One TSV row per flagged site. The file has only a header if no calls were flagged. |

The audit checks sample order, coordinates, REF and ALT alleles, and all observed
genotypes. It permits swaps of the two alleles. It rejects partial or haploid
input genotypes, incomplete phasing, remaining missing calls, and changed
observed allele pairs. It uses NumPy and pysam from a pinned BioContainer.
Only Beagle performs phasing. This check cannot measure switch error or
establish the accuracy of a filled genotype.

The overlap report flags an imputed ALT on the same phased copy as an observed
ALT when a simple deletion removes a base that the other record changes.
It checks biallelic SNPs and simple left-anchored deletions. It skips the
anchor base, insertions, symbolic alleles, multiallelic records and complex
substitutions in this screen. All records still undergo the genotype check.
The report counts each sample once per flagged site. Review these sites before
fine-mapping. The workflow leaves all flagged calls in the output.

The QC column `flagged_rare_site_pct` gives the percentage of sites with a
flag among biallelic sites with at least one new minor-allele carrier call
and an observed cohort MAF below 1%. It is `NA` if there are no such sites.
The denominator includes both REF-minor and ALT-minor sites. The screen can
only flag imputed ALT alleles. The QC file also gives counts of distinct
sites and of individual carrier calls. A participant can contribute a call
at more than one site. A flag indicates a possible conflict. It does not establish an error.

The output has no posterior dosage or probability estimates. Use GT allele
counts if the downstream analysis needs hard calls. The
[GitHub Actions test](../.github/workflows/beagle55.yml) uses synthetic genotypes
and runs both rendered task commands in the pinned images. It does not run Terra.

## `workflows/genotype/prepare_VCF.wdl`

Comprehensive genotype preparation workflow for All of Us (AoU) data starting from a Hail MatrixTable.

**Steps:**
1. Imports the `FilterMTAndExportToVCF` workflow from the [MTtoVCF](https://github.com/AoU-Multiomics-Analysis/MTtoVCF) repository to filter a Hail MatrixTable by sample list and allele count threshold and export a VCF.
2. Converts the VCF to PLINK2 binary format (`.pgen`/`.pvar`/`.psam`) using PLINK2.
3. Computes genotype PCs from the VCF using an R script.

**Inputs:** Hail MatrixTable URI, sample list, allele count threshold, maximum allele length, output prefix, cloud paths, genotype PCs R script.

**Outputs:** VCF file, PLINK2 files (`.pgen`, `.pvar`, `.psam`), genotype PCs TSV.

## `workflows/genotype/convertVCF2Plink.wdl`

Workflow that converts a VCF file to PLINK2 binary format.

**Steps:**
1. Runs `plink2 --make-pgen` to convert a VCF to PLINK2 `.pgen`/`.pvar`/`.psam` format, setting variant IDs to `CHR:POS_REF_ALT` and filtering to autosomes (`chr1` through `chr22`).

**Inputs:** VCF file, output prefix, maximum allele ID length.

**Outputs:** PLINK2 files (`.pgen`, `.pvar`, `.psam`).

## `workflows/genotype/calculateGenotypePCs.wdl`

Workflow that computes genotype principal components from a VCF file.

**Steps:**
1. Runs an R script, supplied as input, against the VCF to compute genotype PCs.

**Inputs:** VCF file, output prefix, genotype PCs R script.

**Outputs:** Genotype PCs TSV (`<OutputPrefix>_genetic_PCs.tsv`).

## `workflows/genotype/calculateAF.wdl`

Workflow that calculates allele frequencies from PLINK2 genotype files for a specified set of samples.

**Steps:**
1. Optionally strips a header row from the sample list file.
2. Runs `plink2 --freq` on the provided PLINK2 files restricted to the given sample list.

**Inputs:** PLINK2 files (`.pgen`, `.pvar`, `.psam`), sample list, output prefix, resource parameters.

**Outputs:** Allele frequency file (`<prefix>.afreq`).

## `workflows/genotype/calculateGenotypeDosage.wdl`

Workflow that extracts genotype dosage values from a VCF file.

**Steps:**
1. Uses `bcftools query` to extract sample IDs and `bcftools +dosage` to compute dosage from genotype (`GT`) fields.
2. Prepends a header row (`CHROM`, `POS`, `REF`, `ALT`, sample IDs) and compresses the output with bgzip.
3. Indexes the output with tabix.

**Inputs:** VCF file (`.vcf.gz`), number of threads.

**Outputs:** Bgzipped dosage matrix (`<vcf_basename>.dose.tsv.gz`) and its tabix index.
