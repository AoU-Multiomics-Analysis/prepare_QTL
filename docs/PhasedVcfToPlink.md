# Subset phased VCFs for QTL analysis

[PhasedVcfToPlink](../workflows/genotype/phased_vcf_to_plink.wdl) reads one phased VCF per autosome.
It selects participants before counting alleles. It returns one phased PLINK 2 file set per chromosome, a QC report and a table of absent IDs.

For example, a full-cohort record can have REF `A` and ALT `C,G`. If the selected samples carry only `A` and `G`, the output has REF `A` and ALT `G`.
The genotype `0|2` becomes `0|1`, and `2|0` becomes `1|0`.
A missing call stays missing. The workflow does not phase or impute genotypes.

## Run on Terra

1. Copy the [example manifest](../examples/genotype/PhasedVcfToPlink.manifest.tsv). Replace the VCF paths with accessible `gs://` paths.
   For a pilot, keep the header and the chromosome 22 row.
2. Prepare a [sample list](../examples/genotype/PhasedVcfToPlink.samples.txt). Use one exact VCF sample ID per line, without a header.
   For an existing PLINK cohort, use its IID column. Preserve leading zeros. The list sets the output sample order.
3. Upload the two files. Set `PhasedVcfToPlink.manifest` and `PhasedVcfToPlink.sample_list` to their respective paths.
4. Set the required `PhasedVcfToPlink.output_prefix` to a cohort name such as `RNA.v9`.
   Use 1 to 128 characters. Start with an ASCII letter or digit. You can also use periods, underscores and hyphens after the first character.
   The workflow adds the MAC and MAF thresholds automatically. Enter only the base name in the [example inputs](../examples/genotype/PhasedVcfToPlink.inputs.json).
5. For a Terra data table, import the [example cohort table](../examples/genotype/PhasedVcfToPlink.terra.tsv).
   Use one row per cohort. Bind the three inputs to `this.manifest`, `this.sample_list` and `this.output_prefix`.
6. For a Requester Pays source bucket, set `PhasedVcfToPlink.billing_project` to an authorized Google Cloud project ID.
7. Check the pilot log for `source=gcs_stream`. Review the QC and disk use before submitting the remaining chromosomes.

Use the phased output VCFs from your data release. Supply a tab-separated manifest with exactly two columns.

| Column | Requirements |
| --- | --- |
| `chromosome` | One row per autosome. Use `1` through `22` or `chr1` through `chr22`. The two forms refer to the same chromosome. |
| `vcf` | Coordinate-sorted, single-chromosome VCF with diploid GT calls. Use `.vcf`, `.vcf.gz` or `.vcf.bgz`. Use BGZF for compressed files. |

Supply the full sample list once. Each chromosome task checks that list against the original VCF header before it reads variants.
It skips absent IDs and preserves the requested order for all matching IDs. An ID absent from one chromosome can still appear in another.
Check each PSAM file before combining results across chromosomes. The task stops if no requested IDs match its VCF.

The workflow rejects duplicate sample requests, partial calls, unphased heterozygotes and chromosome mismatches.
It accepts unphased homozygotes and complete missing calls. It uses GT hard calls and discards full-cohort INFO fields, dosages and other FORMAT fields.
It assumes upstream variant and genotype QC is complete. It applies no additional FILTER, FT, GQ or depth rules.

## Read chromosome VCFs from Cloud Storage

By default, each chromosome task streams its source VCF from Google Cloud Storage (GCS) into pysam.
It reads the header first, selects the matching samples and processes variants as the bytes arrive.
The task transfers the entire compressed object. It needs no tabix index or full copy of the source on the task disk.
The task writes an intermediate compressed VCF containing only retained sites and requested genotypes.
Cromwell can retain intermediate files in the execution bucket.

The VM service account needs read access to the object.
The task obtains a short-lived access token from the VM metadata service. Do not supply credentials in the manifest.
The reader selects one GCS object generation and checks the byte count. It verifies the MD5 checksum when GCS provides one.
For compressed VCFs, it also checks the final BGZF block to detect truncated input.
If a transfer stops, the reader can resume at the next byte of that generation. It makes up to four attempts.
If the reader fails, the task fails even if pysam has processed some records.
The transfer runs in parallel with one HTSlib decoder. This lets the decoder stop if a pipe closes inside a compressed block.

The workflow uses [Cromwell optional localization](https://cromwell.readthedocs.io/en/latest/optimizations/FileLocalization/) only for the source VCF.
The manifest, sample list and all downstream inputs still use normal localization.
If Cromwell supplies a local file, the task reads that file and logs `source=local_file`.
On a backend that always downloads inputs, set `stream_gcs=false` so the disk request includes the full source VCF.
This setting also restores the previous download method if the VM cannot access the source directly.

## Resources and filtering

| Optional input | Default | Meaning |
| --- | --- | --- |
| `stream_gcs` | `true` | Stream the source VCF. Set to `false` to download it with Cromwell before extraction. |
| `billing_project` | Empty | Project ID for [Requester Pays](https://cloud.google.com/storage/docs/requester-pays) requests from the streaming reader. |
| `min_mac` | `1` | Minimum observed minor allele count, at least 1. |
| `min_maf` | `0.0` | Minimum minor allele frequency, from 0 to 0.5. |
| `include_thresholds_in_prefix` | `true` | Append `.macX.mafY` to the prefix. Set this to `false` to omit both labels without changing the filters. |
| `threads` | `4` | Requested CPUs per subset or PLINK task. |
| `extra_disk_gb` | `100` | Additional local SSD space in GB per chromosome task. Increase for large subsets. |

The subset task requests 16 GiB of RAM. In streaming mode, it requests disk for the sample list plus `extra_disk_gb`.
Allow enough space for the compressed subset VCF. With `stream_gcs=false`, the task also reserves space for the full source VCF.
The PLINK task requests 8 GiB of RAM and disk for twice the subset VCF size, small inputs and extra space.
Terra can run multiple chromosomes in parallel.

Both cutoffs are inclusive. For each eligible record the workflow uses the smaller of the observed REF and ALT counts as MAC.
MAF is MAC divided by the number of called alleles. Fully missing genotypes contribute to neither count.
The workflow keeps both SNPs and sequence indels. It keeps the original REF and the single observed ALT.
It does not split records with multiple observed ALTs or assign a new REF.

## Outputs

The workflow uses the same prefix for PLINK files, logs and both reports.
For example, set `output_prefix` to `RNA.v9`.

| `min_mac` | `min_maf` | `include_thresholds_in_prefix` | Chromosome 22 PGEN file |
| --- | --- | --- | --- |
| `1` | `0.0` | `true` | `RNA.v9.mac1.maf0.chr22.pgen` |
| `5` | `0.01` | `true` | `RNA.v9.mac5.maf0.01.chr22.pgen` |
| `5` | `0.01` | `false` | `RNA.v9.chr22.pgen` |

The arrays `chromosomes`, `pgen`, `pvar`, `psam` and `plink_log` use manifest order.
The `.pvar`, `.psam` and `.log` files share the same name as the `.pgen` file up to the extension.
The prefix changes filenames only. Variant IDs use the retained alleles, for example `chr22:100_A_G`.
The workflow fails if two retained records have the same ID or a chromosome has no eligible records.
It checks the sample order, variant count, chromosome label and alleles after PLINK conversion.

With the default settings, `dropped_samples` is `RNA.v9.mac1.maf0.phased_vcf.dropped_samples.tsv`. It has one row per absent ID and chromosome.
The columns are `chromosome` and `sample_id`. Rows follow manifest order and then sample list order.
An ID missing from two chromosomes appears twice. If all IDs match, the file contains just the header.
Treat this file as participant data. A missing genotype alone does not remove a sample.

With the default settings, `qc_report` is `RNA.v9.mac1.maf0.phased_vcf.qc.tsv`. It has one row per chromosome and a `TOTAL` row.
In the total row, `selected_samples` counts IDs present in every VCF.
The `dropped_samples` column counts distinct requested IDs absent from at least one VCF.
If input sample counts differ, the total for `input_samples` is `NA`.
Site counts sum across chromosomes. Separate records at the same position count separately.

| Column | Meaning |
| --- | --- |
| `input_samples` | Samples in the original VCF header. |
| `requested_samples` | IDs in the input list. |
| `selected_samples` | Requested IDs present in this VCF. |
| `dropped_samples` | Requested IDs absent from this VCF. |
| `input_sites` | All input records on the chromosome. |
| `original_no_alt`, `original_biallelic`, `original_multiallelic` | Source records with zero, one or multiple listed ALT alleles. |
| `all_missing` | No called genotypes in the selected samples. |
| `monomorphic` | One observed allele, including sites fixed for an ALT. |
| `two_alts_no_ref` | Two observed ALTs and no observed REF. |
| `remaining_multiallelic` | Three or more observed alleles. |
| `recovered_biallelic` | Originally multiallelic records with REF and one observed ALT before sequence and frequency checks. |
| `non_sequence` | Excluded REF/ALT pairs with a symbolic or non-ACGTN allele, a spanning deletion marker or identical alleles. |
| `below_mac`, `below_maf` | Records excluded by each threshold. The MAC check runs first. |
| `retained_sites` | Records in the final PVAR. |
| `retained_recovered` | Retained sites that were multiallelic in the source. |
| `missing_gt_retained` | Missing participant genotypes across retained records. |

To reconcile `input_sites`, sum the seven exclusion counts and `retained_sites`.
The two recovery counts describe subsets and must be excluded from that sum.
The [GitHub Actions smoke test](../.github/workflows/phased-vcf-to-plink.yml) simulates GCS responses, compares streaming and local results, and checks interrupted reads.
It also checks localization and re-exports PLINK genotypes to verify phase and missingness.
The complete workflow has not been tested on Terra.
