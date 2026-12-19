# Subset phased VCFs for QTL analysis

[PhasedVcfToPlink](../workflows/genotype/phased_vcf_to_plink.wdl) reads one phased VCF per autosome.
It selects participants before counting alleles. It returns one phased PLINK 2 file set per chromosome, a QC report and a table of absent IDs.

For example, a full-cohort record can have REF `A` and ALT `C,G`. If the selected samples carry only `A` and `G`, the output has REF `A` and ALT `G`.
The genotype `0|2` becomes `0|1`, and `2|0` becomes `1|0`.
A missing call stays missing. The workflow does not phase or impute genotypes.

## Run on Terra

1. Copy the [example manifest](../examples/genotype/PhasedVcfToPlink.manifest.tsv). Replace the paths with accessible `gs://` paths.
   Remove the `index` column if the indexes are next to the VCFs and use the standard filenames.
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
7. For the indexed pilot, check the `ValidateInputs` log for `mode=indexed` and the subset logs for `source=gcs_range`.
   Review QC, elapsed time, disk use and cost before you submit the remaining chromosomes.

## Choose the manifest format

Supply one tab-separated row per chromosome. Use the column names below in the order shown.
Both two-column and three-column manifests now run regions in parallel by default.

| Column | Requirements |
| --- | --- |
| `chromosome` | One row per autosome. Use `1` through `22` or `chr1` through `chr22`. The two forms refer to the same chromosome. |
| `vcf` | Coordinate-sorted, single-chromosome VCF with diploid GT calls. Streaming requires BGZF compression and a `.vcf.gz` or `.vcf.bgz` suffix. For an uncompressed `.vcf`, set `stream_gcs=false`. |
| `index` | Optional path to the matching `.tbi` or `.csi` file. Omit this column or leave a cell empty to find the index automatically on GCS. Keep the final tab for an empty cell. |

Supply the full sample list once. Each extraction task checks that list against the original VCF header before it reads variants.
It skips absent IDs and preserves the requested order for all matching IDs. An ID absent from one chromosome can still appear in another.
Check each PSAM file before combining results across chromosomes. The task stops if no requested IDs match its VCF.

The workflow rejects duplicate sample requests and chromosome mismatches.
It checks for partial calls and unphased heterozygotes only in the selected participants. Either condition stops the task.
It accepts unphased homozygotes and complete missing calls. It uses GT hard calls and discards full-cohort INFO fields, dosages and other FORMAT fields.
It assumes upstream variant and genotype QC is complete. It applies no additional FILTER, FT, GQ or depth rules.

## Read chromosome VCFs from Cloud Storage

| `stream_gcs` | `chunk_size_mb` | Index check in `ValidateInputs` | Extraction |
| --- | --- | --- | --- |
| `true` | Positive | Required | Parallel indexed reads within each chromosome |
| `true` | `0` | Required | One sequential stream per chromosome |
| `false` | Any valid value | Skipped | Cromwell downloads the entire VCF once per chromosome |

### How validation finds indexes

With `stream_gcs=true`, `ValidateInputs` checks each GCS index before any chromosome task starts.
If the manifest supplies a path, the task checks only that path. Otherwise, for a VCF named `chr22.vcf.gz`, it checks `chr22.vcf.gz.tbi` first.
It checks `chr22.vcf.gz.csi` only if the first object is absent. The same rule applies to `.vcf.bgz` files.

The task checks [GCS object metadata](https://docs.cloud.google.com/storage/docs/json_api/v1/objects/get) for a nonzero size.
A missing or empty index, a permission error or a persistent connection error stops validation for the entire manifest.
Check the paths in the error message and the VM service account permissions.
The workflow uses [Cromwell's volatile setting](https://cromwell.readthedocs.io/en/stable/optimizations/VolatileTasks/) on `ValidateInputs` to repeat the check on each run.

For example, the original two-column chromosome 22 manifest produces this log line when validation finds a TBI index.

```text
stage=ValidateInputs chromosome=22 index_source=discovered index_type=tbi mode=indexed
```

For a local test with `stream_gcs=true`, supply the index path explicitly. Automatic discovery applies to GCS objects.
Use an index built from the exact VCF. Rebuild it if you change or recompress the VCF.

The VM service account needs read access to the VCF and any index.
The task obtains a short-lived access token from the VM metadata service. Do not supply credentials in the manifest.
The workflow uses [Cromwell optional localization](https://cromwell.readthedocs.io/en/latest/optimizations/FileLocalization/) only for the source VCF.
Cromwell copies the manifest, sample list, index and downstream inputs to the tasks that need them.
It can retain intermediate files in the execution bucket.

### Monitor extraction progress

In Terra, open the `stdout` log for a `SubsetPhasedVcf` task. Search for `progress=`.
Each task reports progress in 5% steps. For example, this task has reached halfway through the third window on chromosome 22.

```text
stage=SubsetPhasedVcf window=chr22:20000001-30000000 part=3/6 progress=50% processed_sites=32000 retained_sites=21400 time=2026-12-18T22:30:00Z
```

The percentage measures genomic distance from the start of the window. Variant density can change, so the percentage does not predict the time remaining.
The last window uses the GRCh38 chromosome end. A sequential read treats the whole chromosome as one window.
`processed_sites` counts all records examined in the window. `retained_sites` counts records that passed the filters.

If a gap spans several steps, the task reports only the latest step. Empty windows go from 0% directly to 100%.
The task reports 100% after the reader and extraction finish successfully. The gather and PLINK tasks have their own logs.

### Indexed reads

`PrepareRegions` checks the index and the backend's handling of optional localization before the region tasks start.
If the backend always downloads the source, set `stream_gcs=false` and run one extraction per chromosome.
An indexed read failure stops the task. It does not trigger a full VCF download.

The workflow uses GRCh38 autosome lengths to calculate the number of regions.
The default width of 10 million bases gives six regions for chromosome 22.
In one-based VCF coordinates, the first covers positions 1–10,000,000 and the last starts at 50,000,001 and continues to the end of the chromosome.
Each record belongs to the region that contains its `POS`. A deletion that crosses a boundary counts once.

Each `SubsetPhasedVcf` task uses the local index to request its region through pysam.
A loopback HTTP server translates seeks into bounded GCS byte ranges and checks the returned `Content-Range`.
The reader pins each request to the same object generation within the task.
Individual ranges cannot verify the MD5 checksum of the entire object.

`GatherRegions` checks region order, VCF generation, headers, sample order and site counts.
It combines the compressed subsets in genomic order, sums site counts and counts each participant once per chromosome.
Empty regions are valid. The chromosome must retain at least one eligible record.
`MakePlink` runs once per chromosome. The output files and QC columns are the same in all modes.

Smaller regions allow more parallel tasks and shorter retries. They also increase VM startup costs and repeat header and index reads.
Reading all regions still transfers about one chromosome of compressed data, plus any repeated reads.
To compare modes, repeat the pilot with `chunk_size_mb=0` and a distinct output prefix.
Compare the QC counts, missing IDs, variant order, sample order and phased genotypes.

### Whole-chromosome reads

The sequential reader logs `source=gcs_stream` and transfers the complete object without saving a full copy on the task disk.
It selects one GCS object generation, checks the byte count and verifies the MD5 checksum when GCS provides one.
For compressed VCFs, it also checks the final BGZF block to detect truncated input.
If a transfer stops, the reader can resume at the next byte of that generation. It makes up to four attempts.
If the reader fails, the task fails even if pysam has processed some records.
The transfer runs in parallel with one HTSlib decoder. This lets the decoder stop if a pipe closes inside a compressed block.

If Cromwell supplies a local file, the task reads that file and logs `source=local_file`.
On a backend that always downloads inputs, set `stream_gcs=false` so the disk request includes the full source VCF.
This setting also restores the previous download method if the VM cannot access the source directly.

## Resources and filtering

| Optional input | Default | Meaning |
| --- | --- | --- |
| `chunk_size_mb` | `10` | Integer region width in millions of bases. Set to `0` to disable region extraction. |
| `stream_gcs` | `true` | Read from GCS. Set to `false` to disable region extraction and download each VCF once with Cromwell. |
| `billing_project` | Empty | Project ID for [Requester Pays](https://cloud.google.com/storage/docs/requester-pays) index checks and streaming reads. |
| `min_mac` | `1` | Minimum observed minor allele count, at least 1. |
| `min_maf` | `0.0` | Minimum minor allele frequency, from 0 to 0.5. |
| `include_thresholds_in_prefix` | `true` | Append `.macX.mafY` to the prefix. Set this to `false` to omit both labels without changing the filters. |
| `extraction_cpu` | `2` | vCPUs per extraction task. |
| `extraction_memory_gb` | `4` | RAM in GiB per extraction task. |
| `extraction_extra_disk_gb` | `20` | Extra SSD space in GB per extraction task for the subset VCF and temporary files. |
| `extraction_preemptible` | `0` | Maximum number of preemptible attempts per extraction task before Cromwell uses a standard VM. Set to `0` for standard VMs only. |
| `threads` | `4` | vCPUs and threads per PLINK task. |
| `extra_disk_gb` | `100` | Extra SSD space in GB per gather or PLINK task. |

The four extraction inputs apply to each region or whole chromosome that `SubsetPhasedVcf` processes.
Use positive integers for CPU, RAM and disk. Use a nonnegative integer for preemptible attempts.
To keep an earlier Terra configuration, copy the old `threads` value to `extraction_cpu` and the old `extra_disk_gb` value to `extraction_extra_disk_gb`.
Set `extraction_memory_gb` to `16` to keep the previous RAM request.

The extraction task adds the sizes of the sample list and any local index to the extra disk request.
With `stream_gcs=false`, the task also reserves space for the full source VCF.
The gather task needs space for the region subsets and the combined chromosome VCF.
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
Both thresholds stay the same in the `TOTAL` row. Read the columns by name.

| Column | Meaning |
| --- | --- |
| `chromosome` | Autosome number or `TOTAL`. |
| `input_samples` | Samples in the original VCF header. |
| `requested_samples` | IDs in the input list. |
| `selected_samples` | Requested IDs present in this VCF. |
| `dropped_samples` | Requested IDs absent from this VCF. |
| `min_mac` | Inclusive minimum minor allele count. |
| `min_maf` | Inclusive minimum minor allele frequency. |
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
