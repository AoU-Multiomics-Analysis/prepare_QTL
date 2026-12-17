# Beagle 5.5

Use [`Beagle55Plink`](../workflows/genotype/beagle55_plink.wdl) to phase one cohort across one or more autosomes in a single Terra submission.
The workflow reads a tab-separated manifest and processes each chromosome separately.
Each chromosome uses all study samples in its PLINK files.
By default the workflow returns a phased PLINK 2 file set for each chromosome, QC reports and logs.

| Optional input | Default | Effect when enabled |
| --- | --- | --- |
| `output_vcf` | `false` | Also return each phased VCF and its tabix index. |
| `merge_plink` | `false` | Also combine the phased chromosomes into one PLINK 2 file set. |

The two settings are independent. For a single genome-wide PLINK file set, set `Beagle55Plink.merge_plink` to `true`.
Keep `Beagle55Plink.output_vcf` at `false` unless you need the VCFs.
Both options retain the individual chromosome PLINK files.

## Run with a PLINK manifest

1. Copy the [example manifest](../examples/genotype/Beagle55Plink.manifest.tsv) or use an existing four-column PLINK 2 manifest.
2. Keep the header and one row per requested chromosome. For a pilot, keep only chromosome 22.
3. Replace the paths with accessible `gs://` paths. Upload the TSV as a file.
4. Set `Beagle55Plink.manifest` to the TSV path. See the [input example](../examples/genotype/Beagle55Plink.inputs.json).
5. For the pooled GRCh38 analysis, set `Beagle55Plink.genetic_map_archive` to the uploaded [Beagle GRCh38 map ZIP](https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh38.map.zip). Leave the ZIP compressed.
6. Leave out the reference panel to fill only gaps at study markers. Check the QC report for each chromosome.

If you use a Terra data table, import the [cohort table example](../examples/genotype/Beagle55Plink.terra.tsv) with one row per submission.
Use `beagle_cohort` as the entity type. Bind `manifest` to `this.manifest` and `genetic_map_archive` to `this.genetic_map_archive`.
The manifest is a separate file. Its header starts with `chromosome`.

### File columns

Use one PLINK format per TSV. Separate the following column names with tabs, in the order shown.

| Format | Required columns | File requirements |
| --- | --- | --- |
| PLINK 2 | `chromosome`, `pgen`, `pvar`, `psam` | Use a PGEN with an internal index, a plain PVAR and the matching PSAM. |
| PLINK 1 | `chromosome`, `bed`, `bim`, `fam` | Check the BIM alleles. PLINK can use the second allele as a provisional reference. |

Use `1` through `22` or `chr1` through `chr22`. The workflow rejects duplicates, including `22` and `chr22` together.
Use paths with the matching file extensions. You can reuse a PSAM or a complete PLINK file set across rows.
PLINK selects the requested chromosome. Use sorted diploid data and unique individual IDs (IIDs).
The workflow checks sample order within each row. Supply the same cohort for each row if the analysis requires it.

The validation task checks the TSV and selects any requested archive members.
Cromwell then localizes each PLINK, map and panel file as a typed WDL input.
The validation task does not open the genotype paths. A valid TSV alone cannot establish access to those files.

### Optional columns

Append either or both columns. Use `.` for an absent value in a row.

- **`genetic_map`** supplies a plain PLINK map for this chromosome. Omit the archive when you supply individual maps.
  The four fields are chromosome, marker ID, genetic position in cM and physical position in bp. Omit the header.
  The VCF uses the map label, such as `22` or `chr22`. The archive option selects the numeric GRCh38 maps by chromosome.
  **If you omit both map options, Beagle uses 1 cM per Mb.** Supply the archive to reproduce the pooled map setting.
- **`reference_panel`** supplies a phased `.bref3`, `.vcf`, `.vcf.gz` or `.vcf.bgz` file.
  Use the same genome build, chromosome label, marker order and alleles as the study.
  The panel must contain all study markers. The audit fails if Beagle drops a study marker.
  Panel IDs can replace study IDs in the VCF and PVAR. Match records by position and alleles.
  With a panel, Beagle can add markers. Set `output_vcf` to `true` for VCF dosage estimates and the `IMP` flag. The PLINK outputs contain hard calls.

## Phasing and checks

PLINK 2 removes the input phase and dosage fields before VCF export. It retains the hard calls and missing genotypes.
It does not split multiallelic markers or apply a new MAF or MAC filter.
[Beagle 5.5, build 27Feb25.75f](https://faculty.washington.edu/browning/beagle/beagle.html) phases the cohort together.
Without a reference panel, the workflow sets `impute=false`. Beagle still fills missing study genotypes during phasing.
See the [Beagle manual](https://faculty.washington.edu/browning/beagle/beagle_5.5_17Dec24.pdf).

The audit checks the sample order, study markers, alleles and observed genotype pairs.
The order of the two alleles in a genotype can change. REF and ALT must stay the same. It rejects a study marker with no observed genotype and any unphased or incomplete output call.
The audit restores provisional reference flags (`INFO/PR`) before the PLINK import.
The import uses phased GT calls and restores the study sample fields after an IID order check.
Keep the source files for the original missingness pattern.

## Outputs

All nonempty output arrays follow manifest order. Match entries by the same index in `chromosomes`, even if tasks finish in a different order.
If you used the previous single-chromosome workflow, update the Terra output attributes to accept arrays.

| Output | Contents per row |
| --- | --- |
| `chromosomes` | Autosome number as an integer |
| `phased_pgen`, `phased_pvar`, `phased_psam` | Phased PLINK 2 hard calls, variants and sample information |
| `phased_vcf`, `phased_index` | Compressed VCF and its tabix index if requested. Both arrays are empty by default. |
| `qc` | One summary row with study, added marker, filled genotype, carrier and flag counts |
| `overlaps` | One row per flagged study site, or a header only |
| `export_log`, `beagle_log`, `import_log` | Logs for PLINK export, phasing and PLINK import |

Beagle uses VCFs internally for phasing, QC and conversion to PLINK. With `output_vcf=false`, the audit skips tabix indexing.
Cromwell can retain intermediate VCFs in the execution bucket. The switch controls the workflow outputs.

### Merge the scattered results

With `merge_plink=true`, one task runs after the per-chromosome imports finish.
It returns `merged_pgen`, `merged_pvar`, `merged_psam` and `merge_log`. These outputs are absent by default.
The task orders chromosomes numerically and checks that the PSAM files are identical, including sample order and metadata.
It checks the merged sample IDs, marker count, positions, IDs and alleles. Different sample sets cause an error.
For one chromosome the task copies the phased files. It does not merge VCFs or rephase genotypes.
The default `merge_disk_gb` is 500 GB. Allow space for all the input files, the merged files and temporary files.

### Interpret the QC report

Check that `observed_gt + filled_gt = samples × study_markers` and `output_markers = study_markers + added_markers`.
The fields `chrom` and `variants` repeat `chromosome` and `study_markers` for earlier QC readers.

The overlap check compares a new ALT allele with an observed ALT allele on the same phased chromosome copy.
It checks biallelic SNPs and simple left-anchored deletions. It excludes the retained anchor, insertions, symbolic alleles,
multiallelic records and complex substitutions. Each participant counts once per flagged site. The workflow retains all flagged calls.

A rare site has an observed cohort minor allele frequency below 1% before filling gaps.
The minor allele can be REF or ALT. The denominator for `flagged_rare_site_pct` includes biallelic sites with at least one new minor allele carrier.
The numerator counts these sites with any flag. The percentage is `NA` if the denominator is zero.
`flagged_rare_calls` counts only flagged individuals who received the minor allele at a missing genotype.
A flag indicates a possible conflict. The workflow does not run a masking test or measure phasing accuracy.

## Resources and validation

Each Beagle task requests 8 CPUs and 64 GiB by default. The Java heap uses 75% of this memory.
The default seed is 41722. The limit is 4,000,000 markers per window. The minimum limit is 100,000.
Each chromosome task requests 200 GB of local SSD by default. Allow space for the input, intermediate and output files.
Terra can run several chromosomes at the same time.

The [GitHub Actions test](../.github/workflows/beagle55-plink.yml) renders cloud paths with Cromwell and exercises the task commands on synthetic data in pinned images.
No complete Terra run has been verified for this manifest workflow.
