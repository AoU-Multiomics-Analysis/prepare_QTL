# Phase and impute one chromosome with BEAGLE 5.5

[`beagle55_plink.wdl`](../workflows/genotype/beagle55_plink.wdl) processes one diploid human autosome per Terra row.
It selects the requested chromosome from the PLINK files. It keeps all study samples together.

| Goal | Set `reference_panel` to | Result |
|---|---|---|
| Phase the cohort and fill missing genotypes at study markers | Leave this input empty | BEAGLE fills missing calls during phasing. The marker set stays the same. |
| Also impute markers from a reference panel | A phased `.bref3`, `.vcf`, `.vcf.gz` or `.vcf.bgz` file | BEAGLE adds reference markers and reports dosage estimates in the VCF. |

The workflow uses [BEAGLE 5.5, release 27Feb25.75f](https://faculty.washington.edu/browning/beagle/beagle.html).
In the first mode, `impute=false` disables the addition of reference markers.
BEAGLE still fills missing study genotypes. See the [BEAGLE manual, sections 3 and 5](https://faculty.washington.edu/browning/beagle/beagle_5.5_17Dec24.pdf).

## Prepare the inputs

1. Select a chromosome from 1 to 22. Use one complete file set for each row.
   - For PLINK 2, supply `pgen`, `pvar` and `psam`. Use a PGEN with an internal index.
   - For PLINK 1, supply `bed`, `bim` and `fam`.
2. Check that each sample has a unique individual ID (IID). The workflow uses the IID as the VCF sample name.
3. Check that the markers are sorted by position. Verify that the input contains diploid genotype calls.
   PLINK exports hard calls. The workflow does not use input dosages to reconstruct missing calls.
4. Check the reference alleles, especially for BED input. PLINK can use the second BIM allele as a provisional reference.
   The workflow restores the PLINK `INFO/PR` flag on affected study markers after phasing.
   The flag indicates that the reference allele still needs verification.
5. Use a genetic map for the same chromosome and genome build when available.
   Supply a plain text PLINK map with four columns and no header.
   The columns contain the chromosome, marker ID, position in cM and position in base pairs.
   Use one label throughout the file, such as `22` or `chr22`. The workflow uses this label in the VCF.
   Without a map, it uses numeric chromosome labels and BEAGLE assumes 1 cM per Mb.

### When you supply a reference panel

Use a panel with complete phased diploid genotypes. Check the genome build and chromosome label.
Check that every study marker occurs in the same order in the panel.
The chromosome, position, REF allele and ALT alleles must match.
The workflow does not change strands, align alleles or convert coordinates between genome builds.

**BEAGLE can omit study markers that are absent from the panel.**
The workflow fails the audit if it loses a study marker. Verify panel coverage before a large run.
Panel marker IDs can differ from study IDs. Use coordinates and alleles to identify the same marker across files.

## Configure Terra on Google Cloud

1. Copy the [22-row example table](../examples/genotype/Beagle55Plink.terra.tsv).
2. Replace each example path with the correct `gs://` path. The example uses GRCh38 maps.
3. [Import the TSV into Terra](https://support.terra.bio/hc/en-us/articles/6197368140955-How-to-make-a-data-table-from-scratch-or-a-template).
4. Select `beagle_chromosome` as the root entity type. Configure the [workflow inputs](https://support.terra.bio/hc/en-us/articles/4415971884827-How-to-configure-workflow-inputs) as shown below.
5. Set each output attribute to `this.` followed by its output name, such as `this.phased_pgen`.
6. Check the QC report for one row before you process the other rows.

| Workflow input | Terra expression | When to use it |
|---|---|---|
| `chromosome` | `this.chromosome` | Always. Use the integer column. |
| `pgen`, `pvar`, `psam` | `this.pgen`, `this.pvar`, `this.psam` | PLINK 2 input |
| `bed`, `bim`, `fam` | `this.bed`, `this.bim`, `this.fam` | PLINK 1 input. Replace the three PLINK 2 columns. |
| `genetic_map` | `this.genetic_map` | Recommended. Use the map for this row. |
| `reference_panel` | `this.reference_panel` | Add this column for panel imputation. |

Leave unused inputs empty. Terra supplies each file to the workflow separately.
For a single run with direct paths, see the [chromosome 22 input example](../examples/genotype/Beagle55Plink.inputs.json).

### Resources

BEAGLE uses 8 threads and 64 GiB of memory by default. The Java heap uses 75% of that memory.
Each task requests 200 GB of local SSD space. The other tasks each use 2 CPUs and 8 GiB of memory.
Adjust `threads`, `memory_gb` and `disk_gb` for the sample count and file sizes.
Allow space for the input files, intermediate files and outputs in each task.
If the study contains provisional reference alleles, the audit writes another compressed VCF to restore their flags.
To decrease peak memory use, reduce `window_markers` from 4,000,000 to a value of at least 100,000.
Keep `seed` (default 41722) and `threads` fixed for repeat runs.

## Check the outputs

| Output | Contents |
|---|---|
| `phased_pgen`, `phased_pvar`, `phased_psam` | PLINK 2 files with phased hard calls. The PSAM retains the study sample fields after the IID order check. |
| `phased_vcf`, `phased_index` | BEAGLE VCF and tabix index. With a panel, use the VCF for DS, DR2 and the IMP flag. |
| `qc` | Sample, marker and genotype counts for this chromosome. |
| `export_log`, `beagle_log`, `import_log` | PLINK export, BEAGLE and PLINK import logs. |

The workflow imports the phased GT field into PGEN. [PLINK 2 recalculates hard calls when it imports dosages](https://www.cog-genomics.org/plink/2.0/input#vcf).
Keep the VCF if you need the BEAGLE dosage estimates.

The audit checks sample identity and order, marker order, alleles and every observed genotype.
It permits the two alleles in a genotype to change order during phasing.
It rejects missing or unphased output calls. A successful report satisfies both equations.

- `observed_gt + filled_gt = samples × study_markers`
- `output_markers = study_markers + added_markers`

These checks establish that the files agree. To estimate accuracy, mask observed calls and compare the predictions with the original genotypes.
Review missing calls near overlapping deletions separately. A complete genotype can still be incorrect.

## Validation

The [GitHub Actions test](../.github/workflows/beagle55-plink.yml) uses published container images pinned by digest.
It checks WDL 1.0, the example inputs, workflow expressions and file localization.
It runs the task commands with synthetic samples and checks the phased PLINK files against the VCF.
These checks do not establish that the complete workflow runs on Terra.
