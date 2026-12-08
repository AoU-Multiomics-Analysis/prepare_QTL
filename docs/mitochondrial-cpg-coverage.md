# Mitochondrial CpG coverage

The module has synthetic tests. A project calibration requires the chrM pileups and a matched NUMT mask.

## Purpose

Compare apparent chrM methylation and CpG call retention around the current 10-read QTL filter. Native chrM supplies a background benchmark. A site-level false-positive rate requires the same analysis on known unmethylated DNA. The module applies a coordinate mask to calls. Filtering individual reads requires a new pileup upstream.

## Inputs and run command

Use single-contig, combined pb-CpG-tools model-mode BEDs from one caller configuration. Keep the original headers and one full-depth BED for each donor. The module compares caller version, pileup and site modes, coverage and mapping-quality settings, and the base-modification caller when recorded. A complete BED may contain only a header. Supply a NUMT mask in zero-based, half-open chrM coordinates. It must describe the mitochondrial spans that correspond to nuclear insertions. Use one exact contig name in both inputs. The default is `chrM`.

Declare the same verified reference accession for the calls and mask. The example uses `NC_012920.1` and the default contig length of 16,569 bases. A BED alone cannot establish which reference sequence the producer used. The module checks the declared length and any `##reference=` metadata present in the inputs.

Use a tab-separated manifest with columns `donor_id`, `run_id`, `target_depth`, `seed`, `status`, and `bed`. Set `run_id` to `full` for the full-depth row and leave its target and seed blank. Each completed run needs a BED. Paths can be relative to the manifest. Leave paths blank for `no_eligible_reads` and `skipped_insufficient_depth`.

```bash
python3.11 tools/mitochondrial_cpg_coverage/run.py \
  --manifest /path/to/runs.tsv \
  --numt-mask /path/to/numt.chrM.bed \
  --bed-reference NC_012920.1 --mask-reference NC_012920.1 \
  --output-dir /path/to/new/results
```

For the Terra outputs, use `--workflow-run DONOR RUN_MANIFEST` instead of `--manifest`. Repeat it for each donor. Use a separate directory per donor with the BEDs beside the local `run_manifest.tsv`. Use the same donor label for all seeds from that donor. Do not treat multiple libraries from one donor as independent donors. The module uses Python 3.11, `Rscript`, `ggplot2`, `dplyr`, `readr`, `tidyr`, `scales`, and `patchwork`. [Terra downsampling workflow](../workflows/methylation/README.md#cpg-calling-at-different-depths)

For `--workflow-run`, group manifests by the depth measure used to set the targets.

- Manifests with `mean_aligned_depth` use approximate mean aligned depth across the contig.
- Manifests with `median_cpg_coverage` use approximate median CpG coverage. The workflow estimates the sampling fraction from the median coverage of the full-depth BED.
- Manifests without either column form their own group. A manifest needs a single depth measure at most.

The coverage analysis uses each site's observed BED `cov` for all three groups.

The Terra workflow runs Himito before downsampling and defaults to `fraction_max_methylation=1.0`. This value keeps the alignment-based NUMT filter and preserves reads with high methylation scores. Lower values can exclude reads based on methylation. Use `--read-filter` for a descriptive label. With `--workflow-run`, the module verifies one value of `himito_fraction_max_methylation` across all input rows and records it in `settings.tsv`. Analyze legacy manifests with an unrecorded cutoff in a separate invocation. Check whether Himito's read-count cap affects the intended full-depth input. [Himito study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13655166/) · [Filter implementation](https://github.com/broadinstitute/Himito/blob/main/src/filter.rs#L81-L109)

## Measurements

- **Panel.** A donor's panel contains the combined calls from its full-depth BED after NUMT masking. Each CpG spans two bases from the BED start. The mask excludes a site if either base overlaps. The module uses this panel for all of that donor's runs and does not select sites by methylation score.
- **Upper tail.** `tail.tsv` reports weighted median, 95th percentile, and 99th percentile of `mod_score` by exact observed BED `cov` in the downsampled runs. At each observed coverage, give each contributing donor equal weight. Divide the donor weight equally among its observed panel sites, then divide each site weight among its calls at that coverage. `exceedance.tsv` uses the same weights to report the fraction of scores at or above 5% and 10% by default. Use repeated `--score-threshold` options to set other methylation thresholds. Observed sites and donors can differ by coverage even when the full panel is fixed.
- **Retention.** `retention.tsv` gives the fraction of each fixed panel that has an emitted call at or above each requested coverage cutoff. Calculate this separately by target-depth arm and for full depth. Average available seeds within each donor, then average donors equally. A missing call or `no_eligible_reads` contributes zero retained sites. A `skipped_insufficient_depth` run is unavailable. Donor counts can differ by arm. The `eligible_sites` column sums panel sizes over available runs and describes support for the donor-weighted fraction.
- **Uncertainty.** The rate tables give pointwise 95% percentile intervals across donor bootstrap draws, with 1,000 replicates and seed 1 by default. Blank intervals indicate fewer than five donors, identical donor values, or fewer than two bootstrap replicates. The intervals describe variation across sampled donors conditional on the panel and available calls. Seed rows and linked CpGs do not count as independent donors.

`run_status.tsv` summarizes available and unavailable runs. `mask_qc.tsv` gives counts before masking, after masking, and on the full-depth panel. In de novo mode a downsample can emit a site that is outside its full-depth panel. The last count excludes these sites from both metrics. `caller_settings.tsv` records the checked caller profile. `input_fingerprints.tsv` records the mask and combined input digests without exposing donor paths.

`coverage_calibration.pdf` and `.png` mark the 10-read cutoff when it is in view. The plots start at the caller's declared minimum coverage. The Terra workflow uses a four-read minimum, so retention at cutoffs of one through four includes the same emitted calls. `--max-cutoff` sets the maximum retention cutoff and the plot limit. The default is 30 reads. The score tables keep all observed coverages.

## Merged CpG table

`cpg_calls.tsv.gz` has one row for each observed call on the donor's NUMT-masked full-depth panel. It includes the full-depth calls and the calls from each completed draw. The columns are `donor_id`, `run_id`, `target_depth`, `seed`, `chrom`, `begin`, `end`, `coverage`, `mod_score`, and `discretized_mod_score`.

`begin` and `end` preserve the zero-based, half-open one-base span in the source BED. `coverage` is the observed BED `cov`. Both score fields are percentages. `mod_score` is the model score. `discretized_mod_score` preserves the score from the combined BED and is blank when the source does not include it. The full-depth rows have `run_id=full` and blank values for `target_depth` and `seed`. Use the input run manifest with this table to account for runs or sites with missing calls.

The Terra downsampling workflow also emits the table directly. Supply its `numt_mask` input to apply the same position mask during export. The standalone analysis uses the BEDs and manifests to calculate the summary statistics and plots.

## Figures from the cohort call table

Run [PbCpgCoverageAnalysis](../workflows/methylation/PbCpgCoverageAnalysis.wdl) with `cpg_calls` from the cohort workflow and a published mitochondrial analysis image in `docker_image`. Pass the corresponding `sample_ids` and `run_manifests` arrays in the same order so the analysis can verify the Himito filter and count eligible draws with no emitted sites. To generate figures at the end of a new cohort run, set its optional `coverage_analysis_image` input. The analysis uses the existing merged table and requires no BAM inputs. Set `fraction_max_methylation=0.2` in the downsampling workflow to reproduce the filter setting of the 100-donor example.

For a local run with Python, NumPy, R, dplyr, ggplot2, readr, scales, and tidyr, use the merged table directly.

```bash
python3 tools/mitochondrial_cpg_coverage/analyze_cohort.py \
  --calls cpg_calls.tsv.gz --target-depth 10 --score-cutoff 41.7 \
  --boundary-exclude-bp 500 --output-dir results
Rscript --vanilla tools/mitochondrial_cpg_coverage/scripts/plot_cohort.R results
```

The paired manifest lists are optional when only the merged table is available. In that case, the analysis uses the draws represented by emitted calls and records that availability was inferred. The merged table already applies any configured NUMT interval mask. The reporting workflow calculates its full-depth panel from that table.

- **A. Full-depth CpG tracks and background estimates.** The circular tracks in `methylation_circos.pdf` include CpGs scored in at least 95% of full-depth donors. The outer orange track shows mean pb-CpG-tools `mod_score`. The inner purple track shows mean observed read depth. Each track starts at zero along its inner edge. The histogram compares per-donor METAFORA-style chrM error estimates from all scored CpGs and from the shared CpGs. Both sets include eligible sites in the grey window. [METAFORA Figure 3C calculation](https://github.com/tjense25/METAFORA/blob/d0d72aaf16a2ac2945b3a4a8e1a41fd77c8dfcd6/paper_scripts/Mitochondria_error_rate_analysis.R#L8-L16)
- **B. Donor score distributions.** `donor_score_histogram.pdf` shows the percentage of scored donors in each bin, by target and at full depth. For each donor and draw, divide the count of CpGs above the score cutoff by the count of scored CpGs. The score comparison is strict (`>`). Give each scored donor equal weight within a target by averaging across that donor's scored draws. The upper tick labels show percentages of scored CpGs. For the approximate counts below, take the median number of scored CpGs within each donor, then the median across donors in that target. `donor_score_histogram.tsv` keeps the full set of nonempty bins. The plot groups values of 3% or more into one bin.
- **C. Observed specificity.** `specificity.pdf` shows the percentage of scored CpG calls at or below each plotted cutoff (20%, 30%, 40%, and 50%). Pool all downsampling targets by actual per-CpG read depth. Exact includes calls at that depth. Minimum includes calls at that depth or higher. Average counts across available seeds within each donor and target before pooling. Both views label 99% and set their other y-axis ticks independently. `pooled_specificity.tsv` includes the weighted and raw counts. The lower plots count distinct donors at each coverage. Open points indicate fewer than `min_donors` scored donors. The rate describes the filtered native chrM background. An assay false-positive estimate requires independently verified unmethylated material.
- **Companion figures.** `retention_tradeoff.pdf` uses the selected `target_depth` and `score_cutoff`. `achieved_depth.pdf` groups draws by target and shows support and rates by achieved median and mean CpG coverage. The retained source tables `panel_a.tsv` and `panel_b.tsv` describe the selected arm. `arm_coverage.tsv` and `arm_specificity.tsv` describe the target groups. The pooled C table includes every observed depth. The `max_coverage` input bounds the selected-arm summaries.

For each donor and set in A, calculate `discretized_mod_score × coverage / (coverage + 2)` for each call with a discretized score. Take the arithmetic mean of those values. This applies the METAFORA formula to the workflow's de novo CpG calls. The estimate describes the background signal after the configured read and site filters. `full_depth_donor_means.tsv` records both the raw mean and the METAFORA-style estimate, with each contributing CpG count and without donor identifiers. When a donor has no discretized calls in a set, leave their estimate blank. If the entire full-depth table lacks discretized scores, the histogram displays the unadjusted means and labels the axis accordingly.

For the shared CpG count in a caption, use `full_depth_donor_mean_eligible_sites` in `settings.tsv`.

The grey sector in A marks a sensitivity window at the join in the linear mitochondrial reference. By default, it covers 500 bases at each end. The circular tracks include shared CpGs in this window. B, C, and the achieved-depth figure exclude a site if either base of its CpG overlaps the window. These summaries use the same exclusion for the full-depth retention denominator and the downsampled calls. Set `boundary_exclude_bp` in the standalone WDL, `coverage_analysis_boundary_exclude_bp` in the cohort WDL, or `--boundary-exclude-bp` locally. Use zero to include every site in the input panel. `full_depth_sites.tsv` records the per-site scores, donor counts, mean observed coverage, and boundary flags for all measured CpGs. [Mitochondrial reference boundary and alignment](https://gnomad.broadinstitute.org/news/2020-11-gnomad-v3-1-mitochondrial-dna-variants/)

The composite places A, B, and C side by side. The workflow returns `coverage_calibration.pdf` and `coverage_calibration.png`, the individual and companion PDFs, and the source TSVs. The optional cohort step exposes the same outputs with an `analysis_` prefix.

## Synthetic verification

From the repository root, run these commands to generate the synthetic outputs.

```bash
python3.11 tests/methylation/test_mitochondrial_cpg_coverage.py --fixture-dir /path/to/fixture
python3.11 tools/mitochondrial_cpg_coverage/run.py \
  --manifest /path/to/fixture/runs.tsv \
  --numt-mask /path/to/fixture/numt.bed \
  --output-dir /path/to/new/results --synthetic
```

The merged table contains 26 calls. At 8 observed reads, `tail.tsv` reports three observations and a weighted 95th percentile of 17%. `exceedance.tsv` reports a weighted fraction of 50% at or above 10% methylation. At the 10-read cutoff, `retention.tsv` reports 22.92% retention for the 8× target arm. Only one donor contributes to the 30× target arm at that cutoff.

Run `python3.11 tests/methylation/test_mitochondrial_cpg_coverage.py` to test the WDL manifest adapter and check the merged table, summary statistics, and plot generation.

The synthetic run checks the calculations. It does not establish a coverage cutoff for All of Us.
