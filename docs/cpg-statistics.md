# Standalone CpG statistics

Use [CpgStatistics](../workflows/methylation/CpgStatistics.wdl) to compute coverage and methylation statistics from individual combined pb-CpG-tools BEDs. The workflow runs one Terra task per chromosome. It uses the same donor manifest as chromosome-wise MethBat segmentation.

## Inputs

- Supply `manifest` with one donor ID and BED prefix per row. The segmentation header is `identifier`, `filename`, and optional `labels`. The workflow queries the matching `.combined.bed.gz` and its colocated `.tbi`. Use coordinate-sorted BGZF BEDs with existing Tabix indexes. The workflow supports model-mode combined BEDs with named columns and the nine-column legacy format without a header.
- Start each donor ID with an ASCII letter or digit. The rest can contain ASCII letters, digits, underscores, periods, and hyphens.
- Supply `docker_image` with the digest from the CpG statistics image release. Use `chromosomes` to select the contigs. For a first check, select `chr21`.
- `read_cutoffs` defaults to 4, 6, 8, 10, 12, 15, 20, and 30 reads. The list must be positive and strictly increasing. `methylation_min_reads` defaults to 4.
- Set `billing_project` when the BED bucket uses Requester Pays. The task uses its Terra VM credentials for remote Tabix queries.

Use the same genome build, exact contig names, and comparable caller settings for all donors. Keep each BED and its matching index together. If a BED changes, rebuild its index before running this workflow. The workflow cannot verify the build or index age for every remote input.

Cromwell localizes the manifest as a `File`. The GCS entries in the manifest are remote object addresses for Tabix. Tabix reads the existing index and requests the selected chromosome's compressed blocks. Each task checks every input before publishing statistics. An empty chromosome slice from a valid indexed input counts as a donor with no observed calls for that chromosome. A failed input stops the task.

The disk estimate uses the donor count and the GRCh38 reference CpG count for the chromosome. It budgets 30 bytes per potential donor–CpG pair and adds 30 GiB for scratch. Set `disk_gib` to override the estimate. `workers` controls concurrent indexed requests. `mem_gib` sets task memory. The reducer uses a bounded merge across local slices.

## Outputs

The workflow returns per-chromosome compressed JSON Lines, metadata JSON, and task logs. Each statistics record contains one observed CpG. Coordinates use the original zero-based, half-open BED span.

- `donors_by_min_reads` gives the number of donors that reach each ordered cutoff in the metadata's `read_cutoffs` array. The metadata records the full manifest donor count. An absent call contributes zero to these counts.
- `mean_depth_observed`, `median_depth_observed`, `p10_depth_observed`, and `p90_depth_observed` use positive emitted depth. Quantiles use linear interpolation at the zero-based index `(n - 1) × p` in the sorted depths. `mean_depth_all` and `median_depth_all` include an assigned zero for every donor without a call.
- `methylation_donors` counts donors whose read depth reaches `methylation_min_reads`. These donors contribute equally to the score mean, median, sample SD, and unscaled MAD. Scores retain the BED's 0–100 scale. Undefined values are JSON `null`.

The CpG universe is the union of observed combined BED positions. To apply an 8-read rule in at least 90% of donors, divide the count for 8 reads by the donor count in the metadata. Keep the CpG when this fraction is at least 0.90. Choose a cutoff at or above the caller's minimum output depth. The BED cannot supply depths for omitted calls.

Use a fixed set of CpGs as the denominator when comparing retention across rules. To measure chrY support among donors who carry chrY, use a manifest for those donors.

The image CI creates a small indexed BED fixture, exercises the staging and reduction, and checks task file handling. A complete Terra run is required to validate managed localization and remote access.
