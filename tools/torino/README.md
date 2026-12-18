# Torino factorization pilot

The [Step 4 task](../../workflows/torino/factorization.wdl) reads one filtered matrix archive from Step 3. It fits each selected gene once across all eligible samples. It does not require genotypes or junctions.

## Inputs

Use a matrix archive, its matching gene index and `batch_filter_stats` file, and the shared sample order from Step 3. Give the exact versioned gene ID from the index. Repeat `--gene-id` to select more genes from that archive. For the CLI, use `--all-genes` to fit all retained genes. In WDL, omit `gene_ids` for the same behavior.

Set `--min-counts` to the Step 3 value. The script checks the number of eligible samples and the total count after masking. The Step 3 files do not record the threshold itself. A different threshold can give the same eligible count.

Choose `--k` and `--seed` explicitly. The example uses two factors and seed 1 for a synthetic test. These values are not cohort settings.

```sh
python3 tools/torino/factorize.py \
  --matrix-archive chr1.filtered_matrices.tar \
  --gene-index chr1.filtered.genes.tsv \
  --filter-stats chr1.batch_stats.tsv \
  --sample-order samples.txt \
  --gene-id G.2 --min-counts 100 --k 2 --seed 1 \
  --out-dir pilot-fits
```

Use a new output directory. The reader scans the TAR once and stages one compressed matrix at a time. It reads every gzip member. It checks sample order, coordinates and counts before fitting. It publishes the directory only after all selected fits pass validation.

## Adaptive position binning

The R reader uses [Torino's automatic rule](https://github.com/cfbuenabadn/torino/blob/b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2/R/run_torino_gene.R#L10-L20)
on the number of columns left after masking. It sums each eligible sample's
counts in consecutive groups. Each complete bin uses the first position as
its label. The reader stores only the binned matrix in memory. See the
[bin widths and thresholds](../../workflows/torino/README.md#adaptive-position-binning).

## Outputs

- `<gene_id>.rds` contains `torino_K<K>`, including the fitted sample usages (`EL`) and smoothed profiles (`EF_smooth`). The object also records the original coordinates, sample order, threshold, rank, seed, package version and iteration limit flag. Review any fit with `iteration_limit = TRUE`.
- `<gene_id>.usage.tsv` contains one row per Step 3 sample in the original order. An ineligible sample has missing factor values. Read the first column as text with missing-value conversion disabled. A sample ID can be the literal string `NA`.

The RDS keeps the original position labels in `coords_all` and the number of
columns per bin in `bin_width`. Row `i` of `bin_map` gives the one-based,
inclusive indices of the original labels for bin `i`. Use those labels to
recover the positions across masked gaps.

```r
bin <- obj$bin_map[i, ]
positions <- obj$coords_all[bin$first_index:bin$last_index]
profile <- obj[[paste0("torino_K", obj$k)]]$EF_smooth[i + 1L, ]
```

The first and last rows of `EF_smooth` are artificial boundaries.
They have no entries in `bin_map`. The scalar `dropped_positions` records
the number of trailing positions outside a complete bin. The named vector
`dropped_counts` records their counts for each eligible sample.

## Local verification

Run these commands from the repository root in the test environment.

```sh
python3 -m unittest discover -s tests/torino
Rscript --vanilla -e 'testthat::test_file("tests/torino/test_fit_gene.R", stop_on_failure=TRUE)'
python3 tests/torino/smoke_factorization.py
TORINO_HOME="$PWD/tools/torino" Rscript --vanilla tests/torino/smoke_binning.R
```

The smoke test uses the Step 3 WDL task commands and the [Torino 0.2.0 solver](https://github.com/cfbuenabadn/torino/tree/b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2) on synthetic data. It checks one fit job from two gene archives, three sample batches, a mask, exact IDs and a sample below the threshold. The image build also tests a 60,007-position matrix with a gap and a partial final bin. The local test used Python 3.11 and R 4.3.1. The R script also uses optparse, dplyr, tibble and readr. See [tested package versions](pilot-packages.tsv) for the upstream pins. The dependency `smashrgen` needs the package named `mr.ash`.

## Scope

Use selected, short genes for the pilot. Long genes can require substantial memory even after binning. Measure memory before choosing larger genes or the number of genes per job. Keep all eligible samples together for each gene.

See the [Terra guide](../../workflows/torino/README.md#step-4-fit-torino-factors-for-one-saved-archive) for input selection, timing logs and task imports. The model fit does not assign transcript structures or test QTL associations.
