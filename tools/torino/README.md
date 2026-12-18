# Torino factorization pilot

The [Step 4 task](../../workflows/torino/factorization.wdl) reads one filtered chromosome archive from Step 3. It fits each selected gene once across all eligible samples. It does not require genotypes or junctions.

## Inputs

Use the chromosome archive, gene index, filter statistics and sample order from the same Step 3 run. Give the exact versioned gene ID from the index. Repeat `--gene-id` to select more genes from that chromosome. For the CLI, use `--all-genes` to fit all retained genes. In WDL, omit `gene_ids` for the same behavior.

Set `--min-counts` to the Step 3 value. The script checks the number of eligible samples and the total count after masking. The Step 3 files do not record the threshold itself. A different threshold can give the same eligible count.

Choose `--k` and `--seed` explicitly. The example uses two factors and seed 1 for a synthetic test. These values are not cohort settings.

```sh
python3 tools/torino/factorize.py \
  --matrix-archive chr1.filtered_matrices.tar \
  --gene-index chr1.filtered.genes.tsv \
  --filter-stats chr1.filter_stats.tsv \
  --sample-order samples.txt \
  --gene-id G.2 --min-counts 100 --k 2 --seed 1 \
  --out-dir pilot-fits
```

Use a new output directory. The reader scans the TAR once and stages one compressed matrix at a time. It reads every gzip member. It checks sample order, coordinates and counts before fitting. It publishes the directory only after all selected fits pass validation.

## Outputs

- `<gene_id>.rds` contains `torino_K<K>`, including the fitted sample usages (`EL`) and smoothed profiles (`EF_smooth`). The object also records the original coordinates, sample order, threshold, rank, seed, package version and iteration limit flag. Review any fit with `iteration_limit = TRUE`.
- `<gene_id>.usage.tsv` contains one row per Step 3 sample in the original order. An ineligible sample has missing factor values. Read the first column as text with missing-value conversion disabled. A sample ID can be the literal string `NA`.

The pilot keeps each retained position as one column. It labels Torino's two artificial columns `boundary_left` and `boundary_right`. Exclude these columns from genomic interpretation. Masked regions can leave gaps in the original coordinates. Use `coords_all` to locate the retained positions.

## Local verification

Run these commands from the repository root in the test environment.

```sh
python3 -m unittest discover -s tests/torino
Rscript --vanilla -e 'testthat::test_file("tests/torino/test_fit_gene.R", stop_on_failure=TRUE)'
python3 tests/torino/smoke_factorization.py
```

The smoke test uses the Step 3 WDL task commands and the [Torino 0.2.0 solver](https://github.com/cfbuenabadn/torino/tree/b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2) on synthetic data. It checks three batches, a masked interval, exact IDs and a sample below the threshold. The local test used Python 3.11 and R 4.3.1. The R script also uses optparse, dplyr, tibble and readr. See [tested package versions](pilot-packages.tsv) for the upstream pins. The dependency `smashrgen` needs the package named `mr.ash`.

## Scope

Use selected, short genes for the pilot. Full resolution can require substantial memory. Measure memory before choosing larger genes or the number of genes per job. Keep all eligible samples together for each gene.

See the [Terra guide](../../workflows/torino/README.md#step-4-fit-torino-factors-for-one-chromosome) for input selection, timing logs and task imports. The model fit does not assign transcript structures or test QTL associations.
