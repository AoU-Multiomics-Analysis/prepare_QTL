# Docker Environment

[Back to main README](../README.md)

Most WDL tasks use a digest of the image built from
[`envs/PhenotypePCs/Dockerfile`](../envs/PhenotypePCs/Dockerfile):

```text
ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:<digest>
```

When automation is enabled, a ready PR with bundled source changes starts the
[stage image release](image-release.md). The [compatibility builder](../.github/workflows/docker-image.yml)
is available as a manual run.

## Included R Packages

The image includes the following R packages used by the scripts and WDL tasks:

- `tidyverse`, `data.table`, `arrow`, `OlinkAnalyze`, `optparse`, `janitor`, `WGCNA` (`bioconda::r-wgcna`)
- `PCAtools`, `RNOmni`, `edgeR`
- `biomaRt`, `biomaRtr`, `rtracklayer`, `plyranges`
- `patchwork`

It also includes the Google Cloud SDK (`gsutil`), used by the methylation shard task to localize `gs://` BED files listed in a manifest.
