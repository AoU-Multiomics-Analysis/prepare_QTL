# Torino factorization review

**Recommendation.** Fit one gene across all eligible samples together. Keep the raw counts from the sample workflow. For a first QTL analysis, test the relative use of each coverage pattern. Use junction evidence to interpret the signals. If the goal is to reproduce the authors’ GTEx analysis, resolve and merge the patterns before mapping QTLs.

This is a method review. The local workflows end at the gene matrices. No model was fitted.

## What Torino estimates

A gene CSV contains one row per sample and one column per genomic position. Each count is the number of mapped 5′ ends at that position. This follows the authors’ [GTEx counting rule](https://github.com/cfbuenabadn/torino_paper/blob/940f3289e6a150dcf19bec826e1d21c1c5f2f974/code/rules/GTExBAM.smk#L15-L31).

Torino fits a Poisson model with nonnegative factors. It uses each sample’s total count in the prepared gene matrix to account for differences in depth. It smooths the coverage patterns along the gene. Each sample uses a different mixture of the same patterns. Separate fits per person would lose that shared basis for comparison. See the [model code](https://github.com/cfbuenabadn/torino/blob/b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2/R/torino_factorization.R#L21-L47) and [solver](https://github.com/cfbuenabadn/torino/blob/b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2/R/ebpmf_identity.R#L215-L248).

| Result | Rows × columns | How to use it |
| --- | --- | --- |
| `EF_smooth` | Prepared positions × K | Inspect where coverage differs between patterns. |
| `EL` | Eligible samples × K | Compare relative pattern usage across samples. Restore excluded samples as missing. |

K is the number of patterns requested. A pattern can reflect a skipped exon, intron retention, a different transcript end or technical variation. Factorization alone cannot establish a splice event or a full transcript. Call the initial associations **coverage-pattern QTLs**. Compare them with LeafCutter results in the same participants. The [Torino preprint](https://pubmed.ncbi.nlm.nih.gov/42996165/) reports signals beyond splice junctions. The gain in this cohort is unknown.

## Two choices for QTL mapping

- **Component usage.** Test columns of `EL`. No splice junctions or genotypes enter the fit. The [FunGen protocol](https://statfungen.github.io/xqtl-protocol/isoform-calling-torino/) illustrates this route. Its summed depth and our 5′ counts have different units.
- **Merged pattern usage.** The authors’ [GTEx workflow](https://github.com/cfbuenabadn/torino_paper/blob/940f3289e6a150dcf19bec826e1d21c1c5f2f974/code/rules/Isoforms.smk#L174-L189) combines the usage of components assigned to the same structure. Its [QTL step](https://github.com/cfbuenabadn/torino_paper/blob/940f3289e6a150dcf19bec826e1d21c1c5f2f974/code/rules/QTLs.smk#L5-L33) uses those merged values. The existing RegTools junctions are useful here. Convert BED12 blocks to intron coordinates and verify the coordinate convention before making the [indexed junction table](https://github.com/cfbuenabadn/torino_utils/blob/42e6133da09abfe163bcc8de200537350c0e628e/scripts/torino_isoforms.py#L1491-L1562). That reader expects four leading fields followed by optional integer counts.

## Proposed pilot

1. **Select genes before fitting.** Include short and long genes, a range of read counts, and genes that overlap expressed neighbors. The current matrices retain overlapping bases. The [human filter](https://github.com/cfbuenabadn/torino_paper/blob/940f3289e6a150dcf19bec826e1d21c1c5f2f974/code/scripts/filter_counts.py#L47-L98) masks other expressed genes’ exons with 25 bases on each side. It stops for a gene if the mask covers at least 33% of its principal exon bases. Reproducing this needs exon annotations and an expressed-gene list. The current gene table contains spans only. Apply any mask to the merged matrix before filtering samples. No BAM rerun is needed.
2. **Start at 100 ends per gene per sample.** This is the [study setting](https://github.com/cfbuenabadn/torino_paper/blob/940f3289e6a150dcf19bec826e1d21c1c5f2f974/code/rules/Torino.smk#L1-L19). The [per-gene wrapper](https://github.com/cfbuenabadn/torino/blob/b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2/R/run_torino_gene.R#L114-L144) defaults to 30. Record how many samples remain per gene and how many have matching genotypes. Decide the minimum sample size from those distributions before mapping.
3. **Compare ranks and seeds.** For one tissue, start with K = 3 as a pilot, based on the [three-region brain example](https://statfungen.github.io/xqtl-protocol/isoform-calling-torino/). For a diverse multi-tissue set, compare K = 8 and 10 as in the [study script](https://github.com/cfbuenabadn/torino_paper/blob/940f3289e6a150dcf19bec826e1d21c1c5f2f974/code/scripts/run_torino_factorization.R#L48-L57). Start with seed 1. Check other seeds. Match patterns by profile similarity before comparing usage. Check for duplicate patterns and correlations with batch, RNA quality and depth. Choose settings before looking at QTL significance.
4. **Measure memory per gene.** The [solver](https://github.com/cfbuenabadn/torino/blob/b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2/R/ebpmf_identity.R#L415-L421) creates a dense array with samples × prepared positions × K entries. For 2,000 samples, 20,000 positions and K = 10, one double array takes 3.2 GB. Peak memory will be higher. For Terra, group genes by estimated size. Avoid copying a whole chromosome archive once per gene.

## Checks before accepting results

- Read sample IDs as text with missing-value conversion disabled. Keep gene versions and sample suffixes. Match IDs against `sample_order` before fitting and after filtering. The [standalone script](https://github.com/cfbuenabadn/torino/blob/b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2/inst/scripts/run_torino_factorization.R#L50-L56) strips dotted suffixes.
- Save the original coordinates and the position map after masking and binning. [Automatic grouping](https://github.com/cfbuenabadn/torino/blob/b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2/R/run_torino_gene.R#L10-L20) uses widths 1, 3, 9 or 30. [Count preparation](https://github.com/cfbuenabadn/torino/blob/b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2/R/torino_factorization.R#L51-L105) drops incomplete final bins after sample selection and adds two artificial boundary columns. Record the discarded counts. Exclude the artificial columns from genomic interpretation.
- Check the fitted object inside the RDS. The [wrapper can save an RDS after a failed fit](https://github.com/cfbuenabadn/torino/blob/b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2/R/run_torino_gene.R#L143-L166). Require `torino_K<K>`, `coords_all`, the expected dimensions, finite nonnegative values and matching sample IDs. Record skipped genes separately from failed fits. Review iteration-limit warnings.
- Keep excluded samples missing through any component merge. Usage values within a gene are dependent. Specify the gene-level multiple-testing procedure before claiming additional discoveries.

### Local checks

R 4.3.1 with readr 2.1.4 ran the upstream reader and count preparation helpers on synthetic data. The reader kept `B` and `A.1` and their counts in a CSV from local Cromwell. It changed `100.10` to `100.1` and rejected `NA` as a row name. In a four-position test with bin width 3, a sample passed the 100-end threshold and then lost 99 ends in the final incomplete bin. This test shows the effect of binning. It does not estimate its frequency in the cohort.
