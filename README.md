
# clover

<!-- badges: start -->

[![R-CMD-check](https://github.com/rnabioco/clover/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/rnabioco/clover/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

clover facilitates analysis and visualization of nanopore tRNA
sequencing data, including differential expression, base-calling error
analysis, and modification co-occurrence networks.

The goal is for anyone to compare any tRNA with any other, position by
position, across organisms, organelles and conditions, and for clover to
say plainly where a comparison stops making sense. [What clover is
for](https://rnabioco.github.io/clover/articles/purpose.html) describes
what works today and what comes next.

**clover is under active development.** *Caveat emptor*.

## Installation

You can install the development version of clover from
[GitHub](https://github.com/rnabioco/clover) with:

``` r
# install.packages("pak")
pak::pak("rnabioco/clover")
```

## Features

clover provides a complete toolkit for nanopore tRNA-seq analysis:

-   **Differential tRNA abundance** — Test for expression changes
    between conditions using DESeq2, with volcano plots and tabular
    summaries.
-   **Charging analysis** — Measure aminoacylation levels per tRNA and
    compare across conditions, including joint abundance-charging
    visualizations.
-   **Base-calling error profiles** — Visualize per-position error rates
    that reflect RNA modifications, with annotation overlays from
    [MODOMICS](https://genesilico.pl/modomics/).
-   **Modification heatmaps** — Map error rate differences to Sprinzl
    coordinates for cross-tRNA comparison of modification signatures.
-   **tRNA secondary structure** — Render cloverleaf diagrams annotated
    with modifications, co-occurrence linkages, and custom highlights
    (shown below).
-   **Modification co-occurrence** — Compute odds ratios for pairwise
    modification co-occurrence and visualize as chord diagrams or structure overlays.

clover is very opinionated about file inputs and assumes that data have
been processed by the
[aa-tRNA-seq-pipeline](https://github.com/rnabioco/aa-tRNA-seq-pipeline).
[What clover reads and
makes](https://rnabioco.github.io/clover/articles/data.html) lists the
files, what clover calculates from them, and the columns to supply if you
don’t use the pipeline.

## Example

clover ships tRNA structure references for major experimental systems
that enable structure-based tRNA annotation.

<p align="center">
<img src="man/figures/README-structure-annotated.svg" width="350" alt="Annotated tRNA cloverleaf structure showing known modifications, anticodon highlight, and discriminator base.">
</p>

See `vignette("clover")` for a complete walkthrough.

## Related work

-   [aa-tRNA-seq-pipeline](https://github.com/rnabioco/aa-tRNA-seq-pipeline)
    is the Snakemake pipeline that generates the data clover analyzes.
-   [R2easyR](https://github.com/JPSieg/R2easyR) visualizes structure
    probing signals on RNA secondary structure diagrams.
-   [nanoblot](https://github.com/SamDeMario-lab/NanoBlot) facilitates
    visualization of nanopore sequencing data, including a “virtual gel”
    plot.
