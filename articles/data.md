# What clover reads and makes

clover compares tRNAs between samples sequenced on Oxford Nanopore
instruments. It starts from files made by the
[aa-tRNA-seq-pipeline](https://github.com/rnabioco/aa-tRNA-seq-pipeline),
which processes the raw sequencing data. This page lists those files,
what clover calculates from each, and which plots come out.

## Terms

- **Charged tRNA:** a tRNA carrying its amino acid.
- **Base-calling:** turning the nanopore signal into a sequence. The
  pipeline uses Oxford Nanopore’s program dorado.
- **Modification call:** dorado’s judgment that a base in one read is
  modified. Oxford Nanopore’s program modkit collects these calls into
  tables.
- **Base-calling error:** a place where a read differs from the
  reference sequence. Modified bases often cause errors, so a change in
  error can point to a change in modification.
- **Odds ratio:** whether two modifications tend to be on the same read.
  A log odds ratio above 0 means together more often than expected, and
  below 0 means less often.
- **Sprinzl position:** the standard tRNA numbering, which lets you
  compare the same place in different tRNAs.

## Files clover reads from the pipeline

`{sample}` stands for a sample name, and paths start at the pipeline’s
output folder. The defaults are those of pipeline version 0.14.0.

| File | What it holds | clover function | Made by default? |
|----|----|----|----|
| `config.yaml` | Sample names, output folder and reference sequences | [`read_pipeline_config()`](https://rnabioco.github.io/clover/reference/read_pipeline_config.md) | You write it to run the pipeline |
| `summary/tables/{sample}/{sample}.charging.cpm.tsv.gz` | Charged and uncharged read counts for each tRNA | [`read_charging()`](https://rnabioco.github.io/clover/reference/read_charging.md) | Yes |
| `summary/tables/{sample}/{sample}.bcerror.tsv.gz` | Base-calling error at each position: mismatches, insertions and deletions, divided by the reads covering it | [`read_bcerror()`](https://rnabioco.github.io/clover/reference/read_bcerror.md) | Yes |
| `summary/tables/{sample}/{sample}.odds_ratios_filtered.tsv.gz` | Odds ratios for pairs of positions, from modification calls. Position 999 stands for charging (the amino acid), because no real tRNA position reaches that number. By default, only pairs with at least 100 reads and an adjusted p-value of below 0.01 | [`read_odds_ratios()`](https://rnabioco.github.io/clover/reference/read_odds_ratios.md) | Set `odds_ratios.enabled: true` |
| `summary/modkit/{sample}/{sample}.pileup.bed.gz` | Percent of reads called modified at each position, by modification type | [`read_bedmethyl()`](https://rnabioco.github.io/clover/reference/read_bedmethyl.md) | Yes |
| `summary/modkit/{sample}/{sample}.mod_calls.tsv.gz` | The modification call for each read and position | [`summarize_mod_calls()`](https://rnabioco.github.io/clover/reference/summarize_mod_calls.md), [`compute_odds_ratios()`](https://rnabioco.github.io/clover/reference/compute_odds_ratios.md) | Set `modkit.extract_calls: true` |
| `manifest.json` | Versions of the pipeline, dorado and the base-calling model. clover takes only these from the file | [`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md), [`read_pipeline_results()`](https://rnabioco.github.io/clover/reference/read_pipeline_results.md) | Yes |

[`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md)
loads the counts, base-calling errors and odds ratios of all samples
together. Read the two modkit files one at a time with the functions in
the table.

By default the pipeline asks dorado to call m5C, m6A, inosine,
pseudouridine and 2’-O-methylation. Other tRNA modifications have no
call of their own.

## Reference data that comes with clover

| Data | Source | Used for |
|----|----|----|
| Known modifications | MODOMICS database, through [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md) | Dots, dashed lines and colored circles on plots |
| Sprinzl positions | Tables in clover, through [`read_sprinzl_coords()`](https://rnabioco.github.io/clover/reference/read_sprinzl_coords.md) | Lining up tRNAs in heatmaps |
| Cloverleaf drawings | Bundled drawings, listed by [`structure_trnas()`](https://rnabioco.github.io/clover/reference/structure_trnas.md) | [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md), [`plot_tRNA_diff()`](https://rnabioco.github.io/clover/reference/plot_tRNA_diff.md) |
| Identity elements, the bases an enzyme uses to recognize its tRNA | Giegé and Eriani, 2023, through [`identity_elements()`](https://rnabioco.github.io/clover/reference/identity_elements.md) | [`plot_identity_structure()`](https://rnabioco.github.io/clover/reference/plot_identity_structure.md), [`plot_identity_panel()`](https://rnabioco.github.io/clover/reference/plot_identity_panel.md) |

## From file to plot

| Question | Starts from | clover calculates | Plots |
|----|----|----|----|
| Which tRNAs change in abundance? | `charging.cpm` | Charged + uncharged reads, compared with DESeq2: [`run_deseq()`](https://rnabioco.github.io/clover/reference/run_deseq.md), [`tidy_deseq_results()`](https://rnabioco.github.io/clover/reference/tidy_deseq_results.md) | [`plot_volcano()`](https://rnabioco.github.io/clover/reference/plot_volcano.md) |
| How well is each tRNA charged? | `charging.cpm` | You divide charged reads by all reads in each sample | [`plot_charging_ratios()`](https://rnabioco.github.io/clover/reference/plot_charging_ratios.md) |
| Which tRNAs change in charging? | `charging.cpm` | Charged / all reads in each sample, averaged by condition, then subtracted: [`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md) | [`plot_charging_diffs()`](https://rnabioco.github.io/clover/reference/plot_charging_diffs.md) |
| Do abundance and charging change together? | `charging.cpm` | [`tidy_deseq_results()`](https://rnabioco.github.io/clover/reference/tidy_deseq_results.md) and [`test_charging_diffs()`](https://rnabioco.github.io/clover/reference/test_charging_diffs.md) | [`plot_abundance_charging()`](https://rnabioco.github.io/clover/reference/plot_abundance_charging.md) |
| Do nuclear and mitochondrial tRNAs differ? | `charging.cpm` | Charging or share of reads for each group of tRNAs: [`summarize_by_genome()`](https://rnabioco.github.io/clover/reference/summarize_by_genome.md) | [`plot_by_genome()`](https://rnabioco.github.io/clover/reference/plot_by_genome.md) |
| Where does base-calling error change? | `bcerror` | You average the replicates. clover subtracts the conditions and adds Sprinzl positions: [`compute_bcerror_delta()`](https://rnabioco.github.io/clover/reference/compute_bcerror_delta.md), [`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md) | [`plot_bcerror_profile()`](https://rnabioco.github.io/clover/reference/plot_bcerror_profile.md), [`plot_mod_landscape()`](https://rnabioco.github.io/clover/reference/plot_mod_landscape.md), [`plot_mod_heatmap()`](https://rnabioco.github.io/clover/reference/plot_mod_heatmap.md) |
| Where do modification calls change? | `mod_calls` or `pileup` | Modified / all reads at each position, then the same subtraction | [`plot_mod_heatmap()`](https://rnabioco.github.io/clover/reference/plot_mod_heatmap.md) |
| Which modifications appear together in one sample? | `odds_ratios_filtered` | Strong, well-covered pairs: [`clean_odds_ratios()`](https://rnabioco.github.io/clover/reference/clean_odds_ratios.md), [`filter_linkages()`](https://rnabioco.github.io/clover/reference/filter_linkages.md) | [`plot_chord_or()`](https://rnabioco.github.io/clover/reference/plot_chord_or.md), [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md) |
| Which pairs change between conditions? | `odds_ratios_filtered` | Difference in log odds ratio, for each tRNA: [`aggregate_or_isodecoder()`](https://rnabioco.github.io/clover/reference/aggregate_or_isodecoder.md), [`compute_ror_isodecoder()`](https://rnabioco.github.io/clover/reference/compute_ror_isodecoder.md) | [`plot_chord_ror()`](https://rnabioco.github.io/clover/reference/plot_chord_ror.md) |
| Which tRNAs change most in their pairs? | `odds_ratios_filtered` | The same difference for every tRNA, then one score each: [`prepare_rewiring_matrix()`](https://rnabioco.github.io/clover/reference/prepare_rewiring_matrix.md), [`calculate_rewiring_scores()`](https://rnabioco.github.io/clover/reference/calculate_rewiring_scores.md), [`perform_pcoa()`](https://rnabioco.github.io/clover/reference/perform_pcoa.md) | [`plot_pcoa_rewiring()`](https://rnabioco.github.io/clover/reference/plot_pcoa_rewiring.md) |

## The text under each plot

Every plot says under it what data it shows and which conditions,
samples or tRNAs it covers. If the plot leaves something out, the next
line counts it.

    Data: base-calling error, wt - tb
    Not shown: 1 base in 1 tRNA

The `source_note` argument sets how much the first line says:

- `"short"`, the default, is the line above.
- `"full"` adds cutoffs, what the marks mean, and the versions of clover
  and the pipeline, where clover knows them.
- `"none"` leaves the line out, for a figure with its own legend.

`options(clover.source_note = "full")` sets it for a whole session.

clover’s own functions pass this information along with their tables.
[`dplyr::summarise()`](https://dplyr.tidyverse.org/reference/summarise.html)
drops it. After such a step, or for a table made outside clover, say
what the data are with
[`set_data_source()`](https://rnabioco.github.io/clover/reference/set_data_source.md).
Otherwise the line gives the column name and says “source not recorded”.

``` r

changes |>
  set_data_source("modification calls", "wt - mutant") |>
  plot_chord_ror()
```

A heatmap can show base-calling error or modification calls, and the two
can disagree. The line under it says which one you used.

## If you don’t use the pipeline

Supply a table with these columns. Count positions from 1 at the first
base of the tRNA, leaving out adapters.

| To study | Columns to supply |
|----|----|
| Abundance and charging | `ref` (tRNA name), `sample_id`, `condition`, `counts_charged`, `counts_uncharged` |
| Base-calling error | `ref`, `pos`, `condition`, `mean_error` |
| Modification calls | modkit’s own output: `modkit pileup`, or `modkit extract calls` |
| Modifications that appear together | `ref`, `sample_id`, `pos1`, `pos2`, `odds_ratio`, `log_odds_ratio`, `p_value`, `p_adjusted`, `total_obs` (reads covering both positions) |
| Any other value in a heatmap | `ref`, `pos` and the value, passed through [`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md) with a table of Sprinzl positions |
