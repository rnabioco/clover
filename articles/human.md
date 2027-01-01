# Worked example: human tRNAs

This page compares human tRNAs between two conditions, from sequencing
results to figures. Follow it with your own results by changing the file
paths and sample names.

**The measurements on this page are made up.** The tRNA names, sequences
and positions are real. We planted four changes in the made-up results,
so you can see whether clover finds them:

1.  Fewer nuclear leucine (Leu) tRNAs carry their amino acid.
2.  Two tRNAs with the same anticodon, Gly-GCC, change in opposite
    directions.
3.  There are three times as many reads from Arg-TCT tRNAs.
4.  Reads have fewer errors at position 34 of the Asn-GTT, Asp-GTC,
    His-GTG and Tyr-GTA tRNAs.

## Terms

- **Charged tRNA:** a tRNA carrying its amino acid.
- **Nuclear and mitochondrial tRNAs:** human cells make tRNAs from genes
  in the nucleus and, separately, in mitochondria. clover starts
  mitochondrial names with `mito-`.
- **tRNA name:** `tRNA-Leu-CAA-6-1` is a leucine tRNA with anticodon
  CAA. The numbers tell apart tRNA genes with the same anticodon.
- **Sprinzl position:** the standard tRNA numbering, which lets you
  compare the same place in different tRNAs. The anticodon is at 34 to
  36.
- **Base-calling error:** a place where a read differs from the
  reference sequence. Modified bases often cause errors.

## Load the results

clover reads the output of
[aa-tRNA-seq-pipeline](https://github.com/rnabioco/aa-tRNA-seq-pipeline).
Give it the pipeline’s `config.yaml`, and a table that says which
condition each sample is from.

``` r

library(clover)
library(dplyr)
```

``` r

run <- "path/to/pipeline/run"
```

``` r

sample_info <- tibble(
  sample_id = c(paste0("control_", 1:3), paste0("treated_", 1:3)),
  condition = factor(rep(c("control", "treated"), each = 3))
)
```

Next, describe the reference, the file of tRNA sequences that the
pipeline aligned the reads to.
[`create_reference_table()`](https://rnabioco.github.io/clover/reference/create_reference_table.md)
works out which tRNA each entry is. Names that start with `mito-` are
mitochondrial, and `genome = "nuclear"` fills in the rest.

``` r

reference <- create_reference_table(
  file.path(run, "reference.fa"),
  organism = "Homo sapiens",
  genome = "nuclear"
)
count(reference, genome)
#> # A tibble: 2 × 2
#>   genome            n
#>   <chr>         <int>
#> 1 mitochondrial    22
#> 2 nuclear         260
```

The reference has one entry for each different sequence. Many human tRNA
genes make identical tRNAs, and the pipeline keeps the first name.

``` r

se <- create_clover(
  file.path(run, "config.yaml"),
  types = c("charging", "bcerror"),
  sample_info = sample_info,
  reference_table = reference
)
charging <- S4Vectors::metadata(se)$charging |>
  left_join(sample_info, by = "sample_id") |>
  set_data_source("made-up charged and uncharged reads")
```

[`set_data_source()`](https://rnabioco.github.io/clover/reference/set_data_source.md)
writes “made-up” under the figures. Leave it out, here and below, for
your own results.

## Group tRNAs by anticodon

282 rows are too many for one figure, so start with one row for each
anticodon.
[`sum_trna_groups()`](https://rnabioco.github.io/clover/reference/sum_trna_groups.md)
adds up the reads.

``` r

by_anticodon <- sum_trna_groups(charging) |>
  set_data_source("made-up charged and uncharged reads")
by_anticodon |>
  filter(sample_id == "control_1") |>
  select(ref, counts_charged, counts_uncharged, n_trnas) |>
  arrange(desc(n_trnas)) |>
  head(4)
#> # A tibble: 4 × 4
#>   ref          counts_charged counts_uncharged n_trnas
#>   <chr>                 <dbl>            <dbl>   <int>
#> 1 tRNA-Cys-GCA          36414             9405      23
#> 2 tRNA-Asn-GTT          26303             6418      17
#> 3 tRNA-Ala-AGC          18033             4665      16
#> 4 tRNA-Ile-AAT          15183             3644      10
```

`n_trnas` is the number of tRNAs added up. Nuclear and mitochondrial
tRNAs stay apart.

Grouping also helps because many human tRNAs differ by a base or two,
and it is not known how reliably nanopore reads align to the right one.
[`find_similar_trnas()`](https://rnabioco.github.io/clover/reference/find_similar_trnas.md)
lists the tRNAs that are nearly the same as one with a *different*
anticodon, where grouping would not hide a misplaced read.

``` r

similar <- find_similar_trnas(file.path(run, "reference.fa"), reference)
n_distinct(similar$name)
#> [1] 25
head(similar, 3)
#> # A tibble: 3 × 5
#>   name             anticodon similar_to       similar_anticodon n_bases
#>   <chr>            <chr>     <chr>            <chr>               <int>
#> 1 tRNA-Ala-CGC-1-1 CGC       tRNA-Ala-TGC-2-1 TGC                     1
#> 2 tRNA-Ala-CGC-1-1 CGC       tRNA-Ala-TGC-3-1 TGC                     2
#> 3 tRNA-Ala-CGC-2-1 CGC       tRNA-Ala-TGC-3-1 TGC                     1
```

## Which tRNAs change in number?

[`run_deseq()`](https://rnabioco.github.io/clover/reference/run_deseq.md)
compares read counts between conditions with DESeq2.

``` r

counts <- abundance_count_matrix(by_anticodon)
changes <- run_deseq(
  counts,
  build_coldata(counts, sample_info),
  design = ~condition
) |>
  tidy_deseq_results(contrast = c("condition", "treated", "control"))
```

``` r

changes |>
  set_data_source("made-up read counts (DESeq2)", "treated - control") |>
  plot_volcano()
```

![Made-up data. Each point is one anticodon. Points further right have
more reads in treated samples, and higher points have stronger
evidence.](human_files/figure-html/fig-volcano-1.png)

Made-up data. Each point is one anticodon. Points further right have
more reads in treated samples, and higher points have stronger evidence.

Of 71 anticodons, one passes the cutoff: Arg-TCT, with 3.2 times as many
reads in treated samples. We planted 3 times.

## Which tRNAs change in charging?

[`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md)
takes the share of reads that are charged in each sample, averages it
for each condition, and subtracts.

``` r

charging_changes <- compute_charging_diffs(
  by_anticodon,
  numerator = "treated",
  denominator = "control"
)
plot_charging_diffs(charging_changes)
```

![Made-up data. Change in the share of charged reads for each anticodon.
Bars show one standard error on each
side.](human_files/figure-html/fig-charging-1.png)

Made-up data. Change in the share of charged reads for each anticodon.
Bars show one standard error on each side.

The five nuclear leucine anticodons stand apart. On average, 80% of
their reads are charged in control samples and 50% in treated samples.
We planted 80% and 50%. No other anticodon changes by more than 4
percentage points.

Different enzymes charge most nuclear and mitochondrial tRNAs, so check
whether a change is in one set or both.
[`plot_by_genome()`](https://rnabioco.github.io/clover/reference/plot_by_genome.md)
puts them side by side.

``` r

charging |>
  filter(amino_acid %in% c("Leu", "Ser")) |>
  summarize_by_genome() |>
  plot_by_genome()
```

![Made-up data. Share of charged reads for leucine and serine tRNAs.
Small dots are samples, and large dots are their
mean.](human_files/figure-html/fig-genome-1.png)

Made-up data. Share of charged reads for leucine and serine tRNAs. Small
dots are samples, and large dots are their mean.

Charging falls in nuclear leucine tRNAs, but hardly in mitochondrial
ones. We planted the change in nuclear tRNAs only.

## Open a group

A sum can hide two tRNAs that change in opposite directions.
[`find_split_groups()`](https://rnabioco.github.io/clover/reference/find_split_groups.md)
looks for that, starting from the change in each tRNA.

``` r

each_trna <- compute_charging_diffs(
  charging,
  numerator = "treated",
  denominator = "control"
)
find_split_groups(each_trna) |>
  filter(split)
#> # A tibble: 1 × 8
#>   group        n_trnas  n_up n_down n_unclear split lowest highest
#>   <chr>          <int> <int>  <int>     <int> <lgl>  <dbl>   <dbl>
#> 1 tRNA-Gly-GCC       5     1      1         0 TRUE  -0.121   0.140
```

One group is split: Gly-GCC, the one we planted. `n_up` and `n_down`
count its tRNAs that go up and down. Draw them to see which.

``` r

each_trna |>
  add_trna_groups() |>
  filter(group == "tRNA-Gly-GCC") |>
  plot_charging_diffs()
```

![Made-up data. Change in charging for each Gly-GCC
tRNA.](human_files/figure-html/fig-open-1.png)

Made-up data. Change in charging for each Gly-GCC tRNA.

Charging rises in Gly-GCC-1 and falls in Gly-GCC-2. Added together,
Gly-GCC changes by only 1 percentage point, so the anticodon figure
above shows nothing unusual there.

## Where do errors change?

A change in base-calling error can point to a change in modification.
Average the samples in each condition, then subtract.

``` r

errors <- S4Vectors::metadata(se)$bcerror |>
  left_join(sample_info, by = "sample_id") |>
  summarise(mean_error = mean(error_rate), .by = c(ref, pos, condition)) |>
  set_data_source("made-up base-calling error") |>
  compute_bcerror_delta(delta = treated - control)
```

Load clover’s table of human Sprinzl positions, nuclear and
mitochondrial, to line the tRNAs up. The mitochondrial table is a draft,
and its positions may change.

``` r

coords <- bind_rows(
  read_sprinzl_coords(clover_example("sprinzl/hg38_global_coords.tsv.gz")),
  read_sprinzl_coords(clover_example("sprinzl/hg38_mito_global_coords.tsv.gz"))
)
```

[`prep_group_heatmap()`](https://rnabioco.github.io/clover/reference/prep_group_heatmap.md)
gives one row for each anticodon. Each cell is the mean over the tRNAs
that have that position.

``` r

heatmap <- prep_group_heatmap(errors, coords)
#> Warning: ! Not shown: 1 tRNA, 14 bases in 10 tRNAs
#> • No Sprinzl numbers in the table: mito-tRNA-Ser-GCT
#> • Base with no Sprinzl number: mito-tRNA-Lys-TTT C55, A56; tRNA-Asn-GTT-25-1
#>   T43; tRNA-Gly-GCC-5-1 C51; tRNA-Leu-CAA-5-1 T45; tRNA-Leu-CAA-6-1 T22;
#>   tRNA-Phe-GAA-4-1 T42; tRNA-Phe-GAA-6-1 T42; tRNA-SeC-TCA-1-1 A10, T11, C78;
#>   tRNA-Ser-GCT-6-1 C8, C9; tRNA-Thr-CGT-5-1 T42
plot_mod_heatmap(
  heatmap,
  value_col = "delta",
  ref_col = "group",
  cluster = FALSE,
  color_limits = c(-0.2, 0.2)
)
```

![Made-up data. Change in base-calling error for each anticodon and
position. Blue is fewer errors in treated samples. Gray means that no
tRNA in the row has the
position.](human_files/figure-html/fig-heatmap-1.png)

Made-up data. Change in base-calling error for each anticodon and
position. Blue is fewer errors in treated samples. Gray means that no
tRNA in the row has the position.

Four cells are dark blue, all at position 34: Asn-GTT, Asp-GTC, His-GTG
and Tyr-GTA. Their error falls by about 20 percentage points, from the
30% to the 10% we planted.

The message and the line under the heatmap say what is missing from it.
A few tRNAs have bases that the standard numbering has no number for.
`mito-tRNA-Ser-GCT` has no positions in the draft table because it lacks
one arm of the usual tRNA shape, so it has no row.

To see every base, draw the tRNAs of one amino acid. Each row is now one
tRNA, and a base with no number gets its own column, marked `*`.

``` r

errors |>
  filter(grepl("^tRNA-Asn", ref)) |>
  prep_mod_heatmap(sprinzl_coords = coords) |>
  plot_mod_heatmap(
    value_col = "delta",
    ref_col = "trna_label",
    cluster = FALSE,
    color_limits = c(-0.2, 0.2)
  )
```

![Made-up data. Change in base-calling error for each nuclear asparagine
tRNA. The column marked with an asterisk holds a base with no Sprinzl
number.](human_files/figure-html/fig-asn-1.png)

Made-up data. Change in base-calling error for each nuclear asparagine
tRNA. The column marked with an asterisk holds a base with no Sprinzl
number.

All the Asn-GTT tRNAs change at position 34. Asn-GTT-25 has an extra T,
which the grouped heatmap leaves out.

## Next steps

- [What clover reads and
  makes](https://rnabioco.github.io/clover/articles/data.md) lists every
  file and which plots it feeds.
- [Plotting modification
  heatmaps](https://rnabioco.github.io/clover/articles/heatmap.md)
  covers the heatmap options.
- [Adding a new
  organism](https://rnabioco.github.io/clover/articles/new-organism.md)
  shows how to use clover with an organism it doesn’t include.
