# Adding a new organism

This guide takes you from tRNA sequences to an organism you can plot in
clover. It is for organisms that clover doesn’t include, and assumes
that you can use a terminal and R.

To compare tRNAs, clover needs one table for each organism. It gives
every base of every tRNA its **Sprinzl position**, the standard tRNA
numbering in which the anticodon is always at 34 to 36. You build that
table by aligning your sequences to a **covariance model**, a
description of the usual tRNA sequence and folds. Then you check it.

The example is mouse. The results shown come from following these steps
on 26 December 2026.

| Step | You make |
|----|----|
| [1. Get the nuclear tRNAs](#get-the-nuclear-trnas) | The address of a sequence file |
| [2. Number the nuclear tRNAs](#number-the-nuclear-trnas) | A table of positions |
| [3. Get the mitochondrial tRNAs](#get-the-mitochondrial-trnas) | A sequence file |
| [4. Choose models for them](#choose-models-for-the-mitochondrial-trnas) | A model for each tRNA |
| [5. Number the mitochondrial tRNAs](#number-the-mitochondrial-trnas) | A second table |
| [6. Check both tables](#check-both-tables) | A list of tRNAs to look at |
| [7. Decide about bases with no number](#decide-about-bases-with-no-number) | Corrections, if any |
| [8. Make the alignment reference](#make-the-alignment-reference) | The file to align reads to, and its table |
| [9. Draw a test heatmap](#draw-a-test-heatmap) | Proof that the parts fit |
| [10. Add the organism to clover](#add-the-organism-to-clover) | A pull request, if you want to share it |

## Before you start

Install:

- [Infernal](http://eddylab.org/infernal/) 1.1, which provides `cmalign`
- [tRNAscan-SE](https://github.com/UCSC-LoweLab/tRNAscan-SE) 2.0, for
  mitochondrial tRNAs and their models
- Python 3
- The R packages clover, Biostrings, dplyr, readr, cli and stringr

Then copy clover’s repository, because the scripts are not in the
installed package. Run every command from inside it.

``` bash
git clone https://github.com/rnabioco/clover.git
cd clover
```

This guide is for eukaryotes. Plants and algae also have chloroplast
tRNAs, covered [after step 5](#chloroplast-trnas). For bacteria and
phages, use `data-raw/sprinzl.R`, which has the bacterial model.

## 1. Get the nuclear tRNAs

Take nuclear sequences from [GtRNAdb](https://gtrnadb.ucsc.edu/), a
database of tRNA genes. Open your organism’s page and find the file
whose name ends in `-mature-tRNAs.fa`. Its sequences have the introns
removed. For mouse it is:

    https://gtrnadb.ucsc.edu/genomes/eukaryota/Mmusc39/mm39-mature-tRNAs.fa

Note the folder, `Mmusc39`, and the genome, `mm39`. The script in the
next step downloads the file.

**Leave the sequences as they are.** Mature tRNAs end in CCA, but
eukaryotic cells add it after copying the gene, so these files lack it.
The script adds CCA once to every sequence. It doesn’t skip those that
already end in CCA, because some do so by chance.

## 2. Number the nuclear tRNAs

Open `data-raw/sprinzl-euk.R` and add these lines above the last one,
`cli::cli_h1("Done")`. The three values are the name for your table, the
folder and the genome.

``` r

cli::cli_h1("Mouse nuclear tRNAs")
mm39_coords <- build_gtrnadb("mm39", "Mmusc39", "mm39")
```

Run the script. It also rebuilds the human, yeast and fly tables, and
takes about a minute on a laptop.

``` bash
Rscript data-raw/sprinzl-euk.R
```

It aligns each tRNA to `TRNAinf-euk.cm`, the tRNAscan-SE model for
eukaryotic nuclear tRNAs, and writes two files to
`inst/extdata/sprinzl/`:

- `mm39_global_coords.tsv.gz`: the table, with one row for each base
- `mm39_global_coords.provenance.txt`: the date, software version and
  input file, so that others can repeat the build

If the script stops with “CCA may be doubled”, look at the end of that
sequence. If the gene itself includes the CCA tail, add its name to
`encoded_cca` in the script. One human tRNA is there.

## 3. Get the mitochondrial tRNAs

GtRNAdb’s nuclear files leave these out, so find them in the
mitochondrial genome. Download it from NCBI. Mouse is NC_005089.1.

``` bash
mkdir -p mito-work
curl -o mito-work/mm39-mito.fa "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_005089.1&rettype=fasta&retmode=text"
```

Search it with tRNAscan-SE. Use `-M mammal` for mammals, `-M vert` for
other vertebrates and `-O` for everything else.

``` bash
tRNAscan-SE -M mammal -o mito-work/found.txt -a mito-work/found.fa mito-work/mm39-mito.fa
```

Compare `found.txt` with the tRNAs in the NCBI record. For mouse, all 22
are there. The ends of 21 match, and His-GTG starts one base earlier
than in the NCBI record.

Name the sequences like `mito-tRNA-Phe-GAA`, with T rather than U in the
anticodon. The `mito-` keeps them apart from nuclear tRNAs of the same
name.

``` r

fa <- Biostrings::readDNAStringSet("mito-work/found.fa")
parts <- stringr::str_match(names(fa), "(\\S+ \\([+-]\\)) (\\w+) \\((\\w{3})\\)")
names(fa) <- paste0("mito-tRNA-", parts[, 3], "-", parts[, 4], " ", parts[, 2])
stopifnot(!anyDuplicated(sub(" .*", "", names(fa))))
Biostrings::writeXStringSet(fa, "data-raw/mito/mm39.fa")
```

If the third line stops the script, two tRNAs share a name. Add `-1` and
`-2` to tell them apart.

## 4. Choose models for the mitochondrial tRNAs

Mitochondrial tRNAs often have short or missing arms, so one model
doesn’t fit all of them. This script aligns each tRNA to every model
that could apply, and counts the tRNAs that come out well.

``` bash
MODELS="$(dirname "$(which tRNAscan-SE)")/../lib/tRNAscan-SE/models"
python3 data-raw/mito/compare_models.py --models "$MODELS" --fasta data-raw/mito/mm39.fa --out mito-work/models.tsv
```

For the 22 mouse tRNAs:

| Model         | Made for                 | Anticodon at 34-36 | No problem found |
|---------------|--------------------------|--------------------|------------------|
| `mito-mammal` | mammalian mitochondria   | 22                 | 21               |
| `mito-vert`   | vertebrate mitochondria  | 22                 | 21               |
| `euk`         | eukaryotic nuclear tRNAs | 21                 | 12               |
| `general`     | all tRNAs                | 22                 | 11               |
| `bact`        | bacteria                 | 22                 | 8                |

“No problem found” means that the anticodon is in place, every arm pairs
and every base has a position. It doesn’t prove that every position is
right.

Pick the model with the fewest problems, and choose the one made for the
closest relatives when two are level. For mouse that is `mito-mammal`.
These are the choices for the organisms in clover:

| Organism      | Mitochondrial models                                |
|---------------|-----------------------------------------------------|
| Human         | `mito-mammal`                                       |
| Fly           | `mito-vert`, with `general` for Glu-TTC and Leu-TAG |
| Budding yeast | `general`                                           |

The mitochondrial tables for all three are drafts: the choice of models,
and so the positions, may change. Treat yours as a draft too.

In `models.tsv`, look for tRNAs whose `layout` is not `same`. clover
can’t take positions from those models. In mouse, as in human, this is
Ser-GCT, which has no D arm, one of the usual three arms.

## 5. Number the mitochondrial tRNAs

Open `data-raw/mito/build_draft.R`. Below `fly_model`, add a function
that gives the model for each tRNA. Return `NA` for a tRNA that no model
fits.

``` r

mouse_model <- function(aa, anticodon) {
  if (paste0(aa, "-", anticodon) == "Ser-GCT") {
    return(NA_character_)
  }
  # Leu and Ser have one model for each anticodon
  if (aa %in% c("Leu", "Ser")) {
    aa <- paste0(aa, anticodon)
  }
  paste0("TRNAinf-mito-mammal-", aa, ".cm")
}
```

At the end of the file, add:

``` r

invisible(
  build_draft("data-raw/mito/mm39.fa", "mm39", mouse_model, models_dir)
)
```

Run it with the folder of models from step 4.

``` bash
Rscript data-raw/mito/build_draft.R "$MODELS"
```

This writes `mm39_mito_draft_global_coords.tsv.gz` and its provenance
file, and lists the bases without a position in
`data-raw/mito/draft/mm39_mito_models.tsv`. A tRNA with the model `NA`
is in the table without positions, so clover can still count its reads.

The script adds CCA to every sequence, as in step 2. It lists genes that
end in CCA by chance, which need no action. If it stops with “CCA may be
doubled”, look at the end of that sequence. If the gene itself includes
the CCA tail, give its name to `build_draft()`, for example
`encoded_cca = "mito-tRNA-His-GTG"`.

### Chloroplast tRNAs

Plants and algae have a third set of tRNAs, in the chloroplast. Follow
steps 3 to 5 again with the chloroplast genome, with these differences:

- **Search with `-O`**, the tRNAscan-SE setting for organelles.
- **Take tRNAs with introns from the NCBI record.** Several chloroplast
  tRNA genes have long introns, and tRNAscan-SE usually misses these
  genes. Join the exons that the record lists.
- **Start names with `cp-`**, as in `cp-tRNA-Phe-GAA`. clover reads the
  genome `"chloroplast"` from it, and keeps these tRNAs apart from
  nuclear and mitochondrial ones.
- **Try `bact` and `general` first** when you choose models, because
  chloroplasts descend from bacteria. The mitochondrial models fit
  poorly.
- **Add `genome = "cp"`** to `build_draft()`, so that the table is
  called `<organism>_cp_draft_global_coords.tsv.gz`.

[`summarize_by_genome()`](https://rnabioco.github.io/clover/reference/summarize_by_genome.md)
and
[`plot_by_genome()`](https://rnabioco.github.io/clover/reference/plot_by_genome.md)
compare nuclear with mitochondrial tRNAs only. They name the chloroplast
tRNAs that they leave out.

## 6. Check both tables

Give the check script each table and the sequences it came from.

``` bash
Rscript data-raw/check-sprinzl.R inst/extdata/sprinzl/mm39_global_coords.tsv.gz data-raw/structures/fasta/mm39-mature-tRNAs.fa
Rscript data-raw/check-sprinzl.R inst/extdata/sprinzl/mm39_mito_draft_global_coords.tsv.gz data-raw/mito/mm39.fa
```

For the nuclear table it prints:

    Input tRNAs with the same sequence         407 of 407
    Anticodon at 34-36                         406 of 407
        look at tRNA-Sup-TCA-1-1: CAA at 34-36, TCA in the name
    No position used twice                     407 of 407
    Every base has a position                  401 of 407
        look at tRNA-Ala-CGC-7-1: G51
        look at tRNA-Gly-ACC-1-1: A38
        look at tRNA-Lys-CTT-13-1: T71 T72 T73 G74
        look at tRNA-Lys-CTT-7-1: A19
        look at tRNA-Lys-CTT-9-1: T5
        look at tRNA-SeC-TCA-1-1: A10 T11 C78

    Position  Usual base  tRNAs with it
    8         T           404 of 407
    14        A           406 of 407
    18        G           401 of 407
    19        G           405 of 407
    33        T           398 of 407
    54        T           390 of 407
    55        T           407 of 407
    56        C           396 of 407
    58        A           403 of 407

What each line tells you:

- **Input tRNAs with the same sequence** should be all of them. If not,
  a tRNA was lost or changed on the way.
- **Anticodon at 34-36** compares those bases with the tRNA’s name. A
  tRNA listed here is misnumbered or unusual. Mouse `Sup-TCA-1-1` is
  unusual: its anticodon loop has 5 bases instead of 7.
- **No position used twice** should be all of them.
- **Every base has a position** lists the bases without one. [Step
  7](#decide-about-bases-with-no-number) says what to do about them.
- **Usual base** lists bases that almost all nuclear tRNAs share. If one
  count is far below the others, that part of many tRNAs is probably
  shifted. clover’s human table has its lowest count at position 54,
  with 398 of 432.

Mitochondrial tRNAs often lack the usual bases. In mouse only 3 of 22
have G at 18, and in human 4 of 22, so rely on the other checks there.

## 7. Decide about bases with no number

Some tRNAs have more bases than the numbering has numbers. In mouse this
is 11 bases in 6 nuclear tRNAs.

**Usually, leave them blank.** clover names them in a message whenever
it leaves them out of a figure, and draws them in their own column when
you plot one amino acid. Don’t make up a number, because the same number
would then mean different places in different tRNAs.

**Correct a tRNA only when a number that fits the base is unused.** This
happens when the alignment slips. Compare the tRNA with others for the
same amino acid, and check which bases pair. Then add an entry to
`data-raw/sprinzl-corrections.R` with the whole sequence, the new
numbers and your reason, and rebuild the table. The script stops if the
sequence ever changes, so a correction can’t end up on the wrong tRNA.

**Keep every tRNA**, even one with no positions at all. It still counts
in charging and abundance.

## 8. Make the alignment reference

The reference is the file of sequences that reads are aligned to: each
tRNA with the sequencing adapters on both ends. Write the tRNAs from
your two tables, so that the reference and the positions always match.
The tables already include CCA.

``` r

library(clover)
library(dplyr)

coords <- bind_rows(
  read_sprinzl_coords("inst/extdata/sprinzl/mm39_global_coords.tsv.gz"),
  read_sprinzl_coords("inst/extdata/sprinzl/mm39_mito_draft_global_coords.tsv.gz")
)
trnas <- coords |>
  arrange(trna_id, pos) |>
  summarise(sequence = paste(residue, collapse = ""), .by = trna_id)
Biostrings::writeXStringSet(
  Biostrings::DNAStringSet(setNames(trnas$sequence, trnas$trna_id)),
  "mm39-tRNAs.fa"
)
```

Add the adapters with the script from
[aa-tRNA-seq-pipeline](https://github.com/rnabioco/aa-tRNA-seq-pipeline).
If your adapters differ from the pipeline’s defaults, give them with
`--adapter-5p` and `--adapter-3p`.

``` bash
curl -O https://raw.githubusercontent.com/rnabioco/aa-tRNA-seq-pipeline/main/workflow/scripts/build_trna_reference.py
python3 build_trna_reference.py --mode build --input mm39-tRNAs.fa --output mm39-reference.fa --report mm39-report.txt
```

Many genes make identical tRNAs, and the script keeps the first name for
each sequence. For mouse, 429 tRNAs become 239 entries. The report lists
which names were merged.

Now make the table that tells clover what each entry is.

``` r

reference <- create_reference_table(
  "mm39-reference.fa",
  sequences = "mm39-tRNAs.fa",
  organism = "Mus musculus",
  genome = "nuclear"
)
count(reference, genome, bases_before, bases_after)
#>   genome        bases_before bases_after     n
#> 1 mitochondrial           24          40    22
#> 2 nuclear                 24          40   217
readr::write_tsv(reference, "mm39-reference.tsv")
```

`genome = "nuclear"` applies to entries whose name doesn’t start with
`mito-` or `cp-`. `bases_before` and `bases_after` are the lengths of
the adapters. A warning names any entry that clover can’t work out.
Correct those in the saved file.

## 9. Draw a test heatmap

Before you have results, make up a value to see that the names,
sequences and positions fit together. Here every tRNA changes at
position 34.

``` r

test <- coords |>
  filter(trna_id %in% reference$name) |>
  transmute(ref = trna_id, pos, delta = ifelse(sprinzl_label %in% "34", 0.2, 0)) |>
  set_data_source("made-up values")

prep_group_heatmap(test, coords) |>
  plot_mod_heatmap(value_col = "delta", ref_col = "group", cluster = FALSE)
```

You should see one orange column, at 34. For mouse the heatmap has 72
rows, one for each anticodon, and a message names `mito-tRNA-Ser-GCT`
and the 11 nuclear bases that are not shown.

The organism is ready to use. Give `mm39-reference.fa` to the pipeline,
then follow [Worked example: human
tRNAs](https://rnabioco.github.io/clover/articles/human.md) with your
own `coords` and `reference`.

## 10. Add the organism to clover

To share the organism with other clover users, open a pull request with:

1.  **The tables and scripts.** Include both tables, both provenance
    files, the mitochondrial sequences and your changes to the scripts.
    Leave out the files from steps 3, 4 and 8. The scripts also write a
    new build date in the provenance files of other organisms. Undo that
    with `git restore`.

2.  **Tests.** In `tests/testthat/test-sprinzl.R`, add the number of
    tRNAs in each table to `n_trnas`, and the table’s name to the test
    that no position is used twice. In
    `tests/testthat/test-organisms.R`, add a test that goes from the
    reference to a figure:

    ``` r

    test_that("mouse works from reference to figure", {
      expect_organism_works("mm39", "mm39_mito_draft", "mouse")
    })
    ```

3.  **A line in `NEWS.md`** with the organism, the genome and the number
    of tRNAs.

4.  **What you found.** List the tRNAs from steps 6 and 7 in the pull
    request, with what you decided about each.

Two features need more than positions:

- **Cloverleaf drawings** come from a separate script. See [its
  instructions](https://github.com/rnabioco/clover/blob/devel/data-raw/structures/README.md).
- **Known modifications** come from the MODOMICS database.
  [`modomics_organisms()`](https://rnabioco.github.io/clover/reference/modomics_organisms.md)
  lists the organisms that clover has, and
  [`fetch_modomics_mods()`](https://rnabioco.github.io/clover/reference/fetch_modomics_mods.md)
  downloads others.
