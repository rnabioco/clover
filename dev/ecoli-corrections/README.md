# Corrections to E. coli and phage output

This branch corrects five things in how clover shows *E. coli* and phage data. Each has its own commit, a test that fails on the old code, and a before and after figure. None of them changes a count, an error rate, a fold change, a p-value or an odds ratio.

| # | What was wrong | What changes | Could a figure tell a different story? |
|---|---|---|---|
| 1 | Positions in six example error files were 24 too high | The example files | Yes, if it used those files |
| 2 | The volcano plot's axis said "p-value" but showed adjusted p-values | The axis label | No, only the label was wrong |
| 3 | Chord diagrams left every U uncolored, and some chords had another pair's color | Colors | Yes, a wrong chord color reverses its meaning |
| 4 | Error profiles drew both conditions in the same gray | Line colors and legend | The lines could not be told apart |
| 5 | The initiator tRNA had no known modifications | Modification marks | Yes, marks were missing on tRNA-fMet |

## What I looked at

I read and ran the public `devel` branch of clover at commit `81ae075` (December 26, 2026), with the *E. coli* and T4 example data that comes with it.

I only looked at this repository. I don't know which clover version, input files or extra code were used for any figure made elsewhere, or whether these problems were already fixed there. Each section below says how to check a figure.

## 1. Positions in the example error files

**Why it matters.** Error rates point to modifications only if each one sits on the right base.

**What was wrong.** The six `*.bcerror.tsv.gz` files (three uninfected, three T4-infected) counted positions from the start of the 5' adapter. The adapter is 23 bases long and is followed by one N in the reference, so the tRNA starts at position 25. Everything else in clover counts from the first base of the tRNA. When the files were combined with Sprinzl positions or known modifications, each error rate landed 24 bases away from its true position, and clover gave no warning.

**What changes.** `data-raw/ecoli-bcerror.R` subtracts 24 from each position and removes the adapter rows. The error rates themselves are the same.

![Error rates along tRNA-Ala-GGC before and after](figures/1-error-positions.png)

*Error rate along tRNA-Ala-GGC. Dashed lines mark known modifications. Before, the line for Ψ55 falls on a flat stretch, and the peak it belongs to is at 79. After, the peak is at 55. The spike to 100% at position 24 is the N, where every base call counts as an error; the fix removes it with the adapter.*

**What could look different.** Anything drawn from these six files with positions on it.

**What can't.** Abundance, charging and odds ratios, which come from other files. The error plots in the vignettes also stay the same, because they use `bcerror_summary.rds`, which was already correct.

**How it was checked.** After the change, every tRNA in all six files starts at 1 and ends at its own length, and in the main entries (not `-uncharged`) the most common base call matches the reference at more than 95% of positions.

**Is a figure affected?** `read_bcerror()` did not change, so this also applies to other data. Look at the highest position for one tRNA. About 76 is correct. About 140 means the file still includes adapters. The aa-tRNA-seq-pipeline wrote files that way before version 0.2.0 (February 2026).

## 2. The volcano plot's axis label

**Why it matters.** A reader who takes an adjusted p-value for a raw one may correct it a second time, or misjudge how strict the cutoff is.

**What was wrong.** `plot_volcano()` has always plotted adjusted p-values (the `padj` column), but labeled the axis "p-value".

**What changes.** The label now says "adjusted p-value".

![Volcano plot before and after](figures/2-volcano-axis.png)

*T4-infected against uninfected cells. Only the axis label differs.*

**What could look different.** The label on every volcano plot.

**What can't.** The points, the dashed line, and which tRNAs are significant.

**How it was checked.** The results table behind the figure is identical before and after, and a test compares the plotted heights with `padj`.

**Is a figure affected?** Every figure from `plot_volcano()` with the old label shows adjusted p-values. A corrected label or legend is enough.

## 3. Colors in the chord diagrams

**Why it matters.** Chord color carries the result: orange means two modifications tend to occur together, blue means they tend to exclude each other.

**What was wrong.** Two separate mistakes, both only when Sprinzl positions are supplied (`sprinzl_coords`):

- **Missing color.** The coordinate tables write U as T, and the color list only had U. Every U was left blank, in the ring and in the legend.
- **Wrong chord color.** clover removes pairs that have no Sprinzl position, such as pairs with "position" 999, which stands for charging and is not a base. It removed the pairs but not their colors, so later chords could take the color of a different pair.

**What changes.** U has a color, and each chord keeps its own.

![Chord diagram before and after](figures/3-chord-colors.png)

*tRNA-Ala-GGC in the uninfected sample `wt-15-ctl-02`. Six of 32 chords change color. For example, most chords at position 55 were orange, and all of them are now blue.*

**What could look different.** The inner ring of every such diagram, and chord colors in some. In the example data, 2 of 42 tRNA and sample combinations had wrong chord colors at the default cutoffs: Ala-GGC (6 of 32 chords) and Asp-GTC (1 of 44), both in `wt-15-ctl-02`.

**What can't.** Which chords are drawn, their width, and the odds ratios. Diagrams drawn without `sprinzl_coords`, including the one in the rewiring article, stay the same.

**How it was checked.** I compared each chord's color with the sign of its log odds ratio in all 42 combinations, and added a test for each mistake.

**Is a figure affected?** If the nucleotide legend has no U, the figure was drawn with the old code. The chord colors then need checking: redraw it, or compare each chord with the sign of its log odds ratio. `plot_chord_ror()` uses the same code, so "gained" and "lost" could be swapped there.

## 4. Conditions drawn in the same gray

**Why it matters.** An error profile compares conditions, so the lines have to be distinguishable.

**What was wrong.** `plot_bcerror_profile()` only had colors for conditions named `ctl` and `inf`. Any other names were all drawn in one gray, with no legend. This happened in four figures in two of clover's own vignettes, which compare wild type (`wt`) with a TruB deletion (`tb`).

**What changes.** A condition without a color now gets one from a colorblind-friendly set.

![Error profile before and after](figures/4-condition-colors.png)

*tRNA-Phe-GAA in wild type and the TruB deletion. After, the drop at position 55 in the deletion, where TruB makes Ψ, can be read from the figure.*

**What could look different.** Profiles whose conditions are not called `ctl` and `inf`.

**What can't.** The values, plots of `ctl` and `inf`, and plots where every condition was given a color.

**How it was checked.** Tests cover new names, a mix of old and new names, and more conditions than the color set holds.

**Is a figure affected?** It will have gray lines and no legend.

## 5. Modifications on the initiator tRNA

**Why it matters.** Without its known modifications, the initiator tRNA looks unmodified in any plot that marks them.

**What was wrong.** The *E. coli* reference calls the initiator `fMet`. MODOMICS, the database of known modifications, files it as `Ini` in two records and as `Met` in three. clover never looked for `fMet`, so the initiator got nothing. Parts of all five records were matched to the elongator, tRNA-Met-CAT, instead.

**What changes.** clover now compares `Ini` and `Met` records with every methionine tRNA, and the best sequence match decides.

![Initiator tRNA before and after](figures/5-initiator.png)

*tRNA-fMet-CAT with its MODOMICS modifications. Before, there were none. After: s4U, D, Cm, m7G, m5U and Ψ (written Y).*

**What could look different.** Plots and tables that mark known modifications on tRNA-fMet-CAT. The initiator gains six modified positions on gene copy 1-1, and five on 1-4, which has no m7G.

**What can't.** Marks on the elongator stay where they were. It loses nine rows, but they sat at positions 55 and 56, where its own record has the same m5U and Ψ. Its row count drops from 21 to 12. No other *E. coli* or T4 tRNA changes.

**How it was checked.** I compared the full *E. coli* and T4 table before and after, tRNA by tRNA. The bundled yeast methionine tRNAs give the same result as before.

**Is a figure affected?** Look for known modifications on tRNA-fMet-CAT. If there are none, it was drawn with the old code. Totals made by counting rows of `modomics_mods()` also change (701 to 717).

**Still open.** Gene copies 1-2 and 1-3 have the same sequence as 1-1 but still get no marks, because clover gives each record to one gene copy. This applies to all tRNAs, not only the initiator.

## Overlap with open pull requests

- **[#47](https://github.com/rnabioco/clover/pull/47)** makes MODOMICS matching stricter. It works together with correction 5: #47 stops the partial matches to the elongator, and correction 5 gives those records to the initiator. With both, the *E. coli* table has 325 rows and none repeat. With #47 alone, the initiator would still have no modifications. The two branches conflict only in `NEWS.md`.
- **[#46](https://github.com/rnabioco/clover/pull/46), [#50](https://github.com/rnabioco/clover/pull/50), [#36](https://github.com/rnabioco/clover/pull/36)** and the other open pull requests do not make any of these corrections.

## Not corrected here

- The order of positions in the modification heatmap.
- Repeated and missing entries from MODOMICS.
- How charging is calculated when a tRNA also has an `-uncharged` entry. That is a scientific choice to make first.
- In the volcano plot above, each tRNA and its `-uncharged` entry are tested as if they were two tRNAs.

## Tests

All 243 tests ran on R 4.6.0: 229 passed, 14 were skipped and none failed. The skipped tests need packages that were not installed (such as gt, igraph, httr2 and rsvg). `R CMD check`, run without tests and vignettes, gave no errors or warnings, and one note about code this branch does not touch. The vignettes were not rebuilt.

`figures.R` in this folder draws the figures from any clover checkout.
