# Design principles for clover

These twelve principles describe how to build clover so that people can
trust what it shows them. They follow data through the package, from
what clover is for to how people learn it. They are a guide for new
work, not a list of fixes to make to existing code.

[What clover is
for](https://rnabioco.github.io/clover/articles/purpose.md) describes
the goals behind them.

## Purpose

1.  **Build for the aa-tRNA-seq pipeline first, and leave room for other
    data.** The
    [pipeline](https://github.com/rnabioco/aa-tRNA-seq-pipeline) turns
    raw sequencing runs into the files clover reads, but public tRNA
    data from other methods is worth reanalyzing.

## Data coming in

2.  **Name and explain every input once, in one place.** A newcomer has
    never seen the pipeline’s files.
3.  **Keep loading separate from analysis.** If every loader makes the
    same clover object, a new data source needs only a new loader.
4.  **Fail loudly.** A missing file, sample or tRNA changes the result,
    so clover says when one is missing.

## tRNA names and positions

5.  **Never let biological or genomic variability vanish silently: say
    when a tRNA or a position is left out.** tRNAs differ between
    organisms, and readers need to see where a comparison stops working.
    For example, human tRNA-Leu-CAA-6-1 has three extra bases after
    position 20, but standard numbering has names for only two of them,
    20a and 20b.

## Analysis

6.  **Say which question each statistic answers.** Readers need to know
    what was tested.
7.  **Say when a comparison is not sound.** Some users will not know
    that a comparison needs enough reads and repeated samples.

## Figures

8.  **Let a plot accept several kinds of input, and make it say which
    one it shows.** Flexible plots are useful only if readers can tell
    them apart.
9.  **Make a saved image explain itself.** People compare old plots, and
    plots from two labs, without the code.
10. **Make the easiest path the correct one, for every organism.** Most
    people keep the defaults.

## Learning clover

11. **Organize the documentation around the user’s question.** People
    arrive asking “did charging change?”
12. **Give one starting path.** A user should point clover at a run and
    learn what it found and what is missing.
