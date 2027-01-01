# What clover is for

clover is an R package that turns processed tRNA sequencing data into
comparisons and figures. This article says who clover is for, what it
does today, and where it is heading. [Design principles for
clover](https://rnabioco.github.io/clover/articles/design-principles.md)
describes how to build toward those goals.

## Who clover is for

Today, the people who develop clover build it mainly for their own use.
That probably won’t always be the case. AI tools now help people write
and run code, so people with tRNA questions and very different levels of
experience may start using clover.

Some of them will run code that an AI tool wrote and that they cannot
check themselves. clover’s messages, help pages and figures therefore
need to say what was measured, what was left out and when a comparison
is not sound.

## What clover does today

clover starts where the [aa-tRNA-seq
pipeline](https://github.com/rnabioco/aa-tRNA-seq-pipeline) ends. The
pipeline turns raw nanopore sequencing runs into tables of results for
each tRNA. clover reads those tables into R and helps people answer four
questions:

- Which tRNAs became more or less abundant?
- Which tRNAs changed how much of them carries an amino acid (charging)?
- Where along a tRNA do nanopore signals (or, in the current version of
  clover, downstream metrics derived from the raw signal data) indicate
  potential chemical modification changes?
- Which modifications tend to occur together on the same molecule?

It also draws tRNAs as cloverleaf diagrams, and labels each base with a
standard position number so that different tRNAs can be lined up for
comparison.

clover can make three kinds of comparison, to different degrees:

| Comparison | Today |
|----|----|
| The same tRNA in two conditions | Best supported: abundance, charging, error rates and co-occurring modifications |
| Different tRNAs in one organism | Heatmaps line tRNAs up by standard position |
| The same position in different species | [`plot_tRNA_diff()`](https://rnabioco.github.io/clover/reference/plot_tRNA_diff.md) compares two tRNAs at a time |

What a user can do today depends on the organism, because each kind of
reference data covers a different set:

| Reference data in clover | *E. coli* | T4 phage | T5 phage | Yeast | Human | Fly | Worm, mouse |
|----|----|----|----|----|----|----|----|
| Standard position numbers, needed for heatmaps | Yes | Yes | Yes | Yes | Yes | Yes | No |
| Cloverleaf drawings | Yes | Yes | No | Yes | Yes | No | No |
| Known modifications | Yes | Yes | Yes | Yes | Yes | Yes | Yes |
| Bases that enzymes use to recognize a tRNA | Yes | No | No | Yes | Yes | No | No |

## Future goals for clover

**Objective:** anyone can compare any tRNA with any other, position by
position, across organisms, organelles and conditions, and clover says
plainly where a comparison stops making sense.

Three goals lead there:

1.  **Adding an organism is routine.** One documented recipe produces
    everything in the table above.
2.  **Every figure works for every organism.** A person who learns
    clover on *E. coli* can use it on human data.
3.  **The limits are written down.** Some tRNAs have extra or missing
    bases and cannot be lined up cleanly. clover names them.

Data from the aa-tRNA-seq pipeline comes first. Reading tRNA data from
other methods is a longer-term goal. For comparisons between species,
the first step is to compare sequences.
