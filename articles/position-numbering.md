# How clover numbers tRNA positions

## Summary

clover gives each base of a tRNA a standard position number, so that 34
means the first anticodon base in every tRNA. It fits each sequence to a
statistical model of tRNA shape, then looks up the number for each place
in the model.

- **Reliable:** the stems, the anticodon loop, the T arm and the
  conserved bases of ordinary tRNAs.
- **Needs care:** 17 and 17a in the D-loop, 45 to 47 in a short variable
  loop, and the whole variable arm (numbers starting with e).
- **Doesn’t fit:** tRNAs with an unusual shape, such as selenocysteine
  tRNA.

This article covers the bundled *E. coli* and phage T4 tables. It does
not cover the bundled tables for phage T5, yeast, human and fly.

## Why the numbers matter

Many questions about tRNA are questions about a place in the molecule.
Does losing an enzyme change the signal at position 55 in every tRNA, or
only in some? Does a phage tRNA keep the bases that its host’s enzymes
recognize? Answering them means knowing which base in one tRNA matches
which base in another.

Several parts of clover rely on that match.
[`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md)
uses it to line up tRNAs in columns,
[`map_identity_to_trna()`](https://rnabioco.github.io/clover/reference/map_identity_to_trna.md)
uses it to place identity elements, and
[`plot_tRNA_diff()`](https://rnabioco.github.io/clover/reference/plot_tRNA_diff.md)
uses it to compare two tRNAs. If a number is wrong, the plot still
draws, but it compares the wrong bases. So it helps to know where the
numbers come from and which ones to double-check.

## The problem

tRNAs fold into nearly the same shape, but they are not the same length.
One extra base in the D-loop pushes everything after it along by one.

So you cannot compare the 35th base of one tRNA with the 35th base of
another. The middle anticodon base is the 35th base in only 39 of the 95
*E. coli* and T4 tRNAs. In most of the others it is the 36th.

![Three E. coli tRNAs. Counting bases puts the anticodon in different
places; numbering by structure puts it at 34 to 36 in all
three.](position-numbering/count-vs-number.png)

Three *E. coli* tRNAs. Counting bases puts the anticodon in different
places; numbering by structure puts it at 34 to 36 in all three.

Biologists solved this with a shared numbering, usually called Sprinzl
numbering after [the tRNA compilation that spread
it](https://doi.org/10.1093/nar/26.1.148). Each number names a place in
the folded tRNA, not a count. A tRNA that lacks a base skips that
number, and a tRNA with an extra base gets a number with a letter, such
as 20a.

## What a covariance model is

A covariance model is a statistical description of a family of RNAs that
share a fold. It was [introduced for exactly this kind of
problem](https://doi.org/10.1093/nar/22.11.2079), with tRNA as the test
case. It stores three kinds of knowledge:

- **Single positions.** How often each base appears at each unpaired
  place. Position 54 is almost always U, so it works as a landmark.
  Position 34 can be anything, so it doesn’t.
- **Paired positions.** How often each *pair* of bases appears. This is
  the “covariance”: when one side of a stem changes, the other side
  changes to match.
- **Length changes.** Where family members tend to lack a base or carry
  an extra one, and how costly each is.

The pairs are what make the method strong. At 6 and 67, no single base
appears more than about 30% of the time, so ordinary sequence comparison
sees little there. Yet the two bases can pair in 99% of cases. If they
varied independently, that would be about 40%.

![Values from the bacterial model. Positions 8 and 54 are nearly always
U, position 34 can be any base, and positions 6 and 67 can pair in 99%
of cases.](position-numbering/covariance-model.png)

Values from the bacterial model. Positions 8 and 54 are nearly always U,
position 34 can be any base, and positions 6 and 67 can pair in 99% of
cases.

An RNA aligner called
[Infernal](https://doi.org/10.1093/bioinformatics/btt509) does the
fitting, with its command `cmalign`. The model is the bacterial one from
[tRNAscan-SE](https://doi.org/10.1093/nar/gkab688), a widely used
program for finding tRNA genes. clover uses it for phage T4 as well as
*E. coli*.

## One tRNA, from sequence to numbers

The model is like a row of pegs, and the aligner decides which base
hangs on which peg. The bacterial model has 93 pegs, which Infernal
calls columns.

1.  **Start with the mature sequence.** *E. coli* tRNA-Leu-UAA has 87
    bases, including the CCA at its end.
2.  **Align it to the model.** `cmalign` finds the best-scoring way to
    thread the 87 bases through the 93 columns. It leaves some columns
    empty and slots extra bases between others. The option `-g` makes it
    align the whole tRNA, end to end.
3.  **Look up the numbers.** clover holds a fixed list that says which
    Sprinzl number each column stands for. Column 35 means 35, but
    column 65 means 48, because the columns for the variable arm come in
    between.
4.  **Name the extra bases.** Bases that fall between columns have no
    column to look up. clover names them by where they fall and in what
    order: 17a, then 20a and 20b, then 47.

![The 87 bases of E. coli tRNA-Leu-UAA laid along the 93 model columns,
with the Sprinzl number each one gets.](position-numbering/one-trna.png)

The 87 bases of *E. coli* tRNA-Leu-UAA laid along the 93 model columns,
with the Sprinzl number each one gets.

Each tRNA is aligned alone, against the model and never against other
tRNAs. Adding a tRNA therefore can’t change the numbers of the ones you
already have.

The code is in
[`data-raw/sprinzl.R`](https://github.com/rnabioco/clover/blob/devel/data-raw/sprinzl.R).
`build_cm_mapping()` holds the list in step 3, and `assign_sprinzl()`
does steps 3 and 4. A developer runs it to make the tables that ship
with clover, so users never need Infernal.

## The parts that vary

Almost all of the length differences sit in three places. These are
where the numbers need the most care.

![The D-loop, variable loop and variable arm of several E. coli tRNAs,
showing which numbers each tRNA uses or
skips.](position-numbering/variable-parts.png)

The D-loop, variable loop and variable arm of several *E. coli* tRNAs,
showing which numbers each tRNA uses or skips.

### The D-loop: 17, 17a, 20a and 20b

Two Gs at 18 and 19 are nearly always present, so the model can anchor
on them. Bases before the Gs count towards 17 and 17a, and bases after
them towards 20a and 20b. The letters record order only: 20a in two
tRNAs is the first extra base after 20 in each, not proof that the two
bases do the same job.

### The variable loop: 44 to 48

Most tRNAs have five bases here, and those line up cleanly. A four-base
loop is missing one, and the sequence doesn’t say which. clover follows
the convention that 47 is the missing one and numbers the loop 44, 45,
46, 48.

clover 0.1.0 numbered those loops 44, 46, 47, 48, in eight *E. coli*
tRNAs and one T4 tRNA. It also misnumbered *E. coli* tRNA-Thr-CGU-1-2
after position 14. Update to a later version before comparing those
positions.

### The variable arm: numbers starting with e

Leu, Ser and bacterial Tyr tRNAs have an extra stem and loop here, and
its length differs from one tRNA to the next. clover numbers the stem by
how many bases it has. Stems of four or more pairs start at e11, and
three-pair stems start at e12.

So the pair at the base of the arm is e11 with e21 in one tRNA, and e12
with e22 in another. Comparing “e12” across the two compares different
rungs of the ladder.

## Where it works well

For ordinary tRNAs, the core of the molecule lines up reliably. These
checks cover the 87 *E. coli* and 8 phage T4 tRNAs.

| Check | Result |
|:---|:---|
| Anticodon sits at 34 to 36 | 95 of 95 tRNAs |
| Bases left without a number | 8 of 7,450 |
| Acceptor, anticodon and T stems: bases that can pair | 99% |
| D stem: bases that can pair | 93% |
| Each of 11 conserved bases, such as U8, G18 and U55, in the right place | 94 or 95 of 95 tRNAs |

Five of the eight unnumbered bases are in selenocysteine tRNA, which the
method doesn’t fit. The other three are single bases in *E. coli*
Ser-GCU-1-1, T4 Pro-UGG and T4 Ile2-CAU.

**The anticodon check is the strongest one.** The authors of the model
[masked the anticodons](https://doi.org/10.1093/nar/gkab688) before
building it, so it doesn’t know what an anticodon looks like. It has to
find the place from the rest of the molecule. The conserved-base check
is weaker evidence, because the model learned those bases from similar
tRNAs.

**The aligner also reports how sure it is of each base.** In the
picture, dark blue positions are ones where it is almost always sure.
The variable arm is where it is least sure.

![Cloverleaf colored by how often the aligner is sure of each position
in 94 E. coli and T4 tRNAs. Stems and the anticodon loop are at 97% or
more; 17a and the variable arm are
lowest.](position-numbering/aligner-confidence.png)

Cloverleaf colored by how often the aligner is sure of each position in
94 *E. coli* and T4 tRNAs. Stems and the anticodon loop are at 97% or
more; 17a and the variable arm are lowest.

### What this makes possible

With shared numbers, clover can compare tRNAs from different genomes
base by base. *E. coli* and phage T4 tRNA-Gly-UCC differ at 13 numbered
positions, and the numbers show a pattern. Ten of those bases form five
pairs in which both partners changed, so the stem survived.
[`plot_tRNA_diff()`](https://rnabioco.github.io/clover/reference/plot_tRNA_diff.md)
draws this kind of comparison, as shown in [Plotting tRNA
structures](https://rnabioco.github.io/clover/articles/structure.md).

![Cloverleaf of E. coli tRNA-Gly-UCC with the bases that differ in phage
T4 marked, including five pairs in which both partners
changed.](position-numbering/compare-gly-ucc.png)

Cloverleaf of *E. coli* tRNA-Gly-UCC with the bases that differ in phage
T4 marked, including five pairs in which both partners changed.

## What the method behind clover can’t do

These limits come from how covariance models work, so expect them
whichever version of clover you use.

### It assumes a standard tRNA shape

The model has a fixed set of places, and a tRNA with a different shape
doesn’t fit them. The aligner still returns an answer, so nothing warns
you.

Selenocysteine tRNA (SeC) is the example in *E. coli*. Its acceptor stem
has eight pairs here, and the ordinary model has room for seven. clover
leaves the eighth pair and three other bases without a number.
tRNAscan-SE has a separate SeC model that fits much better, but its
columns differ and would need their own list of numbers.

![Acceptor stems of E. coli tRNA-Phe with seven numbered pairs and
tRNA-SeC with eight, the eighth left without
numbers.](position-numbering/sec-extra-pair.png)

Acceptor stems of *E. coli* tRNA-Phe with seven numbered pairs and
tRNA-SeC with eight, the eighth left without numbers.

### Other limits

- **It sees secondary structure only.** Covariance models [can’t
  represent contacts that cross between
  arms](https://gensoft.pasteur.fr/docs/infernal/1.1.5/Userguide.pdf),
  such as G19 with C56. The model uses those bases as landmarks but not
  as a pair.
- **It reads sequence, not modifications.** A modified base is aligned
  as its plain letter.
- **It needs the mature sequence.** Introns must be removed first.
- **There is no number before 1.** Mature tRNA-His carries [an extra G
  at its start](https://doi.org/10.1093/nar/gkr696), often called G−1.
  clover’s *E. coli* sequence leaves it out. If you add it, clover calls
  it 1 and leaves the next base without a number.
- **A shared number isn’t a shared function.** It means two bases hold
  the same place in the standard fold.

## What to check before trusting a comparison

How far to trust a shared number/position depends on where it is.

| Position | How far to trust it |
|:---|:---|
| 1 to 16, 18 to 20, 21 to 44, 48 to 73 | Compare freely in ordinary tRNAs |
| 17, 17a, 20a, 20b | The number means order in the loop, so check the sequence |
| 45 to 47 | Safe in five-base loops; in four-base loops the numbers follow a convention |
| Anything starting with e | Compare only between arms of the same length |

For an odd result, four quick checks catch most problems:

1.  **Read the bases at 34 to 36.** They should spell the anticodon in
    the tRNA’s name.
2.  **Look for bases with no number.** Any in a tRNA other than SeC
    deserves a look.
3.  **Look for a number used twice** in the same tRNA.
4.  **Check that stems pair.** Bases 1 with 72, 27 with 43 and 49 with
    65 should usually be able to pair.

## How the numbers here were made

The counts come from a run of Infernal 1.1.5 on 26 December 2026, using
the sequences in clover’s own tables and end-to-end alignment
(`cmalign -g`), as `data-raw/sprinzl.R` does. The numbering rules were
rewritten in Python for the analysis, and they gave the same numbers as
the bundled *E. coli* and T4 tables for every base.

- **Aligner confidence** covers 94 tRNAs, without SeC. “Sure” means
  Infernal gives the base at least a 95% chance of belonging at that
  position.
- **The eight-pair SeC stem** is what the sequence and tRNAscan-SE’s SeC
  model show.

## Sources

- Eddy and Durbin 1994, the first covariance models for RNA:
  [10.1093/nar/22.11.2079](https://doi.org/10.1093/nar/22.11.2079)
- Nawrocki and Eddy 2013, Infernal 1.1:
  [10.1093/bioinformatics/btt509](https://doi.org/10.1093/bioinformatics/btt509)
- Chan and colleagues 2021, tRNAscan-SE 2.0 and its models:
  [10.1093/nar/gkab688](https://doi.org/10.1093/nar/gkab688)
- Sprinzl and colleagues 1998, the tRNA compilation:
  [10.1093/nar/26.1.148](https://doi.org/10.1093/nar/26.1.148)
- Heinemann and colleagues 2012, the extra G on tRNA-His:
  [10.1093/nar/gkr696](https://doi.org/10.1093/nar/gkr696)
- Infernal’s [`cmalign` manual
  page](https://manpages.ubuntu.com/manpages/noble/man1/cmalign.1.html)
