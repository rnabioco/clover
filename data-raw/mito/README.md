# Mitochondrial tRNAs: sequences and model comparison

This folder compares covariance models for yeast and fly mitochondrial tRNAs.
Nothing here is bundled with the package yet.

- `sacCer3.fa`, `dm6.fa`: tRNA sequences cut from the mitochondrial genomes,
  NC_001224.1 and NC_024511.2. The UCSC sacCer3 and dm6 chrM sequences are
  identical to these. Coordinates come from tRNAscan-SE 2.0.12 with `-O`
  (`-X 10` for yeast, `-X 0` for fly), and only hits at a tRNA annotated in the
  NCBI record are kept. The genes don't encode CCA, so it is not included.
  Amino acids and anticodons are NCBI's. They differ from tRNAscan-SE's for the
  two Trp-TCA, which it calls suppressors, and for yeast Thr-TAG, where it reads
  TTA. Names spell the
  anticodon with T and keep `mito-`.
- `compare_models.py`: aligns each tRNA to each model. Its header explains the
  columns. The models are the ones that ship with tRNAscan-SE.
- `*.models.tsv`: its output. The `trnadb_*` columns compare with base pairs
  from [tRNAdb](https://tdb.bioinf.uni-leipzig.de/) (CC BY 4.0). Release 1 is
  the 2009 compilation; release 3 was itself made with tRNAscan-SE and
  Infernal, so agreement with it is not independent.

- `build_draft.R`, `draft/`: draft coordinate tables, for review. The model for
  each tRNA is a suggestion and is recorded in `draft/*_models.tsv`, along with
  the bases left without a position. CCA is added to each sequence. The script
  stops if that gives a tRNA two CCA tails, and lists genes that end in CCA by
  chance. Fly Ser-GCT has no positions at all. Yeast Cys-GCA, Tyr-GTA and Ser-GCT are numbered as
  the general model places them, but the models disagree about them.

To save a tRNAdb response for `--trnadb`:

```bash
curl -H 'Content-Type: application/json' https://tdb.bioinf.uni-leipzig.de/api \
  -d '{"database": ["mttrna"], "organism": ["Drosophila melanogaster"], "page_size": 300}' \
  > trnadb.json
```

## What the comparison shows

| | general (`TRNAinf.cm`) | euk | bact | mito-vert |
|---|---|---|---|---|
| Yeast (24): anticodon at 34-36 | 24 | 22 | 23 | 22 |
| Yeast (24): no problem found | 18 | 16 | 16 | 14 |
| Fly (22): anticodon at 34-36 | 22 | 22 | 22 | 22 |
| Fly (22): no problem found | 12 | 8 | 5 | 17 |

"No problem found" means the anticodon is at 34-36, every arm pairs, every base
has a position and no short variable loop is given long-arm positions. It does
not show that every position is right.

Suggested models: general for yeast. For fly, vertebrate mitochondrial, with
general for Glu-TTC and Leu-TAG, where the vertebrate models break arms.

## Open discrepancies

Listed, not fixed.

1. Yeast Cys-GCA and Tyr-GTA: the models place the D arm differently, and the
   general model has 16 of 21 and 17 of 21 of tRNAdb's base pairs. Cys-GCA is
   one of the 18 with no problem found. The general model leaves bases 24 to 27
   of Tyr-GTA without a position; `sprinzl-corrections.R` numbers them.
2. Yeast Lys-TTT, Met-CAT and Phe-GAA: base 50, in the T stem, has no position.
3. Yeast Thr-TAG: the anticodon loop has 8 bases, so one has no position.
4. Yeast Ser-GCT: two bases have no position, and the models disagree.
5. Fly Ser-GCT: it has no D arm. The mitochondrial model made for it has 76
   columns, which clover's list of positions can't use.
6. Fly Lys-CTT: one base has no position. Leu-TAA had one too, until
   `sprinzl-corrections.R` renumbered its T arm.
7. Fly D and T loops: many are short, and the models number the same bases
   differently. Only Val-TAC gets the same positions from all four models.
8. Clover's bundled yeast mitochondrial table lacks Asn, Gln, Pro, Trp, fMet
   and Thr-TAG. Of its 18 tRNAs, 14 include CCA and 4 don't. Compared with the
   general model, Glu-TTC, Leu-TAA and Lys-TTT are shifted by a base or two
   through much of the tRNA, though the anticodon is at 34-36 in all 18.
9. Yeast gene ends: NCBI's annotation runs 1 to 5 bases past tRNAscan-SE's for
   most genes. tRNAdb's sequences match tRNAscan-SE's.
10. Fly gene ends: Arg-TCG, Asn-GTT, Pro-TGG, Thr-TGT and Val-TAC differ between
    NCBI and tRNAscan-SE. tRNAdb's sequences match tRNAscan-SE's.
