# Mitochondrial tRNAs: sequences and model comparison

This folder compares covariance models for yeast and fly mitochondrial tRNAs.
Nothing here is bundled with the package yet, and no Sprinzl numbers are
assigned.

- `sacCer3.fa`, `dm6.fa`: tRNA sequences cut from the mitochondrial genomes,
  NC_001224.1 and NC_024511.2. The UCSC sacCer3 and dm6 chrM sequences are
  identical to these. Coordinates come from tRNAscan-SE 2.0.12 with `-O`
  (`-X 10` for yeast, `-X 0` for fly), and only hits at a tRNA annotated in the
  NCBI record are kept. The genes don't encode CCA, so it is not included.
  Amino acids and anticodons are NCBI's. They differ from tRNAscan-SE's for the
  two Trp-TCA, which it calls suppressors, and for yeast Thr-TAG, where it reads
  TTA. The names are working names.
- `compare_models.py`: aligns each tRNA to each model. Its header explains the
  columns. The models are the ones that ship with tRNAscan-SE.
- `*.models.tsv`: its output. The `trnadb_*` columns compare with base pairs
  from [tRNAdb](https://tdb.bioinf.uni-leipzig.de/) (CC BY 4.0). Release 1 is
  the 2009 compilation; release 3 was itself made with tRNAscan-SE and
  Infernal, so agreement with it is not independent.

To save a tRNAdb response for `--trnadb`:

```bash
curl -H 'Content-Type: application/json' https://tdb.bioinf.uni-leipzig.de/api \
  -d '{"database": ["mttrna"], "organism": ["Drosophila melanogaster"], "page_size": 300}' \
  > trnadb.json
```
