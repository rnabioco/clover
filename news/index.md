# Changelog

## clover 0.3.0.9000 (development version)

- [`create_clover_from_tables()`](https://rnabioco.github.io/clover/reference/create_clover_from_tables.md)
  has a new `reference_table` argument, as
  [`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md)
  does, to record each tRNA’s organism, genome and name
  ([\#111](https://github.com/rnabioco/clover/issues/111)).

- [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md)
  and
  [`fetch_modomics_mods()`](https://rnabioco.github.io/clover/reference/fetch_modomics_mods.md)
  leave out bases that MODOMICS lists as unknown (`.`) and say how many
  there are. In clover 0.3.0 and earlier, they read each one as a
  modified A called `N`. They also report i6A at base 38 of *E. coli*
  tRNA-Ser-TGA, where clover 0.3.0 and earlier reported Ym, because
  MODOMICS writes this i6A with three letters (`ZJS`). A new warning
  names each modification on a base that can’t carry it, such as a
  modified U on a C. In the bundled organisms, known modifications
  change in five tRNAs: *E. coli* Ser-TGA, phage T4 Ile2-CAT, and human
  Leu-CAA-4-1, Asn-GTT-2-1 and Val-AAC-1-1
  ([\#87](https://github.com/rnabioco/clover/issues/87)).

- [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md)
  no longer draws modifications of mitochondrial tRNAs named like
  `mt-tRNA-Ala-TGC-1-1`, `mt-Ala-TGC` or `mito-hg38-Ala-TGC` on the
  nuclear tRNA with the same anticodon. It skips them and says so, as it
  already did for `mito-tRNA-Ala-TGC`
  ([\#39](https://github.com/rnabioco/clover/issues/39)).

- [`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md)
  and
  [`prep_group_heatmap()`](https://rnabioco.github.io/clover/reference/prep_group_heatmap.md)
  place mitochondrial tRNAs whose names start with `mt-`, such as
  `mt-Phe-GAA` or `mt-tRNA-Phe-GAA-1-1`. In clover 0.3.0, they left
  these tRNAs out with a warning, because the Sprinzl coordinates name
  them `mito-tRNA-Phe-GAA`. If a tRNA could be either of two gene
  copies, they leave it out and say why
  ([\#39](https://github.com/rnabioco/clover/issues/39)).

- [`rename_trnas()`](https://rnabioco.github.io/clover/reference/rename_trnas.md)
  gives tRNAs new names without aligning again, in a whole clover object
  or in one table, from a list of old and new names or from a pattern.
  Heatmaps, plot labels, groups and cloverleaf drawings use the new
  names, and `ref` keeps the name from the alignment.
  [`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md),
  [`read_pipeline_results()`](https://rnabioco.github.io/clover/reference/read_pipeline_results.md)
  and
  [`add_reference_info()`](https://rnabioco.github.io/clover/reference/add_reference_info.md)
  now stop if a reference table gives different tRNAs the same name, and
  [`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md),
  [`test_charging_diffs()`](https://rnabioco.github.io/clover/reference/test_charging_diffs.md)
  and
  [`compute_bcerror_delta()`](https://rnabioco.github.io/clover/reference/compute_bcerror_delta.md)
  keep the `name` column
  ([\#111](https://github.com/rnabioco/clover/issues/111)).

## clover 0.3.0

- Breaking change: nuclear tRNA names in the bundled budding yeast
  Sprinzl coordinates no longer start with `nuc-` and now spell the
  anticodon with T, so `nuc-tRNA-Ala-UGC-1-1` is now `tRNA-Ala-TGC-1-1`,
  as in GtRNAdb. Code that looks up yeast tRNAs by the old names needs
  updating. Mitochondrial names keep `mito-`
  ([\#40](https://github.com/rnabioco/clover/issues/40)).

- The bundled *E. coli* charging tables (`*.charging.cpm.tsv.gz`) and
  base-calling error tables (`*.bcerror.tsv.gz`) have one entry per
  tRNA. In clover 0.2.0 and earlier, they listed each tRNA twice, as `X`
  and `X-uncharged`; each entry now holds the reads of both. Charging,
  abundance, DESeq2 and error rate results calculated from this example
  change ([\#42](https://github.com/rnabioco/clover/issues/42)).

- The bundled *E. coli* base-calling error files (`*.bcerror.tsv.gz`)
  number positions from the first base of the tRNA, so they line up with
  the Sprinzl coordinates and the bundled odds ratios. In clover 0.2.0
  and earlier, they counted from the start of the 5’ adapter, so every
  position was 24 too high. If you combined these files with Sprinzl
  coordinates or known modifications, remake the result; if your script
  subtracts 24 from `pos`, delete that line first.
  [`read_bcerror()`](https://rnabioco.github.io/clover/reference/read_bcerror.md)
  is unchanged, so your own files from aa-tRNA-seq-pipeline versions
  before v0.2.0 still include the adapter positions
  ([\#41](https://github.com/rnabioco/clover/issues/41),
  [\#62](https://github.com/rnabioco/clover/issues/62)).

- Two new articles: “Worked example: human tRNAs” goes from pipeline
  results to figures, with made-up measurements, and “Adding a new
  organism” goes from tRNA sequences to an organism you can plot in
  clover, with mouse as the example
  ([\#40](https://github.com/rnabioco/clover/issues/40)).

- The bundled cloverleaf drawings of 8 human and 4 yeast tRNAs, such as
  human `tRNA-Ala-AGC`, now include the 3’ CCA. Their sequences end in
  CCA before the tail is added, so the tail was left out.

- clover now bundles Sprinzl coordinates for all 432 human (hg38)
  nuclear tRNAs in `sprinzl/hg38_global_coords.tsv.gz`, built by
  aligning each GtRNAdb mature tRNA sequence to the tRNAscan-SE
  eukaryotic covariance model, as for *E. coli*. Names follow GtRNAdb
  (for example `tRNA-Ala-TGC-1-1`). Selenocysteine tRNA is included;
  three of its bases have no position. The build script is
  `data-raw/sprinzl-euk.R`
  ([\#23](https://github.com/rnabioco/clover/issues/23),
  [\#40](https://github.com/rnabioco/clover/issues/40)).

- clover now bundles Sprinzl coordinates for all 290 fly (*Drosophila
  melanogaster*, dm6) nuclear tRNAs in
  `sprinzl/dm6_global_coords.tsv.gz`, built from GtRNAdb sequences with
  the tRNAscan-SE eukaryotic covariance model. Names spell the anticodon
  with T, as GtRNAdb does (for example `tRNA-Ala-TGC-1-1`).
  Selenocysteine tRNA is included; three of its bases have no position
  ([\#40](https://github.com/rnabioco/clover/issues/40)).

- The bundled budding yeast nuclear Sprinzl coordinates are rebuilt from
  GtRNAdb sequences with the tRNAscan-SE eukaryotic covariance model.
  Outside the 3’ CCA, labels change in 78 of the 267 tRNAs, correcting a
  D-arm shift in 28 (Leu and Tyr) and a 4-nucleotide variable loop
  numbered 44, 46, 47, 48 in 35. The CCA tail is now labeled 74, 75, 76
  in every tRNA. Five initiator Met tRNAs, tRNA-Asp-GTC-2-1 and two
  genes that GtRNAdb names tRNA-Und-NNN are added, for 275 in total. The
  table now has the same six columns as the *E. coli* table, and
  `global_index` is no longer shared across tRNAs. The yeast
  mitochondrial table is unchanged
  ([\#40](https://github.com/rnabioco/clover/issues/40),
  [\#43](https://github.com/rnabioco/clover/issues/43)).

- clover now bundles draft Sprinzl coordinates for human, yeast and fly
  mitochondrial tRNAs, in `sprinzl/hg38_mito_global_coords.tsv.gz`,
  `sprinzl/sacCer_mito_draft_global_coords.tsv.gz` and
  `sprinzl/dm6_mito_draft_global_coords.tsv.gz`. They may change,
  because the choice of covariance models is not final. The existing
  yeast mitochondrial table is unchanged. Human and fly Ser-GCT, which
  have no D arm, are listed without positions, and heatmaps say when
  they leave them out
  ([\#40](https://github.com/rnabioco/clover/issues/40)).

- Every `plot_*()` function except the deprecated
  [`plot_arc_diagram()`](https://rnabioco.github.io/clover/reference/plot_arc_diagram.md)
  now says what it leaves out. A message names each tRNA, base,
  modification or pair of positions and gives the reason, and a line
  below the plot counts them, such as “Not shown: 2 tRNAs”.
  `show_left_out = FALSE` turns the line off.
  [`plot_abundance_charging()`](https://rnabioco.github.io/clover/reference/plot_abundance_charging.md)
  and
  [`plot_bcerror_profile()`](https://rnabioco.github.io/clover/reference/plot_bcerror_profile.md)
  stop with an error if no tRNA name matches, instead of drawing an
  empty plot ([\#71](https://github.com/rnabioco/clover/issues/71)).

- Every `plot_*()` function except the deprecated
  [`plot_arc_diagram()`](https://rnabioco.github.io/clover/reference/plot_arc_diagram.md)
  now says under the plot what data it shows and which conditions,
  samples or tRNAs it covers, such as “Data: base-calling error, wt -
  tb”. The new `source_note` argument, or
  `options(clover.source_note = )`, sets the line to `"short"` (the
  default), `"full"`, which adds cutoffs, what the marks mean and
  software versions, or `"none"`. Axis and legend titles name what was
  measured instead of the column, with the column name added when two
  panels of
  [`plot_mod_landscape()`](https://rnabioco.github.io/clover/reference/plot_mod_landscape.md)
  show the same quantity, and
  [`plot_chord_ror()`](https://rnabioco.github.io/clover/reference/plot_chord_ror.md)
  labels its colors “More together” and “Less together” with the
  condition, instead of “Gained” and “Lost”
  ([\#74](https://github.com/rnabioco/clover/issues/74)).

- [`add_reference_info()`](https://rnabioco.github.io/clover/reference/add_reference_info.md)
  adds the columns that say what each tRNA is, such as its organism,
  genome and anticodon, to a file read on its own, and
  [`read_reference_table()`](https://rnabioco.github.io/clover/reference/read_reference_table.md)
  loads a reference table that was saved or corrected by hand
  ([\#39](https://github.com/rnabioco/clover/issues/39)).

- [`add_trna_groups()`](https://rnabioco.github.io/clover/reference/add_trna_groups.md)
  and
  [`sum_trna_groups()`](https://rnabioco.github.io/clover/reference/sum_trna_groups.md)
  group similar tRNAs by anticodon, isodecoder or amino acid. Nuclear,
  mitochondrial, host and phage tRNAs are never put in one group.
  [`find_split_groups()`](https://rnabioco.github.io/clover/reference/find_split_groups.md)
  finds groups whose tRNAs change in opposite directions, and
  [`find_similar_trnas()`](https://rnabioco.github.io/clover/reference/find_similar_trnas.md)
  lists tRNAs within two bases of one with a different anticodon
  ([\#39](https://github.com/rnabioco/clover/issues/39)).

- [`build_or_network()`](https://rnabioco.github.io/clover/reference/build_or_network.md)
  and
  [`plot_arc_diagram()`](https://rnabioco.github.io/clover/reference/plot_arc_diagram.md)
  are deprecated and will be removed in a future release. Use
  [`plot_chord_or()`](https://rnabioco.github.io/clover/reference/plot_chord_or.md)
  or
  [`plot_chord_ror()`](https://rnabioco.github.io/clover/reference/plot_chord_ror.md)
  instead.

- [`calc_fold_change()`](https://rnabioco.github.io/clover/reference/calc_fold_change.md),
  [`cohens_d()`](https://rnabioco.github.io/clover/reference/cohens_d.md),
  [`propagate_error_diff()`](https://rnabioco.github.io/clover/reference/propagate_error_diff.md)
  and
  [`propagate_error_ratio()`](https://rnabioco.github.io/clover/reference/propagate_error_ratio.md)
  are deprecated and will be removed in a future release. No other
  clover function uses them.

- [`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md)
  stops when the charging table lists a tRNA twice, as `X` and
  `X-uncharged`, as
  [`test_charging_diffs()`](https://rnabioco.github.io/clover/reference/test_charging_diffs.md)
  does. In clover 0.2.0 and earlier, it left out the reads on the
  `X-uncharged` entries without saying so. If your alignment reference
  lists each tRNA twice, add the counts of the two entries together
  first, and rerun earlier results
  ([\#42](https://github.com/rnabioco/clover/issues/42)).

- [`compute_ror()`](https://rnabioco.github.io/clover/reference/compute_ror.md)
  is deprecated and will be removed in a future release. Use
  [`compute_ror_isodecoder()`](https://rnabioco.github.io/clover/reference/compute_ror_isodecoder.md)
  instead, which keeps tRNAs apart rather than averaging a position pair
  across them.

- [`compute_ror_isodecoder()`](https://rnabioco.github.io/clover/reference/compute_ror_isodecoder.md)
  returns a `log_ror` column, so its output can go straight to
  [`plot_chord_ror()`](https://rnabioco.github.io/clover/reference/plot_chord_ror.md).

- [`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md)
  and
  [`read_pipeline_results()`](https://rnabioco.github.io/clover/reference/read_pipeline_results.md)
  now add what each tRNA is (`name`, `organism`, `genome`, `amino_acid`,
  `anticodon` and `reference`) as columns, taken from the names or from
  a table given in the new `reference_table` argument. Existing columns
  do not change. A message says how many tRNAs have no known genome, and
  how to supply it
  ([\#39](https://github.com/rnabioco/clover/issues/39)).

- [`create_reference_table()`](https://rnabioco.github.io/clover/reference/create_reference_table.md)
  makes a table with one row per entry in an alignment FASTA: which tRNA
  it is, its organism and genome, whether it is an `-uncharged` copy
  from an older reference, and how many bases sit on each side of the
  tRNA. It finds the tRNA by its sequence and assumes no adapter
  lengths, so it works on references built with any adapters, or none.
  Anything it cannot work out is left blank and reported. The genome can
  be `"nuclear"`, `"mitochondrial"`, `"chloroplast"`, `"host"` or
  `"phage"`, and chloroplast tRNAs have names that start with `cp-`
  ([\#39](https://github.com/rnabioco/clover/issues/39),
  [\#41](https://github.com/rnabioco/clover/issues/41)).

- [`identity_elements()`](https://rnabioco.github.io/clover/reference/identity_elements.md)
  corrects 17 rows of the table of determinants, the bases that the
  enzymes charging each tRNA use to recognize it. 16 rows now give the
  base published in Giege & Eriani (2023): in bacteria, Gln G10, Met
  G2-C71, Thr C2-G71, Trp A1-U72 and G73, and Val G20; in eukaryotes,
  His A73, Pro C73, Trp G1-C72 and A73, and Tyr C1-G72. The 17th,
  position 20 of eukaryotic tRNA-Arg, now has no base, because human
  tRNAs have A there and yeast tRNAs have C or U. Plots don’t change,
  because they take their letters from the tRNA sequence
  ([\#102](https://github.com/rnabioco/clover/issues/102)).

- [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md)
  and
  [`fetch_modomics_mods()`](https://rnabioco.github.io/clover/reference/fetch_modomics_mods.md)
  now give one warning for the MODOMICS sequences that match no tRNA of
  the same amino acid in the FASTA, instead of one warning each. The
  warning says how many were left out and names up to 10. The bundled
  *E. coli* tRNAs gave 104 warnings
  ([\#82](https://github.com/rnabioco/clover/issues/82)).

- [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md)
  and
  [`fetch_modomics_mods()`](https://rnabioco.github.io/clover/reference/fetch_modomics_mods.md)
  now return the known modifications of initiator tRNAs that the FASTA
  names `fMet`. With the bundled *E. coli* tRNAs,
  `host-tRNA-fMet-CAT-1-1` gains 6 modifications and
  `host-tRNA-fMet-CAT-1-4` gains 5. No other *E. coli* annotation
  changes. The yeast mitochondrial initiator, `mito-tRNA-fMet-CAT`, gets
  6 ([\#88](https://github.com/rnabioco/clover/issues/88),
  [\#99](https://github.com/rnabioco/clover/issues/99)).

- [`plot_abundance_charging()`](https://rnabioco.github.io/clover/reference/plot_abundance_charging.md)
  shows which tRNAs changed in abundance, in charging, in both or in
  neither, by color and shape, and labels every tRNA with a significant
  change. Give it the `per_trna` table from
  [`test_charging_diffs()`](https://rnabioco.github.io/clover/reference/test_charging_diffs.md),
  which has p-values for charging. With a table from
  [`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md),
  which has none, a line under the plot says that charging was not
  tested. In clover 0.2.0, color and labels followed abundance only, so
  a tRNA whose charging alone changed was a gray, unlabeled “NS” point.
  The error bars, which show the fold change, no longer have end caps
  ([\#94](https://github.com/rnabioco/clover/issues/94)).

- [`plot_bcerror_profile()`](https://rnabioco.github.io/clover/reference/plot_bcerror_profile.md)
  gives every condition its own color and a legend entry. In clover
  0.2.0 and earlier, the default colors covered only conditions named
  `ctl` and `inf`, so any others were drawn in the same gray with no
  legend. Plots of `ctl` and `inf` do not change
  ([\#62](https://github.com/rnabioco/clover/issues/62)).

- [`plot_by_genome()`](https://rnabioco.github.io/clover/reference/plot_by_genome.md)
  and
  [`summarize_by_genome()`](https://rnabioco.github.io/clover/reference/summarize_by_genome.md)
  show the charging or abundance of nuclear and mitochondrial tRNAs side
  by side ([\#39](https://github.com/rnabioco/clover/issues/39)).

- [`plot_chord_or()`](https://rnabioco.github.io/clover/reference/plot_chord_or.md)
  and
  [`plot_chord_ror()`](https://rnabioco.github.io/clover/reference/plot_chord_ror.md)
  draw each chord in the color of its own pair, and color U in the
  nucleotide ring, when you supply `sprinzl_coords`. In clover 0.2.0 and
  earlier, pairs without a Sprinzl label (such as those with the
  charging position 999) were dropped but their colors were not, so
  later chords could take another pair’s color and show “co-occurring”
  as “exclusive” or “gained” as “lost”. Remake any chord diagram whose
  nucleotide ring has blank U positions
  ([\#62](https://github.com/rnabioco/clover/issues/62)).

- [`plot_chord_or()`](https://rnabioco.github.io/clover/reference/plot_chord_or.md)
  and
  [`plot_chord_ror()`](https://rnabioco.github.io/clover/reference/plot_chord_ror.md)
  label position 999 “charging” when drawn without `sprinzl_coords`
  ([\#74](https://github.com/rnabioco/clover/issues/74)).

- [`plot_chord_or()`](https://rnabioco.github.io/clover/reference/plot_chord_or.md)
  and
  [`plot_chord_ror()`](https://rnabioco.github.io/clover/reference/plot_chord_ror.md)
  now draw pairs with charging, in a sector labeled “charging”, when
  `sprinzl_coords` is given. In clover 0.2.0, these pairs disappear
  without a message. Bases with no Sprinzl number get their own sector,
  labeled `*` ([\#71](https://github.com/rnabioco/clover/issues/71)).

- [`plot_identity_structure()`](https://rnabioco.github.io/clover/reference/plot_identity_structure.md)
  and
  [`plot_identity_panel()`](https://rnabioco.github.io/clover/reference/plot_identity_panel.md)
  find tRNAs in Sprinzl tables that spell the anticodon with T, as well
  as with U ([\#31](https://github.com/rnabioco/clover/issues/31)).

- [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md)
  now puts each modification on the right base when `modifications`
  lists another gene copy than the one drawn. For example, MODOMICS
  lists human tRNA-Ala-AGC-11-1, which has one base more than the drawn
  tRNA-Ala-AGC-1-1, so marks after position 17 landed one base too far.
  A message says which modifications moved, which can’t be placed, and
  how many belong to other tRNAs.

- [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md)
  and the functions that use it now show the whole amino acid label. The
  top of its box was cut off in every drawing.

- [`plot_volcano()`](https://rnabioco.github.io/clover/reference/plot_volcano.md)
  labels its y axis “adjusted p-value”, which is what it plots. In
  clover 0.2.0 and earlier, the axis said “p-value” although the points
  were the adjusted p-values in the `padj` column. The points and the
  cutoff line do not move
  ([\#62](https://github.com/rnabioco/clover/issues/62)).

- [`prep_group_heatmap()`](https://rnabioco.github.io/clover/reference/prep_group_heatmap.md)
  prepares a position heatmap with one row per anticodon, isodecoder or
  amino acid. Each value is the mean over the tRNAs that have the
  position, and positions where the tRNAs have different bases, or where
  some lack the position, are marked. If none of the tRNAs has Sprinzl
  numbers, it stops and names them, as
  [`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md)
  does ([\#39](https://github.com/rnabioco/clover/issues/39)).

- [`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md)
  matches yeast data whose names start with `nuc-`, such as
  `nuc-tRNA-Ala-UGC-1-1`, to the renamed yeast Sprinzl table, and tables
  that still have those names
  ([\#40](https://github.com/rnabioco/clover/issues/40)).

- [`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md)
  and
  [`prep_group_heatmap()`](https://rnabioco.github.io/clover/reference/prep_group_heatmap.md)
  say which tRNAs and bases they leave out, and why. In clover 0.2.0,
  [`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md)
  drops bases with no Sprinzl number, and tRNAs whose names are not in
  the Sprinzl table, without a message. If no name matches, both
  functions now stop with an error.
  [`plot_mod_heatmap()`](https://rnabioco.github.io/clover/reference/plot_mod_heatmap.md)
  adds a line such as “Not shown: 6 bases in 4 tRNAs” below the plot and
  a `*` beside those tRNAs; `show_left_out = FALSE` turns this off. When
  every tRNA is for the same amino acid, the heatmap shows every base,
  and a base with no number gets its own column marked `*` and a boxed
  letter, which the line below the plot explains. The `bases` argument
  chooses either way
  ([\#71](https://github.com/rnabioco/clover/issues/71)).

- [`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md),
  [`plot_charging_diffs()`](https://rnabioco.github.io/clover/reference/plot_charging_diffs.md),
  [`plot_charging_ratios()`](https://rnabioco.github.io/clover/reference/plot_charging_ratios.md)
  and
  [`plot_abundance_charging()`](https://rnabioco.github.io/clover/reference/plot_abundance_charging.md)
  give every tRNA its own short label. In clover 0.2.0,
  `tRNA-Leu-CAG-1-1` and `tRNA-Leu-CAG-2-1` are both labeled `Leu-CAG`,
  so charging plots mix their data and a clustered heatmap stops with an
  error. In this version they are `Leu-CAG-1` and `Leu-CAG-2`. A label
  is lengthened only when another tRNA in the same data would share it,
  so one tRNA can have a shorter label in a plot of fewer tRNAs.
  Mitochondrial labels keep `mito-`, as in `mito-Leu-TAA`. In data that
  combine host and phage tRNAs, such as *E. coli* and T4, a phage tRNA
  that would share a label with a host tRNA keeps `phage-`
  ([\#39](https://github.com/rnabioco/clover/issues/39)).

- [`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md)
  and
  [`order_sprinzl_positions()`](https://rnabioco.github.io/clover/reference/order_sprinzl_positions.md)
  now put positions in the order they occur from 5’ to 3’. Heatmaps of
  tRNAs with different lengths could show insertions such as `20a` after
  `22`, and both functions scrambled the variable arm (`e` positions).
  Heatmap columns and chord diagram sectors move for *E. coli*, T4 and
  T5; values do not change
  ([\#40](https://github.com/rnabioco/clover/issues/40)).

- [`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md)
  matches tRNA names to Sprinzl coordinates whether either one spells
  the anticodon with T or U
  ([\#40](https://github.com/rnabioco/clover/issues/40)).

- [`read_bcerror()`](https://rnabioco.github.io/clover/reference/read_bcerror.md),
  [`read_charging()`](https://rnabioco.github.io/clover/reference/read_charging.md),
  [`read_odds_ratios()`](https://rnabioco.github.io/clover/reference/read_odds_ratios.md),
  [`read_sprinzl_coords()`](https://rnabioco.github.io/clover/reference/read_sprinzl_coords.md),
  [`summarize_mod_calls()`](https://rnabioco.github.io/clover/reference/summarize_mod_calls.md)
  and
  [`compute_odds_ratios()`](https://rnabioco.github.io/clover/reference/compute_odds_ratios.md)
  stop when the input file lacks a column they need or has text where
  numbers belong. The error names the file and the columns.
  [`read_bedmethyl()`](https://rnabioco.github.io/clover/reference/read_bedmethyl.md)
  stops when the file has fewer than 18 columns separated by tabs. In
  clover 0.2.0, an odds ratios file from another pipeline loaded with
  only a warning ([\#42](https://github.com/rnabioco/clover/issues/42)).

- [`read_bcerror()`](https://rnabioco.github.io/clover/reference/read_bcerror.md)
  stops when the file has a column whose name ends in `_resid`, which
  holds error rates with the rates of unmodified tRNA subtracted. clover
  0.2.0 dropped that column and returned the rates before subtraction as
  `error_rate`, with no message
  ([\#42](https://github.com/rnabioco/clover/issues/42)).

- [`read_counts()`](https://rnabioco.github.io/clover/reference/read_counts.md)
  and
  [`read_mod_annotations()`](https://rnabioco.github.io/clover/reference/read_mod_annotations.md)
  are deprecated and will be removed in a future release. Use
  [`read_charging()`](https://rnabioco.github.io/clover/reference/read_charging.md)
  for per-tRNA counts,
  [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md)
  for known modifications, or
  [`readr::read_tsv()`](https://readr.tidyverse.org/reference/read_delim.html)
  for your own tables.

- [`set_data_source()`](https://rnabioco.github.io/clover/reference/set_data_source.md)
  records what the data in a table are, for tables made outside clover
  or after
  [`dplyr::summarise()`](https://dplyr.tidyverse.org/reference/summarise.html)
  ([\#74](https://github.com/rnabioco/clover/issues/74)).

- [`trna_regions()`](https://rnabioco.github.io/clover/reference/trna_regions.md)
  is deprecated and will be removed in a future release. Use the
  `region` column of
  [`read_sprinzl_coords()`](https://rnabioco.github.io/clover/reference/read_sprinzl_coords.md)
  instead.

## clover 0.2.0

- A new article, “How clover numbers tRNA positions”, explains how the
  bundled *E. coli* and T4 Sprinzl coordinates are made, which positions
  can be compared with confidence, and where the method does not fit
  ([\#40](https://github.com/rnabioco/clover/issues/40)).

- Two new articles, “What clover is for” and “Design principles for
  clover”, describe who clover is for, what it does today, its goals,
  and the principles that guide changes to it.

- The bundled *E. coli* K-12 Sprinzl coordinates now label
  tRNA-Thr-CGU-1-2 correctly. `cmalign` had aligned it locally, which
  shifted every label after Sprinzl position 14, including the
  anticodon, and left 9 bases unlabeled; `data-raw/sprinzl.R` now aligns
  globally (`-g`). No other *E. coli* or T4 tRNA changes
  ([\#40](https://github.com/rnabioco/clover/issues/40)).

- The bundled *E. coli* K-12 and T4 Sprinzl coordinates now number a
  4-nucleotide variable loop 44, 45, 46, 48 instead of 44, 46, 47, 48 (8
  of 87 *E. coli* tRNAs and 1 of 8 T4 tRNAs), as GtRNAdb does. The fix
  is in `assign_sprinzl()` in `data-raw/sprinzl.R`. The bundled T5 and
  yeast tables, and tRNAs with a variable arm, are not yet regenerated
  ([\#43](https://github.com/rnabioco/clover/issues/43)).

- [`build_coldata()`](https://rnabioco.github.io/clover/reference/build_coldata.md)
  and
  [`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md),
  which attach a sample sheet (`sample_info`) to the counts, stop with
  an error that names any sample the sheet is missing. In clover 0.1.0,
  a missing or mistyped `sample_id` gave later samples their neighbor’s
  condition, with no warning, so analyses that used an incomplete sheet
  should be rerun
  ([\#63](https://github.com/rnabioco/clover/issues/63)).

- [`create_clover_from_tables()`](https://rnabioco.github.io/clover/reference/create_clover_from_tables.md)
  makes a clover object from your own tables: one of read counts and one
  of samples. You can use it for tRNA data generated without the
  aa-tRNA-seq pipeline, including data with no charging measurements
  (charging is the fraction of a tRNA that carries an amino acid).
  Tables of charging, base-calling error and odds ratios are optional
  ([\#75](https://github.com/rnabioco/clover/issues/75)).

- [`diff_sprinzl()`](https://rnabioco.github.io/clover/reference/diff_sprinzl.md)
  compares a query tRNA to a reference through their Sprinzl labels,
  classifying each reference position as a match, substitution or
  deletion and listing query-only positions as insertions.

- [`identity_elements()`](https://rnabioco.github.io/clover/reference/identity_elements.md)
  corrects several bacterial (E. coli) tRNA identity elements: tRNA-Asn
  now carries its G34 anticodon determinant and G73 discriminator; the
  tRNA-Gly acceptor-stem C2-G71 pair orientation is fixed and the G3-C70
  pair added; the non-determinant position-73 entries for tRNA-Glu and
  tRNA-Thr are removed (both are stated exceptions where N73 is not an
  identity element); and the unsupported A73-tRNA-Met-against-IleRS and
  U73-tRNA-Thr-against-ValRS antideterminants are removed
  ([\#35](https://github.com/rnabioco/clover/issues/35)).

- [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md)
  and
  [`fetch_modomics_mods()`](https://rnabioco.github.io/clover/reference/fetch_modomics_mods.md)
  now return Gm (2’-O-methylguanosine), which they had skipped for every
  organism. MODOMICS lists Gm under a full-width number sign but writes
  an ASCII `#` in its sequences, so the two never matched. With the
  bundled *E. coli* reference, 14 tRNAs gain a Gm in the D-loop and no
  other annotation changes
  ([\#60](https://github.com/rnabioco/clover/issues/60)).

- [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md)
  and
  [`fetch_modomics_mods()`](https://rnabioco.github.io/clover/reference/fetch_modomics_mods.md)
  no longer assign a MODOMICS record to a reference when its alignment
  covers less than 80% of the MODOMICS sequence, and now report
  identical annotations once. Short local fragments used to win ties
  between same-amino-acid references, so for example *E. coli* Gly-TCC
  received duplicated m5U and pseudouridine calls from unrelated Gly
  records.

- [`plot_identity_structure()`](https://rnabioco.github.io/clover/reference/plot_identity_structure.md)
  and
  [`plot_identity_panel()`](https://rnabioco.github.io/clover/reference/plot_identity_panel.md)
  now find tRNAs in Sprinzl tables whose IDs have no `nuc-` prefix or no
  gene-copy suffix. Previously they stopped with “No Sprinzl coordinate
  entry found” for every bundled *E. coli* tRNA. IDs with `nuc-` still
  work ([\#31](https://github.com/rnabioco/clover/issues/31)).

- [`plot_tRNA_diff()`](https://rnabioco.github.io/clover/reference/plot_tRNA_diff.md)
  gains `modifications` and `mod_palette` arguments so that query
  modifications (for example from
  [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md))
  are drawn on the reference layout through Sprinzl matching.

- [`plot_tRNA_diff()`](https://rnabioco.github.io/clover/reference/plot_tRNA_diff.md)
  no longer fails on the bundled yeast and human structures, whose
  appended CCA tail is absent from the Sprinzl tables.

- [`plot_tRNA_diff()`](https://rnabioco.github.io/clover/reference/plot_tRNA_diff.md)
  draws a query tRNA on a reference cloverleaf layout and highlights the
  differences: reference positions missing from the query are empty grey
  circles, different bases are outlined, and extra query bases are
  marked on the backbone and listed in the legend.

- [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md)
  now grows the figure to fit long modification legends, draws positions
  with several modifications as pie slices instead of stacked fills, and
  draws modifications missing from the palette as dotted rings instead
  of grey fills.

- [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md)
  gains a new bundled organism, “GCE suppressor tRNAs”, with cloverleaf
  structures for the *Methanosarcina* pyrrolysyl-tRNA and
  *Methanocaldococcus jannaschii* tyrosyl-tRNA amber suppressors used in
  genetic code expansion. Use `structure_trnas("GCE suppressor tRNAs")`
  to list them.

- [`read_bedmethyl()`](https://rnabioco.github.io/clover/reference/read_bedmethyl.md)
  numbers the first base of a tRNA 1, so heatmaps made from
  `modkit pileup` files show each modification on the right base. clover
  0.1.0 numbered it 0, which put each modification one base too early:
  the pseudouridine at 55 in *E. coli* tRNA-Glu-TTC appeared at 54.
  Check any heatmap you made by following [Plotting modification
  heatmaps](https://rnabioco.github.io/clover/articles/heatmap.html#from-modkit-pileup-bedmethyl)
  with clover 0.1.0 or a development version without this change. If its
  script has no line that adds 1 to `pos`, remake the heatmap. If it has
  that line, the heatmap is right; delete the line before you rerun the
  script, or the new heatmap will be one base too late
  ([\#65](https://github.com/rnabioco/clover/issues/65)).

- [`read_pipeline_results()`](https://rnabioco.github.io/clover/reference/read_pipeline_results.md)
  and
  [`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md),
  which load the pipeline’s output files, warn when a file is missing
  for some samples and name each sample and file. In clover 0.1.0, they
  left those samples out with no warning
  ([\#67](https://github.com/rnabioco/clover/issues/67)).

- [`test_charging_diffs()`](https://rnabioco.github.io/clover/reference/test_charging_diffs.md)
  tests whether charging changed between two conditions, for each tRNA
  and across all tRNAs together. It reports a change that every tRNA
  shares, which the DESeq2 charging design scales away, and also how
  much each tRNA changed beyond the typical tRNA. Samples are treated as
  pairs only when `pair_col` names a column that pairs them. The
  reference must list each tRNA once. It needs the limma package
  ([\#73](https://github.com/rnabioco/clover/issues/73)).

- [`tidy_deseq_results()`](https://rnabioco.github.io/clover/reference/tidy_deseq_results.md)
  gains a `name` argument for extracting a single model coefficient,
  which is the only way to reach an interaction term. A design such as
  `~ genotype + charge_status + genotype:charge_status` carries
  differential charging in its interaction coefficient, and no
  `contrast` specification refers to it. Exactly one of `contrast` or
  `name` must be supplied.

## clover 0.1.0

- [`read_bedmethyl()`](https://rnabioco.github.io/clover/reference/read_bedmethyl.md)
  reads per-position modification percentages from bedMethyl files
  produced by `modkit pileup`, enabling integration of nanopore
  modification data with the heatmap workflow.

- [`summarize_mod_calls()`](https://rnabioco.github.io/clover/reference/summarize_mod_calls.md)
  summarizes per-read modification calls from `modkit extract` output
  into per-position modification frequencies, ready for delta
  computation and heatmap visualization.

- [`plot_abundance_charging()`](https://rnabioco.github.io/clover/reference/plot_abundance_charging.md)
  gains `shorten`, `source_col`, and `error_bars` parameters. Labels are
  auto-shortened via
  [`shorten_trna_names()`](https://rnabioco.github.io/clover/reference/shorten_trna_names.md),
  an optional faceting column separates host and phage tRNAs, and
  horizontal error bars show `lfcSE` on significant points when present.

- [`plot_charging_diffs()`](https://rnabioco.github.io/clover/reference/plot_charging_diffs.md)
  gains `source_col`, `label_col`, and `shorten` parameters. Labels are
  auto-shortened via
  [`shorten_trna_names()`](https://rnabioco.github.io/clover/reference/shorten_trna_names.md)
  and an optional faceting column separates host and phage tRNAs.

- [`plot_charging_ratios()`](https://rnabioco.github.io/clover/reference/plot_charging_ratios.md)
  creates a box-and-jitter plot of raw charging ratios grouped by
  condition, with optional faceting and auto-shortened tRNA labels.

- [`shorten_trna_names()`](https://rnabioco.github.io/clover/reference/shorten_trna_names.md)
  extracts the tRNA label-shortening logic into a reusable utility
  function, stripping source prefixes, the `tRNA-` prefix, and gene-copy
  suffixes.

- [`compute_bcerror_delta()`](https://rnabioco.github.io/clover/reference/compute_bcerror_delta.md)
  computes per-position differences in base-calling error rates between
  two conditions from a summarized bcerror tibble.

- [`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md)
  prepares bcerror delta data for
  [`plot_mod_heatmap()`](https://rnabioco.github.io/clover/reference/plot_mod_heatmap.md)
  by joining Sprinzl coordinates, annotating known modifications, and
  shortening tRNA labels.

- [`identity_elements()`](https://rnabioco.github.io/clover/reference/identity_elements.md)
  and
  [`tertiary_contacts()`](https://rnabioco.github.io/clover/reference/tertiary_contacts.md)
  documentation now notes that selenocysteine tRNA (SeC) is not
  currently supported because no SeC determinants, antideterminants, or
  Sprinzl coordinates are bundled
  ([\#30](https://github.com/rnabioco/clover/issues/30)).

- [`identity_elements()`](https://rnabioco.github.io/clover/reference/identity_elements.md)
  returns experimentally validated tRNA aminoacylation identity elements
  (determinants and antideterminants) for a given organism, based on
  Giege & Eriani (2023). Use
  [`identity_organisms()`](https://rnabioco.github.io/clover/reference/identity_organisms.md)
  to list supported organisms.

- [`map_identity_to_trna()`](https://rnabioco.github.io/clover/reference/map_identity_to_trna.md)
  converts Sprinzl-numbered identity elements to 1-based sequence
  positions for a specific tRNA, enabling overlay on
  [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md)
  via the `outlines` parameter.

- [`plot_identity_panel()`](https://rnabioco.github.io/clover/reference/plot_identity_panel.md)
  arranges multiple tRNA cloverleaf structures side by side in a single
  SVG, each annotated with aminoacylation identity elements colored by
  strength (red = strong, blue = weak).

- [`plot_identity_structure()`](https://rnabioco.github.io/clover/reference/plot_identity_structure.md)
  generates a single tRNA cloverleaf structure SVG with identity element
  outlines, automatically mapping Sprinzl positions to sequence
  coordinates.

- [`structure_html()`](https://rnabioco.github.io/clover/reference/structure_html.md)
  wraps a tRNA structure SVG in a centering `<div>` and returns an
  [`htmltools::HTML`](https://rstudio.github.io/htmltools/reference/HTML.html)
  object, simplifying embedding in R Markdown and Quarto documents.

- [`tertiary_contacts()`](https://rnabioco.github.io/clover/reference/tertiary_contacts.md)
  returns the canonical tRNA cloverleaf tertiary contacts (four base
  triples and five tertiary base pairs) for a given organism, using
  Sprinzl numbering and matching the schema of
  [`identity_elements()`](https://rnabioco.github.io/clover/reference/identity_elements.md)
  for downstream comparison against in-vitro transcripts.

- [`filter_linkages()`](https://rnabioco.github.io/clover/reference/filter_linkages.md)
  filters odds ratio data by p-value, observation count, and log odds
  ratio magnitude, returning a tibble ready for the `linkages` parameter
  of
  [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md).

- [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md)
  now accepts odds ratio tibbles directly as `linkages` input: if a
  `log_odds_ratio` column is present and `value` is not, it is
  automatically used as the arc value.

- [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md)
  now draws a 3’ amino acid label (e.g., “Glu”) connected by a line to
  the terminal nucleotide, and position markers every 10 nucleotides
  around the cloverleaf. Position markers can be disabled with
  `position_markers = FALSE`.

- [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md)
  now centers modification circles, outline circles, and linkage arcs on
  the visual center of nucleotide characters instead of the text
  baseline position.

- [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md)
  overlays modification highlights and circuit linkage arcs on tRNA
  cloverleaf secondary structure SVGs. Use
  [`structure_organisms()`](https://rnabioco.github.io/clover/reference/structure_organisms.md)
  and
  [`structure_trnas()`](https://rnabioco.github.io/clover/reference/structure_trnas.md)
  to list bundled structures. Base SVGs are generated offline from
  gtRNAdb data via R2R.

- [`structure_to_png()`](https://rnabioco.github.io/clover/reference/structure_to_png.md)
  converts a tRNA structure SVG to PNG format. Requires the rsvg
  package.

- [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md)
  linkage arcs now route outward from the structure centroid instead of
  using a fixed perpendicular offset, avoiding arcs that cut through the
  interior. Overlapping arcs are assigned to separate lanes for visual
  clarity. Arc color encodes sign (blue for exclusive, vermillion for
  co-occurring) and stroke width encodes magnitude of the value. The
  legend updates to show bidirectional entries when both positive and
  negative values are present.

- Column naming is now standardized across the package: charging data
  and DESeq2 results use `ref` instead of `tRNA` for the tRNA reference
  name, and Sprinzl coordinates use `pos` instead of `seq_index` for the
  1-based position in the tRNA body. The default `lab_col` parameter in
  [`plot_volcano()`](https://rnabioco.github.io/clover/reference/plot_volcano.md),
  [`plot_abundance_charging()`](https://rnabioco.github.io/clover/reference/plot_abundance_charging.md),
  and
  [`tabulate_deseq()`](https://rnabioco.github.io/clover/reference/tabulate_deseq.md)
  changed from `"tRNA"` to `"ref"`.
  [`read_bcerror()`](https://rnabioco.github.io/clover/reference/read_bcerror.md)
  now returns `ref` as character instead of factor.

- New color palette functions
  [`aa_colors()`](https://rnabioco.github.io/clover/reference/aa_colors.md)
  and
  [`charging_colors()`](https://rnabioco.github.io/clover/reference/charging_colors.md)
  provide named color vectors for amino acids and tRNA charging states.

- New statistical utility functions
  [`calc_fold_change()`](https://rnabioco.github.io/clover/reference/calc_fold_change.md),
  [`cohens_d()`](https://rnabioco.github.io/clover/reference/cohens_d.md),
  [`propagate_error_ratio()`](https://rnabioco.github.io/clover/reference/propagate_error_ratio.md),
  and
  [`propagate_error_diff()`](https://rnabioco.github.io/clover/reference/propagate_error_diff.md)
  for common tRNA analysis calculations.

- New
  [`trna_regions()`](https://rnabioco.github.io/clover/reference/trna_regions.md)
  returns a named list mapping canonical tRNA structural region names to
  Sprinzl position integers.

- [`aggregate_or_isodecoder()`](https://rnabioco.github.io/clover/reference/aggregate_or_isodecoder.md)
  collapses per-gene odds ratios to isodecoder level by averaging across
  gene copies.

- [`build_or_network()`](https://rnabioco.github.io/clover/reference/build_or_network.md)
  constructs a tidygraph network from pairwise odds ratio or ROR data,
  with node centrality metrics.

- [`calculate_rewiring_scores()`](https://rnabioco.github.io/clover/reference/calculate_rewiring_scores.md)
  summarizes per-isodecoder rewiring magnitude from a ROR matrix.

- [`clean_odds_ratios()`](https://rnabioco.github.io/clover/reference/clean_odds_ratios.md)
  prepares odds ratio data for downstream analysis by capping infinite
  log odds ratio values.

- [`compute_ror_isodecoder()`](https://rnabioco.github.io/clover/reference/compute_ror_isodecoder.md)
  compares isodecoder-level odds ratios between two conditions with
  z-score significance testing.

- [`perform_pcoa()`](https://rnabioco.github.io/clover/reference/perform_pcoa.md)
  runs classical multidimensional scaling on a rewiring matrix for
  dimensionality reduction.

- [`plot_arc_diagram()`](https://rnabioco.github.io/clover/reference/plot_arc_diagram.md)
  creates a circular arc diagram from a tidygraph network built by
  [`build_or_network()`](https://rnabioco.github.io/clover/reference/build_or_network.md).

- [`plot_mod_heatmap()`](https://rnabioco.github.io/clover/reference/plot_mod_heatmap.md)
  gains `cluster_threshold` to filter low-magnitude noise before
  clustering, `fill_name` and `fill_breaks` to customize the legend
  title and breaks, and improved caption styling with
  `plot.caption.position = "plot"`.

- [`plot_mod_heatmap()`](https://rnabioco.github.io/clover/reference/plot_mod_heatmap.md)
  gains new parameters for annotated heatmaps: `label_col` overlays text
  labels on tiles, `highlight_col` adds dot markers at selected cells,
  and `group_col` enables group-aware clustering with divider lines
  between groups. A `caption` parameter adds explanatory text below the
  plot.

- [`plot_mod_landscape()`](https://rnabioco.github.io/clover/reference/plot_mod_landscape.md)
  creates stacked multi-metric profile plots along the tRNA sequence,
  with optional structural region shading and Sprinzl position secondary
  axis. Uses patchwork for panel layout.

- [`plot_pcoa_rewiring()`](https://rnabioco.github.io/clover/reference/plot_pcoa_rewiring.md)
  creates a scatter plot of PCoA coordinates colored by rewiring
  magnitude and labeled with top isodecoders.

- [`prepare_rewiring_matrix()`](https://rnabioco.github.io/clover/reference/prepare_rewiring_matrix.md)
  builds a wide matrix from isodecoder-level relative odds ratios
  suitable for PCoA analysis.

- [`plot_abundance_charging()`](https://rnabioco.github.io/clover/reference/plot_abundance_charging.md)
  creates a scatter plot comparing tRNA abundance changes (from DESeq2)
  with charging ratio changes, with significant points colored by
  quadrant and labeled with ggrepel.

- [`plot_bcerror_profile()`](https://rnabioco.github.io/clover/reference/plot_bcerror_profile.md)
  plots per-position base-calling error rates as a faceted line plot,
  with optional modification position overlay.

- [`plot_charging_diffs()`](https://rnabioco.github.io/clover/reference/plot_charging_diffs.md)
  creates a dot plot with error bars showing per-tRNA charging ratio
  differences between conditions.

- [`plot_chord_or()`](https://rnabioco.github.io/clover/reference/plot_chord_or.md)
  and
  [`plot_chord_ror()`](https://rnabioco.github.io/clover/reference/plot_chord_ror.md)
  now convert positions from seq_index to Sprinzl labels when
  `sprinzl_coords` is provided, display all tRNA positions as sectors
  for structural context, and add annotation rings for structural
  region, reference nucleotide, and modification positions (via new
  `mods` parameter). Sectors now have equal widths for consistent visual
  comparison, a chord color legend is displayed, and default
  significance cutoffs are tighter (`or_cutoff = 1.0`,
  `p_cutoff = 0.01`, `min_obs = 100`) to reduce visual clutter.

- [`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md)
  compares per-tRNA charging ratios between two conditions, returning
  mean ratios, standard errors, and the between-condition difference
  with propagated SE.

- [`compute_odds_ratios()`](https://rnabioco.github.io/clover/reference/compute_odds_ratios.md)
  now uses a C++ implementation (via cpp11) for the pairwise Fisher’s
  exact test inner loop, dramatically improving performance on large
  datasets. The odds ratio is now computed as the sample odds ratio with
  Haldane correction for zero cells, rather than the conditional MLE.

- [`fetch_modomics_mods()`](https://rnabioco.github.io/clover/reference/fetch_modomics_mods.md)
  downloads tRNA modification annotations from the MODOMICS database and
  maps them onto reference sequences using pairwise alignment
  ([\#11](https://github.com/rnabioco/clover/issues/11)).

- [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md)
  now warns when a MODOMICS sequence has reference candidates but no
  alignment passes min_identity, instead of silently skipping
  ([\#30](https://github.com/rnabioco/clover/issues/30)).

- [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md)
  maps MODOMICS tRNA modifications onto reference sequences using
  bundled data, eliminating the need for internet access. Use
  [`modomics_organisms()`](https://rnabioco.github.io/clover/reference/modomics_organisms.md)
  to list organisms with cached data. Falls back to
  [`fetch_modomics_mods()`](https://rnabioco.github.io/clover/reference/fetch_modomics_mods.md)
  for unsupported organisms
  ([\#11](https://github.com/rnabioco/clover/issues/11)).

- [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md)
  now correctly matches reference tRNA names with numeric suffixes such
  as tRNA-Ile2 ([\#29](https://github.com/rnabioco/clover/issues/29)).

- [`plot_volcano()`](https://rnabioco.github.io/clover/reference/plot_volcano.md)
  creates a labeled volcano plot from
  [`tidy_deseq_results()`](https://rnabioco.github.io/clover/reference/tidy_deseq_results.md)
  output, with significant points highlighted and labeled using ggrepel.

- [`tabulate_deseq()`](https://rnabioco.github.io/clover/reference/tabulate_deseq.md)
  creates a formatted gt table of the top significant tRNAs from
  [`tidy_deseq_results()`](https://rnabioco.github.io/clover/reference/tidy_deseq_results.md)
  output, sorted by p-value. The table now includes zebra striping,
  search, column sorting, and pagination.

- Initial CRAN submission.
