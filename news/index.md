# Changelog

## clover 0.2.0.9000 (development version)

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
