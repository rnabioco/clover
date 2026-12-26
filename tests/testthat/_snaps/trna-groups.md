# sum_trna_groups() does not mix organisms

    Code
      sum_trna_groups(charging)
    Condition
      Error in `sum_trna_groups()`:
      ! Some groups hold tRNAs from more than one organism. Filter `charging_data` to one organism first.

# find_split_groups() finds members that move in opposite directions

    Code
      find_split_groups(data.frame(ref = "a"))
    Condition
      Error in `find_split_groups()`:
      ! `changes` must come from `compute_charging_diffs()` or `tidy_deseq_results()`.

# find_similar_trnas() counts changed, missing and extra bases

    Code
      near <- find_similar_trnas(fasta, table)
    Condition
      Warning:
      1 entry left out, with no name or no known tRNA start and end: "tRNA-Val-AAC-1-1".

# summarize_by_genome() needs the genome

    Code
      summarize_by_genome(data["ref"])
    Condition
      Error in `summarize_by_genome()`:
      ! `charging_data` has no sample_id, genome, counts_charged, and counts_uncharged columns.
    Code
      summarize_by_genome(transform(data, genome = NA))
    Condition
      Error in `summarize_by_genome()`:
      ! The genome is not known for every tRNA in `charging_data`.
      i Load the data with a reference table made with `create_reference_table(genome = "nuclear")`.
    Code
      summarize_by_genome(transform(data, genome = "host"))
    Condition
      Error in `summarize_by_genome()`:
      ! `charging_data` has no nuclear or mitochondrial tRNAs.

# plot_by_genome() puts nuclear left and mitochondrial right

    Code
      plot_by_genome(data.frame(x = 1))
    Condition
      Error in `plot_by_genome()`:
      ! `data` must come from `summarize_by_genome()`.
    Code
      plot_by_genome(summarize_by_genome(genome_example()), "dose")
    Condition
      Error in `plot_by_genome()`:
      ! Column "dose" not found in `data`.

