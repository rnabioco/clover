# create_clover errors when sample_info is missing a sample

    Code
      create_clover(clover_example("ecoli/config.yaml"), types = "charging",
      sample_info = sample_info)
    Condition
      Error in `build_coldata()`:
      ! `sample_info` must have a row for every sample in the counts.
      x Missing from the sample_id column: "wt-15-ctl-01".

# create_clover without charging data points to the table function

    Code
      create_clover(clover_example("ecoli/config.yaml"), types = "bcerror")
    Condition
      Error in `create_clover()`:
      ! No assay data could be loaded. Check that charging data exists.
      i If you have read counts but no charging data, use `create_clover_from_tables()`.

# read_mod_annotations is deprecated

    Code
      . <- read_mod_annotations(path)
    Condition
      Warning:
      `read_mod_annotations()` was deprecated in clover 0.3.0.
      i Please use `modomics_mods()` instead.

# loading says when the genome of tRNAs is not known

    Code
      results <- read_pipeline_results(config, types = "charging")
    Message
      ! The genome column is blank for 2 of 3 tRNAs. Names like "tRNA-Ala-TGC-1-1" don't say which genome the tRNA is from.
      i To fill it in, make a table with `create_reference_table(fasta, genome = "nuclear")`, or the genome that applies, and give it as `reference_table`.
    Code
      se <- create_clover(config, types = "charging")
    Message
      ! The genome column is blank for 2 of 3 tRNAs. Names like "tRNA-Ala-TGC-1-1" don't say which genome the tRNA is from.
      i To fill it in, make a table with `create_reference_table(fasta, genome = "nuclear")`, or the genome that applies, and give it as `reference_table`.

