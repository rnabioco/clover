# create_clover errors when sample_info is missing a sample

    Code
      create_clover(clover_example("ecoli/config.yaml"), types = "charging",
      sample_info = sample_info)
    Condition
      Error in `build_coldata()`:
      ! `sample_info` must have a row for every sample in the counts.
      x Missing from the sample_id column: "wt-15-ctl-01".

# read_mod_annotations is deprecated

    Code
      . <- read_mod_annotations(path)
    Condition
      Warning:
      `read_mod_annotations()` was deprecated in clover 0.2.0.
      i Please use `modomics_mods()` instead.

