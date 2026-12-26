# create_clover without charging data points to the table function

    Code
      create_clover(clover_example("ecoli/config.yaml"), types = "bcerror")
    Condition
      Error in `create_clover()`:
      ! No assay data could be loaded. Check that charging data exists.
      i If you have read counts but no charging data, use `create_clover_from_tables()`.

