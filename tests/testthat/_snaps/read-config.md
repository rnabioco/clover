# list_pipeline_files validates types

    Code
      list_pipeline_files(config, types = "invalid_type")
    Condition
      Error in `list_pipeline_files()`:
      ! `types` must be one of "charging", "bcerror", "odds_ratios", "odds_ratios_unfiltered", or "align_stats", not "invalid_type".

# read_pipeline_results names each missing file and its sample

    Code
      results <- read_pipeline_results(config_path)
    Condition
      Warning in `read_pipeline_results()`:
      Some pipeline output files are missing, so the results are incomplete.
      x "wt-15-ctl-01" is left out of charging: no file '<output_dir>/summary/tables/wt-15-ctl-01/wt-15-ctl-01.charging.cpm.tsv.gz'
      x "wt-15-inf-02" is left out of charging: no file '<output_dir>/summary/tables/wt-15-inf-02/wt-15-inf-02.charging.cpm.tsv.gz'
      x "wt-15-inf-02" is left out of bcerror: no file '<output_dir>/summary/tables/wt-15-inf-02/wt-15-inf-02.bcerror.tsv.gz'

# read_pipeline_results prints braces in a missing path literally

    Code
      warn_missing_files(files, call = NULL)
    Condition
      Warning:
      Some pipeline output files are missing, so the results are incomplete.
      x "s{1}" is left out of charging: no file '/out/{run}/s1.tsv.gz'

