# diff_sprinzl errors for an unknown tRNA

    Code
      diff_sprinzl(coords, "nope", coords, "nope")
    Condition
      Error in `sprinzl_trna()`:
      ! tRNA "nope" not found in `reference_coords`.

# trna_regions is deprecated

    Code
      . <- trna_regions()
    Condition
      Warning:
      `trna_regions()` was deprecated in clover 0.3.0.
      i Use the `region` column of `read_sprinzl_coords()` instead.

